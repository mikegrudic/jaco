"""Implementation of EquationSystem for representing, manipulating, and constructing systems of conservation laws"""

import sympy as sp
from .species_strings import species_mass, species_charge, species_counts, total_atom_abundance
from .symbols import d_dt, dt, n_, x_, t, BDF, n_Htot, sanitize_symbols, sanitize_name
from .eos import EOS
from .data.atoms import atoms
from jax import numpy as jnp

# import jax
from importlib.metadata import version

# jax.config.update("jax_enable_x64", True)
import numpy as np
from .numerics import newton_rootsolve
from .numerics.interp import has_interpolants, jax_lambdify
from astropy import units
from .equation import Equation
from sympy.codegen.ast import Assignment, Comment


class EquationSystem(dict):
    """Symbolic equation system for coupled chemical/thermal networks.

    A dict mapping species/quantity names to :class:`Equation` objects,
    with methods for reducing the system (conservation laws, charge
    neutrality, fixed species), solving for equilibrium, and generating
    numerical code (C/C++/CUDA/Python/Julia).

    Attributes
    ----------
    fixed_species : dict
        Maps species name to a sympy expression or constant. These species
        are treated as externally-provided parameters: their equations are
        removed during reduction and their x_ symbols are substituted with
        the given values throughout the remaining equations.
    steady_state : tuple of str
        The fixed species whose values are their steady-state closures (see
        :meth:`steady_state_closure`); used to report the reduction.
    derived_params : dict
        Maps parameter symbol names to sympy expressions in terms of solve
        variables and/or true external parameters. These are substituted
        into the equations BEFORE time discretization and code generation,
        so their derivatives w.r.t. solve variables (e.g. T) appear correctly
        in the Jacobian. Example: ``C_2 = 1 + (0.5 * grad_v * Delta_x / cs(T))^2``.
    fixed_electrons : sympy expression, optional
        Free electrons per H nucleus prescribed by the model for species
        outside the network (e.g. metal ions), in terms of solve variables
        and parameters. When set, it replaces the charges of the fixed
        species in charge neutrality.
    intermediates : list of (Symbol, expression) pairs
        Named quantities evaluated in order before the equations, each an
        expression of solve variables, parameters and earlier intermediates.
        The equations (and fixed_electrons) may use them as symbols; generated
        code evaluates each once and builds the Jacobian by the chain rule, so
        nested expressions (e.g. unrolled iterations) stay compact.
    substitutions : list of (expr, replacement) tuples
        Accumulated symbolic substitutions from conservation reductions,
        charge neutrality, atom conservation, and fixed species.
    discarded : dict
        Equations the reduction removed, mapped to the reason.
    species_kinds : dict
        Declared species name -> kind ("material", "trace", "radiation", "energy"; see
        :class:`jaco.declarations.Species`). Empty: species are inferred from the symbols by element parsing.
    parameters : dict
        Declared parameter name -> :class:`jaco.declarations.Parameter`, besides the core ones.
    species_declarations : dict
        Declared species name -> :class:`jaco.declarations.Species` (bounds and scale of the solve variables).
    outputs : list of :class:`jaco.declarations.Output`
        Declared outputs, their expressions resolved; evaluated at the converged state by the generated code along
        with the rows of the radiation and energy species that are not solved for.
    variables : dict
        Declared solve variable name -> :class:`jaco.declarations.Variable` (neither u, T nor a species), each the
        steady state of its row.
    """

    def copy(self):
        new = EquationSystem()
        for k in self:
            new[k] = self[k]
        new.fixed_species = dict(getattr(self, 'fixed_species', {}))
        new.steady_state = tuple(getattr(self, 'steady_state', ()))
        new.derived_params = dict(getattr(self, 'derived_params', {}))
        new.fixed_electrons = getattr(self, 'fixed_electrons', None)
        new.intermediates = list(getattr(self, 'intermediates', []))
        new.species_kinds = dict(getattr(self, 'species_kinds', {}))
        new.species_declarations = dict(getattr(self, 'species_declarations', {}))
        new.parameters = dict(getattr(self, 'parameters', {}))
        new.outputs = list(getattr(self, 'outputs', []))
        new.variables = dict(getattr(self, 'variables', {}))
        return new

    def __getitem__(self, __key: str):
        """Dict getitem method where we initialize a differential equation for the conservation of a species if the key
        does not exist"""
        if __key not in self:
            self.__setitem__(__key, Equation(d_dt(n_(__key)), 0))  # technically should only be n_ if this is a species
            # need to make sure that d/dt's don't add up when composing equations
        return super().__getitem__(__key)

    def __add__(self, other):
        """Return a dict whose values are the sum of the values of the operands. The operands are left unchanged:
        keys are looked up without the creation done by __getitem__."""
        get = dict.__getitem__
        new = EquationSystem()
        for k in list(self) + [k for k in other if k not in self]:
            if k in self and k in other:
                new[k] = get(self, k) + get(other, k)
            else:
                new[k] = get(self, k) if k in self else get(other, k)
        new.steady_state = tuple(dict.fromkeys(tuple(getattr(self, 'steady_state', ()))
                                               + tuple(getattr(other, 'steady_state', ()))))
        new.fixed_species = {**getattr(self, 'fixed_species', {}),
                             **getattr(other, 'fixed_species', {})}
        new.derived_params = {**getattr(self, 'derived_params', {}),
                              **getattr(other, 'derived_params', {})}
        fe = [e for e in (getattr(self, 'fixed_electrons', None), getattr(other, 'fixed_electrons', None)) if e is not None]
        if len(fe) > 1:
            raise ValueError("both operands prescribe fixed_electrons")
        new.fixed_electrons = fe[0] if fe else None
        new.intermediates = list(getattr(self, 'intermediates', [])) + list(getattr(other, 'intermediates', []))
        if len({w for w, _ in new.intermediates}) != len(new.intermediates):
            raise ValueError("an intermediate is defined twice")
        for attr in ("species_kinds", "species_declarations", "parameters", "variables"):
            a, b = getattr(self, attr, {}), getattr(other, attr, {})
            clash = [k for k in set(a) & set(b) if a[k] != b[k]]
            if clash:
                raise ValueError(f"conflicting {attr} for {clash}")
            setattr(new, attr, {**a, **b})
        from .declarations import merge_declarations
        new.outputs = list(merge_declarations("output", getattr(self, 'outputs', []), getattr(other, 'outputs', []))
                           .values())
        return new

    def declared_parameters(self):
        """name -> Parameter: the core parameters and the network's own"""
        from .declarations import CORE_PARAMETERS, merge_declarations
        return merge_declarations("parameter", CORE_PARAMETERS, getattr(self, 'parameters', {}).values())


    @property
    def symbols(self):
        """Returns the set of all symbols in the equations"""
        all = set()
        for e in self.values():
            all.update(e.free_symbols)
            # Get time-dependent quantities from the left-hand side, for example n_H from n_H(t).
            # Skip built-in functions like tanh and log. Their argument symbols are already in e.free_symbols.
            if e.lhs.atoms(sp.core.function.AppliedUndef):
                all.update([str(e.lhs.atoms(sp.core.function.AppliedUndef)).replace("(t)", "").replace("{", "")
                            .replace("}", "")])
        if t in all:  # leave time out
            all.remove(t)
        return all

    @property
    def jacobian(self):
        """Returns a dict of dicts representing the Jacobian of the RHS of the system. Keys are the names of the
        conserved quantities and subkeys are the variable of differentiation.
        """
        return {k: {s: sp.diff(e.rhs, s) for s in self.symbols} for k, e in self.items()}

    def subs(self, expr, replacement):
        """Substitute symbolic expressions throughout the whole network."""
        for k, e in self.items():
            self[k] = e.subs(expr, replacement)

    def discard(self, key, reason):
        """Remove an equation, recording why in self.discarded"""
        if key in self:
            del self[key]
            if not hasattr(self, "discarded"):
                self.discarded = {}
            self.discarded[key] = reason

    def steady_state_closure(self, species):
        """Abundance of species in the steady state of its rate equation, which must be linear in its density:
        source + sink_coefficient * n_species = 0, clamped at 0"""
        if species not in self:
            raise ValueError(f"steady-state species {species} has no rate equation")
        n = n_(species)
        source, sink_coeff = sp.S.Zero, sp.S.Zero
        for term in sp.Add.make_args(dict.__getitem__(self, species).rhs):
            if n not in term.free_symbols:
                source += term
            else:
                sink_coeff += term / n  # no simplify: it can rewrite a rate into a form that underflows in double precision
        if n in sink_coeff.free_symbols:
            raise ValueError(f"the rate equation of {species} is not linear in its density; it has no closed steady state")
        return sp.Max(0, -source / sink_coeff / n_Htot)

    def fix_species(self, species_values):
        """Fix species to given values and remove their equations from the system.

        Substitutes x_species symbols with the given values (which may be symbolic
        expressions of other variables) and removes their equations. Before inlining,
        cross-substitutes fixed species values into each other so that e.g. the H-
        expression doesn't contain x_C+ as a free symbol.

        Parameters
        ----------
        species_values : dict
            Maps species name (str) to a sympy expression or float value.
            E.g. {"C+": 2e-4, "H-": 1e-15, "H_2+": 0}
        """
        # First pass: cross-substitute fixed species into each other's expressions
        # so no fixed species symbol remains as a free symbol in another's value.
        sym_map = {x_(species): value for species, value in species_values.items()}
        changed = True
        while changed:
            changed = False
            for xs, value in sym_map.items():
                if not hasattr(value, 'free_symbols'):
                    continue
                for xs2, val2 in sym_map.items():
                    if xs2 != xs and xs2 in value.free_symbols:
                        sym_map[xs] = value.subs(xs2, val2)
                        changed = True
                        break
                if changed:
                    break

        if not hasattr(self, 'substitutions'):
            self.substitutions = []

        for xs, value in sym_map.items():
            self.subs(xs, value)
            self.substitutions = [(expr.subs(xs, value) if hasattr(expr, 'subs') else expr,
                                   sub.subs(xs, value) if hasattr(sub, 'subs') else sub)
                                  for expr, sub in self.substitutions]
            self.substitutions.append((xs, value))

        steady = set(getattr(self, 'steady_state', ()))
        for species in species_values:
            self.discard(species, "steady state" if species in steady else "fixed abundance")

    def prune_decoupled(self):
        """Remove equations whose variable no equation (its own included) depends on.

        This cleans up equations like 'dust heat' or 'photon_assoc,H' that are
        decoupled from the main system after fix_species() has been applied.
        """
        to_remove = []
        used_by_intermediates = set().union(*[sp.sympify(W).free_symbols for _, W in getattr(self, 'intermediates', [])])
        variable_rows = {v.row for v in getattr(self, 'variables', {}).values()}
        for key in list(self.keys()):
            if key in ("heat", "u") or key in variable_rows:
                continue  # always keep energy equations and the rows that determine declared variables
            xs = x_(key)
            ns = n_(key)
            found = xs in used_by_intermediates or ns in used_by_intermediates
            for eq in self.values():
                if xs in eq.rhs.free_symbols or ns in eq.rhs.free_symbols:
                    found = True
                    break
            if not found:
                to_remove.append(key)
        kinds = getattr(self, 'species_kinds', {})
        for key in to_remove:
            self.discard(key, "output" if kinds.get(key) in ("radiation", "energy")
                         else "decoupled: no equation depends on it")

    def reduced(self, knowns, time_dependent=[]):
        """Return a reduced copy of the system ready for solving.

        Applies the full reduction pipeline:

        1. Substitute derived parameters (from ``self.derived_params``) so their
           T-derivatives appear in the Jacobian
        2. Set time dependence (BDF for evolved species, steady-state for others)
        3. Conservation reductions (n→x conversion, charge neutrality, atom conservation)
        4. Substitute and remove fixed species (from ``self.fixed_species``)
        5. Remove the heat equation if T is a known parameter
        6. Prune decoupled equations (orphaned after fixed species removal)

        Parameters
        ----------
        knowns : set or dict
            Names of quantities that are externally provided (not solved for).
        time_dependent : list of str
            Species that get backward-Euler time discretization.

        Returns
        -------
        EquationSystem
            Reduced system with only the equations needed for the solve.
        """
        subsystem = self.copy()
        subsystem.discarded = {}
        # Substitute derived parameters (expressions of solve variables) before
        # time dependence so the Jacobian includes their T-derivatives
        derived = getattr(subsystem, 'derived_params', {})
        for sym_name, expr in derived.items():
            subsystem.subs(sp.Symbol(sym_name), expr)
            if getattr(subsystem, 'fixed_electrons', None) is not None:
                subsystem.fixed_electrons = sp.sympify(subsystem.fixed_electrons).subs(sp.Symbol(sym_name), expr)
        subsystem.set_time_dependence(time_dependent)
        subsystem.do_conservation_reductions(time_dependent)
        fixed = getattr(subsystem, 'fixed_species', {})
        if fixed:
            # Apply derived_params and conservation substitutions (n→x, charge
            # neutrality, atom conservation) to fixed_species expressions so that
            # symbols like C_2, n_H, n_H+, n_e- are replaced with their
            # expressions in terms of solve variables before inlining.
            for species in fixed:
                expr = fixed[species]
                if hasattr(expr, 'free_symbols'):
                    for sym_name, dp_expr in derived.items():
                        expr = expr.subs(sp.Symbol(sym_name), dp_expr)
                    for sym, sub in subsystem.substitutions:
                        expr = expr.subs(sym, sub)
                    fixed[species] = expr
            subsystem.fix_species(fixed)
        inter = []
        # the intermediates the electron budget reads, directly or through later ones: these must not read x_e, which
        # charge neutrality writes in terms of them; any other intermediate may, being evaluated after them
        intermediates = [(w, sp.sympify(W)) for w, W in getattr(subsystem, 'intermediates', [])]
        feeds_electrons = set(sp.sympify(getattr(subsystem, 'fixed_electrons', None) or 0).free_symbols)
        for w, W in reversed(intermediates):
            if w in feeds_electrons:
                feeds_electrons |= W.free_symbols
        for w, W in intermediates:
            if {x_("e-"), n_("e-")} & W.free_symbols and w in feeds_electrons:
                raise ValueError(f"intermediate {w} feeds the electron budget, so must not depend on the electron abundance")
            for sym_name, dp_expr in derived.items():
                W = W.subs(sp.Symbol(sym_name), dp_expr)
            for sym, sub in subsystem.substitutions:
                W = W.subs(sym, sub)
            inter.append((w, W))
        subsystem.intermediates = inter
        if "T" in (str(k) for k in knowns) and "T" not in time_dependent:
            subsystem.discard("heat", "T is known")
        subsystem.prune_decoupled()
        return subsystem

    def set_time_dependence(self, time_dependent_vars):
        """Insert backward-difference formulae or set to steady state"""
        # put in backward differences
        for q in self:
            if q in time_dependent_vars:  # insert backward-difference formula
                self[q] = Equation(BDF(q), self[q].rhs)
            else:
                self[q] = Equation(0, self[q].rhs)

        if "T" in time_dependent_vars:  # special behaviour
            self["heat"] = Equation(
                self.eos.density * (self.eos.internal_energy - sp.Symbol("u_initial")) / dt, self["heat"].rhs
            )
            if "u" not in self:
                self["u"] = Equation(0, sp.Symbol("u") - self.eos.internal_energy)

    def do_conservation_reductions(self, time_dependent_vars):
        """Eliminate equations from the system using known conservation laws."""
        self.substitutions = []
        self.eliminated_atoms = []  # atoms whose abundance is the total less that in the other species

        # since we have n_Htot let's convert all other n's to x's
        # convert n_ to x_ (abundances per H): n_s -> n_Htot * x_s, for declared species of every kind but energy
        kinds = getattr(self, 'species_kinds', {})
        for s in self.symbols:
            if str(s)[:2] == "n_" and "Htot" not in str(s):
                name = str(s)[2:]
                if kinds and kinds.get(name.removesuffix("_initial")) in (None, "energy"):
                    continue
                self.substitutions.append((s, n_Htot * sp.Symbol("x_" + name)))
        for expr, sub in self.substitutions:
            self.subs(expr, sub)

        # charge neutrality — exclude fixed species with negative charge whose
        # equilibrium expressions depend on x_e (e.g. H-), to avoid circular
        # substitutions. Positive fixed species (e.g. C+) are included since
        # they contribute significantly to the electron budget, unless the
        # model prescribes their electrons itself (fixed_electrons).
        fixed = getattr(self, 'fixed_species', {})
        fixed_electrons = getattr(self, 'fixed_electrons', None)
        conservation_subs = []
        if (n_("e-") in self.symbols or x_("e-") in self.symbols) and "e-" not in time_dependent_vars:
            x_ion_sum = 0
            if fixed_electrons is not None:
                if {x_("e-"), n_("e-")} & sp.sympify(fixed_electrons).free_symbols:
                    raise ValueError("fixed_electrons must not depend on the electron abundance")
                x_ion_sum = sp.sympify(fixed_electrons).subs(self.substitutions)
            for s in self.chemical_species:
                if s == "e-":
                    continue
                if s in fixed and fixed_electrons is not None:
                    continue
                if s in fixed:
                    fval = fixed[s]
                    if hasattr(fval, 'free_symbols') and (
                        x_("e-") in fval.free_symbols or n_("e-") in fval.free_symbols):
                        continue  # skip: expression depends on electron abundance (circular)
                x_ion_sum += species_charge(s) * x_(s)
            conservation_subs.append((x_("e-"), x_ion_sum))
            self.discard("e-", "charge neutrality")

        # atom species conservation — exclude fixed species only if their
        # expression would create a circular dependency (i.e., the fixed species'
        # value expression contains x_atom for the atom being conserved)
        counts = {j: species_counts(j) for j in self.chemical_species}
        for i in self.chemical_species:
            if i not in atoms:  # i is an atom
                continue
            x_total = 0
            for j in self.chemical_species:
                if j == i:
                    continue
                if j in fixed:
                    # Only skip if the fixed expression references this atom (circularity)
                    fval = fixed[j]
                    if hasattr(fval, 'free_symbols') and (
                        x_(i) in fval.free_symbols or n_(i) in fval.free_symbols):
                        continue
                if i in counts[j]:
                    x_total += counts[j][i] * x_(j)

            if x_total == 0:
                continue

            xtot = total_atom_abundance(i)
            conservation_subs.append((x_(i), xtot - x_total))
            self.eliminated_atoms.append(i)
            self.discard(i, f"{i} conservation")

        for expr, sub in conservation_subs:
            self.substitutions.append((expr, sub))
            self.subs(expr, sub)


    @property
    def rhs(self):
        """Return as dict of rhs-lhs instead of equations"""
        return {k: e.rhs - e.lhs for k, e in self.items()}

    @property
    def rhs_scaled(self):
        """Returns a scaled version of the the RHS pulling out the usual factors affecting collision rates"""
        return [r for r in self.rhs.values()]

    @property
    def eos(self):
        return EOS(self.chemical_species)

    @property
    def chemical_species(self):
        """The material species: the declared ones, or, with no declarations, those detected in the network"""
        kinds = getattr(self, 'species_kinds', {})
        if kinds:
            return tuple(s for s, kind in kinds.items() if kind == "material")
        # strategy: look for things with n_ or x_, but not photons
        species = set()
        for s in self.symbols:
            if not ("x_" in str(s) or "n_" in str(s)):
                continue
            s = str(s).replace("x_", "").replace("n_", "")
            if species_mass(s) != 0:
                species.add(s)
        return tuple(species)

    def solve(
        self,
        knowns,
        guesses,
        time_dependent=[],
        dt=None,
        verbose=False,
        tol=1e-3,
        careful_steps=20,
        symbolic_keys=False,
    ):
        """
        Solves for equilibrium after substituting a set of known quantities, e.g. temperature, metallicity,
        etc.

        Parameters
        ----------
        known_quantities: dict
            Dict of symbolic quantities and their values that will be plugged into the network solve as known quantities.
            Can be arrays if you want to substitute multiple values. If T is included here, we solve for chemical
            equilibrium. If T is not included, solve for thermochemical equilibrium.
        guesses: dict
            Dict of symbolic quantities and their values that will be plugged into the network solve as guesses for the
            unknown quantities. Can be arrays if you want to substitute multiple values. Will default to trying sensible
            guesses for recognized quantities (NOT IMPLEMENTED YET)
        tol: float, optional
            Desired relative error in chemical abundances (default: 1e-3)
        careful_steps: int, optional
            Number of careful initial steps in the Newton solve before full step size is used - try increasing this if
            your solve has trouble converging.

        Returns
        -------
        soldict: dict
            Dict of species and their equilibrium abundances relative to H or raw number densities (depending on
            value of normalize_to_H)
        """

        def printv(*a, **k):
            """Print only if locally verbose=True"""
            if verbose:
                print(*a, **k)

        knowns = dict(knowns)  # the caller's dict is left alone
        # first: check knowns and guesses are all same size
        num_params = np.array([len(np.array(guesses[g])) for g in guesses] + [len(np.array(knowns[g])) for g in knowns])
        if not np.all(num_params == num_params[0]):
            raise ValueError("Input parameters and initial guesses must all have the same shape.")
        num_params = num_params[0]

        if dt is not None:
            knowns["Δt"] = np.repeat(dt.to(units.s), num_params)

        system = self.copy()  # the energy equation goes on a copy, not on the caller's network
        if "u" in guesses or "T" in time_dependent:
            system["u"] = Equation(0, system.eos.internal_energy - sp.Symbol("u"))
        subsystem = system.reduced(knowns, time_dependent)
        if subsystem.intermediates:
            raise NotImplementedError("solve() does not support intermediates; use the generated code")
        symbols = subsystem.symbols
        num_equations = len(subsystem)

        # are there any symbols for which we can make a reasonable assumption or directly solve the steady-state approximation?
        # TODO: need to reject symbols in knowns that are not found in the network
        prescriptions = {name: p.default for name, p in self.declared_parameters().items() if p.default is not None}
        assumed_values = {}
        if len(symbols) > num_equations + len(knowns):
            undetermined_symbols = symbols.difference(set(sp.Symbol(g) for g in guesses))
            printv(f"Undetermined symbols: {undetermined_symbols}")
            for s in undetermined_symbols:
                # if we have a prescription for this quantity, plug it in here. This should eventually be specified at the model level.
                if str(s) in prescriptions and str(s) not in knowns:  # Preserve caller-supplied values.
                    # case 1: we have given a value, which we should add to the list of knowns
                    assumed_values[str(s)] = np.repeat(prescriptions[str(s)], num_params)
                    printv(f"{s} not specified; assuming {s}={prescriptions[str(s)]}.")
                    symbols = subsystem.symbols
                    # case 2: we have given an expression in terms of the other available quantities: we need to subs it

        # Allow extra knowns — they may be needed for evaluating substitution
        # expressions in post-processing even if they aren't free symbols of
        # the reduced equation system itself.
        sym_strs = {str(s) for s in symbols}
        n_knowns_used = sum(1 for k in (knowns | assumed_values)
                           if k in sym_strs or f"x_{k}" in sym_strs)
        printv(
            f"Free symbols: {symbols}\nKnown values: {list(knowns)}\nAssumed values: {list(assumed_values)}\nEquations solved: {list(subsystem.rhs)}"
        )
        if len(symbols) != n_knowns_used + len(subsystem):
            raise ValueError(
                f"Number of free symbols is {len(symbols)} != number of matched knowns {n_knowns_used} + number of equations {len(subsystem)}\n"
                f"(total knowns passed: {len(knowns | assumed_values)}, extra knowns ignored)\n"
            )
        else:
            printv(
                f"It's solvin time. Solving for {set(guesses)} based on input {set(knowns)} and assumptions about {set(assumed_values)}"
            )

        guessvals = {}
        paramvals = {}
        for s in subsystem.symbols:
            for g in guesses:
                if g == str(s) or f"x_{g}" == str(s):
                    guessvals[s] = guesses[g]
            for k in knowns | assumed_values:
                if k == str(s) or f"x_{k}" == str(s):
                    paramvals[s] = (knowns | assumed_values)[k]

        # tuple: first is list of solved variables, second is list of known parameters
        lambda_args = (list(guessvals.keys()), list(paramvals.keys()))
        # bounds = len(lambda_args[0]) * [sp.oo]  # default upper bound is infinity
        # for i, x in enumerate(lambda_args[0]):
        #     if "x_" in str(x) and str(x).split("x_")[1] in self.chemical_species:
        #         bounds[i] = species_max_abundance(str(x).split("x_")[1])

        def lambdify(expr):
            """Turns an expression into a function for numerical evaluation"""
            return jax_lambdify(sanitize_symbols(lambda_args), sanitize_symbols(expr), cse=True)

        func = lambdify(subsystem.rhs_scaled)
        #        maxfunc = lambdify(bounds)

        # default: converge on all abundances left in the reduced system
        tolerance_vars = [x_(s) for s in subsystem.chemical_species if x_(s) in symbols]
        if "T" in guesses:
            tolerance_vars += [sp.Symbol("T")]
        if "u" in guesses:
            tolerance_vars += [sp.Symbol("u"), subsystem["heat"].rhs]
            # , subsystem["heat"]]  # converge on the internal energy and  cooling rate
        tolfunc = lambdify(tolerance_vars)  # sp.lambdify(lambda_args, tolerance_vars, modules="jax", cse=True)

        def f_numerical(X, *params):
            """JAX function to rootfind"""
            return jnp.array(func(X, params))

        def tolerance_func(X, *params):
            """Solution will terminate if the relative change in this quantity is < tol"""
            return jnp.array(tolfunc(X, params))

        # def max_func(X, *params):
        #     """Function that returns upper bounds"""
        #     return jnp.array(maxfunc(X, params))

        sol, num_iter = newton_rootsolve(
            f_numerical,
            jnp.array([g for g in guessvals.values()]).T,
            jnp.array([p for p in paramvals.values()]).T,
            tolfunc=tolerance_func,
            #            maxfunc=max_func,
            rtol=tol,
            careful_steps=careful_steps,
            nonnegative=True,
            return_num_iter=True,
        )
        printv(f"num_iter average={num_iter.mean()} min={num_iter.min()} max={num_iter.max()}")

        soldict = self.package_solution(sol, guessvals, guesses, paramvals, subsystem, symbolic_keys,
                                        all_knowns=knowns | assumed_values)

        return soldict

    def package_solution(self, sol, guessvals, guesses, paramvals, subsystem, symbolic_keys, all_knowns=None):
        """Package the raw solver output into a named dict of all species.

        Evaluates the reverse substitution chain (atom conservation, charge
        neutrality, fixed species) to recover derived quantities like x_H, x_He, x_O
        that were eliminated from the solve system.

        Parameters
        ----------
        sol : array
            Raw solver output, shape (N, n_vars).
        guessvals : dict
            Maps sympy Symbol to initial guess array (defines solve variable order).
        guesses : dict
            Original guess dict (string keys).
        paramvals : dict
            Maps sympy Symbol to known parameter arrays.
        subsystem : EquationSystem
            The reduced system (carries the substitution chain).
        symbolic_keys : bool
            If True, return dict keys as sympy Symbols; otherwise as strings.
        all_knowns : dict, optional
            All known parameter values (including extras not in paramvals),
            needed for evaluating substitution expressions that reference
            quantities eliminated by atom conservation.
        """
        # now repack the solution
        soldict = {}
        for i, g in enumerate(guessvals):
            soldict[g] = sol[:, i]
        # do a reverse-pass on the substitutions we made to get all quantities
        # Include all knowns (not just those matched to symbols) so substitution
        # expressions can reference quantities eliminated by atom conservation
        all_known_syms = {}
        if all_knowns:
            for k, v in all_knowns.items():
                all_known_syms[sp.Symbol(k)] = np.array(v)
        values_to_subs = soldict | paramvals | all_known_syms
        for expr, sub in reversed(subsystem.substitutions):
            if expr in soldict:
                continue
            if "n_" in str(expr):
                continue
            lam = jax_lambdify if has_interpolants(sub) else sp.lambdify
            soldict[expr] = lam(list(sub.free_symbols), sub)(
                *[values_to_subs[s] for s in list(sub.free_symbols)]
            )  # should probably make a function of this
            values_to_subs |= soldict
        if not symbolic_keys:
            soldict = {str(k): v for k, v in soldict.items()}
            # if we have a bunch of x_'s, should also link up keys in the original input format, e.g. H->x_H
            if np.any(["x_" in k for k in guesses]):  # if we specified abundances with x_ notation, return same
                return soldict
            soldict2 = {}  # otherwise return with input format where keys are simple species strings
            for k in soldict:
                if "x_" in str(k):
                    soldict2[str(k).replace("x_", "")] = soldict[k]
                else:
                    soldict2[k] = soldict[k]
            soldict = soldict2

        return soldict

    def solver_functions(self, solve_vars, time_dependent=[], return_jac=False, return_dict=False):
        """Returns the RHS of the system to solve and its Jacobian, applying simplifications"""

        solve_vars = list(solve_vars)
        system = self.copy()  # the energy equation goes on a copy, not on the caller's network
        if "u" in solve_vars or "T" in time_dependent:
            system["u"] = Equation(0, system.eos.internal_energy - sp.Symbol("u"))
            if "u" not in solve_vars:
                solve_vars.append("u")

        knowns = system.symbols.difference(solve_vars)
        subsystem = system.reduced(knowns, time_dependent)
        self._discarded = dict(subsystem.discarded)
        self._reduction_substitutions = getattr(subsystem, 'substitutions', [])
        self._intermediates = list(getattr(subsystem, 'intermediates', []))
        self._intermediate_prelude = []
        self._eliminated_atoms = list(getattr(subsystem, 'eliminated_atoms', []))
        self._outputs = self._reduced_outputs(system, solve_vars)

        variable_rows = {name: v.row for name, v in getattr(system, 'variables', {}).items()}
        rhs = {}
        for s in subsystem.symbols:
            for g in solve_vars:
                if str(s) == "T" and "T" in solve_vars:
                    rhs[s] = subsystem.rhs["heat"]
                elif str(s) == g and g in variable_rows:
                    rhs[s] = subsystem.rhs[variable_rows[g]]
                elif str(g) == str(s) or f"x_{g}" == str(s):
                    rhs[s] = subsystem.rhs[g]

        # Sort rhs to match solve_vars order for deterministic output.
        # Map each rhs key (a Symbol) back to its position in solve_vars.
        def _var_sort_key(sym):
            name = str(sym)
            for i, g in enumerate(solve_vars):
                if name == g or name == f"x_{g}" or (name == "T" and g == "T"):
                    return i
            return len(solve_vars)
        rhs = dict(sorted(rhs.items(), key=lambda kv: _var_sort_key(kv[0])))

        if return_jac:
            # d(intermediate)/d(solve variable) by the chain rule over earlier intermediates, as named symbols
            D = {}
            prelude = []
            for k, (w, W) in enumerate(self._intermediates):
                prelude.append((w, W))
                W_syms = W.free_symbols
                dW = [(wj, sp.diff(W, wj)) for wj, _ in self._intermediates[:k] if wj in W_syms]
                for j, s2 in enumerate(rhs):
                    d = sp.diff(W, s2) + sum(dWj * D[(wj, s2)] for wj, dWj in dW)
                    if d == 0:
                        D[(w, s2)] = sp.S.Zero
                    else:
                        D[(w, s2)] = sp.Symbol(f"d{w}_d{j}")
                        prelude.append((D[(w, s2)], d))
            self._intermediate_prelude = prelude
            jac = {}
            for s, expr in rhs.items():
                expr_syms = expr.free_symbols
                dexpr = [(w, sp.diff(expr, w)) for w, _ in self._intermediates if w in expr_syms]
                jac[s] = {s2: sp.diff(expr, s2) + sum(de * D[(w, s2)] for w, de in dexpr) for s2 in rhs}

            if return_dict:
                return rhs, jac
            else:
                return (
                    list(rhs.values()),
                    [[jac[s1][s2] for s2 in rhs] for s1 in jac],
                    {s: i for i, s in enumerate(rhs)},
                )

        if return_dict:
            return rhs
        else:
            return list(rhs.values()), {s: i for i, s in enumerate(rhs)}

    def _reduced_outputs(self, system, solve_vars):
        """[(C identifier, expression, units, doc)] of the outputs, reduced like the rate equations (derived parameters,
        n -> x, conservation, fixed and steady-state species) so that they read the solve variables, the parameters
        and the intermediates: the rows of the radiation and energy species not solved for, then the declared Outputs.
        Uses the substitutions of the last reduction."""
        from .declarations import output_identifier
        kinds = getattr(system, 'species_kinds', {})
        decls = getattr(system, 'species_declarations', {})
        variable_rows = {v.row for v in getattr(system, 'variables', {}).values()}
        rows = []
        for s, kind in kinds.items():
            if kind in ("radiation", "energy") and s not in solve_vars and s not in variable_rows and s in system:
                units = "cm^-3 s^-1" if kind == "radiation" else "erg cm^-3 s^-1"
                doc = decls[s].doc if s in decls else ""
                rows.append((output_identifier(s), dict.__getitem__(system, s).rhs, units,
                             f"net production of {s}" + (f": {doc}" if doc else "")))
        rows += [(o.name, o.expr, o.units, o.doc) for o in getattr(system, 'outputs', [])]
        names = [r[0] for r in rows]
        if len(set(names)) != len(names):
            raise ValueError(f"two outputs share a name: {names}")
        return [(name, self._reduce_expression(e), units, doc) for name, e, units, doc in rows]

    def _reduce_expression(self, e):
        """e (a rate in the network's symbols) reduced like the rate equations by the last solver_functions call:
        derived parameters, n -> x for the declared species but the energy reservoirs, then the reduction's
        substitutions in order (conservation, charge neutrality, fixed and steady-state species)"""
        kinds = getattr(self, 'species_kinds', {})
        e = sp.sympify(e)
        for sym_name, expr in getattr(self, 'derived_params', {}).items():
            e = e.subs(sp.Symbol(sym_name), expr)
        e = e.xreplace({n_(s): n_Htot * x_(s) for s, kind in kinds.items() if kind != "energy"})
        for sym, sub in self._reduction_substitutions:
            e = e.subs(sym, sub)
        return e

    def _solver_metadata(self, indices, time_dependent):
        """What the implicit solver needs to know about each solve variable beyond the equations: backward-Euler term
        and the parameter holding its start-of-step value, floor, ceiling, scale and charge; and the budgets of the
        eliminated abundances that are affine in the solve variables, total - sum w x >= 0 with the total a constant or a
        parameter (added to the generated Params). Uses the reduction of the last solver_functions call."""
        from .declarations import Species, NO_CEILING
        decls = getattr(self, 'species_declarations', {})
        declared_vars = getattr(self, 'variables', {})
        td = set(time_dependent)
        names = [sanitize_name(str(v)) for v in indices]
        variables = []
        for v in indices:
            name = str(v)
            if name in declared_vars:
                d = declared_vars[name]
                variables.append(dict(name=name, td=False, floor=float(d.floor), ceiling=float(d.ceiling),
                                      scale=float(d.scale), charge=0, initial=None, kind=d.kind))
                continue
            if not name.startswith("x_"):  # u and T: their limits are the solver's settings
                init = "u_initial" if name == "T" and "T" in td else None
                variables.append(dict(name=name, td=name in td, floor=0.0, ceiling=NO_CEILING, scale=1.0, charge=0,
                                      initial=init, kind="energy" if name == "u" else "gas temperature"))
                continue
            species = name[2:]
            d = decls.get(species) or Species(species, getattr(self, 'species_kinds', {}).get(species, "material"))
            variables.append(dict(name=name, td=species in td, floor=d.abundance_floor, ceiling=d.abundance_ceiling,
                                  scale=float(d.scale), charge=species_charge(species) if d.kind in ("material", "trace")
                                  else 0, initial=sanitize_name(f"x_{species}_initial") if species in td else None,
                                  kind="radiation" if d.kind == "radiation" else "species"))
        subs = dict(self._reduction_substitutions)
        species_vars = {v: i for v, i in indices.items() if str(v).startswith("x_")}
        budgets, unbounded = [], []
        for key in getattr(self, '_eliminated_atoms', []):
            e = sp.sympify(subs[x_(key)])
            present = [v for v in species_vars if v in e.free_symbols]
            if not present:
                continue  # bounded by the parameters alone
            coeffs = {v: sp.diff(e, v) for v in present}
            total = sp.expand(e - sum(c * v for v, c in coeffs.items())) if all(c.is_Number for c in coeffs.values()) \
                else None
            if total is None or not all(c < 0 for c in coeffs.values()) or \
                    not (total.is_Number or (total.is_Symbol and sanitize_name(str(total)) not in names)):
                unbounded.append(f"x_{key}")
                continue
            terms = sorted(((species_vars[v], -float(c)) for v, c in coeffs.items()))
            budgets.append(dict(name=f"x_{key}", total=float(total) if total.is_Number else 0.0,
                                total_param=None if total.is_Number else sanitize_name(str(total)),
                                terms=[(names[i], w) for i, w in terms]))
        return dict(variables=variables, budgets=budgets, unbounded=unbounded)

    def generate_code(self, solve_vars, time_dependent=[], language="c", jac=True, do_cse=True,
                      minimal=True, func_name="microphysics_func_jac", jac_mode="symbolic"):
        """Generates numerical code that implements the system RHS and/or Jacobian.

        Parameters
        ----------
        minimal : bool
            If True (default), return a bare code string (original behavior).
            If False, return a dict with self-documenting code, C/C++ headers, enums, etc.
        func_name : str
            Name of the generated function (only used when minimal=False)
        jac_mode : str
            'symbolic' or 'autodiff' (only used when minimal=False; autodiff requires C++ or CUDA)
        """
        func, jac_expr, indices = self.solver_functions(solve_vars, time_dependent, return_jac=jac)
        if self._intermediates and (minimal or jac_mode != "symbolic" or not jac):
            raise NotImplementedError("intermediates are supported only by full symbolic-Jacobian code generation")

        if minimal:
            return self._generate_minimal(func, jac_expr, indices, language, jac, do_cse)
        else:
            return self._generate_full(func, jac_expr, indices, language, do_cse, func_name, jac_mode, time_dependent)

    def _generate_minimal(self, func, jac, indices, language, has_jac, do_cse):
        """Original generate_code behavior: return a bare code string."""
        func, jac = sanitize_symbols(func), sanitize_symbols(jac)

        from jaco.codegen.printers import (
            JacoCCodePrinter, JacoCppCodePrinter, JacoCudaCodePrinter,
            JacoFCodePrinter, JacoPythonCodePrinter, JacoJuliaCodePrinter,
        )

        match language.lower():
            case "fortran": code_printer = JacoFCodePrinter()
            case "c": code_printer = JacoCCodePrinter()
            case "c++": code_printer = JacoCppCodePrinter()
            case "cuda": code_printer = JacoCudaCodePrinter()
            case "python": code_printer = JacoPythonCodePrinter()
            case "julia": code_printer = JacoJuliaCodePrinter()

        def printer(x):
            return code_printer.doprint(x)

        codeblocks = []

        header = "Computes the RHS function "
        if has_jac:
            header += "and Jacobian "
        header += f"to solve for {list(indices.keys())}\n\n"
        header += (
            "This code was auto-generated by jaco v" + version("jaco")
            + " and is not intended to be modified or maintained by human beings.\n\n"
        )
        header += "INDEX CONVENTION: " + " ".join(f"({i}: {s})" for s, i in indices.items()) + "\n"
        header = printer(Comment(header))
        codeblocks.append(header)

        if do_cse:
            cse, (func, jac) = sp.cse((sp.Matrix(func), sp.Matrix(jac)))
            block = [printer(Assignment(*expr)) for expr in cse]
            codeblocks.append(" \n".join(block))

        n = len(func)
        if language.lower() in ("python", "julia"):
            codeblocks.append("\n".join(f"rhs_result[{i}] = {printer(func[i])}" for i in range(n)))
            if has_jac:
                codeblocks.append("\n".join(
                    f"jac_result[{i},{j}] = {printer(jac[i, j])}" for i in range(n) for j in range(n)))
        else:
            rhs_result = sp.MatrixSymbol("rhs_result", n, 1)
            codeblocks.append(printer(Assignment(rhs_result, func)))
            if has_jac:
                jac_result = sp.MatrixSymbol("jac_result", n, n)
                codeblocks.append(printer(Assignment(jac_result, jac)))

        code = "\n\n".join(codeblocks)

        table_preamble = ""
        match language.lower():
            case "c": table_preamble = code_printer.get_table_declarations_c()
            case "c++": table_preamble = code_printer.get_table_declarations_cpp()
            case "cuda": table_preamble = code_printer.get_table_declarations_cuda()
            case "fortran": table_preamble = code_printer.get_table_declarations_fortran()
            case "python": table_preamble = code_printer.get_table_declarations_python()
            case "julia": table_preamble = code_printer.get_table_declarations_julia()
        if table_preamble:
            code = table_preamble + "\n\n" + code

        return code

    def _parameter_docs(self, param_syms, time_dependent):
        """sanitized name -> Parameter for each parameter of the generated code. With species declared, a parameter
        that is not declared (by the core, the network, or implied by the species and the time-dependent variables)
        raises."""
        from .declarations import implied_parameters, declared_parameter_names, Species
        kinds = getattr(self, 'species_kinds', {})
        species = {s: Species(s, k) for s, k in kinds.items()}
        implied = {p.name: p for p in implied_parameters(species, time_dependent)}
        declared = declared_parameter_names({**implied, **self.declared_parameters()})  # explicit declarations win
        undeclared = [str(p) for p in param_syms if str(p) not in declared]
        if kinds and undeclared:
            raise ValueError(f"undeclared symbols {undeclared}: declare them as Parameters or species of the model")
        return {str(p): declared[str(p)] for p in param_syms if str(p) in declared}

    def _generate_full(self, func, jac, indices, language, do_cse, func_name, jac_mode, time_dependent=()):
        """Generate self-documenting code with named variables, split rhs/jac, enums, and headers."""
        from jaco.codegen.printers import (
            JacoCCodePrinter, JacoCudaCodePrinter,
            JacoPythonCodePrinter, JacoJuliaCodePrinter,
        )

        lang = language.lower()
        n_vars = len(indices)

        func_mat = sanitize_symbols(sp.Matrix(func))
        jac_mat = sanitize_symbols(sp.Matrix(jac).reshape(n_vars, n_vars))

        var_names = [sanitize_name(str(s)) for s in indices.keys()]
        var_name_set = set(var_names)
        prelude = [(sanitize_symbols(w), sanitize_symbols(W)) for w, W in self._intermediate_prelude]
        local_names = {str(w) for w, _ in prelude}
        all_syms = func_mat.free_symbols | jac_mat.free_symbols
        for _, W in prelude:
            all_syms |= W.free_symbols
        param_syms = sorted([s for s in all_syms if str(s) not in var_name_set | local_names], key=str)

        match lang:
            case "cuda": printer = JacoCudaCodePrinter()
            case "python": printer = JacoPythonCodePrinter()
            case "julia": printer = JacoJuliaCodePrinter()
            case _: printer = JacoCCodePrinter()

        from .interpolation import tables_in
        self._tables = tables_in([func_mat, jac_mat] + [W for _, W in prelude])  # 2D/3D tables the code reads

        if jac_mode == "autodiff":
            if lang == "c":
                raise ValueError("autodiff jac_mode requires C++ or CUDA (not C)")
            code = self._gen_autodiff_code(func_mat, var_names, param_syms, printer, do_cse, lang, func_name)
        else:
            code = self._gen_symbolic_code(func_mat, jac_mat, var_names, param_syms, printer, do_cse, lang, func_name,
                                           prelude)

        result = {"code": code, "func_name": func_name}

        outputs, header_params, meta = [], list(param_syms), None
        if lang == "c":  # printed with the same printer, so that jaco_interp.h declares the 1D tables they read
            result["outputs_code"], out_params, out_tables, outputs = self._gen_outputs(var_names, printer, func_name)
            meta = self._solver_metadata(indices, time_dependent)
            totals = {sp.Symbol(b["total_param"]) for b in meta["budgets"] if b["total_param"]}
            header_params = sorted(set(param_syms) | out_params | totals, key=str)
            self._tables = {**self._tables, **out_tables}
            result["budgets"] = [b["name"] for b in meta["budgets"]]
            result["unbounded"] = meta["unbounded"]

        match lang:
            case "cuda": result["interp_header"] = printer.get_table_declarations_cuda()
            case "python" | "julia": pass
            case _: result["interp_header"] = printer.get_table_declarations_c()

        if lang not in ("python", "julia"):
            result["header"] = self._gen_header(func_name, var_names, header_params, n_vars, lang,
                                                self._parameter_docs(header_params, time_dependent), outputs, meta)

        result["var_names"] = var_names
        result["output_names"] = [o[0] for o in outputs]
        result["param_names"] = [str(p) for p in header_params]
        result["discarded"] = dict(getattr(self, "_discarded", {}))
        result["n_vars"] = n_vars
        result["n_params"] = len(header_params)
        result["language"] = language

        if lang == "c":
            result["eos_code"] = self._gen_eos(var_names, printer)

        if self._tables:
            result["tables"] = self._tables

        return result

    def _gen_symbolic_code(self, func_mat, jac_mat, var_names, param_syms, printer, cse, lang, func_name, prelude=()):
        """Generate code string with explicit symbolic Jacobian; prelude is the ordered (symbol, expression) list of
        intermediates and their derivatives."""
        is_scripting = lang in ("python", "julia")
        n_vars = len(var_names)

        if cse:
            cse_exprs, (func_cse, jac_cse) = sp.cse((func_mat, jac_mat))
        else:
            cse_exprs, func_cse, jac_cse = [], func_mat, jac_mat

        if is_scripting:
            ind, comment, semi = "    ", "#", ""
        else:
            ind, comment, semi = "   ", "//", ";"

        jidx = (lambda i, j: f"jac[IDX_{i}, IDX_{j}]") if lang == "julia" \
            else (lambda i, j: f"jac[IDX_{i}][IDX_{j}]")

        lines = []
        lines.append(f"{ind}{comment} Solve variables")
        for var in var_names:
            if is_scripting:
                lines.append(f"{ind}{var} = X[IDX_{var}]")
            elif lang == "c":
                lines.append(f"{ind}const double {var} = vars->{var};")
            else:
                lines.append(f"{ind}const double {var} = X[IDX_{var}];")

        lines.append(f"{ind}{comment} Parameters")
        for p in param_syms:
            if is_scripting:
                lines.append(f"{ind}{p} = params[PARAM_{p}]")
            elif lang == "c":
                lines.append(f"{ind}const double {p} = params->{p};")
            else:
                lines.append(f"{ind}const double {p} = params[PARAM_{p}];")
        lines.append("")

        if prelude:
            lines.append(f"{ind}{comment} Intermediates and their derivatives")
            lines += self._prelude_lines(prelude, printer, "" if is_scripting else "const double ", semi, ind, cse)
            lines.append("")

        for sym, expr in cse_exprs:
            if is_scripting:
                lines.append(f"{ind}{printer.doprint(sym)} = {printer.doprint(expr)}")
            else:
                lines.append(f"{ind}const double {printer.doprint(sym)} = {printer.doprint(expr)};")
        lines.append("")

        for i, var in enumerate(var_names):
            if lang == "c":
                lines.append(f"{ind}rhs->{var} = {printer.doprint(func_cse[i])}{semi}")
            else:
                lines.append(f"{ind}rhs[IDX_{var}] = {printer.doprint(func_cse[i])}{semi}")
        lines.append("")

        for i, vi in enumerate(var_names):
            for j, vj in enumerate(var_names):
                lines.append(f"{ind}{jidx(vi, vj)} = {printer.doprint(jac_cse[i, j])}{semi}  {comment} d(rhs_{vi})/d({vj})")

        body = "\n".join(lines)
        return self._wrap_source(body, func_name, lang, var_names, param_syms, n_vars, printer)

    def _gen_outputs(self, var_names, printer, func_name):
        """C source of microphysics_outputs(): the outputs (see _reduced_outputs) at a state, without derivatives,
        reading only the intermediates they need. Returns (code, parameter symbols read, 2D/3D tables read,
        [(name, units, doc)])."""
        from .interpolation import tables_in
        outs = [(name, sanitize_symbols(sp.sympify(e)), units, doc) for name, e, units, doc in self._outputs]
        need = set().union(*[e.free_symbols for _, e, _, _ in outs])
        used = []
        for w, W in reversed([(sanitize_symbols(w), sanitize_symbols(W)) for w, W in self._intermediates]):
            if w in need:
                used.append((w, W))
                need |= W.free_symbols
        used.reverse()
        local = {str(w) for w, _ in used}
        reads = {s for s in need if str(s) not in local}
        params = sorted([s for s in reads if str(s) not in set(var_names)], key=str)
        exprs = [e for _, e, _, _ in outs]
        tables = tables_in(exprs + [W for _, W in used])

        lines = [f"   const double {v} = vars->{v};" for v in var_names if sp.Symbol(v) in reads]
        lines += [f"   const double {p} = params->{p};" for p in params]
        if used:
            lines += self._prelude_lines(used, printer, "const double ", ";", "   ")
        if exprs:
            tmps, exprs = sp.cse(exprs)
            lines += [f"   const double {printer.doprint(t)} = {printer.doprint(e)};" for t, e in tmps]
        lines += [f"   out->{name} = {printer.doprint(e)};" for (name, _, _, _), e in zip(outs, exprs)]
        includes = f'#include <math.h>\n#include "{func_name}.h"\n#include "jaco_interp.h"\n'
        if tables:
            includes += '#include "jaco_tables.h"\n'
        code = (f"/* Generated by jaco codegen. The outputs at a state, no derivatives: evaluated at the converged state,\n"
                f"   Delta_t times each is its integral over the backward-Euler step. */\n{includes}\n"
                f"void microphysics_outputs(const SolveVars *vars, const Params *params, Outputs *out) {{\n"
                f"   (void)vars; (void)params; (void)out;\n" + "".join(l + "\n" for l in lines) + "}\n")
        return code, set(params), tables, [(name, units, doc) for name, _, units, doc in outs]

    @staticmethod
    def _prelude_lines(prelude, printer, decl, semi, ind, cse=True):
        """Assignments for an ordered (symbol, expression) list, with common subexpressions eliminated within each run
        of entries that only refer to symbols assigned before it (an intermediate and its derivatives)."""
        lines, chunk, defined = [], [], set()

        def flush(k):
            if not chunk:
                return
            exprs = [e for _, e in chunk]
            if cse:
                tmps, exprs = sp.cse(exprs, symbols=sp.numbered_symbols(f"p{k}_"))
            else:
                tmps = []
            for t, e in tmps:
                lines.append(f"{ind}{decl}{printer.doprint(t)} = {printer.doprint(e)}{semi}")
            for (w, _), e in zip(chunk, exprs):
                lines.append(f"{ind}{decl}{printer.doprint(w)} = {printer.doprint(e)}{semi}")
            defined.update(w for w, _ in chunk)
            chunk.clear()

        names = {w for w, _ in prelude}
        for k, (w, W) in enumerate(prelude):
            if (W.free_symbols & names) - defined:
                flush(k)
            chunk.append((w, W))
        flush(len(prelude))
        return lines

    def _gen_autodiff_code(self, func_mat, var_names, param_syms, printer, cse, lang, func_name):
        """Generate code string with forward-mode autodiff Jacobian."""
        n_vars = len(var_names)
        device = "__device__ " if lang == "cuda" else ""

        if cse:
            cse_exprs, (func_cse,) = sp.cse((func_mat,))
        else:
            cse_exprs, func_cse = [], func_mat

        rhs_lines = []
        rhs_lines.append("   // Solve variables")
        for var in var_names:
            rhs_lines.append(f"   const Scalar {var} = X[IDX_{var}];")
        rhs_lines.append("   // Parameters")
        for p in param_syms:
            rhs_lines.append(f"   const Scalar {p} = params[PARAM_{p}];")
        rhs_lines.append("")
        for sym, expr in cse_exprs:
            rhs_lines.append(f"   const Scalar {printer.doprint(sym)} = {printer.doprint(expr)};")
        rhs_lines.append("")
        for i, var in enumerate(var_names):
            rhs_lines.append(f"   rhs[IDX_{var}] = {printer.doprint(func_cse[i])};")
        rhs_body = "\n".join(rhs_lines)

        math_include = "#include <math.h>" if lang == "cuda" else "#include <cmath>"
        return f"""{math_include}
#include "{func_name}.h"
#include "jaco_interp.h"
#include "jaco_dual.h"

template <typename Scalar>
{device}void {func_name}_rhs(const Scalar* X, const Scalar* params, Scalar* rhs) {{
{rhs_body}
}}

template {device}void {func_name}_rhs<double>(const double*, const double*, double*);

{device}void {func_name}(const double* X, const double* params, double* rhs, double jac[{n_vars}][{n_vars}]) {{
   {func_name}_rhs(X, params, rhs);

   dual X_d[N_VARS], params_d[N_PARAMS], rhs_d[N_VARS];
   for (int i = 0; i < N_PARAMS; i++) params_d[i] = dual(params[i]);
   for (int col = 0; col < N_VARS; col++) {{
      for (int i = 0; i < N_VARS; i++) X_d[i] = dual(X[i], i == col ? 1.0 : 0.0);
      {func_name}_rhs(X_d, params_d, rhs_d);
      for (int i = 0; i < N_VARS; i++) jac[i][col] = rhs_d[i].dot;
   }}
}}
"""

    def _wrap_source(self, body, func_name, lang, var_names, param_syms, n_vars, printer):
        """Wrap a function body with language-appropriate boilerplate."""
        if lang == "python":
            preamble = printer.get_table_declarations_python() if printer else ""
            idx_lines = [f"IDX_{v} = {i}" for i, v in enumerate(var_names)]
            idx_lines += [f"PARAM_{p} = {i}" for i, p in enumerate(param_syms)]
            imports = "import math"
            if preamble:
                imports += "\nimport numpy as np"
            return f"""{imports}
{preamble}

N_VARS = {n_vars}
N_PARAMS = {len(param_syms)}
{chr(10).join(idx_lines)}

def {func_name}(X, params, rhs, jac):
{body}
"""
        elif lang == "julia":
            preamble = printer.get_table_declarations_julia() if printer else ""
            idx_lines = [f"const IDX_{v} = {i + 1}" for i, v in enumerate(var_names)]
            idx_lines += [f"const PARAM_{p} = {i + 1}" for i, p in enumerate(param_syms)]
            return f"""{preamble}

const N_VARS = {n_vars}
const N_PARAMS = {len(param_syms)}
{chr(10).join(idx_lines)}

function {func_name}(X, params, rhs, jac)
{body}
end
"""
        else:
            if lang == "c":
                c_sig = f"void {func_name}(const SolveVars *vars, const Params *params, SolveVars *rhs, double jac[N_VARS][N_VARS])"
                includes = f'#include <math.h>\n#include "{func_name}.h"\n#include "jaco_interp.h"\n'
                if self._tables:
                    includes += '#include "jaco_tables.h"\n'
                return f'{includes}\n{c_sig} {{\n{body}\n}}\n'
            else:
                c_sig = f"void {func_name}(const double* X, const double* params, double* rhs, double jac[N_VARS][N_VARS])"
                if lang == "cuda":
                    return f'#include <math.h>\n#include "{func_name}.h"\n#include "jaco_interp.h"\n\n__device__ {c_sig} {{\n{body}\n}}\n'
                else:
                    return f'#include <cmath>\n#include "{func_name}.h"\n#include "jaco_interp.h"\n\n{c_sig} {{\n{body}\n}}\n'

    def _gen_header(self, func_name, var_names, param_syms, n_vars, lang, param_docs=None, outputs=(), meta=None):
        """Generate C/C++/CUDA header content with enums, structs, and declarations. JACO_HAS_VAR_<name> and
        JACO_HAS_PARAM_<name> let host code fill each field under #ifdef; param_docs (name -> Parameter) annotate the
        Params fields. For C, outputs [(name, units, doc)] declare the Outputs union and microphysics_outputs(), and
        meta (see _solver_metadata) becomes the solver's metadata macros."""
        is_cuda = lang == "cuda"
        is_c = lang == "c"
        device = "__device__ " if is_cuda else ""
        param_names = [str(p) for p in param_syms]
        param_docs = param_docs or {}

        def field_comment(p):
            d = param_docs.get(p)
            if d is None:
                return ""
            text = " ".join(t for t in (d.doc, d.units and f"[{d.units}]") if t)
            return f"  /* {text} */" if text else ""

        lines = ["#pragma once", ""]
        lines += [f"#define JACO_HAS_VAR_{v}" for v in var_names]
        lines += [f"#define JACO_HAS_PARAM_{p}" for p in param_names]
        lines.append("#define JACO_PARAM_NAMES {" + ", ".join(f'"{p}"' for p in param_names) + "}")
        lines.append("")
        var_entries = ", ".join(f"IDX_{v} = {i}" for i, v in enumerate(var_names))
        lines.append(f"enum SolveVarIndex {{ {var_entries}, N_VARS = {n_vars} }};")
        param_entries = ", ".join(f"PARAM_{p} = {i}" for i, p in enumerate(param_names))
        lines.append(f"enum ParamIndex {{ {param_entries}, N_PARAMS = {len(param_names)} }};")
        lines.append("")

        if is_c:
            lines.append("typedef union {")
            lines.append("    struct {")
            for v in var_names:
                lines.append(f"        double {v};")
            lines.append("    };")
            lines.append(f"    double data[{n_vars}];")
            lines.append("} SolveVars;")
            lines.append("")
            lines.append("typedef union {")
            lines.append("    struct {")
            for p in param_names:
                lines.append(f"        double {p};{field_comment(p)}")
            lines.append("    };")
            lines.append(f"    double data[{len(param_names)}];")
            lines.append("} Params;")
        else:
            lines.append(f"struct SolveVars {{")
            for v in var_names:
                lines.append(f"    double {v};")
            lines.append(f"    {device}const double* data() const {{ return &{var_names[0]}; }}")
            lines.append(f"    {device}double* data() {{ return &{var_names[0]}; }}")
            lines.append("};")
            lines.append("")
            lines.append(f"struct Params {{")
            for p in param_names:
                lines.append(f"    double {p};{field_comment(p)}")
            lines.append(f"    {device}const double* data() const {{ return &{param_names[0]}; }}")
            lines.append("};")
        lines.append("")

        if is_c:
            ptr_sig = f"void {func_name}(const SolveVars *vars, const Params *params, SolveVars *rhs, double jac[N_VARS][N_VARS])"
        else:
            ptr_sig = f"void {func_name}(const double* X, const double* params, double* rhs, double jac[N_VARS][N_VARS])"
        lines.append(f"__device__ {ptr_sig};" if is_cuda else f"{ptr_sig};")
        lines.append("")

        if is_c:
            lines += self._outputs_header(outputs)
            if meta is not None:
                lines += self._metadata_header(meta)
            constants = [(p, param_docs[p].default) for p in param_names if p in param_docs and param_docs[p].constant]
            if constants:
                lines += ["/* Constants of the run, which the host sets once from its own configuration instead of from the",
                          "   cell: {name, PARAM_ index, default} */",
                          f"#define JACO_N_CONSTANTS {len(constants)}",
                          "#define JACO_CONSTANTS_INIT { \\"]
                lines += [f'    {{"{p}", PARAM_{p}, {float(v)!r}}}, \\' for p, v in constants]
                lines += ["}", ""]

        if not is_c:
            lines.append("// Convenience overload: accepts SolveVars/Params structs directly")
            lines.append(f"{device}inline void {func_name}(const SolveVars& X, const Params& params, SolveVars& rhs, double jac[N_VARS][N_VARS]) {{")
            lines.append(f"    {func_name}(X.data(), params.data(), rhs.data(), jac);")
            lines.append("}")
            lines.append("")

        return "\n".join(lines)

    @staticmethod
    def _outputs_header(outputs):
        """Header lines declaring the Outputs union (named fields + data[], like SolveVars), IDX_OUT_<name>, N_OUTPUTS,
        JACO_HAS_OUTPUT_<name> and microphysics_outputs()"""
        n = len(outputs)
        lines = ["/* Outputs: quantities microphysics_outputs() evaluates at a state, without derivatives. At the converged",
                 "   state Delta_t times each is its integral over the backward-Euler step, so the host applies it directly. */"]
        if n:
            lines.append("#define JACO_HAS_OUTPUTS")
            lines += [f"#define JACO_HAS_OUTPUT_{name}" for name, _, _ in outputs]
            lines.append("#define JACO_OUTPUT_NAMES {" + ", ".join(f'"{name}"' for name, _, _ in outputs) + "}")
            lines.append("#define JACO_OUTPUT_UNITS {" + ", ".join(f'"{units}"' for _, units, _ in outputs) + "}")
            entries = ", ".join(f"IDX_OUT_{name} = {i}" for i, (name, _, _) in enumerate(outputs))
            lines.append(f"enum OutputIndex {{ {entries}, N_OUTPUTS = {n} }};")
            lines.append("typedef union {")
            lines.append("    struct {")
            for name, units, doc in outputs:
                text = " ".join(t for t in (doc, units and f"[{units}]") if t)
                lines.append(f"        double {name};" + (f"  /* {text} */" if text else ""))
            lines.append("    };")
            lines.append(f"    double data[{n}];")
            lines.append("} Outputs;")
        else:
            lines.append("enum OutputIndex { N_OUTPUTS = 0 };")
            lines.append("typedef union { double data[1]; } Outputs; /* the model has no outputs */")
        lines.append("void microphysics_outputs(const SolveVars *vars, const Params *params, Outputs *out);")
        lines.append("")
        return lines

    @staticmethod
    def _metadata_header(meta):
        """Header lines with the solver metadata as initializer macros, in the layout jaco_solver.cc declares its tables
        with, so that the solver reads the model instead of assuming it"""
        def num(x):
            return repr(float(x))

        def macro(name, entries, indent="    "):
            return [f"#define {name} {{ \\"] + [f"{indent}{e}, \\" for e in entries] + ["}"]

        var = meta["variables"]
        names = [sanitize_name(v["name"]) for v in var]
        lines = ["/* Solver metadata. Per solve variable, in IDX_ order: backward-Euler term (1) or steady state (0), the",
                 "   floor, ceiling and scale of a species' abundance per H nucleus (u and T take their limits from the",
                 "   solver settings), charge. */",
                 "#define JACO_HAS_SOLVER_METADATA"]
        lines += [f"#define JACO_VAR_TIME_DEPENDENT_{n}" for n, v in zip(names, var) if v["td"]]
        lines.append("#define JACO_VAR_TIME_DEPENDENT_INIT {" + ", ".join(str(int(v["td"])) for v in var) + "}")
        lines.append("#define JACO_VAR_FLOOR_INIT {" + ", ".join(num(v["floor"]) for v in var) + "}")
        lines.append("#define JACO_VAR_CEILING_INIT {" + ", ".join(num(v["ceiling"]) for v in var) + "}")
        lines.append("#define JACO_VAR_SCALE_INIT {" + ", ".join(num(v["scale"]) for v in var) + "}")
        lines.append("#define JACO_VAR_CHARGE_INIT {" + ", ".join(str(v["charge"]) for v in var) + "}")
        lines.append("/* kind of each variable: JACO_KIND_ENERGY (u), _GAS_TEMPERATURE (T), _SPECIES (a material or trace "
                     "abundance), _RADIATION (a band, per H nucleus), _TEMPERATURE (determined by the steady state of its row, "
                     "e.g. the dust's) */")
        lines.append("#define JACO_KIND_ENERGY 0\n#define JACO_KIND_GAS_TEMPERATURE 1\n#define JACO_KIND_SPECIES 2\n"
                     "#define JACO_KIND_RADIATION 3\n#define JACO_KIND_TEMPERATURE 4")
        kinds = {"energy": "JACO_KIND_ENERGY", "gas temperature": "JACO_KIND_GAS_TEMPERATURE", "species": "JACO_KIND_SPECIES",
                 "radiation": "JACO_KIND_RADIATION", "temperature": "JACO_KIND_TEMPERATURE"}
        lines.append("#define JACO_VAR_KIND_INIT {" + ", ".join(kinds[v["kind"]] for v in var) + "}")
        lines.append("/* PARAM_ index of each variable's start-of-step value (-1: none; T's is u_initial) */")
        lines.append("#define JACO_VAR_INITIAL_PARAM_INIT {"
                     + ", ".join(f"PARAM_{v['initial']}" if v["initial"] else "-1" for v in var) + "}")
        td = [(n, v["initial"]) for n, v in zip(names, var) if v["td"] and v["name"].startswith("x_")]
        lines.append("/* Time-dependent species: {IDX_ of the species, PARAM_ of its start-of-step value} */")
        lines.append(f"#define JACO_N_TD_SPECIES {len(td)}")
        lines += macro("JACO_TD_SPECIES_INIT", [f"{{IDX_{n}, PARAM_{p}}}" for n, p in td] or ["{-1, -1} /* none */"])
        budgets = meta["budgets"]
        maxterms = max([len(b["terms"]) for b in budgets] + [1])
        lines.append("/* Budgets of the eliminated abundances that are affine in the solve variables:")
        lines.append("   total - sum_t w[t] x[k[t]] >= 0, as {total, total PARAM_ index or -1 for the constant, nterm, {IDX_...},")
        lines.append("   {w...}} */")
        if meta["unbounded"]:
            lines.append(f"/* Eliminated abundances not affine in the solve variables (no solver budget): "
                         f"{', '.join(meta['unbounded'])} */")
        lines.append(f"#define JACO_N_BUDGETS {len(budgets)}")
        lines.append(f"#define JACO_BUDGET_MAX_TERMS {maxterms}")
        entries = []
        for b in budgets:
            ks = ", ".join(f"IDX_{n}" for n, _ in b["terms"])
            ws = ", ".join(num(w) for _, w in b["terms"])
            tp = f"PARAM_{b['total_param']}" if b["total_param"] else "-1"
            entries.append(f"{{{num(b['total'])}, {tp}, {len(b['terms'])}, {{{ks}}}, {{{ws}}}}} /* {b['name']} */")
        lines += macro("JACO_BUDGETS_INIT", entries or ["{0.0, -1, 0, {0}, {0.0}} /* none */"])
        lines.append("")
        return lines

    def _gen_eos(self, var_names, printer):
        """Generate C code for jaco EOS functions.

        Produces:
          - jaco_eos_pressure(sv, pr)  — P = sum(n_s * k_B * T) in CGS
          - jaco_T_to_u(T, pr, *cv)   — specific internal energy u(T) in CGS, with cv output
          - jaco_u_to_T(u, pr)         — Newton-Raphson inversion of u(T)
          - jaco_electron_abundance(sv, pr)       — free electrons per H nucleus, as the rates use them
          - jaco_fixed_electron_abundance(sv, pr) — the part of it not on solved species

        Rewrites species number densities n_s as n_Htot * x_s so the expression
        uses quantities that exist in the SolveVars/Params structs.
        Returns the full file content as a string.
        """
        from .eos.eos import k_B_cgs, EOS
        from .symbols import T as T_sym

        species = self.chemical_species
        eos = EOS(species) if species else None

        var_name_set = set(var_names)

        def _unpack_syms(syms, src_sv="sv", src_pr="pr", skip=frozenset()):
            """Generate local variable declarations unpacking symbols from structs.
            If src_sv is None, all symbols are read from src_pr."""
            decls = []
            for s in sorted(syms, key=str):
                name = sanitize_name(str(s))
                if name in skip:
                    continue
                if src_sv is not None and name in var_name_set:
                    decls.append(f'    const double {name} = {src_sv}->{name};')
                else:
                    decls.append(f'    const double {name} = {src_pr}->{name};')
            return decls

        def _rewrite_for_abundances(expr):
            """Substitute n_(s) -> n_Htot * x_(s), then apply reduction substitutions
            (steady-state elimination, charge neutrality, atom conservation) so the
            expression only references symbols that exist in SolveVars/Params."""
            subs = {n_(s): n_Htot * x_(s) for s in species} if species else {}
            expr = expr.subs(subs)
            for sym, sub in getattr(self, '_reduction_substitutions', []):
                expr = expr.subs(sym, sub)
            return expr

        inter = [(sanitize_symbols(w), sanitize_symbols(W)) for w, W in getattr(self, '_intermediates', [])]
        inter_names = {str(w) for w, _ in inter}

        def _with_intermediates(syms):
            """(symbols to unpack, intermediate assignments) for an expression with free symbols syms: the
            intermediates up to the last one it reads (those after it, e.g. an optically-thick limit's heat sum, would
            only cost time)"""
            if not {str(s) for s in syms} & inter_names:
                return set(syms), []
            last = max(k for k, (w, _) in enumerate(inter) if str(w) in {str(s) for s in syms})
            used = inter[:last + 1]
            syms = set(syms).union(*[W.free_symbols for _, W in used])
            syms = {s for s in syms if str(s) not in inter_names}
            return syms, self._prelude_lines(used, printer, "const double ", ";", "    ")

        lines = []
        lines.append('/* Generated by jaco codegen — EOS functions from species contributions. */')
        lines.append('#include "microphysics_func_jac.h"')
        lines.append('#include <math.h>')
        lines.append('#include <stdio.h>')
        lines.append('')

        # --- jaco_eos_pressure ---
        if not species:
            P_expr = n_Htot * x_("H") * k_B_cgs * T_sym
        else:
            P_expr = _rewrite_for_abundances(eos.pressure)
        P_code = printer.doprint(sanitize_symbols(P_expr))
        P_syms, P_inter = _with_intermediates(sanitize_symbols(P_expr).free_symbols)

        lines.append('double jaco_eos_pressure(const SolveVars *sv, const Params *pr) {')
        lines.extend(_unpack_syms(P_syms, skip={"T"}))
        lines.append('    const double T = sv->T;')
        lines.extend(P_inter)
        lines.append(f'    return {P_code};')
        lines.append('}')
        lines.append('')

        # --- jaco_T_to_u: u(T) and cv(T) ---
        if not species:
            # Monatomic ideal H: u = 3/2 k_B T / m_H, cv = 3/2 k_B / m_H
            m_H = species_mass("H")
            u_expr = sp.Rational(3, 2) * k_B_cgs * T_sym / m_H
            cv_expr = sp.Rational(3, 2) * k_B_cgs / m_H
        else:
            u_expr = _rewrite_for_abundances(eos.internal_energy)
            cv_expr = _rewrite_for_abundances(eos.heat_capacity)

        # Apply CSE for potentially complex expressions (e.g. H2 partition function)
        cse_pairs, reduced = sp.cse(sanitize_symbols([u_expr, cv_expr]))
        u_reduced = reduced[0]
        cv_reduced = reduced[1]

        u_syms, u_inter = _with_intermediates(sanitize_symbols(u_expr).free_symbols
                                              | sanitize_symbols(cv_expr).free_symbols)
        lines.append('double jaco_T_to_u(double T, const SolveVars *sv, const Params *pr, double *cv_out) {')
        lines.extend(_unpack_syms(u_syms, skip={"T"}))
        lines.extend(u_inter)
        for sym, expr in cse_pairs:
            lines.append(f'    const double {printer.doprint(sym)} = {printer.doprint(expr)};')
        lines.append(f'    if (cv_out) {{ *cv_out = {printer.doprint(cv_reduced)}; }}')
        lines.append(f'    return {printer.doprint(u_reduced)};')
        lines.append('}')
        lines.append('')

        # --- jaco_u_to_T: Newton-Raphson inversion ---
        lines.append('double jaco_u_to_T(double u, const SolveVars *sv, const Params *pr) {')
        lines.append('    double T = u * %.16e;' % (species_mass("H") / (1.5 * k_B_cgs)))
        lines.append('    double cv, du, T_lo = 1e-3, T_hi = 1e12;')
        lines.append('    for (int iter = 0; iter < 100; iter++) {')
        lines.append('        double u_of_T = jaco_T_to_u(T, sv, pr, &cv);')
        lines.append('        du = u_of_T - u;')
        lines.append('        if (fabs(du) < 1e-10 * fabs(u)) return T;')
        lines.append('        if (du > 0) T_hi = fmin(T_hi, T); else T_lo = fmax(T_lo, T);')
        lines.append('        double dT = -du / cv;')
        lines.append('        double T_new = T + dT;')
        lines.append('        if (T_new <= T_lo || T_new >= T_hi) T_new = sqrt(T_lo * T_hi);')
        lines.append('        T = T_new;')
        lines.append('    }')
        lines.append('    printf("jaco_u_to_T failed to converge: u=%g T=%g du=%g\\n", u, T, du);')
        lines.append('    return T;')
        lines.append('}')
        lines.append('')

        # --- free electrons: all of them, and those not on solved species ---
        x_e = _rewrite_for_abundances(x_("e-"))
        if x_("e-") in x_e.free_symbols and sanitize_name(str(x_("e-"))) not in var_name_set:
            x_e = sp.S.Zero  # no electrons in this model
        x_e_fixed = x_e
        if x_e != 0:
            for s in species:
                if s != "e-" and sanitize_name(str(x_(s))) in var_name_set:
                    x_e_fixed -= species_charge(s) * x_(s)
        for fname, expr, doc in (
            ("jaco_electron_abundance", x_e, "Free electrons per H nucleus, as the rates use them"),
            ("jaco_fixed_electron_abundance", x_e_fixed, "The part of jaco_electron_abundance not on solved species"),
        ):
            expr = sanitize_symbols(sp.sympify(expr))
            e_syms, e_inter = _with_intermediates(expr.free_symbols)
            lines.append(f'/* {doc} */')
            lines.append(f'double {fname}(const SolveVars *sv, const Params *pr) {{')
            lines.extend(_unpack_syms(e_syms, skip={"T"}))
            lines.append('    const double T = sv->T;')
            lines.append('    (void)T; (void)sv; (void)pr;')
            lines.extend(e_inter)
            lines.append(f'    return {printer.doprint(expr)};')
            lines.append('}')
            lines.append('')
        return '\n'.join(lines)
