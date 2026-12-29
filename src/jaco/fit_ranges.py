"""Declared validity ranges of fitted inputs, and blended regime switches.

A fit (a rate coefficient, a cooling function, a table) holds over a finite range of its inputs. Evaluated far outside
it, an exponential or a polynomial can run away to values or partials that make the solver's Jacobian singular. Where
a fit's input is limited for that reason, the limit is declared next to the fit:

    T_fit = fit_input(T, hi=1e5, source="Dove et al. 1987 via GA08 eq. 17", reason="no stated range; H2 absent above")

fit_input returns the limited input, built exactly as the hand-written Min/Max it stands for, and records the
declaration with its call site. The fit is then written in terms of the returned expression, so only that fit's input
is limited, not the process's other factors. ``valid`` records the range the fit's source states, which the applied
limit need not match.

The registry is global and filled when the code that builds an expression runs, whether at import or at model
construction, so caching of either cannot hide a declaration. A model's declarations are those whose expressions it
contains (ranges(model)); declarations with identical expressions cannot be told apart and are all listed.
``python -m jaco.fit_ranges <model>`` prints a model's declarations, and the generated header lists them in a comment.

jaco.check reports process rows whose sensitivity to a solve variable is implausibly large, the signature of a fit
extrapolated past its data. A finding is resolved by a fit_input limit or, where the steep dependence is physics, by
accept_extrapolation(process, variables, reason=...) next to the process.
"""

import sys
from dataclasses import dataclass, field, replace

import sympy as sp

from .math import logistic

__all__ = ["FitRange", "fit_input", "regime_switch", "ranges", "accept_extrapolation", "REGISTRY", "ACCEPTED"]

def _number(v):
    if v is None:
        return None
    try:
        return float(v)
    except (TypeError, ValueError):
        return str(v)


def _fmt(v):
    return "" if v is None else (f"{v:.6g}" if isinstance(v, float) else str(v))


@dataclass(frozen=True)
class FitRange:
    """One declaration.

    form "clamp": the input is evaluated at min(max(x, lo), hi), either bound optional; "offset": at x + lo, a soft
    floor of about lo with no kink; "switch": a logistic blend between two regimes, centred where the input is ``at``,
    ``width`` wide. valid: ((input, lo, hi), ...), the fit's validity range as its source states it (either bound None
    if not stated); it may name inputs other than the limited one."""

    input: str
    form: str
    lo: object
    hi: object
    source: str
    reason: str
    module: str
    function: str
    valid: tuple = ()
    at: object = None
    width: object = None
    arg: sp.Basic = field(default=None, repr=False)  # the input as an expression (a switch: its argument)
    key: sp.Basic = field(default=None, repr=False)  # the subexpression that marks the declaration in a model

    @property
    def site(self):
        return f"{self.module}.{self.function}"

    def applied(self):
        """The applied limit as text"""
        if self.form == "offset":
            return f"+ {_fmt(self.lo)} (soft floor)"
        if self.form == "switch":
            return f"switch at {_fmt(self.at)}, width {_fmt(self.width)}"
        if self.lo is not None and self.hi is not None:
            return f"[{_fmt(self.lo)}, {_fmt(self.hi)}]"
        return f">= {_fmt(self.lo)}" if self.lo is not None else f"<= {_fmt(self.hi)}"

    def stated(self):
        """The source's validity range as text ("" if it states none)"""
        return "; ".join(f"{name} {_fmt(lo) or '-inf'}..{_fmt(hi) or 'inf'}" for name, lo, hi in self.valid)

    def unenforced(self):
        """The stated bounds the applied limit does not enforce, as text"""
        out = []
        for name, vlo, vhi in self.valid:
            if name != self.input or self.form == "switch":
                out += [f"{name} {s} {_fmt(v)}" for s, v in ((">=", vlo), ("<=", vhi)) if v is not None]
                continue
            lo = self.lo if self.form == "clamp" else None  # x + lo enforces no bound of x
            hi = self.hi if self.form == "clamp" else None
            if vlo is not None and not (isinstance(lo, float) and lo >= vlo * (1 - 1e-9)):
                out.append(f"{name} >= {_fmt(vlo)}")
            if vhi is not None and not (isinstance(hi, float) and hi <= vhi * (1 + 1e-9)):
                out.append(f"{name} <= {_fmt(vhi)}")
        return out


REGISTRY = {}  # FitRange -> None: every declaration made so far, in order


def _caller(depth):
    f = sys._getframe(depth + 1)
    return f.f_globals.get("__name__", "?"), getattr(f.f_code, "co_qualname", f.f_code.co_name)


def _valid(valid, label):
    if valid is None:
        return ()
    if isinstance(valid, dict):
        return tuple((name, _number(lo), _number(hi)) for name, (lo, hi) in valid.items())
    lo, hi = valid
    return ((label, _number(lo), _number(hi)),)


def _check_text(source, reason):
    if not (isinstance(source, str) and source.strip() and isinstance(reason, str) and reason.strip()):
        raise ValueError("a fit range needs a source and a reason")


def fit_input(x, lo=None, hi=None, *, source, reason, valid=None, form="clamp", label=None):
    """x limited for evaluating a fit, recorded in the registry.

    Parameters
    ----------
    x: expression
        The fit's input: a solve variable, or any expression (a temperature, a column, psi = G_0 sqrt(T) / n_e, ...).
    lo, hi: number, optional
        form "clamp": min(max(x, lo), hi), either bound optional; form "offset": x + lo (hi must be None).
    source: str
        The fit's reference, "unknown" if none.
    reason: str
        Why the input is limited where it is.
    valid: (lo, hi) or dict, optional
        The fit's validity range as its source states it: (lo, hi) for x, or {input label: (lo, hi)} for several of the
        fit's inputs. A bound the source does not state is None.
    label: str, optional
        Name of the input in the tables (default str(x)).
    """
    _check_text(source, reason)
    if form == "clamp":
        if lo is None and hi is None:
            raise ValueError("a clamp needs lo or hi")
        out = x if lo is None else sp.Max(x, lo)
        out = out if hi is None else sp.Min(out, hi)
    elif form == "offset":
        if lo is None or hi is not None:
            raise ValueError("an offset takes lo only")
        out = x + lo
    else:
        raise ValueError(f"form must be 'clamp' or 'offset', not {form!r}")
    if out == x:
        raise ValueError(f"fit_input({x}, {lo}, {hi}) changes nothing")
    label = label or str(x)
    module, function = _caller(1)
    rec = FitRange(label, form, _number(lo), _number(hi), source, reason, module, function, _valid(valid, label),
                   arg=x, key=out)
    REGISTRY.setdefault(rec, None)
    return out


def _tanh(arg):
    """the tanh in logistic(arg), without the sign sympy pulls out of an odd function"""
    t = sp.tanh(arg / 2)
    return t if isinstance(t, sp.tanh) else -t


def regime_switch(arg, *, input, at, width, source, reason, depth=1):
    """logistic(arg), the weight of the regime where arg > 0, recorded in the registry; arg is the blend's argument as
    written, input/at/width describe it (the switch is at input = at, over about width). depth: stack frames between
    the declaring code and this call (2 from a helper that declares on its caller's behalf)."""
    _check_text(source, reason)
    out = logistic(arg)
    module, function = _caller(depth)
    rec = FitRange(input, "switch", None, None, source, reason, module, function, (), _number(at), _number(width),
                   arg=arg, key=_tanh(arg))
    REGISTRY.setdefault(rec, None)
    return out


# --------------------------------------------------------------------------- #
# attribution to a model
# --------------------------------------------------------------------------- #

def _coefficients(e):
    """term -> float coefficient of a sum"""
    return {t: float(c) for t, c in e.as_coefficients_dict().items()}


class _Finder:
    """Which declarations an expression contains, memoized over the distinct subexpressions of everything it is asked
    about.

    A key matches as itself; a sum, product, Min or Max key also as a subset of a larger one, as in sympy's has(). Two
    rewrites sympy makes on its own are followed: a number times a sum is distributed (0.5 (x + 1e-12) is
    0.5 x + 5e-13), so a sum key matches up to a constant factor; and a key built on a Dummy that is substituted later
    (a Newton step written in a dummy x_e) matches with the Dummy as a wildcard. Where a key is part of another's
    limit rather than of its input (Max(T, 100) in Min(Max(T, 100), 3e4)) it is not counted there."""

    def __init__(self, records):
        self.exact, self.by_type, self.scaled, self.wild, self.memo = {}, {}, {}, {}, {}
        for i, r in enumerate(records):
            key = r.key
            dummies = key.atoms(sp.Dummy)
            if dummies:
                pattern = key.xreplace({d: sp.Wild(f"w{k}") for k, d in enumerate(sorted(dummies, key=str))})
                consts = frozenset(a for a in key.args if a.is_Number) if key.is_Add else frozenset()
                self.wild.setdefault((pattern, consts), set()).add(i)
                continue
            self.exact.setdefault(key, set()).add(i)
            if isinstance(key, sp.core.operations.AssocOp):
                self.by_type.setdefault(key.func, []).append((frozenset(key.args), i))
            if key.is_Add:
                c = _coefficients(key)
                self.scaled.setdefault(frozenset(c), []).append((c, i))
        self.consumed = {}  # key -> indices of the records it contains outside its input
        for r in records:
            inner = {i for i, q in enumerate(records) if q.key != r.key and r.key.has(q.key) and not r.arg.has(q.key)}
            self.consumed.setdefault(r.key, set()).update(inner)

    def _direct(self, e):
        out = set(self.exact.get(e, ()))
        if e.func in self.by_type:
            args = set(e.args)
            out.update(i for a, i in self.by_type[e.func] if a <= args)
        if e.is_Add:
            if self.scaled:
                c = _coefficients(e)
                for k, i in self.scaled.get(frozenset(c), ()):
                    ratios = [c[t] / k[t] for t in k if k[t] != 0]
                    if ratios and all(abs(q / ratios[0] - 1) < 1e-12 for q in ratios):
                        out.add(i)
            for (pattern, consts), idx in self.wild.items():
                if consts <= set(e.args) and len(e.args) == len(pattern.args) and e.match(pattern) is not None:
                    out |= idx
        return out

    def __call__(self, expr):
        memo, top = self.memo, sp.sympify(expr)
        stack = [(top, False)]
        while stack:
            e, done = stack.pop()
            if e in memo:
                continue
            if done:
                got = set()
                for a in e.args:
                    got |= memo[a]
                got -= self.consumed.get(e, set())
                memo[e] = frozenset(got | self._direct(e))
            else:
                stack.append((e, True))
                stack.extend((a, False) for a in e.args if a not in memo)
        return memo[top]


def _places(model):
    """[(location, expression)] of what a model evaluates besides its intermediates; processes as assembled (rules
    applied)"""
    effective = model._effective()
    out = []
    for pid, p in zip(model.processes, effective):
        for key, eq in dict.items(p._network):
            if sp.sympify(eq.rhs) != 0:
                out.append((f"process '{pid}'", eq.rhs))
    out += [(f"fixed {s}", e) for s, e in model.fixed.items()]
    out += [(f"derived {s}", e) for s, e in model.derived.items()]
    if model.fixed_electrons is not None:
        out.append(("fixed electrons", model.fixed_electrons))
    out += [(f"output {o.name}", o.expr) for o in model.outputs if sp.sympify(o.expr) != 0]
    return out


@dataclass(frozen=True)
class Declared:
    """A declaration in a model: the range, the call sites that declare it and where the model evaluates it"""

    range: FitRange
    sites: tuple
    where: tuple


def _locate(model, records, through_intermediates):
    """location -> indices of the records whose keys its expression contains"""
    find = _Finder(records)
    found = {}
    for w, W in model.intermediates:
        got = find(W)
        if through_intermediates:
            find.exact[w] = set(got)  # an expression reading w contains what W does
        if got:
            found[f"intermediate {w}"] = got
    for loc, e in _places(model):
        got = find(e)
        if got:
            found.setdefault(loc, set()).update(got)
    return found


def ranges(model, grouped=True, through_intermediates=False):
    """[Declared] of the registered declarations a model contains, in registry order. where: the process ids,
    intermediates, fixed species, derived parameters and outputs whose expressions contain it (through_intermediates:
    also those that read an intermediate that does). grouped: declarations that differ only in their call site or their
    expressions (one call site applied to different arguments) are merged, with arg and key None."""
    records = list(REGISTRY)
    found = _locate(model, records, through_intermediates)
    out = {}
    for i, r in enumerate(records):
        where = {loc for loc, got in found.items() if i in got}
        if where:
            k = replace(r, module="", function="", arg=None, key=None) if grouped else r
            sites, w = out.setdefault(k, (set(), set()))
            sites.add(r.site)
            w.update(where)
    return [Declared(r, tuple(sorted(sites)), tuple(sorted(w))) for r, (sites, w) in out.items()]


# --------------------------------------------------------------------------- #
# tables
# --------------------------------------------------------------------------- #

def _sorted(declared):
    """In an order that does not depend on what else was imported"""
    return sorted(declared, key=lambda d: (d.range.input, d.range.form, _fmt(d.range.lo), _fmt(d.range.hi),
                                           _fmt(d.range.at), d.range.source, d.range.reason))


def _processes(where):
    procs = [w.removeprefix("process ").strip("'") for w in where if w.startswith("process ")]
    return procs or list(where)


def table(model, name=None):
    """The model's declarations as text, one block per declaration"""
    declared = _sorted(ranges(model))
    lines = [f"jaco fit ranges of {name or repr(model)}: {len(declared)} declarations"]
    for d in declared:
        r = d.range
        lines.append(f"\n{r.input}: {r.applied()}    [{r.source}]")
        lines.append(f"    reason: {r.reason}")
        if r.valid:
            lines.append(f"    stated range: {r.stated()}; not enforced: {', '.join(r.unenforced()) or '-'}")
        where = _processes(d.where)
        lines.append(f"    in: {'; '.join(where[:6])}" + (f" (+{len(where) - 6} more)" if len(where) > 6 else ""))
        lines.append(f"    declared at: {', '.join(d.sites)}")
    return "\n".join(lines)


def header_comment(model):
    """C comment lines listing the model's declarations, for the generated header ("" if it has none)"""
    declared = _sorted(ranges(model))
    if not declared:
        return ""
    lines = ["// jaco fit ranges: fitted inputs limited where their fits are evaluated, and blended regime switches",
             "// (python -m jaco.fit_ranges <model>; input, applied limit: source; reason; the source's stated range)"]
    for d in declared:
        r = d.range
        stated = f"; stated range {r.stated()}" if r.valid else ""
        lines.append(f"//   {r.input} {r.applied()}: {r.source}; {r.reason}{stated}")
    return "\n".join(lines) + "\n"


def main(argv=None):
    import argparse
    from importlib import import_module

    parser = argparse.ArgumentParser(description="List a jaco model's declared fit ranges")
    parser.add_argument("model", help="model name, i.e. a module jaco.models.<model> (e.g. starforge)")
    args = parser.parse_args(argv)
    from jaco.fit_ranges import table as table_  # the module the models register in, not __main__
    print(table_(import_module(f"jaco.models.{args.model}").make_model(), args.model))


# --------------------------------------------------------------------------- #
# accepted extrapolation
# --------------------------------------------------------------------------- #

ACCEPTED = {}  # process name -> {variable name or "*": reason}


def accept_extrapolation(process, variables="*", *, reason):
    """Declare that jaco.check's extrapolation finding for a process is accepted: its steep dependence on variables
    (a solve variable's name, e.g. "T" or "x_He+", a list of them, or "*" for all) is physics, not a fit extrapolated
    past its data. Made in the model source next to the process."""
    _check_text(process, reason)
    for v in [variables] if isinstance(variables, str) else variables:
        ACCEPTED.setdefault(process, {})[v] = reason


def occurrences(expr, records=None):
    """{subexpression: "input (source)"} of the declarations (by default all registered) found in expr"""
    records = list(REGISTRY) if records is None else records
    find = _Finder(records)
    out, seen, stack = {}, set(), [sp.sympify(expr)]
    while stack:
        e = stack.pop()
        if e in seen:
            continue
        seen.add(e)
        got = find._direct(e)
        if got:
            r = records[min(got)]
            out[e] = f"{r.input} ({r.source})"
        stack.extend(e.args)
    return out


if __name__ == "__main__":
    main()
