"""GIZMO's legacy cooling module as a jaco model, built from the starforge process library.

It reproduces cooling/cooling.cc, eos/eos.cc and cooling/simple_chemistry.cc in the COOL_LOW_TEMPERATURES +
SIMPLE_STEADYSTATE_CHEMISTRY + COOL_MOLECFRAC_NONEQM configuration term for term. Line numbers refer to cooling.cc at
gizmo_jaco_dev e5865f97. What separates it from STARFORGE (jaco.models.starforge):

- Clumping (rule): GIZMO clumps only the H2 formation/dissociation terms update_explicit_molecular_fraction multiplies by
  clumping_factor (2025-2075), which the GIZMO H2 network carries in its rates; every declared clumping factor is dropped.
- Density in the rates (rule): GIZMO's nHcgs = 0.76 rho/m_p in CoolingRate (1046) and simple_chemistry.cc, and rho/m_p
  in update_explicit_molecular_fraction (1985, written into the GIZMO H2 network), which are not the H density n_Htot.
- H2 network: update_explicit_molecular_fraction (1969-2148) transcribed: half-speed rates for its mass-fraction
  variable, n_crit weights from fixed mass fractions, its own H- estimate, no D channels; no heat of H2 formation or
  dissociation.
- Optically-thick limit: CoolingRate's slab cap (1438-1483) as starforge carries it, on the dust's radiation and every
  other radiative term, with the gas-dust exchange exempt, at GIZMO's mass per H nucleus (STARFORGE: 2.3 m_p); the
  same deviations from GIZMO (smooth minimum, opacity at the start-of-step temperature) as optically_thick.py lists.
- Free electrons: find_abundances_and_rates' metal budget (937-948), whose heavy-ion term is its cosmic-ray ionization
  of the neutrals; no explicit cosmic-ray ionization of H.
- C+, [CI] 609 um and CO cooling: Lambda_Metals_Neutral (1158-1176), [CI] weighted by the C+ fraction, HM79 CO with an
  LVG cap and CoolingRate's column (N_H_cool, the limited density gradient); carbon counted as atoms in the EOS and the
  metal-line tables. STARFORGE has the fine-structure lines of C+, C, O, Si+ and Fe+ from levels in statistical
  equilibrium with the CMB, on gas-phase abundances, and WJ18 CO.
- H2/HD cooling: colliders weighted by the fixed mass fractions X_H, Y_He, HD/H2 = min(0.00126, 4e-5 x_H0 / x_H2)
  (1177-1192).

- Metal lines: GIZMO's tables as GetCoolingRateWSpecies normalizes them (Mg, Si, Ca, Fe times f_refractory below
  1e5 K, COOL_TABLE_REFRACTORY_GASFRAC), and no nebular term, as GIZMO builds without RT_CHEM_PHOTOION; the RT models
  add the nebular term, the handover between them and the HII-front terms (starforge/legacy_metal_nebular.py).

Everything else is shared: KWH ionization balance and its cooling, gas-dust coupling, cosmic-ray heating, photoelectric
heating, CMB Compton cooling, the CMB-bath and high-temperature truncation factors and the PdV term.
"""

import sympy as sp
from jaco.model import Model, Rule
from ..starforge.starforge import (SOLVE_VARS, TIME_DEPENDENT, GIZMO_FAMILY, DERIVED, SHARED_SPECIES, shared_processes,
                                   pdv_work)
from ..starforge.gizmo_lowtemp import gizmo_carbon_cooling, gizmo_H2_cooling
from ..starforge.h2_chemistry.gizmo_network import GizmoH2Network
from ..starforge.metal_electrons import metal_electrons
from ..starforge.symbols import n_Htot, nH_gizmo_cooling, PARAMETERS, GIZMO_HYDROGEN_MASSFRAC
from ..starforge.dust_balance import with_dust_balance, dust_side_beyond_truncation, N_H_COOL
from ..starforge.optically_thick import with_optically_thick_cap
from ..starforge.legacy_metal_nebular import metal_line_cooling as legacy_metal_line_cooling, REFRACTORY_PARAMETER


def scaled_densities(factor, exclude=frozenset()):
    """Expression rule multiplying every number density (n_X, n_Htot) by factor, but those in exclude"""
    def rule(e):
        return e.xreplace({s: factor * s for s in e.free_symbols if str(s).startswith("n_") and s not in exclude})
    return rule


GIZMO_CLUMPING = Rule("GIZMO clumps only its H2 network", lambda p: p.unclumped())
GIZMO_DENSITY = Rule("GIZMO's nHcgs in the rates", lambda p: p.transformed(scaled_densities(nH_gizmo_cooling / n_Htot)),
                     exempt={"GIZMO H2 network"})


def make_model(dust_balance=True, optically_thick=True):
    """The STARFORGE_LEGACY model; dust_balance: the dust temperature solved from GIZMO's non-RT dust balance
    (starforge/dust_balance.py), else a parameter (for a model that supplies its own balance); optically_thick:
    CoolingRate's slab limit on the summed cooling (starforge/optically_thick.py), applied as in starforge to the
    dust's absorption and emission rather than to the gas-dust exchange, so it needs the dust balance. Without it the
    dust radiates optically thin at any depth and a collapsing core never heats above the dust's emission floor."""
    intermediates, fixed_electrons = metal_electrons(nH_gizmo_cooling)
    processes = [legacy_metal_line_cooling() if p.name == "Metal line cooling" else p for p in shared_processes()
                 if p.name != "Nebular forbidden-line cooling"]
    model = Model(
        processes + [gizmo_H2_cooling, gizmo_carbon_cooling, GizmoH2Network(), pdv_work],
        solve_vars=SOLVE_VARS,
        time_dependent=TIME_DEPENDENT,
        fixed={"C+": sp.S.Zero, "CO": sp.S.Zero},  # carbon counted as atoms in the EOS and metal-line tables
        derived=DERIVED,
        intermediates=intermediates,
        fixed_electrons=fixed_electrons,
        rules=[GIZMO_CLUMPING, GIZMO_DENSITY],
        parameters=[p for p in PARAMETERS if p.name != "f_neb"] + [N_H_COOL, REFRACTORY_PARAMETER],
        species=SHARED_SPECIES,
    )
    if not dust_balance:
        return model
    model = with_dust_balance(model, extra=[dust_side_beyond_truncation()])
    if optically_thick:
        model = with_optically_thick_cap(model, exempt=["Gas-dust collisions",
                                                        "Gas-dust collisions, dust side beyond the truncation"],
                                         particle_mass=1 / GIZMO_HYDROGEN_MASSFRAC)
    return model
