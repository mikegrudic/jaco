"""GIZMO's legacy cooling module with the ionizing band alone (M1 RADTRANSFER with RT_CHEM_PHOTOION and no dust bands,
e.g. HII_region_simple and the Iliev test), as one jaco model whose unknowns include the band's photons.

starforge_legacy plus, from jaco.models.starforge.radiation: photoionization of H, each event taking one photon of the
band at c_tilde and heating the gas by eps_HI (no donation: without RT_OPTICAL_NIR GIZMO's kick loses the absorbed
energy), and Compton heating off the band; the nebular term and its handover with the metal-line tables, the front
line masking, case-B recombination and H2 photoionization, driven by the band (starforge/legacy_metal_nebular.py). GIZMO keeps transport only; the host hands the model the band's
post-transport photons as the step's initial value and writes the solved ones back. Without RT_INFRARED GIZMO's dust
temperature is its non-RT estimate, solved as starforge_legacy's (starforge/dust_balance.py) with the emission opacity's
albedo factor that rt_kappa_adaptive_IR_band applies under RADTRANSFER, and the emission corrections take the CMB.
"""

from jaco.declarations import Species, Output
from ..starforge.starforge import GIZMO_FAMILY  # noqa: F401  (the host-code family)
from ..starforge import radiation as rt
from ..starforge.radiation import EUV, C_LIGHT, sigma_HI
from ..starforge.legacy_metal_nebular import (with_metal_nebular_handover, with_h2_photoionization,
                                              LOCAL_SHARE_PARAMETERS, HII_FRONT_PARAMETERS)
from jaco.symbols import n_
from ..starforge_legacy import make_model as make_legacy, GIZMO_CLUMPING
from ..starforge.dust_balance import with_dust_balance, dust_side_beyond_truncation
from ..starforge_legacy_RT import (GIZMO_DENSITY, GIZMO_ABUNDANCES, BAND_SPECIES, RT_PARAMETERS, H_IONIZATIONS,
                                   gizmo_neutral_h, h2_per_neutral_h)


def make_model():
    """The STARFORGE_LEGACY_RT_EUV model"""
    base = make_legacy(dust_balance=False)
    processes = with_metal_nebular_handover(base.processes.values(), C_LIGHT * sigma_HI * n_(EUV))
    processes = with_h2_photoionization(processes, C_LIGHT * sigma_HI * n_(EUV))
    model = base.evolve(
        processes + [rt.photoionization(), h2_per_neutral_h(), rt.compton_off_bands([EUV])],
        solve_vars=base.solve_vars + (EUV,),
        time_dependent=("T", "H+", "H_2", EUV),
        rules=[GIZMO_CLUMPING, gizmo_neutral_h(H_IONIZATIONS), GIZMO_DENSITY, GIZMO_ABUNDANCES],
        parameters=[*base.parameters, *RT_PARAMETERS, *LOCAL_SHARE_PARAMETERS, *HII_FRONT_PARAMETERS],
        species=[*base.species, BAND_SPECIES[EUV]],
        outputs=[Output("photoionization_rate", heat_of={(p, EUV): -1 / rt.rsol for p in rt.EUV_SINKS},
                        units="cm^-3 s^-1", doc="photoionizations by the ionizing band per unit volume (each takes one "
                                                "photon)")],
    )
    return with_dust_balance(model, extra=[dust_side_beyond_truncation()], albedo=True)
