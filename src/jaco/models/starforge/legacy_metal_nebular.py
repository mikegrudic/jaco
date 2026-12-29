"""The tabulated metal-line cooling and the Kim+23 nebular cooling as GIZMO's legacy CoolingRate() combines them, for the
starforge_legacy models (cooling/cooling.cc at starforge_dev 51736c814, in the STARFORGE configuration:
GALSF_FB_FIRE_STELLAREVOLUTION 3, COOL_METAL_LINES_BY_SPECIES, and RT_CHEM_PHOTOION for the nebular term).

Tables (GetCoolingRateWSpecies): per element the raw rate Lambda_X / n_H^2 of the Wiersma+09 tables, each table
interpolated on its own at GIZMO's n_H (clamped to the table's 1e-8..1 cm^-3) and T, scaled by Z_X / (Z_X,sun 0.0127 /
Z_sun) in mass fractions with GIZMO's solar set, summed, and divided by the table's own n_e/n_H; times n_e n_H, GIZMO's
taper below 100 K and the CMB-bath factor on net cooling. On at all temperatures where GIZMO loads a UV background
(J_UV != 0), which the host's f_metal carries.

Nebular term (Kim+23 Eq. 47, inside 2e3 < T < 5e4 K): n_e n_H+ (N + O + Ne + S) / (their solar sum) times the fit.

Handover between the two, by the share of the H ionization owed to the local radiation:
    local_share = neb_weight(T) rate_local / (rate_local + rate_other)
with neb_weight the product of the sigmoid tapers over 2e4-3.5e4 K and 4e3-2e3 K, rate_local the HI photoionization
rate per atom from the solved ionizing band (plus the long-range flux's boost of the UV background), rate_other
collisional ionization plus the shielded UV background. The nebular term is multiplied by local_share, the tables by
1 - local_share clamp(x_H+, 0, 1); outside the window the share is 0. All three are expressions of the solved state.

STARFORGE HII-front terms (cooling.cc at starforge_dev 791588fcd), each behind a host switch that carries its build flag:
- refractories (COOL_TABLE_REFRACTORY_GASFRAC, f_refractory): the Mg, Si, Ca and Fe tables times f_refractory below 1e5 K,
  GIZMO's step blended over ~0.01 dex (refractory_gas_share);
- front line masking (RT_PHOTOION_FRONT_LINE_MASKING, f_front_mask): at an unresolved front the electrons owed to
  local photoionization of H do not excite the neutral-gas coolants. With s = rate_local / (rate_local + rate_other)
  (no window, no taper) and f_mixed = min(1, 17.7 / tau_cell), tau_cell = sigma_HI n_H Delta_x, the factor
  1 - (1 - f_mixed) min(1, x_H+ / x_e) s caps the table weight and scales the electrons and protons of the C+ and H2
  collision terms (gizmo_lowtemp.py);
- case-B recombination of H (RT_PHOTOION_RECOMB_CASEB, f_caseB): alpha_A + w_B min(0, alpha_B - alpha_A) with
  w_B = band_rate / (band_rate + shielded, boosted UV background + collisional ionization), the share of the H
  ionization owed to the transported bands (the boost counts as background here, as in find_abundances_and_rates).
"""

from importlib.resources import files
import h5py
import numpy as np
import sympy as sp
from jaco.declarations import Parameter
from jaco.processes import ThermalTerm
from jaco.processes.ionization import collisional_ionization_rates
from jaco.processes.recombination import Recombination, gasphase_recombination_rates, mean_kinetic_energy
from jaco.symbols import table_interp_2d, n_, x_
from jaco.data import SolarAbundances
from jaco.fit_ranges import accept_extrapolation, regime_switch
from .symbols import T, n_Htot, X_H, MASS_NUMBER, gizmo_abundance_ratio, dx
from .metal_line_cooling import METAL_SPECIES, ELEMENT_CARRIERS, low_T_taper, cmb_corrected
from .gizmo_lowtemp import carbon_cooling, H2_cooling
from .h2_chemistry.gizmo_network import GizmoH2Network, SIGMA_H2_OVER_HI
from .radiation import EUV

gamma_12_UVB, gamma_mult_UVB = sp.Symbol("gamma_12_UVB"), sp.Symbol("gamma_mult_UVB")
LOCAL_SHARE_PARAMETERS = [
    Parameter("gamma_12_UVB", "", 0.0, "UV background's H photoionization rate / 1e-12 s^-1 (local_gammamultiplier gJH0)"),
    Parameter("gamma_mult_UVB", "", 1.0, "long-range local flux's boost of the UV background (local_gammamultiplier)"),
]

f_refractory, f_front_mask, f_caseB = sp.Symbol("f_refractory"), sp.Symbol("f_front_mask"), sp.Symbol("f_caseB")
f_H2_EUV = sp.Symbol("f_H2_EUV")
REFRACTORY_PARAMETER = Parameter("f_refractory", "", 0.0, "gas-phase share of Mg, Si, Ca, Fe in the metal-line tables "
                                 "below 1e5 K (COOL_TABLE_REFRACTORY_GASFRAC; 1 without it)")
HII_FRONT_PARAMETERS = [
    Parameter("f_front_mask", "", 1.0, "front line masking switch (RT_PHOTOION_FRONT_LINE_MASKING), 1 on, 0 off"),
    Parameter("f_caseB", "", 1.0, "case-B recombination share switch (RT_PHOTOION_RECOMB_CASEB), 1 on, 0 off"),
    Parameter("f_H2_EUV", "", 1.0, "H2 photoionization switch (RT_CHEM_PHOTOION_H2), 1 on, 0 off"),
]

MIN_REAL_NUMBER = 1e-56  # GIZMO's
REFRACTORIES = ("Mg", "Si", "Ca", "Fe")
FRONT_WIDTH_TAU = 17.7  # optical depth of a steady front from x_HII 0.9 to 0.1
ZFAC = 0.0127 / SolarAbundances.mass_fraction["Z"]  # GetCoolingRateWSpecies' zfac
T_NEB_MIN, T_NEB_MAX = 2.0e3, 5.0e4
NEBULAR_IONS = ("N", "O", "Ne", "S")


def _raw_table(dataset, z_index=0):
    with h5py.File(str(files("jaco.models.starforge").joinpath("spcool_tables.hdf5")), "r") as f:
        return (f[f"{dataset}_raw"][z_index].astype(np.float64), 10.0 ** f["log_nH"][:], 10.0 ** f["log_T"][:])


def _interp(dataset):
    data, nH_axis, T_axis = _raw_table(dataset)
    return table_interp_2d(f"{dataset}_raw_z0", data, [nH_axis, T_axis], n_Htot, T, log_axes=[True, True])


def element_abundance(element):
    """Nuclei of an element per H nucleus, over the network species that carry it"""
    return sum(count * x_(s) for s, count in ELEMENT_CARRIERS.get(element, {element: 1}).items())


def refractory_gas_share():
    """COOL_TABLE_REFRACTORY_GASFRAC: the gas-phase share of Mg, Si, Ca and Fe, f_refractory below 1e5 K (grains hold
    the rest) and 1 above. GIZMO's step is blended over ~0.01 dex, as metal_electrons._switch does, so that the net
    heating stays continuous: at the step it can change sign without a root, which no solver tier accepts"""
    return f_refractory + (1 - f_refractory) * regime_switch(
        sp.log(T / 1e5) / (0.01 * np.log(10)), input="T", at=1e5, width="0.01 dex",
        source="GIZMO's COOL_TABLE_REFRACTORY_GASFRAC", reason="grains hold the refractory metals below 1e5 K")


def table_rate_per_ne_nH():
    """GetCoolingRateWSpecies: erg cm^3 s^-1 per n_e n_H, at redshift 0 (spcool_0, GIZMO's table without comoving
    integration)"""
    def depletion(el):
        return refractory_gas_share() if el in REFRACTORIES else 1
    total = sum(_interp(ds) * gizmo_abundance_ratio(element_abundance(el), el) / ZFAC * depletion(el)
                for ds, el in METAL_SPECIES)
    return total / _interp("ne_over_nH")


def in_nebular_window(expr):
    return sp.Piecewise((expr, (T > T_NEB_MIN) & (T < T_NEB_MAX)), (0, True))


def neb_weight():
    """Kim+23 sigmoid taper over 2e4-3.5e4 K times the taper over 4e3-2e3 K"""
    return 1 / ((1 + sp.exp(sp.Min(10 * (T - 2.75e4) / 1.5e4, 60))) * (1 + sp.exp(sp.Min(10 * (3.0e3 - T) / 2.0e3, 60))))


def uvb_shielding():
    """return_uvb_shieldfac (Rahmati+12 form) at local_gammamultiplier gJH0 = gamma_12_UVB 1e-12 s^-1"""
    nss = 0.0123 * sp.Piecewise((gamma_12_UVB ** 0.66, gamma_12_UVB > 0), (1, True)) * 10 ** (0.173 * (sp.log(T, 10) - 4))
    q = n_Htot / nss
    return 0.98 / (1 + q ** 1.64) ** 2.28 + 0.02 / (1 + q * (1 + 1e-4 * n_Htot ** 4)) ** 0.84


def _ionization_rates(band_rate):
    """(local, background, collisional) H ionization rates per neutral atom [s^-1]: band_rate from the solved bands,
    the shielded UV background gJH0 S, its long-range boost (gamma_mult_UVB - 1) gJH0 S, and n_e k_coll"""
    boost = sp.Max(gamma_mult_UVB, 1)  # GIZMO's floor; also keeps an unset parameter (0) finite
    gJH0_shielded = 1e-12 * gamma_12_UVB / boost * uvb_shielding()
    return band_rate, gJH0_shielded * (boost - 1), gJH0_shielded, n_("e-") * collisional_ionization_rates["H"]


def ionization_share(band_rate):
    """Share of the H ionization owed to the local radiation, rate_local / (rate_local + rate_other); band_rate is the
    HI photoionization rate per atom from the solved ionizing band [s^-1]. The background's excess over gJH0 from the
    long-range flux counts as local."""
    band, boost, background, collisional = _ionization_rates(band_rate)
    rate_local, rate_other = band + boost, collisional + background
    return rate_local / (rate_local + rate_other + MIN_REAL_NUMBER)


def local_share(band_rate):
    """ionization_share times neb_weight, inside the nebular window"""
    return in_nebular_window(neb_weight() * ionization_share(band_rate))


def front_mixed_fraction():
    """Share of the cell a steady front fills, min(1, 17.7 / tau_cell), tau_cell = sigma_HI n_H Delta_x"""
    tau_cell = sp.Symbol("sigma_HI") * n_Htot * dx
    return sp.Min(1, FRONT_WIDTH_TAU / (tau_cell + MIN_REAL_NUMBER))


def front_electron_factor(band_rate):
    """Share of the free electrons (and protons) left to excite the neutral-gas coolants: those owed to local
    photoionization of H are removed in the part of the cell the front cannot fill"""
    owed = sp.Min(1, sp.Max(0, x_("H+")) / x_("e-")) * ionization_share(band_rate)
    return 1 - f_front_mask * (1 - front_mixed_fraction()) * owed


def case_b_recombination(band_rate):
    """Recombination of H+ with GIZMO's case-B interpolation: case B (Hui & Gnedin 1997) for the share of the H
    ionization owed to the transported bands, case A (Verner & Ferland 1996) for the rest, never above case A; the
    recombination cooling follows the coefficient"""
    lam = 315614.0 / T
    alpha_A = gasphase_recombination_rates["H+"]
    alpha_B = 2.753e-14 * lam**1.5 / (1 + (lam / 2.740)**0.407)**2.242
    band, boost, background, collisional = _ionization_rates(band_rate)
    w_B = band / (band + boost + background + collisional + MIN_REAL_NUMBER)
    alpha = alpha_A + f_caseB * w_B * sp.Min(0, alpha_B - alpha_A)
    return Recombination("H+", alpha, heat_rate_coefficient=-mean_kinetic_energy * alpha,
                         name="Gas-phase recombination of H+",
                         bibliography=["1996ApJS..103..467V", "1997MNRAS.292...27H", "1996ApJS..105...19K"])


def metal_line_cooling(share=0, electron_factor=None):
    """Tabulated metal lines, the share handed to the nebular term removed; with electron_factor, at most that"""
    weight = 1 - share * sp.Max(0, sp.Min(1, x_("H+")))
    if electron_factor is not None:
        weight = sp.Min(weight, electron_factor)
    Lambda = table_rate_per_ne_nH() * n_("e-") * n_Htot * weight * low_T_taper
    return ThermalTerm(-sp.Symbol("f_metal") * cmb_corrected(Lambda), name="Metal line cooling",
                       bibliography=["2009MNRAS.393...99W"], clumping=sp.Symbol("C_2"))


def nebular_cooling(share):
    """Kim+23 Eq. 47 nebular forbidden-line cooling of the gas the local radiation ionizes"""
    T4 = T / 1.0e4
    lnT4 = sp.log(T4)
    log10_fit = 0.692 + lnT4 * (-0.586 + lnT4 * (0.816 + lnT4 * (-0.505 + lnT4 * (0.118 + lnT4 * (0.00766 - 0.00508 * lnT4)))))
    ne_2 = (n_("e-") + 1.0e-20) / 100  # the 1e-20 cm^-3 keeps the derivative finite at n_e = 0
    coefficient = 3.68e-23 * sp.exp(-sp.Min(3.86 / T4, 100)) / sp.sqrt(T4) * 10 ** log10_fit / (1 + 0.12 * ne_2 ** (0.38 - 0.12 * lnT4))
    metals = X_H * sum(MASS_NUMBER[e] * element_abundance(e) for e in NEBULAR_IONS) / sum(
        SolarAbundances.mass_fraction[e] for e in NEBULAR_IONS)
    return ThermalTerm(-in_nebular_window(n_("e-") * n_("H+") * metals * coefficient) * share,
                       name="Nebular forbidden-line cooling", bibliography=["2023ApJS..264...10K"],
                       clumping=sp.Symbol("C_2"))


def with_h2_photoionization(processes, band_rate):
    """processes with the GIZMO H2 network taking H2 photoionization at (4.6 / 3.1) band_rate per molecule, band_rate
    the HI photoionization rate per atom of the transported ionizing bands"""
    network = GizmoH2Network(f_H2_EUV * SIGMA_H2_OVER_HI * band_rate)
    return [network if p.name == network.name else p for p in processes]


EMPTY_BAND = ("not a fit: GIZMO's ionization share and case-B weight, rate / (rate + other + MIN_REAL_NUMBER), "
              "are steep in the band where it and every other ionization channel are ~0; kept for parity with GIZMO")


def with_metal_nebular_handover(processes, band_rate):
    """processes with the metal-line term replaced by the handover pair driven by band_rate, the neutral-gas coolants
    masked at unresolved fronts and H recombination on the case-B interpolation"""
    share, electrons = local_share(band_rate), front_electron_factor(band_rate)
    replace = {"Metal line cooling": [metal_line_cooling(share, electrons), nebular_cooling(share)],
               "GIZMO C+, [CI] and CO cooling": [carbon_cooling(electrons)],
               "GIZMO H2 + HD cooling": [H2_cooling(electrons)],
               "Gas-phase recombination of H+": [case_b_recombination(band_rate)]}
    for name in replace:  # jaco.check flags them at an empty band
        accept_extrapolation(name, f"x_{EUV}", reason=EMPTY_BAND)
    out = []
    for p in processes:
        out += replace.get(p.name, [p])
    return out
