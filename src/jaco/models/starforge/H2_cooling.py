"""Implementation of line cooling for various species"""

from jaco.fit_ranges import fit_input
from jaco.processes import ThermalTerm
import sympy as sp
from .symbols import T, n_Htot, n_, log_T, x_, cmb_bath_factor, lowtemp_truncation


# TODO: write test comparing with GA08 Fig 2
# TODO: make sure bibliography is complete


def n_HD_prescription():
    return n_Htot * sp.Min(0.00126 * x_("H_2"), 4.0e-5)


def lambda_H2_thin(collider):
    """Returns symbolic expression for the non-LTE collisional excitation cooling rate for H_2 with a colliding species.

    The polynomial fits below are derived for T <~ 10,000 K (log_T <~ 4); they extrapolate
    badly at higher T (rate collapses, derivative changes sign). H2 is physically
    dissociated at T > 10,000 K, so we cap log_T at 4 here. Above that, the rate is
    frozen at its T=10,000 K value, which is a conservative upper bound on H2 cooling."""
    source = "Glover & Abel 2008 H2 thin cooling fits"
    log_T_capped = fit_input(log_T, hi=4.0, label="log10 T", source=source,
                             reason="the fits extrapolate badly above 1e4 K; H2 is dissociated there")
    q = fit_input(log_T_capped - 3.0, hi=2.0, label="log10(T / 1e3 K)", source=source,
                  reason="inactive under the log T <= 4 limit")
    match collider:
        case "H":
            return 10 ** (-103.0 + 97.59 * log_T_capped - 48.05 * log_T_capped**2 + 10.8 * log_T_capped**3 - 0.9032 * log_T_capped**4)
        # GA08 Eq 26, Galli & Palla 1998 - for H2-H collisions
        case "He":
            return 10 ** (
                -23.6892
                + 2.18924 * q
                - 0.815204 * q * q
                + 0.290363 * q * q * q
                - 0.165962 * q * q * q * q
                + 0.191914 * q * q * q * q * q
            )
        case "H_2":
            return 10 ** (
                -23.9621
                + 2.09434 * q
                - 0.771514 * q * q
                + 0.436934 * q * q * q
                - 0.149132 * q * q * q * q
                - 0.0336383 * q * q * q * q * q
            )
        case "H+":
            return 10 ** (
                -21.7167
                + 1.38658 * q
                - 0.379153 * q * q
                + 0.114537 * q * q * q
                - 0.232142 * q * q * q * q
                + 0.0585389 * q * q * q * q * q
            )
        case "e-":
            lambda_H2_thin_e_lo = 10 ** (
                -34.2862
                - 48.5372 * q
                - 77.1212 * q * q
                - 51.3525 * q * q * q
                - 15.1692 * q * q * q * q
                - 0.981203 * q * q * q * q * q
            )

            lambda_H2_thin_e_hi = 10 ** (
                -22.1903
                + 1.5729 * q
                - 0.213351 * q * q
                + 0.961498 * q * q * q
                - 0.910232 * q * q * q * q
                + 0.137497 * q * q * q * q * q
            )
            return sp.Piecewise((lambda_H2_thin_e_lo, log_T_capped < 2.30103), (lambda_H2_thin_e_hi, log_T_capped >= 2.30103))


def Lambda_H2_LTE_per_molecule():
    """HM79 Eqs. 6.37-6.38: H2 cooling per molecule in LTE (erg s^-1), the super-critical limit"""
    T3 = fit_input(T / 1e3, hi=10.0, label="T / 1e3 K", source="Hollenbach & McKee 1979 eqs. 6.37-6.38",
                   reason="none given")
    return (
        6.7e-19 * sp.exp(-5.86 / T3)
        + 1.6e-18 * sp.exp(-11.7 / T3)
        + 3.0e-24 * sp.exp(-0.51 / T3)
        + 9.5e-22 * pow(T3, 3.76) * sp.exp(-0.0022 / (T3 * T3 * T3)) / (1.0 + 0.12 * pow(T3, 2.1))
    )


def Lambda_HD_thin():
    """Low-density HD cooling coefficient per HD molecule and H nucleus (erg cm^3 s^-1), Galli & Palla 1998 Eq. 5 with
    GIZMO's exp(-(T/5000 K)^2) cut-off"""
    T3 = sp.Min(T / 1e3, 10.0)
    return (
        (1.555e-25 + 1.272e-26 * pow(T, 0.77)) * sp.exp(-128.0 / T)
        + (2.406e-25 + 1.232e-26 * pow(T, 0.92)) * sp.exp(-255.0 / T)
    ) * sp.exp(-T3 * T3 / 25.0)


def Lambda_HD_LTE_per_molecule():
    """HD cooling per molecule in LTE (erg s^-1): Coppola, Lodi & Tennyson 2011's fit, as grackle carries it, valid
    from 10 K to 3e4 K (clamped outside), rotational and vibrational levels"""
    log_T_c = sp.log(fit_input(T, 10.0, 3.0e4, source="Coppola, Lodi & Tennyson 2011", reason="the fit's range",
                               valid=(10.0, 3.0e4))) / sp.log(10)
    return 10 ** sp.Min(-55.5725 + 56.649 * log_T_c - 37.9102 * log_T_c**2 + 12.698 * log_T_c**3
                        - 2.02424 * log_T_c**4 + 0.122393 * log_T_c**5, 0)


def H2_cooling_rate():
    """Total H2 + HD cooling per unit volume. The thin rates carry their collider densities (times the clumping factor
    C_2), so n/n_crit is the thin rate per molecule over the LTE rate per molecule; the LTE limit is linear in density
    and so unclumped. HD is excited by collisions with H nuclei and saturates at its own LTE rate (a critical density
    is the molecule's, not its abundance's): the form grackle uses, Lambda_LTE / (1 + Lambda_LTE / (Lambda_thin n))."""
    C_2 = sp.Symbol("C_2")
    thin = C_2 * sum([lambda_H2_thin(c) * n_(c) for c in ("H", "H_2", "He", "e-", "H+")])
    LTE = Lambda_H2_LTE_per_molecule()

    # thin / (1 + n/n_crit) with n/n_crit = thin / LTE, multiplied through by LTE: the derivative of thin / LTE carries
    # 1/LTE^2, which underflows below ~1.7 K (LTE ~ 3e-24 exp(-510 K / T)) and makes the Jacobian non-finite
    H2 = n_("H_2") * thin * LTE / (LTE + thin)
    thin_HD = C_2 * n_Htot * Lambda_HD_thin()
    LTE_HD = Lambda_HD_LTE_per_molecule()
    HD = n_("HD") * thin_HD * LTE_HD / (LTE_HD + thin_HD)
    return H2 + HD


H2_cooling = ThermalTerm(
    -H2_cooling_rate() * cmb_bath_factor * lowtemp_truncation,
    name="H2 + HD Line Cooling",
    bibliography=["2008MNRAS.388.1627G", "1998A&A...335..403G", "1979ApJS...41..555H", "2011MNRAS.415..487C"],
)
