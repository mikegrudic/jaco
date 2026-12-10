"""The idealized two-phase cooling function of Lancaster, Mohapatra, Fielding & Bryan 2026 (arXiv:2606.04087,
Sec. 3.2), for turbulent radiative mixing layers; after Chen et al. 2023.

Cooling peaks at T_pk = (T_cold^2 T_hot)^(1/3) and falls off as a power law on either side; heating is normalized so
that the two balance at T_cold = T_hot / chi and at T_hot, at any pressure. Both scale as P^2.

The paper works in code units with T = P / rho. Here T is in K and the pressure is that of a neutral H + He gas, so
the paper's T is k_B T / (mu m_p) with mu = (1 + 4y) / (1 + y), and only temperature ratios and P / P_0 enter.

The four constants are set by the host at run time (GIZMO: Jaco_T_hot, Jaco_chi, Jaco_P_0, Jaco_t_cool_min in the
parameter file).
"""

import sympy as sp

from jaco.declarations import Parameter, Species
from jaco.model import Model
from jaco.processes import ThermalTerm
from jaco.symbols import T, boltzmann_cgs, n_

BIBLIOGRAPHY = ["arXiv:2606.04087"]
GAMMA = sp.Rational(5, 3)  # monatomic: no H2 in the EOS

T_hot, chi, P_0, t_cool_min = (sp.Symbol(s) for s in ("T_hot", "chi", "P_0", "t_cool_min"))

T_cold = T_hot / chi
T_pk = T_hot * chi ** sp.Rational(-2, 3)  # (T_cold^2 T_hot)^(1/3)
T_lim = sp.Rational(105, 100) * T_hot
log10_chi = sp.log(chi) / sp.log(10)
# (-2, 3) * 2 / log10(chi): the rates at T_cold and T_hot are then the same for every chi
beta_lo, beta_hi = -4 / log10_chi, 6 / log10_chi
r = sp.Rational(-1, 3)  # log(T_cold / T_pk) / log(chi)
c_heat = (T_cold / T_pk) ** ((beta_hi - beta_lo) * (1 + r))  # Eq. 14
alpha_heat = (beta_lo - beta_hi) * r - beta_hi  # Eq. 16

P = (n_("H") + n_("He")) * boltzmann_cgs * T
edot_max = P**2 / ((GAMMA - 1) * P_0 * t_cool_min)  # Eq. 11: the cooling rate at T_pk

cooling_shape = sp.Piecewise(((T / T_pk) ** -beta_lo, T < T_pk), ((T / T_pk) ** -beta_hi, True))  # Eqs. 10, 12
heating_shape = sp.Piecewise(  # Eq. 15: heating falls below cooling again above T_lim
    ((T / T_pk) ** alpha_heat, T < T_lim),
    ((T_lim / T_pk) ** alpha_heat * (T / T_lim) ** (-beta_hi - sp.Rational(1, 2)), True),
)

cooling = ThermalTerm(-edot_max * cooling_shape, name="two-phase cooling", bibliography=BIBLIOGRAPHY)
heating = ThermalTerm(c_heat * edot_max * heating_shape, name="two-phase heating", bibliography=BIBLIOGRAPHY)
pdv_work = ThermalTerm(sp.Symbol("pdv_work"), name="PdV work")

PARAMETERS = [
    Parameter("T_hot", "K", 1e6, "temperature of the hot phase", constant=True),
    Parameter("chi", "", 100.0, "density contrast T_hot / T_cold of the two phases", constant=True),
    Parameter("P_0", "erg cm^-3", 1e3 * boltzmann_cgs, "pressure at which t_cool_min is the cooling time",
              constant=True),
    Parameter("t_cool_min", "s", 3.156e13,
              "minimum isobaric cooling time [P_0 / (gamma - 1)] / edot_cool, at T_pk and P_0", constant=True),
]


def make_model():
    """Build the lancaster26 model: the two-phase cooling and heating, and PdV work, solving u and T.

    Returns
    -------
    Model
    """
    return Model([cooling, heating, pdv_work], solve_vars=["u", "T"], time_dependent=["T"],
                 species=[Species("H", doc="H atoms per H nucleus (all H is atomic)"),
                          Species("He", doc="He atoms per H nucleus (all He is neutral)")],
                 fixed={"He": sp.Symbol("y")}, parameters=PARAMETERS)
