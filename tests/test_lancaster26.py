"""The lancaster26 model against Sec. 3.2 of Lancaster et al. 2026 (arXiv:2606.04087), written out independently, and
the constants it hands the host."""

import numpy as np
import pytest
import sympy as sp

import jaco
from jaco.declarations import Parameter
from jaco.models.lancaster26 import PARAMETERS, make_model
from jaco.symbols import boltzmann_cgs

GAMMA = 5 / 3
DEFAULTS = {p.name: p.default for p in PARAMETERS}


def paper_rates(P, T, T_hot, chi, P_0, t_cool_min):
    """(cooling, heating) rate densities of Eqs. 10-16, with T in any unit shared with T_hot"""
    T_cold = T_hot / chi
    T_pk = (T_cold**2 * T_hot) ** (1 / 3)
    T_lim = 1.05 * T_hot
    beta_lo, beta_hi = np.array([-2, 3]) * 2 / np.log10(chi)
    edot_max = P_0 / (GAMMA - 1) / t_cool_min * (P / P_0) ** 2  # Eq. 11
    cool = edot_max * (T / T_pk) ** -np.where(T < T_pk, beta_lo, beta_hi)  # Eqs. 10, 12
    ratio = np.log(T_cold / T_pk) / np.log(chi)
    c_heat = (T_cold / T_pk) ** ((beta_hi - beta_lo) * (1 + ratio))  # Eq. 14
    alpha_heat = (beta_lo - beta_hi) * ratio - beta_hi  # Eq. 16
    f_h = np.where(T < T_lim, (T / T_pk) ** alpha_heat,
                   (T_lim / T_pk) ** alpha_heat * (T / T_lim) ** (-beta_hi - 0.5))  # Eq. 15
    return cool, c_heat * edot_max * f_h  # Eq. 13


def model_net_heating():
    """The model's heat row as a function of (T, n_H, n_He, T_hot, chi, P_0, t_cool_min), without PdV work"""
    heat = make_model().heat.subs(sp.Symbol("pdv_work"), 0)
    args = [sp.Symbol(s) for s in ("T", "n_H", "n_He", "T_hot", "chi", "P_0", "t_cool_min")]
    assert heat.free_symbols <= set(args)
    return sp.lambdify(args, heat, "numpy")


@pytest.mark.parametrize("chi", [10.0, 30.0, 100.0, 1000.0])
def test_matches_paper(chi):
    rng = np.random.default_rng(0)
    T_hot, P_0, t_cool_min = 3e6, 4e-13, 1e12
    T = T_hot * 10 ** rng.uniform(-np.log10(chi) - 1, 1, 400)  # a decade either side of [T_cold, T_hot]
    n_H = 10 ** rng.uniform(-4, 2, T.size)
    n_He = 0.08 * n_H
    cool, heat = paper_rates((n_H + n_He) * boltzmann_cgs * T, T, T_hot, chi, P_0, t_cool_min)
    net = np.array([model_net_heating()(*x, T_hot, chi, P_0, t_cool_min) for x in zip(T, n_H, n_He)])
    assert np.allclose(net, heat - cool, rtol=1e-10, atol=1e-12 * np.abs(cool).max())


@pytest.mark.parametrize("chi", [10.0, 100.0, 1000.0])
def test_two_phases_balance_at_any_pressure(chi):
    f = model_net_heating()
    T_hot, P_0, t_cool_min = DEFAULTS["T_hot"], DEFAULTS["P_0"], DEFAULTS["t_cool_min"]
    T_pk = T_hot * chi ** (-2 / 3)
    for n_H in (1e-3, 1.0, 1e3):
        for T_eq in (T_hot / chi, T_hot):
            cool, _ = paper_rates(1.1 * n_H * boltzmann_cgs * T_eq, T_eq, T_hot, chi, P_0, t_cool_min)
            assert abs(f(T_eq, n_H, 0.1 * n_H, T_hot, chi, P_0, t_cool_min)) < 1e-12 * cool
        # net cooling everywhere between the phases; net heating below the cold one
        between = np.geomspace(1.01 * T_hot / chi, 0.99 * T_hot, 50)
        assert all(f(T, n_H, 0.1 * n_H, T_hot, chi, P_0, t_cool_min) < 0 for T in between)
        assert f(0.5 * T_hot / chi, n_H, 0.1 * n_H, T_hot, chi, P_0, t_cool_min) > 0
    # at P_0 and T_pk the isobaric cooling time [P / (gamma - 1)] / edot_cool is t_cool_min, and the heating is
    # c_heat = 10^(-20/9) of the cooling for every chi
    n = P_0 / (boltzmann_cgs * T_pk)
    cool, heat = paper_rates(P_0, T_pk, T_hot, chi, P_0, t_cool_min)
    assert np.isclose(P_0 / (GAMMA - 1) / cool, t_cool_min, rtol=1e-12)
    assert np.isclose(f(T_pk, n, 0.0, T_hot, chi, P_0, t_cool_min), heat - cool, rtol=1e-10)
    assert np.isclose(heat / cool, 10 ** (-20 / 9), rtol=1e-10)


def test_check_passes():
    report = jaco.check(make_model(), "quick")
    assert report.ok, report.summary()


def test_constants_reach_the_header(tmp_path):
    from jaco.codegen.gizmo import generate_funcjac_code
    from jaco.models.wind_comparison import make_model as wind_comparison

    generate_funcjac_code(make_model(), language="c", source_ext=".cc", output_dir=tmp_path, model_name="lancaster26")
    header = (tmp_path / "microphysics_func_jac.h").read_text()
    assert "#define JACO_N_CONSTANTS 4" in header
    for p in PARAMETERS:
        assert f'{{"{p.name}", PARAM_{p.name}, {float(p.default)!r}}}' in header
    # a model without constants keeps its header as it was
    generate_funcjac_code(wind_comparison(), language="c", source_ext=".cc", output_dir=tmp_path / "wc")
    assert "JACO_N_CONSTANTS" not in (tmp_path / "wc" / "microphysics_func_jac.h").read_text()


def test_constant_needs_a_default():
    with pytest.raises(ValueError, match="needs a default"):
        Parameter("chi", constant=True)
