"""H2 collisional dissociation and self-shielding stay finite, with finite partials, at the states where the generated
C code used to produce nan (cold gas; x_H+ = 1), and are unchanged elsewhere. Evaluated with C floating-point
semantics (see c_semantics.py); the derivatives are taken in the solve variables after the conservation reductions."""

import numpy as np
import pytest
import sympy as sp
from jaco.symbols import x_
from ..h2_chemistry.collisional_dissociation import H2_collisional_dissociation
from ..h2_chemistry.photochemistry import f_selfshield_H2
from ..symbols import T, n_Htot, NH, grad_v, dx
from .c_semantics import c_lambdify

y = sp.Symbol("y")
x_Hp, x_H2, x_Hep, x_Hepp = x_("H+"), x_("H_2"), x_("He+"), x_("He++")
REDUCTIONS = {x_("H"): 1 - x_Hp - 2 * x_H2, x_("He"): y - x_Hep - x_Hepp}
SOLVE_VARS = (T, x_H2, x_Hp)
ARGS = (T, n_Htot, x_Hp, x_H2, x_Hep, x_Hepp, y, NH, grad_v, dx)
DISSOCIATIONS = [("H_2", c) for c in ("H+", "e-", "H", "H_2", "He")] + [("HD", "e-"), ("D_2", "e-")]


def value_and_partials(expr):
    expr = expr.subs(REDUCTIONS)
    return c_lambdify(ARGS, expr), [c_lambdify(ARGS, sp.diff(expr, v)) for v in SOLVE_VARS]


def state(Tv, nH, xHp, xH2, NHv=1e21):
    """ARGS values; He mostly neutral, column and velocity gradient typical of a GMC cell."""
    return (Tv, nH, xHp, xH2, 1e-4 * xHp, 1e-5 * xHp, 0.0944, NHv, 1e-13, 3e17)


PATHOLOGICAL = {
    "cold molecular": state(10.0, 1e4, 1e-7, 0.49),
    "very cold": state(3.0, 1e6, 1e-9, 0.4999),
    "fully ionized, no H2": state(2e4, 1.0, 1.0, 0.0),
    "fully ionized, trace H2": state(1e6, 1e-2, 1.0, 1e-15),
    "hot": state(1e8, 1e-3, 1.0, 0.0),
}
REGULAR = [state(*s) for s in [(100.0, 1e2, 1e-4, 0.3), (300.0, 1e4, 1e-6, 0.45), (1e3, 1.0, 1e-3, 0.1),
                               (3e3, 1e6, 1e-2, 0.2), (1e4, 1e2, 0.5, 1e-3), (3e4, 1.0, 0.9, 1e-6), (1e5, 1e8, 0.1, 1e-2)]]


def old_dissociation_rate(iso, collider, Tv, nH, xHp, xH2, xHep, xHepp, yv, *_):
    """The previous k_0^f_0 k_LTE^(1-f_0) form (as in GIZMO), transcribed directly."""
    lgT, lnT = np.log10(Tv), np.log(Tv)
    xH, xHe = 1 - xHp - 2 * xH2, yv - xHep - xHepp
    lt4 = lgT - 4.0
    ncrit = 1.0 / (xH / 10 ** (3.0 - 0.416 * lt4 - 0.327 * lt4**2) + xH2 / 10 ** (4.845 - 1.3 * lt4 + 1.62 * lt4**2)
                   + xHe / 10 ** (5.0792 * (1.0 - 1.23e-5 * (Tv - 2000.0))))
    f0 = 1.0 / (1.0 + nH / (100 * ncrit if iso == "HD" else ncrit))
    if collider == "H+":
        k0 = kLTE = (-3.3232183e-7 + 3.3735382e-7 * lnT - 1.4491368e-7 * lnT**2 + 3.4172805e-8 * lnT**3
                     - 4.7813720e-9 * lnT**4 + 3.9731542e-10 * lnT**5 - 1.8171411e-11 * lnT**6
                     + 3.5311932e-13 * lnT**7) * np.exp(-21237.15 / Tv)
    elif collider == "e-":
        a0, b0, c0, aL, bL, cL = {"H_2": (4.49e-9, 0.11, 101858.0, 1.91e-9, 0.136, 53407.1),
                                  "D_2": (8.24e-9, 0.216, 105388, 1.91e-9, 0.163, 53339.7),
                                  "HD": (5.09e-9, 0.128, 103258, 1.04e-9, 0.218, 53070.7)}[iso]
        k0, kLTE = a0 * Tv**b0 * np.exp(-c0 / Tv), aL * Tv**bL * np.exp(-cL / Tv)
    elif collider == "H":
        k0, kLTE = 6.67e-12 * np.sqrt(Tv) * np.exp(-(1.0 + 63593.0 / Tv)), 3.52e-9 * np.exp(-43900.0 / Tv)
    elif collider == "H_2":
        k0 = 5.996e-30 * Tv**4.1881 * np.exp(-54657.4 / Tv) / (1.0 + 6.761e-6 * Tv) ** 5.6881
        kLTE = 1.3e-9 * np.exp(-53300.0 / Tv)
    else:
        k0, kLTE = 10 ** (-27.029 + 3.801 * lgT - 29487.0 / Tv), 10 ** (-2.729 - 1.75 * lgT - 23474.0 / Tv)
    return max(k0, 0) ** f0 * max(kLTE, 0) ** (1 - f0)


def old_selfshield(Tv, nH, xHp, xH2, xHep, xHepp, yv, NHv, gv, dxv):
    """The previous form, with f_H2 = 2 n_H2 / (2 n_H2 + n_H) and x00 = N_H (1 - x_H+) / Sigma_0 (Doppler parameter in km/s)."""
    v_th = 1.11e4 * np.sqrt(Tv)
    x00 = NHv * (1 - xHp) / 5.0e14
    x01 = x00 / (np.sqrt(1.0 + 3.0 * (gv * dxv) ** 2 / v_th**2) * np.sqrt(2.0) * v_th / 1e5)
    fH2 = 2 * xH2 / (2 * xH2 + (1 - xHp - 2 * xH2))
    s1, ssqrt = 1 + fH2 * x01, np.sqrt(1.0 + fH2 * x00)
    return 0.965 / s1**2 + 0.035 / ssqrt * np.exp(-0.00085 * ssqrt)


@pytest.mark.parametrize("iso,collider", DISSOCIATIONS)
@pytest.mark.parametrize("point", list(PATHOLOGICAL))
def test_dissociation_finite(iso, collider, point):
    f, partials = value_and_partials(H2_collisional_dissociation(collider, iso).rate_coefficient)
    vals = PATHOLOGICAL[point]
    assert np.isfinite(f(*vals)) and f(*vals) >= 0
    for d, v in zip(partials, SOLVE_VARS):
        assert np.isfinite(d(*vals)), f"d k / d {v} not finite"


@pytest.mark.parametrize("iso,collider", DISSOCIATIONS)
def test_dissociation_unchanged_in_regular_regime(iso, collider):
    f, _ = value_and_partials(H2_collisional_dissociation(collider, iso).rate_coefficient)
    checked = 0
    for vals in REGULAR:
        expected = old_dissociation_rate(iso, collider, *vals)
        if expected < 1e-200:  # below the generated code's exp(-500) clamp; neither form is meaningful there
            continue
        assert f(*vals) == pytest.approx(expected, rel=1e-10, abs=0)
        checked += 1
    assert checked >= 5


@pytest.mark.parametrize("point", list(PATHOLOGICAL))
def test_selfshield_finite(point):
    f, partials = value_and_partials(f_selfshield_H2())
    vals = PATHOLOGICAL[point]
    assert np.isfinite(f(*vals)) and 0 < f(*vals) <= 1
    for d, v in zip(partials, SOLVE_VARS):
        assert np.isfinite(d(*vals)), f"d f_shield / d {v} not finite"


def test_selfshield_no_H2_limit():
    """Zero H2 column gives the Gnedin & Draine 2014 zero-column value (no shielding), whatever x_H+ is."""
    f, _ = value_and_partials(f_selfshield_H2())
    unshielded = 0.965 + 0.035 * np.exp(-0.00085)
    for xHp in (0.0, 0.5, 1.0):
        assert f(*state(1e4, 1.0, xHp, 0.0)) == pytest.approx(unshielded, rel=1e-14)


def test_selfshield_unchanged_in_regular_regime():
    f, _ = value_and_partials(f_selfshield_H2())
    for vals in REGULAR + [state(30.0, 1e3, 1e-5, 0.45, 1e23), state(1e4, 1.0, 0.99, 1e-4, 1e19)]:
        assert f(*vals) == pytest.approx(old_selfshield(*vals), rel=1e-10, abs=0)


def test_legacy_HD_finite_without_H2():
    """GIZMO's HD/H2 ratio carries f_molec + MIN_REAL_NUMBER, so the legacy H2/HD cooling stays finite at x_H2 = 0"""
    from ..gizmo_lowtemp import gizmo_H2_cooling
    e = gizmo_H2_cooling.heat
    args = sorted(e.free_symbols, key=str)
    vals = {s: 1.0 for s in args}
    vals.update({T: 3.16, n_Htot: 1e3, x_("H+"): 1.0, x_("H_2"): 0.0, x_("e-"): 1.0, sp.Symbol("X"): 0.7155,
                 sp.Symbol("y"): 0.094, sp.Symbol("z"): 0.0})
    for f in (e, sp.diff(e, x_("H_2")), sp.diff(e, T)):
        assert np.isfinite(c_lambdify(args, f)(*[vals[s] for s in args]))


@pytest.mark.parametrize("Tv", [1.0, 1.3, 1.6, 2.0])
def test_legacy_H2_cooling_finite_in_cold_gas(Tv):
    """The legacy H2/HD cooling and its partials stay finite in dense molecular gas down to 1 K, where the square of the
    HM79 LTE rate underflows"""
    from ..gizmo_lowtemp import gizmo_H2_cooling
    e = gizmo_H2_cooling.heat
    args = sorted(e.free_symbols, key=str)
    vals = {T: Tv, n_Htot: 1.43e6, x_("H+"): 1e-20, x_("H_2"): 0.5, x_("e-"): 1e-12, sp.Symbol("X"): 0.7155,
            sp.Symbol("y"): 0.0944, sp.Symbol("z"): 0.0}
    for f in (e, sp.diff(e, T), sp.diff(e, x_("H_2"))):
        assert np.isfinite(c_lambdify(args, f)(*[vals[s] for s in args]))


def test_ionization_balance_start_differentiable_without_H2():
    """The Newton start of the C+/Mg+/molecular-ion fixed point has a finite derivative at x_H2 = 0"""
    from ..ionization_balance import solved_electrons
    s0 = dict(solved_electrons()[0])[sp.Symbol("IbS0")]
    d = sp.diff(s0, x_("H_2"))
    args = sorted(d.free_symbols, key=str)
    vals = {s: 1.0 for s in args}
    vals.update({T: 10.0, n_Htot: 1e3, x_("H_2"): 0.0})
    assert np.isfinite(c_lambdify(args, d)(*[vals[s] for s in args]))


@pytest.mark.parametrize("collider", ["H", "H_2", "He"])
def test_dissociation_bounded_where_he_is_fully_ionized(collider):
    """In hot gas with x_He = 0 the He critical-density fit, evaluated at T <= 1e5 K, keeps d ln k / d x_He+ of order
    n / n_cr,He(1e5 K) ~ 11 n; the unclamped fit gave ~1e217 n and a singular solver Jacobian."""
    expr = H2_collisional_dissociation(collider).rate_coefficient.subs(REDUCTIONS)
    k, dk = c_lambdify(ARGS, expr), c_lambdify(ARGS, sp.diff(expr, x_Hep))
    for Tv in (1e6, 1e8, 1e10):
        vals = (Tv, 1.0, 1.0 - 1e-6, 1e-20, 0.0944, 0.0, 0.0944, 1e21, 1e-13, 3e17)  # x_He+ = y: no neutral He
        assert np.isfinite(dk(*vals)) and abs(dk(*vals)) <= 1e4 * k(*vals)
