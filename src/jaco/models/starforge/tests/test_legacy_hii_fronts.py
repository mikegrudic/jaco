"""The legacy models' STARFORGE HII-front terms against a transcription of GIZMO's cooling.cc at starforge_dev 791588fcd:
front line masking of the metal-line tables and the C+ and H2 collision terms (CoolingRate,
RT_PHOTOION_FRONT_LINE_MASKING), the refractory depletion of the tables (GetCoolingRateWSpecies,
COOL_TABLE_REFRACTORY_GASFRAC), case-B recombination of H (find_abundances_and_rates, RT_PHOTOION_RECOMB_CASEB) and H2
photoionization (update_explicit_molecular_fraction, RT_CHEM_PHOTOION_H2). As in test_legacy_metal_nebular, the
collisional H ionization is the analytic KWH rate here and in the model; GIZMO interpolates a 2000-point table of it."""

import numpy as np
import pytest
import sympy as sp
from jaco.symbols import n_, x_, sanitize_symbols
from jaco.model_check import _c_lambdify
from jaco.interpolation import tables_in
from ..radiation import C_LIGHT
from ..h2_chemistry.gizmo_network import GizmoH2Network
from ...starforge_legacy import make_model as make_legacy
from ...starforge_legacy_RT_EUV import make_model as make_euv
from ...starforge_legacy_RT import make_model as make_rt
from .test_legacy_metal_nebular import tables, gizmo_species_rate, SOLAR, HII_IC, ELEMENTS, A, SIGMA  # noqa: F401
from .test_gizmo_H2_network import gizmo_dfdt
from ..symbols import T as T_sym, n_Htot, x_ as xs_, G_LW, NH, grad_v, dx as dx_sym, X_H, cosmicray_ionization_rate_H
from ..symbols import T_dust, Z_dust, f_dust, ISRF

S = sp.Symbol
K_COLL = lambda T: 5.85e-11 * np.sqrt(T) * np.exp(-157809.1 / T) / (1 + np.sqrt(T / 1e5))  # noqa: E731


@pytest.fixture(scope="module")
def models():
    return make_legacy(), make_euv(), make_rt()


def gizmo_shield(T, nH, gamma_12):
    nss = 0.0123 * (gamma_12 ** 0.66 if gamma_12 > 0 else 1) * 10 ** (0.173 * (np.log10(T) - 4))
    q = nH / nss
    return 0.98 / (1 + q ** 1.64) ** 2.28 + 0.02 / (1 + q * (1 + 1e-4 * nH ** 4)) ** 0.84


def gizmo_front_factor(T, nH, ne, nHp, nphot, gJH0, lgm, dx):
    """CoolingRate's front_other_electron_fac"""
    shield = gizmo_shield(T, nH, lgm * gJH0 / 1e-12)
    rate_local, rate_other = SIGMA * C_LIGHT * nphot, ne * nH * K_COLL(T)
    if gJH0 != 0:
        rate_other += gJH0 * shield
        rate_local += gJH0 * (lgm - 1) * shield
    fac = 1 - min(1, max(0, nHp) / ne) * rate_local / (rate_local + rate_other + 1e-56)
    f_mixed = min(1, 17.7 / (SIGMA * nH * dx + 1e-56))
    return 1 - (1 - f_mixed) * (1 - fac)


def gizmo_metal(tables, T, nH, ne, nHp, nphot, gJH0, lgm, dx, Z, gasfrac, mask):
    """LambdaMetal * nH^2 [erg cm^-3 s^-1], COOL_TABLE_REFRACTORY_GASFRAC = gasfrac, masking on or off"""
    logT, weight = np.log10(T), 1.0
    if 2e3 < T < 5e4:
        shield = gizmo_shield(T, nH, lgm * gJH0 / 1e-12)
        neb_weight = 1 / ((1 + np.exp(min(10 * (T - 2.75e4) / 1.5e4, 60))) * (1 + np.exp(min(10 * (3e3 - T) / 2e3, 60))))
        rate_local = SIGMA * C_LIGHT * nphot + gJH0 * (lgm - 1) * shield
        rate_other = ne * nH * K_COLL(T) + gJH0 * shield
        weight = 1 - neb_weight * rate_local / (rate_local + rate_other + 1e-56) * min(max(nHp, 0), 1)
    if mask:
        fac = gizmo_front_factor(T, nH, ne, nHp, nphot, gJH0, lgm, dx)
        weight = min(weight, fac)
    Zd = list(Z)
    if logT < 5:  # the depletion inside GetCoolingRateWSpecies, as a scaling of the species' abundances
        for k in (6, 7, 9, 10):  # Mg, Si, Ca, Fe
            Zd[k] = Z[k] * gasfrac
    metal = gizmo_species_rate(tables, nH, logT, Zd) * ne * weight
    if logT < 2:
        metal *= np.exp(-min((2 - logT) ** 2 / 0.1, 40))
    if metal > 0:
        metal *= (T - 2.73) / (T + 2.73)
    return metal * nH ** 2


def gizmo_lowtemp(T, nH, nHp, n_elec, f_molec, G0, column, Z_C, X_Hfrac, Y_Hefrac, fac):
    """(Lambda_Metals_Neutral, Lambda_H2 + Lambda_HD) per nHcgs^2 with the masked electrons and protons, before the
    truncation and CMB factors (no LVG cap: grad_v large)"""
    EXPmax, T3, sqrt_T, logT = 90.0, T / 1e3, np.sqrt(T), np.log10(T)
    n_elec_lowT, nHp_lowT = n_elec * fac, nHp * fac
    nH0 = 1 - nHp
    ncrit_CO, Sigma_crit_CO = 1.9e4 * sqrt_T, 3.0e-5 * T / Z_C
    f_Cplus_CCO = 1. / (1. + (nH / (340. * max(0.1, G0)))**2 / sqrt_T)
    Lambda_Cplus = Z_C * (4.7e-28 * (T**0.15 + 1.04e4*n_elec_lowT/sqrt_T) * np.exp(-min(91.211/T, EXPmax)) + 2.08e-29*np.exp(-min(23.6/T, EXPmax)))
    Lambda_CCO = Z_C * T*sqrt_T * 2.73e-31 / (1. + (nH/ncrit_CO)*(1. + 1.*max(column, 0.017)/Sigma_crit_CO))
    Lambda_Metals = f_Cplus_CCO * Lambda_Cplus + (1. - f_Cplus_CCO) * Lambda_CCO
    Lambda_H2_thick = (6.7e-19*np.exp(-min(5.86/T3, EXPmax)) + 1.6e-18*np.exp(-min(11.7/T3, EXPmax)) + 3.e-24*np.exp(-min(0.51/T3, EXPmax))
                       + 9.5e-22*T3**3.76*np.exp(-min(0.0022/(T3*T3*T3), EXPmax))/(1.+0.12*T3**2.1)) / nH
    Lambda_HD_thin = ((1.555e-25 + 1.272e-26*T**0.77)*np.exp(-min(128./T, EXPmax)) + (2.406e-25 + 1.232e-26*T**0.92)*np.exp(-min(255./T, EXPmax))) * np.exp(-min(T3*T3/25., EXPmax))
    q = logT - 3.
    poly = lambda c, v: sum(ci * v**i for i, ci in enumerate(c))  # noqa: E731
    L = max(nH0 - 2.*f_molec, 0) * X_Hfrac * 10**max(poly([-103., 97.59, -48.05, 10.8, -0.9032], logT), -50.)
    L += Y_Hefrac * 10**max(poly([-23.6892, 2.18924, -0.815204, 0.290363, -0.165962, 0.191914], q), -50.)
    L += f_molec * X_Hfrac * 10**max(poly([-23.9621, 2.09434, -0.771514, 0.436934, -0.149132, -0.0336383], q), -50.)
    L += nHp_lowT * X_Hfrac * 10**max(poly([-21.7167, 1.38658, -0.379153, 0.114537, -0.232142, 0.0585389], q), -50.)
    le = poly([-22.1903, 1.5729, -0.213351, 0.961498, -0.910232, 0.137497], q) if logT > 2.30103 else poly([-34.2862, -48.5372, -77.1212, -51.3525, -15.1692, -0.981203], q)
    L += n_elec_lowT * X_Hfrac * 10**max(le, -50.)
    f_HD = min(0.00126*f_molec, 4.0e-5*nH0)
    r = L / Lambda_H2_thick
    return nH0 * Lambda_Metals, f_molec * L / (1. + r) + f_HD * Lambda_HD_thin / (1. + (f_HD/f_molec)*r)


def gizmo_alpha_H(T, nH, ne, nphot, gJH0, lgm, caseB):
    """aHp of find_abundances_and_rates at the converged n_elec"""
    lam_A = np.sqrt(T / 3.148)
    aHp = 7.982e-11 / (lam_A * (1 + lam_A) ** 0.252 * (1 + np.sqrt(T / 7.036e5)) ** 1.748)
    if not caseB:
        return aHp
    necgs = ne * nH
    gJH0ne = 0.0
    if necgs > 1e-25 and gJH0 != 0:
        gJH0ne = max(gJH0 * lgm / necgs * gizmo_shield(T, nH, lgm * gJH0 / 1e-12), 1e-40)
    rt = SIGMA * C_LIGHT * nphot / (1e-56 + necgs)
    gJH0ne += rt
    lam_B = 315614. / T
    aHp_B = 2.753e-14 * lam_B ** 1.5 / (1. + (lam_B / 2.740) ** 0.407) ** 2.242
    w_B = rt / (1e-56 + gJH0ne + max(K_COLL(T), 1e-40))
    if aHp_B < aHp:
        aHp += w_B * (aHp_B - aHp)
    return aHp


def values(T, nH, ne, nHp, nphot, gJH0, lgm, dx, Z, switches, xH2=1e-3):
    """The model's symbols for GIZMO's state: n_Htot such that the model's nHcgs = 0.76 n_Htot / X is nH"""
    X = 1 - Z[0] - Z[1]
    nHt = nH * X / 0.76
    v = {S("T"): T, n_("Htot"): nHt, S("X"): X, S("z"): 0.0, S("C_2"): 1.0, S("C_3"): 1.0, S("f_metal"): 1.0,
         S("f_thick"): 1.0, S("f_IR_selfabs"): 1.0, S("f_recNUV"): 0.0, S("gamma_12_UVB"): lgm * gJH0 / 1e-12,
         S("gamma_mult_UVB"): lgm, S("sigma_HI"): SIGMA, n_("photon_EUV"): nphot, S("Δx"): dx, S("y"): Z[1] / (4 * X),
         S("G_0"): 1.0, S("N_H_cool"): 1e21, S("∇v"): 1.0, S("x_C,tot"): Z[2] / (12 * X), S("T_bg"): 2.73,
         n_("photon_IR"): 0.0, S("T_rad"): 10.0, S("hnu_EUV"): 20.0, **switches}
    xs = {"e-": ne, "H+": nHp, "H_2": xH2, "C+": 0.0, "CO": 0.0,
          **{el: Z[2 + k] / (A[el] * X) for k, el in enumerate(ELEMENTS)}}
    for s, val in xs.items():
        v[x_(s)], v[n_(s)] = val, val * nHt
    return v


_COMPILED = {}


def evaluate(e, v):
    syms = sorted(e.free_symbols, key=str)
    missing = [s for s in syms if s not in v]
    assert not missing, f"unset symbols {missing}"
    if e not in _COMPILED:
        _COMPILED[e] = _c_lambdify([sanitize_symbols(s) for s in syms], [sanitize_symbols(e)], tables_in([e]))
    return float(np.ravel(_COMPILED[e](*[np.array([float(v[s])]) for s in syms])[0])[0])


def heat_of(model, name, v):
    return -evaluate([p for p in model.subprocesses if p.name == name][0].heat, v)


ON = {S("f_refractory"): 0.0, S("f_front_mask"): 1.0, S("f_caseB"): 1.0, S("f_H2_EUV"): 1.0}
OFF = {S("f_refractory"): 1.0, S("f_front_mask"): 0.0, S("f_caseB"): 0.0, S("f_H2_EUV"): 0.0}

CASES = [  # T, nHcgs, ne, nHp, nphot, gJH0, lgm, dx
    (300.0, 100.0, 0.05, 0.05, 1e-3, 3.6e-14, 1.0, 3e18),  # cold partly ionized front cell, tau_cell 900
    (300.0, 100.0, 0.05, 0.05, 1e-3, 3.6e-14, 1.0, 3e16),  # the same, resolved: tau_cell 9, no masking
    (3000.0, 30.0, 0.3, 0.3, 1e-4, 3.6e-14, 1.0, 1e18),  # partly ionized, inside the nebular window
    (7000.0, 100.0, 1.0, 0.999, 1e-2, 3.6e-14, 1.0, 3e18),  # photoionized
    (7000.0, 100.0, 0.91, 0.9, 1e-12, 3.6e-14, 3.0, 3e18),  # local share ~1/2, long-range boost
    (8000.0, 1.0, 0.5, 0.5, 0.0, 3.6e-14, 1.0, 3e18),  # background and collisions only
    (2.e5, 1.0, 1.2, 1.0, 1e-3, 3.6e-14, 1.0, 3e18),  # above 1e5 K: no depletion
    (50.0, 1e4, 1e-4, 1e-4, 1e-6, 0.0, 1.0, 3e17),  # cold, no UV background
]


@pytest.mark.parametrize("Z", [SOLAR, HII_IC], ids=["solar", "HII_IC"])
@pytest.mark.parametrize("case", CASES)
@pytest.mark.parametrize("on", [True, False], ids=["defaults", "off"])
def test_tables_match_gizmo(tables, models, case, Z, on):
    """Tables with masking and depletion (RT models); depletion only (starforge_legacy, no RT_CHEM_PHOTOION)"""
    T, nH, ne, nHp, nphot, gJH0, lgm, dx = case
    v = values(*case, Z, ON if on else OFF)
    for model in models[1:]:
        g = gizmo_metal(tables, T, nH, ne, nHp, nphot, gJH0, lgm, dx, Z, 0.0 if on else 1.0, on)
        assert heat_of(model, "Metal line cooling", v) == pytest.approx(g, rel=1e-10, abs=1e-60)
    g = gizmo_metal(tables, T, nH, ne, nHp, 0.0, gJH0, 1.0, dx, Z, 0.0 if on else 1.0, False)
    v[n_("photon_EUV")], v[S("gamma_mult_UVB")] = 0.0, 1.0
    assert heat_of(models[0], "Metal line cooling", v) == pytest.approx(g, rel=1e-10, abs=1e-60)


@pytest.mark.parametrize("case", [c for c in CASES if c[0] < 1e4])
@pytest.mark.parametrize("on", [True, False], ids=["defaults", "off"])
def test_lowtemp_coolants_masked_as_gizmo(models, case, on):
    T, nH, ne, nHp, nphot, gJH0, lgm, dx = case
    Z, xH2 = SOLAR, 0.02
    v = values(*case, Z, ON if on else OFF, xH2=xH2)
    v[S("∇v")] = 1e3  # no LVG cap on CO
    X = 1 - Z[0] - Z[1]
    fac = gizmo_front_factor(T, nH, ne, nHp, nphot, gJH0, lgm, dx) if on else 1.0
    metals, molecules = gizmo_lowtemp(T, nH, nHp, ne, xH2, 1.0, 1e21 * 1.67262178e-24, 1.0, X, Z[1], fac)
    cmb = (T - 2.73) / (T + 2.73)
    for model in models[1:]:
        assert heat_of(model, "GIZMO C+, [CI] and CO cooling", v) == pytest.approx(nH**2 * metals * cmb, rel=1e-10)
        assert heat_of(model, "GIZMO H2 + HD cooling", v) == pytest.approx(nH**2 * molecules * cmb, rel=1e-10)


def test_masking_acts_only_on_unresolved_fronts(models):
    """tau_cell <= 17.7: the coolants see every electron; at tau_cell 900 the local photoelectrons are 98% removed"""
    resolved, unresolved = CASES[1], CASES[0]
    for case, expect in ((resolved, 1.0), (unresolved, None)):
        on = heat_of(models[1], "GIZMO C+, [CI] and CO cooling", values(*case, SOLAR, ON))
        off = heat_of(models[1], "GIZMO C+, [CI] and CO cooling", values(*case, SOLAR, OFF))
        if expect:
            assert on == pytest.approx(off, rel=1e-12)
        else:
            assert on < 0.9 * off


@pytest.mark.parametrize("case", CASES)
@pytest.mark.parametrize("on", [True, False], ids=["defaults", "off"])
def test_recombination_matches_gizmo(models, case, on):
    """Recombination rate and cooling of H+ with GIZMO's aHp (case-B share of the transported bands)"""
    T, nH, ne, nHp, nphot, gJH0, lgm, dx = case
    v = values(*case, SOLAR, ON if on else OFF)
    aHp = gizmo_alpha_H(T, nH, ne, nphot, gJH0, lgm, on)
    for model in models[1:]:
        p = [p for p in model.subprocesses if p.name == "Gas-phase recombination of H+"][0]
        heat = -evaluate(p.heat, v)
        assert heat == pytest.approx(1.036e-16 * T * ne * aHp * nHp * nH**2, rel=1e-10)
        # the H+ row takes the same coefficient: rate / heat = 1 / (1.036e-16 T) times the abundance rule's X / 0.76
        assert -evaluate(p.network["H+"].rhs, v) / heat == pytest.approx(v[S("X")] / 0.76 / (1.036e-16 * T), rel=1e-10)


def test_case_b_only_where_the_bands_ionize(models):
    """No band: case A; band-dominated: case B"""
    T, nH, ne = 8000.0, 100.0, 1.0
    lam = 315614. / T
    alpha_B = 2.753e-14 * lam ** 1.5 / (1. + (lam / 2.740) ** 0.407) ** 2.242
    for nphot, expect in ((0.0, gizmo_alpha_H(T, nH, ne, 0, 0, 1, False)), (1.0, alpha_B)):
        v = values(T, nH, ne, 0.999, nphot, 0.0, 1.0, 3e18, SOLAR, ON)
        p = [p for p in models[1].subprocesses if p.name == "Gas-phase recombination of H+"][0]
        alpha = -evaluate(p.heat, v) / (1.036e-16 * T * ne * 0.999 * nH**2)
        assert alpha == pytest.approx(expect, rel=1e-6)


H2_STATES = [(100.0, 30.0, 1e-3, 2e-3, 1e-10, 1e-14, 0.1, 1.0, 1e21, 3e-14, 3e18, 1.8, 1e-3),
             (3000.0, 300.0, 0.05, 0.05, 1e-6, 1e-10, 0.01, 10.0, 1e20, 1e-13, 1e18, 1.0, 1e-4),
             (8000.0, 3.0, 0.3, 0.31, 1e-3, 1e-6, 1e-3, 1.0, 1e19, 1e-14, 1e19, 1.0, 1e-2)]


@pytest.mark.parametrize("Tv,nH,xHp,xe,xHep,xHepp,fH2,GLW,NHv,gv,dxv,C2v,nphot", H2_STATES)
@pytest.mark.parametrize("on", [True, False], ids=["defaults", "off"])
def test_h2_photoionization_matches_gizmo(models, Tv, nH, xHp, xe, xHep, xHepp, fH2, GLW, NHv, gv, dxv, C2v, nphot, on):
    """x_b gains (4.6/3.1) sigma_HI c n_gamma / 2 (no self-shielding): the RT models' network against
    update_explicit_molecular_fraction's df/dt"""
    Xv, yv, Td, Zd = 0.7155, 0.0943, 15.0, 1.0
    xH0 = 1 - xHp
    vals = {T_sym: Tv, n_Htot: nH, xs_("H+"): xHp, xs_("e-"): xe, xs_("He+"): xHep, xs_("He++"): xHepp,
            xs_("H_2"): 0.5 * fH2 * xH0, G_LW: GLW, NH: NHv, grad_v: gv, dx_sym: dxv, S("C_2"): C2v, S("C_3"): C2v**3,
            S("y"): yv, X_H: Xv, T_dust: Td, Z_dust: Zd, f_dust: 1.0, ISRF: 1.0, xs_("Fe"): 3.4e-5,
            S("sigma_HI"): SIGMA, n_("photon_EUV"): nphot, S("f_H2_EUV"): 1.0 if on else 0.0}
    zeta = float(cosmicray_ionization_rate_H.subs(vals))
    G_EUV = (4.6 / 3.1) * SIGMA * C_LIGHT * nphot if on else 0.0
    dfdt = gizmo_dfdt(Tv, nH / Xv, xH0, xe, xHp, yv - xHep - xHepp, xHep, xHepp, fH2, Td, Zd, GLW,
                      xH0 * NHv * 1.67262178e-24, gv * dxv / 1e5, zeta, C2v, G_EUV)
    for model in models[1:]:
        p = [p for p in model.subprocesses if p.name == "GIZMO H2 network"][0]
        assert float((p.network["H_2"].rhs / n_Htot).subs(vals)) == pytest.approx(0.5 * xH0 * dfdt, rel=1e-6, abs=0)
    base = float((GizmoH2Network().network["H_2"].rhs / n_Htot).subs(vals))
    assert float(([p for p in models[0].subprocesses if p.name == "GIZMO H2 network"][0].network["H_2"].rhs
                  / n_Htot).subs(vals)) == pytest.approx(base, rel=1e-12)


def test_refractory_step_is_gizmos_away_from_1e5K_and_continuous():
    """refractory_gas_share: f_refractory below 1e5 K and 1 above, as GIZMO, beyond 0.2 dex of the step; continuous
    across it (a step leaves the net heating without a root wherever it changes sign there)"""
    from ..legacy_metal_nebular import refractory_gas_share
    f = sp.lambdify((T_sym, S("f_refractory")), refractory_gas_share(), "numpy")
    for fr in (0.0, 0.3):
        for Tv in (5e3, 6e4):
            assert f(Tv, fr) == pytest.approx(fr, rel=0, abs=1e-9)
        for Tv in (1.7e5, 1e6):
            assert f(Tv, fr) == pytest.approx(1.0, rel=1e-9, abs=0)
        assert abs(f(1e5 * (1 + 1e-9), fr) - f(1e5 * (1 - 1e-9), fr)) < 1e-6
