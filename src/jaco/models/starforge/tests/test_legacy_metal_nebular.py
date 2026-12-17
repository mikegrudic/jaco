"""starforge_legacy's metal-line tables and the legacy RT models' nebular term and handover against a transcription of
GIZMO's CoolingRate (cooling.cc at starforge_dev 51736c814: the RT_CHEM_PHOTOION nebular block, GetCoolingRateWSpecies
and the COOL_METAL_LINES_BY_SPECIES block in the GALSF_FB_FIRE_STELLAREVOLUTION > 2 form). The collisional H ionization
in the handover is the analytic KWH rate here and in the model; GIZMO interpolates a 2000-point table of it."""

from importlib.resources import files

import h5py
import numpy as np
import pytest
import sympy as sp
from jaco.symbols import n_, x_, sanitize_symbols
from jaco.model_check import _c_lambdify
from jaco.interpolation import tables_in
from ..radiation import C_LIGHT
from ...starforge_legacy import make_model as make_legacy
from ...starforge_legacy_RT_EUV import make_model as make_euv

S = sp.Symbol
SOLAR = [0.0142, 0.27030, 2.53e-3, 7.41e-4, 6.13e-3, 1.34e-3, 7.57e-4, 7.12e-4, 3.31e-4, 6.87e-5, 1.38e-3]
HII_IC = [0.02, 0.28, 2.53e-3, 7.41e-4, 6.13e-3, 1.20e-3, 5.91e-4, 6.83e-4, 4.09e-4, 6.44e-5, 1.17e-3]
ELEMENTS = ["C", "N", "O", "Ne", "Mg", "Si", "S", "Ca", "Fe"]
A = {"C": 12, "N": 14, "O": 16, "Ne": 20, "Mg": 24, "Si": 28, "S": 32, "Ca": 40, "Fe": 56}
SIGMA = 3.0e-18


@pytest.fixture(scope="module")
def tables():
    with h5py.File(str(files("jaco.models.starforge").joinpath("spcool_tables.hdf5")), "r") as f:
        ne = f["ne_over_nH_raw"][0].astype(float)
        lam = [f[f"{name}_cooling_raw"][0].astype(float) for name in
               ("Carbon", "Nitrogen", "Oxygen", "Neon", "Magnesium", "Silicon", "Sulfur", "Calcium", "Iron")]
    return ne, lam


@pytest.fixture(scope="module")
def models():
    return make_legacy(), make_euv()


def gizmo_species_rate(tables, nH, logT, Z):
    """GetCoolingRateWSpecies"""
    ne_tab, lam = tables
    dx = min(max((np.log10(nH) + 8.0) / 8.0 * 40, 0), 40)
    dy = min(max((logT - 2.0) / 7.0 * 175, 0), 175)
    ix0, iy0 = int(dx), int(dy)
    ix1, iy1 = min(ix0 + 1, 40), min(iy0 + 1, 175)
    dx, dy = dx - ix0, dy - iy0

    def interp(t):
        w1 = t[ix0, iy0] * (1 - dy) + t[ix0, iy1] * dy
        w2 = t[ix1, iy0] * (1 - dy) + t[ix1, iy1] * dy
        return w1 * (1 - dx) + w2 * dx
    zfac = 0.0127 / SOLAR[0]
    total = sum(interp(lam[k]) * Z[k + 2] / (SOLAR[k + 2] * zfac) for k in range(9))
    return total / interp(ne_tab)


def gizmo_terms(tables, T, nH, ne, nHp, nphot, gJH0, lgm, Z, f_metal=1):
    """(LambdaMetal, LambdaNeb) * nH^2 [erg cm^-3 s^-1]"""
    logT, metal_weight, neb = np.log10(T), 1.0, 0.0
    gamma_12 = lgm * gJH0 / 1e-12
    nss = 0.0123 * (gamma_12 ** 0.66 if gamma_12 > 0 else 1) * 10 ** (0.173 * (logT - 4))
    q = nH / nss
    shield = 0.98 / (1 + q ** 1.64) ** 2.28 + 0.02 / (1 + q * (1 + 1e-4 * nH ** 4)) ** 0.84
    if 2e3 < T < 5e4:
        T4 = T * 1e-4
        lnT4, ne_2 = np.log(T4), nH * ne / 100
        fit = 0.692 + lnT4 * (-0.586 + lnT4 * (0.816 + lnT4 * (-0.505 + lnT4 * (0.118 + lnT4 * (0.00766 - 0.00508 * lnT4)))))
        neb_metals = (Z[3] + Z[4] + Z[5] + Z[8]) / (SOLAR[3] + SOLAR[4] + SOLAR[5] + SOLAR[8])
        neb = (ne * nHp * neb_metals * 3.68e-23 * np.exp(-min(3.86 / T4, 100)) / np.sqrt(T4) * 10 ** fit
               / (1 + 0.12 * ne_2 ** (0.38 - 0.12 * lnT4)))
        neb_weight = 1 / ((1 + np.exp(min(10 * (T - 2.75e4) / 1.5e4, 60))) * (1 + np.exp(min(10 * (3e3 - T) / 2e3, 60))))
        rate_local = SIGMA * C_LIGHT * nphot + gJH0 * (lgm - 1) * shield
        k_coll = 5.85e-11 * np.sqrt(T) * np.exp(-157809.1 / T) / (1 + np.sqrt(T / 1e5))
        rate_other = ne * nH * k_coll + gJH0 * shield
        share = neb_weight * rate_local / (rate_local + rate_other + 1e-56)
        neb *= share
        metal_weight = 1 - share * min(max(nHp, 0), 1)
    metal = 0.0
    if f_metal:
        metal = gizmo_species_rate(tables, nH, logT, Z) * ne * metal_weight
        if logT < 2:
            metal *= np.exp(-min((2 - logT) ** 2 / 0.1, 40))
        if metal > 0:
            metal *= (T - 2.73) / (T + 2.73)
    return metal * nH ** 2, neb * nH ** 2


# The terms below are 51736c814's, which 791588fcd keeps with its HII-front build flags off (test_legacy_hii_fronts)
HII_FRONT_TERMS_OFF = {S("f_refractory"): 1.0, S("f_front_mask"): 0.0, S("f_caseB"): 0.0, S("f_H2_EUV"): 0.0}


def jaco_terms(model, T, nH, ne, nHp, nphot, gJH0, lgm, Z, f_metal=1):
    X = 1 - Z[0] - Z[1]
    nHt = nH * X / 0.76  # the model's nHcgs = 0.76 n_Htot / X is nH
    v = {S("T"): T, n_("Htot"): nHt, S("X"): X, S("z"): 0.0, S("C_2"): 1.0, S("f_metal"): f_metal, S("f_thick"): 1.0,
         S("gamma_12_UVB"): lgm * gJH0 / 1e-12, S("gamma_mult_UVB"): lgm, S("sigma_HI"): SIGMA,
         n_("photon_EUV"): nphot, S("Δx"): 3e18, **HII_FRONT_TERMS_OFF}
    xs = {"e-": ne, "H+": nHp, "C+": 0.0, "CO": 0.0, **{el: Z[2 + k] / (A[el] * X) for k, el in enumerate(ELEMENTS)}}
    for s, val in xs.items():
        v[x_(s)], v[n_(s)] = val, val * nHt
    out = []
    for name in ("Metal line cooling", "Nebular forbidden-line cooling"):
        p = [p for p in model.subprocesses if p.name == name]
        if not p:
            out.append(0.0)
            continue
        e = p[0].heat
        syms = sorted(e.free_symbols, key=str)
        f = _c_lambdify([sanitize_symbols(s) for s in syms], [sanitize_symbols(e)], tables_in([e]))
        out.append(-float(np.ravel(f(*[np.array([float(v[s])]) for s in syms])[0])[0]))
    return out


CASES = [  # T, nHcgs, ne, nHp, nphot, gJH0, lgm
    (7000.0, 100.0, 1.0, 0.999, 1e-2, 3.6e-14, 1.0),  # photoionized
    (7000.0, 100.0, 0.91, 0.9, 1e-12, 3.6e-14, 1.0),  # local share ~1/2
    (3000.0, 1.0, 0.3, 0.3, 1e-6, 3.6e-14, 1.0),  # partly ionized, below the 4e3-2e3 K taper's middle
    (1000.0, 10.0, 0.01, 0.01, 1e-3, 3.6e-14, 1.0),  # below the nebular window
    (2.5e4, 1e3, 1.1, 0.999, 1e-4, 3.6e-14, 3.0),  # high-T taper, long-range boost, table clamped in density
    (300.0, 1e4, 1e-4, 1e-4, 0.0, 3.6e-14, 1.0),  # neutral
    (7000.0, 100.0, 1.0, 0.999, 1e-2, 0.0, 1.0),  # no UV background
]


@pytest.mark.parametrize("Z", [SOLAR, HII_IC], ids=["solar", "HII_IC"])
@pytest.mark.parametrize("case", CASES)
def test_euv_terms_match_gizmo(tables, models, case, Z):
    T, nH, ne, nHp, nphot, gJH0, lgm = case
    f_metal = 1 if gJH0 > 0 else 0
    g = gizmo_terms(tables, T, nH, ne, nHp, nphot, gJH0, lgm, Z, f_metal)
    j = jaco_terms(models[1], T, nH, ne, nHp, nphot, gJH0, lgm, Z, f_metal)
    for a, b in zip(j, g):
        assert a == pytest.approx(b, rel=1e-10, abs=1e-60)


@pytest.mark.parametrize("Z", [SOLAR, HII_IC], ids=["solar", "HII_IC"])
@pytest.mark.parametrize("case", CASES)
def test_legacy_tables_without_handover(tables, models, case, Z):
    """Without RT_CHEM_PHOTOION GIZMO has no nebular term and the tables keep their full weight"""
    T, nH, ne, nHp, _, gJH0, lgm = case
    metal, neb = jaco_terms(models[0], T, nH, ne, nHp, 0.0, gJH0, lgm, Z)
    assert neb == 0.0
    g = gizmo_species_rate(tables, nH, np.log10(T), Z) * ne * nH ** 2
    g *= (T - 2.73) / (T + 2.73) if g > 0 else 1
    assert metal == pytest.approx(g, rel=1e-10)


def test_handover_follows_the_local_share(tables, models):
    """At full local photoionization in the window the tables go to (1 - neb_weight x_H+) and the nebular term to
    neb_weight; with no local field the tables keep full weight and the nebular term vanishes"""
    T, nH, ne, nHp = 7000.0, 100.0, 1.0, 0.999
    full = jaco_terms(models[1], T, nH, ne, nHp, 1.0, 3.6e-14, 1.0, SOLAR)
    none = jaco_terms(models[1], T, nH, ne, nHp, 0.0, 3.6e-14, 1.0, SOLAR)
    assert none[1] < 1e-6 * full[1]
    w = 1 / ((1 + np.exp(10 * (T - 2.75e4) / 1.5e4)) * (1 + np.exp(10 * (3e3 - T) / 2e3)))
    assert full[0] == pytest.approx(none[0] * (1 - w * nHp), rel=1e-6)
