"""The legacy models against a transcription of GIZMO's cooling.cc, eos.cc and rt_utilities.cc at starforge_dev
791588fcd, for the terms that changed there after the models' transcription: the optically-thick cap's area per H
nucleus, the sputtering cut-off inside the gas-dust coupling coefficient, and the scope of the IR self-absorption
factor (the H2 network is checked in test_gizmo_H2_network, the IR exchange in test_legacy_rt)."""

import numpy as np
import pytest
import sympy as sp
from jaco.symbols import n_
from .. import optically_thick as ot
from ..symbols import T, n_Htot, X_H
from ..dust_balance import N_H_cool
from ..dust_opacity import dust_survival
from .. import radiation as rt
from ...starforge_legacy import make_model as make_legacy
from ...starforge_legacy_RT_EUV import make_model as make_euv
from ...starforge_legacy_RT import make_model as make_rt, SELF_ABSORBED
from .test_legacy_hii_fronts import values, evaluate, ON, SOLAR

S = sp.Symbol
PROTONMASS = 1.67262178e-24


@pytest.fixture(scope="module")
def models():
    return make_legacy(), make_euv(), make_rt()


def gizmo_thick_limit(n_Htot, X, T, N_H, kappa):
    """Lambda_Thick_BlackBody nHcgs^2, effective_area = (m_p / HYDROGEN_MASSFRAC) / Sigma"""
    nHcgs = 0.76 * n_Htot / X
    Sigma = N_H * PROTONMASS
    return 5.67e-5 * T**4 * (PROTONMASS / 0.76) / Sigma / ((1 + kappa * Sigma) * nHcgs) * nHcgs**2


def test_thick_limit_per_h_nucleus(models):
    L = sp.lambdify((n_Htot, X_H, T, N_H_cool, ot.kappa_thick), ot.thick_limit(1 / 0.76), "numpy")
    grid = np.meshgrid(np.logspace(0, 18, 7), [0.7155], np.logspace(0.5, 4, 6), np.logspace(18, 27, 5),
                       np.logspace(-1, 2, 4), indexing="ij")
    assert np.allclose(L(*grid), gizmo_thick_limit(*grid), rtol=1e-12, atol=0)
    f = dict(models[0].intermediates)[ot.F_THICK]
    assert f == ot.smooth_cap_factor(ot.Q_THICK, ot.thick_limit(1 / 0.76))


def gizmo_coeff(Tv, Z_sol, fdust):
    """gas_dust_heating_coeff, with the sputtering cut-off above 3e5 K"""
    if Tv > 3e5:
        fdust *= np.exp(-min(((Tv - 3e5) / 2e5) ** 2, 40.))
    return 1.116e-32 * np.sqrt(Tv) * (1 - 0.8 * np.exp(-75 / Tv)) * Z_sol * fdust


def truncation(Tv):
    dx = (np.log10(Tv) - 4.5) / 0.2
    return np.exp(-min(dx * dx, 40.)) if np.log10(Tv) > 4.5 else 1.0


@pytest.mark.parametrize("Tv", [50.0, 2e4, 1e5, 4e5, 5e5])  # below where GIZMO caps the exponents at 40
def test_gas_dust_coupling_carries_the_sputtering_cutoff(models, Tv):
    """Gas side: CoolingRate's LambdaDust (coefficient x 10^4.5 K truncation); dust side: dust_dEdt's coefficient; the
    5-band model: rt_ir_lambdadust's coefficient (no truncation), with the dust surviving at Td"""
    Td, nH = 30.0, 100.0
    v = values(Tv, nH, 1e-3, 1e-3, 0.0, 0.0, 1.0, 3e18, SOLAR, ON)
    v.update({S("Td"): Td, S("Z_d"): 1.3, S("f_d"): 0.8})
    for model in models[:2]:
        gas = evaluate([p for p in model.subprocesses if p.name == "Gas-dust collisions"][0].heat, v)
        beyond = [p for p in model.subprocesses if p.name == "Gas-dust collisions, dust side beyond the truncation"][0]
        dust = -gas + evaluate(beyond.network["dust heat"].rhs, v)
        c = gizmo_coeff(Tv, 1.3, 0.8) * nH**2
        assert gas == pytest.approx(-c * truncation(Tv) * (Tv - Td), rel=1e-10, abs=1e-300)
        assert dust == pytest.approx(c * (Tv - Td), rel=1e-10, abs=1e-300)
    p = [p for p in models[2].subprocesses if p.name == "Gas-dust collisions"][0]
    fd = float(dust_survival(sp.Float(Td)))
    assert evaluate(p.heat, v) == pytest.approx(-gizmo_coeff(Tv, 1.3, fd) * nH**2 * (Tv - Td), rel=1e-10, abs=1e-300)


def test_self_absorption_scales_only_the_gas_radiation(models):
    """CoolingRate (RT_INFRARED): fcorr on the line and continuum emission and the line-absorption heating; collisional
    ionization, Compton, cosmic-ray, photoionization and photoelectric heating unscaled"""
    f = S("f_IR_selfabs")
    scaled = set()
    for p in models[2].subprocesses:
        h = p.network.get("heat")
        if h is not None and f in sp.sympify(h.rhs).free_symbols:
            scaled.add(p.name)
    assert scaled - {rt.GAS_IR_EXCHANGE} == SELF_ABSORBED  # the exchange takes 1 - fcorr as its weight
    assert {"Collisional Ionization of H", "Cosmic ray heating", "Photoelectric Heating", "Inverse Compton cooling (CMB)",
            "Inverse Compton cooling (RT bands)", "Photoionization of H by the ionizing band"}.isdisjoint(scaled)
