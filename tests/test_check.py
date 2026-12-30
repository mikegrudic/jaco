"""jaco.check: every rate, its partials, the outputs and the reduced system over a (T, n, x) grid with the generated
C code's float semantics. The shipped models must pass; seeded defects must be found. The shipped models run on a
subsampled grid; JACO_CHECK_FULL=1 runs the standard one (minutes in total)."""

import os
from importlib import import_module

import numpy as np
import pytest
import sympy as sp

import jaco
from jaco.declarations import Parameter, Species
from jaco.model import Model
from jaco.model_check import CheckGrid, _interp1d_const, _table_function
from jaco.processes import CollisionalIonization, GasPhaseRecombination, ThermalTerm

FULL = os.environ.get("JACO_CHECK_FULL") == "1"
T, n_Htot = sp.Symbol("T"), sp.Symbol("n_Htot")
pdv = ThermalTerm(sp.Symbol("pdv_work"), name="PdV work")
GRID = CheckGrid(np.logspace(np.log10(3.0), 9, 6), np.logspace(-3, 9, 3), n_random=2)


def toy(*extra, parameters=()):
    return Model([CollisionalIonization("H"), GasPhaseRecombination("H+"), pdv, *extra], solve_vars=["u", "T", "H+"],
                 time_dependent=["T"], species=[Species("H"), Species("H+"), Species("e-")], parameters=parameters)


@pytest.mark.slow
@pytest.mark.parametrize("name", ["starforge", "starforge_legacy", "starforge_legacy_RT", "wind_comparison", "popsicle"])
def test_shipped_models_pass(name):
    report = jaco.check(import_module(f"jaco.models.{name}").make_model(), "standard" if FULL else GRID, name=name)
    assert report.ok, report.summary()


def test_toy_model_passes():
    report = jaco.check(toy(), "quick")
    assert report.ok, report.summary()
    assert "OK" in report.summary() and report.n_points == 7 * 4 * 4  # floor, trace, at cap, 30% of cap


def test_nonfinite_rate_is_found_with_its_process():
    report = jaco.check(toy(ThermalTerm(-1e-25 * n_Htot**2 * sp.sqrt(T - 100), name="bad sqrt")), "quick")
    assert not report.ok
    found = {(f.what, f.quantity) for f in report.nonfinite}
    assert ("process 'bad sqrt' row heat", "value") in found and ("system row T", "value") in found
    assert all(f.example["T"] < 100 for f in report.nonfinite)


def test_underflow_times_infinity_is_found():
    """y log y -> 0 as y -> 0 in exact arithmetic, but y = x_H+^20 underflows to 0 at a floored x_H+ and the C code
    computes 0 * -inf = nan"""
    y = sp.Symbol("x_H+") ** 20
    report = jaco.check(toy(ThermalTerm(1e-25 * n_Htot**2 * y * sp.log(y), name="underflow")), "quick")
    bad = {f.quantity: f for f in report.nonfinite if f.what == "process 'underflow' row heat"}
    assert "value" in bad and bad["value"].example["x_H+"] < 1e-15


class WrongExp(sp.Function):
    """exp with a wrong derivative"""
    def fdiff(self, argindex=1):
        return 2 * self


def test_wrong_jacobian_is_found(monkeypatch):
    from jaco.model_check import _CSemanticsPrinter
    monkeypatch.setattr(_CSemanticsPrinter, "_print_WrongExp", lambda self, e: f"numpy.exp({self._print(e.args[0])})",
                        raising=False)
    report = jaco.check(toy(ThermalTerm(-1e-25 * n_Htot**2 * WrongExp(-T / 1e4), name="wrong derivative")), "quick")
    assert not report.nonfinite
    found = {(f.what, f.quantity) for f in report.jacobian}
    assert ("process 'wrong derivative' row heat", "d/dT") in found
    assert ("system row T", "Jacobian d/dT") in found


class WrongLinear(sp.Function):
    """the identity with a derivative of 2"""
    def fdiff(self, argindex=1):
        return sp.Integer(2)


def band_toy(power):
    """the toy plus a radiation band (floor 0, as the RT models' bands) that a heating term absorbs"""
    from jaco.processes import Transfer
    band = Species("photon_test", "radiation", "a test band", floor=0.0)
    absorb = Transfer(power, {"photon_test": -1 / n_Htot, "heat": 1}, name="band absorption")
    return Model([CollisionalIonization("H"), GasPhaseRecombination("H+"), pdv, absorb],
                 solve_vars=["u", "T", "H+", "photon_test"], time_dependent=["T", "photon_test"],
                 species=[Species("H"), Species("H+"), Species("e-"), band])


def test_curved_partial_at_an_empty_band_is_not_flagged():
    """at a floored variable only a forward difference exists, first-order in its step: a rate saturating on a scale
    near that step is compared through the two steps' Richardson extrapolation"""
    xg = sp.Symbol("x_photon_test")
    report = jaco.check(band_toy(1e-25 * n_Htot**2 * xg / (xg + 3e-16)), "quick")
    assert not report.jacobian, report.summary()


def test_wrong_partial_at_an_empty_band_is_found(monkeypatch):
    from jaco.model_check import _CSemanticsPrinter
    monkeypatch.setattr(_CSemanticsPrinter, "_print_WrongLinear", lambda self, e: f"({self._print(e.args[0])})",
                        raising=False)
    xg = sp.Symbol("x_photon_test")
    report = jaco.check(band_toy(1e-25 * n_Htot**2 * WrongLinear(xg / 3e-16)), "quick")
    assert ("process 'band absorption' row heat", "d/dx_photon_test") in {(f.what, f.quantity) for f in report.jacobian}


def test_undeclared_symbol_is_flagged():
    report = jaco.check(toy(ThermalTerm(1e-25 * sp.Symbol("G0") * n_Htot, name="typo")), "quick")
    assert report.undeclared == ["G0"] and not report.ok


def test_parameter_without_default_is_reported_unless_given():
    m = toy(ThermalTerm(1e-25 * sp.Symbol("Gamma") * n_Htot, name="heating"), parameters=[Parameter("Gamma")])
    assert jaco.check(m, "quick").missing_values == ["Gamma"]
    assert jaco.check(m, "quick", params={"Gamma": 2.0}).ok


def test_helpers_follow_the_generated_c():
    assert list(_interp1d_const([0.5, 1.5, 2.5, 3.0, 7.0], [1.0, 2.0, 3.0], [10.0, 20.0])) == [10, 10, 20, 20, 20]
    data = np.arange(12.0).reshape(3, 4)
    t = {"t": {"ndim": 2, "shape": (3, 4), "log_axes": [0, 0], "data": data,
               "axis0_min": 0.0, "axis0_max": 2.0, "axis1_min": 0.0, "axis1_max": 3.0}}
    f = _table_function(t)
    assert f((1.5, 2.5), "t", -1) == pytest.approx(4 * 1.5 + 2.5)
    assert f((1.5, 2.5), "t", 0) == pytest.approx(4.0) and f((1.5, 2.5), "t", 1) == pytest.approx(1.0)
    assert f((5.0, 2.5), "t", -1) == pytest.approx(8 + 2.5) and f((5.0, 2.5), "t", 0) == 0.0  # clamped: zero slope


# --------------------------------------------------------------------------- #
# extrapolation
# --------------------------------------------------------------------------- #

def runaway(T_fit):
    """a cooling term on a fit that runs away as exp(T / 10 K)"""
    return ThermalTerm(-1e-25 * n_Htot**2 * sp.exp(T_fit / 10), name="runaway fit")


def test_an_extrapolated_fit_is_flagged_and_its_clamp_clears_it():
    from jaco.fit_ranges import fit_input
    flagged = jaco.check(toy(runaway(T)), "envelope", fd=False).extrapolation
    assert [(f.process, f.variable) for f in flagged] == [("runaway fit", "T")]
    assert flagged[0].worst > 1e8 and flagged[0].example["T"] > 1e7 and flagged[0].driver == "undeclared"
    clamped = runaway(fit_input(T, hi=1e3, source="test", reason="test"))
    assert not jaco.check(toy(clamped), "envelope", fd=False).extrapolation


def test_a_boltzmann_factor_in_cold_gas_is_not_flagged():
    """exp(-E/kT) has d ln r / d ln T = E/kT: 3e5 for E/k = 3e5 K at T = 1 K, physics rather than extrapolation"""
    hot_line = ThermalTerm(-1e-20 * n_Htot**2 * sp.exp(-3e5 / T), name="hot line")
    report = jaco.check(toy(hot_line), "envelope", fd=False)
    assert not report.extrapolation, report.summary()


def test_the_driver_is_the_declared_input_and_acceptance_is_reported():
    from jaco.fit_ranges import ACCEPTED, accept_extrapolation, fit_input
    wide = runaway(fit_input(T, hi=1e9, source="too wide", reason="test"))
    (f,) = jaco.check(toy(wide), "envelope", fd=False).extrapolation
    assert f.driver == "T (too wide)" and f.driver_sensitivity > 1e7 and not f.accepted
    accept_extrapolation("runaway fit", "T", reason="a test")
    try:
        report = jaco.check(toy(wide), "envelope", fd=False)
        assert report.extrapolation[0].accepted == "a test" and not report.unresolved
    finally:
        ACCEPTED.pop("runaway fit")


def test_an_abundance_sensitivity_is_measured_against_mass_action():
    """a rate of order 2 in x_H+ is not flagged at any abundance; one through exp(1e9 x_H+) is"""
    x = sp.Symbol("x_H+")
    order_2 = ThermalTerm(-1e-25 * n_Htot**2 * x**2, name="order 2")
    assert not jaco.check(toy(order_2), "envelope", fd=False).extrapolation
    steep = ThermalTerm(-1e-25 * n_Htot**2 * sp.exp(1e9 * x), name="steep in x")
    found = {(f.process, f.variable) for f in jaco.check(toy(steep), "envelope", fd=False).extrapolation}
    assert ("steep in x", "x_H+") in found


@pytest.mark.slow
def test_the_unclamped_he_critical_density_is_flagged(monkeypatch):
    """GA08's He critical-density fit without its T <= 1e5 K limit makes starforge's H2 collisional dissociation rows
    depend on the He abundance as exp(500) where He is fully ionized"""
    import jaco.models.starforge.h2_chemistry.collisional_dissociation as cd
    real = cd.fit_input
    monkeypatch.setattr(cd, "fit_input", lambda x, lo=None, hi=None, **kw:
                        x if kw["source"].startswith("Dove") else real(x, lo, hi, **kw))
    model = import_module("jaco.models.starforge").make_model()
    grid = CheckGrid(np.logspace(4, 10, 4), np.logspace(0, 8, 3), margin=0.0)
    found = {(f.process, f.variable): f.worst for f in jaco.check(model, grid, fd=False).extrapolation}
    for c in ("H", "e-"):
        for v in ("x_He+", "x_He++"):
            assert found[(f"Collisional dissociation of H_2 by {c}", v)] > 1e100


EXTRAPOLATING = {"popsicle": "H2 collisional dissociation: the H critical-density fit evaluated past its range"}
NONFINITE_AT_EDGES = {"starforge_legacy", "starforge_legacy_RT", "starforge_legacy_RT_EUV", "popsicle"}
RT_FIELD = dict(rsol=1e-3, sigma_HI=3e-18, eps_HI=4.8e-12, hnu_EUV=20.0, T_rad=30.0, T_CMB=2.73, rho=2.3e-22,
                Z_metals=0.014, gamma_eos=5 / 3.0, Z_d=1.0, **{"Δx": 3e18})  # host-filled parameters of the RT models


@pytest.mark.slow
@pytest.mark.parametrize("name", ["lancaster26", "nelson", "popsicle", "starforge", "starforge_ledger",
                                  "starforge_ledger_db", "starforge_ledger_nochemheat", "starforge_legacy",
                                  "starforge_legacy_RT", "starforge_legacy_RT_EUV", "starforge_noneq", "toy",
                                  "wind_comparison"])
def test_extrapolation_on_the_host_envelope(name):
    """Over what the host hands the solver (T 1-1e10 K, n_Htot up to 1e16, budgets used up), no process row
    extrapolates a fit unless accepted, and every value and partial is finite."""
    params = RT_FIELD if name.startswith("starforge_legacy_RT") else None
    report = jaco.check(import_module(f"jaco.models.{name}").make_model(), "envelope", params=params, name=name,
                        fd=False)
    print(report.summary(limit=200))
    if report.unresolved and name in EXTRAPOLATING:
        pytest.xfail(EXTRAPOLATING[name])
    assert not report.unresolved, report.summary()
    if report.nonfinite and name in NONFINITE_AT_EDGES:
        pytest.xfail("non-finite H2 cooling partials at T = 1 K, popsicle HD cooling at x_H = 0: mikegrudic/jaco#94")
    assert not report.nonfinite, report.summary()
