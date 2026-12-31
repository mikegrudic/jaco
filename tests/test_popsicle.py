"""popsicle's rate fits where the host can take them"""

import pytest
import sympy as sp

from jaco.models.popsicle import rates
from jaco.models.starforge.symbols import T, n_Htot, x_


@pytest.mark.parametrize("rate", [rates.k17_hunter, rates.k27_hunter])
def test_h2_dissociation_bounded_where_h_is_used_up(rate):
    """With all H in H2 (x_H = 0 at the H budget's end) in hot gas, the H critical-density fit, evaluated at
    T <= 1e5 K, keeps d ln k / d x_H2 of order n / n_cr,H(1e5 K); the fit at any T gave ~1e14 n at 1e10 K."""
    x_H2 = x_("H_2")
    ln_k = rate().args[0].subs(x_("H"), 1 - 2 * x_H2)
    d = sp.lambdify((T, n_Htot, x_H2), sp.diff(ln_k, x_H2))
    for Tv in (1e8, 1e10):
        for n in (1.0, 1e16):
            assert abs(d(Tv, n, 0.5)) <= 10 * n, (Tv, n)


@pytest.mark.parametrize("rate", [rates.k17_hunter, rates.k27_hunter])
def test_h2_dissociation_holds_its_high_density_rate_in_hot_gas(rate):
    """At high density the rate is Martin+96's, which is fitted up to 4.5e4 K and held at that value above; the fit at
    any T fell to 1e-15 cm^3 s^-1 at 1e6 K and 1e-177 at 1e10 K."""
    x_H2 = x_("H_2")
    ln_k = sp.lambdify((T, n_Htot, x_H2), rate().args[0].subs(x_("H"), 1 - 2 * x_H2))
    edge = ln_k(4.5e4, 1e16, 1e-6)
    for Tv in (1e5, 1e6, 1e10):
        assert ln_k(Tv, 1e16, 1e-6) >= edge - 1e-9, Tv
