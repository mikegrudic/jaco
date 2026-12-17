"""jaco.codegen._sympy_speedups returns what sympy returns, stays scoped, and leaves the generated code unchanged."""

import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
import sympy as sp
from sympy.core.basic import Basic
from sympy.core.expr import Expr
from sympy.functions.elementary.miscellaneous import MinMaxBase

import jaco
from jaco.codegen import _sympy_speedups as speedups
from jaco.codegen._sympy_speedups import sympy_speedups
from jaco.equation import Equation
from jaco.interpolation import Table, TableInterp2D, tables_in
from jaco.symbols import sanitize_symbols, xreplace_dag

needs_patches = pytest.mark.skipif(not speedups.SUPPORTED,
                                   reason=f"the speedups apply to sympy 1.14.x only, not {sp.__version__}")

x, y, z = sp.symbols("x y z", positive=True)
a, b = sp.symbols("a b")
f = sp.Function("f")


def shared(depth):
    """an expression whose tree has 2**depth leaves but whose DAG has O(depth) nodes"""
    e = x + y
    for i in range(depth):
        e = sp.log(e + i + 1) * y + sp.Max(e, z + i) * x
    return e


def patched():
    return {
        "_subs": Basic.__dict__["_subs"],
        "free_symbols": Basic.__dict__["free_symbols"],
        "diff": Expr.__dict__["diff"],
        "_is_connected": MinMaxBase.__dict__["_is_connected"],
        "Heaviside.eval": sp.Heaviside.__dict__["eval"],
    }


SUBS_CASES = [
    (x * y + sp.sin(x) ** 2, (x, a + 1)),
    (sp.Piecewise((x, x < y), (y, True)), (x, 2 * y)),
    (sp.Derivative(f(x), x) + f(x) * x, (x, y)),
    (x ** (y + 1) + sp.exp(x) * x, (x, z)),
    (sp.And(x < y, y < z), (y, 2)),
    (sp.Max(x, y + 1) + sp.Min(a, b), (y, x)),
    (1 / (x + 1) + sp.Heaviside(a - 1), {x: 0, a: -3}),
    (x * y * z + x * y, [(x * y, a), (z, 1)]),
    (x ** 2 + x ** 4, (x ** 2, b)),
    (Equation(sp.Symbol("lhs"), x * y - a), (a, x * y)),
    (shared(5), (y, b ** 2 + 1)),
    (shared(5), (x, 3)),
]


@needs_patches
@pytest.mark.parametrize("expr, sub", SUBS_CASES)
def test_subs_matches_sympy(expr, sub):
    args = sub if isinstance(sub, tuple) else (sub,)
    expected = sp.srepr(expr.subs(*args))
    with sympy_speedups() as active:
        assert active
        got = sp.srepr(expr.subs(*args))
    assert got == expected


@needs_patches
def test_free_symbols_and_diff_match_sympy():
    e = shared(5)
    expected_fs, expected_d = e.free_symbols, sp.srepr(e.diff(x))
    with sympy_speedups():
        fs = e.free_symbols
        fs.add(sp.Symbol("intruder"))  # the memo hands out copies
        assert e.free_symbols == expected_fs
        assert sp.srepr(e.diff(x)) == expected_d
        assert sp.srepr(sp.diff(e, x)) == expected_d


def test_dag_walks_match_sympy():
    e = shared(5) + sp.Symbol("n_H+") * sp.Symbol("x_e-")
    rule = {x: sp.Symbol("q"), sp.Symbol("n_H+"): sp.Symbol("n_Hp")}
    assert sp.srepr(xreplace_dag(e, rule)) == sp.srepr(e.xreplace(rule))
    m = sp.Matrix([[e, x], [0, a]])
    assert xreplace_dag(m, rule) == m.xreplace(rule)
    assert sanitize_symbols(e).free_symbols.isdisjoint({sp.Symbol("n_H+"), sp.Symbol("x_e-")})

    grid = np.linspace(1.0, 2.0, 3)
    t1, t2 = Table("t1", np.ones((3, 3)), [grid, grid]), Table("t2", np.zeros((3, 3)), [grid, grid])
    exprs = [shared(5) * TableInterp2D(x, y, t1), sp.Matrix([TableInterp2D(y, x, t2), 1])]
    assert list(tables_in(exprs)) == ["t1", "t2"]


@needs_patches
def test_min_max_small_arguments_unchanged():
    w = sp.exp(x)  # (y + 1)*w dominates y*w, which takes factor_terms to see
    expected = sp.Max((y + 1) * w, y * w)
    assert expected == (y + 1) * w
    with sympy_speedups():
        assert sp.Max((y + 1) * w, y * w) == expected


@needs_patches
def test_min_max_large_arguments_kept_but_equal():
    w = sum(sp.exp(k * x) / (k + y) for k in range(1, 30))
    assert len(set(sp.preorder_traversal(w))) > speedups.BIG_ARGUMENT
    expected = sp.Max((y + 1) * w, y * w)
    assert expected == (y + 1) * w
    with sympy_speedups():
        got = sp.Max((y + 1) * w, y * w)
    assert isinstance(got, sp.Max) and len(got.args) == 2  # the dominated argument stays
    rng = np.random.default_rng(1)
    for xv, yv in rng.uniform(0.1, 2.0, (5, 2)):
        point = {x: xv, y: yv}
        assert float(got.subs(point)) == pytest.approx(float(expected.subs(point)), rel=1e-14)


@needs_patches
def test_heaviside():
    with sympy_speedups():
        assert sp.Heaviside(x + 1) == 1
        assert sp.Heaviside(-x - 1) == 0
        with pytest.raises(ValueError):
            sp.Heaviside(1 + sp.I * x)


@needs_patches
def test_patches_scoped():
    before = patched()
    with sympy_speedups():
        inside = patched()
        assert all(inside[k] is not before[k] for k in before)
        with sympy_speedups() as nested:
            assert nested
        assert patched() == inside  # leaving a nested block keeps the patches
    assert patched() == before
    with pytest.raises(RuntimeError):
        with sympy_speedups():
            raise RuntimeError
    assert patched() == before


def test_disabled(monkeypatch):
    before = patched()
    monkeypatch.setenv("JACO_SYMPY_SPEEDUPS", "0")
    with sympy_speedups() as active:
        assert not active and patched() == before
    monkeypatch.delenv("JACO_SYMPY_SPEEDUPS")
    monkeypatch.setattr(speedups, "SUPPORTED", False)  # any sympy but 1.14.x
    with sympy_speedups() as active:
        assert not active and patched() == before


SPCOOL = Path(jaco.__file__).parent / "models" / "starforge" / "spcool_tables.hdf5"


@needs_patches
@pytest.mark.skipif(not SPCOOL.exists(), reason="spcool_tables.hdf5 not built")
def test_codegen_identical_without_speedups(tmp_path):
    """starforge_legacy exercises every patch, Min/Max with large arguments included"""
    env = dict(os.environ, JACO_CODEGEN_CACHE="0")
    env["PYTHONPATH"] = os.pathsep.join([str(Path(jaco.__file__).resolve().parents[1])]
                                        + [p for p in [env.get("PYTHONPATH")] if p])
    procs = {flag: subprocess.Popen([sys.executable, "-m", "jaco.codegen.gizmo.gizmo", "starforge_legacy", "--language",
                                     "c", "--ext", ".cc", "--output-dir", str(tmp_path / flag)],
                                    env=dict(env, JACO_SYMPY_SPEEDUPS=flag), stdout=subprocess.DEVNULL)
             for flag in ("1", "0")}
    outs = {}
    for flag, proc in procs.items():
        assert proc.wait() == 0
        outs[flag] = {p.name: (hdf5_contents(p) if p.suffix == ".hdf5" else p.read_bytes())
                      for p in sorted((tmp_path / flag).iterdir())}
    assert outs["1"].keys() == outs["0"].keys()
    assert [n for n in outs["1"] if not equal(outs["1"][n], outs["0"][n])] == []


def hdf5_contents(path):
    import h5py

    with h5py.File(path, "r") as h:
        return {"": dict(h.attrs)} | {name: (h[name][()], dict(h[name].attrs)) for name in h}


def equal(u, v):
    if isinstance(u, bytes):
        return u == v
    try:
        np.testing.assert_equal(u, v)
        return True
    except AssertionError:
        return False
