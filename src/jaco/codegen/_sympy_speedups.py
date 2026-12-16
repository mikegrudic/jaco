"""Faster sympy for code generation: walk expression DAGs instead of trees.

A model's rate equations, Jacobian and outputs share most of their subexpressions, so as a DAG they are thousands of
nodes but as a tree millions. Several sympy operations walk the tree. Inside ``sympy_speedups()``:

- ``_subs`` (hence ``subs``), ``free_symbols`` and single-variable ``diff`` are memoized per node; they return what
  sympy returns.
- ``Min``/``Max`` skip sympy's second ``factor_terms`` pass in ``_is_connected``, whose result is discarded, and skip
  its first pass when an argument exceeds ``BIG_ARGUMENT`` nodes. The first skip changes nothing; the second can keep
  an argument that the other dominates, which is still correct but changes the generated code.
- ``Heaviside`` checks its argument for an imaginary part, which only ever raises an error, only for small arguments.

The patches reach into sympy internals, so they are applied only on sympy 1.14.x; elsewhere, or with
JACO_SYMPY_SPEEDUPS=0, the context manager does nothing and sympy runs at its own speed. The patches are global while
active, so do not use sympy from other threads meanwhile.
"""

import contextlib
import os
import re

import sympy

SUPPORTED = re.match(r"1\.14(\.|$)", sympy.__version__) is not None
if SUPPORTED:
    from sympy import S
    from sympy.core.basic import Basic, _aresame
    from sympy.core.cache import clear_cache
    from sympy.core.expr import Expr
    from sympy.core.exprtools import factor_terms
    from sympy.core.logic import fuzzy_not
    from sympy.functions.elementary.complexes import im
    from sympy.functions.elementary.miscellaneous import Max, Min, MinMaxBase
    from sympy.functions.special.delta_functions import Heaviside

BIG_ARGUMENT = 60  # DAG nodes above which Min/Max does not look for a dominated argument
_MISSING = object()


def enabled():
    """Whether sympy_speedups() patches anything: sympy 1.14.x and JACO_SYMPY_SPEEDUPS is not 0"""
    return SUPPORTED and os.environ.get("JACO_SYMPY_SPEEDUPS", "1") != "0"


def _dag_size_exceeds(e, limit, memo):
    r = memo.get(e)
    if r is None:
        seen, stack = set(), [e]
        while stack and len(seen) <= limit:
            n = stack.pop()
            if n not in seen:
                seen.add(n)
                stack.extend(n.args)
        r = memo[e] = len(seen) > limit
    return r


class _Patches:
    def __init__(self):
        self.subs_memo = {}  # (old, new) -> {node: node._subs(old, new)}
        self.fs_memo = {}
        self.diff_memo = {}
        self.big_memo = {}
        self.saved = []

    def _set(self, cls, name, value):
        self.saved.append((cls, name, cls.__dict__[name]))
        setattr(cls, name, value)

    def apply(self):
        orig_subs = Basic.__dict__["_subs"]
        orig_fs = Basic.__dict__["free_symbols"].fget
        orig_diff = Expr.__dict__["diff"]
        patches = self

        def _subs(self, old, new, **hints):
            if hints:
                return orig_subs(self, old, new, **hints)
            try:
                memo = patches.subs_memo.setdefault((old, new), {})
            except TypeError:  # unhashable
                return orig_subs(self, old, new)
            return _dag_subs(self, old, new, memo)

        def free_symbols(self):
            r = patches.fs_memo.get(self)
            if r is None:
                r = patches.fs_memo[self] = orig_fs(self)
            return set(r)

        def diff(self, *symbols, **assumptions):
            if len(symbols) != 1 or assumptions:
                return orig_diff(self, *symbols, **assumptions)
            key = (self, symbols[0])
            try:
                r = patches.diff_memo.get(key)
            except TypeError:  # unhashable
                return orig_diff(self, *symbols)
            if r is None:
                r = patches.diff_memo[key] = orig_diff(self, symbols[0])
            return r

        def big(e):
            return _dag_size_exceeds(e, BIG_ARGUMENT, patches.big_memo)

        def _is_connected(cls, x, y):
            # sympy 1.14's MinMaxBase._is_connected, but for the factor_terms passes
            for i in range(2):
                if x == y:
                    return True
                t, f = Max, Min
                for op in "><":
                    for j in range(2):
                        try:
                            if op == ">":
                                v = x >= y
                            else:
                                v = x <= y
                        except TypeError:
                            return False  # non-real arg
                        if not v.is_Relational:
                            return t if v else f
                        t, f = f, t
                        x, y = y, x
                    x, y = y, x  # run next pass with reversed order relative to start
                if i == 1 or big(x) or big(y):
                    return False
                x = factor_terms(x - y)
                y = S.Zero
            return False

        def heaviside_eval(cls, arg, H0=S.Half):
            # sympy 1.14's Heaviside.eval, with the imaginary-part check only for small arguments
            if arg.is_extended_negative:
                return S.Zero
            elif arg.is_extended_positive:
                return S.One
            elif arg.is_zero:
                return H0
            elif arg is S.NaN:
                return S.NaN
            elif not big(arg) and fuzzy_not(im(arg).is_zero):
                raise ValueError("Function defined only for Real Values. Complex part: %s  found in %s ." % (
                    repr(im(arg)), repr(arg)))

        self._set(Basic, "_subs", _subs)
        self._set(Basic, "free_symbols", property(free_symbols))
        self._set(Expr, "diff", diff)
        self._set(MinMaxBase, "_is_connected", classmethod(_is_connected))
        self._set(Heaviside, "eval", classmethod(heaviside_eval))

    def restore(self):
        for cls, name, value in reversed(self.saved):
            setattr(cls, name, value)
        self.saved.clear()


def _dag_subs(expr, old, new, memo):
    """Basic._subs(expr, old, new) without hints, visiting each distinct node once"""
    r = memo.get(expr, _MISSING)
    if r is not _MISSING:
        return r
    stack = [(expr, False)]
    while stack:
        n, expanded = stack.pop()
        if n in memo:
            continue
        if not expanded:
            if n == old and _aresame(n, old):
                memo[n] = new
                continue
            rv = n._eval_subs(old, new)
            if rv is not None:
                memo[n] = rv
                continue
            stack.append((n, True))
            stack.extend((a, False) for a in n.args if hasattr(a, "_eval_subs") and a not in memo)
            continue
        args = list(n.args)
        hit = False
        for i, a in enumerate(args):
            if not hasattr(a, "_eval_subs"):
                continue
            b = memo[a]
            # sympy rebuilds unless _aresame(b, a); an unchanged subtree comes back as the same object
            if b is not a and (type(b) is not type(a) or hash(b) != hash(a) or not _aresame(b, a)):
                hit = True
                args[i] = b
        memo[n] = n.func(*args) if hit else n
    return memo[expr]


_active = 0


@contextlib.contextmanager
def sympy_speedups():
    """Apply the patches for the duration of the block (re-entrant); yields whether they are active.

    sympy's cache is cleared on entry and exit, so that nothing built with the patches outlives them and nothing built
    without them is reused."""
    global _active
    if _active or not enabled():
        yield bool(_active)
        return
    patches = _Patches()
    clear_cache()
    try:
        patches.apply()
        _active = 1
        yield True
    finally:
        patches.restore()
        _active = 0
        clear_cache()
