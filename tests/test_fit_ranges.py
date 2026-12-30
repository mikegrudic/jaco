"""jaco.fit_ranges: fit_input builds the clamp it stands for and records it; a model's declarations are found in its
expressions however often it is built and whatever was imported first."""

from importlib import import_module

import pytest
import sympy as sp

from jaco.fit_ranges import REGISTRY, fit_input, ranges, regime_switch
from jaco.math import logistic

T = sp.Symbol("T")
MODELS = ("lancaster26", "nelson", "popsicle", "starforge", "starforge_ledger", "starforge_ledger_db",
          "starforge_ledger_nochemheat", "starforge_legacy", "starforge_legacy_RT", "starforge_legacy_RT_EUV",
          "starforge_noneq", "toy", "wind_comparison")


def test_forms_build_the_expressions_they_stand_for():
    assert fit_input(T, 100.0, 3e4, source="s", reason="r") == sp.Min(sp.Max(T, 100.0), 3e4)
    assert fit_input(T, lo=100.0, source="s", reason="r") == sp.Max(T, 100.0)
    assert fit_input(T, hi=1e5, source="s", reason="r") == sp.Min(T, 1e5)
    psi = sp.Symbol("G_0") * sp.sqrt(T) / sp.Symbol("n_e")
    assert fit_input(psi, 50, form="offset", source="s", reason="r") == psi + 50
    assert regime_switch(T - 1, input="T", at=1, width=1, source="s", reason="r") == logistic(T - 1)


def test_a_declaration_is_recorded_with_its_call_site():
    out = fit_input(T, hi=123.0, source="call-site test", reason="r", valid=(10.0, 100.0))
    (rec,) = [r for r in REGISTRY if r.source == "call-site test"]
    assert rec.key == out and rec.module == __name__ and rec.function == "test_a_declaration_is_recorded_with_its_call_site"
    assert rec.applied() == "<= 123" and rec.stated() == "T 10..100"
    assert rec.unenforced() == ["T >= 10", "T <= 100"]


def test_bad_declarations_raise():
    with pytest.raises(ValueError):
        fit_input(T, hi=1.0, source="", reason="r")
    with pytest.raises(ValueError):
        fit_input(T, source="s", reason="r")
    with pytest.raises(ValueError):
        fit_input(T, 1.0, 2.0, form="offset", source="s", reason="r")


def test_module_level_declarations_survive_a_rebuild():
    """popsicle's rate fits are module constants, declared once at import; a second build still finds them"""
    popsicle = import_module("jaco.models.popsicle")
    first = {d.range for d in ranges(popsicle.make_model())}
    second = {d.range for d in ranges(popsicle.make_model())}
    assert first == second and any(r.source == "Coppola et al. 2011" for r in first)


def test_an_offset_does_not_enforce_the_stated_range():
    """GIZMO's psi + 50 for the WD01 grain recombination fit (stated range psi 1e2-1e6, T 10-1e3 K) enforces none of it"""
    starforge = import_module("jaco.models.starforge")
    (psi,) = [d.range for d in ranges(starforge.make_model()) if d.range.source.startswith("Weingartner & Draine 2001 eq. 8")]
    assert psi.form == "offset" and psi.lo == 50.0
    assert psi.unenforced() == ["psi >= 100", "psi <= 1e+06", "T >= 10", "T <= 1000"]


def test_starforge_declares_the_he_critical_density_limit():
    starforge = import_module("jaco.models.starforge")
    (he,) = [d for d in ranges(starforge.make_model()) if d.range.source.startswith("Dove et al. 1987")]
    assert (he.range.input, he.range.form, he.range.lo, he.range.hi) == ("T", "clamp", None, 1e5)
    assert "process 'Collisional dissociation of H_2 by He'" in he.where
    assert he.sites == ("jaco.models.starforge.h2_chemistry.collisional_dissociation.H2_collisional_dissociation",)


def test_a_limit_is_not_found_inside_another_declarations_limit():
    """popsicle's Savin et al. 2004 fit is clamped to [100, 3e4] K; starforge's T >= 100 K clamp of the same fit, the
    same Max(T, 100), is part of that clamp and not a declaration of popsicle's"""
    import_module("jaco.models.starforge").make_model()
    popsicle = ranges(import_module("jaco.models.popsicle").make_model())
    savin = [d.range for d in popsicle if d.range.source == "Savin et al. 2004"]
    assert [(r.lo, r.hi) for r in savin] == [(100.0, 3e4)]


@pytest.mark.parametrize("name", MODELS)
def test_cli_lists_the_model(name, capsys):
    from jaco.fit_ranges import main
    main([name])
    assert capsys.readouterr().out.startswith(f"jaco fit ranges of {name}:")


def test_the_header_comment_lists_the_declarations():
    from jaco.fit_ranges import header_comment
    text = header_comment(import_module("jaco.models.starforge").make_model())
    assert text.startswith("// ") and text.endswith("\n") and all(line.startswith("//") for line in text.splitlines())
    assert "//   T <= 100000: Dove et al. 1987 via GA08 eq. 17;" in text
    assert "stated range psi 100..1e+06; T 10..1000" in text
    assert header_comment(import_module("jaco.models.toy").make_model()) == ""


def test_every_declaration_is_found_in_a_model():
    """the models are searched for each declaration's expression: a declaration site that no shipped model is found
    to use was lost in the search (or is dead code). Compared by site, not expression: other tests call the declaring
    functions on stand-in arguments, which no model contains."""
    def site(r):
        return r.site, r.input, r.applied()

    models = [import_module(f"jaco.models.{m}").make_model() for m in MODELS]
    found = {site(d.range) for m in models for d in ranges(m, grouped=False)}
    lost = {site(r) for r in REGISTRY if r.module.startswith("jaco.models.") and site(r) not in found}
    assert not lost, sorted(lost)
