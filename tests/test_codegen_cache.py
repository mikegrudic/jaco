"""The GIZMO codegen cache: a hit gives the same files, and any change to the inputs it can see is a miss."""

import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

import jaco
from jaco.codegen.gizmo import cache

ROOT = Path(__file__).resolve().parents[1]
ARGS = {"model": "toy", "language": "c", "ext": ".cc", "jac_mode": "symbolic", "solve_vars": None,
        "time_dependent": None}


def run_cli(src, out, env, model="toy"):
    """runs the CLI on the jaco package under src; returns (whether the output came from the cache, {name: bytes})"""
    env = dict(env, PYTHONPATH=str(src))
    r = subprocess.run([sys.executable, "-m", "jaco.codegen.gizmo.gizmo", model, "--language", "c", "--ext", ".cc",
                        "--output-dir", str(out)], env=env, capture_output=True, text=True, check=True)
    return "output reused" in r.stdout, {p.name: p.read_bytes() for p in sorted(Path(out).iterdir())}


@pytest.fixture
def package_copy(tmp_path):
    """a private copy of the jaco package (without its large table files) to edit"""
    src = tmp_path / "src"
    shutil.copytree(Path(jaco.__file__).parent, src / "jaco", ignore=shutil.ignore_patterns("__pycache__", "*.hdf5"))
    return src


def test_hit_is_identical_and_edits_miss(package_copy, tmp_path):
    env = dict(os.environ, JACO_CACHE_DIR=str(tmp_path / "cache"))
    env.pop("JACO_CODEGEN_CACHE", None)
    out = tmp_path / "out"
    hit, first = run_cli(package_copy, out, env)
    assert not hit
    mtimes = {p.name: p.stat().st_mtime_ns for p in out.iterdir()}
    hit, again = run_cli(package_copy, out, env)
    assert hit and again == first
    assert {p.name: p.stat().st_mtime_ns for p in out.iterdir()} == mtimes  # unchanged files are not rewritten

    model = package_copy / "jaco" / "models" / "toy" / "__init__.py"
    model.write_text(model.read_text() + "\n# an edit that does not change the generated code\n")
    hit, edited = run_cli(package_copy, out, env)
    assert not hit and edited == first

    model.write_text(re.sub(r"\b2e-26\b", "3e-26", model.read_text()))  # a different heating rate
    hit, edited = run_cli(package_copy, out, env)
    assert not hit and edited != first
    assert run_cli(package_copy, out, env)[0]

    data = package_copy / "jaco" / "data"
    (data / "unused.txt").write_text("any file of the package is an input\n")
    assert not run_cli(package_copy, out, env)[0]

    hit, _ = run_cli(package_copy, tmp_path / "out2", dict(env, JACO_CODEGEN_CACHE="0"))
    assert not hit
    assert run_cli(package_copy, tmp_path / "out3", env)[0]  # another output directory is the same entry


def test_key_inputs(monkeypatch):
    for k in list(os.environ):
        if k.startswith(cache.ENV_PREFIXES):
            monkeypatch.delenv(k)
    key = cache.codegen_key(ARGS)
    assert cache.codegen_key(dict(ARGS)) == key
    assert cache.codegen_key(dict(ARGS, ext=".c")) != key
    assert cache.codegen_key(dict(ARGS, solve_vars="u,T")) != key
    for var, value in [("JACO_SYMPY_SPEEDUPS", "0"), ("SYMPY_CACHE_SIZE", "None"), ("SYMPY_GROUND_TYPES", "python")]:
        monkeypatch.setenv(var, value)
        assert cache.codegen_key(ARGS) != key, var
        monkeypatch.delenv(var)
    for var in cache.ENV_IGNORED:
        monkeypatch.setenv(var, "0")
        assert cache.codegen_key(ARGS) == key, var
        monkeypatch.delenv(var)
    real = cache._version
    monkeypatch.setattr(cache, "_version", lambda name: "0.0" if name == "sympy" else real(name))
    assert cache.codegen_key(ARGS) != key


def test_distributions_cover_dependencies():
    tomllib = pytest.importorskip("tomllib")
    deps = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]["dependencies"]
    declared = {re.split(r"[\s<>=!~\[;]", d, maxsplit=1)[0].lower() for d in deps}
    assert declared <= set(cache.DISTRIBUTIONS)


def test_symlinked_directory_is_not_cached(tmp_path):
    (tmp_path / "pkg" / "a").mkdir(parents=True)
    (tmp_path / "pkg" / "a" / "m.py").write_text("x = 1\n")
    assert cache.package_digest(tmp_path / "pkg") is not None
    (tmp_path / "elsewhere").mkdir()
    os.symlink(tmp_path / "elsewhere", tmp_path / "pkg" / "b")
    assert cache.package_digest(tmp_path / "pkg") is None


def test_install(tmp_path):
    src, out = tmp_path / "src", tmp_path / "out"
    src.mkdir()
    out.mkdir()
    (src / "a.cc").write_text("same\n")
    (src / "b.h").write_text("new\n")
    (out / "a.cc").write_text("same\n")
    (out / "b.h").write_text("old\n")
    (out / "jaco_tables.hdf5").write_bytes(b"stale")
    os.utime(out / "a.cc", ns=(1, 1))
    assert cache.install(src, out) == ["b.h"]
    assert (out / "a.cc").stat().st_mtime_ns == 1 and (out / "b.h").read_text() == "new\n"
    assert not (out / "jaco_tables.hdf5").exists()


def test_cli_in_process(tmp_path, monkeypatch, capsys):
    from jaco.codegen.gizmo.gizmo import main

    monkeypatch.setenv("JACO_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.delenv("JACO_CODEGEN_CACHE", raising=False)
    out = tmp_path / "out"
    argv = ["toy", "--language", "c", "--ext", ".cc", "--output-dir", str(out)]
    main(argv)
    first = capsys.readouterr().out
    files = {p.name: p.read_bytes() for p in out.iterdir()}
    main(argv)
    second = capsys.readouterr().out
    assert "output reused" not in first and "output reused" in second
    assert second.startswith(first)  # the generator's messages are replayed
    assert {p.name: p.read_bytes() for p in out.iterdir()} == files


def test_store_evicts_and_tolerates_races(tmp_path, monkeypatch):
    monkeypatch.setenv("JACO_CACHE_DIR", str(tmp_path / "cache"))
    monkeypatch.setattr(cache, "MAX_ENTRIES", 1)
    src = tmp_path / "src"
    src.mkdir()
    (src / "a.cc").write_text("a\n")
    cache.store("k1", src, "m1")
    cache.store("k1", src, "other")  # already stored: kept as it was
    assert (cache.lookup("k1") / cache.MESSAGES).read_text() == "m1"
    os.utime(cache.cache_dir() / "k1", (1, 1))
    cache.store("k2", src, "m2")  # evicts the least recently used
    assert cache.lookup("k1") is None and cache.lookup("k2") is not None
    assert [p.name for p in cache.cache_dir().iterdir()] == ["k2"]
