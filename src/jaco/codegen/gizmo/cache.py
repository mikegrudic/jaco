"""Content-addressed cache of the GIZMO code generator's output, so that an unchanged model is not regenerated.

An entry, ``$JACO_CACHE_DIR/codegen/<sha256>`` (default ``~/.cache/jaco/codegen``), holds the generated files and the
messages the generator printed. The key covers everything code generation reads:

- every file of the installed jaco package (the models, their data tables and the C helpers included);
- the command-line arguments that select what is generated;
- the Python version and the versions of the packages that build or evaluate the expressions;
- astropy's choice of physical constants, which its configuration file can change;
- the environment variables of jaco, sympy, mpmath, numpy and scipy.

JACO_CODEGEN_CACHE=0 bypasses the cache. A model that reads a file outside the jaco package must not be cached.
"""

import hashlib
import json
import os
import platform
import shutil
import sys
import tempfile
from importlib import metadata
from pathlib import Path

FORMAT = 1  # bump when the entry layout or the key changes
MAX_ENTRIES = 64
MESSAGES = "messages.txt"  # in an entry, next to the generated files
DISTRIBUTIONS = ("sympy", "mpmath", "gmpy2", "numpy", "scipy", "h5py", "astropy", "periodictable", "jax", "jaxlib",
                 "numba", "matplotlib")
ENV_PREFIXES = ("JACO_", "SYMPY_", "MPMATH_", "NPY_", "NUMPY_", "SCIPY_")
ENV_IGNORED = ("JACO_CODEGEN_CACHE", "JACO_CACHE_DIR")


def enabled():
    return os.environ.get("JACO_CODEGEN_CACHE", "1") != "0"


def cache_dir():
    root = os.environ.get("JACO_CACHE_DIR", os.path.join(os.path.expanduser("~"), ".cache", "jaco"))
    return Path(root) / "codegen"


def package_digest(root=None):
    """sha256 over the relative paths and contents of every file in the jaco package, None if it has a symlinked
    directory (whose files a walk that does not follow links would miss)"""
    root = Path(root or Path(__file__).resolve().parents[2])
    h = hashlib.sha256()
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = sorted(d for d in dirnames if d != "__pycache__")
        if any(os.path.islink(os.path.join(dirpath, d)) for d in dirnames):
            return None
        for name in sorted(filenames):
            if name.endswith((".pyc", ".pyo")):
                continue
            path = os.path.join(dirpath, name)
            h.update(os.path.relpath(path, root).encode() + b"\0")
            with open(path, "rb") as f:
                h.update(hashlib.sha256(f.read()).digest())
    return h.hexdigest()


def _version(name):
    try:
        return metadata.version(name)
    except metadata.PackageNotFoundError:
        return None


def codegen_key(args):
    """The cache key of a CLI run with arguments ``args`` (a dict), or None if it cannot be cached"""
    tree = package_digest()
    if tree is None:
        return None
    from astropy import astronomical_constants, physical_constants

    inputs = {
        "format": FORMAT,
        "package": tree,
        "args": args,
        "python": [sys.version, sys.implementation.cache_tag, platform.machine()],
        "versions": {name: _version(name) for name in DISTRIBUTIONS},
        "constants": [physical_constants.get(), astronomical_constants.get()],
        "env": {k: v for k, v in sorted(os.environ.items()) if k.startswith(ENV_PREFIXES) and k not in ENV_IGNORED},
    }
    return hashlib.sha256(json.dumps(inputs, sort_keys=True).encode()).hexdigest()


def install(src, output_dir):
    """Copy the generated files in src to output_dir, leaving unchanged files (and their mtimes) alone; returns the
    names written. Removes a stale table file that the new output does not have."""
    from .generate import TABLE_FILE

    os.makedirs(output_dir, exist_ok=True)
    names = sorted(p.name for p in Path(src).iterdir() if p.is_file() and p.name != MESSAGES)
    written = []
    for name in names:
        new, dest = Path(src) / name, Path(output_dir) / name
        data = new.read_bytes()
        if dest.is_file() and dest.read_bytes() == data:
            continue
        tmp = dest.with_name(f".{name}.{os.getpid()}.tmp")
        tmp.write_bytes(data)
        os.replace(tmp, dest)  # a concurrent reader never sees a partial file
        written.append(name)
    stale = Path(output_dir) / TABLE_FILE
    if TABLE_FILE not in names and stale.exists():
        stale.unlink()
    return written


def lookup(key):
    """The entry for key if there is one, marked as recently used"""
    entry = cache_dir() / key
    if not (entry / MESSAGES).is_file():
        return None
    os.utime(entry)
    return entry


def store(key, src, messages):
    """Copy the generated files in src into the entry for key, atomically; then drop the least recently used entries
    beyond MAX_ENTRIES"""
    root = cache_dir()
    root.mkdir(parents=True, exist_ok=True)
    tmp = Path(tempfile.mkdtemp(prefix=f".{key[:16]}.", dir=root))
    try:
        for p in Path(src).iterdir():
            if p.is_file():
                shutil.copy2(p, tmp / p.name)
        (tmp / MESSAGES).write_text(messages)
        os.rename(tmp, root / key)
    except OSError:  # another process stored it first, or the cache is not writable
        shutil.rmtree(tmp, ignore_errors=True)
        return
    entries = sorted((p for p in root.iterdir() if p.is_dir() and not p.name.startswith(".")),
                     key=lambda p: p.stat().st_mtime, reverse=True)
    for old in entries[MAX_ENTRIES:]:
        shutil.rmtree(old, ignore_errors=True)
