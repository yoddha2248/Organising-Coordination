"""Seal checks for the RA release: each run verifies its sealed protocol (sha256 over the files, in order) before it starts."""
from __future__ import annotations

import hashlib
import os
import subprocess
import sys

import yaml

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
_MAP = {}


def _seal(seal_id):
    rm = yaml.safe_load(open(os.path.join(ROOT, "docs/seals.yaml"), encoding="utf-8"))
    seal = next((s for s in rm["seals"] if s["id"] == seal_id), None)
    if seal is None:
        sys.exit(f"{seal_id} is not part of this release (see docs/seals.yaml); this run belongs to the working repository")
    return seal


def _path(f):
    return f if f.startswith(("results/", "docs/")) and os.path.exists(os.path.join(ROOT, f)) else "docs/prereg/" + os.path.basename(f)


def verify_seal(seal_id, files):
    seal = _seal(seal_id); h = hashlib.sha256()
    for f in files:
        h.update(open(os.path.join(ROOT, _path(f)), "rb").read())
    if h.hexdigest() != seal["digest"]:
        sys.exit(f"{seal_id} seal broken: protocol changed since sealing; refusing to run")
    # a protocol seal is (prereg, protocol.yaml): return the parsed protocol; single-file seals (S1 thresholds, S23
    # prediction table) return their one file parsed when it is YAML or JSON
    last = os.path.join(ROOT, _path(files[-1]))
    if last.endswith((".yaml", ".yml", ".json")):
        return yaml.safe_load(open(last, encoding="utf-8"))
    return None


def commit():
    try:
        return subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, text=True).strip()
    except Exception:  # noqa: BLE001
        return None
