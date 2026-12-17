"""BX.6 runner (sealed S24): the rule-robustness battery.
  python scripts/bx6_run.py run <part> <nparts>   # -> results/studies/bridge/bx6/cells_<part>.json (resumes by cell)
  python scripts/bx6_run.py gates                 # -> results/gates/BX9.json; results/studies/bridge/bx6/summary.json
"""
from __future__ import annotations

import glob
import json
import os
import sys
import time

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.dirname(__file__))
from seals import commit, verify_seal  # noqa: E402

OUT = os.path.join(ROOT, "results/studies/bridge/bx6")
TH = ["docs/studies/bridge/PREREG_BX6.md", "docs/studies/bridge/protocol_bx6.yaml"]


def save(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    json.dump(data, open(path + ".tmp", "w", encoding="utf-8"), indent=1, default=float)
    os.replace(path + ".tmp", path)


def conditions(P):
    out = [("ideal", 0.0, "clean"), ("sampled", 0.0, "clean")]
    for kind, levels in P["imperfections"].items():
        for name, lev in zip(("mild", "moderate", "severe"), levels):
            out.append((kind, lev, name))
    return out


def run(P, part, nparts):
    import bx6_lib as L
    path = os.path.join(OUT, f"cells_{part}.json")
    done = json.load(open(path, encoding="utf-8"))["cells"] if os.path.exists(path) else []
    have = {(c["contrast"], c["kind"], c["level"]) for c in done}
    seeds = list(range(P["seeds"][0], P["seeds"][1] + 1))
    groups = [c for c in P["contrasts"] if c not in ("Z1", "Z4")] + (["Z1Z4"] if "Z1" in P["contrasts"] else [])
    jobs = [(c, k, lv, nm) for c in groups for (k, lv, nm) in conditions(P)]
    for i, (c, k, lv, nm) in enumerate(jobs):
        if i % nparts != part or (c if c != "Z1Z4" else "Z4", k, lv) in have:
            continue
        t0 = time.time(); opts = L.channel_opts(k, lv)
        if c == "Z1Z4":                                       # Z4's contagion baseline is Z1's unshocked cells (as in CE3)
            r1 = L.z1(seeds, opts); r4 = L.z4(seeds, opts, base=r1.pop("_cells"))
            res_list = [("Z1", r1), ("Z4", r4)]
        else:
            r = L.CONTRASTS[c](seeds, opts); r.pop("_cells", None); res_list = [(c, r)]
        for name, res in res_list:
            done.append({"contrast": name, "kind": k, "level": lv, "severity": nm, **res, "wall_s": round(time.time() - t0, 1)})
            print(name, k, lv, "PASS" if res["pass"] else "FAIL", res["summary"], flush=True)
        save(path, {"cells": done})


def mean_age(kind, level):
    return {"ideal": 0.0, "sampled": 0.25}.get(kind) if kind in ("ideal", "sampled") else \
        {"drop": lambda q: 0.25 + 0.5 * q / (1 - q), "delay": lambda t: t + 0.25, "async": lambda d: d}[kind](level)


def score(c):
    """Holding score in [0, 1]: the share of seeds meeting the rule's lock condition (10 seeds)."""
    n = 10.0
    if c["contrast"] == "G4c":
        return c["locked"] / n
    if c["contrast"] == "X3":
        return min(c["H_locked"] / n, 1 - c["VL_locked"] / n)
    if c["contrast"] == "Z1":
        return c["top_locked"] / n
    if c["contrast"] == "Z4":
        return min(c["others_locked"].values()) / n
    if c["contrast"] == "M1":
        return next(x["locked"] for x in c["swing"] if x["b"] == 2.0)
    raise ValueError(c["contrast"])


def gates(P):
    from scipy.stats import spearmanr
    cs = []
    for f in sorted(glob.glob(os.path.join(OUT, "cells_*.json"))):
        cs += json.load(open(f, encoding="utf-8"))["cells"]
    gd = os.path.join(ROOT, "results/gates"); base = {"commit": commit(), "protocol": "docs/studies/bridge/PREREG_BX6.md (S24)"}
    val = [c for c in cs if c["severity"] == "moderate" and c["kind"] in P["value_kinds"]]
    held = sum(c["pass"] for c in val)
    fails = [{"contrast": c["contrast"], "kind": c["kind"], "level": c["level"], "summary": c["summary"]} for c in val if not c["pass"]]
    ok_a = len(val) == len(P["contrasts"]) * len(P["value_kinds"]) and held >= P["BX9a"]["min_held"]
    json.dump({"gate": "BX9a", "pass": bool(ok_a), "held": held, "n": len(val), "failures": fails, **base,
               "summary": f"value imperfections at the moderate level: {held} of {len(val)} rule contrasts hold (bar {P['BX9a']['min_held']}); failures: " +
                          ("; ".join(f"{f['contrast']} under {f['kind']} {f['level']}: {f['summary']}" for f in fails) or "none")},
              open(os.path.join(gd, "BX9a.json"), "w", encoding="utf-8"), indent=1, default=float)
    rows = []
    for name in P["contrasts"]:
        pts = sorted([(mean_age(c["kind"], c["level"]), score(c), c["kind"], c["level"]) for c in cs
                      if c["contrast"] == name and (c["kind"] in ("ideal", "sampled") or c["kind"] in P["time_kinds"])])
        ys = [p[1] for p in pts]
        if min(ys) >= P["BX9b"]["holds_min"]:                    # holds at every age: passes, no trend to test
            rows.append({"contrast": name, "rho": None, "constant": min(ys), "ok": True, "points": pts}); continue
        rho = float(spearmanr([p[0] for p in pts], ys)[0])
        first = next((p for p in pts if not next(c for c in cs if c["contrast"] == name and c["kind"] == p[2] and c["level"] == p[3])["pass"]), None)
        rows.append({"contrast": name, "rho": rho, "ok": rho <= P["BX9b"]["rho_max"], "first_failure_age": first[0] if first else None, "points": pts})
    ok_b = all(r["ok"] for r in rows)
    json.dump({"gate": "BX9b", "pass": bool(ok_b), "rows": rows, **base,
               "summary": "staleness law per rule: " + "; ".join(
                   f"{r['contrast']}: " + (f"ρ(age, score) {r['rho']:.2f}, first failure at age {r['first_failure_age']}" if r["rho"] is not None
                                           else f"holds at every age (score ≥ {r['constant']:.2f})") for r in rows)},
              open(os.path.join(gd, "BX9b.json"), "w", encoding="utf-8"), indent=1, default=float)
    save(os.path.join(OUT, "summary.json"), {"cells": [{**{k: v for k, v in c.items() if k in ("contrast", "kind", "level", "severity", "pass", "summary")},
                                                         "score": score(c), "age": mean_age(c["kind"], c["level"]) if c["kind"] not in P["value_kinds"] else None} for c in cs]})
    for g in ("BX9a", "BX9b"):
        print(g, json.load(open(os.path.join(gd, f"{g}.json"), encoding="utf-8"))["summary"][:900])


if __name__ == "__main__":
    P = verify_seal("S24", TH)
    if sys.argv[1] == "run":
        run(P, int(sys.argv[2]), int(sys.argv[3]))
    else:
        gates(P)
