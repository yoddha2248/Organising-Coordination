"""PL9 runner (sealed S27): the bounded phase with 40 fresh seeds. Measures from scripts/p2_run.py unchanged.
  python scripts/pl9_run.py run <part> <nparts>   -> results/studies/ra/pl9/part1_<part>.json
  python scripts/pl9_run.py gates                 -> results/gates/PL9a.json, PL9b.json"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
import p2_run as p2  # noqa: E402
from seals import commit, verify_seal  # noqa: E402

ROOT = p2.ROOT
p2.OUT = os.path.join(ROOT, "results/studies/ra/pl9")
TH = ["docs/studies/ra/PREREG_PL9.md", "docs/studies/ra/protocol_pl9.yaml"]


def gates(P):
    Ns = np.array(P["part1"]["N"], float); B = P["bootstrap"]["draws"]; rng = np.random.default_rng(0)
    cs = p2.load("part1_*.json"); s = P["part1"]["sigma"][0]; KS = P["part1"]["K_over_sigma"]
    get = {(c["K_over_sigma"], c["N"]): c for c in cs}; nseed = len(p2.seeds(P["part1"]["seeds"]))
    Y = np.array([[get[(ks, int(N))]["y"] for N in Ns] for ks in KS])
    kc_own = p2.kc_from([ks * s for ks in KS], p2.alpha_curve(Ns, Y.mean(axis=2)), P["G2"]["alpha_cross"])
    g2c = P["G2c"]; cells = []
    for i, ks in enumerate(KS):
        for c in g2c["costs"]:
            cost = c * (Ns - 1) / 2; ym = Y[i].mean(axis=1); ph = p2.phase(ym - cost, Ns); hits = 0
            for _ in range(B):
                idx = rng.integers(0, nseed, (len(Ns), nseed))
                hits += p2.phase(np.array([Y[i, n, idx[n]].mean() for n in range(len(Ns))]) - cost, Ns) == ph
            cells.append({"K": ks * s, "cost": c, "phase": ph, "robust_frac": hits / B, "best_N": int(Ns[int(np.argmax(ym - cost))]),
                          "y_net": [float(v) for v in ym - cost]})
    base = {"commit": commit(), "protocol": "docs/studies/ra/PREREG_PL9.md (S27)", "K_c_own": kc_own}
    pa = P["PL9a"]; rows = []
    for cell in pa["cells"]:
        m = next(x for x in cells if abs(x["K"] - cell["K"]) < 1e-9 and x["cost"] == cell["cost"])
        rows.append({**cell, "phase": m["phase"], "robust_frac": m["robust_frac"], "best_N": m["best_N"],
                     "ok": m["phase"] == pa["phase"] and m["robust_frac"] >= pa["robust"]})
    ok_a = all(r["ok"] for r in rows)
    json.dump({"gate": "PL9a", "pass": bool(ok_a), "rows": rows, **base,
               "summary": "; ".join(f"K {r['K']}, cost {r['cost']}: {r['phase']} (robust {r['robust_frac']:.2f}, best N {r['best_N']})" for r in rows)},
              open(os.path.join(ROOT, "results/gates/PL9a.json"), "w", encoding="utf-8"), indent=1, allow_nan=False)
    rob = lambda c, ph: [m["K"] for m in cells if m["cost"] == c and m["phase"] == ph and m["robust_frac"] >= g2c["robust"]]
    fu = {c: (min(rob(c, "unbounded")) if rob(c, "unbounded") else None) for c in g2c["costs"]}
    lo, hi = g2c["costs"]
    ok_b = all(rob(c, p) for c in g2c["costs"] for p in ("solo", "bounded", "unbounded")) and fu[lo] is not None and fu[hi] is not None and fu[hi] >= fu[lo]
    json.dump({"gate": "PL9b", "pass": bool(ok_b), "cells": cells, "first_unbounded_K": {str(k): v for k, v in fu.items()}, **base,
               "summary": "; ".join(f"c={c}: solo {rob(c, 'solo')}, bounded {rob(c, 'bounded')}, unbounded from {fu[c]}" for c in g2c["costs"])},
              open(os.path.join(ROOT, "results/gates/PL9b.json"), "w", encoding="utf-8"), indent=1, allow_nan=False)
    for g in ("PL9a", "PL9b"):
        d = json.load(open(os.path.join(ROOT, f"results/gates/{g}.json"), encoding="utf-8"))
        print(g, "PASS" if d["pass"] else "FAIL", d["summary"])


if __name__ == "__main__":
    P = verify_seal("S27", TH)
    if sys.argv[1] == "run":
        p2.part1(P, int(sys.argv[2]), int(sys.argv[3]))
    else:
        gates(P)
