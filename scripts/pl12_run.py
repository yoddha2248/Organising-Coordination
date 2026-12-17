"""PL12 runner (sealed S29): the bounded phase on a finer K grid, 40 fresh seeds. Measures from scripts/p2_run.py unchanged.
  python scripts/pl12_run.py run <part> <nparts>   -> results/studies/ra/pl12/part1_<part>.json
  python scripts/pl12_run.py gates                 -> results/gates/PL12a.json, PL12b.json"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
import p2_run as p2  # noqa: E402
from seals import commit, verify_seal  # noqa: E402

ROOT = p2.ROOT
p2.OUT = os.path.join(ROOT, "results/studies/ra/pl12")
TH = ["docs/studies/ra/PREREG_PL12.md", "docs/studies/ra/protocol_pl12.yaml"]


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
    base = {"commit": commit(), "protocol": "docs/studies/ra/PREREG_PL12.md (S29)", "K_c_own": kc_own}
    pa = P["PL12a"]; hit = [m for m in cells if m["cost"] == pa["cost"] and m["phase"] == pa["phase"] and m["robust_frac"] >= pa["robust"]]
    ok_a = bool(hit)
    json.dump({"gate": "PL12a", "pass": ok_a, "robust_bounded": [{"K": m["K"], "robust_frac": m["robust_frac"], "best_N": m["best_N"]} for m in hit],
               "cells_cost": [{"K": m["K"], "phase": m["phase"], "robust_frac": m["robust_frac"], "best_N": m["best_N"]} for m in cells if m["cost"] == pa["cost"]], **base,
               "summary": f"cost {pa['cost']}: " + "; ".join(f"K {m['K']:.4g} {m['phase']} ({m['robust_frac']:.2f}, best N {m['best_N']})" for m in cells if m["cost"] == pa["cost"])},
              open(os.path.join(ROOT, "results/gates/PL12a.json"), "w", encoding="utf-8"), indent=1, allow_nan=False)
    rob = lambda c, ph: [m["K"] for m in cells if m["cost"] == c and m["phase"] == ph and m["robust_frac"] >= g2c["robust"]]
    band = {}
    for c in g2c["costs"]:
        b = rob(c, "bounded"); band[str(c)] = {"lo": min(b) if b else None, "hi": max(b) if b else None, "width": (max(b) - min(b)) if b else None,
                                               "best_N": {str(m["K"]): m["best_N"] for m in cells if m["cost"] == c and m["phase"] == "bounded" and m["robust_frac"] >= g2c["robust"]}}
    json.dump({"gate": "PL12b", "pass": True, "reported": True, "band": band, "cells": cells, **base,
               "summary": "; ".join(f"cost {c}: robust bounded K {v['lo']}–{v['hi']}" if v["lo"] is not None else f"cost {c}: no robust bounded K" for c, v in band.items())},
              open(os.path.join(ROOT, "results/gates/PL12b.json"), "w", encoding="utf-8"), indent=1, allow_nan=False)
    for g in ("PL12a", "PL12b"):
        d = json.load(open(os.path.join(ROOT, f"results/gates/{g}.json"), encoding="utf-8"))
        print(g, "PASS" if d["pass"] else "FAIL", d["summary"])


if __name__ == "__main__":
    P = verify_seal("S29", TH)
    if sys.argv[1] == "run":
        p2.part1(P, int(sys.argv[2]), int(sys.argv[3]))
    else:
        gates(P)
