"""P2.1F runner (sealed S12): follow-up confirmations of G2c and G2e on fresh seeds.
  python scripts/p2f_run.py part1|part2 <part> <nparts>   -> results/p2f/
  python scripts/p2f_run.py gates                         -> results/gates/G2cF.json, G2eF.json
Reuses the P2.1 measures in p2_run.py unchanged; only the output folder, seal and parameters differ."""
from __future__ import annotations

import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
import p2_run as p2  # noqa: E402
from seals import commit, verify_seal  # noqa: E402

ROOT = p2.ROOT
p2.OUT = os.path.join(ROOT, "results/p2f")
TH = ["docs/prereg/PREREG_P2_1F.md", "docs/prereg/protocol_p2_1f.yaml"]


def gates(P):
    Ns = np.array(P["part1"]["N"], float); B = P["bootstrap"]["draws"]; rng = np.random.default_rng(0)
    cs = p2.load("part1_*.json"); s = P["part1"]["sigma"][0]; KS = P["part1"]["K_over_sigma"]
    get = {(c["K_over_sigma"], c["N"]): c for c in cs}; nseed = len(p2.seeds(P["part1"]["seeds"]))
    Y = np.array([[get[(ks, int(N))]["y"] for N in Ns] for ks in KS])
    Ks = [ks * s for ks in KS]
    kc_own = p2.kc_from(Ks, p2.alpha_curve(Ns, Y.mean(axis=2)), P["G2"]["alpha_cross"])
    g2c = P["G2c"]; cells = []
    for i, ks in enumerate(KS):
        for c in g2c["costs"]:
            cost = c * (Ns - 1) / 2; ym = Y[i].mean(axis=1); ph = p2.phase(ym - cost, Ns); hits = 0
            for _ in range(B):
                idx = rng.integers(0, nseed, (len(Ns), nseed))
                hits += p2.phase(np.array([Y[i, n, idx[n]].mean() for n in range(len(Ns))]) - cost, Ns) == ph
            cells.append({"K": ks * s, "cost": c, "phase": ph, "robust_frac": hits / B, "best_N": int(Ns[int(np.argmax(ym - cost))]),
                          "y_net": [float(v) for v in ym - cost]})
    rob = lambda c, ph: [m["K"] for m in cells if m["cost"] == c and m["phase"] == ph and m["robust_frac"] >= g2c["robust"]]
    fu = {c: (min(rob(c, "unbounded")) if rob(c, "unbounded") else None) for c in g2c["costs"]}
    lo, hi = g2c["costs"]
    ok = all(rob(c, p) for c in g2c["costs"] for p in ("solo", "bounded", "unbounded")) and fu[lo] is not None and fu[hi] is not None and fu[hi] >= fu[lo]
    base = {"commit": commit(), "protocol": "docs/prereg/PREREG_P2_1F.md (S12)"}
    json.dump({"gate": "G2cF", "pass": bool(ok), "cells": cells, "first_unbounded_K": {str(k): v for k, v in fu.items()}, "K_c_own": kc_own, **base,
               "summary": "; ".join(f"c={c}: solo {rob(c, 'solo')}, bounded {rob(c, 'bounded')}, unbounded from {fu[c]}" for c in g2c["costs"])},
              open(os.path.join(ROOT, "results/gates/G2cF.json"), "w", encoding="utf-8"), indent=1, allow_nan=False)
    q = p2.load("part2_*.json"); q.sort(key=lambda c: c["K"])
    Kg = [c["K"] for c in q]; chi = [float(np.median(c["chi"])) for c in q]; tau = [float(np.median(c["tau"])) for c in q]
    g2e = P["G2e"]

    def check(kc):
        out = {}
        for name, v in (("chi", chi), ("tau", tau)):
            ip = int(np.argmax(v)); early = [i for i, k in enumerate(Kg) if k <= g2e["early_at"] * kc]; ie = early[-1]
            out[name] = {"peak_K": Kg[ip], "peak_ok": g2e["peak_window"][0] * kc <= Kg[ip] <= g2e["peak_window"][1] * kc,
                         "early_K": Kg[ie], "early_ratio": v[ie] / v[0], "early_ok": Kg[ie] > 0 and v[ie] >= g2e["early_factor"] * v[0],
                         "rise_ok": all(v[i + 1] >= (1 - g2e["rise_tolerance"]) * v[i] for i in range(ip))}
        return out
    sealed = check(P["part2"]["K_c_fixed"])
    ok_e = all(x["peak_ok"] and x["early_ok"] and x["rise_ok"] for x in sealed.values())
    json.dump({"gate": "G2eF", "pass": bool(ok_e), "K": Kg, "chi": chi, "tau": tau, "K_c": P["part2"]["K_c_fixed"], "checks": sealed,
               "reported_against_own_K_c": {"K_c_own": kc_own, "checks": check(kc_own) if kc_own else None}, **base,
               "summary": ", ".join(f"{n}: peak K {c['peak_K']}, ×{c['early_ratio']:.2f} at K {c['early_K']}" for n, c in sealed.items())},
              open(os.path.join(ROOT, "results/gates/G2eF.json"), "w", encoding="utf-8"), indent=1, allow_nan=False)
    for g in ("G2cF", "G2eF"):
        d = json.load(open(os.path.join(ROOT, f"results/gates/{g}.json"), encoding="utf-8"))
        print(g, "PASS" if d["pass"] else "FAIL", d["summary"])


if __name__ == "__main__":
    P = verify_seal("S12", TH)
    cmd = sys.argv[1]
    if cmd in ("part1", "part2"):
        {"part1": p2.part1, "part2": p2.part2}[cmd](P, int(sys.argv[2]), int(sys.argv[3]))
    else:
        gates(P)
