"""BX.3 runner (sealed S19): the channel map.
  python scripts/bx3_run.py run <part> <nparts>   # -> results/studies/bridge/bx3/cells_<part>.json (resumes)
  python scripts/bx3_run.py gates                 # -> results/gates/BX6a.json, BX6b.json, BX6c.json; summary.json
"""
from __future__ import annotations

import glob
import json
import math
import os
import sys
import time

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.dirname(__file__))
from seals import commit, verify_seal  # noqa: E402
from mct import channel as ch  # noqa: E402

OUT = os.path.join(ROOT, "results/studies/bridge/bx3")
TH = ["docs/studies/bridge/PREREG_BX3.md", "docs/studies/bridge/protocol_bx3.yaml"]


def save(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    json.dump(data, open(path + ".tmp", "w", encoding="utf-8"), indent=1, allow_nan=False)
    os.replace(path + ".tmp", path)


def cells(P):
    return [(N, tempo, c["name"]) for N in P["N"][::-1] for tempo in P["tempo"] for c in P["conditions"]]


def run(P, part, nparts):
    path = os.path.join(OUT, f"cells_{part}.json")
    done = json.load(open(path, encoding="utf-8"))["cells"] if os.path.exists(path) else []
    have = {(c["N"], c["tempo"], c["name"]) for c in done}
    sb = P["substrate"]; seeds = list(range(P["seeds"][0], P["seeds"][1] + 1)); cond = {c["name"]: c for c in P["conditions"]}
    for i, key in enumerate(cells(P)):
        if i % nparts != part or key in have:
            continue
        N, tempo, name = key; c = cond[name]; t0 = time.time()
        o = ch.run(N, P["K"], seeds, spread=sb["spread"], tempo=tempo, delta=c["delta"], q=c["q"], tau=c["tau"],
                   semantics=c["semantics"], dt=sb["dt"], run_tu=sb["run_tu"], window=tuple(sb["window"]),
                   record_every=sb["record_every"], beta=sb["beta"])
        rr = o["r"].mean(axis=0)                                  # per row: seed-major, K-minor
        mat = rr.reshape(len(seeds), len(P["K"]))
        done.append({"N": N, "tempo": tempo, "name": name, **{k: c[k] for k in ("semantics", "delta", "q", "tau")},
                     "r": [[round(float(x), 6) for x in row] for row in mat], "wall_s": round(time.time() - t0, 1)})
        save(path, {"cells": done})
        print(key, "Kc %.3f" % ch.k_threshold(np.array(P["K"]), mat.mean(axis=0), P["threshold"]["level"]), done[-1]["wall_s"], flush=True)


def kc(K, mat, level):
    return ch.k_threshold(np.asarray(K), np.asarray(mat).mean(axis=0), level)


def age(c):
    return c["tau"] + c["delta"] / 2 + (c["delta"] * c["q"] / (1 - c["q"]) if c["q"] < 1 else math.inf)


def isotonic(y):
    """Increasing isotonic regression (pool adjacent violators), y already ordered by x."""
    blocks = [[v, 1] for v in y]
    i = 0
    while i < len(blocks) - 1:
        if blocks[i][0] > blocks[i + 1][0]:
            v = (blocks[i][0] * blocks[i][1] + blocks[i + 1][0] * blocks[i + 1][1]) / (blocks[i][1] + blocks[i + 1][1])
            blocks[i] = [v, blocks[i][1] + blocks[i + 1][1]]; del blocks[i + 1]; i = max(i - 1, 0)
        else:
            i += 1
    return [b[0] for b in blocks for _ in range(b[1])]


def fin(x):
    return None if not math.isfinite(x) else float(x)


def gates(P):
    from scipy.stats import spearmanr
    cs = []
    for f in sorted(glob.glob(os.path.join(OUT, "cells_*.json"))):
        cs += json.load(open(f, encoding="utf-8"))["cells"]
    K = P["K"]; lev = P["threshold"]["level"]
    get = {(c["N"], c["tempo"], c["name"]): c for c in cs}
    KC = {k: kc(K, c["r"], lev) for k, c in get.items()}
    base = {"commit": commit(), "protocol": "docs/studies/bridge/PREREG_BX3.md (S19)"}
    gd = os.path.join(ROOT, "results/gates"); os.makedirs(gd, exist_ok=True)

    def dump(name, ok, summary, **kw):
        json.dump({"gate": name, "pass": bool(ok), **kw, **base, "summary": summary}, open(os.path.join(gd, f"{name}.json"), "w", encoding="utf-8"),
                  indent=1, allow_nan=False)

    # BX6a
    a = P["BX6a"]; rows = []
    for N in P["N"]:
        for tp in P["tempo"]:
            k0 = KC[(N, tp, "ideal")]
            for q in a["q"]:
                v = KC[(N, tp, f"zero_q{q}")]; ratio = v * (1 - q) / k0 if math.isfinite(v) else math.inf
                rows.append({"N": N, "tempo": tp, "q": q, "Kc": fin(v), "Kc_ideal": k0, "ratio": fin(ratio), "ok": bool(abs(ratio - 1) <= a["tol"])})
    dump("BX6a", all(r["ok"] for r in rows), "; ".join(f"N {r['N']} t {r['tempo']} q {r['q']}: Kc·f/Kc0 {r['ratio'] if r['ratio'] is None else round(r['ratio'], 3)}" for r in rows), rows=rows)
    # BX6b
    b = P["BX6b"]; hold = [c for c in P["conditions"] if c["semantics"] == "hold"]
    rows_i, rows_ii = [], []
    for N in P["N"]:
        k0 = KC[(N, 0.0, "ideal")]
        for c in hold:
            if c["name"] == "ideal":
                continue
            v = KC[(N, 0.0, c["name"])]
            rows_i.append({"N": N, "name": c["name"], "Kc": fin(v), "Kc_ideal": k0, "ok": math.isfinite(v) and v <= (1 + b["tempo0_max_rise"]) * k0})
        pts = sorted(((tp * age(c), KC[(N, tp, c["name"])], tp, c["name"]) for tp in b["tempos"] for c in hold), key=lambda x: x[0])
        xs = [p[0] for p in pts]; ys = [p[1] for p in pts]
        finite = all(math.isfinite(y) for y in ys)
        rho = float(spearmanr(xs, ys)[0]) if finite else float("nan")
        fit = isotonic(ys) if finite else ys
        dev = max(abs(y - f) / f for y, f in zip(ys, fit)) if finite else float("inf")
        rows_ii.append({"N": N, "spearman": fin(rho), "max_dev_from_isotonic": fin(dev), "points": [{"x": round(p[0], 4), "Kc": fin(p[1]), "tempo": p[2], "name": p[3]} for p in pts],
                        "ok": finite and rho >= b["spearman_min"] and dev <= b["isotonic_tol"]})
    ok_b = all(r["ok"] for r in rows_i) and all(r["ok"] for r in rows_ii)
    worst_i = max(rows_i, key=lambda r: (r["Kc"] or 99) / r["Kc_ideal"])
    dump("BX6b", ok_b, f"(i) tempo 0: worst {worst_i['name']} N {worst_i['N']} Kc {worst_i['Kc']} vs ideal {worst_i['Kc_ideal']:.3f}; (ii) " +
         "; ".join(f"N {r['N']}: rho {r['spearman']}, max dev {r['max_dev_from_isotonic']}" for r in rows_ii), rows_i=rows_i, rows_ii=rows_ii)
    # BX6c
    cpar = P["BX6c"]; B = P["bootstrap"]["draws"]; rng = np.random.default_rng(P["bootstrap"]["seed"]); rows_c = []
    for N in P["N"]:
        for tp in P["tempo"]:
            h = np.array(get[(N, tp, f"hold_q{cpar['q']}")]["r"]); z = np.array(get[(N, tp, f"zero_q{cpar['q']}")]["r"])
            n = h.shape[0]; diffs = []
            for _ in range(B):
                idx = rng.integers(0, n, n)
                kh, kz = kc(K, h[idx], lev), kc(K, z[idx], lev)
                diffs.append(-10.0 if not math.isfinite(kz) and math.isfinite(kh) else (kh - kz if math.isfinite(kh) and math.isfinite(kz) else 10.0))
            lo, hi = np.percentile(diffs, [2.5, 97.5])
            rows_c.append({"N": N, "tempo": tp, "Kc_hold": fin(KC[(N, tp, f"hold_q{cpar['q']}")]), "Kc_zero": fin(KC[(N, tp, f"zero_q{cpar['q']}")]),
                           "ci": [float(lo), float(hi)], "ok": bool(hi < 0)})
    dump("BX6c", all(r["ok"] for r in rows_c), "; ".join(f"N {r['N']} t {r['tempo']}: hold {r['Kc_hold']} vs zero {r['Kc_zero']}, CI [{r['ci'][0]:.2f}, {r['ci'][1]:.2f}]" for r in rows_c), rows=rows_c)
    # summary for panels and reported quantities
    summ = []
    for (N, tp, name), c in get.items():
        cc = {k: c[k] for k in ("semantics", "delta", "q", "tau")}
        summ.append({"N": N, "tempo": tp, "name": name, **cc, "age": fin(age(cc)), "Kc": fin(KC[(N, tp, name)]),
                     **{f"Kc_{l}": fin(kc(K, c["r"], l)) for l in P["threshold"]["sensitivity"]},
                     "Kc_capped": (KC[(N, tp, name)] if math.isfinite(KC[(N, tp, name)]) else 4.25),
                     "bf_product_ratio": fin(KC[(N, tp, name)] * (1 - cc["q"]) / KC[(N, tp, "ideal")]) if math.isfinite(KC[(N, tp, name)]) else None})
    save(os.path.join(OUT, "summary.json"), {"cells": summ})
    for g in ("BX6a", "BX6b", "BX6c"):
        d_ = json.load(open(os.path.join(gd, f"{g}.json"), encoding="utf-8"))
        print(g, "PASS" if d_["pass"] else "FAIL", d_["summary"][:700])


if __name__ == "__main__":
    P = verify_seal("S19", TH)
    if sys.argv[1] == "run":
        run(P, int(sys.argv[2]), int(sys.argv[3]))
    else:
        gates(P)
