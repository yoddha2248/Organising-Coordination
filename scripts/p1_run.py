"""P1 runner (sealed S9): convex regime in Tier A.
  python scripts/p1_run.py cells <part> <nparts>   # simulate grid cells -> results/p1/cells_part<k>.json (checkpointed)
  python scripts/p1_run.py hysteresis              # -> results/p1/hysteresis.json
  python scripts/p1_run.py gate                    # -> results/gates/G1.json, results/p1/summary.json
"""
from __future__ import annotations

import glob
import json
import os
import sys
import time

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.dirname(__file__))
from seals import commit, verify_seal  # noqa: E402
from g0_run import thresholds  # noqa: E402
from mct import tier_a  # noqa: E402

OUT = os.path.join(ROOT, "results/p1")
TH = ["docs/prereg/PREREG_P1.md", "docs/prereg/protocol_p1.yaml"]


def save(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    json.dump(data, open(path + ".tmp", "w", encoding="utf-8"), indent=1, allow_nan=False)
    os.replace(path + ".tmp", path)


def one(P, N, K, seed):
    sb = P["substrate"]; dt = sb["dt"]; every = int(round(sb["record_tu"] / dt))
    o = tier_a.run({"topology": "all_to_all", "n": N, "K": float(K), "spread": sb["spread"], "beta": sb["beta"],
                    "freq_sampling": sb["freq_sampling"], "dt": dt, "steps": int(sb["run_tu"] / dt), "record_every": every}, seed)
    t = (np.arange(len(o["r"])) * every + 1) * dt
    w = (t >= sb["window"][0]) & (t <= sb["window"][1])
    th = o["theta"][w]                                            # (T, N)
    z2 = np.abs(np.exp(1j * th).mean(axis=1)) ** 2
    rng = np.random.default_rng(1_000_003 * seed + 7 * N + int(10 * K))
    sh = rng.integers(0, th.shape[0], N)
    ths = np.stack([np.roll(th[:, i], sh[i]) for i in range(N)], axis=1)
    z2s = np.abs(np.exp(1j * ths).mean(axis=1)) ** 2
    T = (t[w][-1] - t[w][0])
    freq = (np.unwrap(th, axis=0)[-1] - np.unwrap(th, axis=0)[0]) / T
    dev = np.abs(freq - np.median(freq))
    ref = np.median(freq[dev <= np.quantile(dev, P["locked"]["reference_quantile"])])
    return {"y": float(N * z2.mean()), "y_sur": float(N * z2s.mean()), "r_mean": float(np.sqrt(z2).mean()),
            "locked": float((np.abs(freq - ref) < P["locked"]["tolerance"]).mean())}


def cells(P, part, nparts):
    g = P["grid"]; path = os.path.join(OUT, f"cells_part{part}.json")
    done = json.load(open(path, encoding="utf-8"))["cells"] if os.path.exists(path) else []
    todo = [(N, K) for N in g["N"] for K in g["K"]]
    for i, (N, K) in enumerate(todo):
        if i % nparts != part or any(c["N"] == N and c["K"] == K for c in done):
            continue
        t0 = time.time()
        res = [one(P, N, K, s) for s in range(g["seeds"])]
        done.append({"N": N, "K": K, "per_seed": res, "wall_s": round(time.time() - t0, 1)})
        save(path, {"cells": done})
        print(N, K, round(np.mean([r["y"] for r in res]), 3), round(time.time() - t0, 1), flush=True)


def slope_ci(Ns, ys, draws, level, seed=0):
    """ys: list (per N) of arrays of per-seed y. Point slope from means; CI by resampling seeds within each N."""
    x = np.log(Ns)
    point = float(np.polyfit(x, np.log([np.mean(v) for v in ys]), 1)[0])
    rng = np.random.default_rng(seed); bs = []
    for _ in range(draws):
        m = [np.mean(rng.choice(v, len(v))) for v in ys]
        bs.append(np.polyfit(x, np.log(m), 1)[0])
    a = (1 - level) / 2 * 100
    return point, [float(np.percentile(bs, a)), float(np.percentile(bs, 100 - a))]


def hysteresis(P):
    h = P["hysteresis"]; sb = P["substrate"]; dt = sb["dt"]; leg = int(h["leg_tu"] / dt); N = h["N"]
    out = []
    for s in range(h["seeds"]):
        rng = np.random.default_rng(s)
        omega = tier_a.lorentzian(N, sb["spread"], rng, sb["freq_sampling"])
        theta, p = rng.uniform(0, 2 * np.pi, N), np.zeros(N)
        W = tier_a.MeanField(N, 0.0); rs = []
        for i in range(2 * leg):
            W.K = h["K_max"] * (i / leg if i < leg else (2 * leg - i) / leg)
            theta, p = tier_a.step2(theta, p, W, omega, sb["beta"], dt)
            if i % 10 == 0:
                rs.append((W.K, abs(np.exp(1j * theta).mean())))
        rs = np.array(rs); half = len(rs) // 2
        edges = np.linspace(0, h["K_max"], h["bins"] + 1); cen = (edges[:-1] + edges[1:]) / 2
        up = [float(rs[:half][(rs[:half, 0] >= a) & (rs[:half, 0] < b), 1].mean()) for a, b in zip(edges[:-1], edges[1:])]
        dn = [float(rs[half:][(rs[half:, 0] >= a) & (rs[half:, 0] < b), 1].mean()) for a, b in zip(edges[:-1], edges[1:])]
        out.append({"seed": s, "K": cen.tolist(), "r_up": up, "r_down": dn})
        print("hysteresis seed", s, flush=True)
    save(os.path.join(OUT, "hysteresis.json"), {"runs": out})


def gate(P):
    T = thresholds()["G1"]
    cs = []
    for f in sorted(glob.glob(os.path.join(OUT, "cells_part*.json"))):
        cs += json.load(open(f, encoding="utf-8"))["cells"]
    g = P["grid"]; Ns = np.array(g["N"], float); rows = []
    get = {(c["N"], c["K"]): c for c in cs}
    for K in g["K"]:
        ys = [np.array([r["y"] for r in get[(N, K)]["per_seed"]]) for N in g["N"]]
        yss = [np.array([r["y_sur"] for r in get[(N, K)]["per_seed"]]) for N in g["N"]]
        a, ci = slope_ci(Ns, ys, P["alpha_ci"]["draws"], P["alpha_ci"]["level"])
        a_s, ci_s = slope_ci(Ns, yss, P["alpha_ci"]["draws"], P["alpha_ci"]["level"], seed=1)
        rows.append({"K": K, "alpha": a, "ci": ci, "alpha_sur": a_s, "ci_sur": ci_s,
                     "y_mean_by_N": [float(v.mean()) for v in ys],
                     "r_mean_by_N": [float(np.mean([r["r_mean"] for r in get[(N, K)]["per_seed"]])) for N in g["N"]],
                     "r_sd_by_N": [float(np.std([r["r_mean"] for r in get[(N, K)]["per_seed"]])) for N in g["N"]],
                     "locked_by_N": [float(np.mean([r["locked"] for r in get[(N, K)]["per_seed"]])) for N in g["N"]]})
    hits = [r for r in rows if r["ci"][0] > 0 and r["ci_sur"][0] <= 0 <= r["ci_sur"][1]]
    convex = [r["K"] for r in rows if r["ci"][0] > 0]
    k0 = next(r for r in rows if r["K"] == 0)
    res = {"gate": "G1", "pass": bool(hits), "K_star": min(convex) if convex else None, "hits": [r["K"] for r in hits],
           "control_K0": {"alpha": k0["alpha"], "ci": k0["ci"], "holds": bool(k0["ci"][0] <= 0 <= k0["ci"][1])},
           "rows": rows, "N": g["N"], "commit": commit(), "thresholds": "docs/gate_thresholds.yaml (S1)", "protocol": "docs/prereg (S9)",
           "summary": "α by K: " + ", ".join(f"{r['K']}: {r['alpha']:.2f} [{r['ci'][0]:.2f},{r['ci'][1]:.2f}] (sur {r['alpha_sur']:.2f})" for r in rows)}
    json.dump(res, open(os.path.join(ROOT, "results/gates/G1.json"), "w", encoding="utf-8"), indent=1, allow_nan=False)
    save(os.path.join(OUT, "summary.json"), {"cells": [{"N": c["N"], "K": c["K"], "y": float(np.mean([r["y"] for r in c["per_seed"]])),
                                                        "r": float(np.mean([r["r_mean"] for r in c["per_seed"]]))} for c in cs],
                                             "alpha": [{"K": r["K"], "alpha": r["alpha"], "alpha_sur": r["alpha_sur"]} for r in rows]})
    print("G1", "PASS" if res["pass"] else "FAIL", res["summary"], "K* =", res["K_star"], "K0 control", res["control_K0"]["holds"])


TH_R = ["docs/prereg/PREREG_G1r.md", "docs/prereg/protocol_g1r.yaml"]


def g1r_cells(R, part, nparts):
    """Rerun the S9 grid recording phases every 1 tu; cross-run surrogate (agent i of team s from run (s+i) mod S)."""
    g, sb = R["grid"], R["substrate"]; dt = sb["dt"]; every = int(round(sb["record_tu"] / dt)); S = g["seeds"]
    path = os.path.join(OUT, f"g1r_part{part}.json")
    done = json.load(open(path, encoding="utf-8"))["cells"] if os.path.exists(path) else []
    todo = [(N, K) for N in g["N"] for K in g["K"]]
    for i, (N, K) in enumerate(todo):
        if i % nparts != part or any(c["N"] == N and c["K"] == K for c in done):
            continue
        t0 = time.time(); TH = []
        for s_ in range(S):
            o = tier_a.run({"topology": "all_to_all", "n": N, "K": float(K), "spread": sb["spread"], "beta": sb["beta"],
                            "freq_sampling": sb["freq_sampling"], "dt": dt, "steps": int(sb["run_tu"] / dt), "record_every": every}, s_)
            t = (np.arange(len(o["r"])) * every + 1) * dt
            TH.append(o["theta"][(t >= sb["window"][0]) & (t <= sb["window"][1])])
        TH = np.array(TH)                                             # (S, T, N)
        y = [float(N * (np.abs(np.exp(1j * TH[s_]).mean(axis=1)) ** 2).mean()) for s_ in range(S)]
        ys = []
        for s_ in range(S):
            team = np.stack([TH[(s_ + a) % S, :, a] for a in range(N)], axis=1)
            ys.append(float(N * (np.abs(np.exp(1j * team).mean(axis=1)) ** 2).mean()))
        done.append({"N": N, "K": K, "y": y, "y_sur": ys, "wall_s": round(time.time() - t0, 1)})
        save(path, {"cells": done})
        print("g1r", N, K, round(np.mean(y), 3), round(np.mean(ys), 3), flush=True)


def g1r_gate(R):
    thresholds()
    cs = []
    for f in sorted(glob.glob(os.path.join(OUT, "g1r_part*.json"))):
        cs += json.load(open(f, encoding="utf-8"))["cells"]
    g = R["grid"]; Ns = np.array(g["N"], float); get = {(c["N"], c["K"]): c for c in cs}; rows = []
    for K in g["K"]:
        ys = [np.array(get[(N, K)]["y"]) for N in g["N"]]; yss = [np.array(get[(N, K)]["y_sur"]) for N in g["N"]]
        a, ci = slope_ci(Ns, ys, R["alpha_ci"]["draws"], R["alpha_ci"]["level"])
        a_s, ci_s = slope_ci(Ns, yss, R["alpha_ci"]["draws"], R["alpha_ci"]["level"], seed=1)
        rows.append({"K": K, "alpha": a, "ci": ci, "alpha_sur": a_s, "ci_sur": ci_s})
    hits = [r["K"] for r in rows if r["ci"][0] > 0 and r["ci_sur"][0] <= 0 <= r["ci_sur"][1] and r["alpha"] >= R["G1r"]["min_alpha"]]
    res = {"gate": "G1r", "pass": bool(hits), "hits": hits, "rows": rows, "commit": commit(),
           "thresholds": "docs/gate_thresholds.yaml (S1) + min_alpha (S10)", "protocol": "docs/prereg/PREREG_G1r.md (S10)",
           "summary": "α by K: " + ", ".join(f"{r['K']}: {r['alpha']:.2f} (cross-run sur {r['alpha_sur']:.2f} [{r['ci_sur'][0]:.2f},{r['ci_sur'][1]:.2f}])" for r in rows)}
    json.dump(res, open(os.path.join(ROOT, "results/gates/G1r.json"), "w", encoding="utf-8"), indent=1, allow_nan=False)
    print("G1r", "PASS" if res["pass"] else "FAIL", res["summary"], "hits", hits)


if __name__ == "__main__":
    if sys.argv[1].startswith("g1r"):
        R = verify_seal("S10", TH_R)
        g1r_cells(R, int(sys.argv[2]), int(sys.argv[3])) if sys.argv[1] == "g1r" else g1r_gate(R)
        sys.exit(0)
    P = verify_seal("S9", TH)
    cmd = sys.argv[1]
    if cmd == "cells":
        cells(P, int(sys.argv[2]), int(sys.argv[3]))
    elif cmd == "hysteresis":
        hysteresis(P)
    else:
        gate(P)
