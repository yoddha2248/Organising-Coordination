"""P2.1 runner (sealed S11).
  python scripts/p2_run.py part1 <part> <nparts>   # sigma x K x N grid -> results/p2/part1_<k>.json
  python scripts/p2_run.py part2 <part> <nparts>   # early-warning K grid -> results/p2/part2_<k>.json
  python scripts/p2_run.py gates                   # -> results/gates/G2.json, G2c.json, G2e.json; results/p2/summary.json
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

OUT = os.path.join(ROOT, "results/p2")
TH = ["docs/prereg/PREREG_P2_1.md", "docs/prereg/protocol_p2_1.yaml"]


def save(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    json.dump(data, open(path + ".tmp", "w", encoding="utf-8"), indent=1, allow_nan=False)
    os.replace(path + ".tmp", path)


def seeds(rng_pair):
    return list(range(rng_pair[0], rng_pair[1] + 1))


def window_r(P, n, K, sigma, sd, rec_tu):
    sb = P["substrate"]; dt = sb["dt"]; every = int(round(rec_tu / dt))
    _, R = tier_a.run_batch_mf(n, K, sigma, sb["beta"], dt, int(sb["run_tu"] / dt), sd, every, sb["freq_sampling"])
    t = (np.arange(R.shape[0]) * every + 1) * dt
    return R[(t >= sb["window"][0]) & (t <= sb["window"][1])]          # (T, S)


def part1(P, part, nparts):
    p1 = P["part1"]; sd = seeds(p1["seeds"]); path = os.path.join(OUT, f"part1_{part}.json")
    done = json.load(open(path, encoding="utf-8"))["cells"] if os.path.exists(path) else []
    todo = [(s, ks, N) for s in p1["sigma"] for ks in p1["K_over_sigma"] for N in p1["N"]]
    for i, (s, ks, N) in enumerate(todo):
        if i % nparts != part or any(c["sigma"] == s and c["K_over_sigma"] == ks and c["N"] == N for c in done):
            continue
        t0 = time.time()
        R = window_r(P, N, ks * s, s, sd, p1["record_tu"])
        done.append({"sigma": s, "K_over_sigma": ks, "K": ks * s, "N": N, "y": [float(v) for v in N * (R ** 2).mean(axis=0)],
                     "r": [float(v) for v in R.mean(axis=0)], "wall_s": round(time.time() - t0, 1)})
        save(path, {"cells": done})
        print("p1", s, ks, N, round(float(np.mean(done[-1]["y"])), 3), done[-1]["wall_s"], flush=True)


def part2(P, part, nparts):
    p2 = P["part2"]; sd = seeds(p2["seeds"]); path = os.path.join(OUT, f"part2_{part}.json")
    done = json.load(open(path, encoding="utf-8"))["cells"] if os.path.exists(path) else []
    for i, K in enumerate(p2["K"]):
        if i % nparts != part or any(c["K"] == K for c in done):
            continue
        t0 = time.time()
        R = window_r(P, p2["N"], K, p2["sigma"], sd, p2["record_tu"])   # (T, S)
        chi, tau = [], []
        for j in range(R.shape[1]):
            x = R[:, j] - R[:, j].mean()
            chi.append(float(p2["N"] * x.var()))
            ac = np.correlate(x, x, "full")[len(x) - 1:] / (x.var() * len(x)) if x.var() > 0 else np.zeros(len(x))
            nz = np.argmax(ac <= 0) if (ac <= 0).any() else len(ac)
            tau.append(float(p2["record_tu"] * ac[:nz].sum()))
        done.append({"K": K, "chi": chi, "tau": tau, "r": [float(v) for v in R.mean(axis=0)], "wall_s": round(time.time() - t0, 1)})
        save(path, {"cells": done})
        print("p2", K, round(float(np.median(chi)), 3), round(float(np.median(tau)), 2), done[-1]["wall_s"], flush=True)


def load(pat):
    cs = []
    for f in sorted(glob.glob(os.path.join(OUT, pat))):
        cs += json.load(open(f, encoding="utf-8"))["cells"]
    return cs


def alpha_curve(Ns, ymeans):
    x = np.log(Ns)
    return [float(np.polyfit(x, np.log(ym), 1)[0]) for ym in ymeans]


def kc_from(Ks, alphas, cross):
    for i in range(len(Ks) - 1):
        if alphas[i] < cross <= alphas[i + 1]:
            return float(Ks[i] + (cross - alphas[i]) / (alphas[i + 1] - alphas[i]) * (Ks[i + 1] - Ks[i]))
    return None


def phase(ynet_by_N, Ns):
    k = int(np.argmax(ynet_by_N))
    return "solo" if k == 0 else ("unbounded" if k == len(Ns) - 1 else "bounded")


def gates(P):
    S1 = thresholds()
    p1, g2, g2c, g2e = P["part1"], P["G2"], P["G2c"], P["G2e"]
    cs = load("part1_*.json"); get = {(c["sigma"], c["K_over_sigma"], c["N"]): c for c in cs}
    Ns = np.array(p1["N"], float); KS = p1["K_over_sigma"]; B = P["bootstrap"]["draws"]; rng = np.random.default_rng(0)
    nseed = len(seeds(p1["seeds"]))
    rows = []
    for s in p1["sigma"]:
        Ks = [ks * s for ks in KS]
        Y = np.array([[get[(s, ks, int(N))]["y"] for N in Ns] for ks in KS])          # (K, N, seeds)
        a = alpha_curve(Ns, Y.mean(axis=2)); kc = kc_from(Ks, a, g2["alpha_cross"])
        boots = []
        for _ in range(B):
            idx = rng.integers(0, nseed, (len(Ns), nseed))
            Yb = np.stack([Y[:, n, idx[n]] for n in range(len(Ns))], axis=1).mean(axis=2)
            kb = kc_from(Ks, alpha_curve(Ns, Yb), g2["alpha_cross"])
            if kb is not None:
                boots.append(kb)
        ci = [float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))] if boots else None
        rows.append({"sigma": s, "K": Ks, "alpha": a, "K_c": kc, "K_c_ci": ci, "K_c_over_sigma": kc / s if kc else None,
                     "boot_defined_frac": len(boots) / B})
    kcs = [r["K_c"] for r in rows]
    ok2 = len(kcs) >= S1["G2"]["min_spread_values"] and all(k is not None for k in kcs) and all(kcs[i + 1] > kcs[i] for i in range(len(kcs) - 1))
    base = {"commit": commit(), "protocol": "docs/prereg/PREREG_P2_1.md (S11)"}
    os.makedirs(os.path.join(ROOT, "results/gates"), exist_ok=True)
    json.dump({"gate": "G2", "pass": bool(ok2), "rows": rows, "thresholds": "docs/gate_thresholds.yaml (S1)", **base,
               "summary": "K_c by σ: " + ", ".join(f"{r['sigma']}: {r['K_c'] and round(r['K_c'], 3)} (K_c/σ {r['K_c_over_sigma'] and round(r['K_c_over_sigma'], 2)})" for r in rows)},
              open(os.path.join(ROOT, "results/gates/G2.json"), "w", encoding="utf-8"), indent=1, allow_nan=False)
    # phase map (all sigma, both costs), robustness by bootstrap
    pmap = []
    for s in p1["sigma"]:
        for ks in KS:
            Y = np.array([get[(s, ks, int(N))]["y"] for N in Ns])                       # (N, seeds)
            for c in g2c["costs"]:
                cost = c * (Ns - 1) / 2
                ph = phase(Y.mean(axis=1) - cost, Ns)
                hits = 0
                for _ in range(B):
                    idx = rng.integers(0, nseed, (len(Ns), nseed))
                    yb = np.array([Y[n, idx[n]].mean() for n in range(len(Ns))])
                    hits += phase(yb - cost, Ns) == ph
                pmap.append({"sigma": s, "K_over_sigma": ks, "K": ks * s, "cost": c, "phase": ph, "robust_frac": hits / B,
                             "best_N": int(Ns[int(np.argmax(Y.mean(axis=1) - cost))]), "y_net": [float(v) for v in Y.mean(axis=1) - cost]})
    sub = {c: [m for m in pmap if m["sigma"] == g2c["sigma"] and m["cost"] == c] for c in g2c["costs"]}
    def robust(c, ph):
        return [m["K"] for m in sub[c] if m["phase"] == ph and m["robust_frac"] >= g2c["robust"]]
    first_unb = {c: (min(robust(c, "unbounded")) if robust(c, "unbounded") else None) for c in g2c["costs"]}
    ok2c = all(robust(c, p) for c in g2c["costs"] for p in ("solo", "bounded", "unbounded"))
    c_lo, c_hi = g2c["costs"]
    ok2c = ok2c and first_unb[c_lo] is not None and first_unb[c_hi] is not None and first_unb[c_hi] >= first_unb[c_lo]
    json.dump({"gate": "G2c", "pass": bool(ok2c), "first_unbounded_K": {str(k): v for k, v in first_unb.items()},
               "robust_by_cost": {str(c): {p: robust(c, p) for p in ("solo", "bounded", "unbounded")} for c in g2c["costs"]},
               "sigma_0_5": sub and {str(c): v for c, v in sub.items()}, **base,
               "summary": "; ".join(f"c={c}: solo {robust(c, 'solo')}, bounded {robust(c, 'bounded')}, unbounded from {first_unb[c]}" for c in g2c["costs"])},
              open(os.path.join(ROOT, "results/gates/G2c.json"), "w", encoding="utf-8"), indent=1, allow_nan=False)
    # early warning
    p2 = load("part2_*.json"); p2.sort(key=lambda c: c["K"])
    Kg = [c["K"] for c in p2]; chi = [float(np.median(c["chi"])) for c in p2]; tau = [float(np.median(c["tau"])) for c in p2]
    kc05 = next(r["K_c"] for r in rows if r["sigma"] == P["part2"]["sigma"])
    res = {"K": Kg, "chi": chi, "tau": tau, "K_c": kc05}
    ok2e = kc05 is not None
    if ok2e:
        checks = {}
        for name, v in (("chi", chi), ("tau", tau)):
            ip = int(np.argmax(v)); kpk = Kg[ip]
            a_ok = g2e["peak_window"][0] * kc05 <= kpk <= g2e["peak_window"][1] * kc05
            early = [i for i, k in enumerate(Kg) if k <= g2e["early_at"] * kc05]
            ie = early[-1] if early else 0
            b_ok = Kg[ie] > 0 and v[ie] >= g2e["early_factor"] * v[0]
            c_ok = all(v[i + 1] >= (1 - g2e["rise_tolerance"]) * v[i] for i in range(ip))
            checks[name] = {"peak_K": kpk, "peak_ok": a_ok, "early_K": Kg[ie], "early_ratio": v[ie] / v[0] if v[0] else None, "early_ok": b_ok, "rise_ok": c_ok}
        ok2e = all(x["peak_ok"] and x["early_ok"] and x["rise_ok"] for x in checks.values())
        res["checks"] = checks
    json.dump({"gate": "G2e", "pass": bool(ok2e), **res, **base,
               "summary": f"K_c(0.5) = {kc05}; " + (", ".join(f"{n}: peak K {c['peak_K']}, ×{c['early_ratio'] and round(c['early_ratio'], 2)} at K {c['early_K']}" for n, c in res.get("checks", {}).items()))},
              open(os.path.join(ROOT, "results/gates/G2e.json"), "w", encoding="utf-8"), indent=1, allow_nan=False)
    save(os.path.join(OUT, "summary.json"), {"phase_map": [{k: m[k] for k in ("sigma", "K_over_sigma", "K", "cost", "phase", "robust_frac", "best_N")} for m in pmap],
                                             "kc": [{"sigma": r["sigma"], "K_c": r["K_c"]} for r in rows],
                                             "ews": [{"K": k, "chi": a, "tau": b} for k, a, b in zip(Kg, chi, tau)]})
    for g in ("G2", "G2c", "G2e"):
        d = json.load(open(os.path.join(ROOT, f"results/gates/{g}.json"), encoding="utf-8"))
        print(g, "PASS" if d["pass"] else "FAIL", d["summary"])


if __name__ == "__main__":
    P = verify_seal("S11", TH)
    cmd = sys.argv[1]
    if cmd in ("part1", "part2"):
        {"part1": part1, "part2": part2}[cmd](P, int(sys.argv[2]), int(sys.argv[3]))
    else:
        gates(P)
