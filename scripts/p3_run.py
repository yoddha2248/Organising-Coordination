"""P3.1 runner (sealed S13).
  python scripts/p3_run.py run <part> <nparts>   # all cells -> results/p3/cells_<part>.json
  python scripts/p3_run.py gates                 # -> results/gates/G4.json, G4n.json, G4m.json, G4s.json; results/p3/summary.json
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

OUT = os.path.join(ROOT, "results/p3")
TH = ["docs/prereg/PREREG_P3_1.md", "docs/prereg/protocol_p3_1.yaml"]


def save(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    json.dump(data, open(path + ".tmp", "w", encoding="utf-8"), indent=1, allow_nan=False)
    os.replace(path + ".tmp", path)


def seeds(pair):
    return list(range(pair[0], pair[1] + 1))


def cell_list(P):
    g, md = P["grid"], P["modular"]
    out = []
    for N in g["N"][::-1]:                      # big cells first, so the two parts balance
        for K in g["K"]:
            out += [("all_to_all", N, K, None), ("star", N, K, None)]
            out += [("modular_lambda", N, K, lam) for lam in md["lambda"]]
            out += [("random_matched", N, K, lam) for lam in md["lambda"]]
    return out


def run_cell(P, topo, N, K, lam):
    sb, g, md = P["substrate"], P["grid"], P["modular"]
    sd = seeds(g["seeds"]); dt = sb["dt"]
    if topo == "random_matched":
        _, links = tier_a.make_field("modular_lambda", N, K, sd, m=md["m"], lam=lam, d_out=md["d_out"])
        field, links = tier_a.make_field("random_matched", N, K, sd, n_edges=links)
    elif topo == "modular_lambda":
        field, links = tier_a.make_field(topo, N, K, sd, m=md["m"], lam=lam, d_out=md["d_out"])
    else:
        field, links = tier_a.make_field(topo, N, K, sd)
    every = int(round(sb["record_tu"] / dt))
    R, T, freq = tier_a.run_batch_graph(field, N, g["sigma"], sb["beta"], dt, int(sb["run_tu"] / dt), sd, every,
                                        sb["freq_sampling"], window=sb["window"])
    w = (T >= sb["window"][0]) & (T <= sb["window"][1])
    R = R[w]
    hh = [tier_a.cluster_hhi(freq[i], P["clusters"]["freq_tol"]) for i in range(len(sd))]
    return {"topo": topo, "N": N, "K": K, "lam": lam, "links": [int(x) for x in links],
            "y": [float(v) for v in N * (R ** 2).mean(axis=0)], "r": [float(v) for v in R.mean(axis=0)],
            "hhi": [h for h, _ in hh], "largest": [l for _, l in hh]}


def run(P, part, nparts):
    path = os.path.join(OUT, f"cells_{part}.json")
    done = json.load(open(path, encoding="utf-8"))["cells"] if os.path.exists(path) else []
    have = {(c["topo"], c["N"], c["K"], c["lam"]) for c in done}
    for i, key in enumerate(cell_list(P)):
        if i % nparts != part or key in have:
            continue
        t0 = time.time()
        c = run_cell(P, *key); c["wall_s"] = round(time.time() - t0, 1)
        done.append(c); save(path, {"cells": done})
        print(key, round(float(np.mean(c["y"])), 2), round(float(np.median(c["hhi"])), 3), c["wall_s"], flush=True)


def load():
    cs = []
    for f in sorted(glob.glob(os.path.join(OUT, "cells_*.json"))):
        cs += json.load(open(f, encoding="utf-8"))["cells"]
    return {(c["topo"], c["N"], c["K"], c["lam"]): c for c in cs}


def alpha(Ns, ymeans):
    return float(np.polyfit(np.log(Ns), np.log(ymeans), 1)[0])


def gates(P):
    thresholds()                                   # S1 verified
    get = load(); g, md = P["grid"], P["modular"]
    Ns = np.array(g["N"], float); B = P["bootstrap"]["draws"]; rng = np.random.default_rng(0)
    nseed = len(seeds(g["seeds"])); lams = md["lambda"]
    base = {"commit": commit(), "protocol": "docs/prereg/PREREG_P3_1.md (S13)"}

    def alpha_ci(topo, K, lam):
        Y = np.array([get[(topo, int(N), K, lam)]["y"] for N in Ns])            # (N, seeds)
        a = alpha(Ns, Y.mean(axis=1)); bs = []
        for _ in range(B):
            idx = rng.integers(0, nseed, (len(Ns), nseed))
            bs.append(alpha(Ns, np.array([Y[n, idx[n]].mean() for n in range(len(Ns))])))
        return a, [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]

    def paired_ci(a, b, level):
        d = np.array(a) - np.array(b); bs = [d[rng.integers(0, nseed, nseed)].mean() for _ in range(B)]
        q = (1 - level) / 2 * 100
        return float(d.mean()), [float(np.percentile(bs, q)), float(np.percentile(bs, 100 - q))]

    # table of every topology cell
    table = []
    for K in g["K"]:
        for topo, lam in [("all_to_all", None), ("star", None)] + [(t, l) for t in ("modular_lambda", "random_matched") for l in lams]:
            a, ci = alpha_ci(topo, K, lam)
            c256 = get[(topo, 256, K, lam)]
            row = {"topo": topo, "K": K, "lam": lam, "alpha": a, "alpha_ci": ci,
                   "hhi_256": float(np.median(c256["hhi"])), "largest_256": float(np.median(c256["largest"])),
                   "hhi_128": float(np.median(get[(topo, 128, K, lam)]["hhi"])),
                   "y_by_N": [float(np.mean(get[(topo, int(N), K, lam)]["y"])) for N in Ns]}
            for cst in P["costs"]:
                yn = [float(np.mean(np.array(get[(topo, int(N), K, lam)]["y"]) - cst * np.array(get[(topo, int(N), K, lam)]["links"]) / N)) for N in Ns]
                k = int(np.argmax(yn))
                row[f"net_{cst}"] = yn
                row[f"phase_{cst}"] = "solo" if k == 0 else ("unbounded" if k == len(Ns) - 1 else "bounded")
                row[f"best_N_{cst}"] = int(Ns[k])
            table.append(row)
    T = {(r["topo"], r["K"], r["lam"]): r for r in table}

    # G4
    G4 = P["G4"]
    Q = [(K, lam) for K in g["K"] for lam in lams if lam > 0
         and T[("modular_lambda", K, lam)]["alpha_ci"][0] > G4["alpha_ci_lower_gt"] and T[("modular_lambda", K, lam)]["hhi_256"] <= G4["hhi_max"]]
    ok4 = len(Q) > 0
    json.dump({"gate": "G4", "pass": ok4, "qualifying": [{"K": K, "lam": l, "alpha": T[("modular_lambda", K, l)]["alpha"],
               "alpha_ci": T[("modular_lambda", K, l)]["alpha_ci"], "hhi_256": T[("modular_lambda", K, l)]["hhi_256"]} for K, l in Q], **base,
               "summary": f"{len(Q)} modular configurations with λ > 0 are convex (α CI > 0) with median HHI ≤ 0.25 at N = 256"},
              open(os.path.join(ROOT, "results/gates/G4.json"), "w", encoding="utf-8"), indent=1, allow_nan=False)

    # G4n
    lvl = 1 - (1 - P["G4n"]["family_level"]) / max(len(Q), 1)
    nrows = []
    for K, lam in Q:
        d, ci = paired_ci(get[("modular_lambda", 256, K, lam)]["y"], get[("modular_lambda", 256, K, 0.0)]["y"], lvl)
        nrows.append({"K": K, "lam": lam, "y_diff_vs_lambda0": d, "ci": ci, "level": lvl, "pass": ci[0] > 0})
    ok4n = any(r["pass"] for r in nrows)
    best = max(nrows, key=lambda r: r["ci"][0]) if nrows else None
    json.dump({"gate": "G4n", "pass": ok4n, "rows": nrows, **base,
               "summary": (f"best: K {best['K']}, λ {best['lam']}: Δy = {best['y_diff_vs_lambda0']:.2f}, CI [{best['ci'][0]:.2f}, {best['ci'][1]:.2f}] at level {lvl:.4f}" if best else "Q empty")},
              open(os.path.join(ROOT, "results/gates/G4n.json"), "w", encoding="utf-8"), indent=1, allow_nan=False)

    # G4m
    gm = P["G4m"]; mrows = []
    def lam_star(K, key):
        for i, l in enumerate(lams):
            if T[("modular_lambda", K, l)][key] > gm["hhi_cross"]:
                return i
        return None
    for K in [k for k in g["K"] if k >= gm["K_min"]]:
        i256, i128 = lam_star(K, "hhi_256"), lam_star(K, "hhi_128")
        ok = T[("modular_lambda", K, 0.0)]["hhi_256"] <= gm["hhi_cross"] and i256 is not None and i128 is not None and abs(i256 - i128) <= gm["max_grid_steps_apart"]
        mrows.append({"K": K, "lam_star_256": lams[i256] if i256 is not None else None, "lam_star_128": lams[i128] if i128 is not None else None,
                      "hhi_256_by_lam": [T[("modular_lambda", K, l)]["hhi_256"] for l in lams],
                      "hhi_128_by_lam": [T[("modular_lambda", K, l)]["hhi_128"] for l in lams], "pass": bool(ok), "_i": i256})
    ok4m = all(r["pass"] for r in mrows)
    # G4s
    srows = []
    for r in mrows:
        i = r.pop("_i")
        if i is None or i == 0:
            srows.append({"K": r["K"], "pass": False, "reason": "λ*(256) undefined or at λ = 0"}); continue
        ent = []
        for l in (lams[i - 1], lams[i]):
            d, ci = paired_ci(get[("modular_lambda", 256, r["K"], l)]["hhi"], get[("random_matched", 256, r["K"], l)]["hhi"], P["G4s"]["level"])
            ent.append({"lam": l, "hhi_diff": d, "ci": ci, "excludes_0": ci[0] > 0 or ci[1] < 0})
        srows.append({"K": r["K"], "points": ent, "pass": any(e["excludes_0"] for e in ent)})
    ok4s = bool(srows) and all(r["pass"] for r in srows)
    json.dump({"gate": "G4m", "pass": ok4m, "rows": mrows, **base,
               "summary": "; ".join(f"K {r['K']}: λ*(256) {r['lam_star_256']}, λ*(128) {r['lam_star_128']}" for r in mrows)},
              open(os.path.join(ROOT, "results/gates/G4m.json"), "w", encoding="utf-8"), indent=1, allow_nan=False)
    json.dump({"gate": "G4s", "pass": ok4s, "rows": srows, **base,
               "summary": "; ".join(f"K {r['K']}: " + (", ".join(f"λ {e['lam']} ΔHHI {e['hhi_diff']:.3f} [{e['ci'][0]:.3f}, {e['ci'][1]:.3f}]" for e in r.get("points", [])) or r.get("reason", "")) for r in srows)},
              open(os.path.join(ROOT, "results/gates/G4s.json"), "w", encoding="utf-8"), indent=1, allow_nan=False)
    save(os.path.join(OUT, "summary.json"), {"table": table})
    for gname in ("G4", "G4n", "G4m", "G4s"):
        d = json.load(open(os.path.join(ROOT, f"results/gates/{gname}.json"), encoding="utf-8"))
        print(gname, "PASS" if d["pass"] else "FAIL", d["summary"])


if __name__ == "__main__":
    P = verify_seal("S13", TH)
    if sys.argv[1] == "run":
        run(P, int(sys.argv[2]), int(sys.argv[3]))
    else:
        gates(P)
