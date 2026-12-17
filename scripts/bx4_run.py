"""BX.4 runner (sealed S20): Tier A½ discrete workers.
  python scripts/bx4_run.py run <part>   # part 1..4 -> results/studies/bridge/bx4/part<part>.json
  python scripts/bx4_run.py gates        # -> results/gates/BX7a.json, BX7b.json, BX7c.json
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.dirname(__file__))
from seals import commit, verify_seal  # noqa: E402
from mct import channel as ch  # noqa: E402
from mct import discrete as d  # noqa: E402

OUT = os.path.join(ROOT, "results/studies/bridge/bx4")
TH = ["docs/studies/bridge/PREREG_BX4.md", "docs/studies/bridge/protocol_bx4.yaml"]


def save(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    json.dump(data, open(path + ".tmp", "w", encoding="utf-8"), indent=1, allow_nan=False)
    os.replace(path + ".tmp", path)


def grid(g):
    return np.round(np.arange(g["start"], g["stop"] + 1e-9, g["step"]), 4)


def per_seed(o, key, S):
    return o[key].reshape(S, -1)


def run(P, part):
    m = P["model"]; seeds = list(range(P["seeds"][0], P["seeds"][1] + 1)); S = len(seeds); res = []
    kw = dict(p0=m["p0"], gamma=m["gamma"], lo=m["lo"], hi=m["hi"])
    if part in (1, 4):
        q = P[f"part{part}"]; Ks = grid(q["K"])
        Ns = q["N"] if isinstance(q["N"], list) else [q["N"]]
        for N in Ns:
            for L in q["L"]:
                for b in (q["b"] if isinstance(q["b"], list) else [q["b"]]):
                    o = d.run(N, Ks, seeds, L=L, b=b, topology="board", ready=round(L / 8), rounds=q["rounds"], window=tuple(q["window"]), **kw)
                    res.append({"N": N, "L": L, "b": b, "K": Ks.tolist(), **{k: per_seed(o, k, S).round(6).tolist() for k in ("r", "r_loc", "handoff", "attempts")}})
                    print(part, N, L, b, flush=True)
    elif part == 2:
        q = P["part2"]
        for dp in q["steps"]:
            for name, c in q["centres"].items():
                for K in q["K"]:
                    o = d.run(q["N"], K, seeds, L=q["L"], ready=q["ready"], rounds=q["rounds"], window=tuple(q["window"]), centre=c,
                              tempo_step=(q["step_round"], dp) if dp else None, **kw)
                    res.append({"step": dp, "centre": name, "K": K, **{k: o[k].round(6).tolist() for k in ("r", "r_loc", "handoff", "attempts")}})
            print(part, dp, flush=True)
    elif part == 3:
        q = P["part3"]
        for topo in q["topology"]:
            for b in q["b"]:
                o = d.run(q["N"], q["K"], seeds, L=q["L"], ready=q["ready"], b=b, topology=topo, rounds=q["rounds"], window=tuple(q["window"]), **kw)
                res.append({"topology": topo, "b": b, "K": q["K"], **{k: per_seed(o, k, S).round(6).tolist() for k in ("r", "r_loc", "rb", "handoff", "attempts")}})
                print(part, topo, b, flush=True)
    save(os.path.join(OUT, f"part{part}.json"), {"seeds": seeds, "rows": res})


def gates(P):
    from scipy.stats import spearmanr
    ld = lambda k: json.load(open(os.path.join(OUT, f"part{k}.json"), encoding="utf-8"))["rows"]
    m = P["model"]; base = {"commit": commit(), "protocol": "docs/studies/bridge/PREREG_BX4.md (S20)"}
    gd = os.path.join(ROOT, "results/gates"); os.makedirs(gd, exist_ok=True)

    def dump(name, ok, summary, **kw):
        json.dump({"gate": name, "pass": bool(ok), **kw, **base, "summary": summary}, open(os.path.join(gd, f"{name}.json"), "w", encoding="utf-8"),
                  indent=1, allow_nan=False)

    # BX7a
    a = P["BX7a"]; rows = []
    for r in ld(1):
        pred = d.predicted_kc(m["p0"], m["gamma"], r["L"], m["lo"], m["hi"])[0]
        k = ch.k_threshold(np.array(r["K"]), np.array(r["r"]).mean(0), a["level"])
        rows.append({"N": r["N"], "L": r["L"], "pred": float(pred), "K_level": float(k), "ratio": float(k / pred),
                     "ok": bool(a["band"][0] <= k / pred <= a["band"][1])})
    mono = all(all(x["K_level"] > y["K_level"] for x, y in zip(sel, sel[1:]))
               for sel in [sorted([r for r in rows if r["N"] == N], key=lambda r: r["L"]) for N in sorted({r["N"] for r in rows})])
    dump("BX7a", all(r["ok"] for r in rows) and mono, f"decreasing in L: {mono}; " + "; ".join(f"N {r['N']} L {r['L']}: {r['K_level']:.3f} vs {r['pred']:.3f} ({r['ratio']:.2f})" for r in rows),
         rows=rows, decreasing_in_L=mono)
    # BX7b
    b = P["BX7b"]; B = P["bootstrap"]["draws"]; rng = np.random.default_rng(P["bootstrap"]["seed"])
    p2 = ld(2); get = {(r["step"], r["centre"], r["K"]): r for r in p2}
    succ = lambda r: np.array(r["handoff"]) / np.array(r["attempts"])
    pace = lambda r: float(np.mean(r["attempts"]) * P["part2"]["L"])
    rows = []
    for dp in b["steps"]:
        for K in P["part2"]["K"]:
            sp = succ(get[(dp, b["pace"], K)]); n = len(sp); row = {"step": dp, "K": K, "success_pace": float(sp.mean())}
            ok_i = True
            for rc in b["reactive"]:
                diff = sp - succ(get[(dp, rc, K)])
                boots = [diff[rng.integers(0, n, n)].mean() for _ in range(B)]
                lo, hi = np.percentile(boots, [2.5, 97.5])
                row[f"diff_vs_{rc}"] = {"mean": float(diff.mean()), "ci": [float(lo), float(hi)]}; ok_i &= bool(lo > 0)
            pp, pb = pace(get[(dp, b["pace"], K)]), pace(get[(dp, b["pace_reference"], K)])
            ok_ii = abs(pp - pb) <= b["pace_tol"]
            means = [float(succ(get[(dp, c, K)]).mean()) for c in b["leak_order"]]
            ok_iii = all(x > y for x, y in zip(means, means[1:]))
            row.update({"pace": pp, "pace_board": pb, "reactive_pace": {rc: pace(get[(dp, rc, K)]) for rc in b["reactive"]},
                        "leak_success": means, "ok_i": ok_i, "ok_ii": bool(ok_ii), "ok_iii": bool(ok_iii)})
            rows.append(row)
    dump("BX7b", all(r["ok_i"] and r["ok_ii"] and r["ok_iii"] for r in rows),
         "; ".join(f"step {r['step']} K {r['K']}: pace-tracker {r['success_pace']:.3f} (min CI lo vs reactive "
                   f"{min(v['ci'][0] for k, v in r.items() if k.startswith('diff_vs_')):.3f}), pace {r['pace']:.3f} vs board {r['pace_board']:.3f}, "
                   f"leak {', '.join(f'{x:.3f}' for x in r['leak_success'])}" for r in rows), rows=rows)
    # BX7c
    c = P["BX7c"]; pts = []
    for r in ld(3):
        for j, K in enumerate(r["K"]):
            col = lambda k: float(np.mean([s[j] for s in r[k]]))
            sf = float(np.mean([h[j] / a_[j] for h, a_ in zip(r["handoff"], r["attempts"])]))
            pts.append({"topology": r["topology"], "b": r["b"], "K": K, "r_loc": col("r_loc"), "r": col("r"), "rb": col("rb"), "success": sf})
    rho = lambda sel, k: float(spearmanr([p[k] for p in sel], [p["success"] for p in sel])[0])
    res = {"pooled": rho(pts, c["score"]), **{t: rho([p for p in pts if p["topology"] == t], c["score"]) for t in ("board", "ring")}}
    rep = {k: {"pooled": rho(pts, k), **{t: rho([p for p in pts if p["topology"] == t], k) for t in ("board", "ring")}} for k in ("r", "rb")}
    dump("BX7c", all(v >= c["rho_min"] for v in res.values()),
         f"r_B(loc): pooled {res['pooled']:.3f}, board {res['board']:.3f}, ring {res['ring']:.3f}; reported r_B(a): pooled {rep['r']['pooled']:.3f}, "
         f"ring {rep['r']['ring']:.3f}; r_B(b): pooled {rep['rb']['pooled']:.3f}", rho=res, reported=rep, points=pts)
    # part 4, reported only
    p4 = []
    for r in ld(4):
        k = ch.k_threshold(np.array(r["K"]), np.array(r["r"]).mean(0), P["BX7a"]["level"])
        tempo = 2 * np.pi * m["p0"] / r["L"]; age = (1 - r["b"]) / r["b"]
        p4.append({"L": r["L"], "b": r["b"], "tempo_x_age": float(tempo * age), "K_level": float(k) if np.isfinite(k) else None})
    save(os.path.join(OUT, "part4_summary.json"), {"rows": p4})
    for g in ("BX7a", "BX7b", "BX7c"):
        d_ = json.load(open(os.path.join(gd, f"{g}.json"), encoding="utf-8"))
        print(g, "PASS" if d_["pass"] else "FAIL", d_["summary"][:900])
    print("part 4:", p4)


if __name__ == "__main__":
    P = verify_seal("S20", TH)
    if sys.argv[1] == "run":
        run(P, int(sys.argv[2]))
    else:
        gates(P)
