"""BF.1, BF.2, BF.5 runner (sealed S28, D98).
  python scripts/bf_run.py run <part> <nparts>   -> results/studies/ra/bf/cells_<part>.json (resumes by cell)
  python scripts/bf_run.py gates                 -> results/gates/BF1a, BF1b, BF2a, BF5a, BF5b .json; BF2b reported in BF2a.json"""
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

OUT = os.path.join(ROOT, "results/studies/ra/bf")
TH = ["docs/studies/ra/PREREG_BF.md", "docs/studies/ra/protocol_bf.yaml"]


def rng_seeds(p):
    return list(range(p[0], p[1] + 1))


def rules(P):
    import bx6_lib as L
    from mct import coordination as co
    from mct import mosaic as mo
    c1 = P["BF1"]["cell"]

    def g4r(seeds, opts):
        Q = L.P32; sb, c = Q["substrate"], Q["coordinator"]
        o = co.run(c1["rule"], c1["n"], sb["K"], c1["lam"], sb["sigma"], Q["tempo"]["mean"], c1["delta"], seeds, m=sb["m"], beta=sb["beta"],
                   dt=sb["dt"], run_tu=sb["run_tu"], window=tuple(sb["window"]), record_tu=sb["record_tu"], eta=c["eta"], k_i=c["k_i"],
                   obs_tu=c["obs_tu"], d_out=sb["d_out"], **opts)
        ms = [co.measures(o["Z"][:, i], c1["n"], sb["record_tu"], Q["locked"]["freq_tol"], Q["locked"]["plv_min"]) for i in range(len(seeds))]
        lk = [bool(m["locked"]) for m in ms]; oci = [float(m["oci"]) for m in ms]; mean, ci = L.boot_ci(oci)
        return {"locked": int(sum(lk)), "per_seed": lk, "oci": mean, "oci_ci": ci, "score": sum(lk) / len(seeds),
                "summary": f"locked {sum(lk)}/{len(seeds)}, OCI {mean:.3f} [{ci[0]:.3f}, {ci[1]:.3f}]"}

    def x3(seeds, opts):
        r = L.x3(seeds, opts); n = len(seeds); r["score"] = min(r["H_locked"] / n, 1 - r["VL_locked"] / n); return r

    def z1(seeds, opts):
        r = L.z1(seeds, opts); r.pop("_cells", None); r["score"] = r["top_locked"] / len(seeds); return r

    def m1(seeds, opts):
        sb = L.DM1["substrate"]; win = tuple(sb["structure_window"]); b = P["BF2"]["emergent"]["b"]
        st = mo.structure(mo.run("swing", 256, seeds, b=b, tau=0.1, D=0.15, K=sb["K"], tempo=sb["tempo"], centre="centroid", dt=sb["dt"],
                                 run_tu=400.0, record_every=sb["record_every"], **opts), win, 256)
        lk = [float(v) for v in st["locked"]]
        return {"per_seed": lk, "score": float(np.mean(lk)), "summary": f"swinging b {b}: locked {np.mean(lk):.2f}"}
    return {"G4c_robust": g4r, "X3": x3, "Z1": z1, "M1": m1}


def reports(kind, level, rt):
    return {"reports": {"kind": kind, "level": level, "round_tu": rt, "frac": 0.25}}


def jobs(P):
    rt = P["round_tu"]; J = []
    b1 = P["BF1"]; s1 = rng_seeds(b1["seeds"])
    J.append(("BF1", "G4c_robust", "ideal", 0.0, {}, s1)); J.append(("BF1", "G4c_robust", "sampled", 0.0, reports("sampled", 0.0, rt), s1))
    for k, lev in b1["value"].items():
        J.append(("BF1", "G4c_robust", k, lev, reports(k, lev, rt), s1))
    for k, levs in b1["time"].items():
        for lev in levs:
            J.append(("BF1", "G4c_robust", k, lev, {"views": {"kind": "async", "level": lev}} if k == "async" else reports(k, lev, rt), s1))
    b2 = P["BF2"]; s2 = rng_seeds(b2["seeds"])
    for lev in b2["emergent"]["levels"]:
        for k in ("async", "shared"):
            J.append(("BF2", "M1", k, lev, {"views": {"kind": k, "level": lev}}, s2))
    for r in b2["embodied"]["rules"]:
        for lev in b2["embodied"]["levels"]:
            for k in ("async", "shared"):
                J.append(("BF2", r, k, lev, {"views": {"kind": k, "level": lev}}, s2))
    b5 = P["BF5"]; s5 = rng_seeds(b5["seeds"])
    for bud, arms in b5["budgets"].items():
        for r in b5["rules"]:
            for rr, q in arms:
                J.append(("BF5", r, f"b{bud}_r{rr}", q, {"reports": {"kind": "quantize", "level": q, "round_tu": rr}}, s5))
    return J


def run(P, part, nparts):
    R = rules(P); path = os.path.join(OUT, f"cells_{part}.json")
    done = json.load(open(path, encoding="utf-8"))["cells"] if os.path.exists(path) else []
    have = {(c["study"], c["rule"], c["kind"], c["level"]) for c in done}
    for i, (st, r, k, lev, opts, seeds) in enumerate(jobs(P)):
        if i % nparts != part or (st, r, k, lev) in have:
            continue
        t0 = time.time(); res = R[r](seeds, opts)
        done.append({"study": st, "rule": r, "kind": k, "level": lev, **res, "wall_s": round(time.time() - t0, 1)})
        os.makedirs(OUT, exist_ok=True)
        json.dump({"cells": done}, open(path + ".tmp", "w", encoding="utf-8"), indent=1, default=float); os.replace(path + ".tmp", path)
        print(st, r, k, lev, f"score {res['score']:.2f}", res["summary"], flush=True)


def boot_diff(a, b, B=2000):
    d = np.asarray(a, float) - np.asarray(b, float); g = np.random.default_rng(0)
    bs = [d[g.integers(0, len(d), len(d))].mean() for _ in range(B)]
    return float(d.mean()), [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]


def gates(P):
    from scipy.stats import spearmanr
    from bx6_run import mean_age
    cs = []
    for f in sorted(glob.glob(os.path.join(OUT, "cells_*.json"))):
        cs += json.load(open(f, encoding="utf-8"))["cells"]
    get = lambda st, r, k, lev: next(c for c in cs if c["study"] == st and c["rule"] == r and c["kind"] == k and c["level"] == lev)
    gd = os.path.join(ROOT, "results/gates"); base = {"commit": commit(), "protocol": "docs/studies/ra/PREREG_BF.md (S28)"}
    dump = lambda g, d: json.dump({"gate": g, **d, **base}, open(os.path.join(gd, f"{g}.json"), "w", encoding="utf-8"), indent=1, default=float)
    b1 = P["BF1"]; a = b1["BF1a"]; ide = get("BF1", "G4c_robust", "ideal", 0.0); rows = []
    for k, lev in b1["value"].items():
        c = get("BF1", "G4c_robust", k, lev)
        rows.append({"kind": k, "level": lev, "locked": c["locked"], "oci_ci": c["oci_ci"],
                     "ok": c["locked"] >= ide["locked"] - a["locked_slack"] and c["oci_ci"][0] > a["oci_ci_lower_min"]})
    ok = sum(r["ok"] for r in rows) >= a["need"]
    dump("BF1a", {"pass": bool(ok), "ideal_locked": ide["locked"], "rows": rows,
                  "summary": f"ideal locked {ide['locked']}/20; " + "; ".join(f"{r['kind']} {r['level']}: locked {r['locked']}, OCI CI lower {r['oci_ci'][0]:.3f} ({'ok' if r['ok'] else 'fail'})" for r in rows)})
    pts = [(0.0, ide["score"])] + [(mean_age(c["kind"], c["level"]), c["score"]) for c in cs if c["study"] == "BF1" and c["kind"] in ("sampled", "drop", "delay", "async")]
    pts.sort(); ys = [p[1] for p in pts]; bb = b1["BF1b"]
    if min(ys) >= bb["holds_min"]:
        dump("BF1b", {"pass": True, "points": pts, "summary": f"holds at every age (score ≥ {min(ys):.2f})"})
    else:
        rho = float(spearmanr([p[0] for p in pts], ys)[0])
        dump("BF1b", {"pass": bool(rho <= bb["rho_max"]), "rho": rho, "points": pts, "summary": f"ρ(age, score) {rho:.2f} over {len(pts)} conditions"})
    b2 = P["BF2"]; rows = []
    for lev in b2["emergent"]["levels"]:
        sh, asy = get("BF2", "M1", "shared", lev), get("BF2", "M1", "async", lev)
        m, ci = boot_diff(sh["per_seed"], asy["per_seed"])
        rows.append({"level": lev, "shared": sh["score"], "async": asy["score"], "diff": m, "ci": ci, "ok": ci[0] > 0})
    emb = []
    for r in b2["embodied"]["rules"]:
        for lev in b2["embodied"]["levels"]:
            sh, asy = get("BF2", r, "shared", lev), get("BF2", r, "async", lev)
            emb.append({"rule": r, "level": lev, "shared": sh["score"], "async": asy["score"], "shared_minus_async": sh["score"] - asy["score"],
                        "as_predicted": sh["score"] - asy["score"] <= b2["embodied"]["predicted_max_shared_advantage"]})
    dump("BF2a", {"pass": all(r["ok"] for r in rows), "rows": rows, "BF2b_reported": emb,
                  "summary": "emergent centre: " + "; ".join(f"Δ {r['level']}: shared {r['shared']:.2f} vs async {r['async']:.2f}, diff {r['diff']:+.2f} CI [{r['ci'][0]:+.2f}, {r['ci'][1]:+.2f}]" for r in rows)
                             + f". BF2b (reported): shared no better than async in {sum(e['as_predicted'] for e in emb)}/{len(emb)} embodied cells"})
    b5 = P["BF5"]; rows_a, rows_b = [], []
    for bud, arms in b5["budgets"].items():
        gaps = 0
        for r in b5["rules"]:
            sc = [get("BF5", r, f"b{bud}_r{rr}", q)["score"] for rr, q in arms]
            if min(sc) >= b5["BF5a"]["holds_min"]:
                rows_a.append({"budget": bud, "rule": r, "scores": sc, "rho": None, "ok": True})
            else:
                rho = float(spearmanr([a_[0] for a_ in arms], sc)[0]) if len(set(sc)) > 1 else 0.0
                rows_a.append({"budget": bud, "rule": r, "scores": sc, "rho": rho, "ok": rho <= b5["BF5a"]["rho_max"]})
            gaps += sc[0] >= sc[-1] + b5["BF5b"]["min_gap"]
        rows_b.append({"budget": bud, "rules_with_gap": gaps, "ok": gaps >= b5["BF5b"]["need_rules"]})
    dump("BF5a", {"pass": all(r["ok"] for r in rows_a), "rows": rows_a,
                  "summary": "; ".join(f"{r['budget']} bits/tu {r['rule']}: scores {[round(x, 2) for x in r['scores']]}" + (f", ρ {r['rho']:.2f}" if r["rho"] is not None else ", holds") for r in rows_a)})
    dump("BF5b", {"pass": all(r["ok"] for r in rows_b), "rows": rows_b,
                  "summary": "; ".join(f"{r['budget']} bits/tu: frequent ≥ rare + 0.2 in {r['rules_with_gap']}/3 rules" for r in rows_b)})
    for g in ("BF1a", "BF1b", "BF2a", "BF5a", "BF5b"):
        d = json.load(open(os.path.join(gd, f"{g}.json"), encoding="utf-8")); print(g, "PASS" if d["pass"] else "FAIL", d["summary"][:600])


if __name__ == "__main__":
    P = verify_seal("S28", TH)
    if sys.argv[1] == "run":
        run(P, int(sys.argv[2]), int(sys.argv[3]))
    else:
        gates(P)
