"""BX.2 runner (sealed S26): DM2, the two-place centre and the return to structure.
  python scripts/bx2_run.py run <part> <nparts>   # -> results/studies/bridge/bx2/cells_<part>.json (resumes by cell)
  python scripts/bx2_run.py gates                 # -> results/gates/BX4.json, BX5.json; summary.json
"""
from __future__ import annotations

import glob
import json
import os
import sys

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.dirname(__file__))
from seals import commit, verify_seal  # noqa: E402

OUT = os.path.join(ROOT, "results/studies/bridge/bx2")
TH = ["docs/studies/bridge/PREREG_BX2.md", "docs/studies/bridge/protocol_bx2.yaml"]


def save(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    json.dump(data, open(path + ".tmp", "w", encoding="utf-8"), indent=1, default=float)
    os.replace(path + ".tmp", path)


def run(P, part, nparts):
    import bx2_lib as L
    path = os.path.join(OUT, f"cells_{part}.json")
    done = json.load(open(path, encoding="utf-8"))["cells"] if os.path.exists(path) else []
    have = {(c["arm"], c["kind"], c["b"], c["D"]) for c in done}
    seeds = list(range(P["seeds"][0], P["seeds"][1] + 1)); m4 = P["m4_report"]
    jobs = [(a, "swing", b, D) for b in P["b"] for D in P["D"] for a in P["arms"]]
    jobs += [(a, "frozen", 0.0, m4["D"]) for a in P["arms"]]
    for i, (a, kind, b, D) in enumerate(jobs):
        if i % nparts != part or (a, kind, b, D) in have:
            continue
        c = L.cell(a, b, D, P["N"], seeds, tau=P["tau"] if kind == "swing" else 0.0, run_tu=P["run_tu"], kick_at=P["kick_at"],
                   struct_window=tuple(P["structure_window"]), kind=kind, s=m4["s"] if kind == "frozen" else 0.0)
        done.append(c); save(path, {"cells": done})
        print(a, kind, b, D, "balance", np.round(c["balance"], 2).tolist(), "locked", round(float(np.mean(c["locked"])), 3), flush=True)


def gates(P):
    from scipy.stats import spearmanr
    cs = []
    for f in sorted(glob.glob(os.path.join(OUT, "cells_*.json"))):
        cs += json.load(open(f, encoding="utf-8"))["cells"]
    sw = {(c["arm"], c["b"], c["D"]): c for c in cs if c["kind"] == "swing"}
    imb = lambda c: abs(float(np.mean(c["balance"])) - 0.5)
    two = [a for a in P["arms"] if a != "centroid"]
    import bx2_lib as L
    base = {"commit": commit(), "protocol": "docs/studies/bridge/PREREG_BX2.md (S26)"}; gd = os.path.join(ROOT, "results/gates")
    g = P["BX4a"]; per = []
    for b in P["b"]:
        for D in P["D"]:
            pts = [(L.rho(a), imb(sw[(a, b, D)])) for a in two]
            per.append({"b": b, "D": D, "rho": float(spearmanr([x for x, _ in pts], [y for _, y in pts])[0])})
    pool = [(L.rho(a), imb(sw[(a, b, D)])) for a in two for b in P["b"] for D in P["D"]]
    rho_pool = float(spearmanr([x for x, _ in pool], [y for _, y in pool])[0])
    coll = []
    for x, y in g["collapse_pairs"]:
        d = float(np.mean([imb(sw[(x, b, D)]) - imb(sw[(y, b, D)]) for b in P["b"] for D in P["D"]]))
        coll.append({"pair": [x, y], "rho": L.rho(x), "mean_diff": d, "ok": abs(d) <= g["collapse_tol"]})
    ok_a = rho_pool >= g["rho_min_spearman"] and all(c["ok"] for c in coll)
    json.dump({"gate": "BX4a", "pass": bool(ok_a), "rho_pooled": rho_pool, "per_cell": per, "collapse": coll, **base,
               "summary": f"imbalance ranks with the drag ratio: Spearman {rho_pool:.2f} pooled (bar {g['rho_min_spearman']}), per cell {min(p['rho'] for p in per):.2f}–{max(p['rho'] for p in per):.2f}; collapse at equal drag: " +
                          ", ".join(f"{c['pair'][0]} vs {c['pair'][1]} (ρ {c['rho']}): Δ {c['mean_diff']:+.3f}" for c in coll)},
              open(os.path.join(gd, "BX4a.json"), "w", encoding="utf-8"), indent=1)
    g = P["BX4b"]; rows = []
    for a in g["arms"]:
        for b in P["b"]:
            for D in P["D"]:
                c = sw[(a, b, D)]; bal = float(np.mean(c["balance"])); lk = float(np.mean(c["locked"]))
                rows.append({"arm": a, "b": b, "D": D, "balance": bal, "locked": lk, "ok": abs(bal - 0.5) <= g["tol"] and lk >= g["locked_min"]})
    dm1 = [imb(sw[("two_part", b, D)]) for b in P["b"] for D in P["D"]]
    json.dump({"gate": "BX4b", "pass": bool(all(r["ok"] for r in rows)), "rows": rows, "dm1_two_part_imbalance": [min(dm1), max(dm1)], **base,
               "summary": f"low-drag centres ({', '.join(g['arms'])}): {sum(r['ok'] for r in rows)} of {len(rows)} cells balanced within 0.5 ± {g['tol']} and locked ≥ {g['locked_min']} "
                          f"(balance {min(r['balance'] for r in rows):.2f}–{max(r['balance'] for r in rows):.2f}); DM1's two-part centre imbalance {min(dm1):.2f}–{max(dm1):.2f}"},
              open(os.path.join(gd, "BX4b.json"), "w", encoding="utf-8"), indent=1)
    g5 = P["BX5"]; swc = [c for c in cs if c["kind"] == "swing"]
    rts = [x for c in swc for x in c["return_time"]]
    ok_rt = [x is not None and x <= g5["within_tu"] for x in rts]
    by_arm = {a: float(np.mean([x is not None and x <= g5["within_tu"] for c in swc if c["arm"] == a for x in c["return_time"]])) for a in P["arms"]}
    frac = float(np.mean(ok_rt))
    json.dump({"gate": "BX5", "pass": bool(frac >= g5["min_frac"]), "frac": frac, "n": len(rts), "by_arm": by_arm, **base,
               "summary": f"returned to a two-place structure within {g5['within_tu']} tu in {sum(ok_rt)} of {len(rts)} seeds ({frac:.3f}; bar {g5['min_frac']}); by arm: " +
                          ", ".join(f"{a} {v:.2f}" for a, v in by_arm.items())},
              open(os.path.join(gd, "BX5.json"), "w", encoding="utf-8"), indent=1)
    m4 = {c["arm"]: float(np.mean(c["locked"])) for c in cs if c["kind"] == "frozen"}
    save(os.path.join(OUT, "summary.json"), {"m4_frozen_s1.2_locked": m4, "cells": [
        {"arm": c["arm"], "rho": c["rho"], "b": c["b"], "D": c["D"], "balance": float(np.mean(c["balance"])), "imbalance": imb(c),
         "locked": float(np.mean(c["locked"])), "r": float(np.mean(c["r"])), "preferred": float(np.nanmean(c["preferred"])),
         "returned": float(np.mean([x is not None and x <= g5["within_tu"] for x in c["return_time"]]))} for c in swc]})
    for gg in ("BX4a", "BX4b", "BX5"):
        print(gg, json.load(open(os.path.join(gd, f"{gg}.json"), encoding="utf-8"))["summary"][:800])


if __name__ == "__main__":
    P = verify_seal("S26", TH)
    if sys.argv[1] == "run":
        run(P, int(sys.argv[2]), int(sys.argv[3]))
    else:
        gates(P)
