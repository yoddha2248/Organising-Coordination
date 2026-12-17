"""DM1 runner (sealed S18): the dynamic mosaic, frozen vs swinging difference.
  python scripts/dm1_run.py run <part> <nparts>   # -> results/studies/mosaic/dm1/cells_<part>.json
  python scripts/dm1_run.py gates                 # -> results/gates/V.json, M1, M2, M4, M5; results/studies/mosaic/dm1/summary.json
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
from mct import mosaic as mo  # noqa: E402

OUT = os.path.join(ROOT, "results/studies/mosaic/dm1")
TH = ["docs/studies/mosaic/PREREG_DM1.md", "docs/studies/mosaic/protocol_dm1.yaml"]


def save(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    json.dump(data, open(path + ".tmp", "w", encoding="utf-8"), indent=1, allow_nan=False)
    os.replace(path + ".tmp", path)


def check_keys(P):
    def walk(d, path=""):
        if isinstance(d, dict):
            for k, v in d.items():
                if not isinstance(k, str):
                    sys.exit(f"protocol key {k!r} at {path} did not load as a string")
                walk(v, path + "/" + k)
    walk(P)


def seeds(P):
    return list(range(P["seeds"][0], P["seeds"][1] + 1))


def cell_list(P):
    cells = []
    for N in P["N"][::-1]:
        for centre in P["centres"]:
            for D in P["frozen"]["D"]:
                for s in P["frozen"]["s"]:
                    cells.append(("frozen", centre, N, s, 0.0, 0.0, D))
            for D in P["swing"]["D"]:
                for b in P["swing"]["b"]:
                    for tau in P["swing"]["tau"]:
                        cells.append(("swing", centre, N, 0.0, b, tau, D))
    return cells


def fin(x):
    return [None if not np.isfinite(v) else float(v) for v in x]


def run_cell(P, kind, centre, N, s, b, tau, D):
    sb, tp, rc = P["substrate"], P["two_part"], P["recovery"]
    o = mo.run(kind, N, seeds(P), K=sb["K"], s=s, b=b, tau=tau, D=D, tempo=sb["tempo"], centre=centre, dt=sb["dt"],
               run_tu=sb["run_tu"], record_every=sb["record_every"], kick_at=sb["kick_at"], kick=sb["kick"],
               M=tp["M"], beta_c=tp["beta_c"], gamma=tp["gamma"], eta=tp["eta"], k_i=tp["k_i"], obs_tu=tp["obs_tu"])
    st = mo.structure(o, tuple(sb["structure_window"]), N)
    rec = mo.recovery(o, sb["kick_at"], smooth_tu=rc["smooth_tu"], frac=rc["frac"], hold_tu=rc["hold_tu"], pre=tuple(rc["pre_window"]))
    return {"kind": kind, "centre": centre, "N": N, "s": s, "b": b, "tau": tau, "D": D,
            "r": fin(st["r"]), "rms": fin(st["rms"]), "locked": fin(st["locked"]), "crossings": fin(st["crossings"]),
            "preferred": fin(st["preferred"]), "recovery": fin(rec)}


def run(P, part, nparts):
    path = os.path.join(OUT, f"cells_{part}.json")
    done = json.load(open(path, encoding="utf-8"))["cells"] if os.path.exists(path) else []
    have = {(c["kind"], c["centre"], c["N"], c["s"], c["b"], c["tau"], c["D"]) for c in done}
    for i, key in enumerate(cell_list(P)):
        if i % nparts != part or key in have:
            continue
        t0 = time.time(); c = run_cell(P, *key); c["wall_s"] = round(time.time() - t0, 1)
        done.append(c); save(path, {"cells": done})
        print(key, "r %.3f rms %.2f locked %.2f cross %.1f" % (np.mean(c["r"]), np.mean(c["rms"]), np.mean(c["locked"]), np.mean(c["crossings"])), c["wall_s"], flush=True)


def gates(P):
    cs = []
    for f in sorted(glob.glob(os.path.join(OUT, "cells_*.json"))):
        cs += json.load(open(f, encoding="utf-8"))["cells"]
    get = {(c["kind"], c["centre"], c["N"], c["s"], c["b"], c["tau"], c["D"]): c for c in cs}
    B = P["bootstrap"]["draws"]; rng = np.random.default_rng(0); LMIN = P["structured"]["locked_min"]
    base = {"commit": commit(), "protocol": "docs/studies/mosaic/PREREG_DM1.md (S18)"}
    gd = os.path.join(ROOT, "results/gates")
    mean = lambda c, k: float(np.mean([v for v in c[k] if v is not None])) if any(v is not None for v in c[k]) else float("nan")

    def ci(x):
        x = np.asarray([v for v in x if v is not None], float); n = len(x)
        bs = [x[rng.integers(0, n, n)].mean() for _ in range(B)]
        return float(x.mean()), [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]

    def dump(name, ok, summary, **kw):
        json.dump({"gate": name, "pass": bool(ok), **kw, **base, "summary": summary}, open(os.path.join(gd, f"{name}.json"), "w", encoding="utf-8"), indent=1, allow_nan=False)

    structured = [c for c in cs if mean(c, "locked") >= LMIN]
    # V
    vals = [v for c in structured for v in c["recovery"]]
    frac = sum(v is not None for v in vals) / len(vals) if vals else 0.0
    dump("V", frac >= P["V"]["min_resolved"], f"recovery resolved in {frac:.3f} of {len(vals)} seeds over {len(structured)} structured cells",
         resolved_frac=frac, cells=len(structured))
    # M1
    rows = []
    for N in P["N"]:
        for D in P["swing"]["D"]:
            fz = [mean(c, "rms") for c in cs if c["kind"] == "frozen" and c["centre"] == "centroid" and c["N"] == N and c["D"] == D and mean(c, "locked") >= LMIN]
            sw = [mean(c, "rms") for c in cs if c["kind"] == "swing" and c["centre"] == "centroid" and c["N"] == N and c["D"] == D and c["tau"] > 0 and mean(c, "locked") >= LMIN]
            hf = max(fz) if fz else 0.0; hs = max(sw) if sw else 0.0
            rows.append({"N": N, "D": D, "frozen_held": hf, "swing_held": hs, "ok": hs > hf})
    dump("M1", all(r_["ok"] for r_ in rows), "; ".join(f"N {r_['N']} D {r_['D']}: swinging holds {r_['swing_held']:.2f} rad, frozen {r_['frozen_held']:.2f}" for r_ in rows), rows=rows)
    # M2
    cand = []
    for c in cs:
        if c["kind"] == "swing" and c["centre"] == "centroid" and c["tau"] > 0:
            m, cint = ci(c["preferred"]); x = mean(c, "crossings")
            ctrl = get[("swing", "centroid", c["N"], 0.0, c["b"], 0.0, c["D"])]
            mc, cc = ci(ctrl["preferred"])
            cand.append({"N": c["N"], "b": c["b"], "D": c["D"], "crossings": x, "preferred": m, "ci": cint, "control": mc, "control_ci": cc,
                         "ok": x >= P["M2"]["min_crossings"] and m >= P["M2"]["min_preferred"] and cint[0] > 0.5 and cc[0] <= 0.5 <= cc[1]})
    good = [c_ for c_ in cand if c_["ok"]]
    dump("M2", bool(good), f"{len(good)} of {len(cand)} cells pass; " + "; ".join(f"N {c_['N']} b {c_['b']} D {c_['D']}: {c_['crossings']:.1f} crossings, preferred {c_['preferred']:.2f} [{c_['ci'][0]:.2f}, {c_['ci'][1]:.2f}], control {c_['control']:.2f} [{c_['control_ci'][0]:.2f}, {c_['control_ci'][1]:.2f}]" for c_ in cand if c_["crossings"] >= 1)[:1500], cells=cand)
    # M4
    m4 = P["M4"]; rows4 = []
    for N in P["N"]:
        for D in m4["D"]:
            tp = mean(get[("frozen", "two_part", N, m4["s"], 0.0, 0.0, D)], "locked"); ce = mean(get[("frozen", "centroid", N, m4["s"], 0.0, 0.0, D)], "locked")
            rows4.append({"N": N, "D": D, "two_part_locked": tp, "centroid_locked": ce, "ok": tp >= m4["two_part_locked_min"] and ce <= m4["centroid_locked_max"]})
    dump("M4", all(r_["ok"] for r_ in rows4), "; ".join(f"N {r_['N']} D {r_['D']}: two-part {r_['two_part_locked']:.2f}, centroid {r_['centroid_locked']:.2f}" for r_ in rows4), rows=rows4)
    # M5
    rows5 = []
    for c in cs:
        if c["kind"] == "swing" and c["centre"] == "centroid" and c["tau"] > 0:
            r_ = mean(c, "r"); rows5.append({"N": c["N"], "b": c["b"], "D": c["D"], "r": r_, "pred": 1 / c["b"], "ok": abs(r_ - 1 / c["b"]) <= P["M5"]["tol"]})
    worst = max(rows5, key=lambda x: abs(x["r"] - x["pred"]))
    dump("M5", all(x["ok"] for x in rows5), f"{sum(x['ok'] for x in rows5)} of {len(rows5)} cells within 0.06 of 1/b; worst N {worst['N']} b {worst['b']} D {worst['D']}: r {worst['r']:.3f} vs {worst['pred']:.3f}", rows=rows5)
    summ = [{"kind": c["kind"], "centre": c["centre"], "N": c["N"], "s": c["s"], "b": c["b"], "tau": c["tau"], "D": c["D"],
             "label": (f"frozen s{c['s']:g}" if c["kind"] == "frozen" else f"swing b{c['b']:g}" + (" ctrl" if c["tau"] == 0 else "")),
             "r": mean(c, "r"), "rms": mean(c, "rms"), "locked": mean(c, "locked"), "crossings": mean(c, "crossings"),
             "preferred": None if np.isnan(mean(c, "preferred")) else mean(c, "preferred"),
             "recovery_median": (float(np.median([v for v in c["recovery"] if v is not None])) if any(v is not None for v in c["recovery"]) else None),
             "recovery_resolved": sum(v is not None for v in c["recovery"])} for c in cs]
    save(os.path.join(OUT, "summary.json"), {"cells": summ})
    for g in ("V", "M1", "M2", "M4", "M5"):
        d_ = json.load(open(os.path.join(gd, f"{g}.json"), encoding="utf-8"))
        print(g, "PASS" if d_["pass"] else "FAIL", d_["summary"][:600])


if __name__ == "__main__":
    P = verify_seal("S18", TH)
    check_keys(P)
    if sys.argv[1] == "run":
        run(P, int(sys.argv[2]), int(sys.argv[3]))
    else:
        gates(P)
