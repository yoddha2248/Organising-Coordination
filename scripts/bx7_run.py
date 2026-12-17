"""BX.7 runner (sealed S21): Rule 9's centre as code coordinating discrete workers.
  python scripts/bx7_run.py run <L>   # -> results/studies/bridge/bx7/L<L>.json (resumes by cell)
  python scripts/bx7_run.py gates     # -> results/gates/BX10a.json, BX10b.json; results/studies/bridge/bx7/summary.json
"""
from __future__ import annotations

import itertools
import json
import os
import sys

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.dirname(__file__))
from seals import commit, verify_seal  # noqa: E402
from mct import discrete as d  # noqa: E402

OUT = os.path.join(ROOT, "results/studies/bridge/bx7")
TH = ["docs/studies/bridge/PREREG_BX7.md", "docs/studies/bridge/protocol_bx7.yaml"]


def save(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    json.dump(data, open(path + ".tmp", "w", encoding="utf-8"), indent=1, allow_nan=False)
    os.replace(path + ".tmp", path)


def run(P, L):
    path = os.path.join(OUT, f"L{L}.json")
    done = json.load(open(path, encoding="utf-8"))["cells"] if os.path.exists(path) else []
    have = {(c["step"], c["arm"]) for c in done}
    m = P["model"]; seeds = list(range(P["seeds"][0], P["seeds"][1] + 1)); S = len(seeds); Ks = P["K"]
    kw = dict(L=L, ready=round(L / 8), rounds=P["rounds"], window=tuple(P["window"]), p0=m["p0"], gamma=m["gamma"], lo=m["lo"], hi=m["hi"])
    arms = [("board", None)] + [(f"oc{oc}_l{lk}_ki{ki}_kp{kp}", dict(omega_c=oc, leak=lk, K_I=ki, K_P=kp))
                                for oc, lk, ki, kp in itertools.product(P["omega_c"], P["leak"], P["K_I"], P["K_P"])]
    for dp in P["steps"]:
        for name, c in arms:
            if (dp, name) in have:
                continue
            o = d.run(P["N"], Ks, seeds, centre=c, tempo_step=(P["step_round"], dp) if dp else None, **kw)
            sh = lambda k: o[k].reshape(S, len(Ks)).T            # (K, seed)
            pace = sh("attempts") * L
            cell = {"step": dp, "arm": name, "centre": c, "K": Ks, "team_pace": pace.round(6).tolist(), "r": sh("r").round(6).tolist(),
                    "success": (sh("handoff") / sh("attempts")).round(6).tolist()}
            if c is not None:
                cell.update({"centre_pace": sh("centre_pace").round(6).tolist(), "plv": sh("plv").round(6).tolist()})
            done.append(cell); save(path, {"seeds": seeds, "cells": done})
        print("L", L, "step", dp, flush=True)


def gates(P):
    base = {"commit": commit(), "protocol": "docs/studies/bridge/PREREG_BX7.md (S21)"}
    gd = os.path.join(ROOT, "results/gates"); os.makedirs(gd, exist_ok=True)
    cl = P["classify"]; a = P["BX10a"]; b = P["BX10b"]; rows = []
    for L in P["L"]:
        cells = json.load(open(os.path.join(OUT, f"L{L}.json"), encoding="utf-8"))["cells"]
        board = {c["step"]: c for c in cells if c["arm"] == "board"}
        w2 = 2 * np.pi / L
        for c in cells:
            if c["arm"] == "board":
                continue
            ce = c["centre"]; bd = board[c["step"]]
            for j, K in enumerate(c["K"]):
                Om = float(np.mean(bd["team_pace"][j])); R = float(np.mean(bd["r"][j]))
                G = (ce["K_I"] / ce["leak"] if ce["leak"] > 0 else np.inf) + ce["K_P"] / w2
                delta = abs(Om - ce["omega_c"])
                m = R * (K + G) / delta if delta > 0 else np.inf
                pred = Om - (K * (Om - ce["omega_c"]) / (K + G) if np.isfinite(G) else 0.0)
                tp = np.array(c["team_pace"][j]); cp = np.array(c["centre_pace"][j])
                rows.append({"L": L, "step": c["step"], "arm": c["arm"], **ce, "K": K, "Omega": Om, "R": R, "G": float(G) if np.isfinite(G) else None,
                             "delta": delta, "m": float(m) if np.isfinite(m) else None, "pred_pace": pred, "team_pace": float(tp.mean()),
                             "centre_pace": float(cp.mean()), "slip": float(np.abs(tp - cp).mean()), "r": float(np.mean(c["r"][j])),
                             "success": float(np.mean(c["success"][j])), "plv": float(np.mean(c["plv"][j]))})
    mm = lambda r: np.inf if r["m"] is None else r["m"]
    cls = [r for r in rows if r["delta"] >= cl["min_delta"] and (mm(r) < cl["impossible_below_m"] or mm(r) > cl["possible_above_m"])]
    for r in cls:
        r["class"] = "impossible" if mm(r) < cl["impossible_below_m"] else "possible"
        r["agree"] = bool(r["slip"] > a["slip_impossible_min"]) if r["class"] == "impossible" else bool(r["slip"] <= a["slip_possible_max"])
    frac = sum(r["agree"] for r in cls) / len(cls)
    n_imp = sum(r["class"] == "impossible" for r in cls); n_pos = len(cls) - n_imp
    dis = [r for r in cls if not r["agree"]]
    json.dump({"gate": "BX10a", "pass": bool(frac >= a["min_frac"]), "frac": frac, "n": len(cls), "n_impossible": n_imp, "n_possible": n_pos,
               "disagree": dis, **base,
               "summary": f"closed form agrees in {sum(r['agree'] for r in cls)} of {len(cls)} classified cells ({frac:.3f}); predicted impossible {n_imp} "
                          f"(agree {sum(r['agree'] for r in cls if r['class'] == 'impossible')}), possible {n_pos} (agree {sum(r['agree'] for r in cls if r['class'] == 'possible')})"},
              open(os.path.join(gd, "BX10a.json"), "w", encoding="utf-8"), indent=1, allow_nan=False)
    pos = [r for r in rows if r["delta"] >= cl["min_delta"] and mm(r) > cl["possible_above_m"]]
    err = [abs(r["team_pace"] - r["pred_pace"]) for r in pos]
    lk0 = [abs(r["team_pace"] - r["Omega"]) for r in rows if r["leak"] == 0]
    ok_b = max(err) <= b["pace_tol"] and max(lk0) <= b["leak0_tol"]
    json.dump({"gate": "BX10b", "pass": bool(ok_b), "n_possible": len(pos), "max_pace_err": max(err), "mean_pace_err": float(np.mean(err)),
               "max_leak0_pace_dev": max(lk0), **base,
               "summary": f"m > 2: |pace − Ω*| max {max(err):.4f}, mean {np.mean(err):.4f} over {len(pos)} cells (tol {b['pace_tol']}); "
                          f"leak 0: max |pace − Ω| {max(lk0):.4f} over {len(lk0)} cells (tol {b['leak0_tol']})"},
              open(os.path.join(gd, "BX10b.json"), "w", encoding="utf-8"), indent=1, allow_nan=False)
    save(os.path.join(OUT, "summary.json"), {"rows": [{k: (v if not isinstance(v, float) or np.isfinite(v) else None) for k, v in r.items()} for r in rows]})
    for g in ("BX10a", "BX10b"):
        d_ = json.load(open(os.path.join(gd, f"{g}.json"), encoding="utf-8"))
        print(g, "PASS" if d_["pass"] else "FAIL", d_["summary"])


if __name__ == "__main__":
    P = verify_seal("S21", TH)
    if sys.argv[1] == "run":
        run(P, int(sys.argv[2]))
    else:
        gates(P)
