"""BX.5a runner (sealed S22): scale-robust Tier A½ coordination predictions at Tier B's team sizes.
  python scripts/bx5_run.py run      # -> results/studies/bridge/bx5/cells.json (resumes by cell)
  python scripts/bx5_run.py table    # -> results/studies/bridge/bx5/predictions.json (the table to seal as S23)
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

OUT = os.path.join(ROOT, "results/studies/bridge/bx5")
TH = ["docs/studies/bridge/PREREG_BX5.md", "docs/studies/bridge/protocol_bx5.yaml"]


def save(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    json.dump(data, open(path + ".tmp", "w", encoding="utf-8"), indent=1, allow_nan=False)
    os.replace(path + ".tmp", path)


def full(P, c):
    return {**P["base"], **c}


def label(cc):
    return f"L{cc['L']} b{cc['b']} {cc['semantics']} {cc['topology']} centre:{cc['centre']} step{cc['step']}"


def run(P):
    path = os.path.join(OUT, "cells.json")
    done = json.load(open(path, encoding="utf-8"))["cells"] if os.path.exists(path) else []
    have = {(c["N"], c["label"]) for c in done}
    m = P["model"]; seeds = list(range(P["seeds"][0], P["seeds"][1] + 1)); S = len(seeds); KS = P["K_scales"]
    for fam, spec in P["families"].items():
        for N in P["N"]:
            for c in spec["cells"]:
                cc = full(P, c); lab = label(cc)
                if (N, lab) in have:
                    continue
                o = d.run(N, KS, seeds, L=cc["L"], ready=round(cc["L"] / 8), b=cc["b"], topology=cc["topology"], semantics=cc["semantics"],
                          centre=P["centres"].get(cc["centre"]) if cc["centre"] != "none" else None,
                          tempo_step=(P["step_round"], cc["step"]) if cc["step"] else None, rounds=P["rounds"], window=tuple(P["window"]),
                          p0=m["p0"], gamma=m["gamma"], lo=m["lo"], hi=m["hi"])
                sh = lambda a: a.reshape(S, len(KS)).T.round(6).tolist()          # (K, seed)
                done.append({"family": fam, "N": N, "label": lab, "cell": cc, "success": sh(o["handoff"] / o["attempts"]),
                             "throughput": sh(o["handoff"] * cc["L"]), "r_loc": sh(o["r_loc"])})
                have.add((N, lab)); save(path, {"seeds": seeds, "K_scales": KS, "cells": done})
            print(fam, "N", N, flush=True)


def naive(ca, cb):
    """Channel-only ranking: higher refresh b better; equal b gives no prediction."""
    return 0 if ca["b"] == cb["b"] else (1 if ca["b"] > cb["b"] else -1)


def table(P):
    cells = json.load(open(os.path.join(OUT, "cells.json"), encoding="utf-8"))["cells"]
    get = {(c["N"], c["label"]): c for c in cells}
    rows = []
    for fam, spec in P["families"].items():
        labs = [label(full(P, c)) for c in spec["cells"]]
        for N in P["N"]:
            for a, b in itertools.combinations(labs, 2):
                A, B = get[(N, a)], get[(N, b)]
                nv = naive(A["cell"], B["cell"])
                for meas in P["measures"]:
                    diff = np.array(A[meas]) - np.array(B[meas])                    # (K, seed), paired by seed
                    mean = diff.mean(1); se = diff.std(1, ddof=1) / np.sqrt(diff.shape[1])
                    sig = np.sign(mean) * (np.abs(mean) > 2 * se)
                    robust = bool(np.all(sig == sig[0]) and sig[0] != 0)
                    direction = int(sig[0]) if robust else 0
                    rows.append({"family": fam, "sealable": spec["sealable"], "N": N, "a": a, "b": b, "measure": meas,
                                 "diff_by_K": [round(float(x), 4) for x in mean], "se_by_K": [round(float(x), 4) for x in se],
                                 "mid_scale_diff": round(float(mean[len(mean) // 2]), 4),
                                 "prediction": ("a > b" if direction > 0 else "a < b") if robust else "no prediction (scale-dependent)",
                                 "direction": direction, "sealed": bool(robust and spec["sealable"]),
                                 "naive": nv, "g6n_informative": bool(robust and spec["sealable"] and (nv == 0 or nv != direction))})
    sealed = [r for r in rows if r["sealed"]]
    summ = {fam: {"pairs": sum(r["family"] == fam for r in rows), "sealed": sum(r["family"] == fam and r["sealed"] for r in rows),
                  "g6n_informative": sum(r["family"] == fam and r["g6n_informative"] for r in rows)} for fam in P["families"]}
    save(os.path.join(OUT, "predictions.json"), {"protocol": "docs/studies/bridge/PREREG_BX5.md (S22)", "commit": commit(),
                                                 "n_sealed": len(sealed), "n_g6n_informative": sum(r["g6n_informative"] for r in rows),
                                                 "by_family": summ, "rows": rows})
    print(json.dumps(summ), "sealed", len(sealed))


if __name__ == "__main__":
    P = verify_seal("S22", TH)
    run(P) if sys.argv[1] == "run" else table(P)
