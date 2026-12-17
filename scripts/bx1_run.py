"""BX.1 runner (sealed S25): CE3 and DM1 under changes of scale and shape.
  python scripts/bx1_run.py run <part> <nparts>   # -> results/studies/bridge/bx1/cells_<part>.json (resumes by cell)
  python scripts/bx1_run.py gates                 # -> results/gates/BX1.json, BX2.json, BX3.json; summary.json
"""
from __future__ import annotations

import glob
import json
import os
import sys
import time

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.dirname(__file__))
from seals import commit, verify_seal  # noqa: E402

OUT = os.path.join(ROOT, "results/studies/bridge/bx1")
TH = ["docs/studies/bridge/PREREG_BX1.md", "docs/studies/bridge/protocol_bx1.yaml"]


def save(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    json.dump(data, open(path + ".tmp", "w", encoding="utf-8"), indent=1, default=float)
    os.replace(path + ".tmp", path)


def jobs(P):
    import bx1_lib as L
    out = [("ce3", cond, c) for cond in P["ce3_conditions"] for c in L.ce3_cells()]
    out += [("dm1", cond, c) for cond in P["dm1_conditions"] for c in L.dm1_cells()]
    # big cells first, spread over parts
    return sorted(out, key=lambda j: -(L.CE3_CONDITIONS.get(j[1], {}).get("n", 128) if j[0] == "ce3" else L.DM1_CONDITIONS[j[1]].get("N", 256)))


def key(j):
    return json.dumps([j[0], j[1], list(j[2])])


def run(P, part, nparts):
    import bx1_lib as L
    path = os.path.join(OUT, f"cells_{part}.json")
    done = json.load(open(path, encoding="utf-8"))["cells"] if os.path.exists(path) else []
    have = {c["key"] for c in done}
    seeds = list(range(P["seeds"][0], P["seeds"][1] + 1))
    for i, j in enumerate(jobs(P)):
        if i % nparts != part or key(j) in have:
            continue
        t0 = time.time()
        c = L.ce3_cell(j[1], *j[2], seeds) if j[0] == "ce3" else L.dm1_cell(j[1], *j[2], seeds)
        done.append({"key": key(j), "study": j[0], **c, "wall_s": round(time.time() - t0, 1)})
        save(path, {"cells": done})
        print(j, "locked", sum(c["locked"]) if j[0] == "ce3" else round(sum(c["locked"]) / len(seeds), 3), round(time.time() - t0), "s", flush=True)


def gates(P):
    import bx1_lib as L
    cs = []
    for f in sorted(glob.glob(os.path.join(OUT, "cells_*.json"))):
        cs += json.load(open(f, encoding="utf-8"))["cells"]
    ns = P["seeds"][1] - P["seeds"][0] + 1
    base = {"commit": commit(), "protocol": "docs/studies/bridge/PREREG_BX1.md (S25)"}
    ce3 = {}
    for cond in P["ce3_conditions"]:
        get = {(c["mode"], c["kappa"], c["roles"], c["shock"]): c for c in cs if c["study"] == "ce3" and c["cond"] == cond}
        ce3[cond] = L.ce3_gates(get, ns)
    dm1 = {}
    for cond in P["dm1_conditions"]:
        get = {(c["kind"], c["centre"], c["s"], c["b"], c["tau"], c["D"]): c for c in cs if c["study"] == "dm1" and c["cond"] == cond}
        dm1[cond] = L.dm1_gates(get)
    gd = os.path.join(ROOT, "results/gates")

    def dump(name, ok, rows, summary):
        json.dump({"gate": name, "pass": bool(ok), "by_condition": rows, **base, "summary": summary},
                  open(os.path.join(gd, f"{name}.json"), "w", encoding="utf-8"), indent=1, default=float)
        print(name, "PASS" if ok else "FAIL", summary[:900])
    b1 = {c: {"Z1": v["Z1"]["pass"], "Z3": v["Z3"]["pass"], "Z1_rows": v["Z1"]["rows"], "Z3": v["Z3"]} for c, v in ce3.items()}
    dump("BX1", all(v["Z1"]["pass"] and v["Z3"]["pass"] for v in ce3.values()), b1,
         "; ".join(f"{c}: Z1 {'pass' if v['Z1']['pass'] else 'FAIL'}, Z3 {'pass' if v['Z3']['pass'] else 'FAIL'}" for c, v in ce3.items()))
    dump("BX2", all(v["Z4"]["pass"] for v in ce3.values()), {c: v["Z4"] for c, v in ce3.items()},
         "; ".join(f"{c}: Z4 {'pass' if v['Z4']['pass'] else 'FAIL'}" for c, v in ce3.items()))
    dump("BX3", all(v["M1"]["pass"] and v["M4"]["pass"] for v in dm1.values()), dm1,
         "; ".join(f"{c}: M1 {'pass' if v['M1']['pass'] else 'FAIL'}, M4 {'pass' if v['M4']['pass'] else 'FAIL'}" for c, v in dm1.items()))
    save(os.path.join(OUT, "summary.json"), {"ce3": ce3, "dm1": dm1})


if __name__ == "__main__":
    P = verify_seal("S25", TH)
    if sys.argv[1] == "run":
        run(P, int(sys.argv[2]), int(sys.argv[3]))
    else:
        gates(P)
