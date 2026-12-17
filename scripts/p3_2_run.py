"""P3.2 runner (sealed S14).
  python scripts/p3_2_run.py run <part> <nparts>   # -> results/p3_2/cells_<part>.json
  python scripts/p3_2_run.py gates                 # -> results/gates/G4c.json, G4r.json, G4o.json, G4w.json; results/p3_2/summary.json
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
from mct import coordination as co  # noqa: E402

OUT = os.path.join(ROOT, "results/p3_2")
TH = ["docs/prereg/PREREG_P3_2.md", "docs/prereg/protocol_p3_2.yaml"]


def save(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    json.dump(data, open(path + ".tmp", "w", encoding="utf-8"), indent=1, allow_nan=False)
    os.replace(path + ".tmp", path)


def seeds(P):
    return list(range(P["seeds"][0], P["seeds"][1] + 1))


def cell_list(P):
    out = []
    for N in P["N"][::-1]:
        for d in P["tempo"]["delta"]:
            out += [("T0", N, d, None), ("all_to_all", N, d, None)]
            out += [(r, N, d, lam) for lam in P["lambda"] for r in ("T1", "T2", "T3a", "T3b")]
    return out


def run_cell(P, route, N, delta, lam):
    sb = P["substrate"]; c = P["coordinator"]; sd = seeds(P)
    o = co.run(route, N, sb["K"], lam or 0.0, sb["sigma"], P["tempo"]["mean"], delta, sd, m=sb["m"], beta=sb["beta"],
               dt=sb["dt"], run_tu=sb["run_tu"], window=tuple(sb["window"]), record_tu=sb["record_tu"], eta=c["eta"],
               k_i=c["k_i"], obs_tu=c["obs_tu"], d_out=sb["d_out"])
    ms = [co.measures(o["Z"][:, i], N, sb["record_tu"], P["locked"]["freq_tol"], P["locked"]["plv_min"]) for i in range(len(sd))]
    return {"route": route, "N": N, "delta": delta, "lam": lam,
            "links": [int(x) for x in co.links(route, N, sb["K"], lam or 0.0, sb["m"], sd, sb["d_out"])],
            "omega_a": [float(x) for x in o["omega_a"]] if o["omega_a"] is not None else None,
            **{k: [m_[k] for m_ in ms] for k in ("y", "yc", "oci", "freq_spread", "min_plv", "locked", "offsets")}}


def run(P, part, nparts):
    path = os.path.join(OUT, f"cells_{part}.json")
    done = json.load(open(path, encoding="utf-8"))["cells"] if os.path.exists(path) else []
    have = {(c["route"], c["N"], c["delta"], c["lam"]) for c in done}
    for i, key in enumerate(cell_list(P)):
        if i % nparts != part or key in have:
            continue
        t0 = time.time(); c = run_cell(P, *key); c["wall_s"] = round(time.time() - t0, 1)
        done.append(c); save(path, {"cells": done})
        print(key, "locked", sum(c["locked"]), "y %.1f yc %.1f oci %.2f" % (np.mean(c["y"]), np.mean(c["yc"]), np.mean(c["oci"])), c["wall_s"], flush=True)


def load():
    cs = []
    for f in sorted(glob.glob(os.path.join(OUT, "cells_*.json"))):
        cs += json.load(open(f, encoding="utf-8"))["cells"]
    return {(c["route"], c["N"], c["delta"], c["lam"]): c for c in cs}


def gates(P):
    get = load(); B = P["bootstrap"]["draws"]; rng = np.random.default_rng(0); sd = seeds(P); ns = len(sd)
    Ns = np.array(P["N"], float); lams = P["lambda"]; deltas = P["tempo"]["delta"]; nmin = P["locked"]["min_seeds"]
    base = {"commit": commit(), "protocol": "docs/prereg/PREREG_P3_2.md (S14)"}

    def ci_mean(x, level=0.95):
        x = np.asarray(x, float); bs = [x[rng.integers(0, ns, ns)].mean() for _ in range(B)]
        q = (1 - level) / 2 * 100
        return float(x.mean()), [float(np.percentile(bs, q)), float(np.percentile(bs, 100 - q))]

    def locks(route, d, lam, N=256):
        return int(sum(get[(route, N, d, lam)]["locked"]))

    # table (reported)
    table = []
    for d in deltas:
        for route, lam in [("T0", None), ("all_to_all", None)] + [(r, l) for l in lams for r in ("T1", "T2", "T3a", "T3b")]:
            row = {"route": route, "delta": d, "lam": lam}
            for key in ("y", "yc"):
                ym = [float(np.mean(get[(route, int(N), d, lam)][key])) for N in Ns]
                row[key + "_by_N"] = ym
                row["alpha_" + key] = float(np.polyfit(np.log(Ns), np.log(ym), 1)[0])
            c = get[(route, 256, d, lam)]
            row.update({"locked_256": int(sum(c["locked"])), "oci_256": float(np.mean(c["oci"])),
                        "locked_by_N": [int(sum(get[(route, int(N), d, lam)]["locked"])) for N in Ns],
                        "omega_a_256": float(np.mean(c["omega_a"])) if c["omega_a"] else None})
            for cost in P["costs"]:
                row[f"net_{cost}_256"] = float(np.mean(np.array(c["y"]) - cost * np.array(c["links"]) / 256))
                row[f"netc_{cost}_256"] = float(np.mean(np.array(c["yc"]) - cost * np.array(c["links"]) / 256))
            table.append(row)
    save(os.path.join(OUT, "summary.json"), {"table": table})

    # G4c
    g = P["G4c"]; rows = []
    for d in deltas:
        for lam in [l for l in lams if l <= g["lambda_max"]]:
            c = get[("T3b", 256, d, lam)]; m, ci = ci_mean(c["oci"])
            ok = locks("T3b", d, lam) >= nmin and m >= g["oci_min"] and ci[0] > g["oci_ci_lower_gt"]
            rows.append({"delta": d, "lam": lam, "locked": locks("T3b", d, lam), "oci": m, "ci": ci, "pass": bool(ok)})
    ok_c = any(r["pass"] for r in rows)
    json.dump({"gate": "G4c", "pass": ok_c, "rows": rows, **base,
               "summary": f"{sum(r['pass'] for r in rows)} coordinator cells lock firms at distinct offsets; " +
               ", ".join(f"Δ {r['delta']} λ {r['lam']}: OCI {r['oci']:.2f} [{r['ci'][0]:.2f}, {r['ci'][1]:.2f}], locked {r['locked']}" for r in rows if r["pass"])[:900]},
              open(os.path.join(ROOT, "results/gates/G4c.json"), "w", encoding="utf-8"), indent=1, allow_nan=False)
    # G4r
    rr = [{"delta": d, "lam": l, "T3b": locks("T3b", d, l), "T3a": locks("T3a", d, l)} for d in deltas for l in lams if locks("T3b", d, l) >= nmin]
    ok_r = bool(rr) and all(r["T3a"] <= P["G4r"]["t3a_max_locked"] for r in rr)
    json.dump({"gate": "G4r", "pass": ok_r, "rows": rr, **base,
               "summary": f"{len(rr)} cells where the rhythm-tracking coordinator locks; phase-only locked at most {max([r['T3a'] for r in rr], default=None)} of 10 there"},
              open(os.path.join(ROOT, "results/gates/G4r.json"), "w", encoding="utf-8"), indent=1, allow_nan=False)
    # G4o
    ro = []
    for d in deltas:
        for l in lams:
            if locks("T3b", d, l) >= nmin and locks("T1", d, l) >= nmin:
                diff = np.array(get[("T3b", 256, d, l)]["oci"]) - np.array(get[("T1", 256, d, l)]["oci"])
                m, ci = ci_mean(diff)
                ro.append({"delta": d, "lam": l, "oci_diff": m, "ci": ci})
    pos = sum(r["ci"][0] > 0 for r in ro); neg = sum(r["ci"][1] < 0 for r in ro)
    ok_o = bool(ro) and pos >= P["G4o"]["frac_cells_ci_positive"] * len(ro) and neg == 0
    json.dump({"gate": "G4o", "pass": ok_o, "rows": ro, "cells_positive": pos, "cells_negative": neg, **base,
               "summary": f"{len(ro)} cells where both lock; coordinator keeps larger offsets in {pos}, smaller in {neg}"},
              open(os.path.join(ROOT, "results/gates/G4o.json"), "w", encoding="utf-8"), indent=1, allow_nan=False)
    # G4w
    dmax = []
    for l in lams:
        ok_d = [d for d in deltas if locks("T3b", d, l) >= nmin]
        dmax.append(max(ok_d) if ok_d else None)
    vals = [(-1 if v is None else v) for v in dmax]
    ok_w = all(vals[i + 1] >= vals[i] for i in range(len(vals) - 1)) and vals[-1] > vals[0]
    json.dump({"gate": "G4w", "pass": ok_w, "lambda": lams, "delta_max": dmax, **base,
               "summary": "largest firm-tempo spread locked by λ: " + ", ".join(f"{l}: {d}" for l, d in zip(lams, dmax))},
              open(os.path.join(ROOT, "results/gates/G4w.json"), "w", encoding="utf-8"), indent=1, allow_nan=False)
    for gname in ("G4c", "G4r", "G4o", "G4w"):
        dd = json.load(open(os.path.join(ROOT, f"results/gates/{gname}.json"), encoding="utf-8"))
        print(gname, "PASS" if dd["pass"] else "FAIL", dd["summary"])


if __name__ == "__main__":
    P = verify_seal("S14", TH)
    if sys.argv[1] == "run":
        run(P, int(sys.argv[2]), int(sys.argv[3]))
    else:
        gates(P)
