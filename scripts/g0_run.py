"""G0 validation gates under the sealed S1 thresholds and the S8 protocol.
  python scripts/g0_run.py conservative|damped|kc     # compute parts -> results/g0/<part>.json
  python scripts/g0_run.py gates                      # -> results/gates/G0a.json, G0b.json
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np
import yaml

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.dirname(__file__))
from seals import commit, verify_seal  # noqa: E402
from mct import tier_a  # noqa: E402

OUT = os.path.join(ROOT, "results/g0")
PROTO = ["docs/PROTOCOL_G0.md", "docs/protocol_g0.yaml"]


def thresholds():
    """S1 seals one file; verify it directly (verify_seal expects a prereg + thresholds pair)."""
    import hashlib
    src = next(p for p in ("docs/roadmap.yaml", "docs/seals.yaml") if os.path.exists(os.path.join(ROOT, p)))  # repository / export
    rm = yaml.safe_load(open(os.path.join(ROOT, src), encoding="utf-8"))
    seal = next(x for x in rm["seals"] if x["id"] == "S1")
    raw = open(os.path.join(ROOT, "docs/gate_thresholds.yaml"), "rb").read()
    if hashlib.sha256(raw).hexdigest() != seal["digest"]:
        sys.exit("S1 seal broken; refusing to run")
    return yaml.safe_load(raw)


def save(name, data):
    os.makedirs(OUT, exist_ok=True)
    json.dump(data, open(os.path.join(OUT, name + ".json"), "w", encoding="utf-8"), indent=1, allow_nan=False)


def label(c):
    return ",".join(f"{k}={v}" for k, v in c.items())


def conservative(P):
    g = P["G0a"]["conservative"]; dt = P["dt"]; steps = int(P["run_tu"] / dt); sh = int(g["short_horizon_tu"] / dt)
    rows = []
    for c in g["configs"]:
        t0 = time.time(); drift, short = [], []
        for s in range(g["seeds"]):
            cfg = dict(c, spread=0.0, beta=0.0, dt=dt)
            o = tier_a.run(dict(cfg, steps=steps, record_every=10), s)
            n = o["meta"]["n"]
            drift.append(float(np.abs(o["energy"] - o["energy"][0]).max() / n))
            a = tier_a.run(dict(cfg, steps=sh, record_every=1), s)["r"]
            b = tier_a.run(dict(cfg, dt=dt / 2, steps=2 * sh, record_every=1), s)["r"]
            ta = (np.arange(sh) + 1) * dt; tb = (np.arange(2 * sh) + 1) * dt / 2
            short.append(float(np.abs(a - np.interp(ta, tb, b)).max()))
        rows.append({"config": label(c), "n": n, "drift_per_node_worst": max(drift), "drift_per_node_median": float(np.median(drift)),
                     "short_horizon_worst": max(short), "wall_s": round(time.time() - t0, 1)})
        print(rows[-1], flush=True)
    save("conservative", {"rows": rows, "energy_sampled_every_tu": 10 * dt})


def damped(P):
    g = P["G0a"]["damped"]["configs"]; seeds = P["G0a"]["damped"]["seeds"]; dt = P["dt"]; T = P["run_tu"]
    rows = []
    for n in g["n"]:
        for K in g["K"]:
            t0 = time.time(); m = {}
            for h, d in (("dt", dt), ("dt2", dt / 2)):
                steps = int(round(T / d)); every = int(round(1.0 / d))
                rs = []
                for s in range(seeds):
                    o = tier_a.run({"topology": "all_to_all", "n": n, "K": K, "spread": g["spread"], "beta": g["beta"], "dt": d,
                                    "steps": steps, "record_every": every}, s)
                    t = (np.arange(len(o["r"])) * every + 1) * d
                    rs.append(float(o["r"][t >= T / 2].mean()))
                m[h] = float(np.mean(rs))
            rows.append({"n": n, "K": K, "r_dt": m["dt"], "r_dt2": m["dt2"], "rel_change": abs(m["dt"] - m["dt2"]) / m["dt"],
                         "wall_s": round(time.time() - t0, 1)})
            print(rows[-1], flush=True)
    save("damped", {"rows": rows})


def kc(P):
    g = P["G0b"]; Ks = np.array(g["K"]); per = []
    for s in range(g["seeds"]):
        rb = []
        for K in Ks:
            tr, av = int(g["transient_tu"] / g["dt"]), int(g["average_tu"] / g["dt"])
            o = tier_a.run({"topology": "all_to_all", "n": g["n"], "K": float(K), "spread": g["spread"], "order": 1, "dt": g["dt"],
                            "steps": tr + av, "record_every": 1}, s)
            rb.append(float(o["r"][tr:].mean()))
        rb = np.array(rb)
        x = 1.0 / Ks; y = 1.0 - rb ** 2                         # y = K_c · x
        per.append({"seed": s, "r_bar": rb.tolist(), "K_c": float((x @ y) / (x @ x))})
        print(per[-1], flush=True)
    save("kc", {"K": Ks.tolist(), "per_seed": per, "expected": 2 * g["spread"]})


def gates(P):
    T = thresholds(); g0a, g0b = T["G0a"], T["G0b"]
    c = json.load(open(os.path.join(OUT, "conservative.json"), encoding="utf-8"))["rows"]
    d = json.load(open(os.path.join(OUT, "damped.json"), encoding="utf-8"))["rows"]
    k = json.load(open(os.path.join(OUT, "kc.json"), encoding="utf-8"))
    e_ok = all(r["drift_per_node_worst"] < g0a["energy_drift_max"] for r in c)
    s_ok = all(r["short_horizon_worst"] <= g0a["dt_halving_r_tolerance"] for r in c)
    h_ok = all(r["rel_change"] <= g0a["dt_halving_r_tolerance"] for r in d)
    base = {"commit": commit(), "thresholds": "docs/gate_thresholds.yaml (S1)", "protocol": "docs/PROTOCOL_G0.md + protocol_g0.yaml (S8)"}
    os.makedirs(os.path.join(ROOT, "results/gates"), exist_ok=True)
    a = {"gate": "G0a", "pass": bool(e_ok and s_ok and h_ok), "checks": {"energy": e_ok, "short_horizon": s_ok, "steady_state_halving": h_ok},
         "energy_drift": max(r["drift_per_node_worst"] for r in c), "short_horizon_max": max(r["short_horizon_worst"] for r in c),
         "halving_max_rel": max(r["rel_change"] for r in d), "conservative": c, "damped": d, **base,
         "summary": f"drift/node ≤ {max(r['drift_per_node_worst'] for r in c):.2e}; short-horizon Δr ≤ {max(r['short_horizon_worst'] for r in c):.2e}; steady ⟨r⟩ change ≤ {100 * max(r['rel_change'] for r in d):.2f}%"}
    kcs = [p["K_c"] for p in k["per_seed"]]; med = float(np.median(kcs)); exp = k["expected"]
    b = {"gate": "G0b", "pass": bool(abs(med - exp) / exp <= g0b["Kc_relative_tolerance"]), "K_c": med, "K_c_expected": exp,
         "K_c_per_seed": kcs, "rel_error": abs(med - exp) / exp, "kc": k, **base,
         "summary": f"K_c = {med:.3f} vs {exp} ({100 * abs(med - exp) / exp:.1f}%)"}
    for x in (a, b):
        json.dump(x, open(os.path.join(ROOT, f"results/gates/{x['gate']}.json"), "w", encoding="utf-8"), indent=1, allow_nan=False)
        print(x["gate"], "PASS" if x["pass"] else "FAIL", x["summary"])


if __name__ == "__main__":
    P = verify_seal("S8", PROTO)
    thresholds()
    {"conservative": conservative, "damped": damped, "kc": kc, "gates": gates}[sys.argv[1]](P)
