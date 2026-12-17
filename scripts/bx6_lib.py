"""BX.6 (D88): the five rule contrasts, each on its original sealed substrate, under an imperfect channel.
Parameters are read from the sealed Tier A protocols (S14 P3.2, S15 CE1, S17 CE3, S18 DM1), verified on load.
Each contrast returns per-seed data and a verdict computed exactly as its Tier A gate states it."""
from __future__ import annotations

import os
import sys

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.dirname(__file__))
from seals import verify_seal  # noqa: E402
from mct import centre as ce  # noqa: E402
from mct import coordination as co  # noqa: E402
from mct import mosaic as mo  # noqa: E402
from mct import nested as ne  # noqa: E402

P32 = verify_seal("S14", ["docs/prereg/PREREG_P3_2.md", "docs/prereg/protocol_p3_2.yaml"])
CE1 = verify_seal("S15", ["docs/studies/centre/PREREG_CE1.md", "docs/studies/centre/protocol_ce1.yaml"])
CE3 = verify_seal("S17", ["docs/studies/centre/PREREG_CE3.md", "docs/studies/centre/protocol_ce3.yaml"])
DM1 = verify_seal("S18", ["docs/studies/mosaic/PREREG_DM1.md", "docs/studies/mosaic/protocol_dm1.yaml"])


def boot_ci(x, B=2000, seed=0):
    x = np.asarray(x, float); rng = np.random.default_rng(seed)
    bs = [x[rng.integers(0, len(x), len(x))].mean() for _ in range(B)]
    return float(x.mean()), [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]


def g4c(seeds, opts):
    """Rule 9, G4c: rhythm-tracking coordinator T3b, n 256, Δ 0.1, λ 0.3: locked >= 8/10 and OCI >= 0.1, CI lower > 0.05."""
    sb, c = P32["substrate"], P32["coordinator"]
    o = co.run("T3b", 256, sb["K"], 0.3, sb["sigma"], P32["tempo"]["mean"], 0.1, seeds, m=sb["m"], beta=sb["beta"], dt=sb["dt"],
               run_tu=sb["run_tu"], window=tuple(sb["window"]), record_tu=sb["record_tu"], eta=c["eta"], k_i=c["k_i"],
               obs_tu=c["obs_tu"], d_out=sb["d_out"], **opts)
    ms = [co.measures(o["Z"][:, i], 256, sb["record_tu"], P32["locked"]["freq_tol"], P32["locked"]["plv_min"]) for i in range(len(seeds))]
    locked = [m["locked"] for m in ms]; oci = [m["oci"] for m in ms]
    mean, ci = boot_ci(oci)
    need = int(np.ceil(0.8 * len(seeds)))
    ok = sum(locked) >= need and mean >= 0.1 and ci[0] > 0.05
    return {"pass": bool(ok), "locked": int(sum(locked)), "oci": mean, "oci_ci": ci, "summary": f"locked {sum(locked)}/{len(seeds)}, OCI {mean:.3f} [{ci[0]:.3f}, {ci[1]:.3f}]"}


def _ce1_locked(arm, seeds, opts):
    from ce1_run import arm_params, schedule
    sb = CE1["substrate"]; reg = CE1["regimes"]["stationary"]
    o = ce.run(reg["n"], sb["K"], reg["lam"], sb["sigma"], reg["tempo"], sb["delta"], seeds, arm_params(CE1, arm, reg), m=sb["m"],
               beta=sb["beta"], dt=sb["dt"], run_tu=sb["run_tu"], window=(0.0, sb["run_tu"]), record_tu=sb["record_tu"],
               tempo_schedule=schedule(reg["schedule"]), **opts)
    t = o["t"]; w = (t >= sb["lock_window"][0]) & (t <= sb["lock_window"][1])
    return [co.measures(o["Z"][w][:, i], reg["n"], sb["record_tu"], CE1["locked"]["freq_tol"], CE1["locked"]["plv_min"])["locked"] for i in range(len(seeds))]


def x3(seeds, opts):
    """Rule 9, the wall (X3): stationary regime: allowed leaky hub H locks >= 8/10, forbidden leaky Rhythm VL <= 2/10."""
    h = _ce1_locked("H", seeds, opts); vl = _ce1_locked("VL", seeds, opts)
    hi, lo = int(np.ceil(0.8 * len(seeds))), int(np.floor(0.2 * len(seeds)))
    ok = sum(h) >= hi and sum(vl) <= lo
    return {"pass": bool(ok), "H_locked": int(sum(h)), "VL_locked": int(sum(vl)), "summary": f"H locked {sum(h)}/{len(seeds)}, VL locked {sum(vl)}/{len(seeds)}"}


def _ce3_cell(mode, kappa, shock, seeds, opts):
    sb, cc, c_ = CE3["substrate"], CE3["centres"], CE3["blockC"]; n, m = sb["n"], sb["m"]; lab = np.arange(n) % m
    if mode == "flat":
        G = sb["lam"] * sb["K"] * (n - 1) / 2
        cen = {"sensing": "observe", "obs_tu": cc["obs_tu"], "K_P": cc["eta"], "K_I": cc["k_i"], "leak": 0.0,
               "body": {"M": cc["M"], "beta_c": cc["beta_c"], "gamma": cc["flat_gamma"] * G, "dw": 0.0}}
        arr = np.where(lab == c_["shock_firm"], c_["shock_size"], 0.0)
        sched = (lambda t: arr if t >= c_["shock_at"] else 0.0) if shock else None
        o = ce.run(n, sb["K"], sb["lam"], sb["sigma"], sb["tempo"], sb["delta"], seeds, cen, m=m, beta=sb["beta"], dt=sb["dt"],
                   run_tu=sb["run_tu"], window=(0.0, sb["run_tu"]), record_tu=sb["record_tu"], tempo_schedule=sched, **opts)
    else:
        arr = np.zeros(m); arr[c_["shock_firm"]] = c_["shock_size"]
        tf = (lambda t: arr if t >= c_["shock_at"] else np.zeros(m)) if shock else None
        o = ne.run(n, sb["K"], sb["lam"], sb["sigma"], sb["tempo"], sb["delta"], seeds, mode=mode,
                   kappa=kappa * (n / m) * sb["lam"] * sb["K"] * (n - 1) / 2 / n, roles=CE3["roles"]["none"], m=m, beta=sb["beta"],
                   dt=sb["dt"], run_tu=sb["run_tu"], window=(0.0, sb["run_tu"]), record_tu=sb["record_tu"], M=cc["M"], beta_c=cc["beta_c"],
                   gamma_f=cc["gamma_f"], gamma_T=cc["gamma_T"], eta=cc["eta"], k_i=cc["k_i"], obs_tu=cc["obs_tu"], tempo_fn=tf, **opts)
    t = o["t"]; w = CE3["windows"]["main"]; mk = (t >= w[0]) & (t <= w[1]); Z = o["Z"][mk]; L = CE3["locked"]
    ms = [co.measures(Z[:, i], n, sb["record_tu"], L["freq_tol"], L["plv_min"]) for i in range(len(seeds))]
    out = {"locked": [x["locked"] for x in ms], "oci": [x["oci"] for x in ms], "yc": [x["yc"] for x in ms], "firm_freq": [x["firm_freq"] for x in ms]}
    if shock:
        k = (m - 1) * (n // m)
        out["others_locked"] = [co.measures(Z[:, i, 1:], k, sb["record_tu"], L["freq_tol"], L["plv_min"])["locked"] for i in range(len(seeds))]
    return out


def z1(seeds, opts):
    """Rule 11, Z1 at κ 2: top locked >= 8/10, OCI(top) - OCI(flat) paired CI > 0, y_c ratio >= 0.95."""
    f = _ce3_cell("flat", 0.0, False, seeds, opts); t = _ce3_cell("top", 2.0, False, seeds, opts)
    d, ci = boot_ci(np.array(t["oci"]) - np.array(f["oci"]))
    ratio = float(np.mean(t["yc"]) / np.mean(f["yc"]))
    ok = sum(t["locked"]) >= int(np.ceil(0.8 * len(seeds))) and ci[0] > 0 and ratio >= CE3["Z1"]["yc_ratio_min"]
    return {"pass": bool(ok), "top_locked": int(sum(t["locked"])), "oci_top": float(np.mean(t["oci"])), "oci_flat": float(np.mean(f["oci"])),
            "diff_ci": ci, "yc_ratio": ratio, "summary": f"top locked {sum(t['locked'])}, OCI {np.mean(t['oci']):.2f} vs flat {np.mean(f['oci']):.2f} (Δ CI [{ci[0]:.2f}, {ci[1]:.2f}]), y_c ratio {ratio:.3f}",
            "_cells": {"flat": f, "top": t}}


def z4(seeds, opts, base=None):
    """Rule 11, Z4 at κ 2: firm 0 tempo +1 at 500 tu; others stay locked (>= 8/10) under flat and top; contagion top - flat CI < 0.
    base: the unshocked flat/top cells (from z1) for the contagion baseline."""
    base = base or z1(seeds, opts)["_cells"]
    rows = {}
    for md, kp in (("flat", 0.0), ("top", 2.0)):
        s_ = _ce3_cell(md, kp, True, seeds, opts); b_ = base[md]
        cont = np.mean(np.array(s_["firm_freq"])[:, 1:], axis=1) - np.mean(np.array(b_["firm_freq"])[:, 1:], axis=1)
        rows[md] = {"others_locked": int(sum(s_["others_locked"])), "contagion": cont}
    d, ci = boot_ci(rows["top"]["contagion"] - rows["flat"]["contagion"])
    need = int(np.ceil(0.8 * len(seeds)))
    ok = all(r["others_locked"] >= need for r in rows.values()) and ci[1] < 0
    return {"pass": bool(ok), "others_locked": {k: v["others_locked"] for k, v in rows.items()},
            "contagion": {k: float(v["contagion"].mean()) for k, v in rows.items()}, "diff_ci": ci,
            "summary": f"others locked flat {rows['flat']['others_locked']}, top {rows['top']['others_locked']}; contagion flat {rows['flat']['contagion'].mean():+.3f}, top {rows['top']['contagion'].mean():+.3f}, top − flat CI [{ci[0]:+.3f}, {ci[1]:+.3f}]"}


def m1(seeds, opts):
    """DM1, M1 as sealed, at one noise and size (centroid, N 256, D 0.15): the largest rms offset held with locked >= 0.9
    is larger for the swinging mosaic (b 1.5, 2, 2.5, 3; τ 0.1) than for the frozen one (s 0.3, 0.45, 0.6, 0.75, 0.9)."""
    sb = DM1["substrate"]; lk = DM1["structured"]["locked_min"]; win = tuple(sb["structure_window"])
    kw = dict(K=sb["K"], tempo=sb["tempo"], centre="centroid", dt=sb["dt"], run_tu=400.0, record_every=sb["record_every"], **opts)
    sw, fr = [], []
    for b in (1.5, 2.0, 2.5, 3.0):
        st = mo.structure(mo.run("swing", 256, seeds, b=b, tau=0.1, D=0.15, **kw), win, 256)
        sw.append({"b": b, "locked": float(np.mean(st["locked"])), "rms": float(np.mean(st["rms"]))})
    for s_ in (0.3, 0.45, 0.6, 0.75, 0.9):
        st = mo.structure(mo.run("frozen", 256, seeds, s=s_, D=0.15, **kw), win, 256)
        fr.append({"s": s_, "locked": float(np.mean(st["locked"])), "rms": float(np.mean(st["rms"]))})
    held = lambda L: max([c["rms"] for c in L if c["locked"] >= lk], default=0.0)
    hs, hf = held(sw), held(fr)
    return {"pass": bool(hs > hf), "swing_held": hs, "frozen_held": hf, "swing": sw, "frozen": fr,
            "summary": f"largest rms held at locked ≥ {lk}: swinging {hs:.2f} rad vs frozen {hf:.2f} rad"}


CONTRASTS = {"G4c": g4c, "X3": x3, "Z1": z1, "Z4": z4, "M1": m1}


def channel_opts(kind, level):
    if kind == "ideal":
        return {}
    if kind == "async":
        return {"views": {"kind": "async", "level": level}}
    return {"reports": {"kind": kind, "level": level, "round_tu": 0.5, "frac": 0.25}}
