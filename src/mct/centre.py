"""Centre study (CE, D46): one family of centres for coordinating firms.

A centre is a phase c with a rhythm memory w (its own rate). Every agent feels the same pull from it,
torque w_h sin(c - theta_i). The centre is driven by an error signal s and updates

    c'  = w + K_P * s
    w'  = K_I * s - leak * w

Sensing (what s is):
  "torque"  s = sum_i w_h sin(theta_i - c)  = N w_h r sin(psi - c): the summed physical pull of the team (a hub feels this)
  "observe" s = r * angle(z e^{-ic}): Rhythm's coherence-weighted, wrapped error on the team centroid z = r e^{i psi}
Update timing: continuous (every step) or sampled every obs_tu (Rhythm's schedule: then K_P, K_I act as per-sample gains).

Named members (exact correspondences, derived in docs/studies/centre/DESIGN.md):
  passive hub of mass M, friction beta_c  = torque sensing, continuous, K_P = 0, K_I = 1/M, leak = beta_c/M
  rhythm-tracking Rhythm (T3b)           = observe sensing, sampled 0.5 tu, K_P = eta, K_I = k_i (per sample), leak = 0
  phase-only Rhythm (T3a)                = as T3b with K_I = 0

CE2 (D49): optional biased observation and body.
  bias  : Rhythm observes the centroid shifted by delta (M3, biased observation)
  body  : {"M", "beta_c", "gamma", "dw"}: the skill's architecture. The agents feel an Omega node (phase c, mass M,
          friction beta_c) that is pulled by the agents, by the anchor (gamma sin(a - c)) and by its own rhythm torque dw
          (M1 detuning, the centre's agenda; "dw_fn": t -> dw for ramps). The family member above then drives the anchor a, not c.
          gamma = 0 and no anchor update gives a hub with an agenda.
"""
from __future__ import annotations

import numpy as np

from . import coordination as co
from . import tier_a


def run(n, K, lam, sigma, tempo_mean, delta, seeds, centre, m=4, beta=1.0, dt=0.01, run_tu=1000.0, window=(500.0, 1000.0),
        record_tu=1.0, tempo_schedule=None, d_out=2, reports=None, views=None, order=2, within="all", degree=8):
    """centre: dict(sensing="torque"|"observe", obs_tu=None|float, K_P, K_I, leak).
    BX.6/BX.1 options (defaults = the original model): reports / views imperfect channels (src/mct/imperfect.py; the
    centre's torque and its reading use the report table, agents feel the centre through their held views); order 1 =
    overdamped agents; within "sparse" = random graph of mean `degree` inside firms at matched total weight.
    tempo_schedule: None or f(t) -> extra tempo added to every agent at time t (steps, ramps).
    Returns Z (T, S, m) firm sums in the window, r records, centre rate w (S,), times."""
    S = len(seeds); lab = np.arange(n) % m
    omega0, theta = co.draws(n, m, sigma, tempo_mean, delta, list(seeds))
    p = np.zeros((S, n)); damp = np.exp(-beta * dt / 2) if beta else 1.0
    if within == "sparse":
        field, _ = tier_a.make_field("modular_sparse", n, K * (1 - lam), list(seeds), m=m, degree=degree)
    else:
        field, _ = tier_a.make_field("modular_lambda", n, K * (1 - lam), list(seeds), m=m, lam=0.0, d_out=d_out)
    w_h = lam * K * (n - 1) / 2 / n
    c = np.zeros(S); w = np.zeros(S)
    from . import imperfect as imp
    REP = imp.Reports(reports, theta, seeds, dt) if reports else None
    VW = imp.Views(views, np.zeros((S, n)), seeds, dt) if views else None
    cv = None; thr = theta
    body = centre.get("body"); bias = centre.get("bias", 0.0)
    a = np.zeros(S); v = np.zeros(S)                     # anchor and Omega momentum (body only)
    sens, obs_tu = centre["sensing"], centre.get("obs_tu")
    KP, KI, leak = centre.get("K_P", 0.0), centre.get("K_I", 0.0), centre.get("leak", 0.0)
    obs = int(round(obs_tu / dt)) if obs_tu else None
    onehot = (lab[None, :] == np.arange(m)[:, None]).astype(float)
    steps = int(round(run_tu / dt)); rec = int(round(record_tu / dt))

    def grad(th, c):
        e = np.exp(1j * th)
        return np.imag(e * np.conj(field(e))) + w_h * np.sin(th - (c[:, None] if cv is None else cv))

    def signal(th, c):
        if sens == "torque":
            return w_h * np.sin(th - c[:, None]).sum(axis=1)
        z = np.exp(1j * th).mean(axis=1)
        return np.abs(z) * np.angle(z * np.exp(-1j * (c - bias)))

    Z, R, T, CC = [], [], [], []
    for s_ in range(steps):
        t = (s_ + 1) * dt
        omega = omega0 + (tempo_schedule(t) if tempo_schedule else 0.0)
        if order == 1:
            theta = theta + (omega - grad(theta, c)) * dt
        else:
            if beta:
                p = p * damp
            p = p + (omega - grad(theta, c)) * (dt / 2)
            theta = theta + p * dt
        if REP is not None:
            thr = REP.step(s_, theta)
        else:
            thr = theta
        if body is not None:                              # Omega node: pulled by agents, anchor, own torque
            pull = w_h * np.sin(thr - c[:, None]).sum(axis=1) + body["gamma"] * np.sin(a - c) + (body["dw_fn"](t) if body.get("dw_fn") else body.get("dw", 0.0))
            v = v + (pull - body["beta_c"] * v) / body["M"] * dt
            c = c + v * dt
            tgt = a                                       # the family member drives the anchor
        else:
            tgt = c
        if obs is None:                                   # continuous member: semi-implicit Euler on (w, tgt)
            sg = signal(thr, tgt)
            w = w + (KI * sg - leak * w) * dt
            tgt = tgt + (w + KP * sg) * dt
        else:                                             # sampled member (Rhythm schedule, as coordination T3a/T3b)
            tgt = tgt + w * dt
            if leak:
                w = w - leak * w * dt
        if body is not None:
            a = tgt
        else:
            c = tgt
        if VW is not None:
            cv = VW.step(np.repeat(c[:, None], n, axis=1))
        if order != 1:
            p = p + (omega - grad(theta, c)) * (dt / 2)
            if beta:
                p = p * damp
        if obs is not None and (s_ + 1) % obs == 0:
            tgt = a if body is not None else c
            sg = signal(thr, tgt)
            tgt = tgt + KP * sg
            w = w + KI * sg
            if body is not None:
                a = tgt
            else:
                c = tgt
        if (s_ + 1) % rec == 0 and window[0] <= t <= window[1] + 1e-9:
            e = np.exp(1j * theta)
            Z.append(e @ onehot.T); R.append(np.abs(e.mean(axis=1))); T.append(t); CC.append(c.copy())
    return {"Z": np.array(Z), "r": np.array(R), "t": np.array(T), "w": w, "c": np.array(CC), "w_h": w_h, "anchor": a}


HUB = lambda M=1.0, beta_c=1.0: {"sensing": "torque", "obs_tu": None, "K_P": 0.0, "K_I": 1.0 / M, "leak": beta_c / M}
RHYTHM = lambda eta=0.02, k_i=0.01, leak=0.0: {"sensing": "observe", "obs_tu": 0.5, "K_P": eta, "K_I": k_i, "leak": leak}
