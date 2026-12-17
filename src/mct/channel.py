"""BX.3 channel map (D60, D63): Tier A coupling through an imperfect channel.

Substrate as P1: all-to-all mean field, damped second order (beta = 1), natural frequencies tempo + Lorentzian(spread),
random draws. Each agent i sees the team only through its own channel:

  bandwidth  : a new view every `delta` tu (delta = 0: every step), at a random phase per agent
  fidelity   : each scheduled view is lost with probability `q` (f = 1 - q)
  latency    : a view shows the team as it was `tau` tu ago, z(t - tau)

and feels K Im(view_i e^{-i theta_i}). What a lost view means is the semantics:

  "hold" : the agent keeps acting on its last view (stale information; how agents that read a board behave)
  "zero" : the agent feels no pull until its next view arrives (no information, no coordination)

With delta = 0, q = 0, tau = 0 both reduce exactly to the ideal mean field (tests/test_channel.py).
"""
from __future__ import annotations

import numpy as np

from .tier_a import lorentzian


def run(N, K, seeds, spread=0.5, tempo=1.0, delta=0.0, q=0.0, tau=0.0, semantics="hold", dt=0.01, run_tu=300.0,
        window=(150.0, 300.0), record_every=10, beta=1.0):
    """K: scalar or 1-D array (each K runs every seed; rows = len(seeds) * len(K)). Returns r (T, rows), t, K_rows, seed_rows."""
    Ks = np.atleast_1d(np.asarray(K, float)); S = len(seeds); rows = S * len(Ks)
    seed_rows = np.repeat(np.asarray(seeds), len(Ks)); K_rows = np.tile(Ks, S)
    om = np.empty((rows, N)); th = np.empty((rows, N)); nxt = np.empty((rows, N))
    rng_ch = []
    for j in range(rows):
        rng = np.random.default_rng(int(seed_rows[j]))           # same draws for every K of a seed (paired)
        om[j] = tempo + lorentzian(N, spread, rng, "random")
        th[j] = rng.uniform(-np.pi, np.pi, N)
        ch = np.random.default_rng(10_000_003 + int(seed_rows[j]))
        nxt[j] = ch.uniform(0, delta, N) if delta > 0 else 0.0
        rng_ch.append(ch)
    p = om.copy()
    lag = int(round(tau / dt))
    hist = np.zeros((lag + 1, rows), complex)                    # ring buffer of the team's mean field
    z = np.exp(1j * th).mean(axis=1)
    hist[:] = z
    view = np.repeat(z[:, None], N, axis=1)
    active = np.ones((rows, N), bool)
    steps = int(round(run_tu / dt)); R, T = [], []
    Kc = K_rows[:, None]
    for s in range(steps):
        t = s * dt
        z = np.exp(1j * th).mean(axis=1)
        hist[s % (lag + 1)] = z
        zd = hist[(s - lag) % (lag + 1)] if lag else z
        if delta <= 0 and q <= 0:
            view = np.broadcast_to(zd[:, None], (rows, N)); active[:] = True
        else:
            due = (t + 1e-12 >= nxt) if delta > 0 else np.ones((rows, N), bool)
            if due.any():
                lost = np.zeros_like(due)
                if q > 0:
                    u = np.stack([g.random(N) for g in rng_ch])
                    lost = due & (u < q)
                got = due & ~lost
                view = np.where(got, zd[:, None], view)
                if semantics == "zero":
                    active = np.where(got, True, np.where(lost, False, active))
                if delta > 0:
                    nxt = np.where(due, nxt + delta, nxt)
        pull = Kc * np.imag(view * np.exp(-1j * th))
        if semantics == "zero":
            pull = pull * active
        p = p + (om + pull - beta * p) * dt
        th = th + p * dt
        if s % record_every == 0 and window[0] <= t <= window[1]:
            R.append(np.abs(np.exp(1j * th).mean(axis=1))); T.append(t)
    return {"r": np.array(R), "t": np.array(T), "K": K_rows, "seed": seed_rows}


def reference(N, K, seeds, spread=0.5, tempo=1.0, dt=0.01, run_tu=300.0, window=(150.0, 300.0), record_every=10, beta=1.0):
    """The ideal mean field written directly (no channel code), for the equivalence test."""
    Ks = np.atleast_1d(np.asarray(K, float)); S = len(seeds); rows = S * len(Ks)
    seed_rows = np.repeat(np.asarray(seeds), len(Ks)); K_rows = np.tile(Ks, S)
    om = np.empty((rows, N)); th = np.empty((rows, N))
    for j in range(rows):
        rng = np.random.default_rng(int(seed_rows[j]))
        om[j] = tempo + lorentzian(N, spread, rng, "random"); th[j] = rng.uniform(-np.pi, np.pi, N)
    p = om.copy(); R, T = [], []
    for s in range(int(round(run_tu / dt))):
        t = s * dt
        z = np.exp(1j * th).mean(axis=1)
        p = p + (om + K_rows[:, None] * np.imag(z[:, None] * np.exp(-1j * th)) - beta * p) * dt
        th = th + p * dt
        if s % record_every == 0 and window[0] <= t <= window[1]:
            R.append(np.abs(np.exp(1j * th).mean(axis=1))); T.append(t)
    return {"r": np.array(R), "t": np.array(T), "K": K_rows, "seed": seed_rows}


def r_by_K(o):
    """Mean r over the window, per K, averaged over seeds; and per-row values."""
    rr = o["r"].mean(axis=0)
    Ks = np.unique(o["K"])
    return Ks, np.array([rr[o["K"] == k].mean() for k in Ks]), rr


def k_threshold(Ks, r, level=0.5):
    """First K at which mean r reaches `level`, by linear interpolation; inf if never."""
    for i in range(1, len(Ks)):
        if r[i] >= level > r[i - 1]:
            return float(Ks[i - 1] + (level - r[i - 1]) * (Ks[i] - Ks[i - 1]) / (r[i] - r[i - 1]))
    return float(Ks[0]) if r[0] >= level else float("inf")
