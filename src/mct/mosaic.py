"""Dynamic mosaic (PL1, D57): frozen vs swinging (contracted) jaggedness about a centre.

Agents: second-order phases (damping 1), natural tempo `tempo` plus, for the frozen mosaic, a detuning omega_i ~ N(0, s).
Each agent's difference is held relative to a centre c through the potential

    V_i(phi) = -K cos(phi) + K2 cos(2 phi) + tau_i K phi,      phi = theta_i - c,   b = 4 K2 / K

  frozen   : K2 = 0, tau = 0, detuning omega_i -> a fixed place arcsin(omega_i / K_eff)          (M1)
  swinging : b > 1 gives two places at +-arccos(1/b) (the cut); tau_i = +-tau picks a preferred one (the offset) (M2 + tilt)
Thermal noise of strength D on the momenta lets agents swing between places.

Centre:
  "centroid" : c = psi, the team's own centroid; the coupling is mean-field, K -> K r and K2 -> K2 r (emergent centre)
  "two_part" : the skill's centre (Rules 9-10): a body Omega (mass M, friction beta_c) feels the reaction of every agent's
               potential (reciprocal, scaled by 1/N per agent) and an anchor gamma sin(a - Omega); the anchor is moved only by
               rhythm-tracking Rhythm reading the team centroid (every obs_tu: a += eta r e; w += k_i r e; a += w dt).
Optional kick: at t = kick_at every phase gets an independent uniform shift in [-kick, kick].
"""
from __future__ import annotations

import numpy as np


def run(kind, N, seeds, K=2.0, s=0.0, b=0.0, tau=0.0, D=0.0, tempo=1.0, centre="centroid", dt=0.01, run_tu=600.0,
        record_every=10, kick_at=None, kick=1.5, M=1.0, beta_c=1.0, gamma=0.5, eta=0.2, k_i=0.1, obs_tu=0.5,
        order=2, local=None, reading="centroid", reports=None, views=None):
    """BX.1/BX.2/BX.6 options (defaults = the DM1 model): order 1 = overdamped; local = d: each agent reads the centroid
    of d random others instead of the whole team (centroid centre only); reading "axis" = the two-part centre's
    Rhythm reads the two-place axis <e^{2i(theta - a)}> (BX.2 pilot; it fails, N119); reading "roles" = Rhythm reads each
    member relative to its assigned (preferred) place -sign_i arccos(1/b), the places taken as roles (BX.2, DM2);
    "nearest" = relative to whichever place it is nearest (pilot only; it fails, N119); reports / views imperfect
    channels (src/mct/imperfect.py): the centroid and the centre's reading are formed from reports, agents act on held
    views of the reference phase."""
    S = len(seeds)
    th = np.empty((S, N)); omega = np.empty((S, N)); tilt = np.zeros((S, N)); sign = np.zeros((S, N)); noise_rng = []
    for j, sd in enumerate(seeds):
        rng = np.random.default_rng(sd)
        th[j] = rng.normal(0, 0.3, N)
        omega[j] = tempo + (rng.normal(0, s, N) if kind == "frozen" else 0.0)
        if kind == "swing":
            sign[j] = rng.choice([-1.0, 1.0], N)            # each agent's assigned side, drawn even when tau = 0 (control)
            tilt[j] = sign[j] * tau
        noise_rng.append(np.random.default_rng(10_000_019 + sd))
    p = np.full((S, N), tempo)
    K2 = b * K / 4.0 if kind == "swing" else 0.0
    c = np.zeros(S); v = np.full(S, tempo); a = np.zeros(S); w = np.full(S, 0.0)
    G = K                                   # per-agent coupling; the body's summed pull is ~N K / N = K (reaction scaled 1/N)
    g_anchor = gamma * G
    obs = int(round(obs_tu / dt)); steps = int(round(run_tu / dt))
    R, PHI, C, T = [], [], [], []
    sq = np.sqrt(2 * D * dt) if D else 0.0
    from . import imperfect as imp
    REP = imp.Reports(reports, th, seeds, dt) if reports else None
    VW = imp.Views(views, np.zeros((S, N)), seeds, dt) if views else None
    thr = th
    if local:
        from scipy import sparse as _sp
        rows, cols = [], []
        for j, sd in enumerate(seeds):
            g = np.random.default_rng(50_000_017 + int(sd))
            for i in range(N):
                nb = g.choice(np.delete(np.arange(N), i), size=local, replace=False)
                rows += [j * N + i] * local; cols += list(j * N + nb)
        A = _sp.csr_matrix((np.full(len(rows), 1.0 / local), (rows, cols)), shape=(S * N, S * N))
    for t in range(steps):
        z = np.exp(1j * thr).mean(axis=1); r = np.abs(z); psi = np.angle(z)
        if centre == "centroid":
            if local:
                zl = (A @ np.exp(1j * thr).reshape(-1)).reshape(S, N)
                ref2 = np.angle(zl); kk, kk2 = K * np.abs(zl), K2 * np.abs(zl)
            else:
                ref2 = None; kk, kk2 = K * r[:, None], K2 * r[:, None]
            ref = psi
        else:
            ref2 = None; ref = c; kk, kk2 = K, K2
        if VW is not None:
            ref2 = VW.step(np.repeat(ref[:, None], N, axis=1) if ref2 is None else ref2)
        phi = th - (ref[:, None] if ref2 is None else ref2)
        force = omega - kk * np.sin(phi) + 2 * kk2 * np.sin(2 * phi) - tilt * kk
        if order == 1:
            th = th + force * dt
            if sq:
                th = th + sq * np.stack([g.normal(size=N) for g in noise_rng])
        else:
            p = p + (force - p) * dt
            if sq:
                p = p + sq * np.stack([g.normal(size=N) for g in noise_rng])
            th = th + p * dt
        if REP is not None:
            thr = REP.step(t, th)
        else:
            thr = th
        if centre == "two_part":
            phr = phi if REP is None else thr - c[:, None]
            react = (K * np.sin(phr) - 2 * K2 * np.sin(2 * phr) + tilt * K).mean(axis=1)   # equal and opposite, per agent 1/N
            v = v + (react + g_anchor * np.sin(a - c) - beta_c * v) / M * dt
            c = c + v * dt
            a = a + w * dt
            if (t + 1) % obs == 0 and reading == "axis":
                zz = np.exp(2j * (thr - a[:, None])).mean(axis=1); rr = np.abs(zz); e = np.angle(zz) / 2
                a = a + eta * rr * e; w = w + k_i * rr * e
            elif (t + 1) % obs == 0 and reading in ("roles", "nearest"):
                # BX.2: each member is read relative to a place: "roles" = its assigned (preferred) place -sign_i arccos(1/b)
                # (Rule 11: places as roles); "nearest" = whichever place it is nearest (pilot only; it fails, N119)
                al = np.arccos(1.0 / b) if b > 1 else 0.0
                pa = np.angle(np.exp(1j * (thr - a[:, None])))
                place = -sign * al if reading == "roles" else np.sign(pa) * al
                zz = np.exp(1j * (pa - place)).mean(axis=1); rr = np.abs(zz); e = np.angle(zz)
                a = a + eta * rr * e; w = w + k_i * rr * e
            elif (t + 1) % obs == 0:
                zz = np.exp(1j * thr).mean(axis=1); rr = np.abs(zz); e = np.angle(zz * np.exp(-1j * a))
                a = a + eta * rr * e; w = w + k_i * rr * e
        if kick_at is not None and abs((t + 1) * dt - kick_at) < dt / 2:
            th = th + np.stack([g.uniform(-kick, kick, N) for g in noise_rng])
        if t % record_every == 0:
            phi_rec = phi if ref2 is None else th - ref[:, None]     # structure is measured against the true centre, not a held view
            R.append(r); PHI.append(np.angle(np.exp(1j * phi_rec))); C.append(ref.copy()); T.append((t + 1) * dt)
    return {"r": np.array(R), "phi": np.array(PHI), "centre": np.array(C), "t": np.array(T), "tilt": tilt, "sign": sign, "theta_end": th}


def structure(o, window, N):
    """Per seed over the window: r, rms offset, locked fraction (agents with no net 2 pi slip relative to the centre),
    crossings per agent (sign changes of phi), fraction of time on the tilt-preferred side (agents with a tilt)."""
    t = o["t"]; m = (t >= window[0]) & (t <= window[1])
    phi = o["phi"][m]                                  # (T, S, N), wrapped
    un = np.unwrap(phi, axis=0)
    locked = (np.abs(un[-1] - un[0]) < np.pi).mean(axis=1)
    side = np.sign(phi)
    cross = (np.abs(np.diff(side, axis=0)) > 0).sum(axis=0).mean(axis=1)
    sgn = o.get("sign", np.sign(o["tilt"]))
    pref_side = -sgn                                   # the tilt pushes toward negative phi for a positive sign
    has = sgn != 0
    on_pref = ((side * pref_side[None]) > 0).mean(axis=0)
    pref = np.array([on_pref[j][has[j]].mean() if has[j].any() else np.nan for j in range(phi.shape[1])])
    return {"r": o["r"][m].mean(axis=0), "rms": np.sqrt((phi ** 2).mean(axis=(0, 2))), "locked": locked,
            "crossings": cross, "preferred": pref}


def recovery(o, kick_at, smooth_tu=20.0, frac=0.9, hold_tu=50.0, pre=(None, None)):
    """(D57: the sealed PL1 study uses smooth_tu 5, pre window [300, 400], a full scramble kick = pi.)"""
    """Smoothed recovery time per seed: the first time after the kick at which the running mean of r over smooth_tu is
    at least frac x its pre-kick mean and stays so for hold_tu. Returns NaN if it never does."""
    t = o["t"]; r = o["r"]; dtr = t[1] - t[0]
    k = max(int(round(smooth_tu / dtr)), 1); h = max(int(round(hold_tu / dtr)), 1)
    kern = np.ones(k) / k
    out = []
    for j in range(r.shape[1]):
        sm = np.convolve(r[:, j], kern, mode="same")
        lo = pre[0] if pre[0] is not None else kick_at - 100
        base = r[(t >= lo) & (t < kick_at), j].mean()
        idx = np.flatnonzero(t > kick_at + smooth_tu / 2)
        ok = sm >= frac * base
        res = np.nan
        for i in idx:
            if i + h < len(t) - k // 2 and ok[i:i + h].all():
                res = t[i] - kick_at; break
        out.append(res)
    return np.array(out)
