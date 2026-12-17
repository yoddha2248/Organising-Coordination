# P1: the convex regime in Tier A (pre-registration, sealed as S9)

Written 2026-11-02 from the reviewed draft; sealed as S9 before any P1 data. Ajay approved the dictionary entry **output** (D28). Parameters in `docs/prereg/protocol_p1.yaml`; code `scripts/p1_run.py`.

Gate G1 (thresholds sealed in S1): "exponent of output/N vs N > 0 for N in 16–256 above some K, 95% CI excludes 0;
random-phase surrogate shows none." This pre-registration fixes everything S1 left open, using the dictionary entries
**output** and **uncoordinated baseline** (docs/dictionary.md).

## Question
Does a team of coupled agents show convex returns to scale (per-agent output rising with team size) above a coupling
threshold, and where is that threshold for heterogeneous agents at finite size?

## Substrate (G0-validated)
Tier A all-to-all, second order with damping β = 1, coupling W_ij = K/N, dt = 0.01, run 1000 tu (the G0 standard),
measurement window [500, 1000] tu. Natural frequencies: Lorentzian, half-width σ_ω = 0.5, **randomly sampled** per seed
(not the quantiles used in G0b), so finite-size scatter is part of the measurement. Random initial phases, zero momenta.

## Grid
N ∈ {16, 32, 64, 128, 256} × K ∈ {0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0}, 20 seeds per cell (700 runs, about 25 min).

## Measures (dictionary)
- output Y = N²⟨r²⟩ over the window; per-agent output y = N⟨r²⟩;
- returns exponent α(K): least-squares slope of log y vs log N over the five N; 95% CI from resampling seeds within
  each N (5000 draws);
- surrogate: the same runs with every agent's phase trajectory shifted by an independent random time offset within
  the window (circular), recomputing y and α the same way;
- coherence r̄(K, N) and its seed spread; locked fraction (|mean frequency − cluster frequency| < 0.01).

## Gate and reports
| Item | Rule |
| --- | --- |
| **G1** | pass if at least one K has α's CI lower bound > 0 **and**, at that K, the surrogate α's CI includes 0 |
| K = 0 control (reported, expected to hold) | α CI includes 0 |
| Supercooperative threshold K*(N-range) | smallest K in the grid that satisfies G1's first condition |
| r̄(K) per N, and seed scatter | reported; transition location compared with the first-order value 2σ_ω = 1.0 (inertia is expected to shift it) |
| Hysteresis (reported) | N = 256: slow sweep K 0 → 4 → 0 over 2000 tu each way, 5 seeds; second-order Kuramoto is known to be hysteretic |

## Predictions (before data)
Below the transition r² ≈ 1/N, so y ≈ 1 and α ≈ 0; above it r stays finite, so y ∝ N and α → 1. The surrogate
destroys cross-agent alignment, so its α ≈ 0 everywhere. So G1 is expected to pass: Tier A reproduces a known regime
(coherent versus incoherent superposition). The informative outputs are the threshold, its sharpness, the finite-size
scatter with sampled frequencies, and hysteresis, which become the baselines for P2 (diversity) and P3 (topology).

## Risks noted before running
- Lorentzian samples have heavy tails; a few agents never lock at any K in the grid. That is real heterogeneity, kept.
- With inertia, the result can depend on the starting state (hysteresis); P1 uses random starts throughout and reports
  the slow sweep separately.
- G1 passing says nothing yet about economics (T3); that is G6's job.

## Implementation details fixed at sealing
- Frequencies: `freq_sampling: random` (Cauchy draws, half-width 0.5) per seed; seeds 0–19 shared across cells.
- Phases recorded every 0.1 tu in the window; r² averaged over those samples; the surrogate shifts each agent's
  recorded series circularly by an independent uniform offset (seeded), then recomputes ⟨r²⟩.
- α CI: for each N, resample the 20 per-seed y values with replacement, take the mean, refit the slope; 5000 draws;
  percentile 2.5–97.5.
- Locked fraction: share of agents whose mean frequency over the window (unwrapped phase change / 500 tu) is within
  0.01 of the median frequency of the agents with the 10% smallest |deviation| (reported only).
- Hysteresis sweep: K changed linearly every step, 0 → 4 over 2000 tu then 4 → 0 over 2000 tu, N = 256, seeds 0–4,
  r averaged in 40 bins per leg (reported only).
