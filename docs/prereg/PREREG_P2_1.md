# P2.1: diversity, the threshold, its phases, and its early warning (pre-registration, sealed as S11)

Written 2026-11-02 from the reviewed draft; Ajay approved 10 seeds, costs 0.02 and 0.1, and the twice-baseline criterion (D36).
Sealed before any P2.1 data. Parameters in `docs/prereg/protocol_p2_1.yaml`; code `scripts/p2_run.py` on
`tier_a.run_batch_mf` (tested equal to `tier_a.run` row by row).

Stage P2.1 of the roadmap and the core of release R3 ("measuring the supercooperative threshold"). Uses the dictionary
as revised in D34: net output per agent y_net = N⟨r²⟩ − c·L/N (L = coupled links; all-to-all L = N(N−1)/2), with gross
output N⟨r²⟩ reported alongside. Vocabulary follows the programme (D34): coordination exponent, supercooperative
threshold, organizational scaling law, Coasean ceiling.

## Questions
1. **G2 (sealed in S1):** does jaggedness (frequency spread σ_ω) raise the coordination threshold, monotonically?
2. **G2c (new):** with a per-link cost, do the three organizational phases appear prospectively (solo, bounded with a
   best team size, unbounded), and does a higher cost raise the threshold? (Confirms the post-hoc N51 on fresh seeds.)
3. **G2e (new):** are there early-warning signals: do fluctuations and slowing of coherence rise before the threshold,
   early enough to warn?

## Substrate (as P1; G0-validated)
All-to-all, second order, damping β = 1, W_ij = K/N, dt = 0.01, 1000 tu, window [500, 1000] tu, random Lorentzian draws,
random initial phases. Phases recorded every 0.1 tu in the window.

## Part 1: threshold vs jaggedness (G2) and the phase map (G2c)
- σ_ω ∈ {0.1, 0.25, 0.5, 0.75, 1.0, 1.5} (six values; S1 requires ≥ 5).
- K/σ_ω ∈ {0, 1, 1.5, 2, 2.25, 2.5, 2.75, 3, 4, 6} (grid scaled with σ_ω, dense where P1 put the transition: K ≈ 1.25 at
  σ_ω = 0.5, i.e. K/σ_ω ≈ 2.5).
- N ∈ {16, 32, 64, 128, 256}; 10 seeds per cell (P1 used 20; 10 keeps the run near 1 hour on two cores).
- **Gross threshold K_c(σ_ω):** the coupling at which the gross coordination exponent α (slope of log N⟨r²⟩ vs log N)
  crosses 0.5, by linear interpolation between grid points; 95% CI from 2000 seed-resampling draws.
- **Phase of each (σ_ω, K) under cost c:** solo if y_net is highest at N = 16; bounded if highest at N = 32, 64 or 128;
  unbounded if highest at N = 256. Robust if the same phase holds in ≥ 90% of 2000 seed-resampling draws.
- Costs c ∈ {0.02, 0.1}.

## Part 2: early warning (G2e)
- σ_ω = 0.5, N = 256, 20 seeds; K ∈ {0, 0.25, 0.5, 0.75, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.75, 2.0, 3.0}.
- Susceptibility χ = N · var_t(r) over the window (per seed; median over seeds).
- Decorrelation time τ: integral of the autocorrelation of r(t) up to its first zero (per seed; median).
- K_c for this σ_ω taken from Part 1.

## Gates
| Gate | Pass if |
| --- | --- |
| **G2** (S1) | the K_c(σ_ω) point estimates increase strictly across all six σ_ω |
| **G2c** | at σ_ω = 0.5, for each cost: at least one K is robustly solo, one robustly bounded, and one robustly unbounded; and the first robustly unbounded K at c = 0.1 is ≥ that at c = 0.02 |
| **G2e** | at σ_ω = 0.5: (a) χ and τ both peak at a grid K within [0.8, 1.25] × K_c; (b) at the largest grid K ≤ 0.8 K_c, both χ and τ are at least twice their K = 0 values (an early warning, not only a peak at the transition); (c) from K = 0 to the peak, neither falls by more than 10% between neighbouring K |

Reported, not gated: K_c/σ_ω across σ_ω (first-order Kuramoto would give a constant 2; inertia and damping may not);
the full phase map for both costs at every σ_ω; best team size N* in bounded cells; gross α at every cell; hysteresis
is not re-measured here.

## Predictions (before data)
- G2: physics predicts K_c rises with spread (first order: K_c = 2σ_ω exactly), so G2 is expected to pass; the
  informative number is how K_c/σ_ω departs from 2 with inertia.
- G2c: N51 saw all three phases at σ_ω = 0.5 on P1's seeds; fresh seeds should confirm it. If the bounded phase is
  narrow, 10 seeds may not make it robust; that would be a real limit, reported as such.
- G2e: in finite Kuramoto systems susceptibility peaks at the transition; whether the rise starts early enough to
  warn (part b) is the open question.

## What each outcome would mean (for R3 and essays E3, E3b, E3c)
- G2 passes: more jagged teams need more coordination to cross the threshold, measured, with the rate quantified.
- G2c passes: the Coasean ceiling, the best team size and the cost-dependent threshold appear in a physical system
  without being put in by hand.
- G2e passes: the coordination shift announces itself in fluctuations and slowing before it happens, which is the
  observable trigger the policy essay asks for. Fails on (b): signals exist only at the transition, too late to warn.

## Implementation details fixed at sealing
- Seeds: Part 1 uses seeds 100–109, Part 2 seeds 200–219 (fresh relative to P1's 0–19); every cell of a part uses the same seeds.
- Part 1 records r every 1 tu; Part 2 records r every 0.1 tu. Gross per-agent output y = N⟨r²⟩ over the window, per seed.
- α(K) = least-squares slope of log(mean y) vs log N; K_c = first upward crossing of α = 0.5 on the K grid, linear
  interpolation; if α never reaches 0.5 or starts above it, K_c is undefined for that σ_ω and G2 fails.
- Bootstrap: 2000 draws resampling the 10 seeds within each N (shared across the K grid within a draw) for K_c CIs and
  phase robustness. Net per-agent output y_net = mean y − c·(N−1)/2 for all-to-all.
- Part 2: χ = N·var(r) over the window per seed, τ = 0.1 tu × sum of the autocorrelation of r up to (excluding) its first
  non-positive lag; medians over the 20 seeds. Gate (b) uses the largest grid K ≤ 0.8 K_c(σ_ω = 0.5) from Part 1; if that
  K is 0, (b) fails.
