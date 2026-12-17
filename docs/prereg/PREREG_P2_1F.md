# P2.1F: follow-up confirmations of G2c and G2e (pre-registration, sealed as S12)

Written 2026-11-02 after P2.1 was graded (D37). Ajay approved both follow-ups (D38). The P2.1 verdicts stand as recorded
(G2c and G2e failed); these are new, independent tests on fresh seeds, sealed before any of their data. Parameters in
`docs/prereg/protocol_p2_1f.yaml`; code `scripts/p2f_run.py` (reuses `scripts/p2_run.py` measures unchanged).

## G2cF: the three phases with enough seeds
Why: at σ_ω = 0.5 and cost 0.02 the bounded phase appeared but held in only 78–89% of resamples with 10 seeds (N53).
Design: identical to P2.1 Part 1 at σ_ω = 0.5 (same K grid K/σ ∈ {0, 1, 1.5, 2, 2.25, 2.5, 2.75, 3, 4, 6}, N 16–256,
costs 0.02 and 0.1, 2000 bootstrap draws, robustness bar 0.90), with **20 fresh seeds (300–319)**.
Pass: as G2c — for each cost a robustly solo, a robustly bounded and a robustly unbounded K; first robust unbounded K at
cost 0.1 ≥ that at cost 0.02.

## G2eF: early warning with grid points where the question is
Why: the precursors rose to a peak at 0.85 K_c, but the sealed grid's last point below 0.8 K_c was 0.64 K_c (N54).
Design: σ_ω = 0.5, N = 256, **20 fresh seeds (400–419)**, K ∈ {0, 0.5, 0.75, 0.85, 0.93, 1.0, 1.05, 1.1, 1.15, 1.2,
1.3, 1.5, 2.0}. K_c is fixed in advance at the P2.1 value for σ_ω = 0.5, K_c = 1.174, so 0.8 K_c = 0.939 and the
evaluated early point is K = 0.93 (0.79 K_c). Measures χ and τ exactly as P2.1.
Pass: as G2e — (a) χ and τ peak within [0.8, 1.25] K_c; (b) at K = 0.93 both are ≥ 2× their K = 0 values; (c) no fall of
more than 10% between neighbouring K from K = 0 to the peak.

Reported: the K_c measured from G2cF's own runs, and G2eF re-evaluated against it.
