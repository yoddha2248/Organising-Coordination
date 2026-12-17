# PREREG P3.2: the coordinator and offset coordination (sealed as S14; D44)

Approved by Ajay on 2 Nov 2026 from P3_2_DRAFT.md ("okay to all"): the four structural gates with both outputs reported;
coordinated output y_c added to the dictionary; frequency-cluster HHI kept as S1's concentration measure, with the offset
coordination index OCI added as the firm-identity measure (concentration as offset collapse, OCI → 0); nested coordination
and assigned role offsets parked (PL10, P3.3); 10 seeds. Parameters: protocol_p3_2.yaml. Design pilot: N64.

## Substrate
Code: src/mct/coordination.py (tested: peer route equals tier_a's graph integrator; a common tempo is a frame change for
peer routes; hub route converges in dt; measures checked on synthetic offsets). Four firms (label i mod 4); agent
frequency = firm tempo + Lorentzian draw (σ 0.5); firm tempos 1.0 + Δ·(−1.5, −0.5, 0.5, 1.5), Δ ∈ {0, 0.1, 0.2, 0.4};
K = 3; total weight K(N − 1)/2 with share λ ∈ {0.05, 0.1, 0.2, 0.3, 0.5} on cross-firm coordination; second order,
β = 1, dt = 0.01, 1000 tu, window [500, 1000], firm sums recorded every 1 tu; N ∈ {16, 32, 64, 128, 256}; seeds
600–609, the same draws in every route.
Routes: T0 separate firms; T1 peer links; T2 passive hub; T3a phase-only coordinator (η 0.02); T3b rhythm-tracking
coordinator (η 0.02, k_i 0.01), observation every 0.5 tu; all-to-all reference (T0 and all-to-all do not depend on λ).

## Measures (per seed)
Firms locked: firm-frequency spread < 0.01 rad/tu and minimum pairwise phase-locking value ≥ 0.9. y = N⟨r²⟩;
y_c = (1/N) max over fixed firm offsets of ⟨|Σ_c e^{−iφ_c} Z_c|²⟩; OCI = 1 − y/y_c. A cell "locks" if ≥ 8 of 10 seeds are
locked. OCI CIs: 2000 seed-resampling draws of the seed mean; paired differences resample seeds jointly.

## Gates (all at N = 256)
- **G4c:** some T3b cell with λ ≤ 0.3 locks, with mean OCI ≥ 0.1 and 95% CI lower bound > 0.05.
- **G4r:** at least one T3b cell locks, and in every (Δ, λ) cell where T3b locks, T3a has ≤ 2 of 10 seeds locked.
- **G4o:** at least one cell where both T1 and T3b lock; in at least half of such cells the paired 95% CI of
  OCI(T3b) − OCI(T1) lies above 0, and in none below 0.
- **G4w:** Δmax(λ) = the largest Δ at which T3b locks (none = below the grid); pass if Δmax is non-decreasing in λ and
  higher at λ = 0.5 than at λ = 0.05.

Reported, not gated: y, y_c, OCI and lock fraction for every route and cell (frequency-cluster HHI is not recomputed;
firm-level measures replace it here); exponents α of y and y_c over N; net output (costs 0.02, 0.1; links: T0 intra, T1 as
built, T2 and T3 intra + N, all-to-all N(N − 1)/2); ω_a against the team tempo; T2 against T3b.

## Predictions (before data; pilot-informed, σ 0.25 there)
G4c passes at Δ = 0 and probably 0.1; G4r passes; G4o passes; G4w passes.
