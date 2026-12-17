# PREREG CE2: the self-model's own centre under contraction, with CE1 follow-ups (sealed as S16; D50)

Approved by Ajay on 3 Nov 2026 from CE2_DRAFT.md: (1) design accepted; (2) friction kept on Ω, with frictionless Ω as a
control (arms HB0, SR0; gate Y6); (3) skill update proposed after CE2. Also sealed here: two follow-ups to CE1's narrow
failures, testing the mechanisms they exposed (X4 and X6 stay recorded as failed): X4F and X6F. Parameters:
protocol_ce2.yaml. Pilots: N78. Code: src/mct/centre.py (body, anchor, agenda ramp, observation bias; tests).

## Substrate
N 128, four firms, σ 0.5, firm-tempo spread 0.1, K 3, share 0.3 (G = λK(N − 1)/2), β 1, dt 0.01, team tempo 1, firm sums
every 0.25 tu, seeds 800–809 (same draws in every arm and block). Ω: mass 1, friction 1 (0 in HB0, SR0). Anchor coupling
γ in units of G. Members driving the anchor: inert, phase-only (η 0.02), rhythm (η 0.02, k_i 0.01), rhythm ×10.

## Blocks
- **A agenda:** torque dw on Ω, 0 until 300 tu, linear to target by 500, hold to 800, linear to 0 by 900, run to 1200.
  Targets 0, 10, 20, 30, 40, 50, 60, 80; arms HB, HB0, SR25, SR, SR100, SR0, SR10.
- **B rest frame:** dw 0, 1000 tu, window [700, 1000]; HB, S0, SP, SR, SR10.
- **C misperception:** bias δ 0, 0.1, 0.3; 1000 tu; SR, SR10, V10.
- **D1 drag and jitter (X4F):** CE1 stationary regime, CE1 arms H, H10, HP, H0, V, VC, V10, seeds 800–809.
- **D2 strain (X6F):** CE1 substrate at team tempo 1, 2, 3, 4, 5; arms H, H10, V10.

## Measures (per seed)
Centre slips: |unwrapped (Ω − ψ)| change over a window / 2π; held = slips < 0.5 in [600, 800]. Team tempo: slope of the
unwrapped team phase ψ. Tempo shift (A): hold-window tempo minus the same seed's target-0 tempo, same arm. Returned:
slips < 0.5 in [1000, 1200] and mean r on [1100, 1200] within 10% of r on [200, 300]. Imposition: mean w_h r |sin(Ω − ψ)|;
drag: |mean w_h r sin(Ω − ψ)|; jitter: standard deviation of w_h r sin(Ω − ψ) (window). Locked, OCI as CE1. Centre lag
fraction (D2): |team tempo − centre rate| / team tempo. A cell holds or locks with ≥ 8 of 10 seeds.

## Gates
- **Y1 the reflection shields the team:** for every target where HB and SR both hold, SR's tempo shift is smaller (paired
  95% CI upper < 0; at least one such target). For each γ arm (SR25, SR, SR100), the ratio of its mean shift to HB's,
  averaged over targets where both hold, lies within 30% of G r̄/(G r̄ + γ) (r̄ = that arm's mean hold r).
- **Y2 the reflection raises the wall:** wall = largest target such that it and every smaller target hold. Wall of each
  SR arm > wall of HB; wall non-decreasing from SR25 to SR to SR100 and SR100's > SR25's.
- **Y3 return after easing:** every friction arm (HB, SR25, SR, SR100, SR10) at every target returns in ≥ 9/10 seeds.
- **Y4 the reflection needs rhythm-tracking:** block B, paired CIs: imposition S0 > HB, SP > HB, HB > SR.
- **Y5 the body buffers misperception:** block C, δ 0.1 and 0.3: SR's tempo shift (vs δ 0, same arm) and imposition are
  smaller than V10's (paired CIs).
- **Y6 frictionless control:** HB0 and SR0 pooled: of the seeds that do not hold during the hold window (needs ≥ 5),
  ≤ 10% return.
- **X4F friction drags, gain jitters:** D1: drag of H and of H10 exceeds HP's (paired CIs); HP's jitter within 25% of H's;
  V's and V10's jitter below H's (paired CIs).
- **X6F offsets widen with the centre's lag:** D2, over cells that lock: Spearman ρ(mean centre lag fraction, mean OCI)
  ≥ 0.6; and among locked arms with lag fraction < 0.02 at the same tempo, OCI within 0.05 of each other.

## Predictions (before data; pilot-informed)
Y1–Y6 pass. X4F passes (friction gives drag, gain gives jitter). X6F open: the pilot did not measure lag directly.
