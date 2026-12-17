# BX.7 Code-centre: Rule 9 as code coordinating discrete workers — protocol (sealed S21; D82)

Status: approved by Ajay (D82) and sealed as S21 with protocol_bx7.yaml before any run. Informed by the pilot (N113,
results/posthoc/bx7_pilot.json); the sealed run uses fresh seeds. Runner: scripts/bx7_run.py. Model: src/mct/discrete.py, the BX.4
worker model with the code centre c′ = ω_c + w + K_P s, w′ = K_I s − ℓ w on s = Im(z e^{−ic}).

## Question
Does the Tier A lock condition "leak × tempo < gain" (X3, N73) carry over when the centre is plain code and the workers are
discrete? In Tier B this would let the centre be code, with LLMs as workers.

## Closed form (derived for this model before the grid pilot; checked on one cell first)
In a steady state the centre and the team share one pace. The team's mean pace is Ω − K R x and the centre's is
ω_c + G R x, where:
- Ω is the team's natural pace (measured on the board arm);
- x = sin(ψ − c);
- G = K_I/ℓ + K_P/w₂ is the centre's effective gain, with w₂ = 2π/L.

Hence:
- **Lock possible iff Δ < R (K + G)**, with Δ = |Ω − ω_c|. Equivalently, the margin m = R(K + G)/Δ > 1. With K_P = 0
  and K → 0 this is ℓ·Δ < K_I·R, the Tier A wall.
- **Locked pace:** Ω* = Ω − K Δ / (K + G). R cancels. A leaky centre throttles the team by the fraction K/(K + G) of the
  tempo gap. Stronger obedience (larger K) means more throttling. A leak-free centre (G infinite) costs no pace.
- R is taken from the board arm at the same K and tempo step: the team's own coherence, not the centre arm's.

## Pilot (N113, seeds 1–4, L 16, 432 cells)
The wall is real but soft:
- Below m 1, the centre loses most of the team. It keeps a captive core and the rest run at their own pace. The team pace
  slips 0.035–0.22 steps/round from the centre's, and success falls to 0.36–0.46.
- Above m 2, every cell follows its centre (slip ≤ 0.018), and Ω* is exact within 0.015.
- Between 1 and 2 there is a crossover, smeared by worker heterogeneity: workers far from the centre's pace cannot be held.
- With leak 0, pace stays within 0.007 of Ω everywhere.

## Design
- Seeds 1000–1011 (12). N 128; L 8 and 16; ready = round(L/8). Rounds 6000; tempo step at round 2000; window 4000–6000.
- Grid:
  - tempo step 0, 0.1, 0.2, 0.3;
  - centre own pace ω_c 0.5 and 0.4 (Δ varied independently of the step);
  - K 0.2, 0.3, 0.5;
  - leak 0, 0.002, 0.005, 0.01, 0.02, 0.05;
  - K_I 0.001, 0.002, 0.005;
  - K_P 0, 0.05.
- The board arm (no centre) runs at every L, K, step and seed, as the reference for Ω and R.
- Slip = |team pace − centre pace|, mean over seeds. Cells with Δ < 0.05 are not classified.

## Gates (replace the BX10 draft)
- **BX10a, the wall carries over:** among classified cells with m < 1 (predicted impossible) or m > 2 (predicted
  possible), at least 90% agree. Agreement means slip > 0.03 for m < 1 and slip ≤ 0.02 for m > 2. The 90% is X3's rule.
  Cells with 1 ≤ m ≤ 2 are reported as the crossover, not gated.
- **BX10b, the throttle law:** in every cell with m > 2, |team pace − Ω*| ≤ 0.02. Also, in every cell with leak 0, team
  pace is within 0.01 of Ω.
- Reported, not gated:
  - Spearman of m against slip and success, within each K and L;
  - the captive-core state below the wall (r, success, centre pace);
  - throughput cost against K/(K + G).

The thresholds 1, 2, 0.03 and 0.02 are informed by the pilot and declared here. The ω_c 0.4 and L 8 arms are new and were
not piloted.
