# BX.4 Tier A½: discrete workers on a pipeline — protocol (sealed S20; D79)

Status: approved by Ajay (D79) and sealed as S20 with protocol_bx4.yaml before any run. Informed by the pilot (N111,
results/posthoc/bx4_pilot.json); the sealed run uses fresh seeds. Runner: scripts/bx4_run.py. Model: src/mct/discrete.py (tests/test_discrete.py).

## Question
Do the Tier A results survive when phases become discrete steps of a work cycle and coupling becomes a message turned
into an action (hurry or wait)? Specifically: the threshold (T1), the pace-tracking centre (T4, Rule 9), and whether a
coherence score r_B predicts the thing a pipeline cares about, successful handoffs.

## Model (fixed)
- N workers in a pipeline ring; worker i hands each finished unit to i+1. Cycle of L steps (claim, work, hand off);
  phase θ = 2πk/L. Rounds.
- Each round a worker steps forward with probability clip(p_i + u, 0, 1): p_i its own speed (truncated Lorentzian,
  p0 0.5, half-width 0.05, in [0.05, 0.95]); u = K Im(view·e^{−iθ}) its reaction to what it sees (hurry if behind, wait if
  ahead). At most one step per round.
- View: "board" (team's mean cycle phase), "ring" (its two pipeline neighbours) or a code centre's phase. A fresh view
  each round with probability b, otherwise the last view is held.
- Centre: c′ = ω_c + w + K_P s, w′ = K_I s − ℓ w on s = Im(z e^{−ic}) (Rule 9); K_I = 0 is reactive. Workers and centre
  see each other in the same round (fixed after the pilot found a one-round lead that biased pace; N111).
- Handoff succeeds if the receiver is within `ready` steps of claiming (ready = L/8, chance ≈ 1/4 to 3/8).
- Closed-form prediction: K_c = 2/(π g(0)) + 2π p0(1−p0)/L (Kuramoto with the truncated speed density, plus the phase
  diffusion of discrete Bernoulli steps).

## Design
- Seeds 900–911 (12). Rounds 6000, window 3000–6000 (threshold, r_B); tempo step at round 2000, window 4000–6000 (centre).
- Part 1, threshold: N 128, 256; L 4, 8, 16, 32; board, b 1; K 0–0.9 step 0.025.
- Part 2, centre: N 128, L 16, ready 2; K 0.3, 0.5; tempo step +0.1, +0.2, +0.3 (and 0 as a control); centres: board
  (reference), reactive K_P 0.05 and 0.2, pace-tracking K_P 0.05 K_I 0.002 with leak 0, 0.005, 0.02.
- Part 3, r_B: N 128, L 16, ready 2; topology board and ring; b 1, 0.3, 0.1; K 0.1, 0.2, 0.3, 0.4, 0.6, 0.8, 1.0.
- Part 4 (cross-check of BX.3, reported, not gated): N 128, L 8 and 16, board with b 1, 0.5, 0.3, 0.2, 0.1 (hold);
  K(r = 0.3) against tempo × mean view age, tempo = 2π p0/L rad per round, mean age (1 − b)/b rounds.

## Gates (replace the BX7 draft)
- **BX7a, the threshold survives discreteness:** for every N and L, K(r = 0.3)/K_pred in [0.85, 1.15]; and K(r = 0.3)
  strictly decreasing in L at each N. (Pilot: 0.94–1.02; the level 0.3 was chosen from the pilot, declared here.)
- **BX7b, the pace-tracking centre survives:** at tempo steps +0.2 and +0.3 and both K, (i) the leak-0 pace-tracker's
  handoff success exceeds every reactive centre's (bootstrap 95% CI of the difference above 0, over seeds); (ii) its
  pace is within 0.02 of the new natural pace; (iii) success falls with leak (leak 0 > 0.005 > 0.02, mean over seeds).
  (Pilot: +0.3, K 0.3: 0.83 vs 0.55/0.72; pace 0.80 vs reactive 0.64/0.69.)
- **BX7c, a coherence score predicts handoffs:** Spearman(score, handoff success) ≥ 0.8 pooled over both topologies,
  every b and K, and ≥ 0.8 within each topology. The score tested is decided by Ajay (see the open choice below).

## Coherence score (Ajay, D79; amends D61)
r_B primary is alignment along the work graph: r_B(loc) = ⟨cos(θ_receiver − θ_sender)⟩ over handoff edges, averaged
over rounds. Global cycle-phase coherence r_B(a) = |⟨e^{iθ}⟩| is kept as a secondary score (on a shared board the two
coincide up to r²). BX7c tests r_B(loc); r_B(a) and state agreement r_B(b) are reported.
