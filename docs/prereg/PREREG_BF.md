# BF.1, BF.2, BF.5: RA prerequisite tests (sealed S28, D98)

**Scope.** Substrates, measures and code are those of BX.6 (S24): scripts/bx6_lib.py, src/mct/imperfect.py, and the sealed Tier A protocols they read (S14, S15, S17, S18). The new code is the "shared" view kind (tested). Parameters are in protocol_bf.yaml. Pilots used scout seeds 9000–9004 (results/posthoc/ra_prereq_pilot_A.json, _B.json), which are never reused. Where a pilot changed a draft criterion, the change and its reason are stated below.

## BF.1: the coordinator rule (G4c) on a robust cell
**Cell.** T3b, n 256, Δ 0.2, λ 0.3. Seeds 1500–1519.

**Claim tested.** Errors of value leave the rule intact.

**Gates.**
- **BF1a:** under quantize 8, noise 0.6 and bias 0.6 (BX.6's moderate levels), each condition keeps:
  - a locked count ≥ the ideal channel's count − 2;
  - an OCI 95% CI lower bound > 0.05.

  3 of 3 required.
- **BF1b:** BX9b's staleness rule for this cell. Either the holding score is ≥ 0.8 at every age, or Spearman(mean age, score) ≤ −0.7. The ages are ideal, sampled, drop, delay and async at BX.6's levels.

**Reported.** G4c's absolute criterion (locked ≥ 16/20, OCI ≥ 0.1, CI lower bound > 0.05) for every condition.

**Change after pilot.** The draft gated on the absolute criterion. In the pilot the cell locked 4 of 5 under the ideal channel, with identical results under every value kind. An absolute bar at 80% would make BF1a a coin flip about the cell, not a test of the claim. The gate is now relative to the ideal channel, and the absolute criterion is reported.

## BF.2: shared vs uneven staleness at equal mean age
**Arms.** async (each agent refreshes alone) vs shared (the team refreshes together). Both use a Poisson clock of mean interval Δ, so the mean age is equal. Seeds 1600–1619.

**Gates.**
- **BF2a (emergent centre, M1, swinging mosaic b 2.0).** At Δ = 1 and Δ = 2, the paired seed difference (shared − async) in locked fraction has a bootstrap 95% CI lower bound > 0.
- **BF2b (centres of their own: G4c robust, X3 hub H, Z1 top).** A reported contrast, not gated, at Δ = 0.25 and 0.5. Scouting at Δ ≥ 1 found every arm at the floor, which is uninformative.

  The prediction from BX9b is stated as a direction only: the shared arm is no better than async (difference ≤ 0.1). The reading recorded in advance is that for an embodied centre, latency between centre and members dominates whatever its spread.

**Change after pilot.**
- The draft bar for BF2a was "+0.2 at both Δ". The scouting differences were +0.12 at Δ 1 and +0.43 at Δ 2. A fixed magnitude chosen after seeing them would be tuning, so the gate is now the CI of the paired difference, a test of direction.
- For BF2b the ages moved down because Δ ≥ 1 is at the floor.

## BF.5: freshness vs precision at an equal information budget
**Arms.** Quantized round reports at equal bits per tu, where bits per tu = log2(levels) / round interval:
- 4 bits/tu: (0.5 tu, 4 levels), (1, 16), (2, 256), (4, 65536);
- 2 bits/tu: (0.5, 2), (1, 4), (2, 16), (4, 256).

Rules: G4c robust, X3 (score min(H/n, 1 − VL/n)) and Z1 (top locked). Seeds 1700–1719.

**Gates.**
- **BF5a:** at each budget and for each rule, either the score is ≥ 0.8 in every arm, or Spearman(round interval, score) ≤ −0.7.
- **BF5b:** at each budget, in at least 2 of 3 rules, the most frequent arm scores at least the rarest arm + 0.2.

**Change after pilot.** None.

**Kill readings.**
- **BF1 fails:** the essay drops "errors of value are buffered" for the coordinator rule and keeps it for the others (BX9a).
- **BF2a fails:** "a shared board beats private updates" is withdrawn.
- **BF5 fails:** Rule 12's design advice narrows to "don't let information age", and the essay's frequent-coarse sentence is removed.
