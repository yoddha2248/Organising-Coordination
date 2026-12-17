# PREREG CE1: separating Vimarśa from hub inertia (sealed as S15; D47)

Approved by Ajay on 3 Nov 2026 ("agree with the choices and plan") from CE1_DRAFT.md: ten arms × six regimes, 10 seeds,
gates X1–X6; then CE2, then CE3. Parameters: protocol_ce1.yaml. Design pilot: N70. Derivation: DESIGN.md.

## Substrate and measures
src/mct/centre.py (family c' = w + K_P s, w' = K_I s − ℓ w). Four firms, σ 0.5, firm-tempo spread 0.1, K 3, β 1, dt 0.01,
1000 tu, firm sums recorded every 0.25 tu over the whole run; seeds 700–709 (same draws in every arm of a regime).
Tempo schedules add the same extra tempo to every agent. Per seed: locked (firm-frequency spread < 0.01 and min pairwise
phase-locking ≥ 0.9 on [700, 1000]); OCI and y, y_c on [700, 1000]; imposition = mean over [700, 1000] of w_h r |sin(c − ψ)|;
centre rate = slope of c over [700, 1000]; r dip = min r on (500, 700] (step, ramp). A cell "locks" with ≥ 8 of 10 seeds
locked and "does not lock" with ≤ 2.

## Gates
- **X1 unification (validation):** the hub member against the physical hub (coordination T2) at dt 0.002, 20 tu, seeds
  700–702, stationary regime: max |Δr| < 0.02; the Vimarśa member against coordination T3b at dt 0.01, 30 tu: max |Δr| < 1e-9.
- **X2 memory is necessary, sensing is not:** stationary: P and VL do not lock; H, H10, HP, HO, VC, V, V10 lock; and in
  every regime the locked-seed counts of HO and H differ by ≤ 1.
- **X3 the gain-to-leak wall:** for each leaky arm (H, H10, HO, VL) in each regime (24 cells), the closed form predicts
  lock possible iff leak × team tempo < effective integral gain (per tu, protocol). Where it predicts impossible, the cell
  does not lock; where possible, its locked count is within 2 of HP's in the same regime. Pass if ≥ 90% of cells agree.
- **X4 friction imposes, memory carries:** stationary, paired seed-bootstrap 95% CIs: imposition of H and of H10 each
  exceeds that of V, VC and HP (6 comparisons), and H0 exceeds H.
- **X5 learning speed decides sudden change:** step regime, across H, H10, HP, HO, VC, V, V10: Spearman ρ between mean r dip
  and effective integral gain ≥ 0.7; and r dip of H exceeds that of V (paired CI > 0).
- **X6 identity belongs to the firms:** in every regime with ≥ 2 memory arms that lock, each such arm's mean OCI lies within
  0.05 of their median.

Reported, not gated: all measures for every arm × regime, including H0, P, VL; relock behaviour; centre rate against tempo.

## Predictions (before data; pilot-informed)
X1–X6 pass. Most at risk: X2 for HP (untested in the pilot), X3 in the weak regime (the closed form is necessary, not
sufficient; HP itself may not lock there), X6 in regimes with ringing.
