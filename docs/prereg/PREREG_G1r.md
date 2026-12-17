# G1r: remedy control for G1 (pre-registration, sealed as S10)

Written 2026-11-02 after G1 was graded (D30). Sealed before the new surrogate is computed. Thresholds: S1 (unchanged).
Parameters in `docs/prereg/protocol_g1r.yaml`; code `scripts/p1_run.py g1r`.

## Why a remedy
G1 passed as sealed, but its control failed in a way the data exposed: at K ≥ 1.5, where per-agent output scales as N
(α ≈ 1), the time-shift surrogate also showed α = 0.46–0.89. The locked cluster's frequency is close to zero, so
shifting an agent's trajectory in time hardly changes its phase; the surrogate did not break cross-agent alignment and
is not a valid null there. The sealed rule was met only at K = 0.5 (α = 0.06). G1's formal pass stands in the record,
but the convex claim needs a valid control.

## The corrected null: cross-run surrogate
Rerun the identical P1 grid (same substrate, seeds, window; S9 settings), recording each agent's phase every 1 tu over
the window. Surrogate team for seed s: agent i's trajectory is taken from run (s + i) mod 20 at the same N and K, so
every agent keeps its own frequency and its own dynamics (including being locked within its own run), but agents come
from independent runs whose clusters settle at independent random phases. Real and surrogate y = N⟨r²⟩ are both
computed from the 1 tu samples. α and its CI exactly as in P1 (5000 seed-resampling draws).

## Gate
| Gate | Pass if |
| --- | --- |
| G1r | at least one K with α's 95% CI lower bound > 0 **and** the cross-run surrogate's α CI including 0, **and** that K has α ≥ 0.5 (so the pass cannot rest on a marginal effect like K = 0.5's α = 0.06) |

Reported: α and surrogate α at every K; the real α should reproduce P1's (same seeds; only the sampling interval differs).

## Note on the threshold added here
"α ≥ 0.5" is new. It is added because the first pass rested on a negligible effect; it is chosen before computing the
new surrogate and is half the coherent-superposition limit α = 1.
