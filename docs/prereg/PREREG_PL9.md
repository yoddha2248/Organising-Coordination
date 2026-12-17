# PL9: the bounded phase with enough seeds (sealed S27, D98)

**Question.** Is the bounded phase of P2.1 (a best team size below the threshold, the Coasean ceiling) robust when measured with enough seeds, at the two cells where pooled data placed it?

**Substrate and measures.** As P2.1F (S12): protocol_p2_1f.yaml part 1, with the measures of scripts/p2_run.py unchanged. The only changes are the seeds (1400–1439, 40 fresh) and the output folder (results/studies/ra/pl9).

**Gates.**
- **PL9a (primary).** Bounded phase with bootstrap robustness ≥ 0.90 (2000 draws, resampling seeds per N) at both:
  - K = 1.0, cost 0.02;
  - K = 1.125, cost 0.1.

  Both cells must pass.
- **PL9b.** G2c as sealed in S12, applied to these runs.

**Reported.**
- Best team size per bounded cell, and its trend towards K_c.
- K_c from these runs.
- Robustness at every cell.

**Kill reading.** If PL9a fails with 40 seeds, the companion paper states the bounded phase as an average property only. The essay's Coasean sentence then rests on the staleness route and on the per-link cost's solo and unbounded phases, which are robust.
