# PL12: the bounded phase on a finer grid (sealed S29, D102)

**Question.** At the higher link cost (0.1), PL9 found the band between solo work and unbounded scale crossed within one coupling step of 0.125 (N125). Is there a robustly bounded coupling inside that band when the grid is twice as fine, or is the band narrower still?

**Substrate and measures.** As P2.1F part 1 (S12) and PL9 (S27), using the measures of scripts/p2_run.py unchanged. σ_ω = 0.5. The coupling grid is K/σ ∈ {2.0, 2.125, 2.25, 2.375, 2.5, 2.625, 2.75}, i.e. K = 1.0 to 1.375 in steps of 0.0625. N ∈ {16, 32, 64, 128, 256}. Seeds 1800–1839 (40, fresh). Costs 0.02 and 0.1.

**Gates.**
- **PL12a (primary).** At cost 0.1, at least one K on this grid is bounded with bootstrap robustness ≥ 0.90 (2000 draws, resampling seeds per N).
- **PL12b (reported).** For each cost, the robust bounded band on this grid: its lowest K, its highest K, and its width. Also the best team size at each bounded K.

**Kill reading.** If PL12a fails, then at cost 0.1 the bounded band, if it exists, is narrower than 0.0625 in K (about 5% of K_c). The paper then states that at dear links the Coasean ceiling is not resolvable from the abrupt transition at this resolution. No further refinement is planned.
