# BX.5 Prediction-first seal — protocol for BX.5a (sealed S22; D86)

Status: the split was approved by Ajay (D86). BX.5a is sealed as S22 with protocol_bx5.yaml before it runs; runner scripts/bx5_run.py.
Its output, the prediction table, is sealed in turn (S23) before any Tier B run. Informed by the pilot (N115).

## Why two parts
G6 scores Tier A's predicted coordination exponent against Tier B's measured α_B. The predicted α depends on where a
team's advantage comes from: parallel time, specialization, or a per-agent context limit. D65 requires TB0 to declare
and seal that source before any run. Until TB0.1 fixes the Tier B dictionary column and the value source, an α table
would be a guess about a task that does not exist yet. BX.5 is therefore split:

- **BX.5a (now): coordination predictions that do not depend on the value source.** These are signed differences
  between Tier B cells that differ in one factor: channel refresh and semantics, organization and centre type, grain and
  topology. They are computed with the Tier A½ model (BX.4/BX.7) at Tier B's team sizes. Only directions that hold at
  every coupling scale are sealed, because Tier B's coupling scale is unknown.
- **BX.5b (after TB0.1): the α_B prediction table for G6 and G6n.** It covers the matched grid N × channel × diversity ×
  organization at Tier B's N and is sealed before any Tier B data, as preconditions (d) and (e) require.

Gate BX8 applies to both. Each table's seal must predate the first Tier B run that it predicts, checked by commit order.

## BX.5a design
- Model: src/mct/discrete.py. Workers hurry or wait on what they see. A shared board shows the team's mean cycle phase,
  or each worker sees its neighbours. Views are refreshed with probability b per round and are either held or dropped
  (hold or zero semantics, BX.3). The code centre is c′ = ω_c + w + K_P s, w′ = K_I s − ℓ w (BX.7).
- Team sizes N 2, 4, 8 (L1) and 16 (L2). Coupling scales K 0.15, 0.3, 0.6, spanning the threshold at these N, because
  Tier B's coupling per message is unknown.
- Seeds 1100–1199 (100, fresh). Rounds 4000, window 2000–4000. The tempo step (a task change, +0.2) is at round 1000.
- Base cell: L 16, b 1, hold, shared board, no centre, no tempo step.
- Families (cells differ from the base only as listed):
  - channel: b ∈ {1, 0.5, 0.25} × {hold, zero};
  - grain: L ∈ {8, 16};
  - topology: board or neighbours;
  - centre under a task change: none, reactive (K_P 0.05), pace-tracking (K_P 0.05, K_I 0.002, leak 0),
    leaky pace-tracking (leak 0.01).
- Measures: handoff success, throughput (successful handoffs per worker per cycle), r_B(loc).
- A pairwise direction is **sealed as a prediction** if, at each N, the paired difference over seeds is beyond 2 SE in
  the same sign at all three coupling scales. Otherwise it is recorded as "no prediction (scale-dependent)".
- Each sealed direction records:
  - the mid-scale magnitude;
  - its range over the scales;
  - the naive channel-only ranking's verdict on the same pair: more refresh is better, and semantics and organization
    carry no information.

  Pairs where the physics and the naive ranking disagree, or where the naive ranking makes no prediction, are tagged
  **G6n-informative**.

## Pilot findings (N115; seeds 0–39, N 2, 4, 8)
- Channel: 52 of 60 directions are robust.
  - Holding the last view beats going alone without news at every refresh rate and N.
  - At N 2, holding at a quarter refresh beats going alone at half refresh. This contradicts the naive ranking.
- Centre under a task change: 27 of 36 directions are robust.
  - Pace-tracking beats reactive in success and throughput at every N.
  - A reactive centre gives less throughput than no centre at all (−15% to −30%), at every N and scale.
  - Leaky pace-tracking falls between the two.
- Grain: 0 of 6 directions are robust. The discreteness law sets thresholds at large N; at N ≤ 8 its sign depends on the
  scale, so no prediction.
- Topology: 4 of 6 directions are robust, with neighbours beating the board at N 2–4. This is partly a model artefact:
  the board's mean includes the worker's own phase, which dilutes its pull by (N − 1)/N at small N. It is not sealed;
  the topology family is run and reported only, and Tier B's board semantics (does an agent read its own entries?) is
  fixed in TB0.

## Gates
- **BX8 (from D60), the predictions are sealed first:** the BX.5a table, and later the BX.5b table, is committed and
  sealed before any Tier B run of the cells it predicts (commit order).
- **TBd, a Tier B gate proposed for the registry at TB0.5:** among the sealed directions, at least 75% are confirmed at L1
  in their sealed sign (paired CI) and at least 60% of the G6n-informative ones are confirmed. Its level is fixed at
  TB0.5 with a power analysis.
