# BX.1 Scale and shape replication — protocol (sealed S25; D90)

Status: approved by Ajay (D90) and sealed as S25 with its protocol yaml before any run. Design: docs/studies/bridge/DESIGN_BX6_BX1_BX2.md (D88). Parameters and code:
docs/studies/bridge/protocol_bx1.yaml; scripts/bx1_lib.py, scripts/bx1_run.py. Pilot: N118. Fresh seeds.

## Shared principles
- **Fresh seeds** for every study, distinct from every earlier seal.
- **Defaults unchanged.** Every new option in the models defaults to the old behaviour. One sealed cell from each
  affected earlier study is rerun with the new code and must match its stored values bit for bit (tests added).
- **One factor at a time, plus one combined cell.** A full factorial would cost hours per study and is not needed to
  answer the question. Each change is applied alone to the original substrate, then all together. A **base** condition
  reruns the original substrate on the new seeds, so a failure under a change can be attributed to the change.
- **Pass means every condition passes**, and the gate records which conditions fail and how. A failure is a scope
  limit that R4 must state, not something to tune away.

## BX.1 Scale and shape replication (gates BX1, BX2, BX3)

### Conditions (one factor at a time from the original substrate, plus all combined)
| Condition | CE3 (nested) | DM1 (mosaic) |
|---|---|---|
| base | m 4, n 128, all-to-all inside firms, second order | N 256, mean field, second order |
| firms | m 8, n 256 (firm size 32 kept) | — |
| size | m 4, n 1024 | N 1024 |
| sparse | inside firms, random graph of mean degree 8 at matched total weight | each agent reads the centroid of 8 random others (local emergent centre) |
| first order | overdamped (no momentum) | overdamped |
| combined | m 8, n 1024, sparse, first order | N 1024, sparse, first order |

Roles at m 8 keep CE3's span: aligned 0.9·k/7 rad (k 0–7), reversed the negative.

### Gates (sealed Tier A criteria, re-asked in every condition)
- **BX1 (Z1 and Z3):** Z1 as sealed: some κ ∈ {1, 2, 4} where the top locks ≥ 8/10 with OCI above flat (paired CI) and
  y_c ≥ 0.95 flat. Z3 as sealed: at κ 2 and 4, aligned and reversed, the median |role shift − assigned| ≤ 0.3 rad, and
  y_c within 5% across role sets.
- **BX2 (Z4):** a +1 tempo shock on firm 0 at 500 tu. Every other firm stays locked (≥ 8/10) under flat, top κ 1 and
  top κ 2, and contagion top − flat has CI < 0 at κ 1 and 2.
- **BX3 (M1 and M4):** M1 as sealed: the largest rms offset held (locked ≥ 0.9) is larger for swinging than frozen, at
  every noise D ∈ {0.05, 0.15, 0.3}. M4 as sealed: frozen s 1.2, D 0 and 0.05: two-part centre locked ≥ 0.8, centroid ≤ 0.4.
- Each gate passes if it holds in **every** condition. The per-condition table is the scope statement for R4.
- Seeds 1300–1309. Cost: n 1024 is about 25 s per seed per 1000 tu (measured). About 3–5 h on two cores.

## Pilot (N118; seeds 31–33; CE3 flat vs top κ 2 and κ 2 aligned roles; DM1 four cells)
| Condition | flat locked, OCI | top locked, OCI | y_c ratio | roles median error | top cell, s (3 seeds) |
|---|---|---|---|---|---|
| base | 3, 0.09 | 3, 0.25 | 0.992 | 0.12 | 21 |
| firms (m 8, n 256) | 2, 0.35 | 2, 0.64 | 0.994 | 0.001 | 29 |
| size (n 1024) | 3, 0.05 | 3, 0.13 | 1.004 | 0.0002 | 77 |
| sparse (degree 8) | 3, 0.08 | 3, 0.20 | 1.008 | 0.0004 | 16 |
| first order | 3, 0.13 | 3, 0.29 | 0.999 | 0.0008 | 12 |
| combined | 3, 0.37 | 3, 0.69 | 0.999 | 0.001 | 44 |

DM1 (locked; rms):

| Condition | swinging b 2 | frozen s 0.6 | M4 centroid | M4 two-part |
|---|---|---|---|---|
| base | 1.00; 1.05 | 0.95; 0.54 | 0.01 | 0.79 |
| size | 1.00; 1.05 | 0.95; 0.54 | 0.01 | 0.81 |
| sparse | 0.98; 1.12 | 0.93; 0.59 | 0.01 | 0.79 |
| first order | 1.00; 1.05 | 0.95; 0.51 | 0.01 | 0.81 |
| combined | 0.98; 1.12 | 0.94; 0.55 | 0.01 | 0.82 |

Notes:
- **M4's margin is thin on new seeds** (two-part 0.79–0.82 against the 0.8 bar, base included). BX3 may therefore fail
  on M4 from seed noise alone. A failure is attributed to a change only where the base condition passes; if the base
  fails, the report is "M4 not replicated on new seeds".
- With 8 firms, offsets grow sharply (OCI 0.64–0.69) and one seed in three did not lock.
- Cost: the n 1024 cells take about 25 s per seed, so about 1.5 h on two cores.
