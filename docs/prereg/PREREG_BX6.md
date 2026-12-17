# BX.6 Rule-robustness battery — protocol (sealed S24; D90)

Status: approved by Ajay (D90) and sealed as S24 with its protocol yaml before any run. Design: docs/studies/bridge/DESIGN_BX6_BX1_BX2.md (D88). Parameters and code:
docs/studies/bridge/protocol_bx6.yaml; src/mct/imperfect.py; scripts/bx6_lib.py, scripts/bx6_run.py. Pilot: N117. Fresh seeds.

## Shared principles
- **Fresh seeds** for every study, distinct from every earlier seal.
- **Defaults unchanged.** Every new option in the models defaults to the old behaviour. One sealed cell from each
  affected earlier study is rerun with the new code and must match its stored values bit for bit (tests added).
- **One factor at a time, plus one combined cell.** A full factorial would cost hours per study and is not needed to
  answer the question. Each change is applied alone to the original substrate, then all together. A **base** condition
  reruns the original substrate on the new seeds, so a failure under a change can be attributed to the change.
- **Pass means every condition passes**, and the gate records which conditions fail and how. A failure is a scope
  limit that R4 must state, not something to tune away.

## BX.6 Rule-robustness battery (gate BX9)

### The imperfections
They act on two channels, matching what Tier B agents do.
- **Reports** (agent → centre): what a centre reads of its agents. Under any report imperfection, reports are taken in
  rounds, as Tier B's are. Each agent's report is refreshed every round (0.5 tu, the Vimarśa sampling interval), and the
  centre acts on the latest report table, both for its rhythm reading and for its body's torque.

  | Imperfection | Mild | Moderate (sealed level) | Severe |
  |---|---|---|---|
  | quantized (L levels per cycle) | 16 | 8 | 4 |
  | noisy (Gaussian, rad, fresh each round) | 0.3 | 0.6 | 1.0 |
  | biased (25% of agents, persistent, rad) | 0.3 | 0.6 | 1.0 |
  | dropped (report lost, last one held) | 0.25 | 0.5 | 0.75 |
  | late (delay, tu) | 0.5 | 1 | 2 |

- **Views** (centre → agent): what an agent sees of its centre.

  | Imperfection | Mild | Moderate (sealed level) | Severe |
  |---|---|---|---|
  | asynchronous (each agent refreshes its copy of the centre's phase at random times, mean interval Δ tu; holds between) | 0.5 | 1 | 2 |

  For the emergent centre of DM1 (the centroid), reports are how the centroid is formed (a board of reported phases), and
  views are each agent's copy of it.
- **Two clean references:** continuous reports (the original model) and round reports with no other imperfection
  ("sampled"). The cost of sampling itself is reported, not gated.

### The rule contrasts (each on its original substrate)
| Rule | Sealed Tier A gate | Contrast re-asked | Model |
|---|---|---|---|
| Rule 9, the centre coordinates without merging | G4c | rhythm-tracking coordinator (T3b), n 256, Δ 0.1, λ 0.3: firms locked ≥ 8/10 and OCI ≥ 0.1 with CI lower > 0.05 | coordination.py |
| Rule 9, the wall | X3 | stationary regime: the allowed leaky hub H locks ≥ 8/10; the forbidden leaky Vimarśa VL locks ≤ 2/10 | centre.py |
| Rule 11, nesting keeps identity | Z1 | top κ 2 vs flat: top locked ≥ 8/10, OCI(top) − OCI(flat) CI > 0, y_c ratio ≥ 0.95 | nested.py, centre.py |
| Rule 11, containment | Z4 | firm 0 tempo +1 at 500 tu: the others stay locked (≥ 8/10) under top κ 2 and flat; contagion top − flat CI < 0 | nested.py, centre.py |
| DM1, swinging difference holds | M1 | centroid, N 256: the swinging mosaic (b 2, τ 0.1, D 0.15) stays structured (locked fraction ≥ 0.9) while the frozen mosaic of similar spread (s 1.05) does not | mosaic.py |

### Gates BX9a and BX9b (revised after the pilot, N117)
The pilot splits the imperfections into two families that behave differently. Imperfections of **value** (coarse,
noisy, biased reports) leave every rule intact. Imperfections of **time** (reports in rounds, dropped, late; stale
views) break the centres, and they do it in the way BX.3's staleness law predicts: by the age of the information
times the team's tempo. A single "90% hold" bar would mix the two and would mostly measure where the moderate time
level happens to sit. The gate is therefore in two parts.
- **BX9a (value):** at the moderate level, the 5 rules × 3 value imperfections = 15 contrasts hold as written in at
  least 14 of 15 cases.
- **BX9b (time, the staleness law):** each rule has a holding score: the share of seeds meeting its lock condition.
  - G4c: firms locked.
  - X3: the smaller of H locked and VL not locked.
  - Z1: top locked.
  - Z4: the smaller of the two others-locked shares.
  - M1: the b 2 swinging mosaic's locked fraction.

  Across sampled, dropped, late and stale (all levels, plus ideal at age 0), the score must fall with the mean age a of
  the information. Spearman(a, score) ≤ −0.7 for every rule whose score falls below 0.8 somewhere. A rule whose score stays at or
  above 0.8 at every age holds throughout and passes. Mean ages:

  | Condition | Mean age a |
  |---|---|
  | rounds | 0.25 |
  | drop q | 0.25 + 0.5 q/(1 − q) |
  | delay τ | τ + 0.25 |
  | stale view Δ | Δ |

  Tempo is 1 in every substrate, so a is also the phase lag in radians.
- **Reported, not gated:**
  - the age at which each rule first fails, in phase units;
  - the cost of reporting in rounds;
  - whether scores at matched age agree across drop, delay and stale views (the collapse BX.3 found).

## Pilot (N117; seeds 11–14, moderate level only)
| Rule | ideal | rounds | coarse | noisy | biased | dropped | late | stale view |
|---|---|---|---|---|---|---|---|---|
| G4c coordinator | 4/4 | 4/4 | 4/4 | 4/4 | 4/4 | 3/4 | 1/4 | 1/4 |
| X3 wall (H locked; VL 0/4 everywhere) | 4/4 | 3/4 | 3/4 | 3/4 | 4/4 | 3/4 | 1/4 | 1/4 |
| Z1 nesting (top locked) | 4/4 | 3/4 | 3/4 | 3/4 | 4/4 | 3/4 | 1/4 | 1/4 |
| Z4 containment (others locked; top − flat CI) | 4, 4 (CI incl. 0) | pass | pass | pass | pass | 4, 3 | 2, 2 | 2, 2 |
| M1 swinging vs frozen (rms held) | 1.23 vs 0.55 | 1.23 vs 0.62 | 1.23 vs 0.48 | 1.22 vs 0.58 | 1.23 vs 0.62 | 1.22 vs 0.63 | 1.22 vs 0.55 | none held ≥ 0.9 |

Under every imperfection, OCI stays above flat and the y_c ratio stays within 0.96–1.01. What breaks is lock, not
identity. Under stale views of the centroid, nothing reaches the 0.9 structured bar, but swinging still beats frozen at
matched spread (b 1.5: locked 0.86 at rms 0.82; frozen s 0.45: 0.67 at rms 0.80). Two design fixes came from the pilot:
- the mosaic's structure is now measured against the true centre, not each agent's held view;
- the gate was split into value (BX9a) and time (BX9b).
