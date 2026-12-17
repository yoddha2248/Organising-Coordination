# BX.2 DM2: the drag law and a balanced centre — protocol (sealed S26; D90)

Status: approved by Ajay (D90) and sealed as S26 with its protocol yaml before any run. Design: docs/studies/bridge/DESIGN_BX6_BX1_BX2.md (D88). Parameters and code:
docs/studies/bridge/protocol_bx2.yaml; scripts/bx2_lib.py, scripts/bx2_run.py. Pilot: N119. Fresh seeds.

## Shared principles
- **Fresh seeds** for every study, distinct from every earlier seal.
- **Defaults unchanged.** Every new option in the models defaults to the old behaviour. One sealed cell from each
  affected earlier study is rerun with the new code and must match its stored values bit for bit (tests added).
- **One factor at a time, plus one combined cell.** A full factorial would cost hours per study and is not needed to
  answer the question. Each change is applied alone to the original substrate, then all together. A **base** condition
  reruns the original substrate on the new seeds, so a failure under a change can be attributed to the change.
- **Pass means every condition passes**, and the gate records which conditions fail and how. A failure is a scope
  limit that R4 must state, not something to tune away.

## BX.2 DM2: a centre that keeps the swinging mosaic balanced (gates BX4a, BX4b, BX5; revised after the pilot, N119)

### What the pilot found
Under DM1's two-part centre the swinging mosaic tips. 68–96% of members sit on one side of the centre instead of 50%,
and the members whose preferred place is on the other side spend half their time on the wrong side.

The first idea was that the centre reads the team wrongly. Three readings were tried, and none helped:
- the two-place axis (doubled angle). It points perpendicular when the places are more than 90° apart, and tips the team
  completely;
- each member against its nearest place. A team sitting entirely in one place reads as balanced;
- each member against its assigned place (roles).

The cause is the centre's friction. The two-part centre's body has friction β_c and is pulled along by its anchor with
stiffness γK. To move at the team's tempo it needs a force β_c × tempo. When the anchor cannot supply that, the team
must push, and a team pushes by leaning to one side. The tip is set by the **drag ratio ρ = β_c · tempo / (γ K)**:

| Route | Settings | ρ | Share of members on one side |
|---|---|---|---|
| DM1 two-part centre | default | 1 | 0.72–0.94 |
| stiffer anchor | γ doubled, ×4, ×8 | 0.5, 0.25, 0.125 | 0.61–0.68, 0.56–0.57, 0.53 |
| less friction | β_c 0.25, 0 | 0.25, 0 | 0.54–0.59, 0.49–0.52 |
| slower team | tempo 0.5 | 0.5 | 0.58–0.69, as the stiffer anchor at the same ρ |
| faster team | tempo 2 | 2 | 1.00 |

A low-drag centre still holds frozen diversity past DM1's cliff, as well as or better than DM1's centre (frozen
s 1.2: locked 0.84–0.86 against 0.80). This is Rule 9's wall in another form. A centre that cannot carry the team's
tempo on its own makes the team carry it: in BX.7 the team lost pace, and here the mosaic loses its balance.

### The design
- Arms:
  - the emergent centroid;
  - DM1's two-part centre (ρ 1);
  - stiffer anchors (ρ 0.5, 0.25, 0.125);
  - less friction (ρ 0.25, 0);
  - a slower and a faster team (ρ 0.5, 2).

  Equal ρ is reached by different routes, so the law can be tested for collapse.
- Grid: swinging b ∈ {1.5, 2, 2.5, 3}, D ∈ {0.05, 0.15, 0.3}, τ 0.1, N 256. A full scramble at 400 tu.
- Reported cells: frozen s 1.2, D 0.05 per arm (does the low-drag centre still remove the cliff).

### Gates
- **BX4a, the drag law:**
  - the imbalance |share on one side − 0.5| ranks with ρ, Spearman ≥ 0.8 pooled over cells;
  - at equal ρ, different routes give the same imbalance within 0.05: stiffer anchor vs slower team at ρ 0.5, and stiffer
    anchor vs less friction at ρ 0.25.
- **BX4b, a balanced centre:** the low-drag centres (β_c 0; γ ×8) keep the mosaic within 0.5 ± 0.1 and locked ≥ 0.9 in
  every (b, D) cell.
- **BX5, return to structure:** after the scramble, the team returns within 200 tu to a two-place structure in ≥ 90% of
  seeds, across all arms and cells. Returning means:
  - ≥ 90% of members make no net slip over 50 tu;
  - the share of members near one of the two places is at least 0.9 × its pre-scramble value.

  Any arrangement of sides counts. This repairs the instrument behind gate V's failure (N97). The pilot's first version
  of this measure counted members sitting still at random phases as structured, so it was tightened.
- Seeds 1400–1409. Cost: about 1 h.

## Pilot (N119; seeds 21–23 for the readings; 21–22 for the drag tests)
The readings and the drag tests are described in the design above. Return to structure: every seed in every arm
returned within 5–10 tu of the full scramble under the tightened measure, so BX5 is expected to pass. Its purpose is to
fix the instrument that failed V (N97), not to discover a new effect.
