# PREREG CE3: nested centres and assigned roles (sealed as S17; D53)

Approved by Ajay on 3 Nov 2026 ("Seen. Agreed... proceed") from CE3_DRAFT.md. Readings of the open choices: design and
gates as drafted; Z3's precision test on the small role sets (aligned, reversed), quarter roles checked for output only;
no extra misperception block. Parameters: protocol_ce3.yaml. Pilots: N88. Code: src/mct/nested.py (tests), flat
reference src/mct/centre.py.

## Substrate
N 128, four firms of 32 (label i mod 4), σ 0.5, firm tempos 1 + 0.1·(−1.5, −0.5, 0.5, 1.5), K 3, agent-centre share 0.3,
β 1, dt 0.01, 1000 tu, record every 0.25 tu, seeds 900–909 (same draws in every arm). Every centre is the two-part centre:
Ω body (mass 1, friction 1) + anchor with rhythm-tracking Vimarśa (η 0.2, k_i 0.1, every 0.5 tu). Firm anchors γ_f = 0.5 G_f;
top anchor γ_T = 0.5 · 4κ; flat centre anchor 0.5 G (G = summed agent coupling). κ in units of G_f.

## Blocks
A architecture: flat; separate; top and peer at κ 0.5, 1, 2, 4. B roles: top at κ 1, 2, 4 with role sets none, aligned,
reversed, quarter. C local shock: firm 0 tempo +1 from t 500 for flat, top κ 1, 2, peer κ 1, 2 (paired with the A cells).
D agenda: torque on the flat body or on Ω_T, 0 until 300, linear to target by 500, held to 800, 0 after; targets 0, 10, 20,
40, 60, 80; flat and top κ 1, 2, 4.

## Measures (per seed)
Locked (four firms; CE1 definition) on [700, 1000] (A, B, C) or cross-firm locked on the hold [600, 800] (D). Within-firm
coherence: mean |Z_f|/32 over the window. OCI, y, y_c, firm offsets (vs firm 0). Role shift: firm offset with roles minus
without (same κ, seed), circular. Contagion: mean tempo of firms 1–3 with the shock minus without (same arm, seed) on
[700, 1000]. Team tempo shift (D): hold-window tempo minus the same arm and seed at target 0. A cell locks with ≥ 8/10
seeds and has lost lock with ≤ 2/10.

## Gates
- **Z1:** some top κ (block A) locks, its OCI exceeds flat's (paired 95% CI > 0), and its mean y_c ≥ 0.95 × flat's.
- **Z2:** at every κ where top and peer both lock, OCI(top) − OCI(peer) has a paired CI above 0 (at least one such κ).
- **Z3:** for κ 2 and 4 and role sets aligned and reversed, over seeds locked in both the role run and the no-role run:
  median |role shift − assigned| ≤ 0.3 rad in each (κ, set) cell; and at κ 1, 2, 4 every role set's mean y_c is within 5% of
  the no-role run's.
- **Z4:** firms 1–3 stay locked (≥ 8/10) in every block C arm; contagion under top is below flat's (paired CI upper < 0) at
  κ 1 and κ 2.
- **Z5:** (a) at every target > 0 where flat and top κ 2 both hold cross-firm lock, top's team tempo shift is below flat's
  (paired CI upper < 0), at least one such target; (b) in every top cell (any κ, target > 0) that has lost cross-firm lock,
  mean within-firm coherence is within 5% of the same κ's target-0 value; and in every flat cell that has lost it, the
  drop in within-firm coherence from target 0 has a paired CI above 0; at least one lost cell of each kind.

## Predictions (before data; pilot-informed)
Z1–Z5 pass. Most at risk: Z3 precision in seeds where emergent offsets are large; Z5(b) if no top cell or no flat cell
loses lock within the target grid.
