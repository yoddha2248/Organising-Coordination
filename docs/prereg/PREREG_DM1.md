# PREREG DM1: the dynamic mosaic, frozen vs swinging difference (sealed as S18; D57)

PL1 reopened (D55) with Ajay's instruction "plan PL1 rigorously and proceed" (D57). Readings of the draft's open choices:
the difference is a place relative to the centre (cut + preferred side); the mosaic is judged on robustness, identity and
recovery, with geometry checked; both centres (the team centroid and the two-part centre of Rules 9–10) are run. The
swinging-rhythm variant is parked (PL11). Pilots: N95, N96. Code: src/mct/mosaic.py (tests). Parameters: protocol_dm1.yaml.

## Model
N second-order agents (damping 1), tempo 1, potential about the centre c: V_i = −K cos φ + K₂ cos 2φ + τ_i K φ, φ = θ_i − c,
K = 2, b = 4K₂/K. Frozen mosaic: K₂ = 0, τ = 0, detunings ω_i ~ N(0, s). Swinging mosaic: b > 1 (two places at ±arccos(1/b)),
each agent an assigned side ±1 and tilt τ_i = side·τ (τ = 0 is the control). Noise D on the momenta. Centroid: c = ψ and
the coupling scales with r (emergent centre). Two-part centre: a body (mass 1, friction 1) feeling the reaction of every
agent (1/N each) and an anchor (γ = 0.5 K) moved by rhythm-tracking Vimarśa (η 0.2, k_i 0.1, every 0.5 tu).

## Grid and protocol
Frozen: s 0.3–1.2 (7 values) × D 0, 0.05, 0.15, 0.3. Swinging: b 1.5, 2, 2.5, 3 × D 0.05, 0.15, 0.3 × τ 0, 0.1. Each × both
centres × N 128, 256; seeds 1000–1009; 700 tu; structure measured on [200, 400]; at t = 400 every phase is scrambled by an
independent uniform shift in [−π, π]; recovery measured after it.

## Measures (per seed)
r; rms offset of φ; locked fraction (agents without a net 2π slip relative to the centre over the window); crossings per
agent (sign changes of φ in the window); preferred fraction (time on the assigned side, swinging only); recovery time:
first time after the scramble at which the 5-tu running mean of r reaches 0.9 × its mean on [300, 400] and stays there
for 50 tu (NaN if never; resolution 2.5 tu). A cell is structured if its mean locked fraction ≥ 0.9.

## Gates
- **V (instrument):** pooled over all structured cells, the recovery time resolves in ≥ 90% of seeds.
- **M1 robustness (centroid):** for each D ∈ {0.05, 0.15, 0.3} and N, the largest rms offset held by a structured swinging
  cell (τ 0.1) exceeds the largest held by a structured frozen cell.
- **M2 maintain-and-swing (centroid):** some swinging cell (τ 0.1) has mean crossings ≥ 4 and preferred fraction ≥ 0.65 with
  seed-bootstrap CI lower bound > 0.5; and in the τ = 0 control at the same b, D, N the preferred fraction's CI includes 0.5.
- **M4 the two-part centre removes the cliff:** frozen, s 1.2, D 0 and 0.05, both N: locked ≥ 0.8 with the two-part centre
  and ≤ 0.4 with the centroid.
- **M5 geometry (centroid):** every swinging cell with τ 0.1 has |r − 1/b| ≤ 0.06.

Reported, not gated (two-sided): recovery times of swinging vs frozen structured cells; the two-part centre's swinging
states (pilot: lopsided occupation, r 0.6–0.9); everything per cell.

## Predictions (before data; pilot-informed)
V, M1, M2, M4, M5 pass. Most at risk: M2's control (preference without tilt may arise from lopsided starts), M5 at b 1.5
and high noise, M4 at N 256 for the centroid (the cliff may move with N).
