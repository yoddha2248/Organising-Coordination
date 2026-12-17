# PREREG P3.1: convexity without concentration (sealed as S13; D41)

Approved by Ajay on 2 Nov 2026 from P3_DRAFT.md (all four choices as proposed: three new gates beside S1's G4; cross
coupling as a weight share λ with d_out = 2; coordinator variant deferred to P3.2; 10 seeds). Parameters:
protocol_p3_1.yaml. Design pilot: N58 (3 seeds, before this seal; it informed the design and the predictions).

## Substrate and measures
- Second order, β = 1, dt = 0.01, 1000 tu; window [500, 1000] tu; r recorded every 1 tu; random Lorentzian draws
  (σ_ω = 0.5), random initial phases; seeds 500–509, the same frequencies and initial phases in every topology
  (paired design). Integrator: tier_a.run_batch_graph with tier_a.make_field, exactness-tested against dense matrices.
- Topologies at matched total coupling weight K(N − 1)/2: all_to_all; star (hub node 0); modular_lambda (m = 4 modules,
  label i mod 4, all-to-all inside, each agent draws 2 partners in other modules, a share λ of the total weight on cross
  links); random_matched (the same number of links as modular_lambda for that N, K, λ and seed, placed uniformly at random,
  uniform weight).
- Gross output per agent y = N⟨r²⟩ over the window; net y_net = y − c·L/N with L the seed's link count, c ∈ {0.02, 0.1}.
- Gross coordination exponent α: slope of log(mean y over seeds) against log N over N = 16–256; 95% CI from 2000
  seed-resampling draws (seeds resampled independently per N, as in P2.1).
- Clusters: each agent's mean frequency over the window (unwrapped phase difference / 500 tu); sorted, split where
  neighbours differ by more than 0.01; HHI = Σ (cluster share)²; per seed; median over seeds.

## Gates
- **G4 (S1):** pass if at least one modular_lambda configuration (K, λ) with λ > 0 has α CI lower bound > 0 and median
  HHI at N = 256 ≤ 0.25. The set of such configurations is Q.
- **G4n:** pass if for at least one configuration in Q, mean gross y at N = 256 exceeds that of λ = 0 at the same K, with a
  paired seed-bootstrap CI on the difference excluding 0 at level 1 − 0.05/|Q| (Bonferroni over Q). If Q is empty, G4n
  fails.
- **G4m:** for each K ∈ {1.5, 2, 3, 4}: λ*(N) = the first grid λ at which median HHI exceeds 0.25. Pass if, for every such
  K, median HHI at λ = 0 is ≤ 0.25, λ*(256) exists in the grid, and λ*(128) exists and lies within one grid step of
  λ*(256).
- **G4s:** for each K ∈ {1.5, 2, 3, 4} with λ*(256) defined: at the two grid λ on either side of the crossing (the last
  λ ≤ 0.25 and λ*), compute the paired seed-bootstrap 95% CI of the mean HHI difference (modular_lambda −
  random_matched) at N = 256. Pass if, for every such K, at least one of the two CIs excludes 0. Fails for any K where
  λ*(256) is undefined.

Reported, not gated: α, HHI, largest-cluster share, gross and net output, organizational phase and best team size for every
topology, K, λ and cost; star versus all-to-all net output.

## Predictions (before data)
G4 passes (trivially without G4n); G4n likely fails; G4m passes with a sharp merge; G4s open; the star is close to
all-to-all on gross output and far ahead on net output.
