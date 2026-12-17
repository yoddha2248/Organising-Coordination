# BX.3 Channel map: pre-registration (sealed as S19 with protocol_bx3.yaml; D73)

## Question
Tier B assumes that the coupling of an agent team is bandwidth × fidelity (dictionary; BX6 as drafted). Is that so? Or
does the channel act through something else, depending on what an agent does when no new information arrives?

## Model (src/mct/channel.py; tested: a perfect channel equals the ideal mean field to 1e-12)
- **Substrate (as P1):** all-to-all mean field; damped second order (β = 1); natural frequencies tempo + Lorentzian
  (half-width 0.5, random draws); dt 0.01.
- **Channel:** each agent sees the team only through its own channel, with three properties:
  - **bandwidth:** a new view every Δ;
  - **fidelity:** each view is lost with probability q;
  - **latency:** each view is τ old when it arrives.
- **Semantics** (what a lost view means):
  - **hold:** the agent acts on its last view. This is how agents reading a board behave.
  - **zero:** no view means no pull.

## Pilot (N106; N 256, 4 seeds, 300 tu): what motivates the gates
- **Zero:** the threshold follows the ideal value divided by fidelity (2.00 vs 2.02 predicted; 3.05 vs 3.02). When
  views come slowly, loss costs more than that.
- **Hold:** loss, slow updates and latency collapse onto one variable, the mean age of the view
  a = τ + Δ/2 + Δ q/(1−q). At age 0.5: slow updates give 1.70, latency gives 1.68. At age 1.0: 1.96 and 1.91.
- **Tempo 0:** with no common tempo, staleness costs nothing (every hold condition gives 1.51–1.52). The cost is
  tempo × staleness, a phase lag.
- **Hold vs zero:** hold is much more robust to loss: at q 0.5, 1.52 under hold vs 3.05 under zero.
- **Delay formula:** the first-order formula K_c/cos(Ωτ) overpredicts the cost for this second-order substrate
  (2.80 vs 1.91 at τ 1).

## Design (numbers in protocol_bx3.yaml)
- N ∈ {128, 256}; 10 seeds (800–809, unused so far).
- K grid 0–4: step 0.25, with step 0.125 between 1 and 3.
- 400 tu; window [200, 400]; tempo ∈ {0, 0.5, 1}.
- **16 conditions at each tempo:**
  - ideal;
  - hold with Δ ∈ {0.5, 1, 2};
  - hold with q ∈ {0.25, 0.5, 0.75} at Δ 0.1;
  - hold with τ ∈ {0.5, 1, 1.5};
  - zero with q ∈ {0.25, 0.5, 0.75} at Δ 0.1;
  - zero with q 0.5 at Δ ∈ {1, 2};
  - hold with q 0.5 at Δ 1.
  - This last condition was added to the approved draft before sealing. It tests the loss term of the age formula where
    that term is large.
- **Threshold K_c:** the first K at which the seed-mean r reaches 0.5, by linear interpolation between grid points.
  If r never reaches 0.5 by K 4, K_c = ∞ (reported as > 4). Levels 0.3 and 0.7 are reported as sensitivity checks.
- **Mean age of the view:** a = τ + Δ/2 + Δq/(1−q).
- **CIs:** seeds are resampled with replacement (2000 draws, rng seed 0), with K_c recomputed per draw.

## Gates (fixed now)
- **BX6a · Attention law (zero, Δ 0.1).** For q ∈ {0.25, 0.5}, at every tempo and N:
  K_c(zero, q)·(1 − q) / K_c(ideal) lies in [0.85, 1.15] (point estimates). For q 0.75 the outcome (> 4 or a value) is
  reported against the prediction K_c(ideal)/0.25.
- **BX6b · Staleness law (hold).**
  - (i) At tempo 0, every hold condition has K_c ≤ 1.05 × K_c(ideal), at each N.
  - (ii) At each N, the hold conditions and ideal at tempo 0.5 and 1 are pooled (22 points; a = 0 for ideal), with x =
    tempo · a. Two requirements:
    - Spearman ρ(x, K_c) ≥ 0.9;
    - every point lies within 10% of the increasing isotonic fit of K_c on x (pool-adjacent-violators).
  - Infinite K_c in a hold condition fails (ii).
- **BX6c · Holding beats going alone under loss.** At q 0.5, Δ 0.1, at every tempo and N: the bootstrap 95% CI of
  K_c(hold) − K_c(zero) lies below 0. A draw with K_c(zero) = ∞ counts as a negative difference.
- **Reported, not gated:**
  - the original BX6 (K_c·b·f constant);
  - the sensitivity levels 0.3 and 0.7;
  - zero with slow updates against ideal ÷ f;
  - the first-order delay formula.

## Exclusions and analysis
- No exclusions. Every cell is run as specified.
- Gates are computed by scripts/bx3_run.py from results/studies/bridge/bx3/.

## What it decides for Tier B
- If BX6a–c pass, the channel knob is two knobs, not one:
  - **fidelity**, which matters when agents go alone without information;
  - **staleness relative to the team's tempo**, which matters when agents act on what they last saw.
- Board refresh rate then matters only in proportion to how fast the team's state changes. Holding on to the last
  shared view is far more robust to message loss than working alone.
- This becomes a candidate Rule 12 after the seal, and it changes the Tier B channel factor (PLAN.md §4) before the Tier B registry is sealed.

## Compute
About 3 h in the cloud container, in parallel parts. No paid compute.
