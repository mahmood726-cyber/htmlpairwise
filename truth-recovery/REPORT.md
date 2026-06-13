# Truth-Recovery Yardstick for htmlpairwise

htmlpairwise validates its **point outputs** (τ², μ, I², CIs, PI) against R
metafor to 1e-4. That proves the formulas are right. It does **not** tell you
whether the engine's **intervals do their job** once a meta-analysis is
distorted by heterogeneity and publication selection together:

- does the RE / HKSJ 95% CI cover the **true μ**?
- does the 95% **prediction interval** cover a **new study's true effect**
  `θ_new ~ N(μ, τ²)` — the reproducibility question this tool exists to answer?

This module measures both, with the allmeta truth-recovery DGP (known `μ`/`τ²` +
parameterised selection).

> Truth-first: seeded, reproducible. `node truth-recovery/harness.mjs --reps 1000`
> (1000 reps/cell, `mu=0.3`, `tau2=0.05`, `k∈{5,10,15,25}`, 5 scenarios, seed=20260613).

## Headline numbers (REML)

| | clean (no selection) | under selection | nominal |
|---|---|---|---|
| **HKSJ CI** coverage of true μ | **0.953** | 0.741 | 0.95 |
| RE-Wald CI coverage of true μ | 0.913 | — | 0.95 |
| **Prediction interval** coverage of a new study | **0.885** | 0.807 | 0.95 |

## Two measured findings

1. **The HKSJ interval is the right default and is honest on clean data.** It
   covers the true μ at **0.953** (nominal) where the RE-Wald z-interval
   under-covers at 0.91, and `test-truth-recovery.mjs` asserts HKSJ ≥ RE-Wald.
   This is measured justification for the engine preferring HKSJ.

2. **The t_{k-1} prediction interval under-covers a new study by ~7 points even
   with NO publication selection** (0.885 vs nominal 0.95; range 0.875–0.904
   across k). This reproduces the known Partlett–Riley / IntHout result that
   plug-in `√(τ̂² + SE(μ̂)²)` PIs do not propagate τ²-estimation uncertainty, so
   the PI a reviewer reads is optimistically narrow. Under publication selection
   it falls further (mean 0.807). For a tool whose headline is **prediction-
   interval reproducibility**, this is the single most important number to
   surface to users — and it was previously unmeasured here.

   (Note the interaction: under `step_strong`, PI coverage of `θ_new` (~0.65–0.74)
   exceeds true-μ CI coverage (0.05–0.23) only because the PI is wide enough to
   sometimes straddle the biased pooled estimate AND the new effect — width, not
   honesty. The clean-data 0.885 is the clean diagnosis.)

## Honest limitation / recommendation

Under strong selection every interval here collapses (HKSJ true-μ coverage →
0.05 at k=25) because the engine, by design, does not model selection. That is
expected for an inverse-variance reproducibility engine; the measured collapse
quantifies the gap a selection-aware method (Copas/PET-PEESE/UBCMA) would fill.

A genuine improvement worth a follow-up: a **τ²-uncertainty-propagating
prediction interval** (e.g. a Hartung-Knapp-style or bootstrap PI) to close the
~7pp clean-data shortfall. Left as a recommendation so this branch stays a pure,
additive measurement layer with no change to the metafor-validated engine.

## What transferred from the allmeta estimator work

- **Transferred:** the known-truth DGP + the coverage yardstick, plus the
  PI-coverage-of-a-new-study framing from the PI-coverage line of work.
- **Did not transfer:** the NPE/conformal estimator itself (a new method, out of
  scope for a deterministic reproducibility engine). The yardstick instead
  quantifies precisely the coverage gaps such methods target.

## Files
`dgp.mjs` (seeded known-truth DGP + new-study draw) · `harness.mjs` (coverage of
true μ and of a new study) · `test-truth-recovery.mjs` (6 measured invariants).
