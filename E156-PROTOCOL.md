# E156-PROTOCOL — Heterogeneity &amp; Prediction-Interval Reproducibility Checker

- **Project:** htmlpairwise-repro (GitHub repo `htmlpairwise`)
- **Built:** 2026-06-04
- **Type:** single-file offline browser tool + Node-testable engine (metafor-validated)
- **Dashboard:** GitHub Pages (`index.html`)

## Recon

No standalone heterogeneity / prediction-interval reproducibility checker in the
portfolio. The existing pairwise apps (livingmeta, cres, truthcert-pairwisepro)
pool effects but none expose the RevMan-2025 bit-reproducibility checklist (REML,
PI df=k−1, HKSJ floor, Q-profile τ² CI) as the headline. Net-new.

- **Reused:** `chartkit.js` (e156 chart-kit, `renderForest`), vendored verbatim.
- **Net-new:** RE-MA engine, special functions, reproducibility logic, UI.

## Body (E156 draft — CURRENT BODY)

Two meta-analysis engines can pool the same studies and disagree in the third
decimal place, which breaks bit-reproducibility against a reference Cochrane
review, so this tool computes every quantity by the RevMan-2025 conventions and
checks each against R metafor. It estimates the random-effects mean and τ² by
REML (with DerSimonian-Laird and Paule-Mandel offered), reports I² with a
Q-profile confidence interval for τ², and builds the prediction interval on the
t distribution with k−1 degrees of freedom rather than the normal, matching the
Cochrane Handbook v6.5. The Hartung-Knapp-Sidik-Jonkman standard error is
floored so it can never narrow the interval below the ordinary random-effects
interval when the data are under-dispersed, and DerSimonian-Laird is flagged as
unreliable below ten studies. On a fixed ten-study heterogeneous dataset the
engine reproduces metafor's τ² for all three estimators, I², the pooled estimate
and its standard error, the Q-profile τ² interval, and the knha standard error,
each to between 1e-3 and 1e-5. The prediction interval is deliberately the
t-based, wider one, and the test suite asserts that divergence from metafor's
z-based predict() rather than hiding it. The result is an offline forest-plot
checker that makes the four reproducibility decisions explicit and verifiable.

SUBMITTED: [ ]
