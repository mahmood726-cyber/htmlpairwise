# Heterogeneity &amp; Prediction-Interval Reproducibility Checker

A single-file, fully offline random-effects meta-analysis tool built to the
**RevMan-2025 bit-reproducibility checklist**. Paste study estimates and
variances; get the pooled effect, heterogeneity, a prediction interval, and a
forest plot — with every quantity computed the way a current Cochrane review
computes it, and **validated against R `metafor`**.

**Live app:** open `index.html` (or the GitHub Pages link). No build, no
network, no dependencies.

## The four reproducibility rules it enforces

| Checklist item | Implementation |
|---|---|
| τ² estimator = REML | REML by 1-D likelihood maximisation (DL, Paule-Mandel also offered) |
| Prediction-interval df = k−1 | PI on `t_{k−1}` (Cochrane Handbook v6.5), **not** z |
| HKSJ floor = max(1, Q/(k−1)) | SE never narrows below the random-effects SE under under-dispersion |
| τ² CI by Q-profile | Viechtbauer (2007) inversion of the generalised Q statistic |

It also flags **DL as unreliable for k<10** (your `advanced-stats.md` rule).

## Validated against metafor

`tests.js` checks the engine against `metafor` 4.x (R 4.6.0) on a fixed
10-study heterogeneous dataset:

| Quantity | metafor | matched to |
|---|---|---|
| τ² (DL / PM / REML) | 0.11633 / 0.13958 / 0.13540 | 1e-4–1e-5 |
| I² (DL / REML) | 83.93% / 85.87% | 1e-3 |
| pooled μ, SE (REML) | 0.27981, 0.12675 | 1e-4 |
| τ² CI (Q-profile) | 0.05086 to 0.53487 | 1e-3 |
| HKSJ SE (`test="knha"`) | 0.12835 | 1e-4 |

The prediction interval intentionally uses `t_{k−1}` and is therefore **wider**
than metafor's z-based `predict()` — this is the Cochrane convention and is
asserted explicitly in the tests.

## Layout

```
index.html   single-file UI (loads engine.js + chartkit.js)
engine.js    pure RE-MA engine + special functions (lgamma, ibeta, qchisq, qt)
tests.js     27 Node assertions vs metafor reference values
chartkit.js  vendored e156 chart-kit (renderForest), offline
```

## Tests

```
node tests.js
# 27 passed, 0 failed
```

## Reuse vs net-new

- **Reused:** the e156 `chartkit.js` `renderForest` primitive, vendored, offline.
- **Net-new:** RE-MA engine, special-function library, Q-profile/PI/HKSJ logic,
  and the reproducibility-checklist UI. No standalone reproducibility checker
  exists elsewhere in the portfolio.

## Caveats

Estimates must be supplied on the analysis scale (logRR/logOR/SMD); the log
toggle handles ratio inputs. This is a checking aid — for a regulated review,
reproduce against RevMan-2025 / metafor directly. MIT licensed.
