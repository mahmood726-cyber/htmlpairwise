// ============================================================
// harness.mjs — Truth-recovery yardstick for the htmlpairwise engine.
//
// htmlpairwise validates its POINT outputs (tau^2, mu, I^2, CIs, PI) against
// metafor to 1e-4. That proves the formulas are right. It does NOT tell you
// whether the engine's INTERVALS actually do their job — cover the true mu, and
// (the engine's headline purpose) cover a NEW study's true effect via the
// prediction interval — once a meta-analysis is distorted by heterogeneity and
// publication selection together.
//
// This harness supplies that missing evidence with the allmeta truth-recovery
// DGP (known mu/tau^2 + parameterised selection). For each simulated MA it asks:
//   (a) does the RE / HKSJ 95% CI cover the TRUE mu?
//   (b) does the 95% PREDICTION interval cover a fresh study's TRUE effect
//       theta_new ~ N(mu, tau^2)?  <- the reproducibility question the tool is for.
//
// Truth-first: seeded, reproducible. Run: node truth-recovery/harness.mjs --reps 1000
// ============================================================

import { createRequire } from 'node:module';
import { generate, makeRng, SCENARIOS } from './dgp.mjs';
const require = createRequire(import.meta.url);
const M = require('../engine.js');

const BASE_SEED = 20260613;
const METHODS = ['DL', 'PM', 'REML'];

export function runCell(mu, tau2, k, scenario, reps, rng) {
  const acc = {};
  for (const m of METHODS) acc[m] = {
    n: 0, biasSum: 0, sqSum: 0,
    covRE: 0, nRE: 0, wRE: 0,
    covHK: 0, nHK: 0, wHK: 0,
    covPI: 0, nPI: 0, wPI: 0,
  };
  for (let r = 0; r < reps; r++) {
    const { yi, vi, newTheta } = generate(mu, tau2, k, scenario, rng);
    for (const m of METHODS) {
      let res;
      try { res = M.metaAnalyze(yi, vi, { method: m, level: 0.95 }); } catch { continue; }
      if (!res || res.error || !isFinite(res.mu)) continue;
      const a = acc[m];
      a.n++; a.biasSum += res.mu - mu; a.sqSum += (res.mu - mu) ** 2;
      if (res.ci && isFinite(res.ci.lower)) {
        a.nRE++; a.wRE += res.ci.upper - res.ci.lower;
        if (res.ci.lower <= mu && mu <= res.ci.upper) a.covRE++;
      }
      if (res.ciHKSJ && isFinite(res.ciHKSJ.lower)) {
        a.nHK++; a.wHK += res.ciHKSJ.upper - res.ciHKSJ.lower;
        if (res.ciHKSJ.lower <= mu && mu <= res.ciHKSJ.upper) a.covHK++;
      }
      if (res.predInterval && isFinite(res.predInterval.lower)) {
        a.nPI++; a.wPI += res.predInterval.upper - res.predInterval.lower;
        if (res.predInterval.lower <= newTheta && newTheta <= res.predInterval.upper) a.covPI++;
      }
    }
  }
  const out = {};
  for (const m of METHODS) {
    const a = acc[m];
    out[m] = {
      n: a.n,
      bias: a.n ? +(a.biasSum / a.n).toFixed(4) : null,
      rmse: a.n ? +Math.sqrt(a.sqSum / a.n).toFixed(4) : null,
      covRE: a.nRE ? +(a.covRE / a.nRE).toFixed(3) : null,
      covHKSJ: a.nHK ? +(a.covHK / a.nHK).toFixed(3) : null,
      covPI: a.nPI ? +(a.covPI / a.nPI).toFixed(3) : null,
      widthRE: a.nRE ? +(a.wRE / a.nRE).toFixed(3) : null,
      widthHKSJ: a.nHK ? +(a.wHK / a.nHK).toFixed(3) : null,
      widthPI: a.nPI ? +(a.wPI / a.nPI).toFixed(3) : null,
    };
  }
  return out;
}

export function runGrid({ reps = 1000, ks = [5, 10, 15, 25], tau2 = 0.05,
                          scenarios = SCENARIOS, mu = 0.3 } = {}) {
  const rng = makeRng(BASE_SEED);
  const grid = [];
  for (const scen of scenarios)
    for (const k of ks)
      grid.push({ scen, k, results: runCell(mu, tau2, k, scen, reps, rng) });
  return grid;
}

const isMain = process.argv[1]?.endsWith('harness.mjs');
if (isMain) {
  const arg = (f, d) => { const i = process.argv.indexOf(f); return i >= 0 ? Number(process.argv[i + 1]) : d; };
  const reps = arg('--reps', 1000);
  const t0 = Date.now();
  const grid = runGrid({ reps });
  console.log(`\n# htmlpairwise truth-recovery yardstick  (mu=0.3, tau2=0.05, reps=${reps}/cell, seed=${BASE_SEED})\n`);
  console.log('## REML: CI coverage of true mu, and PREDICTION-interval coverage of a new study\n');
  console.log('scenario       k   covRE  covHKSJ   covPI   widthHKSJ  widthPI');
  for (const cell of grid) {
    const r = cell.results.REML;
    console.log(cell.scen.padEnd(13), String(cell.k).padStart(3),
      String(r.covRE).padStart(6), String(r.covHKSJ).padStart(8),
      String(r.covPI).padStart(7), String(r.widthHKSJ).padStart(10), String(r.widthPI).padStart(8));
  }
  // aggregate means over the no-selection cells (clean) vs selection cells.
  const mean = (xs) => xs.reduce((a, b) => a + b, 0) / xs.length;
  const cleanPI = mean(grid.filter(c => c.scen === 'none').map(c => c.results.REML.covPI));
  const selPI = mean(grid.filter(c => c.scen !== 'none').map(c => c.results.REML.covPI));
  const cleanHK = mean(grid.filter(c => c.scen === 'none').map(c => c.results.REML.covHKSJ));
  const selHK = mean(grid.filter(c => c.scen !== 'none').map(c => c.results.REML.covHKSJ));
  console.log(`\n## Means (REML)`);
  console.log(`PI coverage of new study : clean=${cleanPI.toFixed(3)}  under-selection=${selPI.toFixed(3)}  (nominal 0.95)`);
  console.log(`HKSJ coverage of true mu : clean=${cleanHK.toFixed(3)}  under-selection=${selHK.toFixed(3)}  (nominal 0.95)`);
  console.log(`\n(${((Date.now() - t0) / 1000).toFixed(1)}s)`);
}
