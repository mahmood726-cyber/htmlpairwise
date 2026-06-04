/* Node tests for the RE-MA reproducibility engine.
 * Reference values from metafor 4.x (R 4.6.0):
 *   rma(yi, vi, method=...), confint() for tau^2 CI, predict() for PI,
 *   rma(..., test="knha") for HKSJ. See README.
 * Run: node tests.js
 */
var M = require('./engine.js');
var pass = 0, fail = 0;
function approx(name, got, want, tol) {
  tol = tol == null ? 1e-4 : tol;
  if (got == null || !isFinite(got)) { console.log('FAIL ' + name + ': got ' + got); fail++; return; }
  if (Math.abs(got - want) <= tol) pass++;
  else { console.log('FAIL ' + name + ': got ' + got + ' want ' + want + ' (tol ' + tol + ')'); fail++; }
}
function ok(name, c) { if (c) pass++; else { console.log('FAIL ' + name); fail++; } }

var yi = [0.00, 0.52, -0.30, 0.81, 0.18, 0.95, -0.12, 0.60, 0.35, 0.05];
var vi = [0.02, 0.03, 0.015, 0.04, 0.02, 0.05, 0.018, 0.03, 0.025, 0.012];

// --- special functions vs known ------------------------------------------
approx('qchisq(0.975,9)', M.qchisq(0.975, 9), 19.022768, 1e-3);
approx('qchisq(0.025,9)', M.qchisq(0.025, 9), 2.700389, 1e-3);
approx('qt(0.975,9)', M.qt(0.975, 9), 2.262157, 1e-4);
approx('qt(0.975,inf)~z', M.qt(0.975, 1e7), 1.959964, 1e-4);
approx('chiSqCDF(19.0228,9)', M.chiSqCDF(19.022768, 9), 0.975, 1e-4);

// --- Cochran Q and Q-profile tau^2 CI (method-independent) ----------------
approx('Cochran Q', M.Q_DL(yi, vi), 55.998647, 1e-3);
var ci = M.tau2_CI_Qprofile(yi, vi, 0.95);
approx('tau2 CI lower (Q-profile)', ci.lower, 0.05086198, 2e-3);
approx('tau2 CI upper (Q-profile)', ci.upper, 0.53486590, 5e-3);

// --- tau^2 by method, vs metafor ------------------------------------------
approx('tau2 DL', M.tau2_DL(yi, vi), 0.11632582, 1e-5);
approx('tau2 PM', M.tau2_PM(yi, vi), 0.13957871, 1e-5);
approx('tau2 REML', M.tau2_REML(yi, vi), 0.13540069, 1e-4);

// --- I^2 vs metafor -------------------------------------------------------
approx('I2 at DL tau2', M.Isq(0.11632582, vi), 83.928183, 1e-3);
approx('I2 at REML tau2', M.Isq(0.13540069, vi), 85.872466, 1e-3);

// --- full report (REML) vs metafor ----------------------------------------
var r = M.metaAnalyze(yi, vi, { method: 'REML', level: 0.95 });
approx('REML mu', r.mu, 0.27980708, 1e-4);
approx('REML se', r.seMu, 0.12675182, 1e-4);
approx('REML CI lower (z)', r.ci.lower, 0.03137809, 1e-3);
approx('REML CI upper (z)', r.ci.upper, 0.52823608, 1e-3);
approx('I2 in report', r.I2, 85.872466, 1e-2);
approx('Q in report', r.Q, 55.998647, 1e-3);

// --- HKSJ se matches metafor test="knha" ----------------------------------
approx('HKSJ se = metafor knha se', r.ciHKSJ.se, 0.12834773, 1e-4);
ok('HKSJ not floored here (qHK>1)', r.ciHKSJ.floored === false);

// --- prediction interval uses t_{k-1} (Cochrane), wider than metafor's z --
(function () {
  var sePI = Math.sqrt(r.tau2 + r.seMu * r.seMu);
  var tpi = M.qt(0.975, yi.length - 1);
  approx('PI lower = mu - t_{k-1}*sePI', r.predInterval.lower, r.mu - tpi * sePI, 1e-6);
  approx('PI df is k-1', r.predInterval.df, yi.length - 1, 0);
  // metafor's z-based PI lower is -0.48298590; ours (t_9) must be wider (lower)
  ok('t-based PI is wider than metafor z-based PI', r.predInterval.lower < -0.48298590);
})();

// --- DL warns for k<10 ----------------------------------------------------
var small = M.metaAnalyze(yi.slice(0, 6), vi.slice(0, 6), { method: 'DL' });
ok('DL warns when k<10', small.warnings.some(function (w) { return /DL/.test(w); }));

// --- under-dispersion: HKSJ floor engages --------------------------------
(function () {
  // homogeneous data -> genQ < k-1 -> qHK<1 -> floored
  var hy = [0.20, 0.21, 0.19, 0.205, 0.195], hv = [0.05, 0.05, 0.05, 0.05, 0.05];
  var hr = M.metaAnalyze(hy, hv, { method: 'REML' });
  ok('HKSJ floored under under-dispersion', hr.ciHKSJ.floored === true);
  ok('floored HKSJ se >= RE se', hr.ciHKSJ.se >= hr.seMu - 1e-12);
})();

console.log('\n' + pass + ' passed, ' + fail + ' failed');
process.exit(fail === 0 ? 0 : 1);
