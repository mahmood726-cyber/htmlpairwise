/* random-effects meta-analysis reproducibility engine — pure JS, Node + browser.
 *
 * Implements the RevMan-2025 bit-reproducibility checklist:
 *   tau^2 by DL / Paule-Mandel / REML, I^2, tau^2 CI by Q-profile,
 *   prediction interval with t_{k-1}, and Hartung-Knapp-Sidik-Jonkman (HKSJ)
 *   with the Q<k-1 variance floor.
 *
 * Gotchas baked in (see README "Provenance"):
 *  - DL is offered but flagged unreliable for k<10; REML/PM preferred.
 *  - Prediction interval uses t_{k-1} (Cochrane Handbook v6.5 convention).
 *  - HKSJ floor: SE multiplier = max(1, Q/(k-1)); df via t_{k-1}, not z.
 *  - tau^2 CI via Q-profile (Viechtbauer 2007), not Wald.
 *  - Pool on the analysis scale supplied (log RR/OR/HR are the user's job).
 */
(function (root) {
  'use strict';

  // ===== special functions =================================================
  var Gc = [676.5203681218851, -1259.1392167224028, 771.32342877765313,
    -176.61502916214059, 12.507343278686905, -0.13857109526572012,
    9.9843695780195716e-6, 1.5056327351493116e-7];
  function logGamma(z) {
    if (z < 0.5) return Math.log(Math.PI / Math.sin(Math.PI * z)) - logGamma(1 - z);
    z -= 1; var x = 0.99999999999980993;
    for (var i = 0; i < Gc.length; i++) x += Gc[i] / (z + i + 1);
    var t = z + Gc.length - 0.5;
    return 0.5 * Math.log(2 * Math.PI) + (z + 0.5) * Math.log(t) - t + Math.log(x);
  }
  // regularized lower incomplete gamma P(a,x)
  function gammaP(a, x) {
    if (x <= 0) return 0;
    if (x < a + 1) { // series
      var ap = a, sum = 1 / a, del = sum;
      for (var n = 0; n < 500; n++) { ap++; del *= x / ap; sum += del; if (Math.abs(del) < Math.abs(sum) * 1e-15) break; }
      return sum * Math.exp(-x + a * Math.log(x) - logGamma(a));
    }
    // continued fraction for Q, then P=1-Q
    var b = x + 1 - a, c = 1e300, d = 1 / b, h = d;
    for (var i = 1; i < 500; i++) {
      var an = -i * (i - a); b += 2;
      d = an * d + b; if (Math.abs(d) < 1e-300) d = 1e-300;
      c = b + an / c; if (Math.abs(c) < 1e-300) c = 1e-300;
      d = 1 / d; var de = d * c; h *= de; if (Math.abs(de - 1) < 1e-15) break;
    }
    return 1 - Math.exp(-x + a * Math.log(x) - logGamma(a)) * h;
  }
  function chiSqCDF(x, k) { return gammaP(k / 2, x / 2); }
  // chi-square quantile via bisection on the CDF
  function qchisq(p, k) {
    if (p <= 0) return 0; if (p >= 1) return Infinity;
    var lo = 0, hi = Math.max(10 * k, 1000);
    while (chiSqCDF(hi, k) < p) hi *= 2;
    for (var i = 0; i < 200; i++) { var m = (lo + hi) / 2; if (chiSqCDF(m, k) < p) lo = m; else hi = m; }
    return (lo + hi) / 2;
  }
  // regularized incomplete beta I_x(a,b) (continued fraction, Lentz)
  function betacf(x, a, b) {
    var qab = a + b, qap = a + 1, qam = a - 1, c = 1, d = 1 - qab * x / qap;
    if (Math.abs(d) < 1e-300) d = 1e-300; d = 1 / d; var h = d;
    for (var m = 1; m <= 300; m++) {
      var m2 = 2 * m, aa = m * (b - m) * x / ((qam + m2) * (a + m2));
      d = 1 + aa * d; if (Math.abs(d) < 1e-300) d = 1e-300;
      c = 1 + aa / c; if (Math.abs(c) < 1e-300) c = 1e-300; d = 1 / d; h *= d * c;
      aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
      d = 1 + aa * d; if (Math.abs(d) < 1e-300) d = 1e-300;
      c = 1 + aa / c; if (Math.abs(c) < 1e-300) c = 1e-300; d = 1 / d; var del = d * c; h *= del;
      if (Math.abs(del - 1) < 1e-14) break;
    }
    return h;
  }
  function ibeta(x, a, b) {
    if (x <= 0) return 0; if (x >= 1) return 1;
    var bt = Math.exp(logGamma(a + b) - logGamma(a) - logGamma(b) + a * Math.log(x) + b * Math.log(1 - x));
    if (x < (a + 1) / (a + b + 2)) return bt * betacf(x, a, b) / a;
    return 1 - bt * betacf(1 - x, b, a) / b;
  }
  // Student-t CDF and quantile
  function tCDF(t, df) { var x = df / (df + t * t); var p = 0.5 * ibeta(x, df / 2, 0.5); return t > 0 ? 1 - p : p; }
  function qt(p, df) {
    if (p <= 0) return -Infinity; if (p >= 1) return Infinity;
    var lo = -1e6, hi = 1e6;
    for (var i = 0; i < 200; i++) { var m = (lo + hi) / 2; if (tCDF(m, df) < p) lo = m; else hi = m; }
    return (lo + hi) / 2;
  }

  // ===== meta-analysis core =================================================
  function weightedMean(yi, wi) {
    var sw = 0, swy = 0;
    for (var i = 0; i < yi.length; i++) { sw += wi[i]; swy += wi[i] * yi[i]; }
    return { mean: swy / sw, sumW: sw };
  }
  // generalized Q at a given tau^2 (sum of standardized residuals)
  function genQ(yi, vi, tau2) {
    var wi = vi.map(function (v) { return 1 / (v + tau2); });
    var wm = weightedMean(yi, wi);
    var Q = 0; for (var i = 0; i < yi.length; i++) Q += wi[i] * Math.pow(yi[i] - wm.mean, 2);
    return { Q: Q, mean: wm.mean, sumW: wm.sumW, wi: wi };
  }
  function Q_DL(yi, vi) { return genQ(yi, vi, 0).Q; } // Cochran's Q (FE weights)

  function tau2_DL(yi, vi) {
    var k = yi.length, wi = vi.map(function (v) { return 1 / v; });
    var sw = wi.reduce(function (a, b) { return a + b; }, 0);
    var sw2 = wi.reduce(function (a, b) { return a + b * b; }, 0);
    var Q = genQ(yi, vi, 0).Q;
    var C = sw - sw2 / sw;
    return Math.max(0, (Q - (k - 1)) / C);
  }
  // Paule-Mandel: solve genQ(tau2) = k-1
  function tau2_PM(yi, vi) {
    var k = yi.length, target = k - 1;
    if (genQ(yi, vi, 0).Q <= target) return 0;
    var lo = 0, hi = 1e3; while (genQ(yi, vi, hi).Q > target) hi *= 2;
    for (var i = 0; i < 200; i++) { var m = (lo + hi) / 2; if (genQ(yi, vi, m).Q > target) lo = m; else hi = m; }
    return (lo + hi) / 2;
  }
  // REML: maximize the REML log-likelihood over tau^2 >= 0 (1-D, unimodal).
  function remlLL(yi, vi, tau2) {
    var wi = vi.map(function (v) { return 1 / (v + tau2); });
    var wm = weightedMean(yi, wi);
    var s1 = 0, s2 = 0;
    for (var i = 0; i < yi.length; i++) { s1 += Math.log(vi[i] + tau2); s2 += wi[i] * Math.pow(yi[i] - wm.mean, 2); }
    return -0.5 * (s1 + Math.log(wm.sumW) + s2);
  }
  function tau2_REML(yi, vi) {
    // golden-section maximization on [0, hi]
    var hi = 0; for (var i = 0; i < vi.length; i++) hi += vi[i]; hi = Math.max(hi, 10);
    while (remlLL(yi, vi, hi) > remlLL(yi, vi, hi * 0.999) && hi < 1e8) hi *= 2;
    var gr = (Math.sqrt(5) - 1) / 2, a = 0, b = hi;
    var c = b - gr * (b - a), d = a + gr * (b - a);
    for (var it = 0; it < 200; it++) {
      if (remlLL(yi, vi, c) > remlLL(yi, vi, d)) { b = d; } else { a = c; }
      c = b - gr * (b - a); d = a + gr * (b - a);
      if (Math.abs(b - a) < 1e-10) break;
    }
    var t = (a + b) / 2;
    // boundary check: REML can sit at 0
    return remlLL(yi, vi, 0) >= remlLL(yi, vi, t) ? 0 : t;
  }

  // typical within-study variance (Higgins-Thompson) for I^2
  function typicalVar(vi) {
    var k = vi.length, wi = vi.map(function (v) { return 1 / v; });
    var sw = wi.reduce(function (a, b) { return a + b; }, 0);
    var sw2 = wi.reduce(function (a, b) { return a + b * b; }, 0);
    return (k - 1) * sw / (sw * sw - sw2);
  }
  function Isq(tau2, vi) { var s2 = typicalVar(vi); return 100 * tau2 / (tau2 + s2); }

  // Q-profile CI for tau^2 (Viechtbauer 2007): invert generalized Q at chi^2 quantiles
  function tau2_CI_Qprofile(yi, vi, level) {
    level = level || 0.95; var k = yi.length, df = k - 1;
    var qU = qchisq(1 - (1 - level) / 2, df), qL = qchisq((1 - level) / 2, df);
    function solve(targetQ) {
      // find tau2 with genQ = targetQ; genQ is decreasing in tau2
      if (genQ(yi, vi, 0).Q <= targetQ) return 0;
      var lo = 0, hi = 1e3; while (genQ(yi, vi, hi).Q > targetQ) { hi *= 2; if (hi > 1e12) return Infinity; }
      for (var i = 0; i < 200; i++) { var m = (lo + hi) / 2; if (genQ(yi, vi, m).Q > targetQ) lo = m; else hi = m; }
      return (lo + hi) / 2;
    }
    return { lower: solve(qU), upper: solve(qL) }; // larger chi2 quantile -> smaller tau2 (lower bound)
  }

  /* metaAnalyze(yi, vi, opts) — full RE-MA report.
   * opts: { method:'REML'|'PM'|'DL', level:0.95, piDf:'k-1' }
   */
  function metaAnalyze(yi, vi, opts) {
    opts = opts || {}; var level = opts.level || 0.95, method = opts.method || 'REML';
    var k = yi.length, warnings = [];
    if (k < 2) return { error: 'Need at least 2 studies.' };

    var tau2 = method === 'DL' ? tau2_DL(yi, vi) : method === 'PM' ? tau2_PM(yi, vi) : tau2_REML(yi, vi);
    if (method === 'DL' && k < 10) warnings.push('DL is unreliable for k<10 — REML or PM preferred.');

    var g = genQ(yi, vi, tau2);
    var mu = g.mean, seMu = Math.sqrt(1 / g.sumW);
    var z = -qt((1 - level) / 2, 1e6); // ~ qnorm
    var QFE = genQ(yi, vi, 0).Q, df = k - 1;
    var Qp = 1 - chiSqCDF(QFE, df);
    var I2 = Isq(tau2, vi);

    // random-effects CI (z-based)
    var ciRE = { lower: mu - z * seMu, upper: mu + z * seMu };

    // HKSJ standard error + floor.
    // qHK = generalized Q at the model tau^2, divided by (k-1).  The standard
    // HKSJ se = se_RE * sqrt(qHK).  When the data are under-dispersed (qHK<1,
    // i.e. genQ<k-1) the floor keeps se >= se_RE so the CI never narrows below
    // the ordinary random-effects CI (advanced-stats.md HKSJ-floor rule).
    var sHK = 0; for (var i = 0; i < k; i++) sHK += g.wi[i] * Math.pow(yi[i] - mu, 2);
    var qHK = sHK / (k - 1);                            // = genQ(tau^2)/(k-1)
    var seHK = seMu * Math.sqrt(qHK);                  // standard HKSJ se
    var seHK_floored = seMu * Math.sqrt(Math.max(1, qHK));
    var tcrit = qt(1 - (1 - level) / 2, k - 1);        // t_{k-1}, not z
    var ciHKSJ = { lower: mu - tcrit * seHK_floored, upper: mu + tcrit * seHK_floored,
      se: seHK_floored, qHK: qHK, floored: qHK < 1 };

    // prediction interval, t_{k-1}
    var pi = null;
    if (k >= 3) {
      var tpi = qt(1 - (1 - level) / 2, k - 1);
      var sePI = Math.sqrt(tau2 + seMu * seMu);
      pi = { lower: mu - tpi * sePI, upper: mu + tpi * sePI, df: k - 1, t: tpi };
    } else warnings.push('Prediction interval undefined for k<3.');

    var ciTau = tau2_CI_Qprofile(yi, vi, level);

    return {
      k: k, method: method, level: level, mu: mu, seMu: seMu,
      ci: ciRE, ciHKSJ: ciHKSJ, tau2: tau2, tau2CI: ciTau,
      Q: QFE, Qdf: df, Qp: Qp, I2: I2, predInterval: pi,
      weights: g.wi.map(function (w) { return w / g.sumW; }), warnings: warnings
    };
  }

  var api = {
    logGamma: logGamma, gammaP: gammaP, chiSqCDF: chiSqCDF, qchisq: qchisq,
    ibeta: ibeta, tCDF: tCDF, qt: qt,
    tau2_DL: tau2_DL, tau2_PM: tau2_PM, tau2_REML: tau2_REML, remlLL: remlLL,
    Isq: Isq, typicalVar: typicalVar, genQ: genQ, Q_DL: Q_DL,
    tau2_CI_Qprofile: tau2_CI_Qprofile, metaAnalyze: metaAnalyze
  };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.ReproMA = api;
})(typeof window !== 'undefined' ? window : this);
