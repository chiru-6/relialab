/* ReliaLab statistics core: ICC (Shrout & Fleiss 1979; McGraw & Wong 1996), SEM, MDC, Bland-Altman.
   Works in the browser (window.RL) and in Node (module.exports). */
(function (root) {
  'use strict';

  /* ---------- special functions ---------- */
  function gammaln(x) {
    const c = [76.18009172947146, -86.50532032941677, 24.01409824083091,
      -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5];
    let y = x, t = x + 5.5;
    t -= (x + 0.5) * Math.log(t);
    let s = 1.000000000190015;
    for (let j = 0; j < 6; j++) s += c[j] / ++y;
    return -t + Math.log(2.5066282746310005 * s / x);
  }
  function betacf(a, b, x) {
    const MAXIT = 300, EPS = 3e-14, FPMIN = 1e-300;
    let qab = a + b, qap = a + 1, qam = a - 1, c = 1, d = 1 - qab * x / qap;
    if (Math.abs(d) < FPMIN) d = FPMIN;
    d = 1 / d; let h = d;
    for (let m = 1; m <= MAXIT; m++) {
      const m2 = 2 * m;
      let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d; h *= d * c;
      aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d; const del = d * c; h *= del;
      if (Math.abs(del - 1) < EPS) break;
    }
    return h;
  }
  function ibeta(x, a, b) { // regularized incomplete beta I_x(a,b)
    if (x <= 0) return 0; if (x >= 1) return 1;
    const bt = Math.exp(gammaln(a + b) - gammaln(a) - gammaln(b) + a * Math.log(x) + b * Math.log(1 - x));
    return x < (a + 1) / (a + b + 2) ? bt * betacf(a, b, x) / a : 1 - bt * betacf(b, a, 1 - x) / b;
  }
  function fcdf(f, d1, d2) { return f <= 0 ? 0 : ibeta(d1 * f / (d1 * f + d2), d1 / 2, d2 / 2); }
  function finv(p, d1, d2) { // quantile of the F distribution by bisection on log scale
    let lo = -40, hi = 40;
    for (let i = 0; i < 200; i++) {
      const mid = (lo + hi) / 2;
      if (fcdf(Math.exp(mid), d1, d2) < p) lo = mid; else hi = mid;
    }
    return Math.exp((lo + hi) / 2);
  }

  /* ---------- helpers ---------- */
  const mean = a => a.reduce((s, v) => s + v, 0) / a.length;
  const sd = a => { const m = mean(a); return Math.sqrt(a.reduce((s, v) => s + (v - m) ** 2, 0) / (a.length - 1)); };

  /* ---------- parse pasted data ---------- */
  function parse(text) {
    const lines = String(text).split(/\r?\n/).map(l => l.trim()).filter(Boolean);
    const rows = []; let header = null, skipped = 0;
    for (const line of lines) {
      const cells = line.split(/[\t,;]+|\s{2,}|\s+/).filter(c => c !== '');
      const nums = cells.map(c => Number(c));
      if (nums.every(Number.isFinite)) rows.push(nums);
      else if (!rows.length && !header) {
        // header row, or a row whose first cell is an id label
        const tail = nums.slice(1);
        if (tail.length && tail.every(Number.isFinite)) rows.push(tail); else header = cells;
      } else {
        const tail = nums.slice(1);
        if (tail.length && tail.every(Number.isFinite)) rows.push(tail); else skipped++;
      }
    }
    if (!rows.length) return { error: 'No numeric rows found.' };
    const k = rows[0].length;
    const bad = rows.filter(r => r.length !== k).length;
    const data = rows.filter(r => r.length === k);
    return { data, k, header, skipped: skipped + bad };
  }

  /* ---------- ICC ---------- */
  function icc(data, alpha) {
    alpha = alpha || 0.05;
    const n = data.length, k = data[0].length;
    if (n < 3 || k < 2) throw new Error('Need at least 3 subjects and 2 sessions or raters.');
    const all = data.flat(), gm = mean(all);
    const rowM = data.map(mean), colM = [];
    for (let j = 0; j < k; j++) colM.push(mean(data.map(r => r[j])));
    let SST = 0; for (const v of all) SST += (v - gm) ** 2;
    const SSR = k * rowM.reduce((s, m) => s + (m - gm) ** 2, 0);
    const SSC = n * colM.reduce((s, m) => s + (m - gm) ** 2, 0);
    const SSE = SST - SSR - SSC, SSW = SST - SSR;
    const dfR = n - 1, dfC = k - 1, dfE = (n - 1) * (k - 1), dfW = n * (k - 1);
    const MSR = SSR / dfR, MSC = SSC / dfC, MSE = SSE / dfE, MSW = SSW / dfW;
    const q = 1 - alpha / 2;

    // ICC(1): one-way random
    const i11 = (MSR - MSW) / (MSR + (k - 1) * MSW), i1k = (MSR - MSW) / MSR;
    const F1 = MSR / MSW, F1L = F1 / finv(q, dfR, dfW), F1U = F1 * finv(q, dfW, dfR);
    // ICC(3): two-way mixed, consistency
    const i31 = (MSR - MSE) / (MSR + (k - 1) * MSE), i3k = (MSR - MSE) / MSR;
    const F3 = MSR / MSE, F3L = F3 / finv(q, dfR, dfE), F3U = F3 * finv(q, dfE, dfR);
    // ICC(2): two-way random, absolute agreement
    const i21 = (MSR - MSE) / (MSR + (k - 1) * MSE + k * (MSC - MSE) / n);
    const i2k = (MSR - MSE) / (MSR + (MSC - MSE) / n);
    const a = k * i21 / (n * (1 - i21)), b = 1 + k * i21 * (n - 1) / (n * (1 - i21));
    const v = (a * MSC + b * MSE) ** 2 / ((a * MSC) ** 2 / dfC + (b * MSE) ** 2 / dfE);
    const FsL = finv(q, dfR, v), FsU = finv(q, v, dfR);
    const L2 = n * (MSR - FsL * MSE) / (FsL * (k * MSC + (k * n - k - n) * MSE) + n * MSR);
    const U2 = n * (FsU * MSR - MSE) / (k * MSC + (k * n - k - n) * MSE + n * FsU * MSR);

    const p = (F, d1, d2) => 1 - fcdf(F, d1, d2);
    const rows = [
      { id: 'ICC1', label: 'ICC(1,1)', model: 'One-way random', type: 'Single measure', value: i11, lo: (F1L - 1) / (F1L + k - 1), hi: (F1U - 1) / (F1U + k - 1), F: F1, df1: dfR, df2: dfW, p: p(F1, dfR, dfW) },
      { id: 'ICC2', label: 'ICC(2,1)', model: 'Two-way random, absolute agreement', type: 'Single measure', value: i21, lo: L2, hi: U2, F: F3, df1: dfR, df2: dfE, p: p(F3, dfR, dfE) },
      { id: 'ICC3', label: 'ICC(3,1)', model: 'Two-way mixed, consistency', type: 'Single measure', value: i31, lo: (F3L - 1) / (F3L + k - 1), hi: (F3U - 1) / (F3U + k - 1), F: F3, df1: dfR, df2: dfE, p: p(F3, dfR, dfE) },
      { id: 'ICC1k', label: 'ICC(1,k)', model: 'One-way random', type: 'Average of k', value: i1k, lo: 1 - 1 / F1L, hi: 1 - 1 / F1U, F: F1, df1: dfR, df2: dfW, p: p(F1, dfR, dfW) },
      { id: 'ICC2k', label: 'ICC(2,k)', model: 'Two-way random, absolute agreement', type: 'Average of k', value: i2k, lo: L2 * k / (1 + L2 * (k - 1)), hi: U2 * k / (1 + U2 * (k - 1)), F: F3, df1: dfR, df2: dfE, p: p(F3, dfR, dfE) },
      { id: 'ICC3k', label: 'ICC(3,k)', model: 'Two-way mixed, consistency', type: 'Average of k', value: i3k, lo: 1 - 1 / F3L, hi: 1 - 1 / F3U, F: F3, df1: dfR, df2: dfE, p: p(F3, dfR, dfE) }
    ];
    return { n, k, gm, sdAll: sd(all), colM, MSR, MSC, MSE, MSW, rows, anova: { SSR, SSC, SSE, SST, dfR, dfC, dfE } };
  }

  /* ---------- SEM / MDC ---------- */
  function semMdc(res, iccValue) {
    const semICC = res.sdAll * Math.sqrt(Math.max(0, 1 - iccValue));
    const semMSE = Math.sqrt(res.MSE);
    return { semICC, semMSE, mdc95: 1.96 * Math.SQRT2 * semICC, mdc90: 1.645 * Math.SQRT2 * semICC };
  }

  /* ---------- Bland-Altman ---------- */
  function blandAltman(x, y) {
    const d = x.map((v, i) => y[i] - v), m = x.map((v, i) => (v + y[i]) / 2);
    const bias = mean(d), s = sd(d), n = d.length;
    const tcrit = tinv(0.975, n - 1);
    return { d, m, bias, sd: s, lo: bias - 1.96 * s, hi: bias + 1.96 * s, biasCI: [bias - tcrit * s / Math.sqrt(n), bias + tcrit * s / Math.sqrt(n)] };
  }
  function tinv(p, df) { return Math.sqrt(finv(2 * p - 1, 1, df)); } // two-sided via F(1,df)

  /* ---------- interpretation (Koo & Li, 2016) ---------- */
  function band(v) { return v < 0.5 ? 'Poor' : v < 0.75 ? 'Moderate' : v < 0.9 ? 'Good' : 'Excellent'; }

  const RL = { parse, icc, semMdc, blandAltman, band, finv, fcdf, mean, sd };
  if (typeof module !== 'undefined' && module.exports) module.exports = RL; else root.RL = RL;
})(typeof window !== 'undefined' ? window : this);
