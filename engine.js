/* trialforest web engine: effect sizes, pooling and heterogeneity. No page code here, so it can be tested in Node. */
(function (root) {
'use strict';
// ---- distributions ------------------------------------------------------
function lgamma(x) {
  const c = [76.18009172947146, -86.50532032941677, 24.01409824083091, -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5];
  if (x < 0.5) return Math.log(Math.PI / Math.abs(Math.sin(Math.PI * x))) - lgamma(1 - x);
  let y = x, t = x + 5.5, s = 1.000000000190015;
  t -= (x + 0.5) * Math.log(t);
  for (const k of c) s += k / ++y;
  return -t + Math.log(2.5066282746310005 * s / x);
}
function pbeta(x, a, b) {
  if (x <= 0) return 0; if (x >= 1) return 1;
  if (x > (a + 1) / (a + b + 2)) return 1 - pbeta(1 - x, b, a);
  const front = Math.exp(lgamma(a + b) - lgamma(a) - lgamma(b) + a * Math.log(x) + b * Math.log(1 - x)) / a;
  let c = 1, d = 1 - (a + b) * x / (a + 1); d = 1 / (Math.abs(d) < 1e-300 ? 1e-300 : d); let h = d;
  for (let m = 1; m < 1000; m++) {
    for (const n of [m * (b - m) * x / ((a + 2 * m - 1) * (a + 2 * m)), -(a + m) * (a + b + m) * x / ((a + 2 * m) * (a + 2 * m + 1))]) {
      d = 1 + n * d; c = 1 + n / c;
      d = 1 / (Math.abs(d) < 1e-300 ? 1e-300 : d); if (Math.abs(c) < 1e-300) c = 1e-300;
      h *= d * c;
    }
    if (Math.abs(d * c - 1) < 1e-14) break;
  }
  return front * h;
}
function pgammaUpper(a, x) {
  if (x <= 0) return 1;
  const f = Math.exp(-x + a * Math.log(x) - lgamma(a));
  if (x < a + 1) { let s = 1 / a, t = s; for (let n = 1; n < 2000; n++) { t *= x / (a + n); s += t; if (t < s * 1e-15) break; } return 1 - s * f; }
  let b = x + 1 - a, c = 1e300, d = 1 / b, h = d;
  for (let i = 1; i < 2000; i++) { const an = -i * (i - a); b += 2; d = 1 / (an * d + b); c = b + an / c; h *= d * c; if (Math.abs(d * c - 1) < 1e-15) break; }
  return f * h;
}
const pchisqUpper = (q, df) => pgammaUpper(df / 2, q / 2);
const p2norm = z => pgammaUpper(0.5, z * z / 2);
const p2t = (t, df) => pbeta(df / (df + t * t), df / 2, 0.5);
function bisect(f, lo, hi) { // f increasing
  for (let i = 0; i < 200; i++) { const m = (lo + hi) / 2; if (f(m) < 0) lo = m; else hi = m; if (hi - lo < 1e-14 * Math.max(1, Math.abs(m))) break; }
  return (lo + hi) / 2;
}
const Z = 1.959963984540054;
const qt975 = df => { let hi = 2; while (p2t(hi, df) > 0.05) hi *= 2; return bisect(t => 0.05 - p2t(t, df), 0, hi); };
const qbeta = (p, a, b) => bisect(x => pbeta(x, a, b) - p, 0, 1);
const sum = a => a.reduce((x, y) => x + y, 0);
const qchisq = (p, df) => { let hi = df + 10; while (1 - pchisqUpper(hi, df) < p) hi *= 2; return bisect(x => 1 - pchisqUpper(x, df) - p, 0, hi); };

// ---- data types ---------------------------------------------------------
const TYPES = {
  binary: { label: 'Event counts (two groups)', cols: ['events_e', 'n_e', 'events_c', 'n_c'], measures: ['RR', 'OR', 'RD'] },
  continuous: { label: 'Means and SDs (two groups)', cols: ['mean_e', 'sd_e', 'n_e', 'mean_c', 'sd_c', 'n_c'], measures: ['MD', 'SMD', 'ROM'] },
  rate: { label: 'Events and person-time', cols: ['events_e', 'time_e', 'events_c', 'time_c'], measures: ['IRR'] },
  generic: { label: 'Reported estimates with 95% CI', cols: ['estimate', 'lower', 'upper'], measures: ['HR', 'RR', 'OR', 'IRR', 'MD', 'SMD', 'RD'] },
  proportion: { label: 'Proportions (one group)', cols: ['events', 'n'], measures: ['PLOGIT', 'PRAW'] },
  correlation: { label: 'Correlations', cols: ['r', 'n'], measures: ['ZCOR'] },
  mean: { label: 'Means (one group)', cols: ['mean', 'sd', 'n'], measures: ['MRAW'] }
};
const NAMES = { RR: 'Risk Ratio', OR: 'Odds Ratio', RD: 'Risk Difference', MD: 'Mean Difference', SMD: 'Standardised Mean Difference', ROM: 'Ratio of Means', IRR: 'Incidence Rate Ratio', HR: 'Hazard Ratio', PLOGIT: 'Proportion (logit)', PRAW: 'Proportion (untransformed)', ZCOR: 'Correlation', MRAW: 'Mean' };
const RATIO = ['RR', 'OR', 'ROM', 'IRR', 'HR'], SINGLE = ['PLOGIT', 'PRAW', 'ZCOR', 'MRAW'];
const isRatio = m => RATIO.includes(m), isSingle = m => SINGLE.includes(m);
const back = (m, x) => isRatio(m) ? Math.exp(x) : m === 'PLOGIT' ? 100 / (1 + Math.exp(-x)) : m === 'PRAW' ? 100 * x : m === 'ZCOR' ? Math.tanh(x) : x;

// ---- one study ----------------------------------------------------------
function cellZero(d, type, m) {
  if (type === 'binary') return d.events_e === 0 || d.events_c === 0 || d.events_e === d.n_e || d.events_c === d.n_c;
  if (type === 'rate') return d.events_e === 0 || d.events_c === 0;
  if (type === 'proportion') return d.events === 0 || d.events === d.n;
  return false;
}
function effect(d, type, m, incr) {
  let y, v, lo, hi;
  if (type === 'binary') {
    const { events_e: a, n_e: n1, events_c: c, n_c: n2 } = d, i = incr;
    if (m !== 'RD' && ((a === 0 && c === 0) || (m === 'OR' && a === n1 && c === n2))) return null;
    // The meta package adds the correction once to each risk-ratio denominator
    if (m === 'RR') { y = Math.log(((a + i) / (n1 + i)) / ((c + i) / (n2 + i))); v = 1 / (a + i) - 1 / (n1 + i) + 1 / (c + i) - 1 / (n2 + i); }
    else if (m === 'OR') { const b = n1 - a, e = n2 - c; y = Math.log((a + i) * (e + i) / ((b + i) * (c + i))); v = 1 / (a + i) + 1 / (b + i) + 1 / (c + i) + 1 / (e + i); }
    else { y = a / n1 - c / n2; v = (a + i) * (n1 - a + i) / Math.pow(n1 + 2 * i, 3) + (c + i) * (n2 - c + i) / Math.pow(n2 + 2 * i, 3); }
  } else if (type === 'continuous') {
    const { mean_e: m1, sd_e: s1, n_e: n1, mean_c: m2, sd_c: s2, n_c: n2 } = d, N = n1 + n2;
    if (m === 'MD') { y = m1 - m2; v = s1 * s1 / n1 + s2 * s2 / n2; }
    else if (m === 'SMD') { const sp = Math.sqrt(((n1 - 1) * s1 * s1 + (n2 - 1) * s2 * s2) / (N - 2)); y = (1 - 3 / (4 * N - 9)) * (m1 - m2) / sp; v = N / (n1 * n2) + y * y / (2 * (N - 3.94)); }
    else { if (m1 / m2 <= 0) return null; y = Math.log(m1 / m2); v = s1 * s1 / (n1 * m1 * m1) + s2 * s2 / (n2 * m2 * m2); }
  } else if (type === 'rate') {
    if (d.events_e === 0 && d.events_c === 0) return null;
    y = Math.log(((d.events_e + incr) / d.time_e) / ((d.events_c + incr) / d.time_c)); v = 1 / (d.events_e + incr) + 1 / (d.events_c + incr);
  } else if (type === 'generic') {
    const f = isRatio(m) ? Math.log : x => x; y = f(d.estimate); v = Math.pow((f(d.upper) - f(d.lower)) / (2 * Z), 2);
  } else if (type === 'proportion') {
    const e = d.events, n = d.n, i = incr;
    if (m === 'PLOGIT') { y = Math.log((e + i) / (n - e + i)); v = 1 / (e + i) + 1 / (n - e + i); }
    else { y = e / n; const p = (e + i) / (n + 2 * i); v = p * (1 - p) / (n + 2 * i); }
    // Exact (Clopper-Pearson) study intervals, as in the R package
    lo = e === 0 ? 0 : 100 * qbeta(0.025, e, n - e + 1); hi = e === n ? 100 : 100 * qbeta(0.975, e + 1, n - e);
  } else if (type === 'correlation') { y = Math.atanh(d.r); v = 1 / (d.n - 3); }
  else { y = d.mean; v = d.sd * d.sd / d.n; }
  if (!isFinite(y) || !isFinite(v) || v <= 0) return null;
  const se = Math.sqrt(v);
  return { y, v, se, est: back(m, y), lo: lo ?? back(m, y - Z * se), hi: hi ?? back(m, y + Z * se) };
}
function effects(rows, o) {
  const anyZero = rows.some(d => cellZero(d, o.type, o.measure));
  return rows.map(d => {
    const z = cellZero(d, o.type, o.measure);
    if (o.correction === 'none' && z && o.measure !== 'RD' && o.measure !== 'PRAW' && !(o.measure === 'RR' && d.events_e > 0 && d.events_c > 0)) return null;
    return effect(d, o.type, o.measure, o.correction === 'all' ? (anyZero ? 0.5 : 0) : o.correction === 'none' ? 0 : z ? 0.5 : 0);
  });
}

// ---- pooling ------------------------------------------------------------
function tau2(y, v, method) {
  const k = y.length; if (k < 2) return 0;
  const w = v.map(x => 1 / x), W = sum(w), mu = sum(y.map((a, i) => a * w[i])) / W;
  const Q = sum(y.map((a, i) => w[i] * (a - mu) ** 2)), ybar = sum(y) / k;
  if (method === 'DL') return Math.max(0, (Q - (k - 1)) / (W - sum(w.map(a => a * a)) / W));
  if (method === 'HS') return Math.max(0, (Q - k) / W);
  if (method === 'HE') return Math.max(0, sum(y.map(a => (a - ybar) ** 2)) / (k - 1) - sum(v) / k);
  if (method === 'SJ') {
    const t0 = sum(y.map(a => (a - ybar) ** 2)) / k; if (!t0) return 0;
    const u = v.map(a => 1 / (a + t0)), m = sum(y.map((a, i) => a * u[i])) / sum(u);
    return t0 * sum(y.map((a, i) => u[i] * (a - m) ** 2)) / (k - 1);
  }
  const at = t => { const u = v.map(a => 1 / (a + t)), U = sum(u), m = sum(y.map((a, i) => a * u[i])) / U; return { u, U, m }; };
  const top = 10 * (sum(y.map(a => (a - ybar) ** 2)) + Math.max(...v)) + 1e-8;
  if (method === 'PM' || method === 'EB') {
    const f = t => { const s = at(t); return k - 1 - sum(y.map((a, i) => s.u[i] * (a - s.m) ** 2)); };
    return f(0) >= 0 ? 0 : bisect(f, 0, top);
  }
  return maximise(t => { const s = at(t); return -0.5 * sum(v.map(a => Math.log(a + t))) - (method === 'ML' ? 0 : 0.5 * Math.log(s.U)) - 0.5 * sum(y.map((a, i) => s.u[i] * (a - s.m) ** 2)); }, top);
}
function maximise(f, top) { // coarse scan on a log grid, then golden section; the likelihood can have a second peak
  const g = [0]; for (let i = 0; i <= 160; i++) g.push(top * Math.pow(10, -10 + i / 16));
  let b = 0; const val = g.map(f); val.forEach((x, i) => { if (x > val[b]) b = i; });
  let lo = g[Math.max(0, b - 1)], hi = g[Math.min(g.length - 1, b + 1)]; const r = (Math.sqrt(5) - 1) / 2;
  let c = hi - r * (hi - lo), d = lo + r * (hi - lo), fc = f(c), fd = f(d);
  for (let i = 0; i < 120 && hi - lo > 1e-13; i++) if (fc > fd) { hi = d; d = c; fd = fc; c = hi - r * (hi - lo); fc = f(c); } else { lo = c; c = d; fc = fd; d = lo + r * (hi - lo); fd = f(d); }
  const t = (lo + hi) / 2; return f(0) >= f(t) ? 0 : t;
}
// ---- rare events: exact conditional likelihood with a normal random effect --
/* Each study contributes the likelihood of its events in group 1 given its total events: noncentral hypergeometric
   for odds ratios, binomial for incidence rate ratios. Proportions use the binomial likelihood itself. No 0.5 is added. */
const GLMM_OK = { binary: 'OR', rate: 'IRR', proportion: 'PLOGIT' };
function binomialPart(x, n, off) {
  const f = th => { const q = th + off, p = 1 / (1 + Math.exp(-q)), l = q > 0 ? -Math.log1p(Math.exp(-q)) : q - Math.log1p(Math.exp(q)); return [x * l + (n - x) * (l - q), x - n * p, -n * p * (1 - p)]; };
  return { f, sat: x === 0 || x === n ? 0 : x * Math.log(x / n) + (n - x) * Math.log(1 - x / n), start: Math.log((x + 0.5) / (n - x + 0.5)) - off };
}
function hypergeometricPart(a, n1, c, n2) { // log-likelihood up to a constant; sums only the terms that matter around the mode
  const m = a + c, lo = Math.max(0, m - n2), hi = Math.min(m, n1), lr = u => Math.log((n1 - u) * (m - u) / ((u + 1) * (n2 - m + u + 1))); // log ratio of term u + 1 to term u at log odds ratio 0
  const LW = [0]; for (let u = lo; u < hi; u++) LW.push(LW[u - lo] + lr(u));
  const memo = new Map(), H = 0.02;
  const exact = th => { // the terms are log-concave, so walk out from the largest
    let i = 0, j = hi - lo; while (i < j) { const q = (i + j) >> 1; if (LW[q + 1] - LW[q] + th > 0) i = q + 1; else j = q; }
    const top = LW[i] + i * th; let s0 = 0, s1 = 0, s2 = 0; const add = q => { const w = Math.exp(LW[q] + q * th - top); s0 += w; s1 += w * (q - i); s2 += w * (q - i) ** 2; return w > 1e-17; };
    for (let q = i; q <= hi - lo && add(q); q++); for (let q = i - 1; q >= 0 && add(q); q--);
    const e = s1 / s0; return [(a - lo - i) * th - LW[i] + LW[a - lo] - Math.log(s0), a - lo - i - e, -(s2 / s0 - e * e)];
  };
  const knot = i => { let v = memo.get(i); if (!v) { v = exact(i * H); memo.set(i, v); } return v; };
  const f = th => { const i = Math.floor(th / H), t = th / H - i, A = knot(i), B = knot(i + 1), t2 = t * t, t3 = t2 * t; // cubic Hermite interpolation between exact values
    return [(2 * t3 - 3 * t2 + 1) * A[0] + (t3 - 2 * t2 + t) * H * A[1] + (3 * t2 - 2 * t3) * B[0] + (t3 - t2) * H * B[1], (2 * t3 - 3 * t2 + 1) * A[1] + (t3 - 2 * t2 + t) * H * A[2] + (3 * t2 - 2 * t3) * B[1] + (t3 - t2) * H * B[2], A[2] + t * (B[2] - A[2])]; };
  const start = Math.log((a + 0.5) * (n2 - c + 0.5) / ((n1 - a + 0.5) * (c + 0.5))); let sat = 0;
  if (a > lo && a < hi) { let th = start; for (let k = 0; k < 60; k++) { const g = exact(th), d = Math.max(-1, Math.min(1, -g[1] / g[2])); th += d; if (Math.abs(d) < 1e-10) break; } sat = exact(th)[0]; }
  return { f, sat, start };
}
function marginal(part, mu, tau) { // log of the integral over the random effect, with its derivatives in mu and tau
  if (!(tau > 0)) { const g = part.f(mu); return [g[0], g[1], 0, g[2]]; }
  let z = 0; for (let k = 0; k < 80; k++) { const g = part.f(mu + tau * z), d = Math.max(-2, Math.min(2, (tau * g[1] - z) / (1 - tau * tau * g[2]))); z += d; if (Math.abs(d) < 1e-9) break; }
  const g0 = part.f(mu + tau * z), top = g0[0] - z * z / 2, h = 0.45 / Math.sqrt(1 - tau * tau * g0[2]); let s = 0, a = 0, b = 0, c = 0;
  const add = q => { const g = part.f(mu + tau * q), w = Math.exp(g[0] - q * q / 2 - top); s += w; a += w * g[1]; b += w * g[1] * q; c += w * (g[2] + g[1] * g[1]); return w > 1e-15; };
  add(z); for (let i = 1; i < 4000 && add(z + i * h); i++); for (let i = 1; i < 4000 && add(z - i * h); i++);
  return [top + Math.log(s * h / 2.5066282746310002), a / s, b / s, c / s - (a / s) ** 2];
}
function glmm(rows, type) {
  const parts = [], used = []; let x = 0, n = 0;
  rows.forEach((d, i) => {
    if (type === 'proportion') { parts.push(binomialPart(d.events, d.n, 0)); x += d.events; n += d.n; used.push(i); return; }
    const m = d.events_e + d.events_c; if (m === 0 || (type === 'binary' && m === d.n_e + d.n_c)) return; // carries no information about the ratio
    parts.push(type === 'rate' ? binomialPart(d.events_e, m, Math.log(d.time_e / d.time_c)) : hypergeometricPart(d.events_e, d.n_e, d.events_c, d.n_c)); used.push(i);
    if (type === 'rate') { x += d.events_e; n += m; } else { x += d.events_e - Math.max(0, m - d.n_c); n += Math.min(m, d.n_e) - Math.max(0, m - d.n_c); }
  });
  const k = parts.length; if (!k || x === 0 || x === n) return null; // every event on one side: no finite estimate
  const total = (mu, t) => { const r = [0, 0, 0, 0]; for (const p of parts) { const g = marginal(p, mu, t); for (let j = 0; j < 4; j++) r[j] += g[j]; } return r; };
  let last = sum(parts.map(p => p.start)) / k;
  const best = t => { let mu = last, g = total(mu, t); for (let i = 0; i < 100; i++) { let d = Math.max(-1, Math.min(1, g[3] < 0 ? -g[1] / g[3] : Math.sign(g[1]) * 0.5)), q = total(mu + d, t); while (q[0] < g[0] - 1e-9 && Math.abs(d) > 1e-10) { d /= 2; q = total(mu + d, t); } mu += d; g = q; if (Math.abs(d) < 1e-9) break; } last = mu; return { mu, g, t }; };
  const f0 = best(0), Q = Math.max(0, 2 * (sum(parts.map(p => p.sat)) - f0.g[0])); let fit = f0;
  if (k > 1) {
    const grid = [0]; for (let t = 0.02; t < 6; t *= 1.35) grid.push(t); const val = grid.map(t => best(t)); let b = 0; val.forEach((v, i) => { if (v.g[0] > val[b].g[0]) b = i; });
    let lo = grid[Math.max(0, b - 1)], hi = grid[Math.min(grid.length - 1, b + 1)]; last = val[b].mu; const r = (Math.sqrt(5) - 1) / 2; let c = hi - r * (hi - lo), d = lo + r * (hi - lo), fc = best(c), fd = best(d);
    for (let i = 0; i < 60 && hi - lo > 1e-6; i++) if (fc.g[0] > fd.g[0]) { hi = d; d = c; fd = fc; c = hi - r * (hi - lo); fc = best(c); } else { lo = c; c = d; fc = fd; d = lo + r * (hi - lo); fd = best(d); }
    const e = best((lo + hi) / 2); if (e.t > 1e-3 && e.g[0] > f0.g[0] + 1e-9) fit = e;
  }
  let info = -fit.g[3];
  if (fit.t > 0) { const h = Math.min(1e-3, fit.t / 4), a = total(fit.mu, fit.t + h), b = total(fit.mu, fit.t - h), hmt = -(a[1] - b[1]) / (2 * h), htt = -(a[2] - b[2]) / (2 * h); if (htt > 0) { const q = info - hmt * hmt / htt; if (q > 0) info = q; } }
  return { k, mu: fit.mu, se: Math.sqrt(1 / info), tau2: fit.t ** 2, Q, used, ll: fit.g[0] };
}
/* Typical within-study variance (Higgins and Thompson) */
const typical = v => { const w = v.map(a => 1 / a), W = sum(w); return v.length > 1 ? (v.length - 1) * W / (W * W - sum(w.map(a => a * a))) : NaN; };
function pool(rows, es, o) {
  if (o.pooling === 'GLMM' && o.model === 'random') return poolGlmm(rows, es, o);
  const idx = es.map((e, i) => e ? i : -1).filter(i => i >= 0), k = idx.length;
  if (!k) return null;
  const y = idx.map(i => es[i].y), v = idx.map(i => es[i].v), w = v.map(x => 1 / x);
  const random = o.model === 'random';
  let mu, se, t2 = tau2(y, v, o.tau), ww = random ? v.map(x => 1 / (x + t2)) : w, Q, muF = sum(y.map((a, i) => a * w[i])) / sum(w);
  Q = sum(y.map((a, i) => w[i] * (a - muF) ** 2));
  mu = sum(y.map((a, i) => a * ww[i])) / sum(ww); se = Math.sqrt(1 / sum(ww));
  const classic = se; let df = null;
  if (!random && o.type === 'binary' && o.pooling === 'MH') {
    const T = idx.map(i => { const d = rows[i], z = cellZero(d, o.type, o.measure), c = o.correction === 'none' ? 0 : z || o.correction === 'all' && idx.some(j => cellZero(rows[j], o.type, o.measure)) ? 0.5 : 0;
      const a = d.events_e + c, b = d.n_e - d.events_e + c, e = d.events_c + c, f = d.n_c - d.events_c + c; return { a, b, c: e, d: f, n1: a + b, n2: e + f, N: a + b + e + f }; });
    if (o.measure === 'RR') {
      ww = T.map(t => t.c * t.n1 / t.N); const R = sum(T.map(t => t.a * t.n2 / t.N)), S = sum(ww); mu = Math.log(R / S);
      se = Math.sqrt(sum(T.map(t => (t.n1 * t.n2 * (t.a + t.c) - t.a * t.c * t.N) / (t.N * t.N))) / (R * S));
    } else if (o.measure === 'OR') {
      const A = T.map(t => t.a * t.d / t.N), B = T.map(t => t.b * t.c / t.N), P = T.map(t => (t.a + t.d) / t.N), H = T.map(t => (t.b + t.c) / t.N), SA = sum(A), SB = sum(B);
      ww = B; mu = Math.log(SA / SB);
      se = Math.sqrt(0.5 * (sum(P.map((p, i) => p * A[i])) / SA ** 2 + sum(P.map((p, i) => p * B[i] + H[i] * A[i])) / (SA * SB) + sum(H.map((h, i) => h * B[i])) / SB ** 2));
    } else {
      ww = T.map(t => t.n1 * t.n2 / t.N); mu = sum(T.map((t, i) => ww[i] * (rows[idx[i]].events_e / rows[idx[i]].n_e - rows[idx[i]].events_c / rows[idx[i]].n_c))) / sum(ww);
      se = Math.sqrt(sum(T.map(t => (t.a * t.b * t.n2 ** 3 + t.c * t.d * t.n1 ** 3) / (t.n1 * t.n2 * t.N ** 2)))) / sum(ww);
    }
    // The meta package measures Q from the Mantel-Haenszel mean only with the DerSimonian-Laird setting
    if (o.tau === 'DL') Q = sum(y.map((a, i) => w[i] * (a - mu) ** 2));
  }
  if (!random && o.type === 'binary' && o.pooling === 'Peto' && o.measure === 'OR') {
    const T = idx.map(i => { const d = rows[i], N = d.n_e + d.n_c, m1 = d.events_e + d.events_c; return { O: d.events_e - d.n_e * m1 / N, V: d.n_e * d.n_c * m1 * (N - m1) / (N * N * (N - 1)) }; });
    ww = T.map(t => t.V); mu = sum(T.map(t => t.O)) / sum(ww); se = 1 / Math.sqrt(sum(ww)); Q = sum(T.map(t => t.V * (t.O / t.V - mu) ** 2));
  }
  let crit = Z;
  if (random && o.ci === 'HK' && k > 1) { se = Math.sqrt(sum(y.map((a, i) => ww[i] * (a - mu) ** 2)) / (k - 1) / sum(ww)); df = k - 1; crit = qt975(df); }
  const stat = mu / se, W = sum(ww), weights = es.map(() => 0); idx.forEach((j, i) => { weights[j] = 100 * ww[i] / W; });
  const pi = random && o.prediction && k >= 3 ? (q => [mu - q, mu + q])(o.rule ? (o.ci === 'HK' ? qt975(k - 1) : Z) * Math.sqrt(se ** 2 + t2) : qt975(k - 1) * Math.sqrt(classic ** 2 + t2)) : null;
  return { k, mu, se, stat, df, p: df ? p2t(stat, df) : p2norm(stat), est: back(o.measure, mu), lo: back(o.measure, mu - crit * se), hi: back(o.measure, mu + crit * se),
    pi: pi && pi.map(x => back(o.measure, x)), tau2: t2, Q, dfQ: k - 1, pQ: k > 1 ? pchisqUpper(Q, k - 1) : NaN, I2: k > 1 ? (o.rule ? 100 * t2 / (t2 + typical(v)) : Q > 0 ? Math.max(0, 100 * (Q - (k - 1)) / Q) : 0) : NaN, weights };
}
function poolGlmm(rows, es, o) {
  const g = glmm(rows, o.type); if (!g) return null;
  const { k, mu, se, tau2: t2, Q } = g, m = o.measure, ok = g.used.filter(i => es[i]), s2 = typical(ok.map(i => es[i].v)), w = es.map((e, i) => e && g.used.includes(i) ? 1 / (e.v + t2) : 0), W = sum(w), q = k >= 3 && o.prediction ? qt975(k - 1) * Math.sqrt(se * se + t2) : 0;
  // This model has no study weights; these only set the size of the markers
  return { k, mu, se, stat: mu / se, df: null, p: p2norm(mu / se), est: back(m, mu), lo: back(m, mu - Z * se), hi: back(m, mu + Z * se), pi: q ? [back(m, mu - q), back(m, mu + q)] : null, tau2: t2, Q, dfQ: k - 1, pQ: k > 1 ? pchisqUpper(Q, k - 1) : NaN, I2: k > 1 ? 100 * t2 / (t2 + s2) : NaN, weights: w.map(x => 100 * x / W), noWeights: true };
}
// ---- how sure the heterogeneity estimates are -----------------------------
function hetero(a) {
  const e = a.es.filter(Boolean), y = e.map(x => x.y), v = e.map(x => x.v), k = e.length, o = a.o, df = k - 1; if (k < 2) return null;
  const t2 = o.pooling === 'GLMM' && o.model === 'random' ? a.all.tau2 : tau2(y, v, o.tau), s2 = typical(v), w = v.map(x => 1 / x), m = sum(y.map((q, i) => q * w[i])) / sum(w), Q = sum(y.map((q, i) => w[i] * (q - m) ** 2));
  const I2q = Q > 0 ? Math.max(0, 100 * (Q - df) / Q) : 0, share = t => 100 * t / (t + s2); let ci = null, I2ci = null, note = '';
  if (k > 2) { // Q-profile limits for the between-study variance
    const gen = t => { const u = v.map(x => 1 / (x + t)), U = sum(u), c = sum(y.map((q, i) => q * u[i])) / U; return sum(y.map((q, i) => u[i] * (q - c) ** 2)); }, at = p => { const q = qchisq(p, df); if (gen(0) <= q) return 0; let hi = Math.max(s2, 1e-8); while (gen(hi) > q && hi < 1e12) hi *= 2; return bisect(t => q - gen(t), 0, hi); };
    ci = [at(0.975), at(0.025)]; if (t2 < ci[0] - 1e-9 || t2 > ci[1] + 1e-9) note = 'outside';
    const lnH = 0.5 * Math.log(Math.max(1, Q / df)), s = Q <= k ? Math.sqrt((1 - 1 / (3 * (k - 2) ** 2)) / (2 * (k - 2))) : 0.5 * (Math.log(Q) - Math.log(df)) / (Math.sqrt(2 * Q) - Math.sqrt(2 * k - 3)), H = [-1, 1].map(z => Math.max(1, Math.exp(lnH + z * Z * s)));
    I2ci = H.map(h => 100 * (h * h - 1) / (h * h));
  }
  return { k, tau2: t2, tau: Math.sqrt(t2), tau2ci: ci, I2q, I2qci: I2ci, I2t: share(t2), I2tci: ci && ci.map(share), typical: s2, Q, df, p: pchisqUpper(Q, df), note };
}
function analyse(rows, options) {
  const o = Object.assign({ type: 'binary', measure: 'RR', model: 'random', pooling: 'Inverse', tau: 'REML', ci: 'Wald', prediction: true, correction: 'only0', subgroups: true }, options);
  let es = effects(rows, o);
  if (o.pooling === 'Peto' && o.model === 'common' && o.type === 'binary') es = rows.map(d => {
    const N = d.n_e + d.n_c, m = d.events_e + d.events_c, V = d.n_e * d.n_c * m * (N - m) / (N * N * (N - 1)); if (!(V > 0)) return null;
    const y = (d.events_e - d.n_e * m / N) / V, se = 1 / Math.sqrt(V); return { y, v: 1 / V, se, est: Math.exp(y), lo: Math.exp(y - Z * se), hi: Math.exp(y + Z * se) }; });
  // Cochrane's advice: Hartung-Knapp when the estimated variance is above zero and there are more than two studies, otherwise Wald
  let po = o, ciUsed = o.model === 'random' ? o.ci : 'Wald';
  if (o.pooling === 'GLMM' && o.model === 'random') ciUsed = 'Wald';
  else if (o.ci === 'Cochrane') { const e = es.filter(Boolean), v = e.map(x => x.v), t = e.length > 2 && o.model === 'random' ? tau2(e.map(x => x.y), v, o.tau) : 0; ciUsed = t > 1e-6 * Math.min(...v) ? 'HK' : 'Wald'; po = Object.assign({}, o, { ci: ciUsed, rule: o.model === 'random' }); }
  const all = pool(rows, es, po), out = { o, rows, es, all, groups: null, ciUsed };
  if (o.subgroups && rows.some(d => d.pop)) {
    const names = [...new Set(rows.map(d => d.pop))];
    // Correction "all" is decided on the whole outcome, so reuse the study estimates
    out.groups = names.map(name => { const ix = rows.map((d, i) => d.pop === name ? i : -1).filter(i => i >= 0); return { name, ix, fit: pool(ix.map(i => rows[i]), ix.map(i => es[i]), Object.assign({}, po, { prediction: false })) }; });
    const g = out.groups.filter(x => x.fit);
    if (g.length > 1) {
      const w = g.map(x => 1 / x.fit.se ** 2), m = sum(g.map((x, i) => w[i] * x.fit.mu)) / sum(w), Q = sum(g.map((x, i) => w[i] * (x.fit.mu - m) ** 2));
      out.between = { Q, df: g.length - 1, p: pchisqUpper(Q, g.length - 1) };
    }
  }
  return out;
}
const pooledRows = a => a.rows.filter((d, i) => a.es[i]);
function leaveOneOut(a) { const r = a.rows; return r.map((d, i) => a.es[i] && a.all.k > 1 ? { name: d.study, fit: analyse(r.filter((_, j) => j !== i), Object.assign({}, a.o, { subgroups: false })).all } : null).filter(x => x && x.fit); }
function cumulative(a) {
  let r = pooledRows(a); if (r.every(d => isFinite(d.year) && d.year !== '' && d.year != null)) r = r.map((d, i) => [d, i]).sort((x, y) => x[0].year - y[0].year || x[1] - y[1]).map(x => x[0]);
  return r.map((d, i) => ({ name: d.study, fit: analyse(r.slice(0, i + 1), Object.assign({}, a.o, { subgroups: false, prediction: false })).all })).filter(x => x.fit);
}
function egger(a) {
  const e = a.es.filter(Boolean), k = e.length; if (k < 3) return null;
  const x = e.map(s => 1 / s.se), y = e.map(s => s.y / s.se), mx = sum(x) / k, my = sum(y) / k, sxx = sum(x.map(b => (b - mx) ** 2));
  if (!(sxx > 1e-12)) return null;
  const b = sum(x.map((c, i) => (c - mx) * (y[i] - my))) / sxx, a0 = my - b * mx, s2 = sum(x.map((c, i) => (y[i] - a0 - b * c) ** 2)) / (k - 2), se = Math.sqrt(s2 * (1 / k + mx * mx / sxx));
  return { k, bias: a0, se, t: a0 / se, p: p2t(a0 / se, k - 2) };
}
function regress(a, name) { // one numeric covariate, REML
  const use = a.rows.map((d, i) => a.es[i] && d[name] !== '' && d[name] != null && isFinite(d[name]) ? { x: +d[name], y: a.es[i].y, v: a.es[i].v, study: d.study, est: a.es[i].est } : null).filter(Boolean), k = use.length;
  if (k < 3 || new Set(use.map(u => u.x)).size < 2) return null;
  const c = sum(use.map(u => u.x)) / k; // centring keeps the arithmetic stable
  const fit = t => { const w = use.map(u => 1 / (u.v + t)), S = sum(w), Sx = sum(use.map((u, i) => w[i] * (u.x - c))), Sxx = sum(use.map((u, i) => w[i] * (u.x - c) ** 2)), Sy = sum(use.map((u, i) => w[i] * u.y)), Sxy = sum(use.map((u, i) => w[i] * (u.x - c) * u.y)), D = S * Sxx - Sx * Sx, b1 = (S * Sxy - Sx * Sy) / D, b0 = (Sy - b1 * Sx) / S;
    return { w, D, S, Sx, Sxx, b0, b1, rss: sum(use.map((u, i) => w[i] * (u.y - b0 - b1 * (u.x - c)) ** 2)) }; };
  const top = 10 * (sum(use.map(u => (u.y - sum(use.map(z => z.y)) / k) ** 2)) + Math.max(...use.map(u => u.v))) + 1e-8;
  const t2 = maximise(t => { const f = fit(t); return -0.5 * sum(use.map(u => Math.log(u.v + t))) - 0.5 * Math.log(f.D) - 0.5 * f.rss; }, top), f = fit(t2);
  let v1 = f.S / f.D, crit = Z, df = null; if (a.ciUsed === 'HK') { v1 *= f.rss / (k - 2); df = k - 2; crit = qt975(df); }
  const se = Math.sqrt(v1);
  return { k, slope: f.b1, se, lo: f.b1 - crit * se, hi: f.b1 + crit * se, p: df ? p2t(f.b1 / se, df) : p2norm(f.b1 / se), tau2: t2, points: use.map((u, i) => Object.assign(u, { w: f.w[i] })), line: x => back(a.o.measure, f.b0 + f.b1 * (x - c)) };
}
function baujat(a) {
  const e = a.rows.map((d, i) => a.es[i] ? { study: d.study, y: a.es[i].y, w: 1 / a.es[i].v } : null).filter(Boolean); if (e.length < 3) return null;
  const W = sum(e.map(s => s.w)), mu = sum(e.map(s => s.w * s.y)) / W;
  return e.map(s => { const W1 = W - s.w, m1 = (W * mu - s.w * s.y) / W1; return { study: s.study, x: s.w * (s.y - mu) ** 2, y: (m1 - mu) ** 2 * W1 }; });
}
function compare(a) {
  const o = a.o, rows = [{ name: 'Main analysis', o }], add = (name, c) => { const n = Object.assign({}, o, c); if (Object.keys(n).some(k => n[k] !== o[k])) rows.push({ name, o: n }); };
  if (o.type !== 'generic') for (const m of TYPES[o.type].measures) if (m !== o.measure) add(NAMES[m], { measure: m, pooling: 'Inverse' });
  add('Common effect, inverse variance', { model: 'common', pooling: 'Inverse' });
  if (o.type === 'binary') { add('Common effect, Mantel-Haenszel', { model: 'common', pooling: 'MH' }); add('Common effect, Peto odds ratio', { model: 'common', pooling: 'Peto', measure: 'OR' }); }
  if (GLMM_OK[o.type]) add(`Random effects, exact likelihood (GLMM)${GLMM_OK[o.type] === o.measure ? '' : ', ' + NAMES[GLMM_OK[o.type]].toLowerCase()}`, { model: 'random', pooling: 'GLMM', measure: GLMM_OK[o.type], ci: 'Wald', correction: 'only0' });
  if (a.rows.some(d => cellZero(d, o.type, o.measure) && effect(d, o.type, o.measure, 0.5))) add('No continuity correction', { correction: 'none' });
  add('Random effects, Cochrane rule', { model: 'random', tau: 'REML', ci: 'Cochrane', pooling: 'Inverse' });
  for (const t of ['REML', 'DL', 'PM', 'SJ']) for (const c of ['Wald', 'HK']) add(`Random effects, ${t}, ${c === 'HK' ? 'Hartung-Knapp' : 'Wald'}`, { model: 'random', tau: t, ci: c, pooling: 'Inverse' });
  return rows.map(r => ({ name: r.name, measure: r.o.measure, fit: analyse(a.rows, Object.assign({}, r.o, { subgroups: false })).all })).filter(r => r.fit);
}
function absolute(a) {
  if (a.o.type !== 'binary' || !['RR', 'OR'].includes(a.o.measure)) return null;
  const risk = sum(a.rows.map(d => d.events_c)) / sum(a.rows.map(d => d.n_c)); if (!(risk > 0 && risk < 1)) return null;
  const f = x => 1000 * ((a.o.measure === 'RR' ? Math.min(1, risk * x) : risk * x / (1 - risk + risk * x)) - risk);
  return { risk: 1000 * risk, diff: f(a.all.est), lo: f(a.all.lo), hi: f(a.all.hi) };
}
root.MA = { hetero, GLMM_OK, lib: { glmm, typical, qchisq, p2norm, p2t, qt975, pchisqUpper, bisect, maximise, tau2, qbeta, pbeta }, TYPES, NAMES, isRatio, isSingle, back, analyse, leaveOneOut, cumulative, egger, regress, baujat, compare, absolute, cellZero, Z };
if (typeof module !== 'undefined') module.exports = root.MA;
})(typeof self !== 'undefined' ? self : globalThis);
