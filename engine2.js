/* trialforest web engine, part 2: network, diagnostic, Bayesian, multilevel, dose-response, regression, trim and fill, sequential. */
(function (root) {
'use strict';
const MA = root.MA || require('./engine.js'), sum = a => a.reduce((x, y) => x + y, 0), Z = MA.Z, { p2norm, p2t, qt975, pchisqUpper, bisect, maximise, tau2: tau2u } = MA.lib;
const pnorm = z => z < 0 ? p2norm(z) / 2 : 1 - p2norm(z) / 2;
const dnorm = z => Math.exp(-z * z / 2) / 2.5066282746310002;
// ---- matrices -----------------------------------------------------------
const mat = (r, c, f = () => 0) => Array.from({ length: r }, (_, i) => Array.from({ length: c }, (_, j) => f(i, j)));
const T = A => mat(A[0].length, A.length, (i, j) => A[j][i]);
const mul = (A, B) => mat(A.length, B[0].length, (i, j) => { let s = 0; for (let k = 0; k < B.length; k++) s += A[i][k] * B[k][j]; return s; });
const add = (A, B, k = 1) => A.map((r, i) => r.map((x, j) => x + k * B[i][j]));
function inv(A) { // Gauss-Jordan with pivoting; also returns log|A|
  const n = A.length, M = A.map((r, i) => [...r, ...r.map((_, j) => +(i === j))]); let ld = 0;
  for (let i = 0; i < n; i++) { let p = i; for (let k = i + 1; k < n; k++) if (Math.abs(M[k][i]) > Math.abs(M[p][i])) p = k; const d = M[p][i]; if (!(Math.abs(d) > 1e-300)) return null; [M[i], M[p]] = [M[p], M[i]]; ld += Math.log(Math.abs(d)); for (let j = 0; j < 2 * n; j++) M[i][j] /= d;
    for (let k = 0; k < n; k++) if (k !== i) { const f = M[k][i]; if (f) for (let j = 0; j < 2 * n; j++) M[k][j] -= f * M[i][j]; } }
  const R = M.map(r => r.slice(n)); R.logdet = ld; return R;
}
function simplex(f, x0, step = 0.5) { // Nelder-Mead minimiser, restarted until it stops improving
  let best = x0, fb = f(x0);
  for (let rep = 0; rep < 6; rep++) {
    const n = x0.length, s = [best, ...best.map((_, i) => best.map((v, j) => i === j ? v + step : v))].map(x => ({ x, f: f(x) }));
    for (let it = 0; it < 600; it++) {
      s.sort((a, b) => a.f - b.f); if (Math.abs(s[n].f - s[0].f) < 1e-13) break;
      const c = s[0].x.map((_, j) => sum(s.slice(0, n).map(p => p.x[j])) / n), at = k => { const x = c.map((v, j) => v + k * (s[n].x[j] - v)); return { x, f: f(x) }; }, r = at(-1);
      if (r.f < s[0].f) { const e = at(-2); s[n] = e.f < r.f ? e : r; } else if (r.f < s[n - 1].f) s[n] = r; else { const q = at(r.f < s[n].f ? -0.5 : 0.5); if (q.f < Math.min(r.f, s[n].f)) s[n] = q; else for (let i = 1; i <= n; i++) { const x = s[i].x.map((v, j) => (v + s[0].x[j]) / 2); s[i] = { x, f: f(x) }; } }
    }
    s.sort((a, b) => a.f - b.f); const gain = fb - s[0].f; best = s[0].x; fb = s[0].f; step *= 0.4; if (rep > 1 && gain < 1e-10) break;
  }
  return { x: best, f: fb };
}
const wald = (est, se) => ({ mu: est, se, lo: est - Z * se, hi: est + Z * se, z: est / se, p: p2norm(est / se) });

// ---- network meta-analysis (frequentist, contrast-based GLS) --------------
/* studies: [{study, arms:[{t, y, v}]}] where y is any arm-level summary and v its variance (only differences are used) */
function network(studies, o) {
  const treats = [...new Set(studies.flatMap(s => s.arms.map(a => a.t)))].sort((a, b) => a.localeCompare(b, 'en', { sensitivity: 'base' })), n = treats.length, ix = t => treats.indexOf(t);
  const comp = treats.map((_, i) => i), find = i => comp[i] === i ? i : (comp[i] = find(comp[i])); studies.forEach(s => s.arms.forEach(a => { comp[find(ix(a.t))] = find(ix(s.arms[0].t)); }));
  if (new Set(comp.map((_, i) => find(i))).size > 1) return { error: 'The network is not connected: ' + [...new Set(comp.map((_, i) => find(i)))].map(c => treats.filter((_, i) => find(i) === c).join(', ')).join(' | ') + '. Every treatment must be linked through at least one study.' };
  const B = studies.map(s => { const b = s.arms[0], r = s.arms.slice(1), k = r.length; return { y: r.map(a => [a.y - b.y]), V: mat(k, k, (i, j) => b.v + (i === j ? r[i].v : 0)), O: mat(k, k, (i, j) => i === j ? 1 : 0.5), X: r.map(a => { const x = Array(n - 1).fill(0); if (ix(a.t)) x[ix(a.t) - 1] = 1; if (ix(b.t)) x[ix(b.t) - 1] -= 1; return x; }) }; });
  const fit = (t, blocks = B, cols = null) => { const p = cols ? cols.length : n - 1, X = b => cols ? b.X.map(r => cols.map(c => r[c])) : b.X; let I = mat(p, p), U = mat(p, 1), ld = 0; const W = blocks.map(b => { const w = inv(add(b.V, b.O, t)); ld += w.logdet; return w; });
    blocks.forEach((b, i) => { const XW = mul(T(X(b)), W[i]); I = add(I, mul(XW, X(b))); U = add(U, mul(XW, b.y)); }); const C = inv(I); if (!C) return null; const d = mul(C, U); let Q = 0; blocks.forEach((b, i) => { const r = add(b.y, mul(X(b), d), -1); Q += mul(mul(T(r), W[i]), r)[0][0]; }); return { d, C, Q, W, ll: -0.5 * (ld + C.logdet + Q) }; };
  const f0 = fit(0), df = sum(B.map(b => b.y.length)) - (n - 1); let t2 = 0;
  if (df > 0) {
    if (o.tau === 'REML') { const top = 10 * (Math.max(...B.flatMap(b => b.y.map(v => v[0] ** 2))) + Math.max(...B.flatMap(b => b.V.map((r, i) => r[i])))) ; t2 = maximise(t => fit(t).ll, top); }
    else { let tr = 0, M = mat(n - 1, n - 1); B.forEach((b, i) => { const WO = mul(f0.W[i], b.O); tr += sum(WO.map((r, j) => r[j])); M = add(M, mul(mul(mul(T(b.X), WO), f0.W[i]), b.X)); }); tr -= sum(mul(f0.C, M).map((r, j) => r[j])); t2 = Math.max(0, (f0.Q - df) / tr); }
  }
  const model = o.model === 'common' ? 0 : t2, f = fit(model), D = i => i ? f.d[i - 1][0] : 0, C = (i, j) => i && j ? f.C[i - 1][j - 1] : 0;
  const est = (i, j) => { const m = D(i) - D(j), r = wald(m, Math.sqrt(Math.max(0, C(i, i) + C(j, j) - 2 * C(i, j)))); const dfp = df; if (o.model !== 'common' && dfp > 0) { const q = qt975(dfp) * Math.sqrt(r.se ** 2 + t2); r.pi = [m - q, m + q]; } return r; };
  // Direct evidence, and indirect evidence by back-calculation
  const pairs = []; for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) {
    const s = studies.map(x => { const a = x.arms.find(a => a.t === treats[i]), b = x.arms.find(a => a.t === treats[j]); return a && b ? { study: x.study, y: a.y - b.y, v: a.v + b.v } : null; }).filter(Boolean), net = est(i, j), r = { a: treats[i], b: treats[j], k: s.length, net, studies: s };
    if (s.length) { const w = s.map(q => 1 / (q.v + model)), W = sum(w); r.direct = wald(sum(s.map((q, k) => q.y * w[k])) / W, Math.sqrt(1 / W)); r.prop = Math.min(1, (net.se / r.direct.se) ** 2);
      if (r.prop < 1 - 1e-6) { const m = (net.mu - r.prop * r.direct.mu) / (1 - r.prop); r.indirect = wald(m, net.se / Math.sqrt(1 - r.prop)); const g = r.direct.mu - m, se = Math.hypot(r.direct.se, r.indirect.se); r.diff = wald(g, se); } } else { r.indirect = net; r.prop = 0; }
    pairs.push(r); }
  // Design-by-treatment inconsistency
  const designs = {}; studies.forEach((s, i) => { const k = s.arms.map(a => a.t).sort().join(' | '); (designs[k] = designs[k] || []).push(i); }); let Qw = 0, dw = 0;
  for (const k in designs) { const id = designs[k], b = id.map(i => { const s = studies[i], arms = s.arms.slice().sort((x, y) => x.t < y.t ? -1 : 1), z = arms[0], r = arms.slice(1); return { y: r.map(a => [a.y - z.y]), V: mat(r.length, r.length, (i, j) => z.v + (i === j ? r[i].v : 0)), O: mat(r.length, r.length), X: mat(r.length, r.length, (i, j) => +(i === j)) }; }), q = fit(0, b, b[0].X[0].map((_, j) => j)); Qw += q.Q; dw += (id.length - 1) * b[0].y.length; }
  const good = o.higher ? 1 : -1, pscore = treats.map((_, i) => sum(treats.map((_, j) => { if (i === j) return 0; const e = est(i, j); return pnorm(good * e.mu / e.se); })) / (n - 1));
  const qi = Math.max(0, f0.Q - Qw), di = df - dw;
  return { treats, n, k: studies.length, est, pairs, tau2: t2, Q: f0.Q, df, pQ: df > 0 ? pchisqUpper(f0.Q, df) : NaN, I2: df > 0 && f0.Q > 0 ? Math.max(0, 100 * (f0.Q - df) / f0.Q) : 0, within: { Q: Qw, df: dw }, between: di > 0 ? { Q: qi, df: di, p: pchisqUpper(qi, di) } : null, pscore, designs: Object.keys(designs).length, studies };
}
/* Contrast rows of one study -> arm values; needs every pair in a multi-arm study */
function armsFromPairs(rows) {
  const ts = [...new Set(rows.flatMap(r => [r.t1, r.t2]))], k = ts.length; if (k === 2 && rows.length === 1) return [{ t: rows[0].t1, y: rows[0].y, v: rows[0].v / 2 }, { t: rows[0].t2, y: 0, v: rows[0].v / 2 }];
  if (rows.length !== k * (k - 1) / 2) return null; const V = mat(k, k), Y = mat(k, k); rows.forEach(r => { const i = ts.indexOf(r.t1), j = ts.indexOf(r.t2); V[i][j] = V[j][i] = r.v; Y[i][j] = r.y; Y[j][i] = -r.y; });
  const S = sum(rows.map(r => r.v)) / (k - 1), v = V.map(r => (sum(r) - S) / (k - 2)); return v.some(x => !(x > 0)) ? null : ts.map((t, i) => ({ t, y: sum(Y[i]) / k, v: v[i] }));
}

// ---- two outcomes pooled together (REML) ----------------------------------
function bivariate(Y, V) {
  const k = Y.length, at = p => { const a = Math.abs(p[0]), b = Math.abs(p[1]), r = Math.tanh(p[2]); let s11 = 0, s12 = 0, s22 = 0, u1 = 0, u2 = 0, ld = 0, yy = 0; for (let i = 0; i < k; i++) { const A = V[i][0][0] + a * a, B = V[i][0][1] + r * a * b, C = V[i][1][1] + b * b, d = A * C - B * B; if (!(d > 0)) return { nll: 1e10 }; const w11 = C / d, w12 = -B / d, w22 = A / d, [y1, y2] = Y[i]; ld += Math.log(d); s11 += w11; s12 += w12; s22 += w22; u1 += w11 * y1 + w12 * y2; u2 += w12 * y1 + w22 * y2; yy += w11 * y1 * y1 + 2 * w12 * y1 * y2 + w22 * y2 * y2; }
    const D = s11 * s22 - s12 * s12, C = [[s22 / D, -s12 / D], [-s12 / D, s11 / D]], m = [C[0][0] * u1 + C[0][1] * u2, C[1][0] * u1 + C[1][1] * u2]; return { m, C, S: [[a * a, r * a * b], [r * a * b, b * b]], rho: r, nll: 0.5 * (ld + Math.log(D) + yy - m[0] * u1 - m[1] * u2) }; };
  const s = [0, 1].map(j => Math.sqrt(tau2u(Y.map(y => y[j]), V.map(v => v[j][j]), 'REML')) || 0.1 * Math.sqrt(V[0][j][j])); let best = null;
  for (const r of [0, 0.7, -0.7]) for (const c of [1, 0.3]) { const q = simplex(p => at(p).nll, [s[0] * c, s[1] * c, r], 0.4 * Math.max(...s, 0.05)); if (!best || q.f < best.f - 1e-9) best = q; }
  return Object.assign(at(best.x), { k });
}
/* Bivariate model with study-level covariates: Z holds one row per study (including any constant); both outcomes get their own
   coefficients and share the between-study variances. ml = 1 gives maximum likelihood, needed to compare models. */
function bivariateReg(Y, V, Z, ml) {
  const k = Y.length, q = Z[0].length, at = p => {
    const a = Math.abs(p[0]), b = Math.abs(p[1]), r = Math.tanh(p[2]), I = mat(2 * q, 2 * q), U = Array(2 * q).fill(0); let ld = 0, yy = 0;
    for (let i = 0; i < k; i++) { const A = V[i][0][0] + a * a, B = V[i][0][1] + r * a * b, C = V[i][1][1] + b * b, d = A * C - B * B; if (!(d > 0)) return { nll: 1e10 }; const W = [[C / d, -B / d], [-B / d, A / d]], y = Y[i], z = Z[i]; ld += Math.log(d);
      for (let g = 0; g < 2; g++) { const wy = W[g][0] * y[0] + W[g][1] * y[1]; yy += y[g] * wy; for (let m = 0; m < q; m++) if (z[m]) { U[2 * m + g] += z[m] * wy; for (let h = 0; h < 2; h++) for (let n = 0; n < q; n++) I[2 * m + g][2 * n + h] += z[m] * z[n] * W[g][h]; } } }
    const C = inv(I); if (!C) return { nll: 1e10 }; const m = C.map(r => sum(r.map((c, j) => c * U[j]))); return { m, C, S: [[a * a, r * a * b], [r * a * b, b * b]], rho: r, nll: 0.5 * (ld + (ml ? 0 : C.logdet) + yy - sum(m.map((x, j) => x * U[j]))) }; };
  const s = [0, 1].map(j => Math.sqrt(tau2u(Y.map(y => y[j]), V.map(v => v[j][j]), 'REML')) || 0.1 * Math.sqrt(V[0][j][j])); let best = null;
  for (const r of [0, 0.7, -0.7]) for (const c of [1, 0.3]) { const f = simplex(p => at(p).nll, [s[0] * c, s[1] * c, r], 0.4 * Math.max(...s, 0.05)); if (!best || f.f < best.f - 1e-9) best = f; }
  return Object.assign(at(best.x), { k, q });
}
/* Compare groups of studies (or tests), or relate accuracy to a number. d: rows from diagnostic(); x: a label or a number for each row */
function diagnosticCompare(d, x, numeric) {
  const Y = d.map(r => r.y), V = d.map(r => [[r.v[0], 0], [0, r.v[1]]]), one = d.map(() => [1]), ex = q => 1 / (1 + Math.exp(-q)), names = numeric ? null : [...new Set(x)], c = numeric ? sum(x) / x.length : 0, sd = numeric ? Math.sqrt(sum(x.map(q => (q - c) ** 2)) / x.length) : 1;
  if (numeric ? !(sd > 1e-12) : names.length < 2) return null;
  const Z = numeric ? x.map(q => [1, (q - c) / sd]) : x.map(q => names.map((n, j) => +(j === 0 || n === q))), q = Z[0].length; if (d.length < q + 2) return null;
  const f = bivariateReg(Y, V, Z), f1 = bivariateReg(Y, V, Z, 1), f0 = bivariateReg(Y, V, one, 1), lrt = Math.max(0, 2 * (f0.nll - f1.nll)), wq = ix => { const C = inv(ix.map(i => ix.map(j => f.C[i][j]))), b = ix.map(i => f.m[i]); return sum(b.map((u, i) => u * sum(b.map((w, j) => C[i][j] * w)))); };
  const joint = g => { const ix = Array.from({ length: q - 1 }, (_, j) => 2 * (j + 1) + g), Q = wq(ix); return { Q, df: q - 1, p: pchisqUpper(Q, q - 1) }; }, lin = (l, tr = u => u) => { const m = sum(l.map((a, i) => a * f.m[i])), w = wald(m, Math.sqrt(sum(l.map((a, i) => a * sum(l.map((b, j) => b * f.C[i][j])))))); return { est: tr(w.mu), lo: tr(w.lo), hi: tr(w.hi), p: w.p, mu: w.mu, se: w.se }; }, unit = (i, k = 1) => Array.from({ length: 2 * q }, (_, j) => j === i ? k : 0);
  const out = { fit: f, sens: joint(0), spec: joint(1), lrt: { Q: lrt, df: 2 * (q - 1), p: pchisqUpper(lrt, 2 * (q - 1)) } };
  if (numeric) return Object.assign(out, { slope: [0, 1].map(g => lin(unit(2 + g, 1 / sd), Math.exp)), at: v => [0, 1].map(g => { const l = unit(g); l[2 + g] = (v - c) / sd; return lin(l, ex); }) });
  const cell = (j, g) => { const l = unit(g); if (j) l[2 * j + g] = 1; return l; };
  out.groups = names.map((name, j) => { const s = lin(cell(j, 0), ex), p = lin(cell(j, 1), ex), L = [cell(j, 0), cell(j, 1)], C = L.map(a => L.map(b => sum(a.map((u, i) => u * sum(b.map((w, h) => w * f.C[i][h])))))); return { name, k: x.filter(u => u === name).length, sens: s, spec: p, C, ratio: j ? [0, 1].map(g => lin(unit(2 * j + g), Math.exp)) : null }; });
  return out;
}
function region(m, M) { // 95% ellipse on the logit scale, returned as [sensitivity, specificity]
  const ex = x => 1 / (1 + Math.exp(-x)), l = Math.sqrt(M[0][0]), c = M[0][1] / l, n = Math.sqrt(Math.max(0, M[1][1] - c * c)), q = Math.sqrt(-2 * Math.log(0.05)); return Array.from({ length: 121 }, (_, i) => { const t = i / 60 * Math.PI; return [ex(m[0] + l * q * Math.cos(t)), ex(m[1] + c * q * Math.cos(t) + n * q * Math.sin(t))]; });
}
function diagnostic(rows) {
  const d = rows.map(r => { const c = [r.tp, r.fp, r.fn, r.tn].some(x => x === 0) ? 0.5 : 0, tp = r.tp + c, fp = r.fp + c, fn = r.fn + c, tn = r.tn + c, a = (x, n) => ({ est: x / n, lo: x === 0 ? 0 : MA.lib.qbeta(0.025, x, n - x + 1), hi: x === n ? 1 : MA.lib.qbeta(0.975, x + 1, n - x) }); return { study: r.study, r, y: [Math.log(tp / fn), Math.log(tn / fp)], v: [1 / tp + 1 / fn, 1 / tn + 1 / fp], sens: a(r.tp, r.tp + r.fn), spec: a(r.tn, r.tn + r.fp), dor: Math.log(tp * tn / (fp * fn)), sedor: Math.sqrt(1 / tp + 1 / fn + 1 / tn + 1 / fp) }; });
  const f = bivariate(d.map(x => x.y), d.map(x => [[x.v[0], 0], [0, x.v[1]]])), ex = x => 1 / (1 + Math.exp(-x)), s = [0, 1].map(j => { const w = wald(f.m[j], Math.sqrt(f.C[j][j])); return { est: ex(w.mu), lo: ex(w.lo), hi: ex(w.hi) }; }), [a, b] = f.m, se = s[0].est, sp = s[1].est;
  const delta = (v, g) => { const sd = Math.sqrt(g[0] ** 2 * f.C[0][0] + g[1] ** 2 * f.C[1][1] + 2 * g[0] * g[1] * f.C[0][1]); return { est: Math.exp(v), lo: Math.exp(v - Z * sd), hi: Math.exp(v + Z * sd) }; };
  const plr = delta(Math.log(se / (1 - sp)), [1 - se, sp]), nlr = delta(Math.log((1 - se) / sp), [-se, -(1 - sp)]), dor = delta(a + b, [1, 1]);
  const sA = Math.sqrt(f.S[0][0]), sB = Math.sqrt(f.S[1][1]); let sroc = null, auc = null;
  if (sA > 1e-4 && sB > 1e-4) { const q = sB / sA, L = Math.sqrt(q) * a + b / Math.sqrt(q); sroc = fpr => ex(L / Math.sqrt(q) + Math.log(fpr / (1 - fpr)) / q); auc = 0; for (let i = 0; i < 4000; i++) auc += sroc((i + 0.5) / 4000) / 4000; }
  const ell = M => { const l = Math.sqrt(M[0][0]), m = M[0][1] / l, n = Math.sqrt(Math.max(0, M[1][1] - m * m)), q = Math.sqrt(-2 * Math.log(0.05)); return Array.from({ length: 121 }, (_, i) => { const t = i / 60 * Math.PI, c = q * Math.cos(t), z = q * Math.sin(t); return [ex(a + l * c), ex(b + m * c + n * z)]; }); };
  // Deeks' test: log diagnostic odds ratio against 1/sqrt(effective sample size)
  let deeks = null; if (d.length > 3) { const e = d.map(x => { const n1 = x.r.tp + x.r.fn, n2 = x.r.fp + x.r.tn, w = 4 * n1 * n2 / (n1 + n2); return { x: 1 / Math.sqrt(w), y: x.dor, w }; }), W = sum(e.map(q => q.w)), mx = sum(e.map(q => q.w * q.x)) / W, my = sum(e.map(q => q.w * q.y)) / W, sx = sum(e.map(q => q.w * (q.x - mx) ** 2)); if (sx > 1e-12) { const B = sum(e.map(q => q.w * (q.x - mx) * (q.y - my))) / sx, s2 = sum(e.map(q => q.w * (q.y - my - B * (q.x - mx)) ** 2)) / (e.length - 2); deeks = { p: p2t(B / Math.sqrt(s2 / sx), e.length - 2) }; } }
  return { d, fit: f, sens: s[0], spec: s[1], plr, nlr, dor, sroc, auc, conf: ell(f.C), pred: ell(add(f.C, f.S)), deeks };
}

// ---- Bayesian random effects (numerical integration, no simulation) --------
function bayes(y, v, o) {
  const N = 1500, sc = o.scale, prior = { halfnormal: t => Math.exp(-t * t / (2 * sc * sc)), halfcauchy: t => 1 / (1 + (t / sc) ** 2), uniform: t => t <= sc ? 1 : 0 }[o.prior], pv = o.musd ? 1 / o.musd ** 2 : 0, g = [];
  for (let i = 0; i < N; i++) { const u = (i + 0.5) / N, e = (i + 1) / N, edge = o.prior === 'uniform' ? sc * e : i + 1 === N ? sc * 2 * N : sc * e / (1 - e), t = o.prior === 'uniform' ? sc * u : sc * u / (1 - u), jac = o.prior === 'uniform' ? 1 : 1 / (1 - u) ** 2, w = v.map(x => 1 / (x + t * t)), W = sum(w) + pv, U = sum(y.map((a, j) => a * w[j])) + pv * (o.mumean || 0), m = U / W; let l = 0; y.forEach((a, j) => { l += 0.5 * Math.log(w[j]) - 0.5 * w[j] * (a - m) ** 2; }); l += -0.5 * Math.log(W) - 0.5 * pv * (m - (o.mumean || 0)) ** 2; g.push({ t, edge, m, s: Math.sqrt(1 / W), l, q: prior(t) * jac }); }
  const top = Math.max(...g.map(x => x.l)); let S = 0; g.forEach(x => { x.w = x.q * Math.exp(x.l - top); S += x.w; }); g.forEach(x => { x.w /= S; }); const G = g.filter(x => x.w > 1e-13);
  const mix = (sd) => { const cdf = q => sum(G.map(x => x.w * pnorm((q - x.m) / sd(x)))), lim = Math.max(...G.map(x => Math.abs(x.m) + 12 * sd(x))), q = p => bisect(z => cdf(z) - p, -lim, lim); return { cdf, est: q(0.5), lo: q(0.025), hi: q(0.975), pdf: z => sum(G.map(x => x.w * dnorm((z - x.m) / sd(x)) / sd(x))) }; };
  const mu = mix(x => x.s), pred = mix(x => Math.hypot(x.s, x.t)); let c = 0; const tq = p => { c = 0; for (let i = 0; i < g.length; i++) { if (c + g[i].w >= p) { const a = i ? g[i - 1].edge : 0; return a + (g[i].edge - a) * (p - c) / g[i].w; } c += g[i].w; } return g[g.length - 1].t; };
  const shrink = y.map((a, j) => { const b = G.map(x => { const w = 1 / v[j], z = x.t > 0 ? 1 / (x.t * x.t) : 1e12, s = 1 / (w + z), k = z * s; return { m: (a * w + x.m * z) * s, sd: Math.sqrt(s + (k * x.s) ** 2), w: x.w }; }), cdf = q => sum(b.map(x => x.w * pnorm((q - x.m) / x.sd))), L = Math.max(...b.map(x => Math.abs(x.m) + 12 * x.sd)), q = p => bisect(z => cdf(z) - p, -L, L); return { est: q(0.5), lo: q(0.025), hi: q(0.975) }; });
  return { mu, pred, tau: { est: tq(0.5), lo: tq(0.025), hi: tq(0.975) }, below: mu.cdf(0), prob: x => mu.cdf(x), shrink };
}

// ---- three-level model ----------------------------------------------------
function multilevel(rows) { // rows: {study, y, v}
  const ids = [...new Set(rows.map(r => r.study))], G = ids.map(s => rows.filter(r => r.study === s)), n = rows.length, m = ids.length;
  const at = (b2, w2) => { let S = 0, U = 0, yy = 0, ld = 0; for (const g of G) { let a = 0, u = 0, q = 0; for (const r of g) { const w = 1 / (r.v + w2); a += w; u += w * r.y; q += w * r.y * r.y; ld -= Math.log(w); } const c = b2 / (1 + b2 * a); ld += Math.log(1 + b2 * a); S += a - c * a * a; U += u - c * a * u; yy += q - c * u * u; } const mu = U / S; return { mu, S, nll: 0.5 * (ld + Math.log(S) + yy - mu * U) }; };
  const fit = (fb, fw) => { const s = Math.sqrt(tau2u(rows.map(r => r.y), rows.map(r => r.v), 'REML')) || 0.05; let best = null; for (const st of [[s, s], [s, s / 5], [s / 5, s]]) { const x0 = [fb ? st[0] : 0, fw ? st[1] : 0], q = !fb && !fw ? { x: [0, 0], f: at(0, 0).nll } : simplex(p => at(fb ? p[0] ** 2 : 0, fw ? p[1] ** 2 : 0).nll, x0, 0.4 * s); if (!best || q.f < best.f) best = q; } const b2 = fb ? best.x[0] ** 2 : 0, w2 = fw ? best.x[1] ** 2 : 0; return { ...at(b2, w2), b2, w2 }; };
  const f = fit(1, 1), se = Math.sqrt(1 / f.S), w = rows.map(r => 1 / r.v), W = sum(w), typ = (n - 1) * W / (W * W - sum(w.map(a => a * a))), tot = f.b2 + f.w2 + typ;
  const lrt = g => { const x = Math.max(0, 2 * (g.nll - f.nll)); return { x, p: pchisqUpper(x, 1) }; };
  // Cluster-robust standard error with the small-sample factor m / (m - 1)
  let meat = 0; for (const g of G) { let a = 0, e = 0; for (const r of g) { const q = 1 / (r.v + f.w2); a += q; e += q * (r.y - f.mu); } meat += (e - f.b2 / (1 + f.b2 * a) * a * e) ** 2; } const rse = m > 1 ? Math.sqrt(meat * m / (m - 1)) / f.S : NaN, crit = m > 1 ? qt975(m - 1) : NaN;
  const t = m > 1 ? qt975(m - 1) : Z, sp = Math.sqrt(se * se + f.b2 + f.w2), mf = sum(rows.map((r, i) => r.y * w[i])) / W, Q = sum(rows.map((r, i) => w[i] * (r.y - mf) ** 2));
  return { ...wald(f.mu, se), n, m, between: f.b2, within: f.w2, I2b: 100 * f.b2 / tot, I2w: 100 * f.w2 / tot, Q, pQ: n > 1 ? pchisqUpper(Q, n - 1) : NaN, testB: lrt(fit(0, 1)), testW: lrt(fit(1, 0)), robust: { se: rse, lo: f.mu - crit * rse, hi: f.mu + crit * rse, p: p2t(f.mu / rse, m - 1) }, pi: [f.mu - t * sp, f.mu + t * sp], groups: ids.map((s, i) => ({ s, rows: G[i] })) };
}

// ---- dose-response (two-stage) --------------------------------------------
const quantile = (x, p) => { const s = x.slice().sort((a, b) => a - b), h = (s.length - 1) * p, i = Math.floor(h); return s[i] + (h - i) * ((s[i + 1] ?? s[i]) - s[i]); };
function covGL(st) { // Greenland and Longnecker covariance of log relative risks sharing one reference group
  const a = st.levels, r = a[0], x = a.slice(1), M = sum(a.map(l => l.cases)); let A0, c0, s;
  if (st.design === 'cc') { const B = l => l.n - l.cases, tot = q => { const odds = q / (r.n - q); return q + sum(x.map(l => { const o = Math.exp(l.y) * odds; return l.n * o / (1 + o); })); }; void B; A0 = bisect(q => tot(q) - M, 1e-9, r.n - 1e-9); const o0 = A0 / (r.n - A0); c0 = 1 / A0 + 1 / (r.n - A0); s = x.map(l => { const o = Math.exp(l.y) * o0, q = l.n * o / (1 + o); return c0 + 1 / q + 1 / (l.n - q); }); }
  else { A0 = M / (1 + sum(x.map(l => Math.exp(l.y) * l.n / r.n))); c0 = 1 / A0 - (st.design === 'ci' ? 1 / r.n : 0); s = x.map(l => { const q = Math.exp(l.y) * l.n * A0 / r.n; return c0 + 1 / q - (st.design === 'ci' ? 1 / l.n : 0); }); }
  return mat(x.length, x.length, (i, j) => i === j ? x[i].v : c0 / Math.sqrt(s[i] * s[j]) * Math.sqrt(x[i].v * x[j].v));
}
function doseResponse(studies, o) { // studies: [{study, design, levels:[{dose,cases,n,y,v}] (reference first)}]
  const all = studies.flatMap(s => s.levels.map(l => l.dose)), kn = o.knots || [0.1, 0.5, 0.9].map(p => quantile(all, p)), pos = z => z > 0 ? z ** 3 : 0, [k1, k2, k3] = kn;
  const basis = { linear: x => [x], quadratic: x => [x, x * x], spline: x => [x, (pos(x - k1) - pos(x - k2) * (k3 - k1) / (k3 - k2) + pos(x - k3) * (k2 - k1) / (k3 - k2)) / (k3 - k1) ** 2] }[o.shape], p = basis(1).length; if (o.shape === 'spline' && !(k1 < k2 && k2 < k3)) return { error: 'The three knots must be different doses.' };
  const used = [], left = []; for (const s of studies) { const X = s.levels.slice(1).map(l => { const a = basis(l.dose), b = basis(s.levels[0].dose); return a.map((z, i) => z - b[i]); }); const W = X.length >= p ? inv(covGL(s)) : null, C = W && inv(mul(mul(T(X), W), X)); if (!C || C.some((r, i) => !(r[i] > 0)) ) { left.push(s.study); continue; } const b = mul(C, mul(mul(T(X), W), s.levels.slice(1).map(l => [l.y]))); used.push({ study: s.study, b: b.map(q => q[0]), C, s }); }
  if (used.length < 2) return { error: 'At least 2 studies with enough dose levels are needed for this shape.', left };
  let m, C, tau; if (p === 1) { const y = used.map(u => u.b[0]), v = used.map(u => u.C[0][0]), t = tau2u(y, v, 'REML'), w = v.map(q => 1 / (q + t)), W = sum(w); m = [sum(y.map((q, i) => q * w[i])) / W]; C = [[1 / W]]; tau = [t]; } else { // rescale so that both coefficients have similar size
    const k = [0, 1].map(j => Math.sqrt(sum(used.map(u => u.C[j][j])) / used.length)), f = bivariate(used.map(u => u.b.map((q, j) => q / k[j])), used.map(u => u.C.map((r, i) => r.map((q, j) => q / k[i] / k[j])))); m = f.m.map((q, j) => q * k[j]); C = f.C.map((r, i) => r.map((q, j) => q * k[i] * k[j])); tau = [f.S[0][0] * k[0] ** 2, f.S[1][1] * k[1] ** 2]; }
  const ref = o.ref ?? Math.min(...all), b0 = basis(ref), at = x => { const d = basis(x).map((q, i) => q - b0[i]), e = sum(d.map((q, i) => q * m[i])), se = Math.sqrt(Math.max(0, sum(d.map((q, i) => sum(d.map((r, j) => q * r * C[i][j])))))); return { est: Math.exp(e), lo: Math.exp(e - Z * se), hi: Math.exp(e + Z * se) }; };
  const W = p === 2 ? inv(C) : null, joint = p === 2 ? mul(mul([m], W), T([m]))[0][0] : (m[0] ** 2) / C[0][0]; let Q = 0, SW = mat(p, p), SU = mat(p, 1); const ws = used.map(u => inv(u.C)); used.forEach((u, i) => { SW = add(SW, ws[i]); SU = add(SU, mul(ws[i], u.b.map(q => [q]))); }); const mf = mul(inv(SW), SU); used.forEach((u, i) => { const r = u.b.map((q, j) => [q - mf[j][0]]); Q += mul(mul(T(r), ws[i]), r)[0][0]; });
  const dfQ = p * (used.length - 1);
  return { m, C, tau, at, ref, knots: kn, used, left, max: Math.max(...all), min: Math.min(...all), pAll: pchisqUpper(joint, p), pNon: p === 2 ? p2norm(m[1] / Math.sqrt(C[1][1])) : null, Q, dfQ, pQ: pchisqUpper(Q, dfQ), I2: Q > 0 ? Math.max(0, 100 * (Q - dfQ) / Q) : 0, k: used.length };
}

// ---- meta-regression with several covariates ------------------------------
function metareg(y, v, X, hk) { // X without intercept; REML; columns are standardised for a stable fit, then converted back
  const k = y.length, p = X[0].length + 1; if (k <= p) return null; const c = X[0].map((_, j) => sum(X.map(r => r[j])) / k), s = X[0].map((_, j) => Math.sqrt(sum(X.map(r => (r[j] - c[j]) ** 2)) / k)); if (s.some(q => !(q > 1e-12))) return null;
  const D = X.map(r => [1, ...r.map((q, j) => (q - c[j]) / s[j])]), Y = y.map(q => [q]), fit = t => { const w = v.map(q => 1 / (q + t)), XW = T(D).map(r => r.map((q, i) => q * w[i])), C = inv(mul(XW, D)); if (!C) return null; const b = mul(C, mul(XW, Y)), rss = sum(y.map((q, i) => w[i] * (q - sum(D[i].map((d, j) => d * b[j][0]))) ** 2)); return { C, b, rss, ll: 0.5 * sum(w.map(Math.log)) - 0.5 * C.logdet - 0.5 * rss }; };
  const R = inv(mul(T(D), D).map(r => r.map(q => q / k))); if (!R || R.logdet < -16) return null; // collinear covariates
  const f0 = fit(0); if (!f0) return null; const my = sum(y) / k, top = 10 * (sum(y.map(q => (q - my) ** 2)) + Math.max(...v)) + 1e-8, t2 = maximise(t => fit(t).ll, top), f = fit(t2), t0 = tau2u(y, v, 'REML'), A = mat(p, p, (i, j) => i === 0 ? (j === 0 ? 1 : -c[j - 1] / s[j - 1]) : (i === j ? 1 / s[i - 1] : 0)), b = mul(A, f.b), C = mul(mul(A, f.C), T(A)), sc = hk ? f.rss / (k - p) : 1, crit = hk ? qt975(k - p) : Z;
  const Cs = f.C.slice(1).map(r => r.slice(1)), bs = f.b.slice(1), QM = mul(mul(T(bs), inv(Cs)), bs)[0][0] / sc / (hk ? p - 1 : 1);
  return { k, p, tau2: t2, R2: t0 > 0 ? Math.max(0, 100 * (t0 - t2) / t0) : null, QE: f0.rss, pQE: pchisqUpper(f0.rss, k - p), QM, pQM: hk ? MA.lib.pbeta((k - p) / (k - p + (p - 1) * QM), (k - p) / 2, (p - 1) / 2) : pchisqUpper(QM, p - 1), coef: b.map((q, i) => { const se = Math.sqrt(C[i][i] * sc); return { b: q[0], se, lo: q[0] - crit * se, hi: q[0] + crit * se, p: hk ? p2t(q[0] / se, k - p) : p2norm(q[0] / se) }; }) };
}

// ---- trim and fill (L0 estimator), Begg's test ----------------------------
function trimfill(y, v, left) {
  const k = y.length; if (k < 3) return null; const pool = (a, b) => { const w = b.map(q => 1 / q); return sum(a.map((q, i) => q * w[i])) / sum(w); };
  const sg = left ? 1 : -1, x = y.map((q, i) => ({ y: sg * q, v: v[i] })).sort((a, b) => a.y - b.y); let k0 = 0, last = -1, it = 0, mu;
  const ranks = a => { const s = a.map((q, i) => [Math.abs(q), i]).sort((p, q) => p[0] - q[0]), r = []; for (let i = 0; i < s.length;) { let j = i; while (j < s.length && Math.abs(s[j][0] - s[i][0]) < 1e-12) j++; for (let m = i; m < j; m++) r[s[m][1]] = (i + 1 + j) / 2; i = j; } return r; };
  while (k0 !== last && it++ < 50) { last = k0; const u = x.slice(0, k - k0); mu = pool(u.map(q => q.y), u.map(q => q.v)); const c = x.map(q => q.y - mu), r = ranks(c), S = sum(c.map((q, i) => q > 0 ? r[i] : 0)); k0 = Math.min(k - 2, Math.max(0, Math.round((4 * S - k * (k + 1)) / (2 * k - 1)))); }
  const u = x.slice(0, k - k0); mu = pool(u.map(q => q.y), u.map(q => q.v)); const fill = k0 ? x.slice(k - k0).map(q => ({ y: sg * (2 * mu - q.y), v: q.v })) : []; return { k0, fill, y: y.concat(fill.map(q => q.y)), v: v.concat(fill.map(q => q.v)) };
}

function begg(y, v) { // rank correlation of standardised effects with their variances
  const k = y.length, w = v.map(q => 1 / q), W = sum(w), mu = sum(y.map((q, i) => q * w[i])) / W, t = y.map((q, i) => (q - mu) / Math.sqrt(v[i] - 1 / W)); let S = 0; for (let i = 0; i < k; i++) for (let j = 0; j < i; j++) S += Math.sign(t[i] - t[j]) * Math.sign(v[i] - v[j]);
  return p2norm(S / Math.sqrt(k * (k - 1) * (2 * k + 5) / 18));
}

// ---- trial sequential analysis --------------------------------------------
function boundaries(t, alpha) { // two-sided O'Brien-Fleming-type (Lan-DeMets) limits; t increasing information fractions up to 1
  const a = alpha / 2, za = bisect(z => a / 2 - p2norm(z) / 2, 0, 40), spend = u => Math.min(a, 2 * (1 - pnorm(za / Math.sqrt(Math.min(1, u))))), out = []; let grid = null, used = 0, prev = 0;
  for (const u of t) {
    const want = spend(u) - used, s = Math.sqrt(u); let c;
    const tail = b => grid ? sum(grid.map(g => g.w * (1 - pnorm((b - g.x) / Math.sqrt(u - prev))))) : 1 - pnorm(b / s);
    if (want < 1e-12) c = 9; else c = bisect(z => want - tail(z * s), 0, 9);
    const n = 400, h = 2 * c * s / n, G = []; for (let i = 0; i <= n; i++) { const x = -c * s + i * h, f = grid ? sum(grid.map(g => g.w * dnorm((x - g.x) / Math.sqrt(u - prev)))) / Math.sqrt(u - prev) : dnorm(x / s) / s; G.push({ x, w: f * h * (i === 0 || i === n ? 1 : i % 2 ? 4 : 2) / 3 }); }
    if (want >= 1e-12) used += want; grid = G; prev = u; out.push(c);
  }
  return out;
}
const zq = p => bisect(z => pnorm(z) - p, -12, 12);
/* cum: [{n, z}] cumulative patients and z value; o: alpha, power, variance, delta, diversity (0-1) */
function sequential(cum, o) {
  const z = zq(1 - o.alpha / 2) + zq(o.power), ris = 4 * z * z * o.variance / o.delta ** 2 / (1 - o.diversity), pts = cum.map(c => ({ ...c, f: c.n / ris })), look = []; pts.forEach(p => { if (p.f < 1 && (!look.length || p.f > look[look.length - 1] + 1e-9)) look.push(p.f); });
  const b = boundaries([...look, 1], o.alpha), curve = [...look, 1].map((f, i) => ({ f, c: b[i] })); pts.forEach(p => { const q = curve.find(c => Math.abs(c.f - p.f) < 1e-9); p.bound = q ? q.c : curve[curve.length - 1].c; }); return { ris, pts, curve, conv: zq(1 - o.alpha / 2) };
}
root.MB = { bivariateReg, diagnosticCompare, region, network, armsFromPairs, diagnostic, bivariate, bayes, multilevel, doseResponse, covGL, metareg, trimfill, begg, sequential, boundaries, quantile, wald, pnorm, zq, inv, mul, T };
if (typeof module !== 'undefined') module.exports = root.MB;
})(typeof self !== 'undefined' ? self : globalThis);
