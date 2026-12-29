/* Draws the house-style plots as SVG text. 1 unit = 1 point; a forest plot is 900 units = 12.5 inches wide. */
{
const MA = self.MA;
// Appearance, changed from the page's "Plot style" panel. These defaults are the house style.
const HOUSE = { layout: 'house', shape: 'square', pooled: 'diamond', ends: 'plain', pi: 'bar', sizing: 'weight', size: 1, thick: 0.75, width: 170, row: 15.85, font: 'Arial, "Liberation Sans", Helvetica, sans-serif', dec: 'auto', bracket: 'square', cStudy: '#1F5A9A', cLine: '#000000', cPool: '#B22222', cGood: '#228B22', cBad: '#8B1A1A', tick: true, dotted: true, weight: true, pct: true, stats: true, stripes: false, bold: true, rob: false };
const LK = { ...HOUSE };
const PLAIN = { cGood: '#000000', cBad: '#000000', tick: false, pct: false };
const PRESETS = { house: {}, revman: { ...PLAIN, layout: 'revman', cStudy: '#0000FF', cPool: '#000000', bracket: 'comma' }, jama: { ...PLAIN, layout: 'jama', cStudy: '#00008B', cPool: '#ADD8E6', pooled: 'outlined', bracket: 'dash' }, bmj: { ...PLAIN, layout: 'bmj', shape: 'diamond', cStudy: '#6B58A6', cLine: '#6B58A6', cPool: '#6B58A6', bracket: 'to' }, meta: { ...PLAIN, layout: 'meta', cStudy: '#BEBEBE', cPool: '#BEBEBE', pooled: 'outlined', tick: true }, mono: { cStudy: '#000000', cPool: '#000000', cGood: '#000000', cBad: '#000000', tick: false }, classic: { cStudy: '#2E8B3D', cPool: '#000000', cGood: '#000000', cBad: '#000000', tick: false }, safe: { cStudy: '#0072B2', cPool: '#D55E00', cGood: '#0072B2', cBad: '#D55E00' }, modern: { shape: 'circle', cStudy: '#2F6F8F', cLine: '#2F6F8F', cPool: '#D1495B', cGood: '#2F6F8F', cBad: '#D1495B', tick: false, stripes: true, ends: 'plain', thick: 1.1, pi: 'line' } };
const n2 = v => +v.toFixed(2);
// Shapes of equal area, so that size still shows weight whatever the shape
function marker(shape, x, y, q, c, extra = '') {
  if (shape === 'circle') return `<circle cx="${n2(x)}" cy="${n2(y)}" r="${n2(q * 0.564)}" fill="${c}"${extra}/>`;
  if (shape === 'diamond') { const h = q * 0.707; return `<path d="M${n2(x - h)} ${n2(y)}L${n2(x)} ${n2(y - h)}L${n2(x + h)} ${n2(y)}L${n2(x)} ${n2(y + h)}Z" fill="${c}"${extra}/>`; }
  if (shape === 'triangle') { const w = q * 0.76, h = q * 1.316; return `<path d="M${n2(x - w)} ${n2(y + h / 3)}L${n2(x)} ${n2(y - h * 2 / 3)}L${n2(x + w)} ${n2(y + h / 3)}Z" fill="${c}"${extra}/>`; }
  if (shape === 'bar') return `<rect x="${n2(x - 0.9)}" y="${n2(y - Math.max(q, 5) / 2)}" width="1.8" height="${n2(Math.max(q, 5))}" fill="${c}"${extra}/>`;
  return `<rect x="${(x - q / 2).toFixed(2)}" y="${(y - q / 2).toFixed(2)}" width="${q.toFixed(2)}" height="${q.toFixed(2)}" fill="${c}"${extra}/>`;
}
function pooledMark(a, x, b, y, z = 4.6) {
  const c = LK.cPool; if (LK.pooled === 'point') return `<line x1="${n2(a)}" y1="${n2(y)}" x2="${n2(b)}" y2="${n2(y)}" stroke="${c}" stroke-width="2"/><circle cx="${n2(x)}" cy="${n2(y)}" r="${z}" fill="${c}"/>`;
  if (LK.pooled === 'box') return `<rect x="${n2(a)}" y="${n2(y - z * 0.7)}" width="${n2(Math.max(0.8, b - a))}" height="${n2(z * 1.4)}" fill="${c}" fill-opacity=".35" stroke="${c}"/><line x1="${n2(x)}" y1="${n2(y - z * 0.7)}" x2="${n2(x)}" y2="${n2(y + z * 0.7)}" stroke="${c}" stroke-width="1.6"/>`;
  return `<path d="M${a} ${y}L${x} ${y - z}L${b} ${y}L${x} ${y + z}Z" fill="${LK.pooled === 'open' ? '#fff' : c}"${LK.pooled === 'open' ? ` stroke="${c}" stroke-width="1.2"` : LK.pooled === 'outlined' ? ' stroke="#000" stroke-width=".7"' : ''}/>`;
}
const ciLine = (a, b, y) => `<line x1="${a.toFixed(2)}" y1="${y.toFixed(2)}" x2="${b.toFixed(2)}" y2="${y.toFixed(2)}" stroke="${LK.cLine}" stroke-width="${LK.thick}"/>`;
const cap = (x, y) => LK.ends === 'capped' ? `<line x1="${n2(x)}" y1="${n2(y - 2.6)}" x2="${n2(x)}" y2="${n2(y + 2.6)}" stroke="${LK.cLine}" stroke-width="${LK.thick}"/>` : '';
const interval = (lo, hi) => LK.bracket === 'round' ? `(${lo}, ${hi})` : LK.bracket === 'to' || (LK.bracket === 'dash' && /-/.test(lo + hi)) ? `(${lo} to ${hi})` : LK.bracket === 'dash' ? `(${lo}-${hi})` : LK.bracket === 'comma' ? `[${lo}, ${hi}]` : `[${lo}; ${hi}]`;
const ciHead = () => /square|comma/.test(LK.bracket) ? '[95% CI]' : '(95% CI)';
const esc = s => String(s ?? '').replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
const cx = typeof document !== 'undefined' ? document.createElement('canvas').getContext('2d') : null;
const tw = (s, b, z = 10) => { if (!cx) return String(s).length * z * 0.55; cx.font = `${b ? 'bold ' : ''}${z}px ${LK.font}`; return cx.measureText(s).width; };
const text = (x, y, s, { b, a = 'start', z = 10, c = '#000' } = {}) => `<text x="${x.toFixed(2)}" y="${y.toFixed(2)}" font-size="${z}" text-anchor="${a}" fill="${c}"${b ? ' font-weight="bold"' : ''}>${esc(s)}</text>`;
const line = (x1, y1, x2, y2, o = '') => `<line x1="${x1.toFixed(2)}" y1="${y1.toFixed(2)}" x2="${x2.toFixed(2)}" y2="${y2.toFixed(2)}" stroke="#000" stroke-width=".75" ${o}/>`;
const fx = (x, d) => { const s = x.toFixed(d); return s; };
const pf = p => p < 0.0001 ? '< 0.0001' : '= ' + p.toFixed(4);
const digits = m => LK.dec === 'auto' ? (m === 'RD' ? 3 : 2) : +LK.dec;
const ciText = (m, e) => { const d = digits(m); return `${fx(e.est, d)} ${interval(fx(e.lo, d), fx(e.hi, d))}`; };
const short = m => ({ PLOGIT: '%', PRAW: '%', ZCOR: 'r', MRAW: 'Mean' }[m] || m);
const title2 = m => m === 'PLOGIT' || m === 'PRAW' ? 'Proportion (%)' : MA.NAMES[m];
const lower = s => /^[A-Z][a-z]/.test(s) ? s[0].toLowerCase() + s.slice(1) : s;

function pretty(lo, hi, n = 4) {
  if (!(hi > lo)) { hi = lo + 1; }
  const raw = (hi - lo) / n, p = Math.pow(10, Math.floor(Math.log10(raw))), step = [1, 2, 5, 10].map(k => k * p).find(s => s >= raw * 0.99), out = [];
  for (let i = Math.floor(lo / step + 1e-9); i <= Math.ceil(hi / step - 1e-9); i++) out.push(+(i * step).toPrecision(12));
  return out;
}
function axis(m, vals, kind) {
  vals = vals.filter(Number.isFinite);
  if (MA.isRatio(m)) {
    let hi = 20;
    if (kind !== 'house') { const reach = Math.min(100, Math.max(1.01, ...vals.filter(v => v > 0).map(v => Math.exp(Math.abs(Math.log(v)))))); hi = [2, 5, 10, 20, 50, 100].find(h => h >= reach * 0.999); }
    return { lo: 1 / hi, hi, at: { 2: [0.5, 1, 2], 5: [0.2, 0.5, 1, 2, 5], 10: [0.1, 0.5, 1, 2, 10], 20: [0.05, 0.2, 1, 5, 20], 50: [0.02, 0.1, 1, 10, 50], 100: [0.01, 0.1, 1, 10, 100] }[hi], f: Math.log, ref: 1 };
  }
  let at;
  if (!MA.isSingle(m)) { const r = Math.max(...vals.map(Math.abs)); at = pretty(-r, r); }
  else if (m === 'ZCOR') at = pretty(Math.min(0, ...vals), Math.max(0, ...vals));
  else if (m === 'MRAW') at = pretty(Math.min(...vals), Math.max(...vals));
  else at = pretty(0, Math.min(100, Math.max(...vals)));
  return { lo: at[0], hi: at[at.length - 1], at, f: x => x, ref: MA.isSingle(m) ? (m === 'ZCOR' ? 0 : null) : 0 };
}
// Small statistics line with italic letters and stacked chi-squared indices
function stat(x, y, parts) {
  let s = `<text x="${x}" y="${y.toFixed(2)}" font-size="9" fill="#000">`, back = 0;
  for (const p of parts) {
    if (p.chi != null) { s += `<tspan dy="${back}">χ</tspan><tspan font-size="6.3" dy="-4">2</tspan><tspan font-size="6.3" dx="${-tw('2', 0, 6.3).toFixed(2)}" dy="7">${p.chi}</tspan>`; back = -3; }
    else if (p.sup) { s += `<tspan font-size="6.3" dx="1" dy="${back - 4}">${p.sup}</tspan>`; back = 4; }
    else { s += `<tspan dy="${back}"${p.i ? ' font-style="italic"' : ''}>${esc(p.t)}</tspan>`; back = 0; }
  }
  return s + '</text>';
}
const statWidth = parts => parts.reduce((w, p) => w + (p.chi != null ? tw('χ', 0, 9) + tw(p.chi, 0, 6.3) : p.sup ? 5 : tw(p.t, 0, 9)), 0);
const t = s => ({ t: s }), it = s => ({ t: s, i: 1 });
const hetCi = (A, st) => { const h = st.hetci && MA.hetero(A); if (!h || !h.tau2ci) return []; const tq = A.o.pooling === 'GLMM' || A.o.ci === 'Cochrane' ? h.I2tci : h.I2qci, n = x => x < 0.0001 ? '0' : x < 10 ? x.toFixed(x < 0.01 ? 4 : 2) : x.toFixed(1); return [{ parts: [t('95% CI for heterogeneity: '), it('I'), { sup: '2' }, t(` ${tq[0].toFixed(1)}% to ${tq[1].toFixed(1)}%, `), it('τ'), { sup: '2' }, t(` ${n(h.tau2ci[0])} to ${n(h.tau2ci[1])}`)] }]; };
const hetParts = (f, tau2) => [t('Heterogeneity: '), it('I'), { sup: '2' }, t(` = ${f.I2 > 0 ? f.I2.toFixed(1) : 0}%, `), ...(tau2 ? [it('τ'), { sup: '2' }, t(` = ${f.tau2 < 0.0001 && f.tau2 > 0 ? '< 0.0001' : f.tau2.toFixed(4)}, `)] : []), { chi: f.dfQ }, t(` = ${f.Q.toFixed(2)} (`), it('p'), t(` ${pf(f.pQ)})`)];

/* rows: {k:'study'|'head'|'pool'|'pi'|'stat'|'gap', cells, right, e, w, parts}; left/right: [{h, g, a}] */
function layout({ name, m, left, right, rows, ax, fav, dotted, foot, titles = [name, title2(m)], rule, span, favTop, xlab, plain, lights }) {
  const H = +LK.row, G = 5.7, PW = +LK.width, top = 48;
  const width = (c, i, side) => Math.max(tw(c.h, 1), tw(c.t || '', 1), ...rows.map(r => r[side] && r[side][i] != null ? tw(r[side][i], r.k === 'pool' || r.k === 'pi') : 0));
  const lw = left.map((c, i) => width(c, i, 'cells')), rw = right.map((c, i) => width(c, i, 'right'));
  // Group headings are right-aligned over the "Total" column; give long arm names room
  let start = 0; left.forEach((c, i) => { if (c.g) { let room = 0; for (let j = start + 1; j <= i; j++) room += lw[j] + G; const need = tw(c.g, 1) - room + G; if (need > 0) lw[start + 1] += need; start = i + (c.after || 0); } });
  if (span) { let w = -G; for (let i = span.from; i <= span.to; i++) w += lw[i] + G; const need = tw(span.text, 1) - w; if (need > 0) for (let i = span.from; i <= span.to; i++) lw[i] += need / (span.to - span.from + 1); }
  let L = lw.reduce((a, b) => a + b, 0) + G * (left.length - 1);
  const free = rows.filter(r => r.k === 'head').map(r => tw(r.cells[0], 1)).concat(rows.concat(foot).filter(r => r.parts).map(r => statWidth(r.parts)));
  L = Math.max(L, ...free);
  const LW = lights ? lights.heads.length * 14 + 12 : 0, tt = [Math.max(tw(titles[0], 1), titles[0] === name ? 0 : tw(titles[1], 1))], arm = left.some(c => c.g);
  const gap = Math.max(17, tt[0] / 2 - PW / 2 + (arm ? 10 : -G), favTop ? tw(fav ? fav[0][0] : '', 1) - PW * 0.5 + 12 : 0), R = rw.reduce((a, b) => a + b, 0) + G * (right.length - 1);
  const total = L + gap + PW + Math.max(G, tt[0] / 2 - PW / 2 - 40, right.length ? 0 : 24) + R + LW, W = Math.max(900, total + 40), x0 = (W - total) / 2, px = x0 + L + gap, rx = x0 + total - R - LW;
  const X = v => px + PW * (ax.f(v) - ax.f(ax.lo)) / (ax.f(ax.hi) - ax.f(ax.lo)), clip = v => Math.min(px + PW, Math.max(px, X(v)));
  const y0 = top + 3 * H; let y = y0, s = '', cells = '';
  const lx = []; left.reduce((x, c, i) => (lx.push(x), x + lw[i] + G), x0); const rrx = []; right.reduce((x, c, i) => (rrx.push(x), x + rw[i] + G), rx);
  const put = (c, x, w, y, v, b) => !c || v == null || v === '' ? '' : text(c.a === 'l' ? x : c.a === 'c' ? x + w / 2 : x + w, y, v, { b, a: c.a === 'l' ? 'start' : c.a === 'c' ? 'middle' : 'end' });
  left.forEach((c, i) => { cells += put(c, lx[i], lw[i], top + H, c.h, 1) + put(c, lx[i], lw[i], top, c.t, 1); if (c.g) cells += text(lx[i] + lw[i], top, c.g, { b: 1, a: 'end' }); });
  right.forEach((c, i) => { cells += put(c, rrx[i], rw[i], top + H, c.h, 1) + put(c, rrx[i], rw[i], top, c.t, 1); });
  if (span) { const a = lx[span.from], z = lx[span.to] + lw[span.to]; cells += text((a + z) / 2, top, span.text, { b: 1, a: 'middle' }) + line(a, top + 3, z, top + 3); }
  if (lights) lights.heads.forEach((h, i) => { cells += text(x0 + total - LW + 19 + i * 14, top + H, h, { b: 1, a: 'middle', z: 9 }); });
  if (rule) cells += line(x0, top + H + 8, rule === 'left' ? x0 + L : x0 + total, top + H + 8);
  if (favTop && fav) { const q = X(ax.ref); cells += text(q - 5.6, top + H, fav[0][0], { b: 1, a: 'end', c: fav[0][1] }) + text(q + 5.6, top + H, fav[1][0], { b: 1, c: fav[1][1] }); } else if (!favTop) cells += text(px + PW / 2, top, titles[0], { b: 1, a: 'middle' }) + text(px + PW / 2, top + H, titles[1], { b: 1, a: 'middle' });
  const maxw = Math.max(...rows.filter(r => r.k === 'study' && r.e).map(r => r.w || 0), 1e-9), first = y0 - 8; let lastPool = y0;
  let zebra = 0, under = '';
  for (const r of rows) {
    const c = y - 3.6, b = !plain && (r.k === 'pool' || r.k === 'pi'); if (r.k === 'study' && zebra++ % 2 === 0 && LK.stripes) under += `<rect x="${n2(x0 - 5)}" y="${n2(c - H / 2)}" width="${n2(total + 10)}" height="${H}" fill="#f1f4f7"/>`; if (r.k === 'head') zebra = 0;
    if (r.k === 'head') cells += text(x0, y, r.cells[0], { b: 1 });
    else if (r.k === 'stat') cells += stat(x0, y, r.parts);
    else { (r.cells || []).forEach((v, i) => { cells += put(left[i], lx[i], lw[i], y, v, b); }); (r.right || []).forEach((v, i) => { cells += put(right[i], rrx[i], rw[i], y, v, b); }); }
    if (lights && r.k === 'study') (lights.of(r.id) || []).forEach((j, i) => { const J = self.JC[j]; if (!J) return; const lx = x0 + total - LW + 19 + i * 14, dark = /Moderate|Some|Unclear/.test(j); cells += `<circle cx="${n2(lx)}" cy="${n2(c)}" r="5.4" fill="${J[0]}"/>` + text(lx, c + 2.9, J[1], { b: 1, a: 'middle', z: 8, c: dark ? '#000' : '#fff' }); });
    if (r.e && r.k === 'study') {
      const a = clip(r.e.lo), z = clip(r.e.hi); s += ciLine(a, z, c); if (X(r.e.lo) >= px - 0.01) s += cap(a, c); if (X(r.e.hi) <= px + PW + 0.01) s += cap(z, c);
      if (X(r.e.lo) < px - 0.01) s += `<path d="M${a + 3} ${c - 2}L${a} ${c}L${a + 3} ${c + 2}" fill="none" stroke="#000" stroke-width=".75"/>`;
      if (X(r.e.hi) > px + PW + 0.01) s += `<path d="M${z - 3} ${c - 2}L${z} ${c}L${z - 3} ${c + 2}" fill="none" stroke="#000" stroke-width=".75"/>`;
      const q = 11.6 * (LK.sizing === 'equal' ? 0.6 : Math.sqrt((r.w ?? 1) / maxw) * (r.small ? 0.6 : 1)) * LK.size, x = X(r.e.est);
      if (x >= px && x <= px + PW) s += marker(LK.shape, x, c, q, LK.cStudy) + (!LK.tick || LK.shape === 'bar' ? '' : line(x, c - Math.min(2, Math.max(q / 2, 1.6)), x, c + Math.min(2, Math.max(q / 2, 1.6))));
    } else if (r.e && r.k === 'pool') { lastPool = c; s += pooledMark(clip(r.e.lo), clip(r.e.est), clip(r.e.hi), c); }
    else if (r.k === 'pi' && LK.pi === 'line') s += `<line x1="${n2(clip(r.pi[0]))}" y1="${n2(c)}" x2="${n2(clip(r.pi[1]))}" y2="${n2(c)}" stroke="${LK.cPool}" stroke-width="1.3" stroke-dasharray="4 2"/>` + r.pi.map(v => X(v) >= px - 0.01 && X(v) <= px + PW + 0.01 ? `<line x1="${n2(X(v))}" y1="${n2(c - 3)}" x2="${n2(X(v))}" y2="${n2(c + 3)}" stroke="${LK.cPool}" stroke-width="1.3"/>` : '').join('');
    else if (r.k === 'pi') s += `<rect x="${clip(r.pi[0]).toFixed(2)}" y="${c - 1.2}" width="${Math.max(0.5, clip(r.pi[1]) - clip(r.pi[0])).toFixed(2)}" height="2.4" fill="#8c8c8c" stroke="#595959" stroke-width=".6"/>`;
    y += H;
  }
  const ay = y - H / 2 - 3.6, v = [];
  if (ax.ref != null) v.push(line(X(ax.ref), first, X(ax.ref), ay));
  if (LK.dotted && dotted != null && X(dotted) >= px && X(dotted) <= px + PW) v.push(line(X(dotted), first, X(dotted), lastPool, 'stroke-dasharray="1.6 1.8"'));
  s += line(px, ay, px + PW, ay); ax.at.forEach(a => { s += line(X(a), ay, X(a), ay + 6) + text(X(a), ay + 21.5, String(a).replace('-', '−'), { a: 'middle' }); });
  if (xlab) s += text(px + PW / 2, ay + 38, xlab, { a: 'middle' });
  if (fav && !favTop) { const m0 = X(ax.ref); s += text(m0 - 5.6, ay + 45, fav[0][0], { a: 'end', c: fav[0][1] }) + text(m0 + 5.6, ay + 45, fav[1][0], { c: fav[1][1] }); }
  foot.forEach((r, i) => { cells += stat(x0, y + i * H, r.parts); });
  let note = 0; if (lights) { const ws = lights.note.split(' '), ls = ['']; ws.forEach(q => { const t = ls[ls.length - 1]; if (tw(t + ' ' + q, 0, 8.5) > total) ls.push(q); else ls[ls.length - 1] = t ? t + ' ' + q : q; }); const ny = Math.max(y + foot.length * H, ay + 45) + 12; ls.forEach((q, i) => { cells += text(x0, ny + i * 11, q, { z: 8.5 }); }); note = ls.length * 11 + 6; }
  const h = Math.max(y + foot.length * H, ay + 45) + 40 + note;
  return `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${W.toFixed(0)} ${h.toFixed(0)}" width="${W.toFixed(0)}" height="${h.toFixed(0)}" data-crop="${(x0 - 22).toFixed(0)} 22 ${(total + 44).toFixed(0)} ${(h - 42).toFixed(0)}" font-family='${LK.font}' role="img" aria-label="${esc('Forest plot: ' + name)}"><rect width="100%" height="100%" fill="#fff"/>${under}${v.join('')}${s}${cells}</svg>`;
}
function favours(st, m) {
  if (MA.isSingle(m)) return null;
  const f = [['Favors ' + lower(st.int), LK.cGood], ['Favors ' + lower(st.ctl), LK.cBad]]; return st.higher ? f.reverse() : f;
}
const dec = v => { v = v.filter(Number.isFinite); for (const k of [0, 1]) if (v.every(x => Math.abs(x - +x.toFixed(k)) < 1e-8)) return k; return 2; };
function forest(A, name, st) {
  const { o, rows, es, all } = A, ty = o.type, m = o.measure, R = { a: 'r' }, tot = c => rows.reduce((s, d) => s + d[c], 0);
  const cols = { binary: ['events_e', 'n_e', '%e', 'events_c', 'n_c', '%c'], continuous: ['mean_e', 'sd_e', 'n_e', 'mean_c', 'sd_c', 'n_c'], rate: ['events_e', 'time_e', 'events_c', 'time_c'], generic: [], proportion: ['events', 'n'], correlation: ['n'], mean: ['mean', 'sd', 'n'] }[ty].filter(c => LK.pct || c[0] !== '%');
  const head = c => c[0] === '%' ? '%' : c.startsWith('events') ? 'Events' : c.startsWith('time') ? 'Time' : c[0] === 'n' ? 'Total' : c.startsWith('mean') ? 'Mean' : 'SD', dd = {};
  for (const f of ['mean', 'sd']) { const v = rows.flatMap(d => [d[f], d[f + '_e'], d[f + '_c']]).filter(x => x != null); dd[f] = dec(v); }
  const get = (d, c) => c === '%e' ? (100 * d.events_e / d.n_e).toFixed(1) : c === '%c' ? (100 * d.events_c / d.n_c).toFixed(1) : /^(mean|sd)/.test(c) ? d[c].toFixed(dd[c.replace(/_.$/, '')]) : String(d[c]);
  const last = { binary: 'n', continuous: 'n', rate: 'time' }[ty];
  const left = [{ h: 'Study', a: 'l' }, ...cols.map(c => ({ h: head(c), a: c[0] === '%' ? 'c' : 'r', g: last && c === last + '_e' ? st.int : last && c === last + '_c' ? st.ctl : null, after: ty === 'binary' && LK.pct ? 1 : 0 }))];
  const right = [{ h: `${short(m)} ${ciHead()}`, ...R }, ...(LK.weight && !A.all.noWeights ? [{ h: 'Weight', ...R }] : [])];
  const order = ix => { const k = { name: i => 0, data: i => i, effect: i => es[i] ? es[i].y : Infinity, weight: i => -all.weights[i], year: i => +rows[i].year || Infinity }[st.sort]; return ix.slice().sort((a, b) => st.sort === 'name' ? rows[a].study.localeCompare(rows[b].study, 'en', { sensitivity: 'base' }) : k(a) - k(b) || a - b); };
  const study = i => ({ k: 'study', id: rows[i].study, cells: [rows[i].study, ...cols.map(c => get(rows[i], c))], right: [es[i] ? ciText(m, es[i]) : '', all.weights[i].toFixed(1) + '%'], e: es[i], w: all.weights[i] });
  const totals = ix => cols.map(c => /^n(_|$)/.test(c) ? String(ix.reduce((s, i) => s + rows[i][c], 0)) : '');
  const pool = (label, f, ix) => ({ k: 'pool', cells: [label, ...totals(ix)], right: [f ? ciText(m, f) : '', ix.reduce((s, i) => s + all.weights[i], 0).toFixed(1) + '%'], e: f });
  const out = [], every = rows.map((_, i) => i);
  if (LK.layout !== 'house') return journal();
  function journal() { // layouts modelled on those of the R package meta
    const L = LK.layout, rnd = o.model === 'random', how = { Inverse: 'IV', MH: 'M-H', Peto: 'Peto', GLMM: 'GLMM' }[o.pooling], nm = MA.NAMES[m].replace(/ \(.*/, ''), H95 = ciHead(), d2 = digits(m), sup = { sup: '2' }, F = [];
    const pj = p => !(p >= 0.001) ? '< .001' : '= ' + (p < 0.01 ? p.toFixed(3) : p.toFixed(2)).replace(/^0/, ''), pb = p => !(p >= 0.001) ? '<0.001' : '=' + (p < 0.01 ? p.toFixed(3) : p.toFixed(2)), i2 = f => Math.round(f.I2), tq = (f, k) => f.tau2 > 0 && f.tau2 < 10 ** -k ? '< ' + (10 ** -k).toFixed(k) : '= ' + (f.tau2 === 0 ? '0' : f.tau2.toFixed(k));
    const het = f => L === 'revman' ? [t('Heterogeneity: '), ...(rnd ? [t('Tau'), sup, t(` ${tq(f, 3)}; `)] : []), t('Chi'), sup, t(` = ${f.Q.toFixed(2)}, df = ${f.dfQ} (P ${pf(f.pQ)}); I`), sup, t(` = ${i2(f)}%`)] : L === 'bmj' ? [t('Test for heterogeneity: '), ...(rnd ? [t('τ'), sup, t(`${tq(f, 2).replace(' ', '')}; `)] : []), t('χ'), sup, t(`=${f.Q.toFixed(2)}, df=${f.dfQ}, P${pb(f.pQ)}; I`), sup, t(`=${i2(f)}%`)] : L === 'jama' ? [t('Heterogeneity: '), { chi: f.dfQ }, t(` = ${f.Q.toFixed(2)} (`), it('P'), t(` ${pj(f.pQ)}), `), it('I'), sup, t(` = ${i2(f)}%`)] : [t('Heterogeneity: '), it('I'), sup, t(` = ${f.I2 > 0 ? f.I2.toFixed(1) : 0}%, `), it('τ'), sup, t(` ${tq(f, 4)}, `), it('p'), t(` ${pf(f.pQ)}`)];
    const eff = f => L === 'bmj' ? [t(`Test for overall effect: ${f.df ? 't' : 'Z'}=${f.stat.toFixed(2)}, P${pb(f.p)}`)] : L === 'jama' ? [t('Test for overall effect: '), it(f.df ? 't' : 'z'), t(` = ${f.stat.toFixed(2)} (`), it('P'), t(` ${pj(f.p)})`)] : [t(`Test for overall effect: ${f.df ? 't' : 'Z'} = ${f.stat.toFixed(2)} (P ${pf(f.p)})`)];
    const merge = L === 'bmj' && ty === 'binary', cc = L === 'jama' ? [] : merge ? ['E', 'C'] : cols, val = (d, c) => c === 'E' ? `${d.events_e} / ${d.n_e}` : c === 'C' ? `${d.events_c} / ${d.n_c}` : get(d, c), sums = ix => cc.map(c => { const k = c === 'E' ? 'n_e' : c === 'C' ? 'n_c' : c; return /^n(_|$)/.test(k) ? String(ix.reduce((s, i) => s + rows[i][k], 0)) : ''; });
    const heads = left.slice(1), model = `${how}, ${rnd ? (L === 'bmj' ? 'random' : 'Random') : L === 'bmj' ? 'fixed' : 'Fixed'}`, two = L === 'revman' ? [nm, `${model}, 95% CI`] : L === 'bmj' ? [`${nm}, ${how},`, `${rnd ? 'random' : 'fixed'} (95% CI)`] : [name, title2(m)];
    const first = L === 'jama' ? { h: 'Source', a: 'l' } : L === 'meta' ? { h: 'Study', a: 'l' } : { t: 'Study or', h: L === 'bmj' ? 'subgroup' : 'Subgroup', a: 'l' }, wcol = LK.weight && L !== 'jama' && !A.all.noWeights ? [L === 'bmj' ? { t: 'Weight', h: '(%)', a: 'c' } : { h: 'Weight', a: 'r' }] : [], ecol = L === 'jama' ? { h: `${short(m)} ${H95}`, a: 'l' } : L === 'meta' ? { h: `${short(m)} ${H95}`, a: 'r' } : { t: two[0], h: two[1], a: 'c' };
    const mid = merge ? [{ h: st.int, a: 'c' }, { h: st.ctl, a: 'c' }] : L === 'jama' ? [] : heads, onLeft = L === 'revman' || L === 'jama', lf = [first, ...mid, ...(onLeft ? [...wcol, ecol] : [])], rt = onLeft ? [] : L === 'bmj' ? [...wcol, ecol] : [ecol, ...wcol];
    const mk = (k, label, vals, w, e, extra) => { const wv = wcol.length ? [w == null ? '' : w.toFixed(1) + (L === 'bmj' ? '' : '%')] : [], ev = e ? ciText(m, e) : ''; return { k, cells: [label, ...vals, ...(onLeft ? [...wv, ev] : [])], right: onLeft ? [] : L === 'bmj' ? [...wv, ev] : [ev, ...wv], e, ...extra }; };
    const wt = ix => ix.reduce((s, i) => s + all.weights[i], 0), stu = i => mk('study', (L === 'bmj' && A.groups ? '  ' : '') + rows[i].study, cc.map(c => val(rows[i], c)), all.weights[i], es[i], { w: all.weights[i], id: rows[i].study }), total = L === 'jama' ? 'Total' : L === 'meta' ? `${rnd ? 'Random effects' : 'Common effect'} model` : 'Total (95% CI)', eachTest = (L === 'revman' || L === 'bmj') && !MA.isSingle(m);
    if (A.groups) for (const g of A.groups) { F.push({ k: 'head', cells: [g.name] }, ...order(g.ix).map(stu), mk('pool', L === 'meta' ? total : L === 'jama' ? 'Subtotal' : 'Subtotal (95% CI)', sums(g.ix), wt(g.ix), g.fit)); if (LK.stats && g.fit) { if (g.fit.k > 1) F.push({ k: 'stat', parts: het(g.fit) }); if (eachTest) F.push({ k: 'stat', parts: eff(g.fit) }); } if (L !== 'jama') F.push({ k: 'gap' }); } else { F.push(...order(every).map(stu)); if (L !== 'jama') F.push({ k: 'gap' }); }
    if (A.common) F.push(mk('pool', 'Common effect model', sums(every), null, A.common)); F.push(mk('pool', A.common ? 'Random effects model' : total, sums(every), wt(every), all));
    if (all.pi) { const v = interval(fx(all.pi[0], d2), fx(all.pi[1], d2)), q = mk('pi', 'Prediction interval', cc.map(() => ''), null, null, { pi: all.pi }), side = onLeft ? q.cells : q.right; side[side.indexOf('', onLeft ? 1 + cc.length + wcol.length : L === 'bmj' ? wcol.length : 0)] = v; F.push(q); }
    const ft = []; if (LK.stats) { if (all.k > 1) ft.push({ parts: het(all) }); ft.push(...hetCi(A, st)); if (!MA.isSingle(m) && L !== 'meta') ft.push({ parts: eff(all) }); if (A.between && L !== 'jama') ft.push({ parts: L === 'meta' ? [t('Test for subgroup differences: '), { chi: A.between.df }, t(` = ${A.between.Q.toFixed(2)}, df = ${A.between.df} (`), it('p'), t(` ${pf(A.between.p)})`)] : L === 'bmj' ? [t('Test for subgroup differences: χ'), sup, t(`=${A.between.Q.toFixed(2)}, df=${A.between.df}, P${pb(A.between.p)}`)] : [t('Test for subgroup differences: Chi'), sup, t(` = ${A.between.Q.toFixed(2)}, df = ${A.between.df} (P ${pf(A.between.p)})`)] }); }
    return layout({ name, m, left: lf, right: rt, rows: F, ax: axis(m, es.filter(Boolean).flatMap(e => [e.lo, e.hi]).concat(all.pi || []), st.axis), fav: favours(st, m), dotted: all.est, foot: ft, titles: two, rule: L === 'jama' ? 'left' : L === 'meta' ? null : 'all', span: merge ? { from: 1, to: 2, text: 'No of events / total' } : null, favTop: L === 'jama', xlab: L === 'jama' ? `${short(m)} ${H95}` : null, plain: L === 'jama' || L === 'bmj', lights: st.lights });
  }
  if (A.groups) for (const g of A.groups) { out.push({ k: 'head', cells: [g.name] }, ...order(g.ix).map(study), pool('Subtotal', g.fit, g.ix)); if (LK.stats && g.fit && g.fit.k > 1) out.push({ k: 'stat', parts: hetParts(g.fit, st.tau2) }); out.push({ k: 'gap' }); }
  else out.push(...order(every).map(study), { k: 'gap' });
  out.push(pool(o.model === 'random' ? 'Random effects model' : 'Common effect model', all, every));
  if (A.common) out.splice(out.length - 1, 0, pool('Common effect model', A.common, every)), out[out.length - 2].right[1] = '';
  if (all.pi) out.push({ k: 'pi', cells: ['Prediction interval'], right: [interval(fx(all.pi[0], digits(m)), fx(all.pi[1], digits(m)))], pi: all.pi });
  const foot = []; if (all.k > 1) foot.push({ parts: hetParts(all, st.tau2) }); foot.push(...hetCi(A, st));
  if (!MA.isSingle(m)) foot.push({ parts: [t('Test for overall effect: '), it(all.df ? 't' : 'z'), t(` = ${all.stat.toFixed(2)} (`), it('p'), t(` ${pf(all.p)})`)] });
  if (A.between) foot.push({ parts: [t('Test for subgroup differences: '), { chi: A.between.df }, t(` = ${A.between.Q.toFixed(2)}, df = ${A.between.df} (`), it('p'), t(` ${pf(A.between.p)})`)] });
  if (!LK.stats) foot.length = 0;
  const ax = axis(m, es.filter(Boolean).flatMap(e => [e.lo, e.hi]).concat(all.pi || []), st.axis);
  return layout({ name, m, left, right, rows: out, ax, fav: favours(st, m), dotted: all.est, foot, lights: st.lights });
}
function series(list, A, name, st, verb) { // leave-one-out and cumulative plots
  const m = A.o.measure, rows = list.map(x => ({ k: 'study', cells: [`${verb} ${x.name}`], right: [ciText(m, x.fit)], e: x.fit, w: 1, small: 1 }));
  rows.push({ k: 'gap' }, { k: 'pool', cells: ['All studies'], right: [ciText(m, A.all)], e: A.all });
  return layout({ name, m, left: [{ h: 'Study', a: 'l' }], right: [{ h: `${short(m)} ${ciHead()}`, a: 'r' }], rows, ax: axis(m, list.flatMap(x => [x.fit.lo, x.fit.hi]), st.axis), fav: favours(st, m), dotted: A.all.est, foot: [] });
}
function scatter({ name, pts, x, y, xl, yl, log, flip, under = () => '', label }) {
  const W = 620, H = 440, l = 66, r = 24, tp = 40, b = 54, f = log ? Math.log : v => v, X = v => l + (W - l - r) * (f(v) - f(x.lo)) / (f(x.hi) - f(x.lo)), Y = v => { const q = (v - y.lo) / (y.hi - y.lo); return tp + (H - tp - b) * (flip ? q : 1 - q); };
  let s = `<rect x="${l}" y="${tp}" width="${W - l - r}" height="${H - tp - b}" fill="none" stroke="#000" stroke-width=".8"/>`;
  x.at.forEach(a => { s += line(X(a), H - b, X(a), H - b + 5) + text(X(a), H - b + 18, String(a), { a: 'middle', z: 11 }); }); y.at.forEach(a => { s += line(l - 5, Y(a), l, Y(a)) + text(l - 8, Y(a) + 4, String(a), { a: 'end', z: 11 }); });
  const taken = [], dots = pts.map(p => ({ ...p, cx: X(p.x), cy: Y(p.y), r: p.r || 4 }));
  dots.forEach(p => { const c = p.c || LK.cStudy, sh = LK.shape === 'bar' ? 'circle' : LK.shape, t = marker(sh, p.cx, p.cy, p.r * 1.7725 * (p.open ? 1 : LK.size), p.open ? '#fff' : c, ` fill-opacity="${p.open ? 1 : 0.6}" stroke="${c}"`); s += `<g>${t}<title>${esc(p.study)}</title></g>`; });
  if (label) dots.forEach(p => { const w = tw(p.study, 0, 9); // skip labels that would collide
    for (const [ax, dx] of [['start', p.r + 4], ['end', -p.r - 4]]) { const a = ax === 'start' ? p.cx + dx : p.cx + dx - w, q = [a, p.cy - 6, a + w, p.cy + 5]; if (a < l + 2 || a + w > W - r - 2 || taken.some(z => q[0] < z[2] && q[2] > z[0] && q[1] < z[3] && q[3] > z[1])) continue; taken.push(q); s += text(p.cx + dx, p.cy + 3, p.study, { a: ax, z: 9 }); break; } });
  return `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" font-family='${LK.font}' role="img" aria-label="${esc(name)}"><rect width="100%" height="100%" fill="#fff"/>${under(X, Y, l, W - r, tp, H - b)}${s}${text((l + W - r) / 2, 24, name, { b: 1, a: 'middle', z: 13 })}${text((l + W - r) / 2, H - 14, xl, { a: 'middle', z: 12 })}<text transform="translate(18 ${(tp + H - b) / 2}) rotate(-90)" text-anchor="middle" font-size="12">${esc(yl)}</text></svg>`;
}
const span = (v, n) => { const at = pretty(Math.min(...v), Math.max(...v), n); return { lo: at[0], hi: at[at.length - 1], at }; };
function funnel(A, name, fill = []) {
  const m = A.o.measure, ratio = MA.isRatio(m), inv = ratio ? Math.exp : v => v, es = A.es.map((e, i) => e && { study: A.rows[i].study, x: inv(e.y), y: e.se }).filter(Boolean), smax = Math.max(...es.map(p => p.y)) * 1.08, mu = A.all.mu;
  fill.forEach(q => es.push({ study: 'Filled by trim and fill', x: inv(q.y), y: Math.sqrt(q.v), open: 1 })); const ys = pretty(0, smax, 5).filter(v => v <= smax), ext = es.map(p => Math.log ? (ratio ? Math.log(p.x) : p.x) : 0).concat([mu - 2 * smax, mu + 2 * smax, ...(MA.isSingle(m) ? [] : [0])]); let lo = Math.min(...ext), hi = Math.max(...ext);
  let x; if (ratio) { const at = [0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500].filter(v => Math.log(v) >= lo && Math.log(v) <= hi); x = { lo: Math.exp(lo), hi: Math.exp(hi), at: at.length > 1 ? at : [+Math.exp(lo).toFixed(2), +Math.exp(hi).toFixed(2)] }; } else { const at = pretty(lo, hi, 6); x = { lo, hi, at: at.filter(v => v >= lo && v <= hi) }; }
  const xl = m === 'PLOGIT' ? 'Logit-transformed proportion' : m === 'ZCOR' ? "Fisher's z" : MA.NAMES[m];
  return scatter({ name, pts: es, x, y: { lo: 0, hi: smax, at: ys }, xl, yl: 'Standard error', log: ratio, flip: 1, under: (X, Y, l, r, tp, bt) => {
    const cl = v => Math.max(l, Math.min(r, X(inv(v)))); let s = '';
    if (!MA.isSingle(m)) { // shading shows where a study would be significant
      s += `<rect x="${l}" y="${tp}" width="${r - l}" height="${bt - tp}" fill="#f1f1f1"/>`;
      for (const [z, c] of [[2.5758, '#dcdcdc'], [1.96, '#bdbdbd'], [1.6449, '#fff']]) { const p = []; for (let i = 0; i <= 40; i++) p.push([cl(-z * smax * i / 40), Y(smax * i / 40)]); const q = []; for (let i = 40; i >= 0; i--) q.push([cl(z * smax * i / 40), Y(smax * i / 40)]); s += `<polygon points="${p.concat(q).map(a => a.map(v => v.toFixed(1)).join()).join(' ')}" fill="${c}"/>`; }
      [['p > 0.10', '#fff'], ['0.05 to 0.10', '#bdbdbd'], ['0.01 to 0.05', '#dcdcdc'], ['p < 0.01', '#f1f1f1']].forEach(([n, c], i) => { s += `<rect x="${r - 92}" y="${tp + 8 + i * 15}" width="11" height="11" fill="${c}" stroke="#000" stroke-width=".6"/>` + text(r - 77, tp + 17 + i * 15, n, { z: 10 }); });
    }
    return s + line(X(inv(mu)), tp, X(inv(mu)), bt, 'stroke-dasharray="2 2"') + line(X(inv(mu)), tp, cl(mu - 1.96 * smax), bt, 'stroke-dasharray="2 2"') + line(X(inv(mu)), tp, cl(mu + 1.96 * smax), bt, 'stroke-dasharray="2 2"');
  } });
}
function bubble(A, g, name, cov) {
  const xs = g.points.map(p => p.x), sp = Math.max(...xs) - Math.min(...xs), lo = Math.min(...xs) - sp * 0.08, hi = Math.max(...xs) + sp * 0.08, wm = Math.max(...g.points.map(p => p.w)), curve = Array.from({ length: 41 }, (_, i) => lo + (hi - lo) * i / 40), y = span(g.points.map(p => p.est).concat(curve.map(g.line)), 5);
  return scatter({ name, label: 1, pts: g.points.map(p => ({ study: p.study, x: p.x, y: p.est, r: 3 + 11 * Math.sqrt(p.w / wm) })), x: { lo, hi, at: pretty(lo, hi, 6).filter(v => v >= lo && v <= hi) }, y, xl: cov, yl: title2(A.o.measure), under: (X, Y) => `<polyline points="${curve.map(c => X(c).toFixed(1) + ',' + Y(g.line(c)).toFixed(1)).join(' ')}" fill="none" stroke="${LK.cPool}" stroke-width="1.5"/>` });
}
function baujatPlot(p, name) { const x = span([0, ...p.map(a => a.x)], 5), y = span([0, ...p.map(a => a.y)], 5); x.hi *= 1.02; return scatter({ name, label: 1, pts: p, x, y, xl: 'Contribution to heterogeneity', yl: 'Influence on the pooled result' }); }
/* The picture in the result banner: each study as a dot, with the pooled result below. White on the page's colour. */
function banner(m, dots, all, fav) {
  const f = MA.isRatio(m) ? Math.log : v => v, ref = MA.isSingle(m) ? null : f(MA.isRatio(m) ? 1 : 0), a = f(all.lo), b = f(all.hi), v = dots.map(d => f(d.est)), sp = Math.max(b - a, 1e-6), mid = f(all.est); let lo = Math.min(a, ...v.map(x => Math.max(x, mid - 2.2 * sp))), hi = Math.max(b, ...v.map(x => Math.min(x, mid + 2.2 * sp))); if (ref != null) { lo = Math.min(lo, ref); hi = Math.max(hi, ref); const r = Math.max(hi - ref, ref - lo); lo = Math.min(lo, ref - r * 0.55); hi = Math.max(hi, ref + r * 0.55); } const pd = (hi - lo) * 0.09; lo -= pd; hi += pd;
  const X = x => 14 + 372 * (x - lo) / (hi - lo), mw = Math.max(...dots.map(d => d.w), 1e-9), put = []; let s = '';
  dots.map((d, i) => ({ x: X(Math.min(hi, Math.max(lo, v[i]))), r: 3 + 8 * Math.sqrt(d.w / mw) })).sort((p, q) => q.r - p.r).forEach(d => { let y = 58 - d.r; for (let t = 0; t < 14 && put.some(q => Math.hypot(q.x - d.x, q.y - y) < q.r + d.r + 1.5); t++) y -= 4; y = Math.max(d.r + 2, y); put.push({ ...d, y }); s += `<circle cx="${n2(d.x)}" cy="${n2(y)}" r="${n2(d.r)}" fill="#fff" fill-opacity=".82"/>`; });
  s += `<path d="M14 66H386" stroke="#fff" stroke-opacity=".45" stroke-width="1.5"/>` + (ref != null ? `<path d="M${n2(X(ref))} 6V112" stroke="#fff" stroke-width="1.6" stroke-dasharray="4 4"/>` : '');
  const l = X(a), h = X(b), c = X(mid); s += h - l < 16 ? `<path d="M${n2(l)} 90H${n2(h)}" stroke="#ff7a5c" stroke-width="5"/><circle cx="${n2(c)}" cy="90" r="7" fill="#ff7a5c"/>` : `<path d="M${n2(l)} 90L${n2(c)} 78L${n2(h)} 90L${n2(c)} 102Z" fill="#ff7a5c" stroke="#fff" stroke-width="1.2"/>`;
  if (fav) { const q = X(ref); s += `<text x="${n2(q - 9)}" y="126" font-size="13" text-anchor="end">${esc(fav[0])}</text><text x="${n2(q + 9)}" y="126" font-size="13">${esc(fav[1])}</text>`; }
  return `<svg viewBox="0 0 400 ${fav ? 134 : 112}" role="img" aria-label="Each study's estimate, with the pooled result below">${s}</svg>`;
}
self.PLOTS = { banner, look: LK, HOUSE, PRESETS, marker, pooledMark, ciLine, cap, interval, ciHead, layout, axis, scatter, text, line, tw, lower, pretty, favours, title2, short, dec, forest, series, funnel, bubble, baujatPlot, ciText, digits, esc, pf };
}
