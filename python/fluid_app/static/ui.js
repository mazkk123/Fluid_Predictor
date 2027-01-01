// Small DOM helpers, icons, form controls and charts.

export function h(tag, props = {}, ...children) {
  const el = document.createElement(tag);
  for (const [k, v] of Object.entries(props || {})) {
    if (v == null || v === false) continue;
    if (k.startsWith('on')) el.addEventListener(k.slice(2), v);
    else if (k === 'class') el.className = v;
    else if (k in el && !k.includes('-') && k !== 'list' && k !== 'role') el[k] = v;
    else el.setAttribute(k, v === true ? '' : v);
  }
  el.append(...children.flat(Infinity).filter(c => c != null && c !== false));
  return el;
}
const PATHS = {
  undo: 'M4 8h9a4 4 0 0 1 0 8H8M7 5 4 8l3 3', redo: 'M16 8H7a4 4 0 0 0 0 8h5M13 5l3 3-3 3', menu: 'M4 6h12M4 10h12M4 14h12',
  first: 'M5 5v10M15 5l-7 5 7 5z', back: 'M14 5l-8 5 8 5z', prev: 'M12 5l-5 5 5 5', next: 'M8 5l5 5-5 5', play: 'M6 4l10 6-10 6z', pause: 'M7 5v10M13 5v10',
  loop: 'M5 9V8a2 2 0 0 1 2-2h8M13 4l2 2-2 2M15 11v1a2 2 0 0 1-2 2H5M7 16l-2-2 2-2', scene: 'M10 3l6 3.5v7L10 17l-6-3.5v-7zM4 6.5l6 3.5 6-3.5M10 10v7',
  physics: 'M10 3c3 4 5 6 5 9a5 5 0 0 1-10 0c0-3 2-5 5-9z', look: 'M2.5 10S5.500 5 10 5s7.500 5 7.500 5-3 5-7.500 5-7.500-5-7.500-5zM10 12a2 2 0 1 0 0-4 2 2 0 0 0 0 4z', analyse: 'M4 16V4M4 16h12M7 12l3-4 2 2 4-5',
  script: 'M7 6l-4 4 4 4M13 6l4 4-4 4M11.500 4l-3 12',
  data: 'M10 3v9M6.500 9l3.500 3.500L13.500 9M4 14v2h12v-2', fit: 'M4 7V4h3M13 4h3v3M16 13v3h-3M7 16H4v-3M7.500 7.500h5v5h-5z', move: 'M10 3v14M3 10h14M8 5l2-2 2 2M8 15l2 2 2-2M5 8l-2 2 2 2M15 8l2 2-2 2',
  scale: 'M4 11h5v5H4zM11 9l5-5M12 4h4v4', predict: 'M2.5 5a1.5 1.5 0 1 0 3.0 0a1.5 1.5 0 1 0 -3.0 0M2.5 15a1.5 1.5 0 1 0 3.0 0a1.5 1.5 0 1 0 -3.0 0M8.5 10a1.5 1.5 0 1 0 3.0 0a1.5 1.5 0 1 0 -3.0 0M14.5 5a1.5 1.5 0 1 0 3.0 0a1.5 1.5 0 1 0 -3.0 0M14.5 15a1.5 1.5 0 1 0 3.0 0a1.5 1.5 0 1 0 -3.0 0M5.2 6l3.500 3M5.2 14l3.500-3M11.300 9l3.500-3M11.300 11l3.500 3', top: 'M10 3v10M6.500 9.500L10 13l3.500-3.500M4 17h12', front: 'M4 5h12v10H4z', camera: 'M3 7h3l1.500-2h5L14 7h3v9H3zM10 13.500a2.500 2.500 0 1 0 0-5 2.500 2.500 0 0 0 0 5z',
  record: 'M10 15a5 5 0 1 0 0-10 5 5 0 0 0 0 10z', stop: 'M6 6h8v8H6z', full: 'M11.500 8.500L16 4M12 4h4v4M8.500 11.500L4 16M8 16H4v-4', bin: 'M4 6h12M8 6V4h4v2M6 6l1 10h6l1-10', copy: 'M7 7h9v9H7zM4 13V4h9', plus: 'M10 4v12M4 10h12',
  open: 'M3 15V5h5l2 2h7v8z', save: 'M10 3v9M6.500 9l3.500 3.500L13.500 9M4 14v2h12v-2', load: 'M10 13V4M6.500 7.500L10 4l3.500 3.500M4 14v2h12v-2', reset: 'M4 10a6 6 0 1 0 2-4.500M6 2.500v3h3', theme: 'M15.500 12A6.500 6.500 0 0 1 8 4.500a6 6 0 1 0 7.500 7.500z',
  info: 'M10 17a7 7 0 1 0 0-14 7 7 0 0 0 0 14zM10 9v4.500M10 6.500v.1', phone: 'M6 3h8v14H6zM9.500 14.500h1', file: 'M5 3h7l3 3v11H5zM12 3v3h3',
};
export function icon(name) {
  const s = document.createElementNS('http://www.w3.org/2000/svg', 'svg'); s.setAttribute('viewBox', '0 0 20 20'); s.setAttribute('class', 'i'); s.setAttribute('aria-hidden', 'true');
  const p = document.createElementNS(s.namespaceURI, 'path'); p.setAttribute('d', PATHS[name] || ''); s.append(p); return s;
}

export const compact = v => {
  const a = Math.abs(v); if (!Number.isFinite(v)) return '–';
  if (a >= 1e6) return +(v / 1e6).toFixed(a >= 1e7 ? 0 : 1) + 'M'; if (a >= 1e4) return +(v / 1e3).toFixed(a >= 1e5 ? 0 : 1) + 'K';
  if (a >= 100) return Math.round(v).toLocaleString('en'); if (a >= 1 || a === 0) return String(+v.toFixed(2)); return String(+v.toPrecision(2));
};
export const bytes = n => n < 1e6 ? Math.max(1, Math.round(n / 1e3)) + ' KB' : n < 1e9 ? (n / 1e6).toFixed(1) + ' MB' : (n / 1e9).toFixed(2) + ' GB';

let uid = 0;
const trim = (v, step) => { const d = Math.max(0, Math.min(6, Math.ceil(-Math.log10(step) - 1e-9))); return String(+(+v).toFixed(d)); };
export function numberInput({ value, min, max, step = 0.01, label, set, id }) {
  const el = h('input', { id, inputmode: min < 0 ? 'text' : 'decimal', value: trim(value, step), 'aria-label': label, autocomplete: 'off' });
  const commit = () => { const v = parseFloat(el.value.replace(/,/g, '')); if (Number.isFinite(v)) { value = Math.min(Math.max(v, min), max); set(value); } el.value = trim(value, step); };
  el.addEventListener('change', commit);
  el.addEventListener('focus', () => el.select());
  el.addEventListener('keydown', e => {
    if (e.key === 'Enter') el.blur();
    if (e.key === 'ArrowUp' || e.key === 'ArrowDown') { e.preventDefault(); el.value = trim(+el.value + (e.key === 'ArrowUp' ? 1 : -1) * step * (e.shiftKey ? 10 : 1), step); commit(); }
  });
  el.show = v => { value = v; el.value = trim(v, step); };
  return el;
}
const fill = r => r.style.setProperty('--fill', (100 * (r.value - r.min) / (r.max - r.min || 1)) + '%');
export function slider({ label, value, min, max, step, unit = '', help = '', set, log }) {
  const id = 'c' + ++uid, to = v => log ? Math.log(v) : v, from = v => log ? Math.round(Math.exp(v)) : v;
  const range = h('input', { type: 'range', min: to(min), max: to(max), step: log ? 0.01 : step, value: to(value), 'aria-label': label });
  const num = numberInput({ value, min, max, step, label, id, set: v => { range.value = to(v); fill(range); set(v); } });
  range.addEventListener('input', () => { const v = +from(+range.value); num.show(v); fill(range); set(v, true); });
  range.addEventListener('change', () => set(+from(+range.value)));
  fill(range);
  const text = h('p', { class: 'help', hidden: true }, help);
  const name = help ? h('button', { class: 'q', type: 'button', title: help, 'aria-expanded': 'false', onclick: e => { text.hidden = !text.hidden; e.currentTarget.setAttribute('aria-expanded', String(!text.hidden)); } }, label) : h('label', { htmlFor: id }, label);
  return h('div', { class: 'row' }, name, h('div', { class: 'num' }, num, unit && h('span', {}, unit)), text, range);
}
export function select({ label, value, options, set, help }) {
  const id = 'c' + ++uid;
  const el = h('select', { id, onchange: () => set(el.value) }, options.map(o => { const [v, t] = Array.isArray(o) ? o : [o, o]; return h('option', { value: v, selected: String(v) === String(value) }, t); }));
  return h('div', { class: 'row' }, h('label', { htmlFor: id }, label), el, help && h('p', { class: 'help' }, help));
}
export function toggle({ label, value, set, help }) {
  const id = 'c' + ++uid, el = h('input', { id, type: 'checkbox', class: 'switch', role: 'switch', checked: value, onchange: () => set(el.checked) });
  return h('div', { class: 'row' }, h('label', { htmlFor: id }, label), el, help && h('p', { class: 'help' }, help));
}
export function vector({ label, value, min, max, step = 0.01, set, axes = ['X', 'Y', 'Z'] }) {
  return h('div', { class: 'vec' }, h('span', {}, label), axes.map((a, i) => a && h('label', {}, h('span', {}, a), numberInput({ value: value[i], min, max, step, label: `${label} ${a}`, set: v => set(i, v) }))));
}
export function segmented(el, options, value, set) {
  el.replaceChildren(...options.map(o => {
    const [v, t, off] = Array.isArray(o) ? o : [o, o];
    return h('button', { type: 'button', role: 'radio', 'aria-checked': String(v === value), disabled: off, tabIndex: v === value ? 0 : -1, onclick: () => set(v),
      onkeydown: e => { const d = { ArrowRight: 1, ArrowLeft: -1 }[e.key]; if (!d) return; e.preventDefault(); e.stopPropagation(); const on = options.filter(q => !(Array.isArray(q) && q[2])).map(q => Array.isArray(q) ? q[0] : q); set(on[(on.indexOf(v) + d + on.length) % on.length]); el.querySelector('[aria-checked=true]')?.focus(); } }, t);
  }));
  return el;
}

// ---------------------------------------------------------------- charts

const NS = 'http://www.w3.org/2000/svg';
const s = (tag, a, text) => { const e = document.createElementNS(NS, tag); for (const k in a) e.setAttribute(k, a[k]); if (text != null) e.textContent = text; return e; };
function ticks(hi) { if (!(hi > 0)) return [0, 1]; const p = 10 ** Math.floor(Math.log10(hi / 2)), step = [1, 2, 2.5, 5, 10].map(k => k * p).find(k => hi / k <= 3) || hi; const out = []; for (let v = 0; v < hi + step * 0.999; v += step) out.push(+v.toPrecision(6)); return out; }

// line chart with one axis, a crosshair that names every series, and click to pick an x value
export function lineChart({ title, unit = '', series, x, xLabel = v => v, pick, marker }) {
  const plot = h('div', { class: 'plot' }), tip = h('div', { class: 'tip', hidden: true });
  const el = h('figure', {}, h('figcaption', {}, h('span', {}, title, unit && h('span', { class: 'unit' }, ` (${unit})`)),
    series.length > 1 && h('span', { class: 'keys2' }, series.map(q => h('span', {}, h('i', { style: `background:${q.colour}` }), q.name)))), plot);
  const L = 42, R = 8, T = 8, B = 18, H = 110; let xs = x, W = 0, svg, cross;
  const X = i => L + (W - L - R) * (xs.length > 1 ? i / (xs.length - 1) : 0);
  const draw = () => {
    W = plot.clientWidth; if (!W) return;
    const t = ticks(Math.max(1e-9, ...series.map(q => q.values.reduce((a, b) => Math.max(a, b), 0)))), top = t.at(-1), Y = v => T + (H - T - B) * (1 - v / top);
    svg = s('svg', { viewBox: `0 0 ${W} ${H}`, role: 'img', 'aria-label': `${title}. Latest: ${series.map(q => `${q.name} ${compact(q.values.at(-1))}`).join(', ')} ${unit}` });
    for (const v of t) { svg.append(s('line', { x1: L, x2: W - R, y1: Y(v), y2: Y(v), stroke: 'var(--line)' }), s('text', { x: L - 6, y: Y(v) + 4, 'text-anchor': 'end' }, compact(v))); }
    if (xs.length) svg.append(s('text', { x: L, y: H - 2 }, xLabel(xs[0])), s('text', { x: W - R, y: H - 2, 'text-anchor': 'end' }, xLabel(xs.at(-1))));
    const every = Math.max(1, Math.floor(xs.length / Math.max(W, 1)));
    for (const q of series) { let d = ''; for (let i = 0; i < xs.length; i += every) d += `${d ? 'L' : 'M'}${X(i).toFixed(1)} ${Y(q.values[i]).toFixed(1)}`; svg.append(s('path', { d, fill: 'none', stroke: q.colour, 'stroke-width': 2, 'stroke-linejoin': 'round', 'stroke-linecap': 'round' })); }
    cross = s('line', { y1: T, y2: H - B, stroke: 'var(--soft)', visibility: 'hidden' }); svg.append(cross);
    if (marker != null && marker < xs.length) svg.append(s('line', { x1: X(marker), x2: X(marker), y1: T, y2: H - B, stroke: 'var(--text)', 'stroke-width': 1 }));
    plot.replaceChildren(svg, tip);
  };
  const at = e => { const r = plot.getBoundingClientRect(); return Math.min(Math.max(Math.round((e.clientX - r.left - L) / (W - L - R) * (xs.length - 1)), 0), xs.length - 1); };
  plot.addEventListener('pointermove', e => {
    if (!xs.length || !cross) return; const i = at(e); cross.setAttribute('x1', X(i)); cross.setAttribute('x2', X(i)); cross.setAttribute('visibility', 'visible'); tip.hidden = false;
    tip.replaceChildren(h('span', {}, xLabel(xs[i])), ...series.map(q => h('div', {}, h('i', { style: `background:${q.colour}` }), h('b', {}, compact(q.values[i])), h('span', {}, ` ${series.length > 1 ? q.name : unit}`))));
    tip.style.left = Math.min(Math.max(X(i) + 10, 0), W - tip.offsetWidth) + 'px'; if (X(i) + 10 + tip.offsetWidth > W) tip.style.left = Math.max(X(i) - tip.offsetWidth - 10, 0) + 'px';
  });
  plot.addEventListener('pointerleave', () => { tip.hidden = true; cross?.setAttribute('visibility', 'hidden'); });
  if (pick) plot.addEventListener('click', e => xs.length && pick(xs[at(e)]));
  new ResizeObserver(draw).observe(plot);
  el.update = (nx, values, m) => { xs = nx; series.forEach((q, i) => { q.values = values[i]; }); marker = m; draw(); };
  return el;
}
