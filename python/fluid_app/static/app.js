import { readProject } from './aim.js';
import { Studio, SIZES, BACKDROPS, pixels } from './render.js';
import { View, decodeFrame, decodeMesh, decodeField, effective, stopsOf } from './view.js';
import { h, icon, compact, bytes, slider, select, toggle, vector, segmented, numberInput, lineChart } from './ui.js';

const $ = id => document.getElementById(id);
const phone = matchMedia('(max-width: 820px), (max-width: 960px) and (max-height: 500px)');
const sheetLayout = matchMedia('(max-width: 820px) and (min-height: 500.02px), (max-width: 820px) and (min-width: 0px) and (orientation: portrait)');
const coarse = matchMedia('(pointer: coarse)').matches;
const store = { get(k, d) { try { return JSON.parse(localStorage.getItem('fluid.' + k)) ?? d; } catch { return d; } }, set(k, v) { try { localStorage.setItem('fluid.' + k, JSON.stringify(v)); } catch { /* private mode */ } } };
const clone = o => structuredClone(o);

let meta, scene, view, run = null, job = null, report = null, stats = [], online = false;
let mode = 'setup', tab = 'scene', selected = null, gizmo = 'move', frame = 0, playing = 0, following = false, previewCount = null, previewError = null;
const LOOK = { style: 'Spheres', by: 'speed', ramp: 'Blue', size: 1, limit: coarse ? 60000 : 250000, loop: true, rate: 1, tank: true, colliders: true, grid: true, hud: true, theme: 'auto', auto: true, lo: 0, hi: 1, detail: 'normal', predicted: false,
  method: 'cubes', smooth: 1, material: 'Water', clarity: 0.6, sunTurn: -40, sunHeight: 50, power: 0.65, ambient: 0.5, shadows: true, ao: 0.8 };
const LOOK_CHOICES = { style: ['Spheres', 'Dots', 'Surface'], ramp: ['Blue', 'Viridis', 'Inferno', 'Blue to red'], theme: ['auto', 'light', 'dark'], detail: ['low', 'normal', 'high'], method: ['cubes', 'nets', 'sdf'], material: ['Water', 'Glossy', 'Matte', 'Metal'] };
const LOOK_LIMITS = { size: [0.3, 2], limit: [5000, 1e6], rate: [0.25, 2], smooth: [0, 4], clarity: [0, 1], sunTurn: [-180, 180], sunHeight: [10, 90], power: [0, 1.5], ambient: [0, 1.2], ao: [0, 1] };
// keep only settings that this version knows, stored ones and those from project files alike
const cleanLook = raw => Object.fromEntries(Object.entries(LOOK).map(([k, d]) => {
  const v = raw?.[k], m = LOOK_LIMITS[k]; if (typeof v !== typeof d || (LOOK_CHOICES[k] && !LOOK_CHOICES[k].includes(v)) || (typeof v === 'number' && !Number.isFinite(v))) return [k, d];
  return [k, m ? Math.min(Math.max(v, m[0]), m[1]) : v];
}));
const look = cleanLook(store.get('look', {}));
const exporting = { format: 'geo', every: 1, first: 0, last: null, prefix: 'particle', detail: 'normal', source: 'simulation' };
const training = { attribute: 'position', model: 'Recmoid', epochs: 40, curve: [] };
const casting = { model: 'Recmoid', epochs: 40, history: 3, beyond: false, frames: 50, guard: true, curve: [], asked: false };
const MODEL_HELP = { Linear: 'Linear regression on each particle\'s neighbourhood. Fast and simple.', Recmoid: 'Small neural network with rectified sigmoid units. Usually the most accurate.', Laplacian: 'Kernel regression with the Laplacian kernel.' };
let download = null, warming = false, opening = false;
const LABELS = { speed: ['Speed', 'm/s'], density: ['Mass density', 'kg/m³'], pressure: ['Pressure', 'Pa'], temperature: ['Temperature', '°C'], vorticity: ['Vorticity', '1/s'], phase: ['Fluid', ''], height: ['Height', 'm'], solid: ['Solid colour', ''], error: ['Prediction error', ''] };

const labelOf = by => { const k = /^fraction(\d)$/.exec(by)?.[1]; return k ? [`Share of ${viewed().phases[k - 1]?.name || 'fluid ' + k}`, ''] : LABELS[by] || [by, '']; };

// ------------------------------------------------------------------ server

async function api(path, body, raw) {
  let r;
  try { r = await fetch('/api/' + path, body === undefined ? {} : { method: 'POST', body: body instanceof FormData || body instanceof Blob ? body : JSON.stringify(body) }); }
  catch { throw new Error('The simulation server cannot be reached. Check that it is still running'); }
  if (!r.ok) { let m; try { m = (await r.json()).error; } catch { m = `Server error ${r.status}`; } throw Object.assign(new Error(m), { status: r.status }); }
  return raw ? r : r.json();
}
const attempt = async fn => { try { return await fn(); } catch (e) { toast(e.message, true); } };

function connect() {
  const ws = new WebSocket(`${location.protocol === 'https:' ? 'wss' : 'ws'}://${location.host}/ws`);
  ws.onopen = () => { online = true; updateRun(); };
  ws.onmessage = e => receive(JSON.parse(e.data));
  ws.onclose = () => { online = false; updateRun(); setTimeout(connect, 1500); };
}

function receive(m) {
  if (m.type === 'state') {
    const old = run; run = m.run; report = m.report; job = m.job;
    if (run && run.id !== old?.id) {
      frames.clear(); stats = []; frame = 0; following = true; download = null; exporting.last = null; exporting.source = 'simulation'; training.curve = []; casting.curve = []; stop();
      if (!old && !store.get('scene')) { scene = clone(run.scene); $('name').value = scene.name; }
      setMode('results'); view.fit(run.scene.tank); applyCamera(savedCamera, run.scene.tank);
    }
    savedCamera = null;
    if (!run?.forecast) { exporting.source = 'simulation'; if (mode === 'ai') { stop(); setMode('results'); } }
    if (run?.frames && stats.length < run.frames) loadStats();
    if (run?.status === 'error') { following = false; notice(run.message, true); } else if (old?.status === 'error') notice('');
    if (old && run?.id === old.id && old.status === 'running' && run.status !== 'running' && following) { following = false; if (run.frames > 1 && run.status === 'done') { frame = 0; play(1); } }
    if (run && old?.id === run.id && run.status === 'running' && old.status !== 'running') { stop(); following = true; }
    if (run?.status === 'starting') { const id = run.id; setTimeout(() => { if (run?.id === id && run.status === 'starting') { notice('Preparing the solver. The first run after installing takes longer'); warming = true; } }, 3000); }
    render(); showFrame();
  } else if (m.type === 'frame') {
    if (!run || m.run !== run.id) return;
    run.frames = m.frames; run.stats = m.stats; run.ranges = m.ranges; run.status = 'running'; stats[m.frames - 1] = m.stats;
    if (following && mode === 'results') { frame = run.frames - 1; showFrame(); }
    if (warming) { warming = false; notice(''); }
    updateTransport(); updateRun(); updateLegend(); chartsSoon();
  } else if (m.type === 'print') {
    if (run?.id === m.run) { run.log.push(m.text); printed(); }
  } else if (m.type === 'job') {
    job = { kind: m.kind, progress: m.progress, message: m.message }; if (m.point) (m.kind === 'forecast' ? casting : training).curve.push(m.point); updateJob();
  } else if (m.type === 'job_done') {
    job = null;
    if (m.project) { if (opening) { applyProject(m.project); savedCamera = m.project.look?.camera; } opening = false; toast(m.message); }
    else if (m.download) { download = { id: m.download, name: m.name, size: m.size, rendered: !!m.render }; toast(`${m.name} is ready`); if (exporting.asked && tab !== 'data') openTab('data'); exporting.asked = false; }
    else if (m.report) { report = m.report; toast('Training finished'); }
    else if (m.forecast) { if (run?.id === m.run) { run.forecast = m.forecast; toast('Forecast ready'); if (casting.asked) watchForecast(); } casting.asked = false; }
    else if (m.message) toast(m.message, !m.ok && !m.cancelled);
    render();
  }
}
async function loadStats() { const id = run.id; try { const s = await api('stats/' + id); if (run?.id === id) { stats = s; chartsSoon(); } } catch { /* the run was replaced */ } }

// ------------------------------------------------------------------ frames

const frames = {
  map: new Map(), size: 0, budget: coarse ? 160e6 : 700e6, loading: new Map(),
  key: i => `${run.id}/${mode === 'ai' ? run.forecast.id : ''}/${i}/${look.style === 'Surface' ? ['mesh', look.detail, look.method, look.smooth].join('-') : `${colourBy()}/${look.limit}/${showPredicted() ? 1 : 0}`}`,
  clear() { this.map.clear(); this.size = 0; },
  get(i) { const k = this.key(i), v = this.map.get(k); if (v) { this.map.delete(k); this.map.set(k, v); } return v; },
  load(i) {
    const k = this.key(i), have = this.get(i); if (have) return Promise.resolve(have);
    if (!this.loading.has(k)) {
      const mesh = look.style === 'Surface', by = colourBy() === 'solid' ? attributes()[0] : colourBy(), ai = mode === 'ai' ? '&source=ai' : '';
      const url = mesh ? `mesh/${run.id}/${i}?detail=${look.detail}&method=${look.method}&smooth=${look.smooth}${ai}` : `frame/${run.id}/${i}?by=${by}&max=${look.limit}${showPredicted() ? '&predicted=1' : ''}${ai}`;
      this.loading.set(k, api(url, undefined, true).then(r => r.arrayBuffer()).then(b => {
        const v = mesh ? look.method === 'sdf' && k.includes('-sdf-') ? { field: decodeField(b) } : { mesh: decodeMesh(b) } : { cloud: decodeFrame(b) }; v.bytes = b.byteLength; this.map.set(k, v); this.size += v.bytes;
        for (const [old, q] of this.map) { if (this.size <= this.budget || old === k) break; this.map.delete(old); this.size -= q.bytes; }
        return v;
      }).finally(() => this.loading.delete(k)));
    }
    return this.loading.get(k);
  },
};
const cast = () => mode === 'ai' ? run?.forecast : null;
const length = () => cast()?.frames ?? run?.frames ?? 0;               // frames on the timeline that is showing
const attributes = () => (cast() || run)?.attributes || [];
const hasError = () => !!(mode === 'ai' ? cast()?.ranges.error : report);
const colourBy = () => look.by === 'solid' || attributes().includes(look.by) || (look.by === 'error' && hasError()) ? look.by : attributes()[0] || 'solid';
const showPredicted = () => !!(look.predicted && report && mode === 'results');
const viewed = () => mode !== 'setup' && run ? run.scene : scene;
const phases = () => viewed().phases.map(p => p.colour);
let wanted = 0;
async function showFrame() {
  if (mode === 'setup' || !run?.frames) return;
  frame = Math.min(Math.max(frame, 0), length() - 1); updateTransport();
  const token = ++wanted, i = frame;
  let v = frames.get(i);
  if (!v) {
    if (frames.loading.size > 4 && playing) return;
    const slow = setTimeout(() => { waiting = true; updateHud(); }, 350);
    try { v = await frames.load(i); } catch (e) { waiting = false; updateHud(); if (e.status !== 404 && token === wanted) toast(e.message, true); return; } finally { clearTimeout(slow); }
    if (token !== wanted && !(following && token > shown)) return;
  }
  waiting = false; shown = token; paint(v);
  if (playing) for (let k = 1; k <= 6 && frames.loading.size < 4; k++) { const n = i + k * playing; if (n >= 0 && n < length() && !frames.get(n)) frames.load(n).catch(() => {}); }
}
let shown = 0, waiting = false;
function paint(v) {
  if (v.mesh) view.setMesh(v.mesh); else if (v.field) { if (playing) view.hurry(); view.setField(v.field); } else view.setFrame(v.cloud);
  applyLook(); drawScene(); updateHud();
}
function range() { const by = colourBy(); if (by === 'phase') return [0, Math.max(phases().length - 1, 1)]; if (by.startsWith('fraction')) return [0, 1]; if (!look.auto && by !== 'error') return [look.lo, look.hi]; const r = (cast() || run)?.ranges[by] || [0, 1]; return r[1] > r[0] ? r : [r[0], r[0] + 1]; }
function applyLook() {
  const by = mode === 'setup' ? 'phase' : colourBy(), o = view.options, many = phases();
  o.mode = mode === 'setup' ? 'Spheres' : look.style; o.size = look.size; o.ramp = look.ramp; o.range = mode === 'setup' ? [0, Math.max(many.length - 1, 1)] : range();
  o.light = { turn: look.sunTurn, height: look.sunHeight, power: look.power, ambient: look.ambient, shadows: look.shadows, ao: look.ao, material: look.material, clarity: look.clarity };
  o.solid = by === 'solid' ? many[0] : null; o.palette = by === 'phase' || look.style === 'Surface' ? many : null; view.dirty(); updateLegend();
}

// playback runs on its own clock, so slow loading drops frames instead of slowing time
let clock = 0, carry = 0;
function play(direction = 1) {
  if (!run || run.frames < 2) return; following = false; playing = direction; carry = 0; clock = performance.now(); if (mode === 'setup') setMode('results');
  if (direction > 0 && frame >= length() - 1) frame = 0; if (direction < 0 && frame <= 0) frame = length() - 1;
  updateTransport(); requestAnimationFrame(tick);
}
function stop() { playing = 0; updateTransport(); }
function tick(now) {
  if (!playing) return;
  carry += Math.min(now - clock, 250) / 1000 * run.fps * look.rate; clock = now;
  if (carry >= 1 && (frames.get(frame) || carry > run.fps / 2)) {
    let n = frame + playing * Math.floor(carry); carry %= 1;
    const total = length();
    if (n >= total || n < 0) { if (!look.loop) { frame = n < 0 ? 0 : total - 1; stop(); showFrame(); return; } n = (n + total * 8) % total; }
    frame = n; showFrame();
  }
  requestAnimationFrame(tick);
}
function seek(i) { following = run?.status === 'running' && i >= run.frames - 1; stop(); frame = Math.round(i); if (mode === 'setup') setMode('results'); showFrame(); chartsSoon(); }

// ------------------------------------------------------------------- scene

let past = [], future = [], before = null, settle;
function change(fn, live, redraw) {
  before ??= clone(scene); fn(scene); clearTimeout(settle);
  if (live) settle = setTimeout(commit, 600); else commit();
  if (mode === 'setup') { drawScene(); previewSoon(); }
  if (redraw) render(); else { updateRun(); }
}
function commit() {
  clearTimeout(settle); if (before && JSON.stringify(before) !== JSON.stringify(scene)) { past.push(before); if (past.length > 100) past.shift(); future = []; store.set('scene', scene); }
  before = null; $('undo').disabled = !past.length; $('redo').disabled = !future.length;
}
function travel(from, to) { commit(); if (!from.length) return; to.push(clone(scene)); scene = from.pop(); store.set('scene', scene); sceneReplaced(); }
function sceneReplaced() { fixSelection(); $('name').value = scene.name; $('undo').disabled = !past.length; $('redo').disabled = !future.length; previewSoon(); render(); drawScene(); }
function replaceScene(next) { commit(); past.push(clone(scene)); future = []; scene = next; store.set('scene', scene); selected = null; setMode('setup'); sceneReplaced(); view.fit(scene.tank); }
function fixSelection() { if (selected?.kind === 'body' && !scene.bodies[selected.index] || selected?.kind === 'collider' && !scene.colliders[selected.index]) selected = null; }
const object = () => selected && (selected.kind === 'tank' ? scene.tank : selected.kind === 'body' ? scene.bodies[selected.index] : scene.colliders[selected.index]);


let previewTimer, previewToken = 0;
function previewSoon() { clearTimeout(previewTimer); previewTimer = setTimeout(preview, 220); }
async function preview() {
  if (mode !== 'setup') return; const token = ++previewToken;
  if (!scene.bodies.length) { previewCount = 0; view.setFrame(null); notice('Add a fluid body to begin'); updateHud(); return; }
  try {
    const r = await api(`preview?max=${coarse ? 40000 : 120000}`, scene, true), b = await r.arrayBuffer(); if (token !== previewToken || mode !== 'setup') return;
    previewCount = +r.headers.get('X-Particles'); previewError = null; view.setFrame(decodeFrame(b)); notice('');
  } catch (e) { if (token !== previewToken) return; previewCount = null; view.setFrame(null); notice(e.message, true); }
  applyLook(); updateHud();
}
function setMode(m) {
  mode = m; modeSwitch();
  notice(m !== 'setup' && run?.status === 'error' ? run.message : '', true);
  if (m === 'setup') { view.setMesh(null); preview(); } else { showFrame(); }
  drawScene(); applyLook(); updateHud(); drawGizmo();
}
function modeSwitch() {
  segmented($('mode'), [['setup', 'Setup'], ['results', 'Simulation', !run?.frames], ['ai', 'AI forecast', !run?.frames]], mode, v => {
    if (v === 'ai' && !run.forecast) { openTab('predict'); return; }
    if (v === 'setup') stop(); setMode(v); render();
  });
}
function watchForecast() { stop(); setMode('ai'); frame = Math.max(run.forecast.start - 5, 0); play(1); }
function drawScene() {
  const s = viewed(), setup = mode === 'setup';
  view.setScene({ tank: s.tank, colliders: s.colliders, bodies: setup ? s.bodies.map(b => ({ ...b, colour: s.phases[b.phase]?.colour || '#338ced' })) : [], selected: setup ? selected : null,
    time: setup ? 0 : stats[frame]?.time ?? frame / (run?.fps || 50), hideTank: !look.tank, hideColliders: !look.colliders, hideGrid: !look.grid });
}

// ------------------------------------------------------------------- gizmo

const AXES = ['#eb6263', '#0aac23', '#338ced'], SVG = 'http://www.w3.org/2000/svg';
function drawGizmo() {
  const el = $('gizmo'), o = mode === 'setup' && object(); if (!o) { el.replaceChildren(); return; }
  if (drag) { place(); return; }
  el.replaceChildren(...AXES.map((c, i) => {
    const g = document.createElementNS(SVG, 'g'), line = document.createElementNS(SVG, 'line'), touch = document.createElementNS(SVG, 'circle'), knob = document.createElementNS(SVG, gizmo === 'move' ? 'circle' : 'rect'), text = document.createElementNS(SVG, 'text');
    line.setAttribute('stroke', c); line.setAttribute('stroke-width', 3); touch.setAttribute('r', 22); touch.setAttribute('fill', 'transparent'); knob.setAttribute('fill', c); text.textContent = 'XYZ'[i];
    if (gizmo === 'move') knob.setAttribute('r', 10); else { knob.setAttribute('width', 19); knob.setAttribute('height', 19); knob.setAttribute('rx', 4); }
    g.append(line, touch, knob, text); g.addEventListener('pointerdown', e => grab(e, i, g)); return g;
  })); place();
}
let drag = null;
function anchor(i) {
  const o = object(), s = effective(o.type || o.shape, o.size), reach = Math.max(view.camera.distance * 0.1, 0.02), dir = [0, 0, 0]; dir[i] = 1;
  return { from: o.position, to: o.position.map((v, a) => v + dir[a] * (s[a] / 2 + reach)), dir };
}
function place() {
  [...$('gizmo').children].forEach((g, i) => {
    const { from, to } = anchor(i), a = view.project(from), b = view.project(to), [line, touch, knob, text] = g.children;
    line.setAttribute('x1', a[0]); line.setAttribute('y1', a[1]); line.setAttribute('x2', b[0]); line.setAttribute('y2', b[1]);
    for (const c of [touch, knob]) { if (c.tagName === 'rect') { c.setAttribute('x', b[0] - 9.5); c.setAttribute('y', b[1] - 9.5); } else { c.setAttribute('cx', b[0]); c.setAttribute('cy', b[1]); } }
    text.setAttribute('x', b[0]); text.setAttribute('y', b[1]);
  });
}
function grab(e, i, g) {
  e.preventDefault(); e.stopPropagation(); g.setPointerCapture(e.pointerId); const o = object(), { to, dir } = anchor(i), a = view.project(to), b = view.project(to.map((v, k) => v + dir[k] * 0.1)), d = [(b[0] - a[0]) * 10, (b[1] - a[1]) * 10], l2 = d[0] ** 2 + d[1] ** 2;
  if (l2 < 100) { toast('This axis points at you. Turn the view first'); return; }
  drag = { x: e.clientX, y: e.clientY }; const start = clone(o), kind = o.type || o.shape, snap = v => Math.round(v * 100) / 100;
  const moved = q => {
    const t = ((q.clientX - drag.x) * d[0] + (q.clientY - drag.y) * d[1]) / l2;
    change(() => { if (gizmo === 'move') o.position[i] = Math.min(Math.max(snap(start.position[i] + t), -10), 10); else { const k = kind === 'Sphere' ? 0 : (kind === 'Cylinder' || kind === 'Capsule') && i === 2 ? 0 : i; o.size[k] = Math.min(Math.max(snap(start.size[k] + 2 * t), selected.kind === 'tank' ? 0.1 : 0.02), 20); } }, true); place();
  };
  const done = () => { g.removeEventListener('pointermove', moved); drag = null; commit(); render(); drawGizmo(); };
  g.addEventListener('pointermove', moved); g.addEventListener('pointerup', done, { once: true }); g.addEventListener('pointercancel', done, { once: true });
}

// ------------------------------------------------------------------ status

function toast(text, bad) { const t = h('div', { class: 'toast' + (bad ? ' bad' : '') }, text); $('toasts').append(t); while ($('toasts').children.length > 3) $('toasts').firstChild.remove(); setTimeout(() => t.remove(), bad ? 7000 : 3500); }
function notice(text, bad) { const n = $('notice'); n.hidden = !text; n.textContent = text || ''; n.className = 'notice' + (bad ? ' bad' : ''); }
const busy = () => run && (run.status === 'running' || run.status === 'starting');
function updateRun() {
  const b = $('run'); b.disabled = !online; b.textContent = !online ? 'Offline' : busy() ? 'Stop' : 'Run'; b.classList.toggle('stop', !!busy() && online);
  b.title = online ? busy() ? 'Stop the simulation' : 'Run this scene (Ctrl+Enter)' : 'Waiting for the server';
}
function updateHud() {
  const el = $('hud'); el.hidden = !look.hud; const rows = [];
  if (mode === 'setup') { if (previewCount != null) rows.push(['Particles', previewCount.toLocaleString('en')]); }
  else if (run) {
    const s = stats[frame]; rows.push(['Particles', run.count.toLocaleString('en')]);
    if (look.style !== 'Surface' && look.limit < run.count) rows.push(['Shown', look.limit.toLocaleString('en')]);
    rows.push(['Time', `${(s?.time ?? frame / run.fps).toFixed(2)} s`]);
    if (cast()) { rows.push(['Moved by', frame > cast().start ? 'AI' : 'Solver']); const e = cast().report.rows[frame - cast().start - 1]; if (e) rows.push(['Off by', `${(e.error / run.spacing).toFixed(2)} widths`]); }
    if (waiting) rows.push(['Status', look.style === 'Surface' ? 'Building surface' : 'Loading']);
    if (run.status === 'starting') rows.push(['Status', 'Preparing']);
    if (run.status === 'running' && run.stats?.seconds) { rows.push(['Per frame', `${run.stats.seconds.toFixed(2)} s`]); const left = run.stats.seconds * (run.target - run.frames); rows.push(['Left', left > 90 ? `${Math.round(left / 60)} min` : `${Math.ceil(left)} s`]); }
  }
  el.replaceChildren(...rows.flatMap(([a, b]) => [h('dt', {}, a), h('dd', {}, b)])); el.hidden ||= !rows.length;
}
function updateLegend() {
  const el = $('legend'), by = colourBy(); if (mode === 'setup' || !run?.frames || by === 'solid' || look.style === 'Surface') { el.hidden = true; return; }
  el.hidden = false; const [name, label] = labelOf(by), unit = by !== 'error' ? label : mode === 'ai' || report?.attribute === 'position' ? 'm' : report.attribute === 'velocity' ? 'm/s' : LABELS[report.attribute][1];
  if (by === 'phase') { el.replaceChildren(...run.scene.phases.map(p => h('div', { class: 'key' }, h('span', { class: 'dot', style: `background:${p.colour}` }), p.name))); return; }
  const [a, b] = range(); el.replaceChildren(h('div', {}, name, unit && ` (${unit})`), h('div', { class: 'ramp', style: `background:linear-gradient(90deg, ${stopsOf(look.ramp, view.dark).join()})` }), h('div', { class: 'ends' }, h('span', {}, compact(a)), h('span', {}, compact((a + b) / 2)), h('span', {}, compact(b))));
}
function updateTransport() {
  const n = length(), total = cast() || !busy() ? n : Math.max(run.target, n), s = $('seek');
  s.parentElement.classList.toggle('marked', !!cast()); if (cast()) s.parentElement.style.setProperty('--mark', cast().start / Math.max(total - 1, 1)); s.max = Math.max(total - 1, 0); s.value = frame; $('loaded').style.width = total ? 100 * n / total + '%' : '0';
  s.style.setProperty('--fill', total > 1 ? 100 * frame / (total - 1) + '%' : '0%'); if (document.activeElement !== $('frame')) $('frame').value = frame; $('total').textContent = `/ ${Math.max(total - 1, 0)}`;
  $('play').replaceChildren(icon(playing > 0 ? 'pause' : 'play')); $('play').setAttribute('aria-label', playing > 0 ? 'Pause' : 'Play'); $('back').setAttribute('aria-pressed', String(playing < 0));
  for (const k of ['play', 'back', 'prev', 'next', 'first', 'seek', 'frame']) $(k).disabled = n < 2; updateHud();
}
function updateJob() { const b = document.querySelector('[data-job]'); if (!b || b.dataset.job !== job?.kind) { if (tab === ({ training: 'predict', forecast: 'predict' }[job?.kind] || 'data')) render(); return; } b.querySelector('i').style.width = job.progress * 100 + '%'; b.querySelector('p').textContent = `${job.message} · ${Math.round(job.progress * 100)}%`; const chart = job.kind === 'training' ? lossChart : castChart, curve = (job.kind === 'training' ? training : casting).curve; if (chart) chart.update(curve.map(c => c.epoch), [curve.map(c => c.train), curve.map(c => c.check)]); else if (curve.length) render(); }
const jobBox = kind => job?.kind === kind && h('div', { 'data-job': kind }, h('div', { class: 'progress' }, h('i', { style: `width:${job.progress * 100}%` })), h('p', { class: 'note' }, `${job.message} · ${Math.round(job.progress * 100)}%`), h('button', { class: 'plain wide', onclick: () => attempt(() => api('cancel', {})) }, 'Cancel'));

// ------------------------------------------------------------------- pages

const block = (title, ...c) => h('section', { class: 'block' }, title && h('h2', {}, ...[title].flat()), ...c);
const set = (key, redraw) => (v, live) => change(s => { s[key] = v; }, live, redraw && !live);
const small = (name, label, fn, off) => h('button', { class: 'icon', type: 'button', 'aria-label': label, title: label, onclick: fn, disabled: off }, icon(name));
const paramControl = p => slider({ ...p, value: scene.params[p.key], set: (v, live) => change(s => { s.params[p.key] = v; }, live) });
const visible = p => (!p.solvers || p.solvers.includes(scene.solver)) && (!p.needs || (p.needs[0] === '!' ? !scene[p.needs.slice(1)] : scene[p.needs]));
const group = g => meta.params.filter(p => p.group === g && visible(p)).map(paramControl);

function shapeFields(o, kind) {
  const shape = o.type || o.shape, put = (key, i) => v => change(() => { o[key][i] = v; });
  const round = shape === 'Cylinder' || shape === 'Capsule', lo = kind === 'tank' ? 0.1 : 0.02;
  return [
    select({ label: 'Shape', value: shape, options: kind === 'tank' ? meta.tanks : meta.shapes, set: v => change(() => { o[o.type ? 'type' : 'shape'] = v; }, false, true) }),
    vector({ label: 'Position', value: o.position, min: -10, max: 10, set: (i, v) => put('position', i)(v) }),
    shape === 'Sphere' || round ? h('div', {}, slider({ label: 'Radius', value: o.size[0] / 2, min: lo / 2, max: 5, step: 0.01, unit: 'm', set: (v, live) => change(() => { o.size[0] = o.size[2] = v * 2; if (shape === 'Sphere') o.size[1] = v * 2; }, live) }),
      round && slider({ label: 'Height', value: o.size[1], min: lo, max: 10, step: 0.01, unit: 'm', set: (v, live) => change(() => { o.size[1] = v; }, live) }))
      : vector({ label: 'Size', value: o.size, min: lo, max: 20, set: (i, v) => put('size', i)(v) }),
  ];
}
function item(kind, index, o, title, colour, fields) {
  const on = selected?.kind === kind && selected.index === index, list = kind === 'body' ? 'bodies' : 'colliders';
  return h('div', { class: 'item' + (on ? ' open' : '') }, h('header', {},
    h('button', { class: 'title', type: 'button', 'aria-expanded': String(on), onclick: () => { selected = on ? null : { kind, index }; if (!on) setMode('setup'); drawScene(); drawGizmo(); render(); } }, colour && h('span', { class: 'dot', style: `background:${colour}` }), title),
    kind !== 'tank' && small('copy', `Duplicate ${title}`, () => change(s => { const c = clone(o); c.position[0] = +(c.position[0] + 0.1).toFixed(2); s[list].push(c); selected = { kind, index: s[list].length - 1 }; }, false, true), scene[list].length >= meta.max_bodies),
    kind !== 'tank' && small('bin', `Delete ${title}`, () => { change(s => { s[list].splice(index, 1); selected = null; }, false, true); drawGizmo(); })), on && h('div', { class: 'content' }, fields()));
}

function renderBlock(n, card) {
  const o = picturing, last = Math.min(o.last ?? n - 1, n - 1), list = []; for (let i = o.first; i <= last; i += o.every) list.push(i);
  const put = (k, again) => v => { o[k] = v; if (again) render(); }, still = o.format === 'image', [w, hh] = pixels(o, view), seconds = list.length * o.every / (run?.fps || 50);
  return block('Render', h('p', { class: 'note' }, 'Draws the current view at full quality, frame by frame. Camera, colours and lighting are those you see.'),
    select({ label: 'Output', value: o.format, options: [['image', 'Image of this frame'], ...Object.entries(meta.renders)], set: put('format', true) }),
    select({ label: 'Size', value: o.size, options: Object.entries(SIZES), set: put('size', true) }),
    o.size === 'custom' && h('div', { class: 'row' }, h('span', {}, 'Pixels'), h('div', { class: 'num' }, numberInput({ value: o.width, min: 16, max: meta.max_side, step: 2, label: 'Width', set: put('width', true) }), h('span', {}, '×'), numberInput({ value: o.height, min: 16, max: meta.max_side, step: 2, label: 'Height', set: put('height', true) }))),
    select({ label: 'Background', value: o.backdrop, options: Object.entries(BACKDROPS).filter(([k]) => k !== 'clear' || o.format !== 'mp4'), set: put('backdrop', true) }),
    o.backdrop === 'clear' && look.style === 'Surface' && look.method === 'sdf' && h('p', { class: 'note' }, 'Clear water still shows the floor through it. Use marching cubes for a clean cut-out.'),
    toggle({ label: 'Smooth edges', value: o.smooth, set: put('smooth') }),
    !still && [h('div', { class: 'row' }, h('span', {}, 'Frames'), h('div', { class: 'num' }, numberInput({ value: o.first, min: 0, max: Math.max(n - 1, 0), step: 1, label: 'First frame to render', set: v => put('first', true)(Math.round(v)) }), h('span', {}, 'to'), numberInput({ value: Math.max(last, 0), min: 0, max: Math.max(n - 1, 0), step: 1, label: 'Last frame to render', set: v => put('last', true)(Math.round(v)) }))),
      h('div', { class: 'row' }, h('span', {}, 'Every n-th frame'), h('div', { class: 'num' }, numberInput({ value: o.every, min: 1, max: 100, step: 1, label: 'Render every n-th frame', set: v => put('every', true)(Math.round(v)) }))),
      slider({ label: 'Turn camera', value: o.turn, min: -720, max: 720, step: 5, unit: '°', help: 'How far the camera travels around the tank from the first to the last frame.', set: put('turn') })],
    o.format === 'mp4' && !meta.video && h('p', { class: 'note' }, 'Video needs ffmpeg on the computer that runs the app: pip install imageio-ffmpeg'),
    h('div', { class: 'actions' }, h('button', { class: 'primary', id: 'renderButton', disabled: !n || shooting || (!still && (!list.length || !!job || busy() || (o.format === 'mp4' && !meta.video))), onclick: () => still ? renderImage() : renderFrames(list) }, shooting ? 'Rendering' : still ? `Render ${w} × ${hh}` : `Render ${list.length} frame${list.length === 1 ? '' : 's'}`)),
    !still && !!n && h('p', { class: 'note', style: 'margin-top:8px' }, `${w} × ${hh}, ${+seconds.toFixed(1)} s at normal speed. Keep this page open until it is done.`),
    jobBox('render'), download?.rendered && card);
}
let scriptProblem = null, checkTimer, checkToken = 0;
function checkScript() { clearTimeout(checkTimer); checkTimer = setTimeout(async () => { const t = ++checkToken; try { const r = await api('script', { script: scene.script }); if (t === checkToken) { scriptProblem = r.problem; showProblem(); } } catch { /* shown when it runs */ } }, 400); }
function showProblem() { const e = $('scriptProblem'); if (e) { e.hidden = !scriptProblem; e.textContent = scriptProblem || ''; } }
function printed() { const e = $('printed'); if (!e) { if (tab === 'script') render(); return; } e.textContent = run.log.join('\n'); e.scrollTop = e.scrollHeight; }
function editor() {
  const e = h('textarea', { id: 'script', class: 'code', spellcheck: false, autocapitalize: 'off', autocomplete: 'off', wrap: 'off', maxLength: meta.max_script, 'aria-label': 'Python script', placeholder: 'def step(sim, dt):\n    sim.v[:, 0] += 2 * dt' }); e.value = scene.script;
  e.setAttribute('autocorrect', 'off');
  e.addEventListener('input', () => { const first = !scene.script.trim(); change(s => { s.script = e.value; if (first && e.value.trim()) s.script_on = true; }, true); const t = $('pages').querySelector('.switch'); if (t) t.checked = scene.script_on; checkScript(); });
  e.addEventListener('change', commit);
  e.addEventListener('keydown', q => {
    if (q.key === 'Escape') { e.blur(); return; } if (q.ctrlKey || q.metaKey || q.altKey) return;
    const at = e.selectionStart, line = e.value.slice(0, at).split('\n').at(-1);
    if (q.key === 'Tab' && !q.shiftKey) { q.preventDefault(); e.setRangeText('    ', at, e.selectionEnd, 'end'); } else if (q.key === 'Enter') { q.preventDefault(); e.setRangeText('\n' + line.match(/^ */)[0] + (/:\s*(#.*)?$/.test(line) ? '    ' : ''), at, e.selectionEnd, 'end'); } else return;
    e.dispatchEvent(new Event('input'));
  }); return e;
}
const pages = {
  script() {
    checkScript();
    return [
      block('Script', h('p', { class: 'note' }, 'Steer the simulation with Python. The script runs on the computer that runs the app, when you press Run.'),
        !meta.scripts && h('p', { class: 'note' }, 'This device may edit scripts but not run them. Allow it by starting the app with --lan --scripts.'),
        select({ label: 'Start from', value: '', options: [['', 'Choose an example'], ...meta.examples.map(e => [e.name, e.name])], set: v => { const e = meta.examples.find(q => q.name === v); if (e) change(s => { s.script = e.code; s.script_on = true; }, false, true); } }),
        toggle({ label: 'Use script', value: scene.script_on, set: v => change(s => { s.script_on = v && !!s.script.trim(); }, false, true) }), editor(),
        h('p', { class: 'problem', id: 'scriptProblem', role: 'status', hidden: !scriptProblem }, scriptProblem || ''),
        h('div', { class: 'actions' }, h('button', { class: 'plain', onclick: () => choose('.py,.txt', false, ([f]) => attempt(async () => { const code = await f.text(); if (code.length > meta.max_script) throw new Error('That script is too long'); change(s => { s.script = code; s.script_on = false; }, false, true); toast('Script loaded and switched off. Read it, then switch it on'); })) }, 'Open script'),
          h('button', { class: 'plain', disabled: !scene.script.trim(), onclick: () => saveBlob(new Blob([scene.script], { type: 'text/x-python' }), (scene.name.replace(/[^\w -]+/g, '').trim() || 'scene') + '.py') }, 'Save script'))),
      !!run?.log?.length && block('Printed', h('pre', { class: 'code', id: 'printed', tabindex: '0' }, run.log.join('\n'))),
      block('What a script can use', h('dl', { class: 'terms' }, [['start(sim)', 'Called once before the first frame'], ['step(sim, dt)', 'Called before every solver step of dt seconds'], ['frame(sim)', 'Called after every frame'], ['sim.x, sim.v', 'Positions and velocities, one row per particle'], ['sim.T', 'Temperatures. Needs heat switched on to spread'], ['sim.ids', 'Particle numbers. Rows change order, these do not'], ['sim.mix', 'Share of each fluid, one column per fluid. Can be set when fluids mix'], ['sim.density, sim.pressure, sim.fluid', 'Read only'], ['sim.params', 'Solver settings, such as sim.params["gravity"]'], ['sim.time, sim.frame, sim.count, sim.spacing, sim.tank', 'Read only'], ['sim.data', 'A dict to remember things between calls'], ['np, math, print', 'Ready to use. Other modules can be imported']].flatMap(([a, b]) => [h('dt', {}, a), h('dd', {}, b)]))),
    ];
  },
  scene() {
    return [
      block('Presets', h('div', { class: 'presets' }, meta.presets.map(p => h('button', { class: 'preset', type: 'button', onclick: () => { replaceScene({ ...clone(p.scene), script: scene.script, script_on: scene.script_on }); if (p.scene.phases.length > 1) look.by = 'phase'; else if (look.by === 'phase' || look.by.startsWith('fraction')) look.by = 'speed'; store.set('look', look); applyLook(); render(); toast(`${p.name} loaded. Undo brings your scene back`); } }, h('b', {}, p.name), h('span', {}, p.blurb))))),
      block('Resolution',
        slider({ label: 'Particles', value: scene.particles, min: 100, max: meta.max_particles, step: 100, log: true, help: 'The fluid keeps its size. More particles are smaller, so detail and run time both grow.', set: (v, live) => { set('particles')(v, live); updateSize(); } }),
        slider({ label: 'Frames', value: scene.frames, min: 1, max: meta.max_frames, step: 1, log: true, set: (v, live) => { set('frames')(v, live); updateSize(); } }),
        slider({ label: 'Frame rate', value: scene.fps, min: 10, max: 120, step: 1, unit: 'fps', set: (v, live) => { set('fps')(v, live); updateSize(); } }),
        h('p', { class: 'note', id: 'size' }),
        select({ label: 'Particle distribution', value: scene.distribution, options: meta.distributions, set: set('distribution') })),
      block(['Fluid bodies', small('plus', 'Add fluid body', () => { change(s => { s.bodies.push({ shape: 'Sphere', position: [s.tank.position[0], s.tank.position[1], s.tank.position[2]], size: [0.3, 0.3, 0.3], velocity: [0, 0, 0], phase: 0, temperature: 20 }); selected = { kind: 'body', index: s.bodies.length - 1 }; }, false, true); setMode('setup'); }, scene.bodies.length >= meta.max_bodies)],
        !scene.bodies.length && h('p', { class: 'note' }, 'No fluid yet. Add a body with the plus button.'),
        scene.bodies.map((b, i) => item('body', i, b, `${b.shape} ${i + 1}`, scene.phases[b.phase]?.colour, () => [
          ...shapeFields(b, 'body'), scene.phases.length > 1 && select({ label: 'Fluid', value: b.phase, options: scene.phases.map((p, k) => [k, p.name]), set: v => change(() => { b.phase = +v; }, false, true) }),
          vector({ label: 'Velocity', value: b.velocity, min: -10, max: 10, step: 0.1, set: (k, v) => change(() => { b.velocity[k] = v; }) }),
          scene.thermal && slider({ label: 'Temperature', value: b.temperature, min: 0, max: 100, step: 1, unit: '°C', set: (v, live) => change(() => { b.temperature = v; }, live) })]))),
      block('Tank', item('tank', 0, scene.tank, scene.tank.type, null, () => shapeFields(scene.tank, 'tank'))),
      block(['Colliders', small('plus', 'Add collider', () => { change(s => { s.colliders.push({ shape: 'Box', position: [s.tank.position[0], +(s.tank.position[1] - s.tank.size[1] / 2 + 0.15).toFixed(2), s.tank.position[2]], size: [0.3, 0.3, 0.3], rotation: [0, 0, 0], sway: [0, 0, 0], frequency: 0.5 }); selected = { kind: 'collider', index: s.colliders.length - 1 }; }, false, true); setMode('setup'); }, scene.colliders.length >= meta.max_bodies)],
        !scene.colliders.length && h('p', { class: 'note' }, 'Solid obstacles. They can also swing to push the fluid.'),
        scene.colliders.map((c, i) => item('collider', i, c, `${c.shape} ${i + 1}`, null, () => [...shapeFields(c, 'collider'),
          vector({ label: 'Rotation', value: c.rotation, min: -180, max: 180, step: 1, set: (k, v) => change(() => { c.rotation[k] = v; }) }), vector({ label: 'Sway (m)', value: c.sway, min: -2, max: 2, set: (k, v) => change(() => { c.sway[k] = v; }) }),
          slider({ label: 'Sway frequency', value: c.frequency, min: 0, max: 3, step: 0.05, unit: 'Hz', set: (v, live) => change(() => { c.frequency = v; }, live) })]))),
    ];
  },
  physics() {
    const explicit = meta.explicit.includes(scene.solver);
    return [
      block('Solver', select({ label: 'Method', value: scene.solver, options: Object.keys(meta.solvers), set: v => change(s => { s.solver = v; if (v === 'MultiSPH') s.mixing = true; }, false, true) }), h('p', { class: 'note' }, meta.solvers[scene.solver]), group('Solver')),
      block(['Fluids', small('plus', 'Add fluid', () => change(s => { const i = s.phases.length; s.phases.push({ name: `Fluid ${i + 1}`, density: 1000, viscosity: 0.5, colour: meta.phase_colours[i] }); }, false, true), scene.phases.length >= meta.max_phases)],
        scene.phases.length > 1 && (scene.solver === 'FSISPH' ? h('p', { class: 'note' }, 'FSISPH keeps fluids apart. Choose another solver to let them mix.')
          : scene.solver === 'MultiSPH' ? h('p', { class: 'note' }, 'MultiSPH lets fluids mix.') : toggle({ label: 'Fluids mix', value: scene.mixing, set: set('mixing', true), help: 'Every particle then holds a share of each fluid, such as ink in water. Off keeps them apart, such as oil and water.' })),
        scene.phases.length > 1 && scene.mixing && scene.solver !== 'FSISPH' && group('Mixing'),
        scene.phases.map((p, i) => h('div', { class: 'item' }, h('div', { class: 'content', style: 'padding-top:8px' },
          h('div', { class: 'row' }, h('input', { value: p.name, maxLength: 40, 'aria-label': 'Fluid name', onchange: e => change(() => { p.name = e.target.value || `Fluid ${i + 1}`; }) }), h('div', { class: 'num' }, h('input', { type: 'color', value: p.colour, 'aria-label': `Colour of ${p.name}`, onchange: e => { change(() => { p.colour = e.target.value; }); applyLook(); } }),
            scene.phases.length > 1 && small('bin', `Delete ${p.name}`, () => change(s => { s.phases.splice(i, 1); for (const b of s.bodies) if (b.phase >= i) b.phase = Math.max(b.phase - 1, 0); }, false, true)))),
          slider({ label: 'Mass density', value: p.density, min: 50, max: 10000, step: 10, log: true, unit: 'kg/m³', set: (v, live) => change(() => { p.density = v; }, live) }),
          slider({ label: 'Viscosity', value: p.viscosity, min: 0, max: 500, step: 0.1, unit: 'Pa·s', help: 'Honey is around 10. Values under 1 behave like water at these particle sizes.', set: (v, live) => change(() => { p.viscosity = v; }, live) }))))),
      block('Forces', group('Forces')),
      block('Time', toggle({ label: 'Adaptive time step', value: scene.adaptive, set: set('adaptive', true), help: 'Picks the largest step that keeps the motion stable.' }), group('Time'),
        explicit && select({ label: 'Time integrator', value: scene.integrator, options: meta.integrators, set: set('integrator') })),
      block('Heat', toggle({ label: 'Thermal diffusion', value: scene.thermal, set: set('thermal', true), help: 'Heat flows between particles and drives convection.' }), group('Heat')),
      block('Neighbourhood', select({ label: 'Neighbour search', value: scene.search, options: meta.searches.map(s => [s, s === 'Neighbour' ? 'Brute force' : s]), set: set('search', true), help: scene.search === 'Neighbour' ? `Checks every pair. Limited to ${meta.max_brute.toLocaleString('en')} particles.` : null }),
        select({ label: 'Smoothing kernel', value: scene.kernel, options: explicit ? meta.kernels : meta.kernels.filter(k => !k.startsWith('Poly6') || scene.kernel === k), set: set('kernel') }), toggle({ label: 'Kernel gradient correction', value: scene.kgc, set: set('kgc'), help: 'More accurate vorticity near the surface.' })),
      h('button', { class: 'plain wide', style: 'margin-top:20px', onclick: () => { change(s => { const d = clone(meta.default); for (const k of ['solver', 'params', 'kernel', 'kgc', 'adaptive', 'thermal', 'search', 'integrator', 'mixing']) s[k] = d[k]; }, false, true); toast('Physics reset to defaults'); } }, 'Reset physics to defaults'),
    ];
  },
  look() {
    const save = (k, redraw, reload) => v => { look[k] = v; store.set('look', look); if (reload) { showFrame(); } applyLook(); drawScene(); updateHud(); if (redraw) render(); };
    const by = ['solid', ...(attributes().length ? attributes() : ['speed', 'density', 'pressure', 'temperature', 'vorticity', 'phase', 'height']), ...(hasError() ? ['error'] : [])];
    return [
      block('Style', segmented(h('div', { class: 'segmented', role: 'radiogroup', 'aria-label': 'Style' }), ['Spheres', 'Dots', 'Surface'], look.style, save('style', true, true)),
        look.style === 'Surface' ? [select({ label: 'Method', value: look.method, options: [...Object.entries(meta.methods), ['sdf', 'Distance field']], set: save('method', true, true), help: { cubes: 'Classic triangle mesh of the fluid surface.', nets: 'Triangle mesh with more even triangles.', sdf: 'Ray marches a signed distance field. The only method with see-through water. Heavier on phones.' }[look.method] }),
          slider({ label: 'Smoothing', value: look.smooth, min: 0, max: 4, step: 1, set: (v, live) => { if (!live) save('smooth', false, true)(v); } }), select({ label: 'Detail', value: look.detail, options: [['low', 'Low'], ['normal', 'Normal'], ['high', 'High']], set: save('detail', false, true) })]
          : slider({ label: 'Particle size', value: look.size, min: 0.3, max: 2, step: 0.05, unit: '×', set: save('size') })),
      look.style !== 'Surface' && block('Colour', select({ label: 'Colour by', value: look.by, options: by.map(k => [k, labelOf(k)[0]]), set: save('by', true, true) }),
        !['solid', 'phase'].includes(look.by) && [select({ label: 'Colour map', value: look.ramp, options: ['Blue', 'Viridis', 'Inferno', 'Blue to red'], set: save('ramp') }),
          look.by !== 'error' && toggle({ label: 'Automatic range', value: look.auto, set: v => { if (!v) [look.lo, look.hi] = range(); save('auto', true)(v); } }),
          !look.auto && look.by !== 'error' && !look.by.startsWith('fraction') && h('div', { class: 'row' }, h('span', {}, `Range (${labelOf(look.by)[1] || '–'})`), h('div', { class: 'num' }, numberInput({ value: look.lo, min: -1e9, max: 1e9, label: 'Range minimum', set: save('lo') }), numberInput({ value: look.hi, min: -1e9, max: 1e9, label: 'Range maximum', set: save('hi') })))]),
      look.style !== 'Surface' && block('Performance', slider({ label: 'Particles drawn', value: look.limit, min: 5000, max: meta.max_particles, step: 1000, log: true, help: 'Draws a random sample when a run has more. Simulation and export always use every particle.', set: (v, live) => { if (!live) save('limit', false, true)(v); } })),
      look.style !== 'Dots' && block('Light and material',
        select({ label: 'Material', value: look.material, options: LOOK_CHOICES.material, set: save('material', true) }),
        look.style === 'Surface' && look.method === 'sdf' && look.material === 'Water' && slider({ label: 'Clarity', value: look.clarity, min: 0, max: 1, step: 0.05, set: save('clarity') }),
        slider({ label: 'Light direction', value: look.sunTurn, min: -180, max: 180, step: 1, unit: '°', set: save('sunTurn') }), slider({ label: 'Light height', value: look.sunHeight, min: 10, max: 90, step: 1, unit: '°', set: save('sunHeight') }),
        slider({ label: 'Light strength', value: look.power, min: 0, max: 1.5, step: 0.05, set: save('power') }), slider({ label: 'Ambient light', value: look.ambient, min: 0, max: 1.2, step: 0.05, set: save('ambient') }),
        toggle({ label: 'Shadows', value: look.shadows, set: save('shadows') }), look.style === 'Surface' && slider({ label: 'Contact shading', value: look.ao, min: 0, max: 1, step: 0.05, help: 'Darkens creases and corners that little light reaches.', set: save('ao') }),
        h('button', { class: 'plain wide', style: 'margin-top:8px', onclick: () => { for (const k of ['material', 'clarity', 'sunTurn', 'sunHeight', 'power', 'ambient', 'shadows', 'ao']) look[k] = LOOK[k]; save('ao', true)(LOOK.ao); } }, 'Reset lighting')),
      block('Show', toggle({ label: 'Tank', value: look.tank, set: save('tank') }), toggle({ label: 'Colliders', value: look.colliders, set: save('colliders') }), toggle({ label: 'Floor grid', value: look.grid, set: save('grid') }), toggle({ label: 'Statistics', value: look.hud, set: save('hud') })),
      block('Appearance', segmented(h('div', { class: 'segmented', role: 'radiogroup', 'aria-label': 'Theme' }), [['auto', 'Automatic'], ['light', 'Light'], ['dark', 'Dark']], look.theme, v => { save('theme')(v); theme(); render(); })),
    ];
  },
  analyse() {
    const rows = stats.length > 1;
    charts = rows ? buildCharts() : [];
    return [
      block('Diagnostics', rows ? [h('p', { class: 'note' }, 'Select a point to jump to that frame.'), ...charts.map(c => c.el), tableView()] : h('p', { class: 'note' }, 'Run a scene to see energy, compression and speed over time.')),
    ];
  },
  predict() {
    const can = run?.frames >= 10 && run.velocity && !busy();
    const pct = v => `${v >= 0 ? '' : '−'}${Math.abs(v * 100).toFixed(1)}%`;
    const curve = report?.curve || training.curve; lossChart = curve.length ? lossOf(curve) : null;
    return [
      ...forecastBlocks(),
      block('One-frame test', h('p', { class: 'note' }, 'A narrower test of the models. Each held-out frame is predicted from the true frame before it, so errors never build up.'),
        select({ label: 'Attribute to predict', value: training.attribute, options: meta.predict.map(a => [a, a === 'position' ? 'Position' : LABELS[a]?.[0] || 'Velocity']), set: v => { training.attribute = v; } }),
        select({ label: 'Model', value: training.model, options: meta.models, set: v => { training.model = v; render(); }, help: MODEL_HELP[training.model] }),
        slider({ label: 'Epochs', value: training.epochs, min: 1, max: 300, step: 1, set: v => { training.epochs = v; } }),
        !job && h('button', { class: 'plain wide', disabled: !can, onclick: () => attempt(async () => { training.curve = []; report = null; look.predicted = false; await api('train', { run: run.id, ...training, curve: undefined }); }) }, 'Train'),
        !can && !job && h('p', { class: 'note', style: 'margin-top:8px' }, busy() ? 'Available when the simulation has finished.' : run?.frames && !run.velocity ? 'These imported frames have no velocities to learn from.' : 'Needs a run of at least 10 frames.'), jobBox('training'), lossChart,
        report && [h('div', { class: 'tiles' }, [[`Error (RMSE, ${{ position: 'm', velocity: 'm/s' }[report.attribute] || LABELS[report.attribute][1]})`, compact(report.rmse)], [`Baseline: ${report.baseline_name}`, compact(report.baseline)], ['Error variance removed', pct(report.skill)], ['R² on unseen frames', report.r2.toFixed(3)]].map(([a, b]) => h('div', { class: 'tile' }, h('span', {}, a), h('b', {}, b)))),
          h('p', { class: 'note', style: 'margin-top:8px' }, report.skill > 0.02 ? `Better than assuming ${report.baseline_name}.` : `Not better than assuming ${report.baseline_name}. Try another model, more epochs or a longer run.`),
          report.attribute === 'position' && toggle({ label: 'Show predicted particles', value: look.predicted, set: v => { look.predicted = v; setMode('results'); if (v && frame < report.first_test) seek(report.first_test); else showFrame(); } }),
          h('button', { class: 'plain wide', onclick: () => { look.by = 'error'; if (look.style === 'Surface') look.style = 'Spheres'; setMode('results'); if (frame < report.first_test) seek(report.first_test); else showFrame(); toast(`Showing the error on frames ${report.first_test} to ${run.frames - 1}`); } }, 'Colour particles by error')]),
    ];
  },
  data() {
    const ai = exporting.source === 'ai' && run?.forecast, n = (ai || run)?.frames || 0, last = Math.min(exporting.last ?? n - 1, n - 1), f = meta.formats[exporting.format], count = Math.max(0, Math.floor((last - exporting.first) / exporting.every) + 1);
    const card = download && h('a', { class: 'download', href: `/api/download/${download.id}`, download: download.name }, h('span', {}, h('b', {}, download.name), h('br'), `${bytes(download.size)} · Download`), icon('save')), saved = download?.name.endsWith('.aim'), rendered = download?.rendered;
    return [
      block('Project', h('p', { class: 'note' }, 'An .aim file keeps everything together: settings, all frames and the AI forecast. Open it later to carry on.'),
        h('div', { class: 'actions' }, h('button', { class: 'plain', disabled: !!job, onclick: openProject }, 'Open project'), h('button', { class: 'plain', disabled: !!job || busy(), onclick: saveProject }, 'Save project')),
        h('p', { class: 'note', style: 'margin-top:14px' }, 'Settings are the scene, physics, view, lighting, camera, AI and export options. Importing them from any .aim file keeps your current results.'),
        h('div', { class: 'actions' }, h('button', { class: 'plain', onclick: importSettings }, 'Import settings'), h('button', { class: 'plain', disabled: !!job, onclick: saveSettings }, 'Save settings')), saved && card),
      block('Export particles', run?.forecast && [segmented(h('div', { class: 'segmented', role: 'radiogroup', 'aria-label': 'What to export' }), [['simulation', 'Simulation'], ['ai', 'AI forecast']], exporting.source, v => { exporting.source = v; exporting.last = null; render(); }), ai && h('p', { class: 'note' }, `Frames 0 to ${ai.start} come from the simulation and ${ai.start + 1} to ${ai.frames - 1} from the AI.`)], h('div', { class: 'formats', role: 'radiogroup', 'aria-label': 'Format' }, Object.entries(meta.formats).map(([k, v]) => h('label', {}, h('input', { type: 'radio', name: 'format', checked: k === exporting.format, onchange: () => { exporting.format = k; render(); } }), h('span', {}, v.label), h('code', {}, '.' + v.ext), h('small', {}, v.note)))),
        h('div', { class: 'row', style: 'margin-top:8px' }, h('span', {}, 'Frames'), h('div', { class: 'num' }, numberInput({ value: exporting.first, min: 0, max: Math.max(n - 1, 0), step: 1, label: 'First frame', set: v => { exporting.first = Math.round(v); render(); } }), h('span', {}, 'to'), numberInput({ value: Math.max(last, 0), min: 0, max: Math.max(n - 1, 0), step: 1, label: 'Last frame', set: v => { exporting.last = Math.round(v); render(); } }))),
        h('div', { class: 'row' }, h('span', {}, 'Every n-th frame'), h('div', { class: 'num' }, numberInput({ value: exporting.every, min: 1, max: 1000, step: 1, label: 'Every n-th frame', set: v => { exporting.every = Math.round(v); render(); } }))),
        meta.shaped.includes(exporting.format) && select({ label: 'Surface detail', value: exporting.detail, options: [['low', 'Low'], ['normal', 'Normal'], ['high', 'High']], set: v => { exporting.detail = v; } }),
        h('div', { class: 'row' }, h('label', { htmlFor: 'prefix' }, 'File name'), h('input', { id: 'prefix', value: exporting.prefix, maxLength: 40, onchange: e => { exporting.prefix = e.target.value; } })),
        h('div', { class: 'actions' }, h('button', { class: 'primary', disabled: !count || !n || !!job, onclick: () => attempt(async () => { download = null; exporting.asked = true; await api('export', { run: run.id, ...exporting, last, method: look.method === 'nets' ? 'nets' : 'cubes', smooth: look.smooth }); }) }, n && count ? `Export ${count} frame${count === 1 ? '' : 's'} as ${f.label}` : 'Export')),
        !n && h('p', { class: 'note', style: 'margin-top:8px' }, 'Run a scene or import particles first.'), jobBox('export'),
        !saved && !rendered && card),
      renderBlock(mode === 'ai' ? length() : run?.frames || 0, card),
      block('Import particles', h('p', { class: 'note' }, 'Choose .geo, .ply, .json, .csv, .txt or .npz frames, or a zip of them. This replaces the current results.'), h('button', { class: 'plain wide', disabled: !!job || busy(), onclick: () => choose('.aim,.geo,.ply,.json,.csv,.txt,.npz,.zip', true, importFrames) }, 'Choose files'), jobBox('import')),
      block('Scene file', h('div', { class: 'actions' }, h('button', { class: 'plain', onclick: openScene }, 'Open scene'), h('button', { class: 'plain', onclick: saveScene }, 'Save scene'))),
      run?.can_continue && !busy() && block('Continue', h('p', { class: 'note' }, 'Carry on from the last frame with the same settings.'), h('button', { class: 'plain wide', onclick: () => attempt(() => api('continue', { frames: 100, script: scene.script_on ? scene.script : '' })) }, 'Simulate 100 more frames')),
    ];
  },
};
function updateSize() { const el = $('size'); if (el) el.textContent = `${(scene.frames / scene.fps).toFixed(1)} s of motion. Frames take about ${bytes(scene.particles * 44 * scene.frames)} of temporary disk space.`; }

const lossOf = curve => lineChart({ title: 'Loss', unit: 'mean squared error, normalised', xLabel: v => `epoch ${v}`, x: curve.map(c => c.epoch), series: [{ name: 'Training', colour: 'var(--s1)', values: curve.map(c => c.train) }, { name: 'Validation', colour: 'var(--s2)', values: curve.map(c => c.check) }] });
let castTable = false;
function forecastBlocks() {
  const f = run?.forecast, r = f?.report, can = run?.frames >= 10 && !busy(), wide = v => (v / run.spacing).toFixed(2), working = job?.kind === 'forecast'; castChart = working && casting.curve.length ? lossOf(casting.curve) : null;
  const quicker = r?.solver_seconds && r.solver_seconds / r.seconds, share = r?.rows.length ? r.error / r.baseline : 0;
  return [
    block('AI forecast', h('p', { class: 'note' }, 'A model studies how particles moved in this run, then moves the fluid by itself, frame after frame, without the solver.'),
      segmented(h('div', { class: 'segmented', role: 'radiogroup', 'aria-label': 'Forecast' }), [['compare', 'Test against run'], ['beyond', 'Continue past end']], casting.beyond ? 'beyond' : 'compare', v => { casting.beyond = v === 'beyond'; render(); }),
      h('p', { class: 'note' }, casting.beyond ? 'Learns from every frame and forecasts new ones after the last.' : 'Learns from the first 80% of the frames and forecasts the rest, which it has never seen.'),
      casting.beyond && slider({ label: 'New frames', value: casting.frames, min: 1, max: 500, step: 1, set: v => { casting.frames = v; } }),
      select({ label: 'Model', value: casting.model, options: meta.models, set: v => { casting.model = v; render(); }, help: MODEL_HELP[casting.model] }),
      slider({ label: 'Epochs', value: casting.epochs, min: 1, max: 300, step: 1, help: 'How many times the model goes over its training data.', set: v => { casting.epochs = v; } }),
      slider({ label: 'Previous frames', value: casting.history, min: 1, max: 8, step: 1, help: 'How many of the latest frames the model sees at once. 3 works well for most scenes.', set: v => { casting.history = v; } }),
      toggle({ label: 'Keep volume', value: casting.guard, set: v => { casting.guard = v; }, help: 'Adds a small physics correction after each AI step so the fluid is not squashed. Turn it off for a forecast that is AI alone.' }),
      !job && h('button', { class: 'primary wide', style: 'margin-top:8px', disabled: !can, onclick: () => attempt(async () => { casting.curve = []; casting.asked = true; const { model, epochs, beyond, frames: count, guard, history } = casting; await api('forecast', { run: run.id, model, epochs, beyond, frames: count, guard, history }); }) }, 'Forecast'),
      !can && !job && h('p', { class: 'note', style: 'margin-top:8px' }, busy() ? 'Available when the simulation has finished.' : 'Run a scene of at least 10 frames first.'), jobBox('forecast'), castChart),
    r && block('Forecast result',
      h('div', { class: 'tiles' }, [
        ...(r.rows.length ? [['Mean error, particle widths', wide(r.error)], ['Without AI (free fall)', wide(r.baseline)], ['Error at the last frame', wide(r.final_error)]] : [['New frames', String(r.count)]]),
        quicker ? [quicker >= 1 ? 'Faster than the solver' : 'Slower than the solver', `${(quicker >= 1 ? quicker : 1 / quicker).toFixed(1)}×`] : ['Time per frame', `${r.seconds.toFixed(3)} s`]].map(([a, b]) => h('div', { class: 'tile' }, h('span', {}, a), h('b', {}, b)))),
      h('p', { class: 'note', style: 'margin-top:8px' }, !r.rows.length ? `Frames ${f.start + 1} to ${f.frames - 1} are new. There is no simulation to check them against.`
        : share < 0.95 ? `On average ${Math.round((1 - share) * 100)}% closer to the simulation than free fall over frames ${f.start + 1} to ${f.frames - 1}.` : 'No better than free fall. Try another model, more epochs or a longer run.',
        r.guard ? ` ${r.model} model with volume correction.` : ` ${r.model} model alone.`),
      h('div', { class: 'actions' }, h('button', { class: 'plain', onclick: watchForecast }, 'Watch forecast'), r.rows.length > 0 && h('button', { class: 'plain', onclick: () => { look.by = 'error'; if (look.style === 'Surface') look.style = 'Spheres'; stop(); setMode('ai'); frame = f.frames - 1; showFrame(); render(); } }, 'Colour by error')),
      r.rows.length > 1 && [lineChart({ title: 'Error', unit: 'particle widths', x: r.rows.map(q => q.frame), xLabel: v => `frame ${v}`, pick: i => { if (mode !== 'ai') setMode('ai'); seek(i); }, series: [{ name: 'AI', colour: 'var(--s1)', values: r.rows.map(q => q.error / run.spacing) }, { name: 'Free fall', colour: 'var(--s2)', values: r.rows.map(q => q.baseline / run.spacing) }] }),
        h('button', { class: 'plain wide', onclick: () => { castTable = !castTable; render(); } }, castTable ? 'Hide table' : 'Show table'),
        castTable && h('div', { class: 'scroll', style: 'margin-top:8px', tabIndex: 0 }, h('table', {}, h('thead', {}, h('tr', {}, ['Frame', 'AI', 'Free fall'].map(c => h('th', { scope: 'col' }, c)))), h('tbody', {}, r.rows.map(q => h('tr', {}, h('td', {}, q.frame), h('td', {}, wide(q.error)), h('td', {}, wide(q.baseline)))))))]),
  ];
}

let charts = [], lossChart = null, castChart = null, chartTimer;
const CHARTS = [['Energy', 'J', [['Kinetic', 'kinetic', '--s1'], ['Potential', 'potential', '--s2']]], ['Fastest particle', 'm/s', [['Speed', 'max_speed', '--s1']]], ['Mean compression', '%', [['Compression', 'compression', '--s1']]], ['Compute time per frame', 's', [['Time', 'seconds', '--s1']]]];
const rowsOf = () => stats.filter(Boolean);
function chartList() {
  const many = run.scene.phases; if (many.length < 2 || !('mixed' in (stats.at(-1) || {}))) return CHARTS;
  return [...CHARTS, ['Mean height of each fluid', 'm', many.map((p, i) => [p.name, `level${i + 1}`, p.colour])], ...(run.attributes.includes('fraction1') ? [['How well mixed', '%', [['Mixed', 'mixed', '--s1', 100]]]] : [])];
}
function buildCharts() { const r = rowsOf(); return chartList().map(([title, unit, q]) => ({ keys: q.map(k => [k[1], k[3] || 1]), el: lineChart({ title, unit, x: r.map(s => s.frame), xLabel: v => `frame ${v}`, marker: frame, pick: seek, series: q.map(([name, key, c, by = 1]) => ({ name, colour: c.startsWith('#') ? c : `var(${c})`, values: r.map(s => (s[key] || 0) * by) })) }) })); }
function chartsSoon() { if (tab !== 'analyse' || chartTimer) return; chartTimer = setTimeout(() => { chartTimer = 0; if (tab !== 'analyse') return; if (!charts.length) { if (stats.length > 1) render(); return; } const r = rowsOf(); for (const c of charts) c.el.update(r.map(s => s.frame), c.keys.map(([k, by]) => r.map(s => (s[k] || 0) * by)), frame); }, 400); }
let tableOpen = false;
function tableView() {
  const cols = [['frame', 'Frame'], ['time', 'Time s'], ['steps', 'Steps'], ['iterations', 'Iterations'], ['kinetic', 'Kinetic J'], ['potential', 'Potential J'], ['max_speed', 'Max m/s'], ['compression', 'Compression %'], ['neighbours', 'Neighbours'], ['seconds', 'Compute s'], ...run.scene.phases.flatMap((p, i) => `level${i + 1}` in (stats.at(-1) || {}) ? [[`level${i + 1}`, `Height of ${p.name} m`]] : []), ...('mixed' in (stats.at(-1) || {}) ? [['mixed', 'Mixed 0–1']] : [])], r = rowsOf();
  return [h('div', { class: 'actions' }, h('button', { class: 'plain', onclick: () => { tableOpen = !tableOpen; render(); } }, tableOpen ? 'Hide table' : 'Show table'), h('button', { class: 'plain', onclick: () => saveBlob(new Blob([[cols.map(c => c[0]).join(), ...r.map(s => cols.map(c => s[c[0]] ?? '').join())].join('\n')], { type: 'text/csv' }), 'diagnostics.csv') }, 'Save CSV')),
    tableOpen && h('div', { class: 'scroll', style: 'margin-top:8px', tabIndex: 0 }, h('table', {}, h('thead', {}, h('tr', {}, cols.map(c => h('th', { scope: 'col' }, c[1])))), h('tbody', {}, r.map(s => h('tr', {}, cols.map(c => h('td', {}, c[0] === 'frame' ? s.frame : compact(s[c[0]] ?? 0))))))))];
}

const TABS = [['scene', 'Scene', 'scene'], ['physics', 'Physics', 'physics'], ['look', 'View', 'look'], ['analyse', 'Analyse', 'analyse'], ['predict', 'Predict', 'predict'], ['script', 'Script', 'script'], ['data', 'Export', 'data']];
let renderedTab;
function render() {
  const p = $('pages'), top = renderedTab === tab ? p.scrollTop : 0, focus = document.activeElement?.closest?.('#pages') ? [...p.querySelectorAll('button,input,select,textarea')].indexOf(document.activeElement) : -1, box = $('script'), caret = box && [box.selectionStart, box.selectionEnd, box.scrollTop, box.scrollLeft, box.value];
  p.replaceChildren(...pages[tab]().flat(Infinity).filter(Boolean)); p.scrollTop = top; if (focus >= 0 && renderedTab === tab) p.querySelectorAll('button,input,select,textarea')[focus]?.focus({ preventScroll: true }); renderedTab = tab;
  const now = $('script'); if (caret && now?.value === caret[4]) { now.setSelectionRange(caret[0], caret[1]); now.scrollTop = caret[2]; now.scrollLeft = caret[3]; }
  $('tabs').replaceChildren(...TABS.map(([k, t, i]) => h('button', { type: 'button', role: 'tab', id: 'tab-' + k, 'aria-selected': String(tab === k && (!phone.matches || sheetOpen)), 'aria-controls': 'pages', onclick: () => { if (phone.matches && sheetOpen && tab === k) closeSheet(); else openTab(k); } }, icon(i), t)));
  modeSwitch(); updateRun(); updateTransport(); updateSize(); updateLegend(); buildTools(); drawGizmo();
}
function openTab(k) { tab = k; document.body.dataset.tab = k; if (phone.matches) { sheetOpen = true; layoutSheet(); } render(); }

// ------------------------------------------------------------- phone sheet

let sheetOpen = false, sheetHeight = 0.46;
function layoutSheet() {
  const sheet = sheetLayout.matches, t = $('tabs').offsetHeight; document.body.style.setProperty('--tabs-h', t + 'px');
  const px = Math.round(sheetHeight * innerHeight); document.body.style.setProperty('--sheet', px + 'px'); $('panel').classList.toggle('open', sheetOpen); document.body.classList.toggle('panel-open', sheetOpen);
  const covered = sheet && sheetOpen ? Math.max(px - $('transport').offsetHeight, 0) : 0; view.shift = Math.min(covered, $('stage').clientHeight * 0.75);
  $('legend').style.marginBottom = sheet && sheetOpen ? view.shift + 'px' : ''; view.refit();
}
function closeSheet() { sheetOpen = false; document.activeElement?.blur(); layoutSheet(); render(); }
function bindSheet() {
  const grip = $('grip'), panel = $('panel'); let start = null;
  grip.addEventListener('pointerdown', e => { grip.setPointerCapture(e.pointerId); start = { y: e.clientY, h: panel.offsetHeight, t: Date.now() }; panel.classList.add('drag'); });
  grip.addEventListener('pointermove', e => { if (start) { sheetHeight = Math.min(Math.max((start.h + start.y - e.clientY) / innerHeight, 0.12), 0.82); layoutSheet(); } });
  const end = e => { if (!start) return; const d = e.clientY - start.y, quick = Date.now() - start.t < 250 && d > 40; start = null; panel.classList.remove('drag'); if (quick || sheetHeight < 0.25) { sheetHeight = 0.46; closeSheet(); } else { sheetHeight = sheetHeight > 0.62 ? 0.8 : 0.46; layoutSheet(); } };
  grip.addEventListener('pointerup', end); grip.addEventListener('pointercancel', end);
}

// ------------------------------------------------------- tools, menu, files

function buildTools() {
  const b = (n, label, fn, pressed, extra) => { const e = small(n, label, fn); if (pressed != null) e.setAttribute('aria-pressed', String(pressed)); if (extra) e.classList.add('extra'); return e; }, tank = () => viewed().tank;
  $('tools').replaceChildren(b('fit', 'Fit tank in view (F)', () => view.fit(tank())), b('front', 'Front view', () => view.fit(tank(), [0, 0.02]), null, true), b('top', 'Top view', () => view.fit(tank(), [0, 1.55]), null, true),
    ...(mode === 'setup' && selected ? [b('move', 'Move handles', () => { gizmo = 'move'; buildTools(); drawGizmo(); }, gizmo === 'move'), b('scale', 'Resize handles', () => { gizmo = 'scale'; buildTools(); drawGizmo(); }, gizmo === 'scale')] : []),
    b('camera', 'Save image', snapshot, null, true), document.fullscreenEnabled && b('full', 'Full screen', () => document.fullscreenElement ? document.exitFullscreen() : document.documentElement.requestFullscreen(), null, true) || '');
}
function popup(items) {
  const m = $('popup'), b = $('menu'), close = () => { m.hidden = true; b.setAttribute('aria-expanded', 'false'); removeEventListener('pointerdown', outside, true); }, outside = e => { if (!m.contains(e.target) && !b.contains(e.target)) close(); };
  if (!m.hidden) return close();
  m.replaceChildren(...items.map(i => i ? h('button', { type: 'button', role: 'menuitem', disabled: i[4], onclick: () => { close(); i[2](); } }, icon(i[0]), i[1], i[3] && !coarse && h('kbd', {}, i[3])) : h('hr')));
  m.hidden = false; b.setAttribute('aria-expanded', 'true'); const r = b.getBoundingClientRect(); m.style.top = r.bottom + 6 + 'px'; m.style.right = Math.max(innerWidth - r.right, 8) + 'px'; addEventListener('pointerdown', outside, true); m.querySelector('button').focus();
  m.onkeydown = e => { if (e.key === 'Escape') { close(); b.focus(); } const d = { ArrowDown: 1, ArrowUp: -1 }[e.key]; if (d) { e.preventDefault(); e.stopPropagation(); const l = [...m.querySelectorAll('button:not(:disabled)')]; l[(l.indexOf(document.activeElement) + d + l.length) % l.length].focus(); } };
}
const openMenu = () => popup([
  ['file', 'New scene', () => replaceScene(clone(meta.default))], ['open', 'Open project or scene…', openAny, 'Ctrl+O'], ['save', 'Save project', saveProject, 'Ctrl+S', !!job || busy()], ['load', 'Import settings…', importSettings], ['save', 'Save settings only', saveSettings, null, !!job], null,
  ['load', 'Import particles…', () => openTab('data')], ['data', 'Export particles…', () => openTab('data'), 'Ctrl+E'], null,
  ['copy', 'Duplicate selection', duplicate, 'Ctrl+D', !selected || selected.kind === 'tank'], ['bin', 'Delete selection', remove, 'Del', !selected || selected.kind === 'tank'], ['reset', 'Reset view settings', () => { store.set('look', {}); location.reload(); }], null,
  ['phone', 'Use on iPhone…', phoneDialog], ['info', 'Help and shortcuts', help]]);
function duplicate() { const o = object(); if (!o || selected.kind === 'tank') return; const list = selected.kind === 'body' ? 'bodies' : 'colliders'; if (scene[list].length >= meta.max_bodies) return toast(`At most ${meta.max_bodies} are supported`, true); change(s => { const c = clone(o); c.position[0] = +(c.position[0] + 0.1).toFixed(2); s[list].push(c); selected = { kind: selected.kind, index: s[list].length - 1 }; }, false, true); }
function remove() { if (!selected || selected.kind === 'tank' || mode !== 'setup') return; change(s => { s[selected.kind === 'body' ? 'bodies' : 'colliders'].splice(selected.index, 1); selected = null; }, false, true); drawGizmo(); }
function choose(accept, multiple, fn) { const f = $('file'); f.accept = coarse ? '' : accept; f.multiple = multiple; f.value = ''; f.onchange = () => f.files.length && fn([...f.files]); f.click(); }   // iOS greys out unknown extensions
const openAny = () => choose('.aim,.json', false, list => list[0].name.toLowerCase().endsWith('.aim') ? loadProject(list) : loadScene(list));
const openProject = () => choose('.aim', false, list => loadProject(list));
const loadProject = list => { if (!list[0].name.toLowerCase().endsWith('.aim')) return toast('Choose an .aim project file', true); opening = true; return importFrames(list); };
const saveProject = () => attempt(async () => { commit(); if (busy()) throw new Error('Stop the simulation or wait until it has finished before saving the project'); download = null; exporting.asked = true; await api('save', { scene, look: settings(), name: scene.name }); });
// everything besides the scene and the frames: view, lighting, camera, AI and export options
const settings = () => {
  const { yaw, pitch, distance, target } = view.camera, only = (o, keys) => Object.fromEntries(keys.map(k => [k, o[k]]));
  return { ...look, camera: { yaw, pitch, distance, target, moved: !view.fitted }, forecast: only(casting, ['model', 'epochs', 'history', 'beyond', 'frames', 'guard']), test: only(training, ['attribute', 'model', 'epochs']), export: only(exporting, ['format', 'every', 'prefix', 'detail']), render: only(picturing, ['size', 'width', 'height', 'smooth', 'backdrop', 'format', 'every', 'turn']) };
};
const saveSettings = () => attempt(async () => { commit(); download = null; exporting.asked = true; await api('save', { scene, look: settings(), name: `${scene.name.slice(0, 50)} settings`, frames: false }); });
const readSettings = async file => { const raw = await readProject(file); return { scene: await api('check', raw.scene), look: raw.look }; };
const importSettings = () => choose('.aim', false, ([f]) => attempt(async () => { applyProject(await readSettings(f)); toast(run?.frames ? 'Settings imported. Your current results are kept' : 'Settings imported'); }));
function applyOptions(p) {
  const put = (to, from, rules) => { for (const [k, fits] of Object.entries(rules)) if (from && fits(from[k])) to[k] = from[k]; }, whole = (a, b) => v => Number.isInteger(v) && v >= a && v <= b, one = list => v => list.includes(v), flag = v => typeof v === 'boolean';
  put(casting, p?.forecast, { model: one(meta.models), epochs: whole(1, 300), history: whole(1, 8), beyond: flag, frames: whole(1, 500), guard: flag });
  put(training, p?.test, { attribute: one(meta.predict), model: one(meta.models), epochs: whole(1, 300) });
  put(exporting, p?.export, { format: v => Object.hasOwn(meta.formats, v), every: whole(1, 1000), prefix: v => typeof v === 'string' && v.length <= 40, detail: one(LOOK_CHOICES.detail) });
  put(picturing, p?.render, { size: v => Object.hasOwn(SIZES, v), width: whole(16, 8192), height: whole(16, 8192), smooth: flag, backdrop: v => Object.hasOwn(BACKDROPS, v), format: v => v === 'image' || Object.hasOwn(meta.renders, v), every: whole(1, 100), turn: whole(-720, 720) });
}
let savedCamera = null;
function applyCamera(c, tank) {
  const num = (v, a, b) => Number.isFinite(v) && v >= a && v <= b; if (!c || !num(c.yaw, -1e4, 1e4) || !num(c.pitch, -1.56, 1.56)) return;
  view.fit(tank, [c.yaw, c.pitch]);
  if (c.moved === true && num(c.distance, 0.05, 200) && Array.isArray(c.target) && c.target.length === 3 && c.target.every(v => num(v, -100, 100))) { view.camera.distance = c.distance; view.camera.target = [...c.target]; view.fitted = null; }
}
function applyProject(p) { Object.assign(look, cleanLook(p.look)); store.set('look', look); applyOptions(p.look); replaceScene(disarm(p.scene)); applyCamera(p.look?.camera, scene.tank); theme(); $('loop').setAttribute('aria-pressed', String(look.loop)); $('rate').value = String(look.rate); }
// a script from a file waits until the user has read it
function disarm(s) { if (s.script?.trim()) setTimeout(() => toast('This file holds a script, which is switched off. Read it in the Script panel before using it'), 50); return { ...s, script_on: false }; }
const openScene = () => choose('.json', false, list => loadScene(list));
const loadScene = ([f]) => attempt(async () => { let raw; try { raw = JSON.parse(await f.text()); } catch { throw new Error('That file is not a scene'); } if (!raw || !raw.bodies) throw new Error(raw?.position ? 'That file holds particles. Use Import particles instead' : 'That file is not a scene'); replaceScene(disarm(await api('check', raw))); toast(`${scene.name} opened`); });
function saveScene() { saveBlob(new Blob([JSON.stringify(scene, null, 2)], { type: 'application/json' }), (scene.name.replace(/[^\w -]+/g, '').trim() || 'scene') + '.json'); }
const importFrames = list => attempt(async () => { if (list.some(f => f.name.toLowerCase().endsWith('.aim'))) opening = true; const d = new FormData(); for (const f of list) d.append('files', f, f.name); toast('Uploading'); await api('import', d); });
function saveBlob(blob, name) { const a = h('a', { href: URL.createObjectURL(blob), download: name }); document.body.append(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(a.href), 60000); }
async function snapshot() { saveBlob(await view.image(), `${scene.name || 'fluid'}-${String(frame).padStart(4, '0')}.png`); }
const picturing = { size: '1920x1080', width: 1920, height: 1080, smooth: true, backdrop: 'view', format: 'mp4', first: 0, last: null, every: 1, turn: 0 };
let shooting = false;
const surfaceURL = (i, L, ai) => `mesh/${run.id}/${i}?detail=${L.detail}&method=${L.method}&smooth=${L.smooth}${ai}`;
function studio() { const [width, height] = pixels(picturing, view); applyLook(); return new Studio(view, { ...picturing, width, height }); }
// what the window shows, kept as it is now while the user carries on
function subject() {
  const L = { ...look }, id = run?.id, by = colourBy() === 'solid' ? attributes()[0] : colourBy(), predicted = showPredicted() ? '&predicted=1' : '', ai = mode === 'ai' ? '&source=ai' : '', times = stats.map(s => s?.time), fps = run?.fps || 50, s = clone(viewed());
  return {
    async load(i) {
      if (run?.id !== id) throw new Error('The results were replaced while rendering');
      const b = await (await api(L.style === 'Surface' ? surfaceURL(i, L, ai) : `frame/${id}/${i}?by=${by}&max=1000000000${predicted}${ai}`, undefined, true)).arrayBuffer();
      return L.style !== 'Surface' ? { cloud: decodeFrame(b) } : L.method === 'sdf' ? { field: decodeField(b) } : { mesh: decodeMesh(b) };
    },
    scene: i => ({ tank: s.tank, colliders: s.colliders, time: times[i] ?? i / fps, hideTank: !L.tank, hideColliders: !L.colliders, hideGrid: !L.grid || picturing.backdrop === 'clear' }),
  };
}
const renderImage = () => attempt(async () => {
  if (shooting) return; if (mode === 'setup') throw new Error('Run the scene first, then render a frame of it'); shooting = true; render(); let s;
  try { s = studio(); const q = subject(), i = frame; saveBlob(await s.shoot(await q.load(i), q.scene(i)), `${scene.name || 'fluid'}-${String(i).padStart(4, '0')}.png`); } finally { s?.close(); shooting = false; render(); }
});
const renderFrames = list => attempt(async () => {
  if (shooting) return; if (mode === 'setup') setMode('results'); stop(); shooting = true; let s, id;
  try {
    s = studio(); const q = subject(), { turn, format } = picturing; download = null; exporting.asked = true;
    id = (await api('render', { format, count: list.length, fps: Math.min(Math.max(run.fps / picturing.every, 0.1), 240), width: s.width, height: s.height, name: scene.name })).id;
    let next = q.load(list[0]);
    for (let k = 0; k < list.length; k++) {
      const v = await next; if (k + 1 < list.length) { next = q.load(list[k + 1]); next.catch(() => {}); }
      await api(`render/${id}/${k}`, await s.shoot(v, q.scene(list[k]), turn * k / Math.max(list.length, 1)));
    }
  } catch (e) { if (id && e.status === 404) return; if (id) await api('cancel', {}).catch(() => {}); throw e; } finally { s?.close(); shooting = false; render(); }
});
function dialog(...c) { const d = $('dialog'); d.replaceChildren(...c, h('div', { class: 'actions', style: 'margin-top:20px' }, h('button', { class: 'plain', onclick: () => d.close() }, 'Close'))); d.showModal(); }
function phoneDialog() {
  dialog(h('h2', {}, 'Use on iPhone'), ...(meta.links.length ? [h('p', {}, 'On the same Wi-Fi, open this link in Safari:'), ...meta.links.map(l => h('p', {}, h('code', {}, l))), h('p', { class: 'note' }, 'Then choose Share and Add to Home Screen for a full-screen app. Both devices see the same simulation.')]
    : [h('p', {}, 'This server only accepts this computer. Stop it and start it again with:'), h('p', {}, h('code', {}, !meta.standalone ? 'python -m fluid_app --lan' : navigator.platform.startsWith('Win') ? '"Fluid Predictor.exe" --lan' : 'open -a "Fluid Predictor" --args --lan')), h('p', { class: 'note' }, meta.standalone ? 'This window then shows a private link to open in Safari on the same Wi-Fi.' : 'It prints a private link to open in Safari on the same Wi-Fi.')]));
}
function help() {
  dialog(h('h2', {}, `Fluid Predictor ${meta.version}`), h('p', { class: 'note' }, 'Build a scene, run it, then inspect or export the particles. The computer running the server does the simulation.'),
    h('h3', {}, 'View'), h('dl', {}, ...[['Orbit', 'Drag'], ['Zoom', 'Scroll or pinch'], ['Pan', 'Right drag, Shift drag or two fingers']].flatMap(([a, b]) => [h('dt', {}, a), h('dd', {}, b)])),
    h('h3', {}, 'Keyboard'), h('dl', {}, ...[['Space', 'Play or pause'], ['← →', 'Previous or next frame'], ['Ctrl Enter', 'Run or stop'], ['Ctrl Z', 'Undo'], ['Ctrl S', 'Save project'], ['F', 'Fit tank in view'], ['1 – 7', 'Switch panel'], ['Delete', 'Remove the selected object']].flatMap(([a, b]) => [h('dt', {}, a), h('dd', {}, b)])),
    h('h3', {}, 'Solvers'), h('dl', {}, ...Object.entries(meta.solvers).flatMap(([a, b]) => [h('dt', {}, a), h('dd', {}, b)])));
}
const toggleRun = () => attempt(async () => { if (busy()) await api('stop', {}); else { commit(); if (phone.matches && sheetLayout.matches) { sheetOpen = false; layoutSheet(); } await api('run', scene); } });
function theme() { const dark = look.theme === 'auto' ? matchMedia('(prefers-color-scheme: dark)').matches : look.theme === 'dark'; document.documentElement.dataset.theme = dark ? 'dark' : 'light'; view?.setTheme(dark); updateLegend(); }

// ------------------------------------------------------------------- start

async function start() {
  meta = await api('meta'); view = new View($('view')); view.onDraw = drawGizmo;
  const saved = store.get('scene'); try { scene = saved ? await api('check', saved) : clone(meta.default); } catch { scene = clone(meta.default); }
  $('name').value = scene.name; $('name').addEventListener('change', e => change(s => { s.name = e.target.value.trim() || 'Untitled'; }));
  for (const [id, i, fn] of [['undo', 'undo', () => travel(past, future)], ['redo', 'redo', () => travel(future, past)], ['menu', 'menu', openMenu], ['first', 'first', () => seek(0)], ['back', 'back', () => playing < 0 ? stop() : play(-1)], ['prev', 'prev', () => seek(frame - 1)], ['next', 'next', () => seek(frame + 1)], ['loop', 'loop', () => { look.loop = !look.loop; store.set('look', look); $('loop').setAttribute('aria-pressed', String(look.loop)); }]]) { $(id).replaceChildren(icon(i)); $(id).addEventListener('click', fn); }
  $('loop').setAttribute('aria-pressed', String(look.loop)); $('rate').value = String(look.rate);
  $('play').addEventListener('click', () => playing > 0 ? stop() : play(1)); $('run').addEventListener('click', toggleRun); $('seek').addEventListener('input', e => seek(+e.target.value));
  $('frame').addEventListener('change', e => { const v = parseInt(e.target.value, 10); if (Number.isFinite(v)) seek(v); e.target.blur(); updateTransport(); }); $('rate').addEventListener('change', e => { look.rate = +e.target.value; store.set('look', look); });
  addEventListener('keydown', keys); matchMedia('(prefers-color-scheme: dark)').addEventListener('change', theme); phone.addEventListener('change', () => { layoutSheet(); render(); }); addEventListener('resize', layoutSheet);
  document.addEventListener('visibilitychange', () => { if (document.hidden) stop(); });
  document.addEventListener('dragover', e => e.preventDefault()); document.addEventListener('drop', e => { e.preventDefault(); if (e.dataTransfer.files.length && !busy()) importFrames([...e.dataTransfer.files]); });
  bindSheet(); theme(); setMode('setup'); render(); layoutSheet(); view.fit(scene.tank); commit(); connect();
}
function keys(e) {
  const typing = e.target.matches?.('input:not([type=range],[type=checkbox],[type=radio]), select, textarea') || $('dialog').open, mod = e.ctrlKey || e.metaKey, k = e.key.toLowerCase(), hit = fn => { e.preventDefault(); fn(); };
  if (mod && k === 'enter') return hit(toggleRun); if (mod && k === 's') return hit(saveProject); if (mod && k === 'o') return hit(openAny); if (mod && k === 'e') return hit(() => openTab('data'));
  if (typing) return; if (mod && k === 'z') return hit(() => e.shiftKey ? travel(future, past) : travel(past, future)); if (mod && k === 'y') return hit(() => travel(future, past)); if (mod && k === 'd') return hit(duplicate); if (mod) return;
  if (k === ' ' && !e.target.matches?.('button, [type=checkbox], [type=radio]')) return hit(() => playing ? stop() : play(1)); if ((k === 'arrowleft' || k === 'arrowright') && !e.target.matches?.('input')) return hit(() => seek(frame + (k === 'arrowright' ? 1 : -1)));
  if (k === 'f') return hit(() => view.fit(viewed().tank)); if (k === 'delete' || k === 'backspace') return hit(remove); if (k >= '1' && k <= '7') return hit(() => openTab(TABS[k - 1][0]));
}
start().catch(e => { notice(e.message, true); console.error(e); });
