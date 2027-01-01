// Browser edition: the same viewer as the full app, with a smaller solver that
// runs on the device itself (sim.js). No server is needed.
import { h, icon, slider, select, toggle } from './ui.js';
import { View, effective } from './view.js';
import { readProject, writeSettings } from './aim.js';

const $ = id => document.getElementById(id), phone = matchMedia('(max-width: 820px)'), touch = matchMedia('(pointer: coarse)').matches;
const store = { get(k, d) { try { return JSON.parse(localStorage.getItem('fluid.web.' + k)) ?? d; } catch { return d; } }, set(k, v) { try { localStorage.setItem('fluid.web.' + k, JSON.stringify(v)); } catch { /* private mode */ } } };
const STYLES = ['Spheres', 'Surface', 'Clear'], MATERIALS = ['Water', 'Glossy', 'Matte', 'Metal'], MOST = 20000;
const LOOK = { style: 'Surface', material: 'Water', clarity: 0.6, sunTurn: -40, sunHeight: 50, power: 0.65, ambient: 0.5, shadows: true, ao: 0.8 };
const LIMITS = { clarity: [0, 1], sunTurn: [-180, 180], sunHeight: [10, 90], power: [0, 1.5], ambient: [0, 1.2], ao: [0, 1] };
const num = (v, a, b, d) => typeof v === 'number' && Number.isFinite(v) ? Math.min(Math.max(v, a), b) : d;
const cleanLook = raw => Object.fromEntries(Object.entries(LOOK).map(([k, d]) => [k, k === 'style' ? STYLES.includes(raw?.[k]) ? raw[k] : d : k === 'material' ? MATERIALS.includes(raw?.[k]) ? raw[k] : d : k === 'shadows' ? typeof raw?.[k] === 'boolean' ? raw[k] : d : num(raw?.[k], ...LIMITS[k], d)]));

let scenes = [], scene, view, worker, playing = true, waiting = false, run = 0, drag = 'orbit', push = null, rate = 0, last = 0, time = 0, shown = 0, downloads = null, failed = false;
let look = cleanLook(store.get('look', LOOK));
const fluid = { particles: touch ? 5000 : 8000, gravity: -9.81, thickness: 0, tension: 0 };

function toast(text, bad) { const t = h('div', { class: 'toast' + (bad ? ' bad' : '') }, text); $('toasts').append(t); setTimeout(() => t.remove(), bad ? 6000 : 3500); }
const notice = text => { $('notice').hidden = !text; $('notice').textContent = text || ''; };

// ------------------------------------------------------------------ scenes
// thickness 0 to 3 here against viscosity in Pa s in the full app
const thicknessOf = v => num(Math.log10(Math.max(v, 1e-3) / 0.5) * 1.44, 0, 3, 0), viscosityOf = t => +(0.5 * 10 ** (t / 1.44)).toFixed(2);
const vec = (v, limit, d) => Array.isArray(v) && v.length === 3 ? v.map((q, i) => num(q, -limit, limit, d[i])) : [...d], sized = (v, d) => vec(v, 20, d).map(q => Math.max(Math.abs(q), 0.02));
function checkScene(raw) {                 // files come from anywhere
  const list = v => Array.isArray(v) ? v.slice(0, 8).filter(q => q && typeof q === 'object') : [], shape = (v, all) => all.includes(v) ? v : all[0], SOLID = ['Box', 'Sphere', 'Cylinder', 'Capsule'];
  const out = { ...raw, name: String(raw?.name ?? 'Scene').slice(0, 80), params: { ...raw?.params } };
  out.tank = { type: shape(raw?.tank?.type, ['Cuboid', 'Sphere', 'Cylinder', 'Capsule']), position: vec(raw?.tank?.position, 50, [0, 0.75, 0]), size: sized(raw?.tank?.size, [2, 1.5, 0.8]) };
  out.bodies = list(raw?.bodies).map(b => ({ ...b, shape: shape(b.shape, SOLID), position: vec(b.position, 50, [0, 0.5, 0]), size: sized(b.size, [0.5, 0.5, 0.5]), velocity: vec(b.velocity, 20, [0, 0, 0]) }));
  out.colliders = list(raw?.colliders).map(c => ({ ...c, shape: shape(c.shape, SOLID), position: vec(c.position, 50, [0, 0, 0]), size: sized(c.size, [0.3, 0.3, 0.3]), rotation: vec(c.rotation, 360, [0, 0, 0]), sway: vec(c.sway, 10, [0, 0, 0]), frequency: num(c.frequency, 0, 10, 0) }));
  if (!out.bodies.length) throw new Error('The scene has no fluid');
  return out;
}
function load(raw, angle) {
  scene = checkScene(raw); const p = scene.params;
  fluid.gravity = num(p.gravity, -20, 20, -9.81); fluid.thickness = thicknessOf(num(p.viscosity, 0, 100, 1) * num(scene.phases?.[0]?.viscosity, 0, 1e4, 0.5)); fluid.tension = num(p.surface_tension, 0, 100, 0) > 0 ? 0.5 : 0;
  if (fluid.tension) fluid.thickness = Math.max(fluid.thickness, 0.1);
  view.fit(scene.tank, angle ?? [0.6, 0.35]); restart(); build();
}
function restart() { run++; time = 0; rate = last = 0; waiting = true; failed = false; notice('Filling the tank…'); worker.postMessage({ type: 'start', run, scene: { tank: scene.tank, bodies: scene.bodies, colliders: scene.colliders }, particles: fluid.particles, style: look.style }); }
const ask = type => { waiting = true; worker.postMessage({ type, run, options: { gravity: fluid.gravity, thickness: fluid.thickness, tension: fluid.tension }, style: look.style, push: type === 'step' ? push : null }); if (type === 'step') push = null; };
let redraw = false;                        // the picture must be made again although nothing moved
const refresh = () => { applyLook(); if (waiting) redraw = true; else if (!playing && !failed) ask('show'); };

function applyLook() {
  view.options.mode = look.style === 'Spheres' ? 'Spheres' : 'Surface'; view.options.range = [0, 3];
  view.options.light = { turn: look.sunTurn, height: look.sunHeight, power: look.power, ambient: look.ambient, shadows: look.shadows, ao: look.ao, material: look.material, clarity: look.clarity };
  view.dirty(); store.set('look', look);
}
function receive({ data: m }) {
  if (m.run !== run) return; waiting = false;
  if (m.type === 'error') { failed = true; playing = false; keys(); notice(m.message); return; }
  notice(''); const now = performance.now(); if (last && m.time > time) rate = rate ? rate * 0.9 + 100 / (now - last) : 1000 / (now - last); last = now; time = m.time;
  const style = m.field ? 'Clear' : m.mesh ? 'Surface' : 'Spheres'; view.setFrame(m.cloud);
  if (style === look.style) { if (m.field) { if (playing) view.hurry(); view.setField(m.field); } else view.setMesh(m.mesh || null); }
  view.setScene({ tank: scene.tank, colliders: scene.colliders, time });
  if (now - shown > 250 || !playing) { shown = now; const item = (k, v) => [h('dt', {}, k), h('dd', {}, v)]; $('hud').replaceChildren(...item('Particles', m.cloud.count.toLocaleString('en')), ...item('Time', time.toFixed(1) + ' s'), ...(playing && rate ? item('Frames', Math.round(rate) + '/s') : [])); }
  if (redraw) { redraw = false; if (!playing) ask('show'); }
}
function tick() { requestAnimationFrame(tick); if (playing && !waiting && !document.hidden) ask('step'); }

// ----------------------------------------------------------------- dragging
function bindPush() {                      // runs before the viewer's own pointer handling
  const el = $('view'); let at = null; const fingers = new Set();
  const own = e => drag === 'push' && fingers.size < 2 && e.button <= 0;
  el.addEventListener('pointerdown', e => { fingers.add(e.pointerId); at = own(e) ? [e.clientX, e.clientY, e.timeStamp, e.pointerId] : null; }, true);
  el.addEventListener('pointermove', e => {
    if (!at || e.pointerId !== at[3] || fingers.size !== 1) return; e.stopImmediatePropagation();
    const r = el.getBoundingClientRect(), { right, up, back } = view.basis(), cam = view.camera, k = Math.tan(view.fov / 2), dt = Math.max((e.timeStamp - at[2]) / 1000, 0.004);
    const x = ((e.clientX - r.left) / r.width * 2 - 1) * k * r.width / r.height, y = (1 - (e.clientY - r.top) / r.height * 2) * k, l = Math.hypot(x, y, 1), eye = cam.target.map((v, i) => v + back[i] * cam.distance);
    const metre = 2 * cam.distance * k / r.height, dx = (e.clientX - at[0]) * metre / dt, dy = -(e.clientY - at[1]) * metre / dt, limit = Math.min(1, 4 / (Math.hypot(dx, dy) || 1));
    push = { eye, ray: right.map((v, i) => (v * x + up[i] * y - back[i]) / l), speed: right.map((v, i) => (v * dx + up[i] * dy) * limit), radius: Math.max(...effective(scene.tank.type, scene.tank.size)) * 0.09 };
    at = [e.clientX, e.clientY, e.timeStamp, e.pointerId];
  }, true);
  for (const t of ['pointerup', 'pointercancel']) el.addEventListener(t, e => { fingers.delete(e.pointerId); at = null; }, true);
}

// ----------------------------------------------------------------- controls
function radio(box, options, value, set) {
  box.replaceChildren(...options.map(([v, text]) => h('button', { role: 'radio', 'aria-checked': String(v === value), onclick: () => { set(v); radio(box, options, v, set); } }, text)));
  box.onkeydown = e => { const d = { ArrowLeft: -1, ArrowRight: 1 }[e.key]; if (!d) return; e.preventDefault(); e.stopPropagation(); const all = [...box.children], next = all[(all.indexOf(document.activeElement) + d + all.length) % all.length], i = all.indexOf(next); next.click(); box.children[i].focus(); };
}
function keys() { $('play').replaceChildren(icon(playing ? 'pause' : 'play'), playing ? 'Pause' : 'Play'); }
function play(on = !playing) { if (on && failed) restart(); playing = on; last = 0; keys(); }
const block = (title, ...children) => h('section', { class: 'block' }, h('h2', {}, title), ...children);
function build() {
  const keep = $('pages').scrollTop, set = k => v => { look[k] = v; applyLook(); }, change = k => v => { fluid[k] = v; };
  $('pages').replaceChildren(
    block('Scene', h('div', { class: 'presets' }, scenes.map(s => h('button', { class: 'preset', 'aria-pressed': String(s.name === scene.name), onclick: () => { playing = true; keys(); load(s); } }, h('b', {}, s.name))))),
    block('Fluid',
      slider({ label: 'Particles', value: fluid.particles, min: 1000, max: MOST, step: 500, log: true, set: (v, live) => { if (!live && v !== fluid.particles) { fluid.particles = v; restart(); } } }),
      slider({ label: 'Gravity', value: fluid.gravity, min: -20, max: 20, step: 0.1, unit: 'm/s²', set: change('gravity') }),
      slider({ label: 'Thickness', value: fluid.thickness, min: 0, max: 3, step: 0.05, set: change('thickness') }),
      slider({ label: 'Surface tension', value: fluid.tension, min: 0, max: 1, step: 0.05, set: change('tension') })),
    block('Light and material',
      select({ label: 'Material', value: look.material, options: MATERIALS, set: set('material') }),
      look.style === 'Clear' ? slider({ label: 'Clarity', value: look.clarity, min: 0, max: 1, step: 0.05, set: set('clarity') }) : '',
      slider({ label: 'Light direction', value: look.sunTurn, min: -180, max: 180, step: 1, unit: '°', set: set('sunTurn') }), slider({ label: 'Light height', value: look.sunHeight, min: 10, max: 90, step: 1, unit: '°', set: set('sunHeight') }),
      slider({ label: 'Light strength', value: look.power, min: 0, max: 1.5, step: 0.05, set: set('power') }), slider({ label: 'Ambient light', value: look.ambient, min: 0, max: 1.2, step: 0.05, set: set('ambient') }),
      toggle({ label: 'Shadows', value: look.shadows, set: set('shadows') })),
    downloads ? block('Picture and video', h('div', { class: 'actions' }, h('button', { class: 'plain', onclick: picture }, 'Save image'), canRecord() ? h('button', { class: 'plain', onclick: record }, recorder ? 'Stop recording' : 'Record video') : ''), ready ? h('button', { class: 'primary wide', style: 'margin-top:8px', onclick: () => offer(...ready) }, 'Save video') : '') : '',
    block('Settings file', h('p', { class: 'note' }, 'Settings from an .aim file work here and in the full app.'),
      h('div', { class: 'actions' }, h('button', { class: 'plain', onclick: () => $('file').click() }, 'Import settings'), downloads ? h('button', { class: 'plain', onclick: save }, 'Save settings') : '')),
    block('About', h('p', { class: 'note' }, 'This edition runs on your device with one solver. The full Python app adds AI forecasts, recorded playback, rendering up to 8K, Python scripts, exports, mixed and heated fluids, and many more particles.')));
  $('pages').scrollTop = keep;
}
function currentScene() { const phases = structuredClone(scene.phases ?? []); if (phases[0]) phases[0].viscosity = viscosityOf(fluid.thickness); return { ...scene, colliders: scene.colliders.map(({ R, ...c }) => c), phases, particles: fluid.particles, params: { ...scene.params, viscosity: 1, gravity: fluid.gravity, surface_tension: fluid.tension ? scene.params.surface_tension || 2 : 0 } }; }
const offer = async (data, ending) => { try { await downloads.save({ filename: (scene.name.replace(/[^\w -]/g, '').trim() || 'fluid') + ending, data }); } catch (e) { if (e?.name !== 'AbortError') toast('The file was not saved', true); } };
const picture = async () => offer(await view.image(), '.png');
let recorder = null;
const videoType = () => ['video/mp4', 'video/webm;codecs=vp9', 'video/webm'].find(t => window.MediaRecorder?.isTypeSupported(t)), canRecord = () => !!videoType() && !!$('view').captureStream;
function record() {                        // what the screen shows, as it happens
  if (recorder) return recorder.stop();
  const type = videoType(), chunks = []; try { recorder = new MediaRecorder(view.canvas.captureStream(30), { mimeType: type, videoBitsPerSecond: 12e6 }); } catch { return toast('This browser cannot record video', true); }
  recorder.ondataavailable = e => e.data.size && chunks.push(e.data); recorder.onstop = () => { recorder = null; ready = [new Blob(chunks, { type }), type.includes('mp4') ? '.mp4' : '.webm']; notice(''); build(); toast('Recording ready. Press Save video'); };
  ready = null; play(true); recorder.start(500); build(); toast('Recording');
}
let ready = null;                          // a finished recording, saved by a press because browsers ask for one
async function save() {
  const { yaw, pitch, distance, target } = view.camera, { style, ...rest } = look;
  const data = writeSettings(currentScene(), { ...rest, style: style === 'Spheres' ? 'Spheres' : 'Surface', method: style === 'Clear' ? 'sdf' : 'cubes', camera: { yaw, pitch, distance, target, moved: !view.fitted } });
  try { await downloads.save({ filename: scene.name.replace(/[^\w -]/g, '') + ' settings.aim', data }); } catch (e) { if (e?.name !== 'AbortError') toast('The file was not saved', true); }
}
async function open(file) {
  try {
    const raw = await readProject(file), l = raw.look ?? {}, c = l.camera; look = cleanLook({ ...l, style: l.style === 'Surface' ? l.method === 'sdf' ? 'Clear' : 'Surface' : 'Spheres' });
    fluid.particles = Math.round(num(raw.scene?.particles, 1000, touch ? 8000 : 12000, fluid.particles)); playing = true; keys(); applyLook(); styles();
    load(raw.scene, Number.isFinite(c?.yaw) && Number.isFinite(c?.pitch) && Math.abs(c.pitch) < 1.56 ? [c.yaw, c.pitch] : null);
    const more = new Set(scene.bodies.map(b => b.phase)).size > 1 || scene.thermal; toast(more ? 'Settings imported. This edition treats everything as one fluid without heat' : 'Settings imported');
  } catch (e) { toast(e.message, true); }
}
const styles = () => radio($('style'), [['Spheres', 'Particles'], ['Surface', 'Surface'], ['Clear', 'Clear water']], look.style, v => { look.style = v; refresh(); build(); });

function theme() { const set = document.documentElement.dataset.theme, dark = set ? set === 'dark' : matchMedia('(prefers-color-scheme: dark)').matches; if (!set && dark) document.documentElement.dataset.theme = 'dark', theme.own = true; view.setTheme(dark); }
async function begin() {
  view = new View($('view')); bindPush(); theme();
  matchMedia('(prefers-color-scheme: dark)').addEventListener('change', () => { if (theme.own || !document.documentElement.dataset.theme) { delete document.documentElement.dataset.theme; theme.own = false; theme(); } });
  new MutationObserver(() => { const dark = document.documentElement.dataset.theme === 'dark'; if (dark !== view.dark) view.setTheme(dark); }).observe(document.documentElement, { attributeFilter: ['data-theme'] });
  scenes = await (await fetch('scenes.json')).json(); worker = new Worker('sim.js'); worker.onmessage = receive; worker.onerror = () => { playing = false; notice('The simulation could not start in this browser'); };
  $('restart').append(icon('reset'), h('span', { class: 'label' }, 'Restart')); $('restart').onclick = () => { playing = true; keys(); restart(); }; $('play').onclick = () => play();
  $('more').append(icon('menu')); $('more').onclick = () => { const wide = document.body.classList.toggle('wide-view'); $('more').setAttribute('aria-pressed', String(!wide)); };
  radio($('drag'), [['orbit', 'Orbit'], ['push', 'Push']], drag, v => { drag = v; $('stage').dataset.drag = v; });
  $('file').onchange = () => { const f = $('file').files[0]; $('file').value = ''; if (f) open(f); };
  addEventListener('keydown', e => { if (e.key === ' ' && !e.target.closest('button, input, select')) { e.preventDefault(); play(); } });
  styles(); keys(); applyLook(); load(scenes[0]); tick();
  try { downloads = await window.claude?.use?.('downloads') ?? null; } catch { downloads = null; } if (downloads) build();
}
begin().catch(e => { notice(e.message); });
