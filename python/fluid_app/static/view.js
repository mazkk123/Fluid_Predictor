// WebGL2 viewer: particles, reconstructed surface, tank, colliders. Draws only when something changed.

const HEAD = `#version 300 es
precision highp float;`;
const POINT_VS = `${HEAD}
layout(location=0) in vec4 a;
uniform mat4 view, proj; uniform vec3 origin, extent; uniform vec2 source, range; uniform float radius, scale;
out float t; out float depth;
void main() {
  vec4 p = view * vec4(origin + a.xyz * extent, 1.);
  gl_Position = proj * p;
  gl_PointSize = max(radius * scale / max(-p.z, 1e-3), 1.5);
  t = clamp((source.x + a.w * source.y - range.x) / max(range.y - range.x, 1e-9), 0., 1.);
  depth = -p.z;
}`;
const POINT_FS = `${HEAD}
in float t; in float depth; uniform sampler2D ramp; uniform vec3 back; uniform vec2 fog; uniform bool lit; out vec4 o;
void main() {
  vec2 q = gl_PointCoord * 2. - 1.; float r = dot(q, q); if (r > 1.) discard;
  vec3 c = texture(ramp, vec2(t * .99609375 + .001953125, .5)).rgb;
  if (lit) {
    vec3 n = vec3(q.x, -q.y, sqrt(1. - r));
    c *= .5 + .55 * max(dot(n, normalize(vec3(.35, .8, .5))), 0.);
    c += .22 * pow(max(dot(n, normalize(vec3(.3, .7, .9))), 0.), 40.);
  }
  o = vec4(mix(c, back, clamp((depth - fog.x) / fog.y, 0., .45)), 1.);
}`;
const MESH_VS = `${HEAD}
layout(location=0) in vec3 p; layout(location=1) in vec3 n; uniform mat4 view, proj, model; out vec3 N, P;
void main() { vec4 q = view * model * vec4(p, 1.); P = q.xyz; N = mat3(view) * mat3(model) * n; gl_Position = proj * q; }`;
const MESH_FS = `${HEAD}
in vec3 N, P; uniform vec4 colour; uniform vec3 up; uniform bool water; out vec4 o;
void main() {
  vec3 n = normalize(N), v = normalize(-P); if (!water && dot(n, v) < 0.) discard; if (dot(n, v) < 0.) n = -n;
  vec3 l = normalize(up + vec3(.4, 0., .6)); float d = max(dot(n, l), 0.);
  vec3 c = colour.rgb * (.45 + .6 * d);
  if (water) {
    float f = pow(1. - max(dot(n, v), 0.), 4.);
    float sky = .5 + .5 * dot(reflect(-v, n), up);
    c = mix(c, vec3(.75, .88, 1.) * (.45 + .6 * sky), .12 + .6 * f) + pow(max(dot(reflect(-l, n), v), 0.), 70.) * .6;
  }
  o = vec4(c, colour.a);
}`;
const LINE_VS = `${HEAD}
layout(location=0) in vec3 p; uniform mat4 view, proj; void main() { gl_Position = proj * view * vec4(p, 1.); }`;
const LINE_FS = `${HEAD}
uniform vec4 colour; out vec4 o; void main() { o = colour; }`;

export const RAMPS = {
  Blue: { dark: ['#0f4a96', '#1b64be', '#338ced', '#84b9f3', '#e4f0fe'], light: ['#a9cff8', '#6aabf1', '#338ced', '#1b64be', '#0e3d7e'] },
  Viridis: ['#440154', '#46327e', '#365c8d', '#277f8e', '#1fa187', '#4ac16d', '#a0da39', '#fde725'],
  Inferno: ['#1b0c41', '#4a0c6b', '#781c6d', '#a52c60', '#cf4446', '#ed6925', '#fb9b06', '#f7d13d', '#fcffa4'],
  'Blue to red': ['#2370cd', '#84b9f3', '#d5d8db', '#ef9293', '#dc3c3d'],
};
export const rgb = h => [1, 3, 5].map(i => parseInt(h.slice(i, i + 2), 16) / 255);
export const stopsOf = (name, dark) => { const r = RAMPS[name] || RAMPS.Blue; return Array.isArray(r) ? r : dark ? r.dark : r.light; };

const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
const unit = a => { const l = Math.hypot(...a) || 1; return a.map(v => v / l); };
export function rotation([a, b, c]) {
  [a, b, c] = [a, b, c].map(v => v * Math.PI / 180);
  const [sa, ca, sb, cb, sc, cc] = [Math.sin(a), Math.cos(a), Math.sin(b), Math.cos(b), Math.sin(c), Math.cos(c)];
  return [[cc * cb, cc * sb * sa - sc * ca, cc * sb * ca + sc * sa], [sc * cb, sc * sb * sa + cc * ca, sc * sb * ca - cc * sa], [-sb, cb * sa, cb * ca]];
}
export const effective = (shape, s) => shape === 'Sphere' ? [s[0], s[0], s[0]] : shape === 'Cylinder' || shape === 'Capsule' ? [s[0], s[1], s[0]] : s;

function outline(shape, size) {      // line segments of a centred shape
  const [x, y, z] = effective(shape, size).map(v => v / 2), out = [], N = 40;
  const arc = (f, a, b, n = N) => { for (let i = 0; i < n; i++) out.push(f(a + (b - a) * i / n), f(a + (b - a) * (i + 1) / n)); };
  const { sin, cos, PI } = Math;
  if (shape === 'Sphere') {
    arc(t => [x * cos(t), x * sin(t), 0], 0, 2 * PI); arc(t => [x * cos(t), 0, x * sin(t)], 0, 2 * PI); arc(t => [0, x * cos(t), x * sin(t)], 0, 2 * PI);
  } else if (shape === 'Cylinder' || shape === 'Capsule') {
    const h = shape === 'Capsule' ? Math.max(y - x, 0) : y;
    for (const e of [-h, h]) arc(t => [x * cos(t), e, x * sin(t)], 0, 2 * PI);
    for (const [a, b] of [[1, 0], [-1, 0], [0, 1], [0, -1]]) out.push([a * x, -h, b * x], [a * x, h, b * x]);
    if (shape === 'Capsule') for (const s of [1, -1]) { arc(t => [x * cos(t), s * (h + x * sin(t)), 0], 0, PI, 20); arc(t => [0, s * (h + x * sin(t)), x * cos(t)], 0, PI, 20); }
  } else for (const a of [-1, 1]) for (const b of [-1, 1]) out.push([-x, a * y, b * z], [x, a * y, b * z], [a * x, -y, b * z], [a * x, y, b * z], [a * x, b * y, -z], [a * x, b * y, z]);
  return out;
}

function solid(shape, size) {        // interleaved position, normal triangles
  const [x, y, z] = effective(shape, size).map(v => v / 2), out = [];
  const quad = (a, b, c, d) => { for (const p of [a, b, c, a, c, d]) out.push(...p[0], ...p[1]); };
  if (shape === 'Box' || shape === 'Cuboid') {
    for (let a = 0; a < 3; a++) for (const s of [-1, 1]) {
      const n = [0, 0, 0]; n[a] = s; const h = [x, y, z], u = (a + 1) % 3, v = (a + 2) % 3;
      const c = (i, j) => { const p = [0, 0, 0]; p[a] = s * h[a]; p[u] = i * h[u]; p[v] = j * h[v]; return [p, n]; };
      quad(c(-1, -1), c(1, -1), c(1, 1), c(-1, 1));
    }
    return out;
  }
  const profile = [], M = 14;        // [radius, height, normal radius, normal height]
  if (shape === 'Cylinder') profile.push([0, -y, 0, -1], [x, -y, 0, -1], [x, -y, 1, 0], [x, y, 1, 0], [x, y, 0, 1], [0, y, 0, 1]);
  else {
    const h = shape === 'Capsule' ? Math.max(y - x, 0) : 0;
    for (let i = 0; i <= M; i++) { const t = -Math.PI / 2 + Math.PI / 2 * i / M; profile.push([x * Math.cos(t), x * Math.sin(t) - h, Math.cos(t), Math.sin(t)]); }
    for (let i = 0; i <= M; i++) { const t = Math.PI / 2 * i / M; profile.push([x * Math.cos(t), x * Math.sin(t) + h, Math.cos(t), Math.sin(t)]); }
  }
  for (let k = 0; k < 36; k++) {
    const at = (p, a) => [[p[0] * Math.cos(a), p[1], p[0] * Math.sin(a)], [p[2] * Math.cos(a), p[3], p[2] * Math.sin(a)]];
    const a0 = k * Math.PI / 18, a1 = (k + 1) * Math.PI / 18;
    for (let i = 0; i + 1 < profile.length; i++) quad(at(profile[i], a0), at(profile[i + 1], a0), at(profile[i + 1], a1), at(profile[i], a1));
  }
  return out;
}

export function decodeFrame(buffer) {
  const u = new Uint32Array(buffer, 0, 16), f = new Float32Array(buffer, 0, 16);
  if (u[0] !== 0x464C5531) throw new Error('Unexpected frame data');
  return { count: u[1], frame: u[2], time: f[4], lo: f[5], hi: f[6], spacing: f[7], origin: [...f.slice(8, 11)], extent: [...f.slice(11, 14)],
    data: new Uint16Array(buffer, 64, u[1] * 4) };
}
export function decodeMesh(buffer) {
  const u = new Uint32Array(buffer, 0, 4);
  return { frame: u[3], vertices: new Float32Array(buffer, 16, u[1] * 6), faces: new Uint32Array(buffer, 16 + u[1] * 24, u[2] * 3) };
}

export class View {
  constructor(canvas) {
    this.canvas = canvas;
    this.camera = { yaw: 0.6, pitch: 0.35, distance: 4, target: [0, 0.5, 0] };
    this.options = { mode: 'Spheres', size: 1, ramp: 'Blue', solid: null, range: [0, 1], palette: null };
    this.shift = 0;                  // pixels covered by the phone sheet
    this.shapes = []; this.lineSets = [];
    this.setTheme(true);
    this.onDraw = () => {};
    this.start();
    canvas.addEventListener('webglcontextlost', e => e.preventDefault());
    canvas.addEventListener('webglcontextrestored', () => { this.start(); this.restore(); });
    new ResizeObserver(() => this.refit()).observe(canvas);
    this.bindPointer();
  }

  start() {
    const gl = this.gl = this.canvas.getContext('webgl2', { antialias: true, alpha: false, powerPreference: 'high-performance', preserveDrawingBuffer: false });
    if (!gl) throw new Error('This browser does not support WebGL 2. On iPhone, iOS 15 or later is needed.');
    const program = (vs, fs) => {
      const p = gl.createProgram();
      for (const [t, s] of [[gl.VERTEX_SHADER, vs], [gl.FRAGMENT_SHADER, fs]]) {
        const sh = gl.createShader(t); gl.shaderSource(sh, s); gl.compileShader(sh);
        if (!gl.getShaderParameter(sh, gl.COMPILE_STATUS) && !gl.isContextLost()) throw new Error(gl.getShaderInfoLog(sh));
        gl.attachShader(p, sh);
      }
      gl.linkProgram(p);
      const u = {}; const n = gl.getProgramParameter(p, gl.ACTIVE_UNIFORMS) || 0;
      for (let i = 0; i < n; i++) { const { name } = gl.getActiveUniform(p, i); u[name] = gl.getUniformLocation(p, name); }
      return { p, u };
    };
    this.points = program(POINT_VS, POINT_FS); this.meshes = program(MESH_VS, MESH_FS); this.lines = program(LINE_VS, LINE_FS);
    const vao = (attributes, index) => {
      const v = gl.createVertexArray(), b = gl.createBuffer(); gl.bindVertexArray(v); gl.bindBuffer(gl.ARRAY_BUFFER, b);
      for (const [i, n, type, norm, stride, off] of attributes) { gl.enableVertexAttribArray(i); gl.vertexAttribPointer(i, n, type, norm, stride, off); }
      const e = index ? gl.createBuffer() : null; if (e) gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, e);
      gl.bindVertexArray(null); return { v, b, e };
    };
    this.cloud = vao([[0, 4, gl.UNSIGNED_SHORT, true, 8, 0]]);
    this.skin = vao([[0, 3, gl.FLOAT, false, 24, 0], [1, 3, gl.FLOAT, false, 24, 12]], true);
    this.solids = vao([[0, 3, gl.FLOAT, false, 24, 0], [1, 3, gl.FLOAT, false, 24, 12]]);
    this.wires = vao([[0, 3, gl.FLOAT, false, 12, 0]]);
    this.texture = gl.createTexture(); this.rampKey = '';
    gl.enable(gl.DEPTH_TEST);
  }
  restore() { const f = this.current, m = this.mesh; if (f) this.setFrame(f); if (m) this.setMesh(m); this.setScene(this.scene); this.dirty(); }

  setTheme(dark) { this.dark = dark; this.back = rgb(dark ? '#0f1317' : '#e9edf1'); this.rampKey = ''; this.scene && this.setScene(this.scene); this.dirty(); }
  setFrame(frame) {
    const { gl } = this; this.current = frame;
    if (frame) { gl.bindBuffer(gl.ARRAY_BUFFER, this.cloud.b); gl.bufferData(gl.ARRAY_BUFFER, frame.data, gl.DYNAMIC_DRAW); }
    this.dirty();
  }
  setMesh(mesh) {
    const { gl } = this; this.mesh = mesh;
    if (mesh) {
      gl.bindVertexArray(this.skin.v); gl.bindBuffer(gl.ARRAY_BUFFER, this.skin.b); gl.bufferData(gl.ARRAY_BUFFER, mesh.vertices, gl.DYNAMIC_DRAW);
      gl.bufferData(gl.ELEMENT_ARRAY_BUFFER, mesh.faces, gl.DYNAMIC_DRAW); gl.bindVertexArray(null);
    }
    this.dirty();
  }
  // scene = { tank, colliders, bodies (setup only), selected, time }
  setScene(scene) {
    this.scene = scene; if (!scene) return;
    const { gl } = this, wire = [], tris = []; this.lineSets = []; this.solidSets = [];
    const add = (pts, colour) => { this.lineSets.push([wire.length / 3, pts.length, colour]); for (const p of pts) wire.push(...p); };
    const place = (pts, c, R) => pts.map(p => R ? [0, 1, 2].map(i => c[i] + dot(R[i], p)) : p.map((v, i) => v + c[i]));
    const ink = this.dark ? [1, 1, 1] : [0, 0, 0], sel = [...rgb(this.dark ? '#338ced' : '#1f6fce'), 1];
    const { tank, time = 0, selected } = scene, size = effective(tank.type, tank.size);
    const y = tank.position[1] - size[1] / 2 - 0.001, step = Math.max(size[0], size[2]) > 6 ? 1 : 0.25, grid = [];
    const R0 = Math.ceil(Math.max(size[0], size[2]) * 1.0 / step), cx = Math.round(tank.position[0] / step) * step, cz = Math.round(tank.position[2] / step) * step;
    for (let i = -R0; i <= R0; i++) grid.push([cx + i * step, y, cz - R0 * step], [cx + i * step, y, cz + R0 * step], [cx - R0 * step, y, cz + i * step], [cx + R0 * step, y, cz + i * step]);
    if (!scene.hideGrid) add(grid, [...ink, .07]);
    if (!scene.hideTank) add(place(outline(tank.type === 'Cuboid' ? 'Box' : tank.type, tank.size), tank.position), selected?.kind === 'tank' ? sel : [...ink, .45]);
    if (!scene.hideColliders) (scene.colliders || []).forEach((c, i) => {
      const w = 2 * Math.PI * c.frequency, at = c.position.map((v, a) => v + c.sway[a] * Math.sin(w * time)), R = rotation(c.rotation), on = selected?.kind === 'collider' && selected.index === i;
      const s = solid(c.shape, c.size), start = tris.length / 6;
      for (let k = 0; k < s.length; k += 6) { const p = s.slice(k, k + 3), n = s.slice(k + 3, k + 6); tris.push(...R.map((r, a) => at[a] + dot(r, p)), ...R.map(r => dot(r, n))); }
      this.solidSets.push([start, s.length / 6, [...rgb('#9aa5b0'), .42]]);
      add(place(outline(c.shape, c.size), at, R), on ? sel : [...ink, .6]);
    });
    (scene.bodies || []).forEach((b, i) => add(place(outline(b.shape, b.size), b.position), selected?.kind === 'body' && selected.index === i ? sel : [...rgb(b.colour), .9]));
    gl.bindBuffer(gl.ARRAY_BUFFER, this.wires.b); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(wire), gl.DYNAMIC_DRAW);
    gl.bindBuffer(gl.ARRAY_BUFFER, this.solids.b); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(tris), gl.DYNAMIC_DRAW);
    this.dirty();
  }

  // the closest distance at which every corner of the tank is inside the uncovered part of the view
  fit(tank, angle) {
    this.fitted = tank; if (angle) [this.camera.yaw, this.camera.pitch] = angle;
    const s = effective(tank.type, tank.size), { right, up, back } = this.basis(), w = this.canvas.clientWidth || 1, h = this.canvas.clientHeight || 1, f = 1 / Math.tan(this.fov / 2);
    const across = 0.88 * w / h / f, along = 0.86 * (1 - this.shift / h) / f; let far = 0.05;
    for (let i = 0; i < 8; i++) {
      const p = s.map((v, a) => (i >> a & 1 ? v : -v) / 2), z = dot(back, p);
      far = Math.max(far, z + Math.abs(dot(right, p)) / across, z + Math.abs(dot(up, p)) / along);
    }
    this.camera.target = [...tank.position]; this.camera.distance = far; this.dirty();
  }
  refit() { if (this.fitted) this.fit(this.fitted); else this.dirty(); }      // until the user moves the camera
  fov = 0.7;
  basis() {
    const { yaw, pitch } = this.camera, back = [Math.sin(yaw) * Math.cos(pitch), Math.sin(pitch), Math.cos(yaw) * Math.cos(pitch)];
    const right = [Math.cos(yaw), 0, -Math.sin(yaw)], up = unit(cross(back, right)); return { back, right, up };
  }
  matrices() {
    const { back, right, up } = this.basis(), { distance, target } = this.camera, eye = target.map((v, i) => v + back[i] * distance);
    const w = this.canvas.clientWidth || 1, h = this.canvas.clientHeight || 1, f = 1 / Math.tan(this.fov / 2), near = Math.max(distance * 0.02, 0.005), far = distance * 4 + 50;
    const view = new Float32Array([right[0], up[0], back[0], 0, right[1], up[1], back[1], 0, right[2], up[2], back[2], 0, -dot(right, eye), -dot(up, eye), -dot(back, eye), 1]);
    const lift = this.shift / h;     // keep the subject centred above the sheet
    const proj = new Float32Array([f * h / w, 0, 0, 0, 0, f, 0, 0, 0, -lift, (far + near) / (near - far), -1, 0, 0, 2 * far * near / (near - far), 0]);
    return { view, proj, up, f };
  }
  project(p) {
    const { view: v, proj: q } = this.matrices(), e = [0, 1, 2].map(i => v[i] * p[0] + v[4 + i] * p[1] + v[8 + i] * p[2] + v[12 + i]);
    return [(q[0] * e[0] / -e[2] + 1) / 2 * this.canvas.clientWidth, (1 - (q[5] * e[1] + q[9] * e[2]) / -e[2]) / 2 * this.canvas.clientHeight];
  }

  ramp() {
    const { gl } = this, o = this.options, stops = o.solid ? [o.solid, o.solid] : o.palette ? (o.palette.length > 1 ? o.palette : [o.palette[0], o.palette[0]]) : stopsOf(o.ramp, this.dark), key = stops.join();
    gl.bindTexture(gl.TEXTURE_2D, this.texture); if (key === this.rampKey) return; this.rampKey = key;
    const px = new Uint8Array(1024), c = stops.map(rgb);
    for (let i = 0; i < 256; i++) { const t = i / 255 * (c.length - 1), a = Math.min(t | 0, c.length - 2); for (let k = 0; k < 3; k++) px[i * 4 + k] = 255 * (c[a][k] + (c[a + 1][k] - c[a][k]) * (t - a)); px[i * 4 + 3] = 255; }
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA, 256, 1, 0, gl.RGBA, gl.UNSIGNED_BYTE, px);
    for (const [k, v] of [[gl.TEXTURE_MIN_FILTER, gl.LINEAR], [gl.TEXTURE_MAG_FILTER, gl.LINEAR], [gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE], [gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE]]) gl.texParameteri(gl.TEXTURE_2D, k, v);
  }

  dirty() { if (!this.pending) { this.pending = true; requestAnimationFrame(() => { this.pending = false; this.draw(); }); } }
  draw() {
    const { gl, canvas } = this; if (gl.isContextLost()) return;
    const ratio = Math.min(devicePixelRatio || 1, 2), w = Math.round(canvas.clientWidth * ratio), h = Math.round(canvas.clientHeight * ratio);
    if (!w || !h) return; if (canvas.width !== w || canvas.height !== h) { canvas.width = w; canvas.height = h; }
    gl.viewport(0, 0, w, h); gl.clearColor(...this.back, 1); gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT); gl.disable(gl.BLEND); gl.depthMask(true);
    const { view, proj, up, f } = this.matrices(), o = this.options, use = P => { gl.useProgram(P.p); gl.uniformMatrix4fv(P.u.view, false, view); gl.uniformMatrix4fv(P.u.proj, false, proj); return P.u; };
    const eyeUp = [view[4], view[5], view[6]], unitM = new Float32Array([1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]);
    if (o.mode === 'Surface' && this.mesh) {
      const u = use(this.meshes); gl.uniformMatrix4fv(u.model, false, unitM); gl.uniform4f(u.colour, ...rgb(o.solid || o.palette?.[0] || '#257de0'), 1); gl.uniform3f(u.up, ...eyeUp); gl.uniform1i(u.water, 1);
      gl.bindVertexArray(this.skin.v); gl.drawElements(gl.TRIANGLES, this.mesh.faces.length, gl.UNSIGNED_INT, 0);
    } else if (this.current?.count) {
      const c = this.current, u = use(this.points), dots = o.mode === 'Dots';
      gl.uniform3f(u.origin, ...c.origin); gl.uniform3f(u.extent, ...c.extent); gl.uniform2f(u.source, c.lo, c.hi - c.lo); gl.uniform2f(u.range, ...o.range);
      gl.uniform1f(u.radius, c.spacing * (dots ? .22 : .62) * o.size); gl.uniform1f(u.scale, f * h); gl.uniform1i(u.lit, dots ? 0 : 1);
      gl.uniform3f(u.back, ...this.back); gl.uniform2f(u.fog, this.camera.distance, this.camera.distance * 1.4); this.ramp();
      gl.bindVertexArray(this.cloud.v); gl.drawArrays(gl.POINTS, 0, c.count);
    }
    gl.enable(gl.BLEND); gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA);
    if (this.scene) {
      let u = use(this.lines); gl.bindVertexArray(this.wires.v); gl.depthMask(false);
      for (const [a, n, c] of this.lineSets) { gl.uniform4f(u.colour, ...c); gl.drawArrays(gl.LINES, a, n); }
      u = use(this.meshes); gl.uniformMatrix4fv(u.model, false, unitM); gl.uniform3f(u.up, ...eyeUp); gl.uniform1i(u.water, 0); gl.bindVertexArray(this.solids.v);
      for (const [a, n, c] of this.solidSets) { gl.uniform4f(u.colour, ...c); gl.drawArrays(gl.TRIANGLES, a, n); }
    }
    gl.depthMask(true); gl.bindVertexArray(null); this.onDraw();
  }
  image() { this.draw(); return new Promise(r => this.canvas.toBlob(r, 'image/png')); }

  bindPointer() {
    const el = this.canvas, active = new Map(), cam = this.camera; let last = null;
    const pan = (dx, dy) => { const { right, up } = this.basis(), k = 2 * cam.distance * Math.tan(this.fov / 2) / el.clientHeight; cam.target = cam.target.map((v, i) => v - right[i] * dx * k + up[i] * dy * k); };
    const zoom = k => { this.fitted = null; cam.distance = Math.min(Math.max(cam.distance * k, 0.05), 200); };
    const orbit = (dx, dy) => { this.fitted = null; cam.yaw -= dx * 0.008; cam.pitch = Math.min(Math.max(cam.pitch + dy * 0.008, -1.55), 1.55); };
    const pair = () => { const [a, b] = [...active.values()]; return { x: (a.x + b.x) / 2, y: (a.y + b.y) / 2, d: Math.hypot(a.x - b.x, a.y - b.y) }; };
    el.addEventListener('pointerdown', e => { el.setPointerCapture(e.pointerId); active.set(e.pointerId, { x: e.clientX, y: e.clientY, pan: e.button > 0 || e.shiftKey }); last = active.size === 2 ? pair() : null; });
    el.addEventListener('pointermove', e => {
      const p = active.get(e.pointerId); if (!p) return; const dx = e.clientX - p.x, dy = e.clientY - p.y; p.x = e.clientX; p.y = e.clientY;
      if (active.size === 1) p.pan ? pan(dx, dy) : orbit(dx, dy);
      else if (active.size === 2) { const q = pair(); if (last) { pan(q.x - last.x, q.y - last.y); zoom(last.d / Math.max(q.d, 1)); } last = q; }
      this.fitted = null; this.dirty();
    });
    for (const t of ['pointerup', 'pointercancel']) el.addEventListener(t, e => { active.delete(e.pointerId); last = null; });
    el.addEventListener('wheel', e => { e.preventDefault(); zoom(Math.exp(Math.min(Math.max(e.deltaY, -80), 80) * 0.0025)); this.dirty(); }, { passive: false });
    el.addEventListener('contextmenu', e => e.preventDefault());
    el.addEventListener('keydown', e => {
      const k = { ArrowLeft: [-20, 0], ArrowRight: [20, 0], ArrowUp: [0, -20], ArrowDown: [0, 20] }[e.key];
      if (k && e.shiftKey) { orbit(...k); e.preventDefault(); e.stopPropagation(); this.dirty(); } else if (e.key === '+' || e.key === '=') { zoom(.9); this.dirty(); } else if (e.key === '-') { zoom(1.1); this.dirty(); }
    });
  }
}
