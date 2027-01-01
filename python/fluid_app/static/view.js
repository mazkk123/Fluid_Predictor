// WebGL2 viewer: particles, reconstructed surface, tank, colliders. Draws only when something changed.

const HEAD = `#version 300 es
precision highp float;`;
// Light shared by every surface, in world space. Units: 0 ramp, 1 shadow map, 2 distance field.
const LIGHT = `
precision highp sampler2DShadow;
uniform vec3 sun, eye, skyTop, skyLow; uniform float power, ambient, bias; uniform int material; uniform bool shadows;
uniform sampler2DShadow shadowMap; uniform mat4 lightMat;
vec3 sky(vec3 d) {
  float s = max(dot(d, sun), 0.);
  return mix(skyLow, skyTop, smoothstep(-.25, .9, d.y)) + power * (.18 * pow(s, 10.) + 2.5 * smoothstep(.990, .997, s));
}
float mapped(vec3 p, vec3 n) {
  if (!shadows) return 1.;
  vec3 c = (lightMat * vec4(p + n * bias, 1.)).xyz * .5 + .5;
  if (any(lessThan(c, vec3(.002))) || any(greaterThan(c, vec3(.998)))) return 1.;
  float s = 0., e = 1.3 / float(textureSize(shadowMap, 0).x);
  for (int i = -1; i <= 1; i++) for (int j = -1; j <= 1; j++) s += texture(shadowMap, vec3(c.xy + vec2(i, j) * e, c.z));
  return s / 9.;
}
// 0 water, 1 glossy, 2 matte, 3 metal
vec3 lit(vec3 base, vec3 n, vec3 v, float open, float ao, int m) {
  float d = power * max(dot(n, sun), 0.) * open, shine = max(dot(n, normalize(sun + v)), 0.), f = pow(1. - max(dot(n, v), 0.), 5.);
  vec3 r = reflect(-v, n), body = base * (ambient * (.8 + .2 * n.y) * ao + d);
  if (m == 2) return body;
  if (m == 3) return base * (.25 * ambient * ao + .3 * d) + mix(base, vec3(1.), f) * sky(r) * (.25 + .75 * ao) * (.45 + .55 * open);
  if (m == 1) return body + .32 * power * open * pow(shine, 45.) + (.03 + .35 * f) * sky(r) * ao;
  return mix(body * mix(vec3(.62, .74, .86), vec3(1.), .5 + .5 * n.y) + base * .05 * power, sky(r) * (.3 + .7 * ao), .07 + .8 * f) + .8 * power * open * pow(shine, 160.);
}`;
const POINT_VS = `${HEAD}
layout(location=0) in vec4 a; layout(location=1) in vec3 own;
uniform mat4 view, proj; uniform vec3 origin, extent; uniform vec2 source, range; uniform float radius, scale;
out float t; out float depth; out vec3 centre, paint;
void main() {
  paint = own;
  centre = origin + a.xyz * extent; vec4 p = view * vec4(centre, 1.);
  gl_Position = proj * p;
  gl_PointSize = max(radius * scale / max(-p.z, 1e-3), 1.5);
  t = clamp((source.x + a.w * source.y - range.x) / max(range.y - range.x, 1e-9), 0., 1.);
  depth = -p.z;
}`;
const POINT_FS = `${HEAD}${LIGHT}
in float t; in float depth; in vec3 centre, paint; uniform bool painted; uniform mat4 view; uniform float radius; uniform sampler2D ramp; uniform vec3 back; uniform vec2 fog; uniform bool ball; out vec4 o;
void main() {
  vec2 q = gl_PointCoord * 2. - 1.; float r = dot(q, q); if (r > 1.) discard;
  vec3 c = painted ? paint : texture(ramp, vec2(t * .99609375 + .001953125, .5)).rgb;
  if (ball) {
    vec3 n = vec3(q.x, -q.y, sqrt(1. - r)) * mat3(view), p = centre + n * radius;
    c = lit(c, n, normalize(eye - p), mapped(p, n), 1., max(material, 1));
  }
  o = vec4(mix(c, back, clamp((depth - fog.x) / fog.y, 0., .45)), 1.);
}`;
const MESH_VS = `${HEAD}
layout(location=0) in vec3 p; layout(location=1) in vec3 n; layout(location=2) in float open; uniform mat4 view, proj; out vec3 N, P; out float A;
void main() { P = p; N = n; A = open; gl_Position = proj * view * vec4(p, 1.); }`;
// colours of several fluids, on a coarse grid
const TINT = `
precision highp sampler3D;
uniform sampler3D tint; uniform vec3 tintLo; uniform float tintCell; uniform bool tinted;
vec3 tone(vec3 p, vec3 plain) { return tinted ? texture(tint, ((p - tintLo) / tintCell + .5) / vec3(textureSize(tint, 0))).rgb : plain; }`;
const MESH_FS = `${HEAD}${LIGHT}${TINT}
in vec3 N, P; in float A; uniform vec4 colour; uniform bool fluid; uniform float ao; out vec4 o;
void main() {
  vec3 n = normalize(N), v = normalize(eye - P);
  if (!fluid) { if (dot(n, v) < 0.) discard; o = vec4(lit(colour.rgb, n, v, 1., 1., 2), colour.a); return; }
  if (dot(n, v) < 0.) n = normalize(n - 1.02 * dot(n, v) * v);
  o = vec4(lit(tone(P, colour.rgb), n, v, mapped(P, n), mix(1., A, ao), material), colour.a);
}`;
// depth as seen from the sun
const CAST_POINT_VS = `${HEAD}
layout(location=0) in vec4 a; uniform mat4 lightMat; uniform vec3 origin, extent; uniform float size;
void main() { gl_Position = lightMat * vec4(origin + a.xyz * extent, 1.); gl_PointSize = max(size, 1.5); }`;
const CAST_POINT_FS = `${HEAD}
void main() { vec2 q = gl_PointCoord * 2. - 1.; if (dot(q, q) > 1.) discard; }`;
const CAST_MESH_VS = `${HEAD}
layout(location=0) in vec3 p; uniform mat4 lightMat; void main() { gl_Position = lightMat * vec4(p, 1.); }`;
const CAST_MESH_FS = `${HEAD}
void main() {}`;
// distance field of the fluid, and marching through it
const FIELD = `
precision highp sampler3D;
uniform sampler3D field; uniform vec3 lo, top; uniform float cell;
float dist(vec3 p) { return texture(field, ((p - lo) / cell + .5) / vec3(textureSize(field, 0))).r * cell; }
vec2 span(vec3 p, vec3 d) { vec3 a = (lo - p) / d, b = (top - p) / d, n = min(a, b), f = max(a, b); return vec2(max(max(n.x, n.y), n.z), min(min(f.x, f.y), f.z)); }
float sunlight(vec3 p) {
  if (!shadows) return 1.;
  vec2 s = span(p, sun); float t = max(s.x, 1.5 * cell), open = 1.;
  for (int i = 0; i < 40 && t < s.y; i++) { float d = dist(p + sun * t); open = min(open, .5 + 6. * d / t); if (open <= 0.) return 0.; t += max(d, .7 * cell); }
  return clamp(open, 0., 1.);
}`;
const FLOOR_VS = `${HEAD}
layout(location=0) in vec3 p; uniform mat4 view, proj; out vec3 P; void main() { P = p; gl_Position = proj * view * vec4(p, 1.); }`;
const FLOOR_FS = `${HEAD}${LIGHT}${FIELD}
in vec3 P; uniform bool marched, night; uniform vec4 disc; out vec4 o;
void main() {
  float s = marched ? sunlight(P) : mapped(P, vec3(0., 1., 0.)), fade = 1. - smoothstep(.55, 1., length(P - disc.xyz) / disc.w);
  o = night ? vec4(1., 1., 1., (.02 + .98 * s) * fade * fade * min(.2 * power, .25)) : vec4(0., 0., 0., (1. - s) * fade * min(.6 * power, .5));
}`;
const RAY_VS = `${HEAD}
out vec2 q; void main() { q = vec2(gl_VertexID == 1 ? 3. : -1., gl_VertexID == 2 ? 3. : -1.); gl_Position = vec4(q, 0., 1.); }`;
const RAY_FS = `${HEAD}${LIGHT}${FIELD}${TINT}
in vec2 q; uniform vec3 right, up, back, paper, ink; uniform vec4 lens; uniform vec2 zed; uniform vec4 colour; uniform float ao, clarity, floorY, grid, reach; uniform bool night; uniform vec4 disc;
uniform int solids; uniform vec4 solidAt[8]; uniform vec3 solidSize[8]; uniform mat3 solidTurn[8]; out vec4 o;
float shape(int i, vec3 p) {
  p = (p - solidAt[i].xyz) * solidTurn[i]; vec3 s = solidSize[i] * .5; float k = solidAt[i].w;
  if (k < .5) { vec3 d = abs(p) - s; return length(max(d, 0.)) + min(max(d.x, max(d.y, d.z)), 0.); }
  if (k < 1.5) return length(p) - s.x;
  if (k < 2.5) { vec2 d = vec2(length(p.xz) - s.x, abs(p.y) - s.y); return length(max(d, 0.)) + min(max(d.x, d.y), 0.); }
  p.y -= clamp(p.y, -max(s.y - s.x, 0.), max(s.y - s.x, 0.)); return length(p) - s.x;
}
float solid(vec3 p) { float d = 1e6; for (int i = 0; i < solids; i++) d = min(d, shape(i, p)); return d; }
float seen;
// what lies behind the water, and how far away: colliders, the floor with its grid, or the backdrop
vec3 behind(vec3 p, vec3 d) {
  float t = 0.; seen = 1e6;
  if (solids > 0) for (int i = 0; i < 36 && t < reach * 2.; i++) {
    float s = solid(p + d * t);
    if (s < .001 * reach) { seen = t; vec3 h = p + d * t; vec2 e = vec2(.002 * reach, 0.);
      vec3 n = normalize(vec3(solid(h + e.xyy) - solid(h - e.xyy), solid(h + e.yxy) - solid(h - e.yxy), solid(h + e.yyx) - solid(h - e.yyx))); return lit(vec3(.62, .66, .7), n, -d, 1., 1., 2); }
    t += s;
  }
  if (d.y < -.01) {
    vec3 h = p + d * (floorY - p.y) / d.y; vec2 g = abs(fract(h.xz / grid + .5) - .5) * grid;
    float far = exp(-length(h - p) / reach * .7), line = 1. - smoothstep(.0, .012 * reach, min(g.x, g.y));
    float open = sunlight(h), pool = 1. - smoothstep(.55, 1., length(h - disc.xyz) / disc.w); seen = length(h - p);
    vec3 ground = night ? paper + pool * pool * open * min(.2 * power, .25) : paper * (1. - (1. - open) * pool * min(.6 * power, .5));
    return mix(paper, mix(ground, ink, .16 * line), far);
  }
  return paper;
}
void main() {
  vec3 ray = right * q.x * lens.x + up * (q.y - lens.z) * lens.y - back; float len = length(ray); ray /= len;
  vec2 s = span(eye, ray); float t = max(s.x, 0.) + 1e-4, prev = 1., last = t; if (s.y <= t) discard;
  bool hit = false;
  for (int i = 0; i < 160 && t < s.y; i++) {
    float d = dist(eye + ray * t);
    if (d < 0.) { t = i == 0 ? t : mix(last, t, prev / (prev - d)); hit = true; break; }
    prev = d; last = t; t += max(d * .95, .3 * cell);
  }
  if (!hit) discard;
  vec3 p = eye + ray * t, n; vec2 e = vec2(cell, 0.);
  n = normalize(vec3(dist(p + e.xyy) - dist(p - e.xyy), dist(p + e.yxy) - dist(p - e.yxy), dist(p + e.yyx) - dist(p - e.yyx)) + 1e-9);
  if (dot(n, ray) > 0.) n = normalize(n - 1.02 * dot(n, ray) * ray);
  float shut = 0., w = 1.; for (int i = 1; i <= 5; i++) { float k = float(i) * .8 * cell; shut += w * max(k - dist(p + n * k), 0.); w *= .7; }
  float open = sunlight(p + n * cell), dark = mix(1., clamp(1. - .3 * shut / cell, 0., 1.), ao);
  vec3 dye = tone(p, colour.rgb), c = lit(dye, n, -ray, open, dark, material);
  if (material == 0 && clarity > 0.) {
    // bend into the water, measure how much of it the ray crosses, then look at what is behind
    vec3 r = refract(ray, n, .75), h = p - n * cell * .5, scene = behind(h, r), sum = dye * 1e-4; float thick = 0., k;
    for (float t = 0.; t < seen; t += k) { vec3 g = h + r * t; if (any(lessThan(g, lo)) || any(greaterThan(g, top))) break; float d = dist(g); k = max(abs(d) * .95, .5 * cell); d = k * smoothstep(.5, -.5, d / cell); thick += d; if (tinted) sum += d * tone(g, dye); }
    if (tinted) dye = sum / (thick + 1e-4);
    float x = thick / reach * mix(14., 1.6, clarity), f = .02 + .8 * pow(1. - max(dot(n, -ray), 0.), 5.);
    vec3 body = dye * (ambient + .5 * power * (.4 + .6 * open)), through = scene * exp(-(1.05 - dye) * x * 1.6);
    vec3 glass = mix(through, body, 1. - exp(-x * .8));
    float shine = pow(max(dot(n, normalize(sun - ray)), 0.), 220.);
    glass = mix(glass, sky(reflect(ray, n)) * (.35 + .65 * dark), f) + 1.1 * power * open * shine;
    c = mix(c, glass, smoothstep(0., .15, clarity));
  }
  o = vec4(c, 1.); float z = t / len; gl_FragDepth = clamp((-zed.x * z + zed.y) / z * .5 + .5, 0., 1.);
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
    data: new Uint16Array(buffer, 64, u[1] * 4), colour: u[3] & 1 ? new Uint8Array(buffer, 64 + 8 * u[1], 4 * u[1]) : null };
}
function decodeTint(buffer, at) {           // what follows a surface when there are several fluids
  if (buffer.byteLength < at + 32) return null; const u = new Uint32Array(buffer, at, 8), f = new Float32Array(buffer, at, 8);
  return { size: [...u.slice(0, 3)], lo: [...f.slice(3, 6)], cell: f[6], data: new Uint8Array(buffer, at + 32, 4 * u[0] * u[1] * u[2]) };
}
export function decodeMesh(buffer) {
  const u = new Uint32Array(buffer, 0, 4);
  return { frame: u[3], vertices: new Float32Array(buffer, 16, u[1] * 7), faces: new Uint32Array(buffer, 16 + u[1] * 28, u[2] * 3), tint: decodeTint(buffer, 16 + u[1] * 28 + u[2] * 12) };
}
export function decodeField(buffer) {
  const u = new Uint32Array(buffer, 0, 16), f = new Float32Array(buffer, 0, 16);
  if (u[0] !== 0x464C5531) throw new Error('Unexpected surface data');
  return { size: [u[1], u[2], u[3]], frame: u[4], lo: [...f.slice(5, 8)], cell: f[8], data: new Uint16Array(buffer, 64, u[1] * u[2] * u[3]), tint: decodeTint(buffer, 64 + Math.ceil(u[1] * u[2] * u[3] / 2) * 4) };
}

export class View {
  // fixed = { width, height, alpha, shadow } draws at that many pixels whatever the page does, for pictures
  constructor(canvas, fixed = null) {
    this.canvas = canvas; this.fixed = fixed;
    this.camera = { yaw: 0.6, pitch: 0.35, distance: 4, target: [0, 0.5, 0] };
    this.options = { mode: 'Spheres', size: 1, ramp: 'Blue', solid: null, range: [0, 1], palette: null, light: { turn: -40, height: 50, power: .65, ambient: .5, shadows: true, ao: .8, material: 'Water', clarity: .6 } };
    this.shift = 0;                  // pixels covered by the phone sheet
    this.shapes = []; this.lineSets = [];
    this.setTheme(true);
    this.onDraw = () => {};
    this.start();
    canvas.addEventListener('webglcontextlost', e => e.preventDefault());
    canvas.addEventListener('webglcontextrestored', () => { this.start(); this.restore(); });
    if (fixed) return;
    new ResizeObserver(() => this.refit()).observe(canvas);
    this.bindPointer();
  }
  get width() { return this.fixed?.width ?? (this.canvas.clientWidth || 1); }
  get height() { return this.fixed?.height ?? (this.canvas.clientHeight || 1); }
  close() { this.closed = true; this.gl.getExtension('WEBGL_lose_context')?.loseContext(); }

  start() {
    const gl = this.gl = this.canvas.getContext('webgl2', { antialias: true, alpha: !!this.fixed?.alpha, powerPreference: 'high-performance', preserveDrawingBuffer: !!this.fixed });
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
      for (let i = 0; i < n; i++) { const name = gl.getActiveUniform(p, i).name.replace('[0]', ''); u[name] = gl.getUniformLocation(p, name); }
      gl.useProgram(p); for (const [name, unit] of [['ramp', 0], ['shadowMap', 1], ['field', 2], ['tint', 3]]) if (u[name]) gl.uniform1i(u[name], unit);
      return { p, u };
    };
    this.points = program(POINT_VS, POINT_FS); this.meshes = program(MESH_VS, MESH_FS); this.lines = program(LINE_VS, LINE_FS);
    this.castPoints = program(CAST_POINT_VS, CAST_POINT_FS); this.castMesh = program(CAST_MESH_VS, CAST_MESH_FS); this.ground = program(FLOOR_VS, FLOOR_FS); this.ray = null; this.program = program;
    const vao = (attributes, index) => {
      const v = gl.createVertexArray(), b = gl.createBuffer(); gl.bindVertexArray(v); gl.bindBuffer(gl.ARRAY_BUFFER, b);
      for (const [i, n, type, norm, stride, off] of attributes) { gl.enableVertexAttribArray(i); gl.vertexAttribPointer(i, n, type, norm, stride, off); }
      const e = index ? gl.createBuffer() : null; if (e) gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, e);
      gl.bindVertexArray(null); return { v, b, e };
    };
    this.cloud = vao([[0, 4, gl.UNSIGNED_SHORT, true, 8, 0]]);
    this.paint = gl.createBuffer(); gl.bindVertexArray(this.cloud.v); gl.bindBuffer(gl.ARRAY_BUFFER, this.paint); gl.vertexAttribPointer(1, 3, gl.UNSIGNED_BYTE, true, 4, 0); gl.bindVertexArray(null);
    this.skin = vao([[0, 3, gl.FLOAT, false, 28, 0], [1, 3, gl.FLOAT, false, 28, 12], [2, 1, gl.FLOAT, false, 28, 24]], true);
    this.solids = vao([[0, 3, gl.FLOAT, false, 24, 0], [1, 3, gl.FLOAT, false, 24, 12]]);
    this.wires = vao([[0, 3, gl.FLOAT, false, 12, 0]]);
    this.floor = vao([[0, 3, gl.FLOAT, false, 12, 0]]); this.empty = gl.createVertexArray(); gl.vertexAttrib1f(2, 1);
    this.texture = gl.createTexture(); this.rampKey = '';
    // the sun's depth buffer, compared in hardware for soft edges
    const S = this.shadowSize = this.fixed ? Math.min(this.fixed.shadow, gl.getParameter(gl.MAX_TEXTURE_SIZE)) : matchMedia('(pointer: coarse)').matches ? 1024 : 2048; this.shadowTexture = gl.createTexture(); gl.activeTexture(gl.TEXTURE1); gl.bindTexture(gl.TEXTURE_2D, this.shadowTexture);
    gl.texStorage2D(gl.TEXTURE_2D, 1, gl.DEPTH_COMPONENT24, S, S);
    for (const [k, q] of [[gl.TEXTURE_MIN_FILTER, gl.LINEAR], [gl.TEXTURE_MAG_FILTER, gl.LINEAR], [gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE], [gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE], [gl.TEXTURE_COMPARE_MODE, gl.COMPARE_REF_TO_TEXTURE], [gl.TEXTURE_COMPARE_FUNC, gl.LEQUAL]]) gl.texParameteri(gl.TEXTURE_2D, k, q);
    this.shadowBuffer = gl.createFramebuffer(); gl.bindFramebuffer(gl.FRAMEBUFFER, this.shadowBuffer); gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.DEPTH_ATTACHMENT, gl.TEXTURE_2D, this.shadowTexture, 0);
    gl.drawBuffers([gl.NONE]); gl.readBuffer(gl.NONE); gl.bindFramebuffer(gl.FRAMEBUFFER, null);
    this.tintTexture = gl.createTexture(); gl.activeTexture(gl.TEXTURE3); gl.bindTexture(gl.TEXTURE_3D, this.tintTexture);
    for (const [k, q] of [[gl.TEXTURE_MIN_FILTER, gl.LINEAR], [gl.TEXTURE_MAG_FILTER, gl.LINEAR], [gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE], [gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE], [gl.TEXTURE_WRAP_R, gl.CLAMP_TO_EDGE]]) gl.texParameteri(gl.TEXTURE_3D, k, q);
    gl.texImage3D(gl.TEXTURE_3D, 0, gl.RGBA8, 1, 1, 1, 0, gl.RGBA, gl.UNSIGNED_BYTE, new Uint8Array(4)); this.tint = null;
    this.fieldTexture = gl.createTexture(); this.fieldSize = ''; gl.activeTexture(gl.TEXTURE2); gl.bindTexture(gl.TEXTURE_3D, this.fieldTexture);
    for (const [k, q] of [[gl.TEXTURE_MIN_FILTER, gl.LINEAR], [gl.TEXTURE_MAG_FILTER, gl.LINEAR], [gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE], [gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE], [gl.TEXTURE_WRAP_R, gl.CLAMP_TO_EDGE]]) gl.texParameteri(gl.TEXTURE_3D, k, q);
    this.upload([1, 1, 1], new Uint16Array(1)); gl.activeTexture(gl.TEXTURE0); this.shadowKey = null;
    gl.enable(gl.DEPTH_TEST);
  }
  upload([w, h, d], data) {
    const { gl } = this, key = [w, h, d].join(); gl.activeTexture(gl.TEXTURE2); gl.bindTexture(gl.TEXTURE_3D, this.fieldTexture); gl.pixelStorei(gl.UNPACK_ALIGNMENT, 2);
    if (key === this.fieldSize) gl.texSubImage3D(gl.TEXTURE_3D, 0, 0, 0, 0, w, h, d, gl.RED, gl.HALF_FLOAT, data);
    else gl.texImage3D(gl.TEXTURE_3D, 0, gl.R16F, w, h, d, 0, gl.RED, gl.HALF_FLOAT, data);
    this.fieldSize = key; gl.pixelStorei(gl.UNPACK_ALIGNMENT, 4); gl.activeTexture(gl.TEXTURE0);
  }
  setTint(tint) {
    this.tint = tint ?? null; if (!tint) return; const { gl } = this;
    gl.activeTexture(gl.TEXTURE3); gl.bindTexture(gl.TEXTURE_3D, this.tintTexture); gl.texImage3D(gl.TEXTURE_3D, 0, gl.RGBA8, ...tint.size, 0, gl.RGBA, gl.UNSIGNED_BYTE, tint.data); gl.activeTexture(gl.TEXTURE0);
  }
  setField(field) {
    if (field) { this.ray ??= this.program(RAY_VS, RAY_FS); this.upload(field.size, field.data); this.setTint(field.tint); this.mesh = null; }     // compiled on first use
    this.field = field; this.dirty();
  }
  restore() { const f = this.current, m = this.mesh, d = this.field; if (f) this.setFrame(f); if (m) this.setMesh(m); if (d) this.setField(d); this.setScene(this.scene); this.dirty(); }

  setTheme(dark) { this.dark = dark; this.back = rgb(dark ? '#0f1317' : '#e9edf1'); this.rampKey = ''; this.scene && this.setScene(this.scene); this.dirty(); }
  setFrame(frame) {
    const { gl } = this; this.current = frame; this.shadowKey = null;
    if (frame) { gl.bindBuffer(gl.ARRAY_BUFFER, this.cloud.b); gl.bufferData(gl.ARRAY_BUFFER, frame.data, gl.DYNAMIC_DRAW); this.setColours(frame.colour); }
    this.dirty();
  }
  setColours(colour) {                      // one for each particle, used instead of the colour map
    const { gl } = this; gl.bindVertexArray(this.cloud.v);
    if (colour) { gl.bindBuffer(gl.ARRAY_BUFFER, this.paint); gl.bufferData(gl.ARRAY_BUFFER, colour, gl.DYNAMIC_DRAW); gl.enableVertexAttribArray(1); } else gl.disableVertexAttribArray(1);
    gl.bindVertexArray(null);
  }
  setMesh(mesh) {
    const { gl } = this; this.mesh = mesh; this.field = null; this.shadowKey = null;
    if (mesh) {
      this.setTint(mesh.tint);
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
    this.span = { y, step, r: R0 * step, centre: [...tank.position], radius: Math.hypot(...size) / 2 }; this.shadowKey = null;
    const q = this.span.r, [a, , b] = tank.position; gl.bindBuffer(gl.ARRAY_BUFFER, this.floor.b);
    gl.bufferData(gl.ARRAY_BUFFER, new Float32Array([a - q, y, b - q, a + q, y, b - q, a - q, y, b + q, a + q, y, b + q]), gl.DYNAMIC_DRAW); this.blocks = [];
    if (!scene.hideTank) add(place(outline(tank.type === 'Cuboid' ? 'Box' : tank.type, tank.size), tank.position), selected?.kind === 'tank' ? sel : [...ink, .45]);
    if (!scene.hideColliders) (scene.colliders || []).forEach((c, i) => {
      const w = 2 * Math.PI * c.frequency, at = c.position.map((v, a) => v + c.sway[a] * Math.sin(w * time)), R = rotation(c.rotation), on = selected?.kind === 'collider' && selected.index === i;
      this.blocks.push({ kind: { Box: 0, Sphere: 1, Cylinder: 2, Capsule: 3 }[c.shape] ?? 0, at, size: effective(c.shape, c.size), R });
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
    const s = effective(tank.type, tank.size), { right, up, back } = this.basis(), w = this.width, h = this.height, f = 1 / Math.tan(this.fov / 2);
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
    const w = this.width, h = this.height, f = 1 / Math.tan(this.fov / 2), near = Math.max(distance * 0.02, 0.005), far = distance * 4 + 50;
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

  dirty() { if (!this.pending && !this.fixed) { this.pending = true; requestAnimationFrame(() => { this.pending = false; this.draw(); }); } }
  sunlight() {                       // direction to the sun and the matrix of its shadow map
    const l = this.options.light, a = l.turn * Math.PI / 180, e = Math.max(l.height, 5) * Math.PI / 180, z = [Math.sin(a) * Math.cos(e), Math.sin(e), Math.cos(a) * Math.cos(e)];
    const x = [Math.cos(a), 0, -Math.sin(a)], y = cross(z, x), { centre: c, radius: R } = this.span;
    return { sun: z, matrix: new Float32Array([x[0] / R, y[0] / R, -z[0] / R, 0, x[1] / R, y[1] / R, -z[1] / R, 0, x[2] / R, y[2] / R, -z[2] / R, 0, -dot(x, c) / R, -dot(y, c) / R, dot(z, c) / R, 1]) };
  }
  castShadows(matrix, surface) {
    const { gl } = this, o = this.options, key = [matrix.join(), surface, o.size, o.mode].join(); if (key === this.shadowKey) return; this.shadowKey = key;
    gl.bindFramebuffer(gl.FRAMEBUFFER, this.shadowBuffer); gl.viewport(0, 0, this.shadowSize, this.shadowSize); gl.clear(gl.DEPTH_BUFFER_BIT);
    if (surface) { gl.useProgram(this.castMesh.p); gl.uniformMatrix4fv(this.castMesh.u.lightMat, false, matrix); gl.bindVertexArray(this.skin.v); gl.drawElements(gl.TRIANGLES, this.mesh.faces.length, gl.UNSIGNED_INT, 0); }
    else if (this.current?.count) {
      const c = this.current, u = this.castPoints.u; gl.useProgram(this.castPoints.p); gl.uniformMatrix4fv(u.lightMat, false, matrix); gl.uniform3f(u.origin, ...c.origin); gl.uniform3f(u.extent, ...c.extent);
      gl.uniform1f(u.size, c.spacing * (o.mode === 'Dots' ? .22 : .62) * o.size / this.span.radius * this.shadowSize); gl.bindVertexArray(this.cloud.v); gl.drawArrays(gl.POINTS, 0, c.count);
    }
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
  }
  hurry() { this.quickUntil = performance.now() + 200; clearTimeout(this.settle); this.settle = setTimeout(() => this.dirty(), 220); }     // coarser ray marching while things move
  draw() {
    const { gl, canvas, fixed } = this; if (gl.isContextLost()) return;
    const o = this.options, L = o.light, marched = o.mode === 'Surface' && !!this.field, surface = o.mode === 'Surface' && !!this.mesh && !marched, quick = marched && performance.now() < (this.quickUntil || 0);
    const ratio = fixed ? 1 : Math.min(devicePixelRatio || 1, quick ? 1 : marched ? 1.5 : 2), w = Math.round(fixed ? fixed.width : canvas.clientWidth * ratio), h = Math.round(fixed ? fixed.height : canvas.clientHeight * ratio);
    if (!w || !h) return; if (canvas.width !== w || canvas.height !== h) { canvas.width = w; canvas.height = h; }
    gl.disable(gl.BLEND); gl.depthMask(true); this.span ??= { y: 0, step: .25, r: 1, centre: [0, 0, 0], radius: 1 };
    const { sun, matrix } = this.sunlight(); if (L.shadows && !marched) this.castShadows(matrix, surface);
    gl.viewport(0, 0, w, h); gl.clearColor(...(fixed?.alpha ? [0, 0, 0, 0] : [...this.back, 1])); gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
    const { view, proj, f } = this.matrices(), { right, up, back } = this.basis(), eye = this.camera.target.map((q, i) => q + back[i] * this.camera.distance);
    const spacing = this.current?.spacing || this.span.radius / 40, fluid = rgb(o.solid || o.palette?.[0] || '#257de0'), material = Math.max(['Water', 'Glossy', 'Matte', 'Metal'].indexOf(L.material), 0);
    const use = P => {
      const u = P.u; gl.useProgram(P.p); gl.uniformMatrix4fv(u.view, false, view); gl.uniformMatrix4fv(u.proj, false, proj);
      if (u.sun || u.shadows) {
        gl.uniform3f(u.sun, ...sun); gl.uniform3f(u.eye, ...eye); gl.uniform3f(u.skyTop, ...(this.dark ? [.42, .56, .74] : [.84, .92, 1])); gl.uniform3f(u.skyLow, ...(this.dark ? [.07, .09, .12] : [.60, .66, .72]));
        gl.uniform1f(u.power, L.power); gl.uniform1f(u.ambient, L.ambient); gl.uniform1f(u.bias, spacing); gl.uniform1i(u.material, material); gl.uniform1i(u.shadows, L.shadows ? 1 : 0); gl.uniformMatrix4fv(u.lightMat, false, matrix);
      }
      if (u.field) { const d = this.field || { lo: [0, 0, 0], cell: 1, size: [1, 1, 1] }; gl.uniform3f(u.lo, ...d.lo); gl.uniform3f(u.top, ...d.lo.map((q, i) => q + (d.size[i] - 1) * d.cell)); gl.uniform1f(u.cell, d.cell); }
      if (u.tinted) { const d = this.tint; gl.uniform1i(u.tinted, d ? 1 : 0); gl.uniform3f(u.tintLo, ...(d?.lo ?? [0, 0, 0])); gl.uniform1f(u.tintCell, d?.cell ?? 1); }
      return u;
    };
    if (marched) {
      const u = use(this.ray), B = this.blocks.slice(0, 8), radius = this.span.radius;
      gl.uniform3f(u.right, ...right); gl.uniform3f(u.up, ...up); gl.uniform3f(u.back, ...back); gl.uniform4f(u.lens, w / h / f, 1 / f, this.shift / this.height, 0); gl.uniform2f(u.zed, proj[10], proj[14]);
      gl.uniform3f(u.paper, ...this.back); gl.uniform3f(u.ink, ...(this.dark ? [1, 1, 1] : [0, 0, 0])); gl.uniform4f(u.colour, ...fluid, 1); gl.uniform1f(u.ao, L.ao); gl.uniform1f(u.clarity, L.clarity);
      gl.uniform1i(u.night, this.dark ? 1 : 0); gl.uniform4f(u.disc, this.span.centre[0], this.span.y, this.span.centre[2], this.span.r); gl.uniform1f(u.floorY, this.span.y); gl.uniform1f(u.grid, this.span.step); gl.uniform1f(u.reach, radius); gl.uniform1i(u.solids, this.scene?.hideColliders ? 0 : B.length);
      if (B.length) { gl.uniform4fv(u.solidAt, B.flatMap(b => [...b.at, b.kind])); gl.uniform3fv(u.solidSize, B.flatMap(b => b.size)); gl.uniformMatrix3fv(u.solidTurn, false, B.flatMap(b => [0, 1, 2].flatMap(c => b.R.map(row => row[c])))); }
      gl.bindVertexArray(this.empty); const T = fixed ? 512 : 1e6; if (fixed) gl.enable(gl.SCISSOR_TEST);       // large pictures in tiles, so that no single draw takes too long
      for (let y = 0; y < h; y += T) for (let x = 0; x < w; x += T) { if (fixed) { gl.scissor(x, y, T, T); gl.flush(); } gl.drawArrays(gl.TRIANGLES, 0, 3); }
      gl.disable(gl.SCISSOR_TEST);
    } else if (surface) {
      const u = use(this.meshes); gl.uniform4f(u.colour, ...fluid, 1); gl.uniform1i(u.fluid, 1); gl.uniform1f(u.ao, L.ao);
      gl.bindVertexArray(this.skin.v); gl.drawElements(gl.TRIANGLES, this.mesh.faces.length, gl.UNSIGNED_INT, 0);
    } else if (this.current?.count) {
      const c = this.current, u = use(this.points), dots = o.mode === 'Dots';
      gl.uniform3f(u.origin, ...c.origin); gl.uniform3f(u.extent, ...c.extent); gl.uniform2f(u.source, c.lo, c.hi - c.lo); gl.uniform2f(u.range, ...o.range);
      gl.uniform1f(u.radius, c.spacing * (dots ? .22 : .62) * o.size); gl.uniform1f(u.scale, f * h); gl.uniform1i(u.ball, dots ? 0 : 1); gl.uniform1i(u.painted, c.colour && o.palette ? 1 : 0);
      gl.uniform3f(u.back, ...this.back); gl.uniform2f(u.fog, this.camera.distance, this.camera.distance * 1.4); this.ramp();
      gl.bindVertexArray(this.cloud.v); gl.drawArrays(gl.POINTS, 0, c.count);
    }
    gl.enable(gl.BLEND); gl.blendFuncSeparate(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA, gl.ONE, gl.ONE_MINUS_SRC_ALPHA); gl.depthMask(false);
    if (this.scene) {
      if (L.shadows) { const u = use(this.ground); gl.uniform1i(u.night, this.dark && !fixed?.alpha ? 1 : 0); gl.uniform1i(u.marched, marched ? 1 : 0); gl.uniform4f(u.disc, this.span.centre[0], this.span.y, this.span.centre[2], this.span.r); gl.bindVertexArray(this.floor.v); gl.drawArrays(gl.TRIANGLE_STRIP, 0, 4); }
      let u = use(this.lines); gl.bindVertexArray(this.wires.v);
      for (const [a, n, c] of this.lineSets) { gl.uniform4f(u.colour, ...c); gl.drawArrays(gl.LINES, a, n); }
      u = use(this.meshes); gl.uniform1i(u.fluid, 0); gl.bindVertexArray(this.solids.v);
      for (const [a, n, c] of this.solidSets) { gl.uniform4f(u.colour, ...c); gl.drawArrays(gl.TRIANGLES, a, n); }
    }
    gl.depthMask(true); gl.bindVertexArray(null); this.onDraw();
  }
  image() { this.quickUntil = 0; this.draw(); return new Promise(r => this.canvas.toBlob(r, 'image/png')); }

  bindPointer() {
    const el = this.canvas, active = new Map(), cam = this.camera; let last = null;
    const pan = (dx, dy) => { const { right, up } = this.basis(), k = 2 * cam.distance * Math.tan(this.fov / 2) / el.clientHeight; cam.target = cam.target.map((v, i) => v - right[i] * dx * k + up[i] * dy * k); };
    const zoom = k => { this.fitted = null; this.hurry(); cam.distance = Math.min(Math.max(cam.distance * k, 0.05), 200); };
    const orbit = (dx, dy) => { this.fitted = null; cam.yaw -= dx * 0.008; cam.pitch = Math.min(Math.max(cam.pitch + dy * 0.008, -1.55), 1.55); };
    const pair = () => { const [a, b] = [...active.values()]; return { x: (a.x + b.x) / 2, y: (a.y + b.y) / 2, d: Math.hypot(a.x - b.x, a.y - b.y) }; };
    el.addEventListener('pointerdown', e => { el.setPointerCapture(e.pointerId); active.set(e.pointerId, { x: e.clientX, y: e.clientY, pan: e.button > 0 || e.shiftKey }); last = active.size === 2 ? pair() : null; });
    el.addEventListener('pointermove', e => {
      const p = active.get(e.pointerId); if (!p) return; const dx = e.clientX - p.x, dy = e.clientY - p.y; p.x = e.clientX; p.y = e.clientY;
      if (active.size === 1) p.pan ? pan(dx, dy) : orbit(dx, dy);
      else if (active.size === 2) { const q = pair(); if (last) { pan(q.x - last.x, q.y - last.y); zoom(last.d / Math.max(q.d, 1)); } last = q; }
      this.fitted = null; this.hurry(); this.dirty();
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
