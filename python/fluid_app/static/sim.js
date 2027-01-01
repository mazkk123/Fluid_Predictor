// Fluid solver and surface builder for the browser edition. Runs in a worker.
// Position based fluids with a cubic spline kernel, for up to six fluids. Walls fill in the part of
// the kernel that lies behind them, as in boundaries.py.
'use strict';
const SHAPES = { Box: 0, Cuboid: 0, Sphere: 1, Cylinder: 2, Capsule: 3 }, TABLE = 1024, ITERATIONS = 3, SUBSTEPS = 2, FRAME = 1 / 60;
const MAX_CELLS = 220000, ISO = 0.42, BAND = 12;
let S = null;            // the running simulation

// ------------------------------------------------------------------ shapes
const D = new Float64Array(4);                                            // distance and outward normal of the last shape
function sdf(t, x, y, z, sx, sy, sz) {
  if (t === 0) {
    const ax = Math.abs(x) - sx / 2, ay = Math.abs(y) - sy / 2, az = Math.abs(z) - sz / 2, gx = x >= 0 ? 1 : -1, gy = y >= 0 ? 1 : -1, gz = z >= 0 ? 1 : -1;
    const ox = Math.max(ax, 0), oy = Math.max(ay, 0), oz = Math.max(az, 0), o = Math.sqrt(ox * ox + oy * oy + oz * oz);
    if (o > 1e-12) { D[0] = o; D[1] = gx * ox / o; D[2] = gy * oy / o; D[3] = gz * oz / o; return; }
    D[1] = D[2] = D[3] = 0;
    if (ax >= ay && ax >= az) { D[0] = ax; D[1] = gx; } else if (ay >= az) { D[0] = ay; D[2] = gy; } else { D[0] = az; D[3] = gz; }
    return;
  }
  if (t === 2) {
    const r = Math.sqrt(x * x + z * z), nx = r > 1e-9 ? x / r : 1, nz = r > 1e-9 ? z / r : 0, ar = r - sx / 2, ay = Math.abs(y) - sy / 2, gy = y >= 0 ? 1 : -1;
    const or = Math.max(ar, 0), oy = Math.max(ay, 0), o = Math.sqrt(or * or + oy * oy);
    if (o > 1e-12) { D[0] = o; D[1] = nx * or / o; D[2] = gy * oy / o; D[3] = nz * or / o; }
    else if (ar >= ay) { D[0] = ar; D[1] = nx; D[2] = 0; D[3] = nz; } else { D[0] = ay; D[1] = 0; D[2] = gy; D[3] = 0; }
    return;
  }
  if (t === 3) { const half = Math.max(sy / 2 - sx / 2, 0); y -= Math.min(Math.max(y, -half), half); }
  const r = Math.sqrt(x * x + y * y + z * z);
  if (r < 1e-9) { D[0] = -sx / 2; D[1] = 0; D[2] = 1; D[3] = 0; return; }
  D[0] = r - sx / 2; D[1] = x / r; D[2] = y / r; D[3] = z / r;
}
function rotation(degrees) {
  const [a, b, c] = degrees.map(v => v * Math.PI / 180), [sa, ca, sb, cb, sc, cc] = [Math.sin(a), Math.cos(a), Math.sin(b), Math.cos(b), Math.sin(c), Math.cos(c)];
  return [cc * cb, cc * sb * sa - sc * ca, cc * sb * ca + sc * sa, sc * cb, sc * sb * sa + cc * ca, sc * sb * ca - cc * sa, -sb, cb * sa, cb * ca];
}
const pack = (colliders, time) => colliders.map(c => ({ t: SHAPES[c.shape], s: c.size, R: c.R ??= rotation(c.rotation), c: c.position.map((v, a) => v + c.sway[a] * Math.sin(2 * Math.PI * c.frequency * time)) }));

// calls hit(distance, normal into the fluid) for every wall within reach of a point
const N = new Float64Array(3);
function walls(x, y, z, reach, tank, cols, hit) {
  const [tx, ty, tz] = tank.position, s = tank.size, px = x - tx, py = y - ty, pz = z - tz, go = (d, a, b, c) => { if (d < reach) { N[0] = a; N[1] = b; N[2] = c; hit(d); } };
  if (tank.t === 0) { go(s[0] / 2 + px, 1, 0, 0); go(s[0] / 2 - px, -1, 0, 0); go(s[1] / 2 + py, 0, 1, 0); go(s[1] / 2 - py, 0, -1, 0); go(s[2] / 2 + pz, 0, 0, 1); go(s[2] / 2 - pz, 0, 0, -1); }
  else if (tank.t === 2) { const r = Math.sqrt(px * px + pz * pz) || 1e-9; go(s[1] / 2 + py, 0, 1, 0); go(s[1] / 2 - py, 0, -1, 0); go(s[0] / 2 - r, -px / r, 0, -pz / r); }
  else { sdf(tank.t, px, py, pz, s[0], s[1], s[2]); go(-D[0], -D[1], -D[2], -D[3]); }
  for (const c of cols) {
    const R = c.R, a = x - c.c[0], b = y - c.c[1], e = z - c.c[2];
    sdf(c.t, R[0] * a + R[3] * b + R[6] * e, R[1] * a + R[4] * b + R[7] * e, R[2] * a + R[5] * b + R[8] * e, c.s[0], c.s[1], c.s[2]);
    if (D[0] < reach) { const [d, p, q, r] = D; go(d, R[0] * p + R[1] * q + R[2] * r, R[3] * p + R[4] * q + R[5] * r, R[6] * p + R[7] * q + R[8] * r); }
  }
}

// ----------------------------------------------------------------- seeding
const inside = (b, x, y, z, grow) => { sdf(SHAPES[b.shape], x - b.position[0], y - b.position[1], z - b.position[2], b.size[0], b.size[1], b.size[2]); return D[0] < grow; };
function fill(scene, spacing) {
  const out = [], cols = pack(scene.colliders, 0);
  scene.bodies.forEach((b, index) => {
    const s = b.shape === 'Sphere' ? [b.size[0], b.size[0], b.size[0]] : b.shape === 'Box' ? b.size : [b.size[0], b.size[1], b.size[0]], n = s.map(v => Math.max(Math.floor(v / spacing + 0.05), 1));
    for (let i = 0; i < n[0]; i++) for (let j = 0; j < n[1]; j++) for (let k = 0; k < n[2]; k++) {
      const x = b.position[0] - s[0] / 2 + (i + 0.5) * spacing, y = b.position[1] - s[1] / 2 + (j + 0.5) * spacing, z = b.position[2] - s[2] / 2 + (k + 0.5) * spacing;
      if (b.shape !== 'Box' && !inside(b, x, y, z, 0)) continue;
      let free = true; walls(x, y, z, 0.35 * spacing, scene.tank, cols, () => { free = false; });
      for (let e = 0; e < index && free; e++) free = !inside(scene.bodies[e], x, y, z, 0.45 * spacing);
      if (free) out.push(x, y, z, ...b.velocity, b.phase | 0);
    }
  });
  return out;
}
function seed(scene, target) {
  let volume = 0;
  for (const b of scene.bodies) { const [x, y, z] = b.size, r = x / 2; volume += b.shape === 'Box' ? x * y * z : b.shape === 'Sphere' ? 4 / 3 * Math.PI * r ** 3 : b.shape === 'Cylinder' ? Math.PI * r * r * y : Math.PI * r * r * Math.max(y - x, 0) + 4 / 3 * Math.PI * r ** 3; }
  let spacing = Math.cbrt(volume / target), best = null;
  for (let i = 0; i < 6; i++) {
    const p = fill(scene, spacing), n = p.length / 7;
    if (n && (!best || Math.abs(n - target) < Math.abs(best.p.length / 7 - target))) best = { p, spacing };
    if (n && Math.abs(n - target) < 0.02 * target) break;
    spacing *= Math.min(Math.max(Math.cbrt(Math.max(n, 1) / target), 0.5), 1.5);
  }
  if (!best) throw new Error('No fluid fits inside the tank');
  return best;
}

// -------------------------------------------------------------- simulation
function start(scene, target) {
  scene.tank.t = SHAPES[scene.tank.type];
  const { p, spacing } = seed(scene, target), n = p.length / 7, h = 2 * spacing, k = 8 / (Math.PI * h ** 3);
  const x = new Float64Array(3 * n), v = new Float64Array(3 * n);
  for (let i = 0; i < n; i++) for (let a = 0; a < 3; a++) { x[3 * i + a] = p[7 * i + a]; v[3 * i + a] = p[7 * i + 3 + a]; }
  const fluids = scene.fluids, K = fluids.length, mix = new Float64Array(K * n); for (let i = 0; i < n; i++) mix[K * i + p[7 * i + 6]] = 1;
  if (K > 1) for (let o = 0; o < 3 * n; o++) x[o] += (noise(o) - 0.5) * 0.02 * spacing;      // heavy on top of light needs a nudge to tip over
  // kernel and slope / r, looked up by squared distance
  const W = new Float64Array(TABLE + 2), G = new Float64Array(TABLE + 2), w = q => k * (q >= 1 ? 0 : q <= 0.5 ? 6 * (q ** 3 - q ** 2) + 1 : 2 * (1 - q) ** 3);
  for (let i = 0; i <= TABLE; i++) { const q = Math.sqrt(i / TABLE); W[i] = w(q); G[i] = k / (h * h) * (q <= 0.5 ? 18 * q - 12 : -6 * (1 - q) ** 2 / q); }
  let sum = 0, squares = 0;
  for (let a = -2; a <= 2; a++) for (let b = -2; b <= 2; b++) for (let c = -2; c <= 2; c++) { const q = Math.sqrt(a * a + b * b + c * c) / 2; sum += w(q); if (q > 0 && q < 1) squares += (G[Math.round(q * q * TABLE)] * q * h) ** 2; }
  const V = 1 / sum;
  // kernel share behind a flat wall at distance d, and its slope
  const M = 64, share = new Float64Array(M + 1), slope = new Float64Array(M + 1), plane = d => { let s = 0; for (let i = 0; i < 200; i++) { const r = (i + 0.5) / 200 * h, q = Math.sqrt(r * r + d * d) / h; s += 2 * Math.PI * r * w(q) * h / 200; } return s; };
  for (let i = 0; i <= M; i++) slope[i] = -plane(i / M * h);
  for (let i = M - 1; i >= 0; i--) share[i] = share[i + 1] - (slope[i] + slope[i + 1]) / 2 * h / M;
  const f = share[0]; for (let i = 0; i <= M; i++) { share[i] *= 0.5 / f; slope[i] *= 0.5 / f; }
  const box = bounds(scene.tank);
  S = { scene, K, mix, spare: new Float64Array(K * n), light: new Float64Array(n).fill(1), thick: new Float64Array(n), rho: fluids.map(f => f.density), colours: fluids.map(f => [1, 3, 5].map(q => parseInt(f.colour.slice(q, q + 2), 16))), n, spacing, h, V, W, G, M, share, slope, soft: 0.05 * V * V * squares, x, v, p: new Float64Array(3 * n), t1: new Float64Array(3 * n), t2: new Float64Array(3 * n), t3: new Float64Array(3 * n), lambda: new Float64Array(n), den: new Float64Array(n), grad: new Float64Array(3 * n), wall: new Float64Array(4 * n), move: new Float64Array(3 * n), pairs: new Int32Array(60 * n), pull: new Float64Array(30 * n), count: 0, time: 0, box, push: null }; weigh();
}
const noise = i => { const q = Math.sin(i * 12.9898 + 4.1) * 43758.5453; return q - Math.floor(q); };
function weigh(thickness) {                // inverse mass against the first fluid, and thickness, of every particle
  const { n, K, mix, rho, light, thick } = S;
  for (let i = 0; i < n; i++) { let m = 0, t = 0; for (let k = 0; k < K; k++) { m += mix[K * i + k] * rho[k]; if (thickness) t += mix[K * i + k] * thickness[k]; } light[i] = rho[0] / m; thick[i] = t; }
}
function bounds(tank) { const s = tank.t === 1 ? [tank.size[0], tank.size[0], tank.size[0]] : tank.t === 0 ? tank.size : [tank.size[0], Math.max(tank.size[1], tank.t === 3 ? tank.size[0] : 0), tank.size[0]], e = s.map(v => v * 1.02); return { lo: tank.position.map((v, i) => v - e[i] / 2), size: e }; }

function neighbours() {                    // sorts the particles by cell, then lists every pair once
  const { n, h, p, x, v, box } = S, r2 = h * h, g = box.size.map(s => Math.ceil(s / h) + 1), total = g[0] * g[1] * g[2], cell = new Int32Array(n), first = new Int32Array(total + 1);
  for (let i = 0; i < n; i++) { let c = 0; for (let a = 0; a < 3; a++) c = c * g[a] + Math.min(Math.max(Math.floor((p[3 * i + a] - box.lo[a]) / h), 0), g[a] - 1); cell[i] = c; first[c + 1]++; }
  for (let c = 0; c < total; c++) first[c + 1] += first[c];
  const at = first.slice(), { t1, t2, t3, K, mix, spare } = S;
  for (let i = 0; i < n; i++) { const to = at[cell[i]]++, o = 3 * to, s = 3 * i; for (let k = 0; k < K; k++) spare[K * to + k] = mix[K * i + k]; for (let a = 0; a < 3; a++) { t1[o + a] = p[s + a]; t2[o + a] = x[s + a]; t3[o + a] = v[s + a]; } }
  Object.assign(S, { mix: spare, spare: mix, p: t1, x: t2, v: t3, t1: p, t2: x, t3: v });
  const P = t1; let { pairs } = S, m = 0;
  const near = []; for (let a = 0; a <= 1; a++) for (let b = -1; b <= 1; b++) for (let c = -1; c <= 1; c++) if (a > 0 || b > 0 || (b === 0 && c >= 0)) near.push([a, b, c]);
  for (let a = 0; a < g[0]; a++) for (let b = 0; b < g[1]; b++) for (let c = 0; c < g[2]; c++) {
    const home = (a * g[1] + b) * g[2] + c, end = first[home + 1]; if (first[home] === end) continue;
    for (const [da, db, dc] of near) {
      const A = a + da, B = b + db, C = c + dc; if (A >= g[0] || B < 0 || B >= g[1] || C < 0 || C >= g[2]) continue;
      const other = (A * g[1] + B) * g[2] + C, last = first[other + 1], same = other === home; if (first[other] === last) continue;
      for (let i = first[home]; i < end; i++) {
        const X = P[3 * i], Y = P[3 * i + 1], Z = P[3 * i + 2];
        for (let j = same ? i + 1 : first[other]; j < last; j++) {
          const dx = X - P[3 * j], dy = Y - P[3 * j + 1], dz = Z - P[3 * j + 2];
          if (dx * dx + dy * dy + dz * dz < r2) { if (m + 2 > pairs.length) { const more = new Int32Array(pairs.length * 2); more.set(pairs); S.pairs = pairs = more; } pairs[m++] = i; pairs[m++] = j; }
        }
      }
    }
  }
  S.count = m; if (S.pull.length < m / 2) S.pull = new Float64Array(pairs.length / 2);
}

function contain(cols) {                   // moves particles out of walls, records the wall share of the kernel
  const { n, h, p, wall, share, slope, M, spacing, scene } = S, gap = 0.3 * spacing;
  let i = 0, o = 0;
  const hit = d => { if (d < gap) { const m = gap - d; p[o] += N[0] * m; p[o + 1] += N[1] * m; p[o + 2] += N[2] * m; d = gap; } const q = d / h * M, k = Math.min(q | 0, M - 1), f = q - k, D1 = slope[k] * (1 - f) + slope[k + 1] * f, w = 4 * i; wall[w] += share[k] * (1 - f) + share[k + 1] * f; wall[w + 1] += D1 * N[0]; wall[w + 2] += D1 * N[1]; wall[w + 3] += D1 * N[2]; };
  wall.fill(0); for (; i < n; i++) { o = 3 * i; walls(p[o], p[o + 1], p[o + 2], h, scene.tank, cols, hit); }
}

function correct() {                       // one position correction towards rest density
  const { n, h, p, V, W, G, pairs, count, lambda, den, grad, wall, move, soft, pull, light } = S, scale = TABLE / (h * h), w0 = W[0] * V;
  for (let i = 0; i < n; i++) { lambda[i] = w0 + wall[4 * i]; grad[3 * i] = wall[4 * i + 1]; grad[3 * i + 1] = wall[4 * i + 2]; grad[3 * i + 2] = wall[4 * i + 3]; } den.fill(0);
  for (let m = 0; m < count; m += 2) {
    const i = pairs[m], j = pairs[m + 1], a = 3 * i, b = 3 * j, dx = p[a] - p[b], dy = p[a + 1] - p[b + 1], dz = p[a + 2] - p[b + 2], q = (dx * dx + dy * dy + dz * dz) * scale; if (q >= TABLE) { pull[m >> 1] = 0; continue; }
    const k = q | 0, f = q - k, w = V * (W[k] + (W[k + 1] - W[k]) * f), g = pull[m >> 1] = V * (G[k] + (G[k + 1] - G[k]) * f), gx = g * dx, gy = g * dy, gz = g * dz, s = gx * gx + gy * gy + gz * gz;
    lambda[i] += w; lambda[j] += w; den[i] += s * light[j]; den[j] += s * light[i]; grad[a] += gx; grad[a + 1] += gy; grad[a + 2] += gz; grad[b] -= gx; grad[b + 1] -= gy; grad[b + 2] -= gz;
  }
  for (let i = 0; i < n; i++) { const o = 3 * i, x = grad[o], y = grad[o + 1], z = grad[o + 2], C = lambda[i] - 1; lambda[i] = C > 0 ? -C / (den[i] + (x * x + y * y + z * z + soft) * light[i]) : 0; const L = lambda[i]; move[o] = L * wall[4 * i + 1]; move[o + 1] = L * wall[4 * i + 2]; move[o + 2] = L * wall[4 * i + 3]; }
  for (let m = 0; m < count; m += 2) {
    const i = pairs[m], j = pairs[m + 1], g = (lambda[i] + lambda[j]) * pull[m >> 1]; if (g === 0) continue;
    const a = 3 * i, b = 3 * j, dx = p[a] - p[b], dy = p[a + 1] - p[b + 1], dz = p[a + 2] - p[b + 2]; move[a] += g * dx; move[a + 1] += g * dy; move[a + 2] += g * dz; move[b] -= g * dx; move[b + 1] -= g * dy; move[b + 2] -= g * dz;
  }
  const most = 0.25 * S.spacing; for (let i = 0, o = 0; i < n; i++) for (let a = 0; a < 3; a++, o++) p[o] += Math.min(Math.max(light[i] * move[o], -most), most);
}

function smooth(tension, dt) {     // viscosity (exchange of velocity between neighbours) and surface tension
  const { n, h, p, v, V, W, pairs, count, move, grad, light, thick } = S, scale = TABLE / (h * h);
  // the density gradient points inwards at the surface and vanishes inside, so pulling along it rounds the fluid off
  if (tension) for (let o = 0, k = 10 * tension * dt * h; o < 3 * n; o++) v[o] += k * grad[o];
  let most = 0; for (let i = 0; i < n; i++) if (thick[i] > most) most = thick[i];
  for (let done = 0; done < most; done += 0.6) {
    const part = i => Math.min(Math.max(thick[i] - done, 0), 0.6); move.fill(0);
    for (let m = 0; m < count; m += 2) {
      const i = pairs[m], j = pairs[m + 1], a = 3 * i, b = 3 * j, dx = p[a] - p[b], dy = p[a + 1] - p[b + 1], dz = p[a + 2] - p[b + 2], q = (dx * dx + dy * dy + dz * dz) * scale; if (q >= TABLE) continue;
      // the lighter one gives way more, which keeps the momentum
      const e = 0.5 * (part(i) + part(j)) * V * W[q | 0] * 2 / (light[i] + light[j]), A = e * light[i], B = e * light[j], X = v[b] - v[a], Y = v[b + 1] - v[a + 1], Z = v[b + 2] - v[a + 2];
      move[a] += A * X; move[a + 1] += A * Y; move[a + 2] += A * Z; move[b] -= B * X; move[b + 1] -= B * Y; move[b + 2] -= B * Z;
    }
    for (let o = 0; o < 3 * n; o++) v[o] += move[o];
  }
}

// Fluids that mix: heavy ones sink through light ones and all spread into each
// other, as in operators.py. rel is gravity minus the acceleration of each particle
function blend(rel, drift, spreading, dt) {
  const { n, K, h, p, mix, rho, pairs, count, V, G, spacing } = S, scale = TABLE / (h * h), fastest = 0.1 * spacing / dt, u = new Float64Array(3 * K * n), flux = new Float64Array(K), leaving = new Float64Array(K * n), afford = new Float64Array(n).fill(1);
  for (let i = 0; i < n; i++) {
    let m = 0, mean = 0; for (let k = 0; k < K; k++) { const q = mix[K * i + k] * rho[k]; m += q; mean += q * rho[k]; } mean /= m;
    const X = rel[3 * i], Y = rel[3 * i + 1], Z = rel[3 * i + 2], size = Math.sqrt(X * X + Y * Y + Z * Z);
    for (let k = 0; k < K; k++) { let f = drift * (rho[k] - mean) / m; const q = Math.abs(f) * size; if (q > fastest) f *= fastest / q; const o = 3 * (K * i + k); u[o] = f * X; u[o + 1] = f * Y; u[o + 2] = f * Z; }
  }
  const exchange = m => {                  // what i gives to j; what drifts one way comes back as the mixture found there
    const i = pairs[m], j = pairs[m + 1], a = 3 * i, b = 3 * j, dx = p[a] - p[b], dy = p[a + 1] - p[b + 1], dz = p[a + 2] - p[b + 2], r2 = dx * dx + dy * dy + dz * dz, q = r2 * scale; if (q >= TABLE) return false;
    const g = V * G[q | 0], spread = Math.min(-2 * spreading * g * r2 / (r2 + 0.01 * h * h), 0.02 / dt); let net = 0;
    for (let k = 0; k < K; k++) { const A = 3 * (K * i + k), B = 3 * (K * j + k); flux[k] = Math.max(g * (u[A] * dx + u[A + 1] * dy + u[A + 2] * dz), 0) * mix[K * i + k] + Math.min(g * (u[B] * dx + u[B + 1] * dy + u[B + 2] * dz), 0) * mix[K * j + k]; net += flux[k]; }
    for (let k = 0; k < K; k++) flux[k] = dt * (flux[k] + spread * (mix[K * i + k] - mix[K * j + k]) - net * mix[K * (net > 0 ? j : i) + k]);
    return true;
  };
  for (let m = 0; m < count; m += 2) if (exchange(m)) for (let k = 0; k < K; k++) { if (flux[k] > 0) leaving[K * pairs[m] + k] += flux[k]; else leaving[K * pairs[m + 1] + k] -= flux[k]; }
  for (let q = 0; q < K * n; q++) if (leaving[q] > mix[q]) { const i = Math.floor(q / K); afford[i] = Math.min(afford[i], mix[q] / leaving[q]); }
  const change = leaving.fill(0);
  for (let m = 0; m < count; m += 2) if (exchange(m)) { const i = pairs[m], j = pairs[m + 1], share = Math.min(afford[i], afford[j]); for (let k = 0; k < K; k++) { change[K * i + k] -= share * flux[k]; change[K * j + k] += share * flux[k]; } }
  for (let q = 0; q < K * n; q++) mix[q] = Math.max(mix[q] + change[q], 0);
}

function advance(options) {
  const dt = FRAME / SUBSTEPS, { n, h, scene } = S, fastest = 0.4 * h / dt;
  for (let s = 0; s < SUBSTEPS; s++) {
    const { x, v, p } = S, push = S.push;
    if (push) {                            // a finger dragged through the fluid: everything near its line of sight follows
      const [ex, ey, ez] = push.eye, [rx, ry, rz] = push.ray, R2 = push.radius ** 2;
      for (let o = 0; o < 3 * n; o += 3) { const a = x[o] - ex, b = x[o + 1] - ey, c = x[o + 2] - ez, t = a * rx + b * ry + c * rz, d2 = a * a + b * b + c * c - t * t; if (d2 < R2) { const k = 0.25 * (1 - d2 / R2); for (let q = 0; q < 3; q++) v[o + q] += k * (push.speed[q] - v[o + q]); } }
    }
    for (let o = 0; o < 3 * n; o += 3) {
      v[o + 1] += options.gravity * dt; const q = Math.sqrt(v[o] ** 2 + v[o + 1] ** 2 + v[o + 2] ** 2), k = q > fastest ? fastest / q : 1;
      for (let a = 0; a < 3; a++) { v[o + a] *= k; p[o + a] = x[o + a] + v[o + a] * dt; }
    }
    S.time += dt; const cols = pack(scene.colliders, S.time);
    contain(cols); neighbours(); weigh(options.thickness.map(t => 0.03 + t));
    for (let i = 0; i < ITERATIONS; i++) { contain(cols); correct(); }
    contain(cols);
    const { x: X, v: U, p: Q } = S, rel = S.K > 1 && scene.mixing ? new Float64Array(3 * n) : null; for (let o = 0; o < 3 * n; o++) { const now = (Q[o] - X[o]) / dt; if (rel) rel[o] = (U[o] - now) / dt; U[o] = now; if (U[o] !== U[o]) throw new Error('The simulation became unstable. Restart it'); }
    smooth(options.tension, dt); if (rel) blend(rel, options.drift, options.spreading, dt);
    X.set(Q);
  }
  S.push = null;
}

// colours of several fluids: for each particle, and spread over a coarse grid for the surface, as in meshing.py
function paint() {
  const { n, K, mix, colours } = S, out = new Uint8Array(4 * n);
  for (let i = 0; i < n; i++) { for (let a = 0; a < 3; a++) { let c = 0; for (let k = 0; k < K; k++) c += mix[K * i + k] * colours[k][a]; out[4 * i + a] = Math.min(c + 0.5, 255); } out[4 * i + 3] = 255; }
  return out;
}
function tint(colour) {
  const { n, x, spacing } = S, lo = [1e9, 1e9, 1e9], hi = [-1e9, -1e9, -1e9], mean = [0, 0, 0];
  for (let o = 0; o < 3 * n; o++) { const a = o % 3; if (x[o] < lo[a]) lo[a] = x[o]; if (x[o] > hi[a]) hi[a] = x[o]; }
  for (let a = 0; a < 3; a++) { lo[a] -= 3 * spacing; hi[a] += 3 * spacing; }
  const cell = Math.max(1.5 * spacing, Math.max(hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]) / 160), size = lo.map((v, a) => Math.ceil((hi[a] - v) / cell) + 2), steps = [1, size[0], size[0] * size[1]], total = steps[2] * size[2];
  let near = new Float32Array(4 * total); const grid = near;
  for (let i = 0; i < n; i++) { let q = 0; for (let a = 0; a < 3; a++) q += Math.round((x[3 * i + a] - lo[a]) / cell) * steps[a]; for (let a = 0; a < 3; a++) { near[4 * q + a] += colour[4 * i + a]; mean[a] += colour[4 * i + a] / n; } near[4 * q + 3]++; }
  const sum = grid.slice();
  for (let pass = 0; pass < 2; pass++) { for (const s of steps) { const next = near.slice(), d = 4 * s; for (let q = d; q < 4 * total - d; q++) next[q] = 0.25 * (near[q - d] + near[q + d]) + 0.5 * near[q]; near = next; } for (let q = 0; q < 4 * total; q++) sum[q] += 0.02 * near[q]; }
  const data = new Uint8Array(4 * total); for (let q = 0; q < 4 * total; q += 4) { const w = sum[q + 3]; for (let a = 0; a < 3; a++) data[q + a] = w > 1e-7 ? sum[q + a] / w : mean[a]; data[q + 3] = 255; }
  return { size, lo, cell, data };
}

// ----------------------------------------------------------------- surface
function volume(detail) {                  // signed distance to the fluid surface, x running fastest, as in meshing.py
  const { n, x, spacing, scene, V } = S, reach = 2.6 * spacing, lo = [1e9, 1e9, 1e9], hi = [-1e9, -1e9, -1e9];
  for (let o = 0; o < 3 * n; o++) { const a = o % 3; if (x[o] < lo[a]) lo[a] = x[o]; if (x[o] > hi[a]) hi[a] = x[o]; }
  for (let a = 0; a < 3; a++) { lo[a] -= reach; hi[a] += reach; }
  const cell = Math.max(spacing / detail, Math.cbrt((hi[0] - lo[0]) * (hi[1] - lo[1]) * (hi[2] - lo[2]) / MAX_CELLS));
  for (let a = 0; a < 3; a++) { lo[a] -= 2 * cell; hi[a] += 2 * cell; }
  const [nx, ny, nz] = lo.map((v, a) => Math.ceil((hi[a] - v) / cell) + 1), xy = nx * ny, size = xy * nz, R2 = reach * reach, k0 = 315 / (64 * Math.PI * reach ** 3) * spacing ** 3; let f = new Float32Array(size);
  const splat = (px, py, pz) => {
    const i0 = Math.max(Math.ceil((px - reach - lo[0]) / cell), 0), i1 = Math.min(Math.floor((px + reach - lo[0]) / cell), nx - 1), j0 = Math.max(Math.ceil((py - reach - lo[1]) / cell), 0), j1 = Math.min(Math.floor((py + reach - lo[1]) / cell), ny - 1), m0 = Math.max(Math.ceil((pz - reach - lo[2]) / cell), 0), m1 = Math.min(Math.floor((pz + reach - lo[2]) / cell), nz - 1);
    for (let m = m0; m <= m1; m++) { const dz = (lo[2] + m * cell - pz) ** 2; for (let j = j0; j <= j1; j++) { const dy = dz + (lo[1] + j * cell - py) ** 2; if (dy >= R2) continue; const row = m * xy + j * nx; for (let i = i0; i <= i1; i++) { const dx = lo[0] + i * cell - px, d = 1 - (dy + dx * dx) / R2; if (d > 0) f[row + i] += k0 * d * d * d; } } }
  };
  const T = scene.tank, flat = T.t === 0 ? [0, 1, 2] : T.t === 2 ? [1] : [], points = [];
  for (let o = 0; o < 3 * n; o += 3) {     // mirrored in flat walls, so that the field does not fade out next to them
    points.length = 0; points.push(x[o], x[o + 1], x[o + 2]);
    for (const a of flat) for (const sign of [-1, 1]) { const wall = T.position[a] + sign * T.size[a] / 2; for (let q = 0, end = points.length; q < end; q += 3) if (Math.abs(points[q + a] - wall) < reach) { const c = [points[q], points[q + 1], points[q + 2]]; c[a] = 2 * wall - c[a]; points.push(...c); } }
    for (let q = 0; q < points.length; q += 3) splat(points[q], points[q + 1], points[q + 2]);
  }
  for (const s of [1, nx, xy]) { const g = f.slice(); for (let q = s; q < size - s; q++) g[q] = 0.25 * (f[q - s] + f[q + s]) + 0.5 * f[q]; f = g; }
  // distance next to the surface, then spread outwards by fast sweeping
  const d = new Float32Array(size), steps = [1, nx, xy];
  for (let q = 0; q < size; q++) {
    const c = f[q], fluid = c > ISO; let near = false, g = 0;
    for (let a = 0; a < 3; a++) { const s = steps[a], A = q >= s ? f[q - s] : c, B = q + s < size ? f[q + s] : c; if ((A > ISO) !== fluid || (B > ISO) !== fluid) near = true; g += Math.max(Math.abs(B - A) / 2, Math.abs(B - c), Math.abs(c - A)) ** 2; }
    const e = near ? Math.min(Math.abs(ISO - c) / Math.max(Math.sqrt(g), 1e-9), 1) * cell : 1e6; d[q] = fluid ? -e : e;
  }
  const fixed = new Uint8Array(size); for (let q = 0; q < size; q++) fixed[q] = Math.abs(d[q]) < 1e5 ? 1 : 0;
  for (let s = 0; s < 8; s++) {
    const [i0, i1, di] = s & 1 ? [1, nx - 1, 1] : [nx - 2, 0, -1], [j0, j1, dj] = s & 2 ? [1, ny - 1, 1] : [ny - 2, 0, -1], [m0, m1, dm] = s & 4 ? [1, nz - 1, 1] : [nz - 2, 0, -1];
    for (let m = m0; m !== m1; m += dm) for (let j = j0; j !== j1; j += dj) for (let i = i0; i !== i1; i += di) {
      const q = m * xy + j * nx + i; if (fixed[q]) continue;
      let a = Math.min(Math.abs(d[q - 1]), Math.abs(d[q + 1])), b = Math.min(Math.abs(d[q - nx]), Math.abs(d[q + nx])), c = Math.min(Math.abs(d[q - xy]), Math.abs(d[q + xy])), t;
      if (a > b) { t = a; a = b; b = t; } if (b > c) { t = b; b = c; c = t; } if (a > b) { t = a; a = b; b = t; }
      let u = a + cell;
      if (u > b) { u = (a + b + Math.sqrt(Math.max(2 * cell * cell - (a - b) ** 2, 0))) / 2; if (u > c) { const g = a + b + c; u = (g + Math.sqrt(Math.max(g * g - 3 * (a * a + b * b + c * c - cell * cell), 0))) / 3; } }
      if (u < Math.abs(d[q])) d[q] = d[q] > 0 ? u : -u;
    }
  }
  const cols = pack(scene.colliders, S.time), skin = 1e-3 * cell;
  for (let m = 0, q = 0; m < nz; m++) for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++, q++) {
    const X = lo[0] + i * cell, Y = lo[1] + j * cell, Z = lo[2] + m * cell; let e = d[q];
    sdf(T.t, X - T.position[0], Y - T.position[1], Z - T.position[2], T.size[0], T.size[1], T.size[2]); e = Math.max(e, D[0] + skin);
    for (const c of cols) { const R = c.R, a = X - c.c[0], b = Y - c.c[1], g = Z - c.c[2]; sdf(c.t, R[0] * a + R[3] * b + R[6] * g, R[1] * a + R[4] * b + R[7] * g, R[2] * a + R[5] * b + R[8] * g, c.s[0], c.s[1], c.s[2]); e = Math.max(e, -D[0]); }
    d[q] = i && j && m && i < nx - 1 && j < ny - 1 && m < nz - 1 ? e : Math.max(e, cell);
  }
  return { d, size: [nx, ny, nz], lo, cell };
}
const F = new Float32Array(1), U = new Uint32Array(F.buffer);
function half(v) { F[0] = v; const u = U[0], s = u >>> 16 & 0x8000, e = (u >>> 23 & 255) - 112; return e <= 0 ? s : s | e << 10 | u >>> 13 & 1023; }

// the 256 marching cubes cases, derived as in meshing.py
const EDGES = [1, 2, 4].flatMap(bit => [...Array(8).keys()].filter(a => !(a & bit)).map(a => [a, a | bit]));
const CASES = (() => {
  const number = (a, b) => EDGES.findIndex(e => e[0] === Math.min(a, b) && e[1] === Math.max(a, b)), corner = (axis, side, u, v) => side << axis | u << (axis + 1) % 3 | v << (axis + 2) % 3, ring = [[0, 0], [1, 0], [1, 1], [0, 1]], faces = [];
  for (let a = 0; a < 3; a++) faces.push(ring.map(q => corner(a, 1, ...q)), [...ring].reverse().map(q => corner(a, 0, ...q)));
  return [...Array(256).keys()].map(which => {
    const follow = new Map(), out = [];
    for (const face of faces) for (let i = 0; i < 4; i++) {
      const on = k => which >> face[(k + 4) % 4] & 1; if (!on(i) || on(i - 1)) continue;
      let j = i; while (on(j + 1)) j++; follow.set(number(face[(i + 3) % 4], face[i]), number(face[j % 4], face[(j + 1) % 4]));
    }
    while (follow.size) { const loop = [follow.keys().next().value]; for (;;) { const last = loop[loop.length - 1], next = follow.get(last); follow.delete(last); if (next === loop[0]) break; loop.push(next); } for (let i = 1; i + 1 < loop.length; i++) out.push(loop[0], loop[i], loop[i + 1]); }
    return out;
  });
})();
function mesh({ d, size: [nx, ny, nz], lo, cell }) {      // vertices (position, normal, openness) and triangles
  const steps = [1, nx, nx * ny], ids = new Int32Array(3 * d.length), verts = [], faces = [], size = d.length, reach = 4 * S.spacing;
  const at = q => (d[Math.min(Math.max(q, 0), size - 1)]);
  for (let m = 0, q = 0; m < nz; m++) for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++, q++) {
    const a = d[q];
    for (let e = 0; e < 3; e++) {
      if ((e === 0 ? i + 1 >= nx : e === 1 ? j + 1 >= ny : m + 1 >= nz)) continue;
      const o = q + steps[e], b = d[o]; if (a < 0 === b < 0) continue;
      const t = a / (a - b), g = steps.map(s => (at(q + s) - at(q - s)) * (1 - t) + (at(o + s) - at(o - s)) * t), l = Math.hypot(...g) || 1, c = [i + (e === 0 ? t : 0), j + (e === 1 ? t : 0), m + (e === 2 ? t : 0)];
      let shut = 0, weight = 1; for (let s = 1; s < 5; s++) { const far = reach * s / 4 / cell, I = Math.round(c[0] + g[0] / l * far), J = Math.round(c[1] + g[1] / l * far), K = Math.round(c[2] + g[2] / l * far); if (I >= 0 && J >= 0 && K >= 0 && I < nx && J < ny && K < nz) shut += weight * Math.max(far * cell - d[K * nx * ny + J * nx + I] - cell * 0.5, 0); weight *= 0.7; }
      ids[3 * q + e] = verts.length / 7; verts.push(lo[0] + c[0] * cell, lo[1] + c[1] * cell, lo[2] + c[2] * cell, g[0] / l, g[1] / l, g[2] / l, Math.max(1 - 1.2 * shut / reach, 0));
    }
  }
  const corner = [0, 1, 2, 3, 4, 5, 6, 7].map(c => (c & 1) + (c >> 1 & 1) * nx + (c >> 2) * nx * ny);
  for (let m = 0; m + 1 < nz; m++) for (let j = 0; j + 1 < ny; j++) for (let i = 0, q = (m * ny + j) * nx; i + 1 < nx; i++, q++) {
    let which = 0; for (let c = 0; c < 8; c++) if (d[q + corner[c]] < 0) which |= 1 << c;
    if (which && which < 255) for (const e of CASES[which]) faces.push(ids[3 * (q + corner[EDGES[e][0]]) + (e >> 2)]);
  }
  return { vertices: new Float32Array(verts), faces: new Uint32Array(faces) };
}

// ---------------------------------------------------------------- messages
function picture(style) {
  const { n, x, v, box, spacing } = S, data = new Uint16Array(4 * n), speed = new Float32Array(n), move = []; let top = 1e-6;
  for (let i = 0; i < n; i++) { const o = 3 * i; speed[i] = Math.hypot(v[o], v[o + 1], v[o + 2]); if (speed[i] > top) top = speed[i]; }
  for (let i = 0; i < n; i++) { for (let a = 0; a < 3; a++) data[4 * i + a] = Math.min(Math.max((x[3 * i + a] - box.lo[a]) / box.size[a], 0), 1) * 65535 + 0.5; data[4 * i + 3] = speed[i] / top * 65535; }
  const out = { type: 'frame', time: S.time, cloud: { count: n, frame: 0, time: S.time, lo: 0, hi: top, spacing, origin: box.lo, extent: box.size, data } }; move.push(data.buffer);
  const colour = S.K > 1 ? paint() : null; if (colour) { out.cloud.colour = colour; move.push(colour.buffer); }
  if (style !== 'Spheres') {
    const g = volume(1), dye = colour && tint(colour); if (dye) move.push(dye.data.buffer);
    if (style === 'Surface') { out.mesh = mesh(g); out.mesh.tint = dye; move.push(out.mesh.vertices.buffer, out.mesh.faces.buffer); }
    else { const q = new Uint16Array(g.d.length); for (let i = 0; i < q.length; i++) q[i] = half(Math.min(Math.max(g.d[i] / g.cell, -BAND), BAND)); out.field = { size: g.size, lo: g.lo, cell: g.cell, data: q, tint: dye }; move.push(q.buffer); }
  }
  return [out, move];
}
self.onmessage = ({ data: m }) => {
  const began = performance.now();
  try {
    if (m.type === 'start') start(m.scene, m.particles);
    if (!S) return;
    if (m.type === 'step') { S.push = m.push; advance(m.options); }
    const [out, move] = picture(m.style); out.run = m.run; out.took = performance.now() - began; self.postMessage(out, move);
  } catch (e) { self.postMessage({ type: 'error', run: m.run, message: e.message }); }
};
