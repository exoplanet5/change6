// Tracks of the orbiter, the Moon and the Sun (geocentric ICRF, km and km/s) and the display frames.
// Sampling is the cubic Hermite of cislunar-eye web/states.js; the rotating basis and the Lagrange roots are
// those of its frames.js and lagrange.js.  Nothing is extrapolated: times are clamped to the data span.
import { LD_KM } from './astro.js';

export const MU_EM = 0.0121506, MU_SE = 3.0404e-6, PERIOD_D = 26.82;

function decodeF32(text) {
  const bin = atob(text), bytes = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);
  return new Float32Array(bytes.buffer);
}

function hermiteInto(rv, i, u, dt, out) {
  const u2 = u * u, u3 = u2 * u, a = i * 6, b = a + 6;
  const h00 = 2 * u3 - 3 * u2 + 1, h10 = (u3 - 2 * u2 + u) * dt, h01 = -2 * u3 + 3 * u2, h11 = (u3 - u2) * dt;
  const d00 = (6 * u2 - 6 * u) / dt, d10 = 3 * u2 - 4 * u + 1, d01 = (-6 * u2 + 6 * u) / dt, d11 = 3 * u2 - 2 * u;
  for (let k = 0; k < 3; k++) {
    out[k] = h00 * rv[a + k] + h10 * rv[a + k + 3] + h01 * rv[b + k] + h11 * rv[b + k + 3];
    out[k + 3] = d00 * rv[a + k] + d10 * rv[a + k + 3] + d01 * rv[b + k] + d11 * rv[b + k + 3];
  }
  return out;
}

function sampleGrid(g, t, out) {
  const x = (Math.max(g.t0, Math.min(g.t1, t)) - g.t0) / 1000 / g.step, i = Math.max(0, Math.min(g.n - 2, Math.floor(x)));
  return hermiteInto(g.rv, i, x - i, g.step, out);
}

// Rows x = unit(r), y = z × x, z = unit(r × v) of a state, row-major.
export function rotatingBasis(s, out = new Float64Array(9)) {
  const rn = Math.hypot(s[0], s[1], s[2]);
  const hx = s[1] * s[5] - s[2] * s[4], hy = s[2] * s[3] - s[0] * s[5], hz = s[0] * s[4] - s[1] * s[3], hn = Math.hypot(hx, hy, hz);
  const x0 = s[0] / rn, x1 = s[1] / rn, x2 = s[2] / rn, z0 = hx / hn, z1 = hy / hn, z2 = hz / hn;
  out[0] = x0; out[1] = x1; out[2] = x2;
  out[3] = z1 * x2 - z2 * x1; out[4] = z2 * x0 - z0 * x2; out[5] = z0 * x1 - z1 * x0;
  out[6] = z0; out[7] = z1; out[8] = z2;
  return out;
}

function newton(f, df, g) {
  for (let k = 0; k < 100; k++) { const d = f(g) / df(g); g -= d; if (Math.abs(d) < 1e-16) break; }
  return g;
}
// Collinear roots: distances of L1, L2 from the secondary and of L3 from the primary, in units of the separation.
export function collinear(mu) {
  const g0 = Math.cbrt(mu / 3);
  const g1 = newton(g => g ** 5 - (3 - mu) * g ** 4 + (3 - 2 * mu) * g ** 3 - mu * g ** 2 + 2 * mu * g - mu,
    g => 5 * g ** 4 - 4 * (3 - mu) * g ** 3 + 3 * (3 - 2 * mu) * g ** 2 - 2 * mu * g + 2 * mu, g0);
  const g2 = newton(g => g ** 5 + (3 - mu) * g ** 4 + (3 - 2 * mu) * g ** 3 - mu * g ** 2 - 2 * mu * g - mu,
    g => 5 * g ** 4 + 4 * (3 - mu) * g ** 3 + 3 * (3 - 2 * mu) * g ** 2 - 2 * mu * g - 2 * mu, g0);
  const g3 = newton(g => g ** 5 + (2 + mu) * g ** 4 + (1 + 2 * mu) * g ** 3 - (1 - mu) * g ** 2 - 2 * (1 - mu) * g - (1 - mu),
    g => 5 * g ** 4 + 4 * (2 + mu) * g ** 3 + 3 * (1 + 2 * mu) * g ** 2 - 2 * (1 - mu) * g - 2 * (1 - mu), 1 - 7 * mu / 12);
  return { g1, g2, g3 };
}

export class Ephem {
  constructor(data) {
    const m = data.meta;
    this.data = data; this.t0 = m.t0_ms; this.t1 = m.t1_ms; this.step = m.step_s; this.n = m.n;
    const grid = rv => ({ t0: this.t0, t1: this.t1, step: this.step, n: this.n, rv });
    this.gCe6 = grid(decodeF32(data.grid.ce6)); this.gMoon = grid(decodeF32(data.grid.moon)); this.gSun = grid(decodeF32(data.grid.sun));
    const d = data.dense;
    this.gDense = { t0: d.t0_ms, t1: d.t0_ms + (d.n - 1) * d.step_s * 1000, step: d.step_s, n: d.n, rv: decodeF32(d.ce6) };
    this.member = decodeF32(data.member.xyz);
    this.em = collinear(MU_EM); this.se = collinear(MU_SE);
    this._m = new Float64Array(6); this._c = new Float64Array(6); this._R = new Float64Array(9);
  }
  clamp(t) { return Math.max(this.t0, Math.min(this.t1, t)); }
  ce6(t, out = new Float64Array(6)) {
    const g = this.gDense;
    return t >= g.t0 && t <= g.t1 ? sampleGrid(g, t, out) : sampleGrid(this.gCe6, t, out);
  }
  moon(t, out = new Float64Array(6)) { return sampleGrid(this.gMoon, t, out); }
  sun(t, out = new Float64Array(6)) { return sampleGrid(this.gSun, t, out); }

  // Display frame at t: F.R rows are the frame axes in ICRF, F.s the scale applied after the rotation.
  //   eci  ICRF axes, km.
  //   em   Earth-Moon rotating and pulsating: x to the Moon, z along the lunar orbit normal, lengths divided by the
  //        instantaneous Earth-Moon distance and shown at the mean distance, so the Moon and L1..L5 stay fixed.
  frame(key, t, F = { R: new Float64Array(9), s: 1 }) {
    if (key === 'eci') { F.R.fill(0); F.R[0] = F.R[4] = F.R[8] = 1; F.s = 1; return F; }
    const m = this.moon(t, this._m);
    rotatingBasis(m, F.R); F.s = LD_KM / Math.hypot(m[0], m[1], m[2]);
    return F;
  }
  // r (ICRF km) -> frame coordinates (km at display scale)
  toFrame(F, r, out = [0, 0, 0], o = 0) {
    const R = F.R, x = r[0], y = r[1], z = r[2], s = F.s;
    out[o] = s * (R[0] * x + R[1] * y + R[2] * z); out[o + 1] = s * (R[3] * x + R[4] * y + R[5] * z); out[o + 2] = s * (R[6] * x + R[7] * y + R[8] * z);
    return out;
  }
  // Orbiter in Earth-Moon rotating coordinates, unit = instantaneous Earth-Moon distance.
  synodic(t, out = [0, 0, 0]) {
    const m = this.moon(t, this._m), c = this.ce6(t, this._c), R = rotatingBasis(m, this._R), d = Math.hypot(m[0], m[1], m[2]);
    for (let k = 0; k < 3; k++) out[k] = (R[3 * k] * c[0] + R[3 * k + 1] * c[1] + R[3 * k + 2] * c[2]) / d;
    return out;
  }
  // The path relative to the Moon over [t - back, t + ahead] carried to the Earth-Moon geometry of time t:
  // geocentric ICRF km, n x 3, with the sample times.  This is the figure-8 as it hangs on the Moon now.
  relativePath(t, backMs, aheadMs, stepMs = 3600000) {
    const a = this.clamp(t - backMs), b = this.clamp(t + aheadMs), n = Math.max(2, Math.round((b - a) / stepMs) + 1);
    const m = this.moon(t, new Float64Array(6)), R = rotatingBasis(m, new Float64Array(9)), d = Math.hypot(m[0], m[1], m[2]);
    const xyz = new Float64Array(n * 3), times = new Float64Array(n), f = [0, 0, 0];
    for (let i = 0; i < n; i++) {
      const ti = a + (b - a) * i / (n - 1); times[i] = ti; this.synodic(ti, f);
      for (let k = 0; k < 3; k++) xyz[3 * i + k] = d * (R[k] * f[0] + R[3 + k] * f[1] + R[6 + k] * f[2]);
    }
    return { xyz, times, n };
  }
  // Earth-Moon L1..L5 and Sun-Earth L1, L2: geocentric ICRF km at t.
  lagrange(t) {
    const m = this.moon(t, this._m), s = this.sun(t, this._c), R = rotatingBasis(m, this._R), d = Math.hypot(m[0], m[1], m[2]);
    const at = (x, y) => [d * (R[0] * x + R[3] * y), d * (R[1] * x + R[4] * y), d * (R[2] * x + R[5] * y)];
    const { g1, g2, g3 } = this.em, c = 0.5, q = Math.sqrt(3) / 2;
    return { 'L1': at(1 - g1, 0), 'L2': at(1 + g2, 0), 'L3': at(-g3, 0), 'L4': at(c, q), 'L5': at(c, -q),
      'SE-L1': [this.se.g1 * s[0], this.se.g1 * s[1], this.se.g1 * s[2]], 'SE-L2': [-this.se.g2 * s[0], -this.se.g2 * s[1], -this.se.g2 * s[2]] };
  }
  phaseAt(t) { return this.data.phases.find(p => t >= p.t0_ms && t <= p.t1_ms) || this.data.phases.at(-1); }
  qualityAt(t) { return this.data.quality.find(p => t >= p.t0_ms && t <= p.t1_ms) || this.data.quality.at(-1); }
}
