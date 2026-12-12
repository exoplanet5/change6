// Ground-site sky panels (2D canvas), all for one site and the page time:
//   dome   all-sky alt-az chart (zenith centred, north up, east left) with the orbiter, the Moon, the Sun and the
//          figure-8: the orbiter's path relative to the Moon over one revolution, as it hangs on the Moon now;
//   around the Moon   the same sky re-centred on the Moon (azimuthal equidistant, 70 deg radius), so the whole
//          figure-8 shows together with the horizon that cuts it;
//   strip  altitude of the orbiter and the Moon over +-12 h with the twilight stages.
// Chart drawing follows the launch-page template's skychart.js (SatObserver-MX palette).
import * as A from './astro.js';
import { PERIOD_D, rotatingBasis } from './ephem.js';

const MONO = 'Menlo, ui-monospace, SFMono-Regular, Consolas, monospace', DAY = 86400000;
const C = { ce6: '#4fc3f7', moon: '#c9d1d9', sun: '#ffd54f', grid: 'rgba(160,180,200,.22)', ink: '#e8eaed', dim: '#9aa4ae', lag: '#ffe9a6', line: 'rgba(90,123,184,.55)' };
const skyBg = a => a >= 0 ? '#1e3348' : a >= -6 ? '#182a3c' : a >= -12 ? '#131f2e' : a >= -18 ? '#0e1620' : '#0a0e13';
const magLimit = a => a >= 0 ? -9 : a >= -6 ? 1.6 : a >= -12 ? 3.6 : 5.3;

// A hidden panel (display: none) has a canvas of zero size: `ok` is false and the caller draws nothing.
function fit(canvas) {
  const dpr = Math.min(devicePixelRatio || 1, 2), w = canvas.clientWidth, h = canvas.clientHeight;
  if (w < 40 || h < 30) return { ok: false };
  if (canvas.width !== Math.round(w * dpr) || canvas.height !== Math.round(h * dpr)) { canvas.width = Math.round(w * dpr); canvas.height = Math.round(h * dpr); }
  const g = canvas.getContext('2d'); g.setTransform(dpr, 0, 0, dpr, 0, 0); return { g, w, h, ok: true };
}
function halo(g, text, x, y, color = C.ink, align = 'left', font = `10px ${MONO}`) {
  g.font = font; g.textAlign = align; g.textBaseline = 'middle'; g.lineWidth = 3; g.strokeStyle = 'rgba(8,11,15,.9)'; g.lineJoin = 'round';
  g.strokeText(text, x, y); g.fillStyle = color; g.fillText(text, x, y);
}
// Moon disc with its phase: k illuminated fraction, ang the canvas direction (rad) from the Moon to the Sun.
function drawMoon(g, x, y, r, k, ang) {
  g.save(); g.translate(x, y); g.rotate(ang);
  g.beginPath(); g.arc(0, 0, r, 0, 2 * Math.PI); g.fillStyle = '#3a4048'; g.fill();
  g.beginPath(); g.arc(0, 0, r, -Math.PI / 2, Math.PI / 2); g.fillStyle = '#eef1f4'; g.fill();
  g.beginPath(); g.ellipse(0, 0, r * Math.abs(1 - 2 * k), r, 0, 0, 2 * Math.PI); g.fillStyle = k > .5 ? '#eef1f4' : '#3a4048'; g.fill();
  g.beginPath(); g.arc(0, 0, r, 0, 2 * Math.PI); g.lineWidth = 1; g.strokeStyle = 'rgba(8,11,15,.9)'; g.stroke();
  g.restore();
}
function marker(g, x, y, color = C.ce6) {
  g.beginPath(); g.arc(x, y, 6.5, 0, 2 * Math.PI); g.lineWidth = 3.4; g.strokeStyle = 'rgba(8,11,15,.9)'; g.stroke();
  g.lineWidth = 1.6; g.strokeStyle = color; g.stroke();
  g.beginPath(); g.arc(x, y, 2.2, 0, 2 * Math.PI); g.fillStyle = color; g.fill();
}
function diamond(g, x, y, s, color) { g.beginPath(); g.moveTo(x, y - s); g.lineTo(x + s, y); g.lineTo(x, y + s); g.lineTo(x - s, y); g.closePath(); g.lineWidth = 1.2; g.strokeStyle = color; g.stroke(); }

export class SkyPanels {
  constructor(el, eph, stars, ref, onTime) {
    this.el = el; this.eph = eph; this.onTime = onTime; this.zenithUp = true;
    this.stars = stars.map(([ra, dec, m]) => ({ v: A.raDecVec(ra, dec), m }));
    this.lines = ref.lines.map(l => l.map(([ra, dec]) => A.raDecVec(ra, dec)));
    this.names = ref.names.map(([ra, dec, n]) => ({ v: A.raDecVec(ra, dec), n }));
    this.Q = new Float64Array(9);
    el.strip.addEventListener('click', e => {
      const r = el.strip.getBoundingClientRect(); this.onTime(this.t + ((e.clientX - r.left) / r.width - .5) * DAY);
    });
    el.orient.addEventListener('click', () => { this.zenithUp = !this.zenithUp; this.update(this.t); });
  }
  setSite(site) { this.site = site; }

  // Everything the panels and the readout need at time t.
  compute(t) {
    const eph = this.eph, site = this.site, Q = A.earthRotation(t, this.Q);
    const moon = eph.moon(t), sun = eph.sun(t), c0 = eph.ce6(t);
    const tau = A.look(site, Q, c0).range / A.C_KMS, ce6 = eph.ce6(t - tau * 1000);           // astrometric: light-time, no aberration
    const s = { t, Q, ce6: A.look(site, Q, ce6, {}), moon: A.look(site, Q, moon, {}), sun: A.look(site, Q, sun, {}) };
    s.sepMoon = A.sepDeg(s.ce6.vec, s.moon.vec);
    s.moonRadius = Math.asin(A.RM_KM / s.moon.range) * A.R2D;
    s.occulted = s.sepMoon < s.moonRadius && s.ce6.range > s.moon.range;
    const ms = [s.sun.vec[0] - s.moon.vec[0], s.sun.vec[1] - s.moon.vec[1], s.sun.vec[2] - s.moon.vec[2]];
    s.moonLit = (1 + Math.cos(A.sepDeg(ms, s.moon.vec.map(x => -x)) * A.D2R)) / 2;
    const cs = [s.sun.vec[0] - s.ce6.vec[0], s.sun.vec[1] - s.ce6.vec[1], s.sun.vec[2] - s.ce6.vec[2]];
    s.phase = A.sepDeg(cs, s.ce6.vec.map(x => -x)); s.elong = A.sepDeg(s.sun.vec, s.ce6.vec);
    // sky motion over +-30 s
    const a = A.look(site, A.earthRotation(t - 30000), eph.ce6(t - 30000 - tau * 1000), {}), b = A.look(site, A.earthRotation(t + 30000), eph.ce6(t + 30000 - tau * 1000), {});
    const dra = (((b.ra - a.ra + 540) % 360) - 180) * Math.cos(s.ce6.dec * A.D2R) * 3600, ddec = (b.dec - a.dec) * 3600;
    s.rate = Math.hypot(dra, ddec); s.pa = (Math.atan2(dra, ddec) * A.R2D + 360) % 360;
    // the figure-8: path relative to the Moon over one revolution, in today's Earth-Moon geometry
    const half = PERIOD_D / 2 * DAY, p = eph.relativePath(t, half, half, 3600000);
    s.path = { n: p.n, times: p.times, look: Array.from({ length: p.n }, (_, i) => A.look(site, Q, [p.xyz[3 * i], p.xyz[3 * i + 1], p.xyz[3 * i + 2]], {})) };
    // Moon's orbit plane and L4 / L5 for the Moon-centred panel
    const R = rotatingBasis(eph.moon(t)), d = Math.hypot(moon[0], moon[1], moon[2]);
    s.orbit = Array.from({ length: 73 }, (_, i) => { const a2 = i * 5 * A.D2R, x = Math.cos(a2), y = Math.sin(a2); return A.look(site, Q, [d * (R[0] * x + R[3] * y), d * (R[1] * x + R[4] * y), d * (R[2] * x + R[5] * y)], {}); });
    s.L4 = s.orbit[12]; s.L5 = s.orbit[60];
    s.state = s.occulted ? 'behind the Moon' : s.ce6.alt < 0 ? 'below the horizon' : s.sun.alt > -0.833 ? 'up in daylight'
      : s.sun.alt > -12 ? 'up in twilight' : s.ce6.alt < 10 ? 'up, below 10°' : 'observable';
    return s;
  }

  update(t) {
    if (!this.site) return;
    this.t = t; const s = this.s = this.compute(t);
    this.drawDome(s); this.drawAround(s); this.drawStrip(s); this.readout(s);
    return s;
  }

  // ------------------------------------------------------------------ all-sky dome
  drawDome(s) {
    const { g, w, h, ok } = fit(this.el.dome); if (!ok) return;
    const cx = w / 2, cy = h / 2, R = Math.min(w, h) / 2 - 15, site = this.site, Q = s.Q;
    const xy = (alt, az) => { const r = (90 - alt) / 90 * R, a = az * A.D2R; return [cx - r * Math.sin(a), cy - r * Math.cos(a)]; };
    g.clearRect(0, 0, w, h);
    g.beginPath(); g.arc(cx, cy, R, 0, 2 * Math.PI); g.fillStyle = skyBg(s.sun.alt); g.fill();
    g.save(); g.beginPath(); g.arc(cx, cy, R, 0, 2 * Math.PI); g.clip();
    g.strokeStyle = C.grid; g.lineWidth = 1;
    for (const alt of [30, 60]) { g.beginPath(); g.arc(cx, cy, (90 - alt) / 90 * R, 0, 2 * Math.PI); g.stroke(); }
    for (let az = 0; az < 360; az += 45) { const [x, y] = xy(0, az); g.beginPath(); g.moveTo(cx, cy); g.lineTo(x, y); g.stroke(); }
    const lim = magLimit(s.sun.alt), o = {};
    if (lim > 0) {
      g.strokeStyle = C.line; g.lineWidth = .8; g.beginPath();
      for (const l of this.lines) {
        let prev = null;
        for (const v of l) { A.lookDir(site, Q, v, o); const p = o.alt > -2 ? xy(o.alt, o.az) : null; if (p && prev) { g.moveTo(prev[0], prev[1]); g.lineTo(p[0], p[1]); } prev = p; }
      }
      g.globalAlpha = Math.min(1, (lim - 1) / 4); g.stroke(); g.globalAlpha = 1;
      g.fillStyle = '#eef2ff';
      for (const st of this.stars) {
        if (st.m > lim) continue;
        A.lookDir(site, Q, st.v, o); if (o.alt <= 0) continue;
        const [x, y] = xy(o.alt, o.az), r = Math.max(.5, .42 * (5.9 - st.m));
        g.globalAlpha = Math.max(.35, Math.min(1, .35 + .16 * (5.5 - st.m)));
        g.beginPath(); g.arc(x, y, r, 0, 2 * Math.PI); g.fill();
      }
      g.globalAlpha = 1;
    }
    // figure-8 (above the horizon only)
    this.path(g, s, l => l.alt > 0 ? xy(l.alt, l.az) : null);
    g.restore();
    g.beginPath(); g.arc(cx, cy, R, 0, 2 * Math.PI); g.strokeStyle = '#5b6875'; g.lineWidth = 1.2; g.stroke();
    for (const [az, n] of [[0, 'N'], [90, 'E'], [180, 'S'], [270, 'W']]) { const a = az * A.D2R; halo(g, n, cx - (R + 8) * Math.sin(a), cy - (R + 8) * Math.cos(a), C.dim, 'center', `600 10px ${MONO}`); }
    halo(g, '30°', cx + 3, cy - 60 / 90 * R - 6, 'rgba(160,180,200,.6)', 'left', `9px ${MONO}`);
    halo(g, '60°', cx + 3, cy - 30 / 90 * R - 6, 'rgba(160,180,200,.6)', 'left', `9px ${MONO}`);
    if (s.sun.alt > -0.9) { const [x, y] = xy(Math.max(0, s.sun.alt), s.sun.az); g.beginPath(); g.arc(x, y, 6, 0, 2 * Math.PI); g.fillStyle = C.sun; g.fill(); halo(g, 'Sun', x + 9, y, C.sun); }
    if (s.moon.alt > 0) {
      const [x, y] = xy(s.moon.alt, s.moon.az), t = this.toward(s.moon.vec, s.sun.vec), l = A.lookDir(site, Q, t, {}), [x2, y2] = xy(l.alt, l.az);
      drawMoon(g, x, y, 6.5, s.moonLit, Math.atan2(y2 - y, x2 - x)); halo(g, 'Moon', x + 10, y + 9, C.moon);
    }
    if (s.ce6.alt > 0) { const [x, y] = xy(s.ce6.alt, s.ce6.az); marker(g, x, y); halo(g, 'CE-6', x + 10, y - 9, C.ce6, 'left', `600 10px ${MONO}`); }
    else {       // under the horizon: a tick on the rim at its azimuth
      const a = s.ce6.az * A.D2R, x = cx - R * Math.sin(a), y = cy - R * Math.cos(a);
      g.beginPath(); g.moveTo(x, y); g.lineTo(cx - (R - 9) * Math.sin(a), cy - (R - 9) * Math.cos(a)); g.strokeStyle = C.ce6; g.lineWidth = 2; g.stroke();
      halo(g, `CE-6 ${s.ce6.alt.toFixed(0)}°`, cx - (R - 13) * Math.sin(a), cy - (R - 13) * Math.cos(a), C.ce6, Math.sin(a) > .3 ? 'left' : Math.sin(a) < -.3 ? 'right' : 'center', `9px ${MONO}`);
    }
    halo(g, 'ALL-SKY', 4, 9, C.dim, 'left', `600 9px ${MONO}`); halo(g, `${A.twilight(s.sun.alt)} · Sun ${s.sun.alt >= 0 ? '+' : '−'}${Math.abs(s.sun.alt).toFixed(0)}°`, w - 4, 9, C.dim, 'right', `9px ${MONO}`);
  }

  // Direction 1 deg from a toward b (for the bright limb of the Moon).
  toward(a, b) {
    const an = A.norm(a), bn = A.norm(b), u = a.map(x => x / an), k = A.dot(u, b) / bn, p = [b[0] / bn - k * u[0], b[1] / bn - k * u[1], b[2] / bn - k * u[2]], pn = A.norm(p) || 1;
    return [u[0] + .0175 * p[0] / pn, u[1] + .0175 * p[1] / pn, u[2] + .0175 * p[2] / pn];
  }

  // The figure-8 polyline: past half solid, coming half dashed; proj(look) -> [x, y] or null.
  path(g, s, proj) {
    const P = s.path; let j = 0;
    while (j < P.n - 1 && P.times[j + 1] <= s.t) j++;
    for (const future of [false, true]) {
      g.beginPath(); let prev = null;
      for (let i = future ? j : 0; i <= (future ? P.n - 1 : j); i++) {
        const p = proj(P.look[i]);
        if (p && prev && Math.hypot(p[0] - prev[0], p[1] - prev[1]) < 80) { g.moveTo(prev[0], prev[1]); g.lineTo(p[0], p[1]); }
        prev = p;
      }
      g.setLineDash(future ? [4, 3] : []); g.lineWidth = future ? 1.2 : 1.7; g.strokeStyle = future ? 'rgba(79,195,247,.7)' : C.ce6; g.stroke();
    }
    g.setLineDash([]);
  }

  // ------------------------------------------------------------------ around the Moon
  drawAround(s) {
    const { g, w, h, ok } = fit(this.el.around); if (!ok) return;
    const cx = w / 2, cy = h / 2, FIELD = 70, k = (h / 2 - 6) / 66, site = this.site, Q = s.Q;
    const m = s.moon.vec.map(x => x / A.norm(s.moon.vec));
    const zen = A.mulT(Q, site.U), ref = this.zenithUp ? zen : [0, 0, 1];
    const rd = A.dot(ref, m); let up = [ref[0] - rd * m[0], ref[1] - rd * m[1], ref[2] - rd * m[2]]; const un = A.norm(up) || 1; up = up.map(x => x / un);
    const left = [up[1] * m[2] - up[2] * m[1], up[2] * m[0] - up[0] * m[2], up[0] * m[1] - up[1] * m[0]];      // up × m: east when north is up
    const proj = v => {
      const n = A.norm(v), c = A.dot(v, m) / n, th = Math.acos(Math.max(-1, Math.min(1, c))) * A.R2D;
      if (th > FIELD + 25) return null;
      const a = A.dot(v, left) / n, b = A.dot(v, up) / n, q = Math.hypot(a, b) || 1;
      return [cx - k * th * a / q, cy - k * th * b / q, th];
    };
    g.clearRect(0, 0, w, h); g.fillStyle = skyBg(s.sun.alt); g.fillRect(0, 0, w, h);
    // ground: cells whose direction is below the site's horizon
    g.fillStyle = 'rgba(46,36,28,.82)';
    for (let y = 0; y < h; y += 4) for (let x = 0; x < w; x += 4) {
      const dx = -(x + 2 - cx) / k, dy = -(y + 2 - cy) / k, th = Math.hypot(dx, dy) * A.D2R; if (th > Math.PI) continue;
      const sn = Math.sin(th), q = Math.hypot(dx, dy) || 1, a = sn * dx / q, b = sn * dy / q, c = Math.cos(th);
      if ((c * m[0] + a * left[0] + b * up[0]) * zen[0] + (c * m[1] + a * left[1] + b * up[1]) * zen[1] + (c * m[2] + a * left[2] + b * up[2]) * zen[2] < 0) g.fillRect(x, y, 4, 4);
    }
    g.strokeStyle = C.grid; g.lineWidth = 1; g.setLineDash([2, 3]);
    for (const r of [30, 60]) { g.beginPath(); g.arc(cx, cy, r * k, 0, 2 * Math.PI); g.stroke(); }
    g.setLineDash([]);
    for (const r of [30, 60]) halo(g, `${r}°`, cx + r * k * .707 + 3, cy + r * k * .707 + 3, 'rgba(160,180,200,.6)', 'left', `9px ${MONO}`);
    const lim = Math.min(4.9, magLimit(s.sun.alt));
    if (lim > 0) {
      g.strokeStyle = C.line; g.lineWidth = .8; g.beginPath();
      for (const l of this.lines) { let prev = null; for (const v of l) { const p = proj(v); if (p && prev && p[2] < FIELD + 20) { g.moveTo(prev[0], prev[1]); g.lineTo(p[0], p[1]); } prev = p; } }
      g.stroke(); g.fillStyle = '#eef2ff';
      for (const st of this.stars) {
        if (st.m > lim) continue; const p = proj(st.v); if (!p) continue;
        g.globalAlpha = Math.max(.35, Math.min(1, .35 + .16 * (5.5 - st.m))); g.beginPath(); g.arc(p[0], p[1], Math.max(.5, .42 * (5.9 - st.m)), 0, 2 * Math.PI); g.fill();
      }
      g.globalAlpha = 1;
    }
    // horizon, the Moon's orbit plane, L4 / L5
    g.beginPath(); let prev = null;
    for (let az = 0; az <= 360; az += 2) {
      const a = az * A.D2R, e = [site.N[0] * Math.cos(a) + site.E[0] * Math.sin(a), site.N[1] * Math.cos(a) + site.E[1] * Math.sin(a), site.N[2] * Math.cos(a) + site.E[2] * Math.sin(a)];
      const p = proj(A.mulT(Q, e)); if (p && prev) { g.moveTo(prev[0], prev[1]); g.lineTo(p[0], p[1]); } prev = p;
    }
    g.strokeStyle = '#b08d57'; g.lineWidth = 1.3; g.stroke();
    g.beginPath(); prev = null;
    for (const l of s.orbit) { const p = proj(l.vec); if (p && prev) { g.moveTo(prev[0], prev[1]); g.lineTo(p[0], p[1]); } prev = p; }
    g.strokeStyle = 'rgba(201,209,217,.35)'; g.lineWidth = 1; g.stroke();
    for (const [key, l] of [['L4', s.L4], ['L5', s.L5]]) { const p = proj(l.vec); if (p) { diamond(g, p[0], p[1], 4, C.lag); halo(g, key, p[0] + 7, p[1], C.lag, 'left', `9px ${MONO}`); } }
    this.path(g, s, l => proj(l.vec));
    const ps = proj(s.sun.vec); if (ps && ps[2] < FIELD + 10) { g.beginPath(); g.arc(ps[0], ps[1], 6, 0, 2 * Math.PI); g.fillStyle = C.sun; g.fill(); halo(g, 'Sun', ps[0] + 9, ps[1], C.sun); }
    const pt = proj(this.toward(s.moon.vec, s.sun.vec)); drawMoon(g, cx, cy, 6.5, s.moonLit, Math.atan2(pt[1] - cy, pt[0] - cx));
    const pc = proj(s.ce6.vec);
    if (pc) { marker(g, pc[0], pc[1]); halo(g, 'CE-6', pc[0] + 10, pc[1] - 9, C.ce6, 'left', `600 10px ${MONO}`); }
    halo(g, w < 230 ? 'MOON' : 'AROUND THE MOON', 4, 9, C.dim, 'left', `600 9px ${MONO}`);
    this.el.orient.textContent = this.zenithUp ? 'zenith up' : 'north up';
  }

  // ------------------------------------------------------------------ altitude over +-12 h
  drawStrip(s) {
    const { g, w, h, ok } = fit(this.el.strip); if (!ok) return;
    const eph = this.eph, site = this.site, N = 96, top = 4, bot = h - 12;
    const y = alt => bot - (Math.max(-15, Math.min(90, alt)) + 15) / 105 * (bot - top), Q = new Float64Array(9), o = {};
    const ce = [], mo = [];
    g.clearRect(0, 0, w, h);
    for (let i = 0; i <= N; i++) {
      const t = s.t + (i / N - .5) * DAY, x0 = i / N * w; A.earthRotation(t, Q);
      const sa = A.look(site, Q, eph.sun(eph.clamp(t)), o).alt; g.fillStyle = skyBg(sa); g.fillRect(x0 - w / N / 2, top, w / N + 1, bot - top);
      const ca = A.look(site, Q, eph.ce6(eph.clamp(t)), o).alt; ce.push(ca); mo.push(A.look(site, Q, eph.moon(eph.clamp(t)), o).alt);
      if (sa < -12 && ca > 10 && t >= eph.t0 && t <= eph.t1) { g.fillStyle = C.ce6; g.fillRect(x0 - w / N / 2, top, w / N + 1, 2.5); }
    }
    g.fillStyle = 'rgba(46,36,28,.8)'; g.fillRect(0, y(0), w, bot - y(0));
    g.strokeStyle = 'rgba(160,180,200,.35)'; g.lineWidth = 1; g.setLineDash([2, 3]); g.beginPath(); g.moveTo(0, y(10)); g.lineTo(w, y(10)); g.stroke(); g.setLineDash([]);
    const curve = (arr, color, lw) => { g.beginPath(); arr.forEach((a, i) => { const x = i / N * w; i ? g.lineTo(x, y(a)) : g.moveTo(x, y(a)); }); g.strokeStyle = color; g.lineWidth = lw; g.stroke(); };
    curve(mo, 'rgba(201,209,217,.75)', 1.1); curve(ce, C.ce6, 1.8);
    g.strokeStyle = '#e8eaed'; g.lineWidth = 1; g.beginPath(); g.moveTo(w / 2, top); g.lineTo(w / 2, bot); g.stroke();
    g.beginPath(); g.arc(w / 2, y(s.ce6.alt), 3, 0, 2 * Math.PI); g.fillStyle = C.ce6; g.fill();
    g.font = `9px ${MONO}`; g.textBaseline = 'alphabetic'; g.fillStyle = C.dim;
    for (let hh = -12; hh <= 12; hh += 6) { const x = (hh / 24 + .5) * w; g.textAlign = hh === -12 ? 'left' : hh === 12 ? 'right' : 'center'; g.fillText(hh ? A.fmtHM(s.t + hh * 3600000) : 'now', x, h - 2); }
    halo(g, '10°', 3, y(10) - 6, 'rgba(160,180,200,.7)', 'left', `9px ${MONO}`);
  }

  readout(s) {
    const c = s.ce6, cls = s.state === 'observable' ? 'ok' : s.state.startsWith('up') ? 'warn' : 'off';
    this.el.readout.innerHTML =
      `<dl><dt>Orbiter</dt><dd><span class="chip ${cls}">${s.state}</span></dd>`
      + `<dt title="Topocentric astrometric place, J2000">RA Dec</dt><dd>${A.fmtRA(c.ra)} &nbsp;${A.fmtDec(c.dec)}</dd>`
      + `<dt>Alt Az</dt><dd>${c.alt >= 0 ? '+' : '−'}${Math.abs(c.alt).toFixed(1)}° · ${c.az.toFixed(1)}° ${A.compass(c.az)}</dd>`
      + `<dt>Range</dt><dd>${A.fmtKm(c.range)}</dd>`
      + `<dt>Motion</dt><dd>${s.rate.toFixed(1)}″/min · PA ${s.pa.toFixed(0)}°</dd>`
      + `<dt>Moon</dt><dd>${s.sepMoon.toFixed(1)}° off · ${(s.moonLit * 100).toFixed(0)} % lit</dd></dl>`;
  }
}
