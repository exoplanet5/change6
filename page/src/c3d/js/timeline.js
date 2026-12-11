// Bottom timeline: the clock (play, speed, step), and a zoomable track with the mission phases, observing nights,
// reconstructed burns, passes behind the Moon and the playhead.  Drag to scrub, wheel to zoom, double-click to reset.
import { fmtUTC, fmtDay, MONTHS, fmtKm } from './astro.js';
import { COLORS } from './scene.js';

const MONO = 'Menlo, ui-monospace, SFMono-Regular, Consolas, monospace', DAY = 86400000;
export const SPEEDS = [[600, '10 min / s'], [3600, '1 h / s'], [21600, '6 h / s'], [86400, '1 d / s'], [259200, '3 d / s'], [864000, '10 d / s']];

export class Clock {
  constructor(t0, t1, t) { Object.assign(this, { t0, t1, t, rate: 21600, playing: false }); }
  clamp(t) { return Math.max(this.t0, Math.min(this.t1, t)); }
  set(t) { this.t = this.clamp(Number.isFinite(t) ? t : this.t); }
  // dt: wall seconds since the last frame (capped, so a background tab does not jump)
  tick(dt) {
    if (!this.playing) return false;
    const t = this.clamp(this.t + this.rate * Math.min(dt, .1) * 1000);
    if (t >= this.t1) this.playing = false;
    const changed = t !== this.t; this.t = t; return changed;
  }
}

export class Timeline {
  constructor(canvas, tip, eph, clock, onSeek) {
    this.c = canvas; this.tip = tip; this.eph = eph; this.clock = clock; this.onSeek = onSeek;
    this.v0 = eph.t0; this.v1 = eph.t1;
    const d = eph.data;
    this.events = [
      ...d.burns.map(b => ({ t: b.t_ms, kind: 'burn', text: `Burn ${b.dv_ms.toFixed(2)} m/s (reconstructed)`, dv: b.dv_ms })),
      ...d.passes.map(p => ({ t: p.t_ms, kind: p.flyby ? 'flyby' : 'pass', pred: p.predicted,
        text: p.flyby ? `Lunar flyby, ${fmtKm(p.d_km)} from the Moon’s centre (${fmtKm(d.flyby.alt_km)} altitude)`
          : `Pass ${p.behind ? 'behind' : 'by'} the Moon at ${fmtKm(p.d_km)}${p.predicted ? ' (predicted)' : ''}` })),
    ].sort((a, b) => a.t - b.t);
    const tAt = e => { const r = canvas.getBoundingClientRect(); return this.v0 + (e.clientX - r.left) / r.width * (this.v1 - this.v0); };
    canvas.addEventListener('pointerdown', e => { canvas.setPointerCapture(e.pointerId); this.drag = true; onSeek(tAt(e)); });
    canvas.addEventListener('pointermove', e => { if (this.drag) onSeek(tAt(e)); this.hover(e, tAt(e)); });
    canvas.addEventListener('pointerup', () => { this.drag = false; });
    this.idle = 'drag to scrub · wheel to zoom · double-click to reset';
    tip.textContent = this.idle;
    canvas.addEventListener('pointerleave', () => { tip.textContent = this.idle; tip.classList.remove('live'); });
    canvas.addEventListener('dblclick', () => { this.v0 = eph.t0; this.v1 = eph.t1; this.draw(); });
    canvas.addEventListener('wheel', e => {
      e.preventDefault();
      const t = tAt(e), k = Math.exp(e.deltaY * .0022), span = Math.max(2 * DAY, Math.min(eph.t1 - eph.t0, (this.v1 - this.v0) * k)), f = (t - this.v0) / (this.v1 - this.v0);
      this.v0 = Math.max(eph.t0, Math.min(eph.t1 - span, t - f * span)); this.v1 = this.v0 + span; this.draw();
    }, { passive: false });
    new ResizeObserver(() => this.draw()).observe(canvas);
  }

  // Keep the playhead inside a zoomed window.
  follow() {
    const t = this.clock.t, span = this.v1 - this.v0;
    if (span >= this.eph.t1 - this.eph.t0 - 1) return;
    if (t > this.v1 - span * .04 || t < this.v0) { this.v0 = Math.max(this.eph.t0, Math.min(this.eph.t1 - span, t - span * (t < this.v0 ? .5 : .15))); this.v1 = this.v0 + span; }
  }

  nearest(t, px) {
    const tol = px * (this.v1 - this.v0) / this.c.clientWidth; let best = null;
    for (const e of this.events) if (Math.abs(e.t - t) < tol && (!best || Math.abs(e.t - t) < Math.abs(best.t - t))) best = e;
    return best;
  }
  hover(e, t) {
    const r = this.c.getBoundingClientRect(), ev = this.nearest(t, 6), d = this.eph.data;
    const night = d.obs.find(o => t >= o.t0_ms - 6 * 3600000 && t <= o.t1_ms + 6 * 3600000);
    let text = fmtUTC(t, false) + ' UTC';
    if (ev) text = `${fmtUTC(ev.t, false)} UTC · ${ev.text}`;
    else if (night && e.clientY - r.top < 16) text += ` · ${night.n} position${night.n > 1 ? 's' : ''} measured`;
    this.tip.textContent = text; this.tip.classList.add('live');
  }
  step(dir) {
    const t = this.clock.t, list = this.events;
    const e = dir > 0 ? list.find(x => x.t > t + 1000) : [...list].reverse().find(x => x.t < t - 1000);
    if (e) this.onSeek(e.t);
  }

  draw() {
    const c = this.c, dpr = Math.min(devicePixelRatio || 1, 2), w = c.clientWidth, h = c.clientHeight; if (!w) return;
    if (c.width !== Math.round(w * dpr) || c.height !== Math.round(h * dpr)) { c.width = Math.round(w * dpr); c.height = Math.round(h * dpr); }
    const g = c.getContext('2d'); g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, w, h);
    const d = this.eph.data, v0 = this.v0, v1 = this.v1, X = t => (t - v0) / (v1 - v0) * w, span = (v1 - v0) / DAY;
    const low = h < 60, yObs = low ? 2 : 3, yBand = low ? 10 : 13, hBand = low ? 13 : 15, yEv = low ? 29 : 37, yPass = h < 50 ? yEv : yEv + (low ? 8 : 10), yAx = h - (low ? 2 : 4);
    let lastLabel = -1e9;
    // month grid and labels (days when zoomed in)
    g.font = `10px ${MONO}`; g.textBaseline = 'alphabetic';
    const a = new Date(v0); let m = Date.UTC(a.getUTCFullYear(), a.getUTCMonth(), 1);
    while (m <= v1) {
      const dt = new Date(m), x = X(m);
      if (x >= -60) {
        g.fillStyle = 'rgba(160,180,200,.28)'; g.fillRect(Math.round(x), yObs, 1, yAx - 14);
        const roomy = X(Date.UTC(dt.getUTCFullYear(), dt.getUTCMonth() + 1, 1)) - x > 62;
        const text = roomy && (dt.getUTCMonth() === 0 || x < 30) ? `${MONTHS[dt.getUTCMonth()]} ${dt.getUTCFullYear()}` : MONTHS[dt.getUTCMonth()], lx = Math.max(3, x + 4);
        if (lx - lastLabel > 30) { g.fillStyle = '#9aa4ae'; g.textAlign = 'left'; g.fillText(text, lx, yAx); lastLabel = lx + g.measureText(text).width - 24; }
      }
      m = Date.UTC(dt.getUTCFullYear(), dt.getUTCMonth() + 1, 1);
    }
    if (span < 150) {
      const every = span < 20 ? 1 : span < 60 ? 5 : 10;
      for (let t = Math.ceil(v0 / DAY) * DAY; t <= v1; t += DAY) {
        const day = new Date(t).getUTCDate(); if (day === 1 || (day - 1) % every || day > 28 && every > 1) continue;
        const x = X(t); g.fillStyle = 'rgba(160,180,200,.14)'; g.fillRect(Math.round(x), yBand, 1, yAx - 24);
        g.fillStyle = '#7b8794'; g.textAlign = 'left'; g.fillText(String(day), x + 3, yAx);
      }
    }
    // phases; dashed where the track is not constrained by data
    for (const p of d.phases) {
      const x0 = Math.max(-2, X(p.t0_ms)), x1 = Math.min(w + 2, X(p.t1_ms)); if (x1 < 0 || x0 > w) continue;
      g.fillStyle = COLORS[p.key]; g.globalAlpha = .82; g.fillRect(x0, yBand, Math.max(1, x1 - x0 - 1), hBand); g.globalAlpha = 1;
      g.save(); g.beginPath(); g.rect(x0, yBand, x1 - x0, hBand); g.clip();
      g.font = `600 10px ${MONO}`; g.fillStyle = '#0b0f14'; g.textAlign = 'left';
      if (x1 - x0 > g.measureText(p.label).width + 10) g.fillText(p.label, x0 + 5, yBand + 11);
      g.restore();
    }
    for (const q of d.quality) {
      if (q.key === 'fit') continue;
      const x0 = Math.max(0, X(q.t0_ms)), x1 = Math.min(w, X(q.t1_ms)); if (x1 <= x0) continue;
      g.save(); g.beginPath(); g.rect(x0, yBand, x1 - x0, hBand); g.clip(); g.strokeStyle = 'rgba(8,11,15,.5)'; g.lineWidth = 2;
      for (let x = x0 - hBand; x < x1; x += 7) { g.beginPath(); g.moveTo(x, yBand + hBand); g.lineTo(x + hBand, yBand); g.stroke(); }
      g.restore();
    }
    // observing nights
    g.fillStyle = '#e8eaed';
    for (const o of d.obs) { const x0 = X(o.t0_ms), x1 = X(o.t1_ms); if (x1 < 0 || x0 > w) continue; g.fillRect(Math.round(x0) - .5, yObs, Math.max(1.6, x1 - x0), 7); }
    // events
    for (const e of this.events) {
      const x = X(e.t); if (x < -6 || x > w + 6) continue;
      if (e.kind === 'burn') {
        const s = 3 + Math.min(4, Math.sqrt(e.dv) * 2.4);
        g.beginPath(); g.moveTo(x, yEv - s); g.lineTo(x + s * .8, yEv + s * .7); g.lineTo(x - s * .8, yEv + s * .7); g.closePath(); g.fillStyle = '#ffb84f'; g.fill();
      } else if (e.kind === 'flyby') {
        g.beginPath(); for (let i = 0; i < 10; i++) { const r = i % 2 ? 2.6 : 6, an = i * Math.PI / 5 - Math.PI / 2; g.lineTo(x + r * Math.cos(an), yPass + r * Math.sin(an)); }
        g.closePath(); g.fillStyle = '#ffffff'; g.fill();
      } else {
        g.beginPath(); g.arc(x, yPass, low ? 2.2 : 2.6, 0, 2 * Math.PI);
        if (e.pred) { g.strokeStyle = '#c9d1d9'; g.lineWidth = 1.2; g.stroke(); } else { g.fillStyle = '#c9d1d9'; g.fill(); }
      }
    }
    // wall clock and playhead
    const now = Date.now();
    if (now > v0 && now < v1) { g.fillStyle = 'rgba(122,217,122,.9)'; g.fillRect(Math.round(X(now)), yObs, 1, yAx - 14); }
    const x = X(this.clock.t);
    g.fillStyle = '#ffffff'; g.fillRect(Math.round(x) - 1, 0, 2, h - 14);
    g.beginPath(); g.moveTo(x - 5, 0); g.lineTo(x + 5, 0); g.lineTo(x, 6); g.closePath(); g.fill();
  }
}

export const describeDay = fmtDay;
