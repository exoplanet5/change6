// Small world map (equirectangular) for picking the site: day and night, the Sun 0° terminator (solid #ffd54f) and
// the Sun -12° nautical line (solid #4fc3f7), the sub-points of the Sun, the Moon and the orbiter, and the zone
// where the orbiter stands at least 10° above the horizon.  Click or drag to move the site.
import * as A from './astro.js';

const MONO = 'Menlo, ui-monospace, SFMono-Regular, Consolas, monospace';

export class WorldMap {
  constructor(canvas, image, onPick) {
    this.canvas = canvas; this.image = image; this.onPick = onPick;
    const pick = e => {
      const r = canvas.getBoundingClientRect(), lon = ((e.clientX - r.left) / r.width - .5) * 360, lat = (.5 - (e.clientY - r.top) / r.height) * 180;
      onPick(Math.max(-89.9, Math.min(89.9, lat)), Math.max(-180, Math.min(180, lon)));
    };
    // Mouse and pen: press or drag.  Touch: a tap only, so a finger that starts on the map can still scroll the page.
    canvas.addEventListener('pointerdown', e => {
      if (e.pointerType === 'touch') { this.tap = [e.clientX, e.clientY]; return; }
      canvas.setPointerCapture(e.pointerId); this.drag = true; pick(e);
    });
    canvas.addEventListener('pointermove', e => { if (this.drag) pick(e); });
    canvas.addEventListener('pointerup', e => {
      if (this.tap && Math.hypot(e.clientX - this.tap[0], e.clientY - this.tap[1]) < 10) pick(e);
      this.drag = false; this.tap = null;
    });
    canvas.addEventListener('pointercancel', () => { this.drag = false; this.tap = null; });
    image.addEventListener('load', () => this.last && this.draw(...this.last), { once: true });
  }

  // Small circle of angular radius rho (deg) about (lat0, lon0): [[lon, lat], ...]
  circle(lat0, lon0, rho, n = 181) {
    const p0 = lat0 * A.D2R, r = rho * A.D2R, out = [];
    for (let i = 0; i < n; i++) {
      const b = i / (n - 1) * 2 * Math.PI, lat = Math.asin(Math.sin(p0) * Math.cos(r) + Math.cos(p0) * Math.sin(r) * Math.cos(b));
      const lon = lon0 * A.D2R + Math.atan2(Math.sin(b) * Math.sin(r) * Math.cos(p0), Math.cos(r) - Math.sin(p0) * Math.sin(lat));
      out.push([((lon * A.R2D + 540) % 360) - 180, lat * A.R2D]);
    }
    return out;
  }

  draw(site, sub, ce6RangeKm) {
    this.last = [site, sub, ce6RangeKm];
    const c = this.canvas, dpr = Math.min(devicePixelRatio || 1, 2), w = c.clientWidth, h = c.clientHeight;
    if (!w || !h) return;
    if (c.width !== Math.round(w * dpr)) { c.width = Math.round(w * dpr); c.height = Math.round(h * dpr); }
    const g = c.getContext('2d'); g.setTransform(dpr, 0, 0, dpr, 0, 0);
    const X = lon => (lon + 180) / 360 * w, Y = lat => (90 - lat) / 180 * h;
    g.fillStyle = '#0b1622'; g.fillRect(0, 0, w, h);
    if (this.image.complete && this.image.naturalWidth) { g.globalAlpha = .82; g.drawImage(this.image, 0, 0, w, h); g.globalAlpha = 1; }
    // night side, column by column: the terminator latitude at each longitude
    const sd = sub.sun.lat * A.D2R, td = Math.tan(Math.abs(sd) < 1e-4 ? 1e-4 : sd);
    g.fillStyle = 'rgba(4,8,14,.58)';
    for (let x = 0; x < w; x += 2) {
      const H = ((x + 1) / w * 360 - 180 - sub.sun.lon) * A.D2R, lt = Math.atan(-Math.cos(H) / td) * A.R2D, y = Y(lt);
      if (sd > 0) g.fillRect(x, y, 2, h - y); else g.fillRect(x, 0, 2, y);
    }
    const poly = (pts, color, lw, dash = []) => {
      g.beginPath(); let prev = null;
      for (const p of pts) { if (prev && Math.abs(p[0] - prev[0]) < 180) { g.moveTo(X(prev[0]), Y(prev[1])); g.lineTo(X(p[0]), Y(p[1])); } prev = p; }
      g.setLineDash(dash); g.strokeStyle = color; g.lineWidth = lw; g.stroke(); g.setLineDash([]);
    };
    poly(this.circle(sub.sun.lat, sub.sun.lon, 102), '#4fc3f7', 1.1);
    poly(this.circle(sub.sun.lat, sub.sun.lon, 90), '#ffd54f', 1.3);
    // orbiter at least 10 deg up: angular radius about its sub-point (parallax included)
    const e = 10 * A.D2R, rho = (Math.acos(A.RE_KM * Math.cos(e) / ce6RangeKm) - e) * A.R2D;
    poly(this.circle(sub.ce6.lat, sub.ce6.lon, rho), 'rgba(232,234,237,.9)', 1.1, [4, 3]);
    const dot = (p, r, fill, ring) => {
      g.beginPath(); g.arc(X(p.lon), Y(p.lat), r, 0, 2 * Math.PI); g.fillStyle = fill; g.fill();
      g.lineWidth = 1.2; g.strokeStyle = ring || 'rgba(8,11,15,.9)'; g.stroke();
    };
    dot(sub.sun, 4, '#ffd54f'); dot(sub.moon, 3.6, '#c9d1d9'); dot(sub.ce6, 3.4, '#4fc3f7');
    const sx = X(site.lon), sy = Y(site.lat);
    g.strokeStyle = 'rgba(8,11,15,.9)'; g.lineWidth = 3.4; g.beginPath(); g.moveTo(sx - 7, sy); g.lineTo(sx + 7, sy); g.moveTo(sx, sy - 7); g.lineTo(sx, sy + 7); g.stroke();
    g.strokeStyle = '#ffffff'; g.lineWidth = 1.4; g.stroke();
    g.beginPath(); g.arc(sx, sy, 3.2, 0, 2 * Math.PI); g.strokeStyle = '#ffffff'; g.stroke();
  }
}
