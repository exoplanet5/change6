// Time, Earth orientation and topocentric geometry for the page.  Earth orientation is IAU 1976 precession times
// the mean sidereal angle (UT1 = UTC, no nutation, no polar motion): about 20" in alt/az, under 1" in J2000
// topocentric directions at lunar distance.  No refraction.
export const D2R = Math.PI / 180, R2D = 180 / Math.PI;
export const RE_KM = 6378.137, RM_KM = 1737.4, LD_KM = 384400, AU_KM = 149597870.7, C_KMS = 299792.458;
const J2000_MS = Date.UTC(2000, 0, 1, 12, 0, 0), F = 1 / 298.257223563, E2 = F * (2 - F), AS = D2R / 3600;

export const daysJ2000 = ms => (ms - J2000_MS) / 86400000;
export const gmstRad = ms => {
  const d = daysJ2000(ms), T = d / 36525;
  return ((((280.46061837 + 360.98564736629 * d + 0.000387933 * T * T) % 360) + 360) % 360) * D2R;
};

// Q (row-major 3x3): ICRF/J2000 -> Earth-fixed.  Q = R3(gmst) P, P the J2000 -> mean-of-date precession.
export function earthRotation(ms, out = new Float64Array(9)) {
  const T = daysJ2000(ms) / 36525;
  const zeta = (2306.2181 * T + 0.30188 * T * T + 0.017998 * T * T * T) * AS;
  const z = (2306.2181 * T + 1.09468 * T * T + 0.018203 * T * T * T) * AS;
  const th = (2004.3109 * T - 0.42665 * T * T - 0.041833 * T * T * T) * AS;
  const cz = Math.cos(zeta), sz = Math.sin(zeta), cZ = Math.cos(z), sZ = Math.sin(z), ct = Math.cos(th), st = Math.sin(th);
  const p = [cz * ct * cZ - sz * sZ, -sz * ct * cZ - cz * sZ, -st * cZ,
    cz * ct * sZ + sz * cZ, -sz * ct * sZ + cz * cZ, -st * sZ,
    cz * st, -sz * st, ct];
  const g = gmstRad(ms), c = Math.cos(g), s = Math.sin(g);
  for (let j = 0; j < 3; j++) { out[j] = c * p[j] + s * p[3 + j]; out[3 + j] = -s * p[j] + c * p[3 + j]; out[6 + j] = p[6 + j]; }
  return out;
}

export const mul = (M, v, out = [0, 0, 0]) => {
  const x = v[0], y = v[1], z = v[2];
  out[0] = M[0] * x + M[1] * y + M[2] * z; out[1] = M[3] * x + M[4] * y + M[5] * z; out[2] = M[6] * x + M[7] * y + M[8] * z;
  return out;
};
export const mulT = (M, v, out = [0, 0, 0]) => {
  const x = v[0], y = v[1], z = v[2];
  out[0] = M[0] * x + M[3] * y + M[6] * z; out[1] = M[1] * x + M[4] * y + M[7] * z; out[2] = M[2] * x + M[5] * y + M[8] * z;
  return out;
};
export const matMul = (A, B, out = new Float64Array(9)) => {
  const o = new Float64Array(9);
  for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) o[i * 3 + j] = A[i * 3] * B[j] + A[i * 3 + 1] * B[3 + j] + A[i * 3 + 2] * B[6 + j];
  out.set(o); return out;
};
export const norm = v => Math.hypot(v[0], v[1], v[2]);
export const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
export const sepDeg = (a, b) => Math.acos(Math.max(-1, Math.min(1, dot(a, b) / (norm(a) * norm(b))))) * R2D;

// WGS-84 site: Earth-fixed position (km) and the east / north / up unit vectors (Earth-fixed).
export function makeSite(latDeg, lonDeg, hKm = 0) {
  const p = latDeg * D2R, l = lonDeg * D2R, sp = Math.sin(p), cp = Math.cos(p), sl = Math.sin(l), cl = Math.cos(l);
  const N = RE_KM / Math.sqrt(1 - E2 * sp * sp);
  return { lat: latDeg, lon: lonDeg, h: hKm,
    P: [(N + hKm) * cp * cl, (N + hKm) * cp * sl, (N * (1 - E2) + hKm) * sp],
    E: [-sl, cl, 0], N: [-sp * cl, -sp * sl, cp], U: [cp * cl, cp * sl, sp] };
}

// Topocentric look at a geocentric ICRF position r (km) through Q = earthRotation(t).
// Returns alt/az (deg, az from north through east), range (km) and the J2000 topocentric RA/Dec (deg).
const _e = [0, 0, 0], _d = [0, 0, 0], _s = [0, 0, 0];
export function look(site, Q, r, out = {}) {
  mul(Q, r, _e);
  _d[0] = _e[0] - site.P[0]; _d[1] = _e[1] - site.P[1]; _d[2] = _e[2] - site.P[2];
  const rng = norm(_d), e = dot(_d, site.E), n = dot(_d, site.N), u = dot(_d, site.U);
  out.alt = Math.asin(Math.max(-1, Math.min(1, u / rng))) * R2D;
  out.az = (Math.atan2(e, n) * R2D + 360) % 360;
  out.range = rng;
  mulT(Q, site.P, _s);
  const x = r[0] - _s[0], y = r[1] - _s[1], z = r[2] - _s[2];
  out.ra = (Math.atan2(y, x) * R2D + 360) % 360; out.dec = Math.atan2(z, Math.hypot(x, y)) * R2D;
  out.vec = [x, y, z];
  return out;
}

// Alt/az of a J2000 direction (unit vector or any length) at infinity.
export function lookDir(site, Q, v, out = {}) {
  mul(Q, v, _e);
  const n = norm(_e), e = dot(_e, site.E), nn = dot(_e, site.N), u = dot(_e, site.U);
  out.alt = Math.asin(Math.max(-1, Math.min(1, u / n))) * R2D; out.az = (Math.atan2(e, nn) * R2D + 360) % 360;
  return out;
}

export const raDecVec = (raDeg, decDeg) => {
  const a = raDeg * D2R, d = decDeg * D2R, c = Math.cos(d);
  return [c * Math.cos(a), c * Math.sin(a), Math.sin(d)];
};

// Sub-point (geocentric latitude, east longitude; deg) of a geocentric ICRF position.
export function subpoint(Q, r) {
  const e = mul(Q, r);
  return { lat: Math.atan2(e[2], Math.hypot(e[0], e[1])) * R2D, lon: Math.atan2(e[1], e[0]) * R2D };
}

export const twilight = a => a >= -0.833 ? 'daylight' : a >= -6 ? 'civil twilight' : a >= -12 ? 'nautical twilight' : a >= -18 ? 'astronomical twilight' : 'night';

// ---- formatting
const p2 = n => String(n).padStart(2, '0');
export const MONTHS = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec'];
export function fmtUTC(ms, sec = true) {
  const d = new Date(Math.round(ms / 1000) * 1000);
  return `${d.getUTCFullYear()}-${p2(d.getUTCMonth() + 1)}-${p2(d.getUTCDate())} ${p2(d.getUTCHours())}:${p2(d.getUTCMinutes())}${sec ? ':' + p2(d.getUTCSeconds()) : ''}`;
}
export function fmtDay(ms, year = false) {
  const d = new Date(ms);
  return `${year ? d.getUTCFullYear() + ' ' : ''}${MONTHS[d.getUTCMonth()]} ${d.getUTCDate()}`;
}
export const fmtHM = ms => { const d = new Date(Math.round(ms / 60000) * 60000); return `${p2(d.getUTCHours())}:${p2(d.getUTCMinutes())}`; };
export const fmtKm = km => Math.abs(km) >= 1e6 ? `${(km / 1e6).toFixed(3)} Mkm` : `${Math.round(km).toLocaleString('en-US')} km`;
export function fmtRA(deg) {
  let s = Math.round(deg / 15 * 36000) / 10; if (s >= 86400) s -= 86400;
  const h = Math.floor(s / 3600), m = Math.floor((s - h * 3600) / 60);
  return `${p2(h)} ${p2(m)} ${(s - h * 3600 - m * 60).toFixed(1).padStart(4, '0')}`;
}
export function fmtDec(deg) {
  const sg = deg < 0 ? '−' : '+'; const s = Math.round(Math.abs(deg) * 3600);
  return `${sg}${p2(Math.floor(s / 3600))} ${p2(Math.floor(s % 3600 / 60))} ${p2(s % 60)}`;
}
export function fmtSpan(ms) {
  const a = Math.abs(ms) / 3600000;
  return a < 48 ? `${a.toFixed(1)} h` : `${(a / 24).toFixed(1)} d`;
}
const COMPASS = ['N', 'NNE', 'NE', 'ENE', 'E', 'ESE', 'SE', 'SSE', 'S', 'SSW', 'SW', 'WSW', 'W', 'WNW', 'NW', 'NNW'];
export const compass = az => COMPASS[Math.round(az / 22.5) % 16];
