// The 3D stage: Earth, Moon, the orbiter and its track in the chosen frame, Lagrange points, the Sun and the stars.
// Frame coordinates (x, y, z) map to three.js (x, z, -y) so the frame's z is screen-up; one scene unit is 1000 km.
// Everything is placed relative to the focus body, so a close view of the Moon or the orbiter keeps its precision.
// Star background and Sun sprite after the launch-page template's sky-background.js; bodies after cislunar-eye.
import * as THREE from 'three';
import { OrbitControls } from 'three/addons/controls/OrbitControls.js';
import { FatLine } from './trail.js';
import { earthRotation, matMul, RE_KM, RM_KM, LD_KM, D2R } from './astro.js';
import { PERIOD_D, rotatingBasis } from './ephem.js';

const U = 1000, DAY = 86400000;
export const COLORS = { return: '#ff8a5c', insert: '#ff6ec7', vlo: '#4fc3f7', pred: '#b9a6ff', moon: '#9aa4ae', sun: '#ffd54f',
  lagrange: '#ffe9a6', ghost: '#dfe6ee', sky: '#04060c' };
const PHASE_INDEX = { return: 0, insert: 1, vlo: 2, pred: 3 };
export const VIEWS = {
  system: { focus: 'earth', dist: 1700, dir: [0.72, -0.62, 0.31], label: 'Earth–Moon' },
  far: { focus: 'earth', dist: 4300, dir: [0.25, -0.62, 0.74], label: 'Return leg' },
  moon: { focus: 'moon', dist: 330, dir: [0.62, -0.70, 0.35], label: 'Moon · L1 · L2' },
  ce6: { focus: 'ce6', dist: 120, dir: [0.42, -0.82, 0.38], label: 'Orbiter' },
};

function decodeStars(S) {
  const dec = (text, Type) => new Type(Uint8Array.from(atob(text), c => c.charCodeAt(0)).buffer);
  const ra = dec(S.ra, Uint16Array), de = dec(S.dec, Int16Array), mag = dec(S.mag, Int16Array), out = new Array(S.n);
  for (let i = 0; i < S.n; i++) out[i] = [ra[i] * S.units.deg, de[i] * S.units.deg, mag[i] * S.units.mag];
  return out;
}
export { decodeStars };
const skyDir = (ra, dec) => { const a = ra * D2R, d = dec * D2R; return [Math.cos(d) * Math.cos(a), Math.sin(d), -Math.cos(d) * Math.sin(a)]; };

function sunTexture() {
  const c = document.createElement('canvas'); c.width = c.height = 256;
  const g = c.getContext('2d'), r = 128, grad = g.createRadialGradient(r, r, 0, r, r, r);
  grad.addColorStop(0, 'rgba(255,255,250,1)'); grad.addColorStop(.085, 'rgba(255,250,225,1)'); grad.addColorStop(.12, 'rgba(255,226,150,.66)');
  grad.addColorStop(.28, 'rgba(255,205,110,.20)'); grad.addColorStop(.6, 'rgba(255,190,100,.05)'); grad.addColorStop(1, 'rgba(255,190,100,0)');
  g.fillStyle = grad; g.fillRect(0, 0, 256, 256);
  const t = new THREE.CanvasTexture(c); t.colorSpace = THREE.SRGBColorSpace; return t;
}

class Sky {
  constructor(hip, ref) {
    this.scene = new THREE.Scene(); this.camera = new THREE.PerspectiveCamera(38, 1, .01, 10);
    this.root = new THREE.Group(); this.scene.add(this.root);
    const stars = decodeStars(hip.stars), pos = new Float32Array(stars.length * 3), style = new Float32Array(stars.length * 2);
    stars.forEach(([ra, dec, m], i) => {
      pos.set(skyDir(ra, dec), 3 * i);
      style[2 * i] = Math.max(1.1, 0.92 * (6.9 - m)); style[2 * i + 1] = Math.max(.3, Math.min(1, .3 + .17 * (6.4 - m)));
    });
    const g = new THREE.BufferGeometry();
    g.setAttribute('position', new THREE.BufferAttribute(pos, 3)); g.setAttribute('appearance', new THREE.BufferAttribute(style, 2));
    this.material = new THREE.ShaderMaterial({
      uniforms: { pixelRatio: { value: 1 }, gain: { value: 1 } }, transparent: true, depthWrite: false, depthTest: false,
      vertexShader: `attribute vec2 appearance; uniform float pixelRatio; varying vec2 vStyle; varying float vSize;
        void main() { vStyle = appearance; gl_PointSize = max(1.0, (vStyle.x + 2.0) * pixelRatio); vSize = gl_PointSize / pixelRatio;
          gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0); }`,
      fragmentShader: `varying vec2 vStyle; varying float vSize; uniform float gain;
        void main() { float r = length(gl_PointCoord - vec2(0.5)) * vSize;
          float core = 1.0 - smoothstep(max(0.0, vStyle.x * 0.5 - 0.6), vStyle.x * 0.5 + 0.6, r);
          float alpha = min(1.0, core * vStyle.y * gain);
          if (alpha < 0.002) discard;
          gl_FragColor = vec4(vec3(0.93, 0.95, 1.0), alpha); }`,
    });
    this.stars = new THREE.Points(g, this.material); this.stars.frustumCulled = false; this.root.add(this.stars);
    const seg = [];
    for (const line of ref.lines) for (let i = 1; i < line.length; i++) seg.push(...skyDir(...line[i - 1]), ...skyDir(...line[i]));
    const lg = new THREE.BufferGeometry(); lg.setAttribute('position', new THREE.Float32BufferAttribute(seg, 3));
    this.lines = new THREE.LineSegments(lg, new THREE.LineBasicMaterial({ color: 0x4a6396, transparent: true, opacity: .42, depthWrite: false, depthTest: false }));
    this.lines.frustumCulled = false; this.root.add(this.lines);
    this.sun = new THREE.Sprite(new THREE.SpriteMaterial({ map: sunTexture(), sizeAttenuation: false, transparent: true, depthTest: false, depthWrite: false, blending: THREE.AdditiveBlending }));
    this.sun.scale.setScalar(.17); this.sun.frustumCulled = false; this.scene.add(this.sun);
  }
  render(renderer, camera) {
    this.material.uniforms.pixelRatio.value = renderer.getPixelRatio();
    this.camera.fov = camera.fov; this.camera.aspect = camera.aspect; this.camera.quaternion.copy(camera.quaternion);
    this.camera.updateProjectionMatrix(); this.camera.updateMatrixWorld(true);
    renderer.render(this.scene, this.camera);
  }
}

function texture(img, renderer) {
  const t = new THREE.Texture(img); t.colorSpace = THREE.SRGBColorSpace; t.anisotropy = Math.min(8, renderer.capabilities.getMaxAnisotropy());
  return t;
}
const BODY_VERT = `varying vec2 vUv; varying vec3 vN;
  void main() { vUv = uv; vN = normalize(mat3(modelMatrix) * normal); gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0); }`;

export class Scene3D {
  constructor(host, eph, images, hip, ref, onChange) {
    this.host = host; this.eph = eph; this.onChange = onChange;
    this.frameKey = 'em'; this.focusKey = 'earth'; this.t = eph.t0;
    this.layers = { lagrange: true, selagrange: true, constellations: true, plane: true, member: true, ghost: true, moontrail: true, labels: true };
    this.trailRevs = 2;
    const renderer = this.renderer = new THREE.WebGLRenderer({ antialias: true, alpha: false, powerPreference: 'high-performance' });
    renderer.setPixelRatio(Math.min(devicePixelRatio || 1, 2)); renderer.setClearColor(COLORS.sky, 1); renderer.autoClear = false;
    host.appendChild(renderer.domElement);
    this.overlay = document.createElement('div'); this.overlay.className = 'tags'; host.appendChild(this.overlay);
    this.scene = new THREE.Scene(); this.camera = new THREE.PerspectiveCamera(38, 1, 1, 50000);
    this.controls = new OrbitControls(this.camera, renderer.domElement);
    Object.assign(this.controls, { enableDamping: true, dampingFactor: .12, enablePan: false, rotateSpeed: .6, zoomSpeed: .9, maxDistance: 30000 });
    this.controls.addEventListener('change', () => { this.dirty = true; });
    this.sky = new Sky(hip, ref);
    this.sunDir = new THREE.Vector3(1, 0, 0);

    // ---- bodies
    const tex = { earth: texture(images.earth, renderer), night: texture(images.night, renderer), moon: texture(images.moon, renderer) };
    for (const [k, img] of Object.entries(images)) {
      const done = () => { tex[k].needsUpdate = true; this.dirty = true; };
      if (img.complete && img.naturalWidth) done(); else img.addEventListener('load', done, { once: true });
    }
    this.earth = new THREE.Mesh(new THREE.SphereGeometry(RE_KM / U, 96, 48), new THREE.ShaderMaterial({
      uniforms: { dayMap: { value: tex.earth }, nightMap: { value: tex.night }, sunDir: { value: this.sunDir } }, vertexShader: BODY_VERT,
      fragmentShader: `uniform sampler2D dayMap; uniform sampler2D nightMap; uniform vec3 sunDir; varying vec2 vUv; varying vec3 vN;
        void main() { float c = dot(normalize(vN), sunDir); vec3 d = texture2D(dayMap, vUv).rgb; vec3 n = texture2D(nightMap, vUv).rgb;
          vec3 col = d * (0.035 + 1.25 * pow(max(c, 0.0), 0.75)) + n * 1.3 * (1.0 - smoothstep(-0.22, 0.0, c));
          gl_FragColor = vec4(col, 1.0);
          #include <colorspace_fragment>
        }`,
    }));
    this.moon = new THREE.Mesh(new THREE.SphereGeometry(RM_KM / U, 64, 32), new THREE.ShaderMaterial({
      uniforms: { map: { value: tex.moon }, sunDir: { value: this.sunDir } }, vertexShader: BODY_VERT,
      fragmentShader: `uniform sampler2D map; uniform vec3 sunDir; varying vec2 vUv; varying vec3 vN;
        void main() { float m = clamp((dot(normalize(vN), sunDir) + 0.04) / 1.04, 0.0, 1.0);
          gl_FragColor = vec4(texture2D(map, vUv).rgb * (0.045 + 1.5 * pow(m, 0.7)), 1.0);
          #include <colorspace_fragment>
        }`,
    }));
    this.scene.add(this.earth, this.moon);

    // ---- tracks (children of `world`, whose origin is the Earth)
    this.world = new THREE.Group(); this.scene.add(this.world);
    const nSeg = eph.n + eph.gDense.n + 4;
    this.trail = new FatLine(nSeg, [COLORS.return, COLORS.insert, COLORS.vlo, COLORS.pred], { width: 2.2, tail: .16, futureAlpha: .5, dash: .4, order: 4 });
    this.moonTrail = new FatLine(eph.n, [COLORS.moon], { width: 1.3, past: 13.66, future: 13.66, tail: .12, futureAlpha: .32, order: 2 });
    this.ghost = new FatLine(1400, [COLORS.ghost], { width: 1.4, tail: 1, futureAlpha: .55, opacity: .42, order: 3 });
    this.member = new FatLine(eph.data.member.n, ['#ffffff'], { width: 1.1, opacity: .26, order: 1 });
    this.ring = new FatLine(362, ['#6f8296'], { width: 1.0, opacity: .5, order: 1 });
    this.fat = [this.trail, this.moonTrail, this.ghost, this.member, this.ring];
    for (const f of this.fat) this.world.add(f.mesh);
    const line = (color, opacity) => {
      const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.BufferAttribute(new Float32Array(6), 3));
      const l = new THREE.Line(g, new THREE.LineBasicMaterial({ color, transparent: true, opacity, depthWrite: false })); l.frustumCulled = false;
      this.world.add(l); return l;
    };
    this.axis = line(0x6f8296, .55); this.stem = line(0x4fc3f7, .55);
    this.buildStatic();

    // ---- DOM tags
    this.tags = {};
    const tag = (key, cls, text) => {
      const el = document.createElement('div'); el.className = `tag ${cls}`; el.innerHTML = `<i></i><span>${text}</span>`;
      this.overlay.appendChild(el); this.tags[key] = { el, p: new THREE.Vector3(), r: 0, on: true };
    };
    tag('earth', 'body', 'Earth'); tag('moon', 'body', 'Moon'); tag('ce6', 'ce6', 'Chang’e 6');
    for (const k of ['L1', 'L2', 'L3', 'L4', 'L5']) tag(k, 'lag', k);
    tag('SE-L1', 'lag se', 'Sun–Earth L1'); tag('SE-L2', 'lag se', 'Sun–Earth L2');
    tag('foot', 'foot', ''); tag('sun', 'sun', 'Sun');
    this.scale = document.createElement('div'); this.scale.className = 'scalebar'; this.scale.innerHTML = '<i></i><span></span>'; host.appendChild(this.scale);

    this.F = { R: new Float64Array(9), s: 1 }; this.Q = new Float64Array(9); this.S = new Float64Array(9);
    this.m6 = new Float64Array(6); this.c6 = new Float64Array(6); this.s6 = new Float64Array(6);
    this.fr = { earth: [0, 0, 0], moon: [0, 0, 0], ce6: [0, 0, 0] };
    this.m4 = new THREE.Matrix4(); this.qf = new THREE.Quaternion(); this._v = new THREE.Vector3(); this._w = new THREE.Vector3();
    this.setFrame(this.frameKey); this.applyView('system', 0);
    new ResizeObserver(() => this.resize()).observe(host); this.resize();
  }

  // Frame-independent geometry.
  buildStatic() {
    const mem = this.eph.member, n = this.eph.data.member.n, p = new Float32Array(n * 3);
    for (let i = 0; i < n; i++) { p[3 * i] = mem[3 * i] * LD_KM / U; p[3 * i + 1] = mem[3 * i + 2] * LD_KM / U; p[3 * i + 2] = -mem[3 * i + 1] * LD_KM / U; }
    this.member.set(p, n, null, null);
    const r = new Float32Array(361 * 3);
    for (let i = 0; i <= 360; i++) { r[3 * i] = Math.cos(i * D2R) * LD_KM / U; r[3 * i + 1] = 0; r[3 * i + 2] = -Math.sin(i * D2R) * LD_KM / U; }
    this.ring.set(r, 361, null, null);
  }

  // Tracks in the display frame: every sample is rotated (and scaled) with the frame of its own epoch.
  buildTrails() {
    const eph = this.eph, d = eph.gDense, key = this.frameKey, times = [];
    for (let i = 0; i < eph.n; i++) { const t = eph.t0 + i * eph.step * 1000; if (t <= d.t0 || t >= d.t1) times.push(t); }
    for (let j = 0; j < d.n; j++) times.push(d.t0 + j * d.step * 1000);
    times.sort((a, b) => a - b);
    const n = times.length, pts = new Float32Array(n * 3), days = new Float64Array(n), F = { R: new Float64Array(9), s: 1 }, c = new Float64Array(6), v = [0, 0, 0];
    const q = eph.data.quality, back1 = q[0].t1_ms, pred0 = q[2].t0_ms;
    for (let i = 0; i < n; i++) {
      eph.frame(key, times[i], F); eph.toFrame(F, eph.ce6(times[i], c), v);
      pts[3 * i] = v[0] / U; pts[3 * i + 1] = v[2] / U; pts[3 * i + 2] = -v[1] / U; days[i] = (times[i] - eph.t0) / DAY;
    }
    this.trail.set(pts, n, days, i => {
      const tm = .5 * (times[i] + times[i + 1]);
      return [PHASE_INDEX[eph.phaseAt(tm).key], tm < back1 || tm > pred0 ? 1 : 0];
    });
    if (key === 'eci') {
      const mp = new Float32Array(eph.n * 3), md = new Float64Array(eph.n);
      for (let i = 0; i < eph.n; i++) {
        const t = eph.t0 + i * eph.step * 1000; eph.moon(t, c);
        mp[3 * i] = c[0] / U; mp[3 * i + 1] = c[2] / U; mp[3 * i + 2] = -c[1] / U; md[i] = (t - eph.t0) / DAY;
      }
      this.moonTrail.set(mp, eph.n, md, null);
    }
  }

  setFrame(key) { this.frameKey = key; this.buildTrails(); this.update(this.t); }
  setFocus(key) {
    this.focusKey = key; this.controls.minDistance = key === 'earth' ? 8.5 : key === 'moon' ? 2.4 : .4;
    this.update(this.t);
  }
  setLayer(name, on) { this.layers[name] = on; this.update(this.t); }
  setTrail(revs) { this.trailRevs = revs; this.update(this.t); }

  applyView(name, ms = 700) {
    const v = VIEWS[name]; if (!v) return;
    this.setFocus(v.focus);
    const d = v.dir, n = Math.hypot(...d), to = new THREE.Vector3(d[0] / n, d[2] / n, -d[1] / n).multiplyScalar(v.dist);
    if (!ms) { this.camera.position.copy(to); this.controls.update(); this.dirty = true; return; }
    this.tween = { from: this.camera.position.clone(), to, t0: performance.now(), ms };
  }

  resize() {
    const w = Math.max(50, this.host.clientWidth), h = Math.max(50, this.host.clientHeight);
    this.w = w; this.h = h; this.renderer.setSize(w, h);
    this.camera.aspect = w / h; this.camera.updateProjectionMatrix();
    for (const f of this.fat) f.u.resolution.value.set(w, h);
    this.dirty = true;
  }

  place(v, out) { const f = this.focus; return out.set((v[0] - f[0]) / U, (v[2] - f[2]) / U, -(v[1] - f[1]) / U); }
  quat(R, q) {   // M R M^T, M = (x, z, -y): the frame rotation acting on scene vectors
    this.m4.set(R[0], R[2], -R[1], 0, R[6], R[8], -R[7], 0, -R[3], -R[5], R[4], 0, 0, 0, 0, 1);
    return q.setFromRotationMatrix(this.m4);
  }

  update(t) {
    const eph = this.eph, F = eph.frame(this.frameKey, t, this.F), L = this.layers, em = this.frameKey === 'em';
    this.t = t;
    const moon = eph.moon(t, this.m6), ce6 = eph.ce6(t, this.c6), sun = eph.sun(t, this.s6);
    eph.toFrame(F, moon, this.fr.moon); eph.toFrame(F, ce6, this.fr.ce6);
    this.focus = this.fr[this.focusKey];
    this.place([0, 0, 0], this.world.position); this.earth.position.copy(this.world.position); this.place(this.fr.moon, this.moon.position);
    this.earth.scale.setScalar(F.s); this.moon.scale.setScalar(F.s);
    // Sun direction (frame, then scene); stars turn with the frame
    const sf = eph.toFrame(F, sun, [0, 0, 0]);
    this.sunDir.set(sf[0], sf[2], -sf[1]).normalize();
    this.quat(F.R, this.qf); this.sky.root.quaternion.copy(this.qf); this.sky.sun.position.copy(this.sunDir);
    this.sky.lines.visible = L.constellations;
    // Earth: body axes are R Q^T; Moon: 0 deg longitude to the Earth, pole along the ecliptic normal
    earthRotation(t, this.Q);
    const Qt = this.S; Qt[0] = this.Q[0]; Qt[1] = this.Q[3]; Qt[2] = this.Q[6]; Qt[3] = this.Q[1]; Qt[4] = this.Q[4]; Qt[5] = this.Q[7]; Qt[6] = this.Q[2]; Qt[7] = this.Q[5]; Qt[8] = this.Q[8];
    this.quat(matMul(F.R, Qt, new Float64Array(9)), this.earth.quaternion);
    const h = [sun[1] * sun[5] - sun[2] * sun[4], sun[2] * sun[3] - sun[0] * sun[5], sun[0] * sun[4] - sun[1] * sun[3]], hn = Math.hypot(...h);
    const z = h.map(c => c / hn), rz = moon[0] * z[0] + moon[1] * z[1] + moon[2] * z[2];
    const xr = [rz * z[0] - moon[0], rz * z[1] - moon[1], rz * z[2] - moon[2]], xn = Math.hypot(...xr), x = xr.map(c => c / xn);
    const y = [z[1] * x[2] - z[2] * x[1], z[2] * x[0] - z[0] * x[2], z[0] * x[1] - z[1] * x[0]];
    const B = new Float64Array([x[0], y[0], z[0], x[1], y[1], z[1], x[2], y[2], z[2]]);      // columns = body axes in ICRF
    this.quat(matMul(F.R, B, new Float64Array(9)), this.moon.quaternion);

    // tracks
    const now = (t - eph.t0) / DAY;
    this.trail.u.uNow.value = now; this.trail.u.uPast.value = this.trailRevs > 0 ? this.trailRevs * PERIOD_D : 1e9; this.trail.u.uFuture.value = PERIOD_D / 2;
    this.moonTrail.u.uNow.value = now; this.moonTrail.mesh.visible = !em && L.moontrail;
    this.member.mesh.visible = em && L.member; this.ring.mesh.visible = em && L.plane;
    this.ghost.mesh.visible = !em && L.ghost && t >= eph.data.flyby.t_ms;      // before the flyby there is no figure-8 to show
    if (this.ghost.mesh.visible) {
      const g = eph.relativePath(t, PERIOD_D / 2 * DAY, PERIOD_D / 2 * DAY, 2 * 3600000), p = new Float32Array(g.n * 3), d = new Float64Array(g.n);
      for (let i = 0; i < g.n; i++) { p[3 * i] = g.xyz[3 * i] / U; p[3 * i + 1] = g.xyz[3 * i + 2] / U; p[3 * i + 2] = -g.xyz[3 * i + 1] / U; d[i] = (g.times[i] - eph.t0) / DAY; }
      this.ghost.set(p, g.n, d, null); this.ghost.u.uNow.value = now;
    }
    // Lagrange points, the Earth-Moon line and the stem to the lunar orbit plane
    const lag = eph.lagrange(t), v = [0, 0, 0];
    for (const k of Object.keys(lag)) { eph.toFrame(F, lag[k], v); this.place(v, this.tags[k].p); this.tags[k].on = k.startsWith('SE') ? L.selagrange : L.lagrange; }
    const setLine = (l, a, b) => { const p = l.geometry.attributes.position; p.setXYZ(0, a[0] / U, a[2] / U, -a[1] / U); p.setXYZ(1, b[0] / U, b[2] / U, -b[1] / U); p.needsUpdate = true; };
    this.axis.visible = L.plane; setLine(this.axis, eph.toFrame(F, lag.L3, [0, 0, 0]), eph.toFrame(F, lag.L2, v));
    const R = rotatingBasis(moon), zc = R[6] * ce6[0] + R[7] * ce6[1] + R[8] * ce6[2];
    const foot = eph.toFrame(F, [ce6[0] - zc * R[6], ce6[1] - zc * R[7], ce6[2] - zc * R[8]], [0, 0, 0]);
    this.stem.visible = L.plane; setLine(this.stem, this.fr.ce6, foot);
    this.place(foot, this.tags.foot.p); this.tags.foot.on = L.plane;
    this.place([0, 0, 0], this.tags.earth.p); this.tags.earth.r = RE_KM / U; this.place(this.fr.moon, this.tags.moon.p); this.tags.moon.r = RM_KM / U;
    this.place(this.fr.ce6, this.tags.ce6.p);
    this.dirty = true;
  }

  // Per animation frame: camera tween, damping; draws only when something changed.  Returns true when it drew.
  tick(nowMs) {
    if (this.tween) {
      const k = Math.min(1, (nowMs - this.tween.t0) / this.tween.ms), e = k < .5 ? 2 * k * k : 1 - (-2 * k + 2) ** 2 / 2;
      const a = this.tween.from, b = this.tween.to, la = a.length(), lb = b.length();
      this._v.copy(a).normalize().lerp(this._w.copy(b).normalize(), e).normalize().multiplyScalar(Math.exp(Math.log(la) + (Math.log(lb) - Math.log(la)) * e));
      this.camera.position.copy(this._v); if (k >= 1) this.tween = null; this.dirty = true;
    }
    this.controls.update();
    if (!this.dirty) return false;
    this.dirty = false; this.render(); return true;
  }

  render() {
    const cam = this.camera, dist = cam.position.length();
    cam.near = Math.max(.02, dist * .01); cam.far = Math.max(20000, dist * 30); cam.updateProjectionMatrix(); cam.updateMatrixWorld(true);
    const r = this.renderer;
    r.clear(); this.sky.render(r, cam); r.clearDepth(); r.render(this.scene, cam);
    this.placeTags(dist);
  }

  occluded(p) {
    const c = this.camera.position, dx = p.x - c.x, dy = p.y - c.y, dz = p.z - c.z, len = Math.hypot(dx, dy, dz);
    for (const b of [this.tags.earth, this.tags.moon]) {
      if (b.p === p) continue;
      const ex = b.p.x - c.x, ey = b.p.y - c.y, ez = b.p.z - c.z, along = (ex * dx + ey * dy + ez * dz) / len;
      if (along <= 0 || along >= len) continue;
      if (ex * ex + ey * ey + ez * ez - along * along < (b.r * this.F.s) ** 2) return true;
    }
    return false;
  }

  placeTags(dist) {
    const cam = this.camera, w = this.w, h = this.h, pxPerUnit = (h / 2) / Math.tan(cam.fov * D2R / 2), v = this._v;
    for (const [key, tg] of Object.entries(this.tags)) {
      if (key === 'sun') continue;
      let show = tg.on && (this.layers.labels || key === 'ce6' || key === 'foot');
      if (show) {
        v.copy(tg.p).project(cam);
        show = v.z > -1 && v.z < 1 && Math.abs(v.x) < 1.05 && Math.abs(v.y) < 1.05;
      }
      if (!show) { tg.el.style.display = 'none'; continue; }
      const x = (v.x + 1) * w / 2, y = (1 - v.y) * h / 2, d = this._w.copy(tg.p).sub(cam.position).length();
      const rpx = tg.r ? tg.r * this.F.s * pxPerUnit / d : 0;
      tg.el.style.display = ''; tg.el.style.transform = `translate(${x.toFixed(1)}px,${y.toFixed(1)}px)`;
      tg.el.style.setProperty('--r', `${Math.max(0, rpx * .72).toFixed(1)}px`);
      tg.el.classList.toggle('hidden', this.occluded(tg.p));
      tg.el.classList.toggle('big', rpx > 5);
    }
    // Sun: a tag under the sprite when it is in view, else a chevron on the edge toward it
    const s = this.tags.sun, d = v.copy(this.sunDir).applyQuaternion(this.qf.copy(cam.quaternion).invert());
    const t = Math.tan(cam.fov * D2R / 2), nx = d.x / (-d.z * t * cam.aspect), ny = d.y / (-d.z * t);
    if (d.z < 0 && Math.abs(nx) < .96 && Math.abs(ny) < .94) {
      s.el.className = 'tag sun'; s.el.style.transform = `translate(${((nx + 1) * w / 2).toFixed(1)}px,${((1 - ny) * h / 2).toFixed(1)}px)`;
    } else {
      const a = Math.atan2(-d.y, d.x), m = 26, cx = w / 2, cy = h / 2;
      const k = Math.min((cx - m) / Math.abs(Math.cos(a) || 1e-9), (cy - m) / Math.abs(Math.sin(a) || 1e-9));
      s.el.className = 'tag sun edge'; s.el.style.transform = `translate(${(cx + Math.cos(a) * k).toFixed(1)}px,${(cy + Math.sin(a) * k).toFixed(1)}px)`;
      s.el.style.setProperty('--a', `${a}rad`);
    }
    s.el.style.display = this.layers.labels ? '' : 'none';
    // scale bar at the focus distance
    const pxPerKm = pxPerUnit / dist / U;
    let km = 1; for (const sgl of [1, 2, 5, 10, 20, 50, 100, 200, 500, 1e3, 2e3, 5e3, 1e4, 2e4, 5e4, 1e5, 2e5, LD_KM, 1e6, 2e6]) if (sgl * pxPerKm <= 150) km = sgl;
    this.scale.firstChild.style.width = `${(km * pxPerKm).toFixed(1)}px`;
    this.scale.lastChild.textContent = km === LD_KM ? '1 LD · 384,400 km' : km >= 1e6 ? `${km / 1e6} Mkm` : `${km.toLocaleString('en-US')} km`;
  }
}
