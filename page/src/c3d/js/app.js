// Page wiring: one clock, the 3D stage, the ground-site panels, the site map and the timeline.
import { Ephem, PERIOD_D } from './ephem.js';
import { Scene3D, VIEWS, COLORS, decodeStars } from './scene.js';
import { SkyPanels } from './skyview.js';
import { WorldMap } from './worldmap.js';
import { Timeline, Clock, SPEEDS } from './timeline.js';
import * as A from './astro.js';

const $ = id => document.getElementById(id), DAY = 86400000;
const json = id => JSON.parse($(id).textContent);

// name, latitude, east longitude (deg), height (km).  The first one is the default.
const SITES = [
  ['Mauna Kea', 19.826, -155.472, 4.2], ['Las Campanas', -29.015, -70.692, 2.38], ['Siding Spring', -31.273, 149.064, 1.165],
  ['Lenghu', 38.607, 93.896, 4.2], ['La Palma', 28.760, -17.882, 2.35],
];
const SITE_KEY = 'c3d.site.2';      // only a site the user chose is stored; a new key drops sites stored by the first build
const FRAME_NOTE = {
  eci: '<b>Earth-centred inertial</b><span class="more"> · ICRF axes, celestial north up · true distances</span>',
  em: '<b>Earth–Moon rotating</b><span class="more"> · Moon fixed on +x, lunar orbit normal up · lengths scaled by the instantaneous Earth–Moon distance</span>',
};

function start() {
  const eph = new Ephem(json('d-ephem')), hip = json('d-hip'), ref = json('d-ref'), d = eph.data;
  const hash = new URLSearchParams(location.hash.slice(1));
  const wall = Date.now(), t00 = Date.parse(hash.get('t') || '');
  const clock = new Clock(eph.t0, eph.t1, Number.isFinite(t00) ? t00 : wall > eph.t0 && wall < eph.t1 ? wall : d.meta.obs_last_ms);
  clock.set(clock.t);
  const scene = new Scene3D($('stage'), eph, { earth: $('img-earth'), night: $('img-night'), moon: $('img-moon') }, hip, ref);
  const sky = new SkyPanels({ dome: $('dome'), around: $('around'), strip: $('strip'), readout: $('readout'), orient: $('orient') }, eph, decodeStars(hip.stars), ref, t => seek(t));
  const map = new WorldMap($('map'), $('img-map'), (lat, lon) => setSite(lat, lon, ''));
  const timeline = new Timeline($('tl'), $('tl-tip'), eph, clock, t => seek(t));
  let site = null, view = 'system', lastSky = 0, skyPending = false, hashTimer = 0;

  // ---------------------------------------------------------------- state card
  const c6 = new Float64Array(6), m6 = new Float64Array(6), syn = [0, 0, 0];
  function stateCard(t) {
    const p = eph.phaseAt(t), q = eph.qualityAt(t), c = eph.ce6(t, c6), m = eph.moon(t, m6);
    $('st-swatch').style.background = COLORS[p.key]; $('st-phase').textContent = p.label; $('st-note').textContent = p.note;
    const el = $('st-quality'); el.textContent = q.label; el.className = `chip ${q.key === 'fit' ? 'ok' : 'warn'}`;
    const r = Math.hypot(c[0], c[1], c[2]), dm = Math.hypot(c[0] - m[0], c[1] - m[1], c[2] - m[2]), rm = Math.hypot(m[0], m[1], m[2]);
    eph.synodic(t, syn);
    $('st-range').textContent = `${A.fmtKm(r)} · ${(r / A.LD_KM).toFixed(2)} LD`;
    $('st-moon').textContent = A.fmtKm(dm);
    $('st-speed').textContent = `${Math.hypot(c[3], c[4], c[5]).toFixed(3)} km/s`;
    $('st-z').textContent = `${syn[2] >= 0 ? '+' : '−'}${A.fmtKm(Math.abs(syn[2]) * rm)}`;
    $('st-syn').textContent = syn.map(x => (x >= 0 ? '+' : '−') + Math.abs(x).toFixed(3)).join(' ');
    const next = d.passes.find(x => x.t_ms > t), prev = [...d.passes].reverse().find(x => x.t_ms <= t);
    const pass = p => p ? `${A.fmtDay(p.t_ms)} · ${A.fmtKm(p.d_km)} · ${A.fmtSpan(p.t_ms - t)}` : '–';
    $('st-pass0').textContent = pass(prev); $('st-pass1').textContent = pass(next);
    const burn = [...d.burns].reverse().find(x => x.t_ms <= t);
    $('st-burn').textContent = burn ? `${A.fmtDay(burn.t_ms)} · ${burn.dv_ms.toFixed(2)} m/s` : 'none yet';
  }

  // ---------------------------------------------------------------- time
  function skyUpdate() {
    skyPending = false; lastSky = performance.now();
    const s = sky.update(clock.t); if (!s) return;
    const Q = s.Q;
    map.draw(site, { sun: A.subpoint(Q, eph.sun(clock.t)), moon: A.subpoint(Q, eph.moon(clock.t)), ce6: A.subpoint(Q, eph.ce6(clock.t, c6)) }, Math.hypot(c6[0], c6[1], c6[2]));
  }
  function refresh(force) {
    const t = clock.t;
    scene.update(t); stateCard(t); timeline.follow(); timeline.draw();
    if (document.activeElement !== $('tl-clock')) $('tl-clock').value = A.fmtUTC(t);
    if (force || !clock.playing || performance.now() - lastSky > 40) skyUpdate(); else skyPending = true;
    clearTimeout(hashTimer); hashTimer = setTimeout(writeHash, 500);
  }
  function seek(t) { clock.set(t); refresh(true); }
  function setPlaying(on) {
    if (on && clock.t >= clock.t1 - 1000) clock.set(clock.t0);
    clock.playing = on; $('tl-play').innerHTML = on ? '❚❚<span class="w2"> Pause</span>' : '▶<span class="w2"> Play</span>'; $('tl-play').classList.toggle('on', on); refresh(true);
  }

  // ---------------------------------------------------------------- site
  function setSite(lat, lon, name = '', { quiet = false, save = true } = {}) {
    const preset = SITES.find(s => s[0] === name), h = preset ? preset[3] : 0;
    site = A.makeSite(lat, lon, h); site.name = preset ? name : '';
    sky.setSite(site);
    if (!quiet || document.activeElement !== $('site-input')) $('site-input').value = `${lat.toFixed(3)}, ${lon.toFixed(3)}`;
    $('site-input').classList.remove('bad');
    $('site-name').textContent = `${Math.round(h * 1000)} m`;
    $('site-preset').value = site.name;
    if (save) try { localStorage.setItem(SITE_KEY, JSON.stringify([lat, lon, site.name])); } catch { /* private mode */ }
    skyUpdate(); clearTimeout(hashTimer); hashTimer = setTimeout(writeHash, 500);
  }
  // "40.396, 117.577" · "40.396N 117.577E" · "-30.47 -70.77" · "30.47 S, 70.77 W"
  function parseSite(text) {
    const m = text.trim().match(/^([-+−]?\d+(?:\.\d*)?)\s*°?\s*([NSns])?\s*[,;\s]\s*([-+−]?\d+(?:\.\d*)?)\s*°?\s*([EWew])?$/);
    if (!m) return null;
    let lat = parseFloat(m[1].replace('−', '-')), lon = parseFloat(m[3].replace('−', '-'));
    if (m[2] && /s/i.test(m[2])) lat = -Math.abs(lat); if (m[4] && /w/i.test(m[4])) lon = -Math.abs(lon);
    if (!(Math.abs(lat) <= 90) || !(Math.abs(lon) <= 360)) return null;
    return [lat, ((lon + 540) % 360) - 180];
  }
  $('site-preset').innerHTML = '<option value="">presets…</option>' + SITES.map(s => `<option>${s[0]}</option>`).join('');
  $('site-preset').addEventListener('change', e => { const s = SITES.find(x => x[0] === e.target.value); if (s) setSite(s[1], s[2], s[0]); });
  const applyInput = () => { const p = parseSite($('site-input').value); $('site-input').classList.toggle('bad', !p); if (p) setSite(p[0], p[1], '', { quiet: true }); };
  $('site-input').addEventListener('change', applyInput);
  $('site-input').addEventListener('keydown', e => { if (e.key === 'Enter') { applyInput(); e.target.blur(); } e.stopPropagation(); });

  // ---------------------------------------------------------------- bar
  const setFrame = key => {
    scene.setFrame(key); $('framenote').innerHTML = FRAME_NOTE[key];
    for (const b of $('frame').children) b.classList.toggle('on', b.dataset.v === key);
    for (const l of document.querySelectorAll('#layers label')) {
      const k = l.firstChild.dataset.layer; l.classList.toggle('off', key === 'em' ? k === 'ghost' || k === 'moontrail' : k === 'member');
    }
    refresh(true);
  };
  $('frame').addEventListener('click', e => { if (e.target.dataset.v) setFrame(e.target.dataset.v); });
  $('views').innerHTML = Object.entries(VIEWS).map(([k, v]) => `<button data-v="${k}">${v.label}</button>`).join('');
  const setView = (name, ms) => {
    view = name; scene.applyView(name, ms); $('focus').value = scene.focusKey;
    for (const b of $('views').children) b.classList.toggle('on', b.dataset.v === name);
  };
  $('views').addEventListener('click', e => { if (e.target.dataset.v) setView(e.target.dataset.v); });
  $('focus').addEventListener('change', e => { scene.setFocus(e.target.value); for (const b of $('views').children) b.classList.remove('on'); view = ''; });
  $('layers').addEventListener('change', e => { if (e.target.dataset.layer) scene.setLayer(e.target.dataset.layer, e.target.checked); });
  $('trail').addEventListener('change', e => scene.setTrail(+e.target.value));
  for (const [btn, cls] of [['btn-left', 'no-left'], ['btn-right', 'no-right']])
    $(btn).addEventListener('click', () => { $(btn).classList.toggle('on', !$('main').classList.toggle(cls)); layout(); });
  $('btn-help').addEventListener('click', () => $('help').showModal());
  const SHORT = { return: 'Return<span class="w2"> leg</span>', insert: 'Flyby<span class="w2"> insertion</span>', vlo: 'Vertical<span class="w2"> orbit</span>', pred: 'Prediction' };      // .w2 is dropped at 360 px and below
  $('legend').innerHTML = d.phases.map(p => `<i style="border-color:${COLORS[p.key]}"${p.key === 'pred' ? ' class="dash"' : ''}></i><span>${SHORT[p.key]}</span>`).join('')
    + `<i class="dash" style="border-color:${COLORS.return}"></i><span>No data yet</span><i class="thin"></i><span title="CR3BP family member (rotating frame); path relative to the Moon (ECI)">Reference 8</span>`
    + '<i class="tri"></i><span>Burn (fitted)</span><i class="dot"></i><span>Lunar pass</span>'
    + '<i class="obs"></i><span>Observing night</span><i class="dia"></i><span>Lagrange point</span>';

  // ---------------------------------------------------------------- timeline controls
  $('tl-speed').innerHTML = SPEEDS.map(([v, s]) => `<option value="${v}"${v === clock.rate ? ' selected' : ''}>${s}</option>`).join('');
  $('tl-speed').addEventListener('change', e => { clock.rate = +e.target.value; });
  $('tl-play').addEventListener('click', () => setPlaying(!clock.playing));
  $('tl-prev').addEventListener('click', () => timeline.step(-1)); $('tl-next').addEventListener('click', () => timeline.step(1));
  for (const b of document.querySelectorAll('[data-step]')) b.addEventListener('click', () => seek(clock.t + +b.dataset.step));
  $('tl-now').addEventListener('click', () => seek(Date.now()));
  $('tl-now').disabled = !(wall > eph.t0 && wall < eph.t1);
  const clockInput = $('tl-clock');
  const applyClock = () => {
    const v = clockInput.value.trim().replace(/\s*UTC$/i, ''), t = Date.parse(/[zZ]|[+-]\d\d:?\d\d$/.test(v) ? v : v.replace(' ', 'T') + (v.length <= 10 ? 'T00:00:00Z' : 'Z'));
    clockInput.classList.toggle('bad', !Number.isFinite(t)); if (Number.isFinite(t)) { clockInput.blur(); seek(t); }
  };
  clockInput.addEventListener('keydown', e => { if (e.key === 'Enter') applyClock(); if (e.key === 'Escape') { clockInput.blur(); refresh(); } e.stopPropagation(); });
  clockInput.addEventListener('blur', () => { clockInput.classList.remove('bad'); clockInput.value = A.fmtUTC(clock.t); });
  // phase jumps: to the start of each phase with a view that suits it
  const JUMP = { return: ['far', d.phases[0].t0_ms + 2 * DAY], insert: ['moon', d.flyby.t_ms - 6 * 3600000], vlo: ['system', d.phases[2].t0_ms], pred: ['system', d.phases[3].t0_ms] };
  $('tl-jumps').innerHTML = d.phases.map(p => `<button class="jump" data-p="${p.key}" style="background:${COLORS[p.key]}" title="${p.label}: ${p.note}">${SHORT[p.key]}</button>`).join('');
  $('tl-jumps').addEventListener('click', e => { const j = JUMP[e.target.closest('[data-p]')?.dataset.p]; if (j) { setView(j[0]); seek(j[1]); } });

  addEventListener('keydown', e => {
    if (e.target.matches('input, select, textarea') || e.metaKey || e.ctrlKey || e.altKey) return;
    const k = e.key;
    if (k === ' ') { e.preventDefault(); setPlaying(!clock.playing); }
    else if (k === 'ArrowLeft' || k === 'ArrowRight') { e.preventDefault(); seek(clock.t + (k === 'ArrowLeft' ? -1 : 1) * (e.shiftKey ? DAY : 3600000)); }
    else if (k === '1') setFrame('eci'); else if (k === '2') setFrame('em');
    else if (k === '[') timeline.step(-1); else if (k === ']') timeline.step(1);
    else if (k === '?') $('help').showModal();
  });

  // ---------------------------------------------------------------- layout, URL, loop
  function layout() {
    const avail = innerHeight - $('bar').offsetHeight - $('timeline').offsetHeight, css = document.documentElement.style;
    css.setProperty('--rw', `${Math.round(Math.max(256, Math.min(400, (avail - 264) / 1.8)))}px`);
    css.setProperty('--mainh', `${Math.max(120, avail)}px`);           // compact layouts size the pinned stage from it
    requestAnimationFrame(() => { scene.resize(); skyUpdate(); timeline.draw(); });
  }
  addEventListener('resize', layout);
  function writeHash() {
    const p = new URLSearchParams({ t: new Date(Math.round(clock.t / 60000) * 60000).toISOString().slice(0, 16) + 'Z', frame: scene.frameKey, site: `${site.lat.toFixed(3)},${site.lon.toFixed(3)}` });
    if (view) p.set('view', view);
    try { history.replaceState(null, '', '#' + p.toString().replace(/%2C/g, ',').replace(/%3A/g, ':')); } catch { /* file:// may refuse */ }
  }

  let saved = null; try { saved = JSON.parse(localStorage.getItem(SITE_KEY)); } catch { /* none */ }
  const hs = parseSite((hash.get('site') || '').replace(',', ', ')), keep = { save: false };
  if (hs) setSite(hs[0], hs[1], (SITES.find(s => Math.abs(s[1] - hs[0]) < 2e-3 && Math.abs(s[2] - hs[1]) < 2e-3) || [''])[0], keep);
  else if (Array.isArray(saved) && Number.isFinite(saved[0])) setSite(saved[0], saved[1], saved[2], keep);
  else setSite(SITES[0][1], SITES[0][2], SITES[0][0], keep);
  setView(VIEWS[hash.get('view')] ? hash.get('view') : 'system', 0);
  setFrame(hash.get('frame') === 'eci' ? 'eci' : 'em');
  layout();

  let last = performance.now();
  // The next frame is requested first and the body is guarded: an error in one panel's drawing must never stop
  // the clock and the 3D stage (hiding the sky panels once did, through a negative radius on a zero-size canvas).
  let complained = false;
  function loop(now) {
    requestAnimationFrame(loop);
    const dt = (now - last) / 1000; last = now;
    try {
      if (clock.tick(dt)) { refresh(); if (!clock.playing) setPlaying(false); }
      else if (skyPending && now - lastSky > 40) skyUpdate();
    } catch (err) { if (!complained) { complained = true; console.error(err); } }
    scene.tick(now);
  }
  requestAnimationFrame(loop);
  window.__c3d = { eph, scene, sky, clock, seek, setSite, setFrame, setView, A, period: PERIOD_D };
}

try { start(); } catch (err) {
  const f = document.getElementById('fatal'); f.style.display = 'flex';
  f.textContent = `This page could not start: ${err && err.message ? err.message : err}. It needs WebGL 2 and a current browser.`;
  console.error(err);
}
