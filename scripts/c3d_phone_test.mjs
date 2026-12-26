// Phone and tablet test of index.html (the 3D view) with touch emulation (system Chrome, Playwright device
// descriptors): layout, taps, timeline scrub, one-finger turn, pinch zoom, panel scrolling, site map, site box;
// then the desktop left-panel toggle and the site presets.  Emulation only: no real phone, no Safari.
//   node scripts/c3d_phone_test.mjs [screenshot dir] [device names ...]      (node 18+; node@22 or the default v26)
// playwright-core is taken from ../cislunar-eye/node_modules (needs node 18+).
import { createRequire } from 'node:module';
import { mkdirSync } from 'node:fs';
import path from 'node:path';
import os from 'node:os';
import { fileURLToPath } from 'node:url';
const require = createRequire(path.join(os.homedir(), 'ciscluar/cislunar-eye/node_modules/'));
const { chromium, devices } = require('playwright-core');
const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..');
const out = process.argv[2] || path.join(os.tmpdir(), 'c3d_phone_shots');
const which = process.argv.length > 3 ? process.argv.slice(3) : ['iPhone SE', 'iPhone 14', 'iPhone 14 landscape', 'iPhone 14 Pro Max landscape', 'Pixel 7', 'iPad Mini'];
mkdirSync(out, { recursive: true });
const url = 'file://' + path.join(root, 'index.html');
const browser = await chromium.launch({ headless: true, executablePath: '/Applications/Google Chrome.app/Contents/MacOS/Google Chrome', args: ['--use-angle=metal', '--enable-gpu'] });
let fails = 0;
const check = (ok, name, detail = '') => { if (!ok) fails++; console.log(`  ${ok ? 'ok  ' : 'FAIL'} ${name}${detail !== '' ? ' · ' + (typeof detail === 'string' ? detail : JSON.stringify(detail)) : ''}`); };
for (const name of which) {
  const { defaultBrowserType, ...dev } = devices[name];
  const ctx = await browser.newContext({ ...dev }); const page = await ctx.newPage(); const errs = [];
  page.on('console', m => { if (m.type() === 'error') errs.push(m.text().slice(0, 300)); });
  page.on('pageerror', e => errs.push('PAGEERROR ' + String(e.stack || e).slice(0, 500)));
  const cdp = await ctx.newCDPSession(page), tag = name.replace(/\W+/g, '_');
  const shot = s => page.screenshot({ path: path.join(out, `ph_${tag}_${s}.png`) });
  await page.goto(url + '#t=2026-09-27T12:00Z'); await page.waitForFunction(() => window.__c3d); await page.waitForTimeout(900);
  const vp = page.viewportSize();
  console.log(`${name}: ${vp.width}x${vp.height} @${dev.deviceScaleFactor}x`);
  const box = id => page.evaluate(i => { const r = document.getElementById(i).getBoundingClientRect(); return { x: r.x, y: r.y, w: r.width, h: r.height }; }, id);
  const st = () => page.evaluate(() => ({ t: __c3d.clock.t, site: [__c3d.sky.site.lat, __c3d.sky.site.lon], scroll: document.getElementById('main').scrollTop,
    cam: __c3d.scene.camera.position.toArray(), dist: __c3d.scene.camera.position.length(), frame: __c3d.scene.frameKey }));
  await shot('a_start');
  // ---- layout
  const L = await page.evaluate(() => {
    const r = id => { const b = document.getElementById(id).getBoundingClientRect(); return [Math.round(b.x), Math.round(b.y), Math.round(b.width), Math.round(b.height)]; };
    const vis = el => { const b = el.getBoundingClientRect(); return b.width > 0 && b.height > 0; };
    const cut = [...document.querySelectorAll('#bar button, #bar select, #timeline button, #timeline select, #timeline input')].filter(vis)
      .filter(el => { const b = el.getBoundingClientRect(); return b.left < -1 || b.right > innerWidth + 1; }).map(el => el.id || el.textContent.trim());
    const small = [...document.querySelectorAll('#bar button, #timeline button')].filter(vis).filter(el => el.getBoundingClientRect().height < 28).map(el => el.textContent.trim());
    return { bar: r('bar'), stage: r('stage'), right: r('right'), left: r('left'), dome: r('dome'), around: r('around'), timeline: r('timeline'),
      overflowX: document.documentElement.scrollWidth - innerWidth, cut, small, site: document.getElementById('site-preset').value,
      presets: [...document.getElementById('site-preset').options].map(o => o.textContent), glSize: [__c3d.scene.w, __c3d.scene.h], inner: [innerWidth, innerHeight] };
  });
  console.log('  layout', JSON.stringify(L));
  check(L.overflowX <= 0, 'no horizontal overflow', L.overflowX); check(!L.cut.length, 'no control cut off', L.cut); check(!L.small.length, 'touch targets at least 28 px tall', L.small);
  check(L.stage[2] > 200 && L.stage[3] > 150, '3D stage visible', L.stage.slice(2)); check(L.dome[2] > 120 && L.around[2] > 120, 'sky panels shown', [L.dome[2], L.around[2]]);
  check(L.site === 'Mauna Kea', 'default site', L.site); check(L.timeline[1] + L.timeline[3] <= L.inner[1] + 1, 'timeline inside the viewport');
  // ---- timeline tap and drag
  let a = await st(); const tl = await box('tl');
  await page.touchscreen.tap(tl.x + tl.w * .3, tl.y + tl.h * .5); let b = await st();
  check(Math.abs(b.t - a.t) > 864e5, 'tap on the timeline seeks', new Date(b.t).toISOString().slice(0, 16));
  const touch = (type, pts) => cdp.send('Input.dispatchTouchEvent', { type, touchPoints: pts.map(([x, y], id) => ({ x, y, id })) });
  const drag = async (x0, y0, x1, y1, n = 8) => { await touch('touchStart', [[x0, y0]]); for (let i = 1; i <= n; i++) await touch('touchMove', [[x0 + (x1 - x0) * i / n, y0 + (y1 - y0) * i / n]]); await touch('touchEnd', []); };
  await drag(tl.x + tl.w * .3, tl.y + tl.h * .5, tl.x + tl.w * .7, tl.y + tl.h * .5); a = b; b = await st();
  check(b.t - a.t > 100 * 864e5, 'drag on the timeline scrubs', `${((b.t - a.t) / 864e5).toFixed(0)} d`);
  // ---- 3D stage: one finger turns, two fingers zoom
  const sg = await box('stage'), cx = sg.x + sg.w / 2, cy = sg.y + sg.h / 2;
  a = b; await drag(cx, cy, cx + 90, cy + 30); await page.waitForTimeout(400); b = await st();
  const ang = Math.acos((a.cam[0] * b.cam[0] + a.cam[1] * b.cam[1] + a.cam[2] * b.cam[2]) / (a.dist * b.dist)) * 180 / Math.PI;
  check(ang > 5 && Math.abs(b.scroll - a.scroll) < 1, 'one-finger drag turns the view, page does not scroll', `${ang.toFixed(0)} deg`);
  a = b; await touch('touchStart', [[cx - 30, cy], [cx + 30, cy]]);
  for (let i = 1; i <= 8; i++) await touch('touchMove', [[cx - 30 - 8 * i, cy], [cx + 30 + 8 * i, cy]]);
  await touch('touchEnd', []); await page.waitForTimeout(500); b = await st();
  check(b.dist < a.dist * .8, 'pinch zooms', `${a.dist.toFixed(0)} -> ${b.dist.toFixed(0)}`);
  await shot('b_stage');
  // ---- controls: frame, view, play
  await page.tap('#frame [data-v="eci"]'); check((await st()).frame === 'eci', 'ECI button'); await page.tap('#frame [data-v="em"]');
  await page.tap('#views [data-v="moon"]'); await page.waitForTimeout(900); check(await page.evaluate(() => __c3d.scene.focusKey) === 'moon', 'view preset'); await page.tap('#views [data-v="system"]'); await page.waitForTimeout(900);
  if (await page.isVisible('#tl-jumps [data-p="insert"]')) {       // hidden in the landscape layout
    await page.tap('#tl-jumps [data-p="insert"]'); await page.waitForTimeout(900); a = await st();
    check(Math.abs(a.t - Date.parse('2025-12-12T13:27:51Z')) < 6e4 && await page.evaluate(() => __c3d.scene.focusKey) === 'moon', 'phase button jumps to the flyby', new Date(a.t).toISOString().slice(0, 16));
  } else console.log('  --   phase buttons hidden in this layout');
  await page.tap('#views [data-v="system"]'); await page.waitForTimeout(900);
  a = await st(); await page.tap('#tl-play');
  const perf = await page.evaluate(() => new Promise(res => { const f = []; let last = performance.now(), n = 0; const tick = now => { f.push(now - last); last = now; if (++n < 120) requestAnimationFrame(tick); else { f.sort((x, y) => x - y); res([f[60].toFixed(1), f[114].toFixed(1)]); } }; requestAnimationFrame(tick); }));
  await page.tap('#tl-play'); b = await st();
  check(b.t > a.t, 'play advances', `frame time median ${perf[0]} ms, p95 ${perf[1]} ms`);
  // ---- scrolling the panels past the pinned stage
  const dm = await box('dome'); a = await st();
  const flick = async (x, y, dy) => { await touch('touchStart', [[x, y]]); for (let i = 1; i <= 10; i++) { await touch('touchMove', [[x, y + dy * i / 10]]); await page.waitForTimeout(16); } await touch('touchEnd', []); await page.waitForTimeout(700); };
  const mainBox = await box('main'), sx = Math.min(vp.width - 40, dm.x + dm.w / 2), sy = Math.min(mainBox.y + mainBox.h - 12, Math.max(dm.y + 20, sg.y + sg.h + 12));
  const inPanels = await page.evaluate(([x, y]) => { const e = document.elementFromPoint(x, y); return !!e && !document.getElementById('stage').contains(e) && document.getElementById('main').contains(e); }, [sx, sy]);
  if (name.includes('landscape') || inPanels) {
    await flick(sx, sy, -Math.min(160, sy - mainBox.y - 6)); b = await st(); const sg2 = await box('stage');
    check(b.scroll > a.scroll + 40, 'finger scroll over the sky panels', `${a.scroll} -> ${Math.round(b.scroll)}`);
    check(Math.abs(sg2.y - sg.y) < 1.5, 'stage stays pinned while panels scroll', [sg.y, sg2.y]);
  } else check(false, 'found a panel point to scroll from', [sx, sy]);
  await shot('c_scrolled');
  // ---- map: a scroll that starts on it must not move the site; a tap must
  await page.evaluate(() => document.getElementById('map').scrollIntoView({ block: 'end' })); await page.waitForTimeout(300);
  const mp = await box('map'); a = await st();
  const my = Math.min(mp.y + mp.h * .6, mainBox.y + mainBox.h - 10), ok = my > mp.y + 5 && my > sg.y + sg.h + 4 || name.includes('landscape');
  check(ok, 'map reachable below the stage', [Math.round(mp.y), Math.round(my)]);
  await flick(mp.x + mp.w * .5, my, 60); b = await st();
  check(b.site[0] === a.site[0] && b.site[1] === a.site[1], 'scroll starting on the map leaves the site alone', `scroll ${Math.round(a.scroll)} -> ${Math.round(b.scroll)}`);
  await page.evaluate(() => document.getElementById('map').scrollIntoView({ block: 'end' })); await page.waitForTimeout(300);
  const mp2 = await box('map'), ty = Math.min(mp2.y + mp2.h * (0.5 + 29.0 / 180), mainBox.y + mainBox.h - 4);
  await page.touchscreen.tap(mp2.x + mp2.w * (0.5 - 70.7 / 360), ty); b = await st();
  check(Math.abs(b.site[1] + 70.7) < 3 && Math.abs(b.site[0] + 29) < 25, 'tap on the map sets the site', b.site.map(v => v.toFixed(1)));
  await shot('d_map');
  // ---- site box and presets
  await page.evaluate(() => document.getElementById('site-input').scrollIntoView({ block: 'center' }));
  await page.fill('#site-input', '38.607, 93.896'); await page.press('#site-input', 'Enter'); b = await st();
  check(Math.abs(b.site[0] - 38.607) < 1e-6 && Math.abs(b.site[1] - 93.896) < 1e-6, 'typed site', b.site);
  await page.selectOption('#site-preset', 'La Palma'); b = await st(); check(Math.abs(b.site[0] - 28.76) < 1e-6, 'preset La Palma');
  const zoomed = await page.evaluate(() => (window.visualViewport ? visualViewport.scale : 1));
  check(Math.abs(zoomed - 1) < .01, 'page not zoomed after typing', zoomed);
  await page.evaluate(() => document.getElementById('main').scrollTo(0, 0)); await page.waitForTimeout(400); await shot('e_end');
  check(!errs.length, 'no console errors', errs);
  await ctx.close();
}
// ---- desktop regression: each side-panel toggle hides its own panel only, and the stage takes the room
const ctx = await browser.newContext({ viewport: { width: 1440, height: 900 } }); const page = await ctx.newPage(); const derrs = [];
page.on('console', m => { if (m.type() === 'error') derrs.push(m.text().slice(0, 200)); }); page.on('pageerror', e => derrs.push('PAGEERROR ' + String(e).slice(0, 200)));
await page.goto(url); await page.waitForFunction(() => window.__c3d); await page.waitForTimeout(700);
// hours the clock advances and frames the 3D stage draws over 30 animation frames
const run = () => page.evaluate(() => new Promise(r => { const t0 = __c3d.clock.t, d0 = __c3d.scene.renderer.info.render.frame; let n = 0;
  const f = () => { if (++n < 30) requestAnimationFrame(f); else r([+((__c3d.clock.t - t0) / 36e5).toFixed(1), __c3d.scene.renderer.info.render.frame - d0]); }; requestAnimationFrame(f); }));
const w = () => page.evaluate(() => ['left', 'stage', 'right'].map(i => Math.round(document.getElementById(i).getBoundingClientRect().width)));
const w0 = await w(); await page.click('#btn-left'); await page.waitForTimeout(300); const w1 = await w(); await page.screenshot({ path: path.join(out, 'ph_desktop_noleft.png') });
await page.click('#btn-left'); await page.waitForTimeout(300); const w2 = await w();
console.log('desktop 1440x900');
check(w1[0] === 0 && w1[1] === w0[1] + w0[0] && w1[2] === w0[2], 'hide left: stage takes its room, sky panels unchanged', [w0, w1]);
check(w2.join() === w0.join(), 'show left again restores the layout', w2);
await page.click('#btn-right'); await page.waitForTimeout(300); const w3 = await w();
check(w3[2] === 0 && w3[1] === w0[1] + w0[2] && w3[0] === w0[0], 'hide sky panels: stage takes their room, left panel unchanged', w3);
await page.click('#btn-left'); await page.waitForTimeout(300); const w4 = await w();
check(w4[0] === 0 && w4[2] === 0 && w4[1] === w0[0] + w0[1] + w0[2], 'both hidden: stage fills the window', w4);
// playback must keep running whichever panels are hidden, and after they come back (it once froze for good)
const t0 = await page.evaluate(() => __c3d.clock.t);
await page.click('[data-step="3600000"]'); check(await page.evaluate(t => __c3d.clock.t - t, t0) === 36e5, 'both hidden: +1 h steps the clock');
await page.click('#tl-play'); let r = await run(); check(r[0] > 1 && r[1] > 20, 'both hidden: playback runs and the stage redraws', r);
await page.click('#btn-left'); await page.waitForTimeout(200); r = await run(); check(r[0] > 1 && r[1] > 20, 'sky panels hidden while playing: still runs', r);
await page.click('#btn-right'); await page.click('#btn-left'); await page.waitForTimeout(200); r = await run(); check(r[0] > 1 && r[1] > 20, 'left panel hidden while playing: still runs', r);
await page.click('#btn-right'); await page.waitForTimeout(200); r = await run(); check(r[0] > 1 && r[1] > 20, 'sky panels hidden again while playing: still runs', r);
await page.click('#btn-left'); await page.click('#btn-right'); await page.waitForTimeout(300); r = await run(); check(r[0] > 1 && r[1] > 20, 'both shown again while playing: still runs', r);
await page.click('#tl-play'); await page.waitForTimeout(200);
check(!derrs.length, 'no errors while toggling panels', derrs);
check((await w()).join() === w0.join() && await page.evaluate(() => document.getElementById('dome').width > 100), 'both shown again, sky chart redrawn');
await page.click('#btn-help'); await page.waitForTimeout(200);
const link = await page.evaluate(() => { const a = document.querySelector('#help a[href]'); return a ? [a.getAttribute('href'), a.textContent] : null; });
check(link && link[0] === 'page/CE6_dynamics_v2.html', 'help popup links to the dynamics study', link);
const [resp] = await Promise.all([page.waitForNavigation(), page.click('#help a[href]')]);
check(/Vertical Orbit/.test(await page.title()), 'the link opens the dynamics page', await page.title());
await page.goBack(); await page.waitForFunction(() => window.__c3d); await page.waitForTimeout(500);
const P = await page.evaluate(() => ({ site: document.getElementById('site-preset').value, opts: [...document.getElementById('site-preset').options].map(o => o.textContent), name: document.getElementById('site-name').textContent, input: document.getElementById('site-input').value }));
const sb = await page.evaluate(() => [document.getElementById('site-input').getBoundingClientRect().width, document.getElementById('site-input').scrollWidth]);
check(sb[0] > 110 && sb[1] <= sb[0] + 1, 'site box wide enough for its text', sb);
await page.click('#tl-jumps [data-p="return"] .w2'); await page.waitForTimeout(300);
check(await page.evaluate(() => __c3d.clock.t < Date.parse('2025-11-12')), 'phase button works when its inner word is clicked');
check(P.site === 'Mauna Kea' && P.opts.join('|') === 'presets…|Mauna Kea|Las Campanas|Siding Spring|Lenghu|La Palma', 'presets and default', P);
await browser.close();
console.log(fails ? `${fails} FAILED` : 'ALL OK', '· screenshots in', out);
process.exit(fails ? 1 : 0);
