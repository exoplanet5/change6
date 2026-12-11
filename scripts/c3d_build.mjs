// Build index.html, the repository's home page (the 3D view itself, served at the site root): bundle page/src/c3d/js/app.js (esbuild IIFE, vendored three r170) and inline the
// ephemeris (scripts/c3d_export.py), the star data and the textures, so the page is one file that opens from file://.
//   node scripts/c3d_build.mjs            (esbuild is taken from ../cislunar-eye/node_modules, or $C3D_ESBUILD)
import { readFile, writeFile } from 'node:fs/promises';
import path from 'node:path';
import os from 'node:os';
import { fileURLToPath, pathToFileURL } from 'node:url';

const root = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..'), src = path.join(root, 'page/src/c3d');
const esbuildPath = process.env.C3D_ESBUILD || path.join(os.homedir(), 'ciscluar/cislunar-eye/node_modules/esbuild/lib/main.js');
// A Rosetta (x64) node next to an arm64 esbuild install: hand esbuild its own native binary, whatever node's arch is.
if (!process.env.ESBUILD_BINARY_PATH) {
  const dir = path.join(path.dirname(esbuildPath), '../../@esbuild');
  const { readdirSync, existsSync } = await import('node:fs');
  const bin = existsSync(dir) ? readdirSync(dir).map(d => path.join(dir, d, 'bin/esbuild')).find(existsSync) : null;
  if (bin) process.env.ESBUILD_BINARY_PATH = bin;
}
const { build } = await import(pathToFileURL(esbuildPath).href);
const vendor = path.join(src, 'vendor/three');
const result = await build({
  entryPoints: [path.join(src, 'js/app.js')], bundle: true, write: false, format: 'iife', target: ['es2022'], minify: !process.argv.includes('--debug'),
  legalComments: 'none',
  plugins: [{ name: 'local-three', setup(b) {
    b.onResolve({ filter: /^three$/ }, () => ({ path: path.join(vendor, 'three.module.min.js') }));
    b.onResolve({ filter: /^three\/addons\// }, a => ({ path: path.join(vendor, a.path.slice(6)) }));
  } }],
});
const read = (p, enc) => readFile(path.join(src, p), enc);
const uri = async (p, mime) => `data:${mime};base64,${(await read(p)).toString('base64')}`;
const [template, ephemText, hipText, refText, license, starLicense, ownLicense] = await Promise.all([read('index.template.html', 'utf8'), read('data/ce6_ephem.json', 'utf8'),
  read('assets/hipparcos.json', 'utf8'), read('assets/stars.json', 'utf8'), read('vendor/three/LICENSE', 'utf8'), read('assets/STARDATA-LICENSE.txt', 'utf8'),
  readFile(path.join(root, 'LICENSE'), 'utf8')]);
const ephem = JSON.parse(ephemText), hip = JSON.parse(hipText), ref = JSON.parse(refText), m = ephem.meta;
const MON = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec'];
const day = ms => { const d = new Date(ms); return `${d.getUTCFullYear()} ${MON[d.getUTCMonth()]} ${d.getUTCDate()}`; };
const safe = o => JSON.stringify(o).replaceAll('<', '\\u003c');
const about = [
  `<p>The Chang’e 6 orbiter from ${day(m.t0_ms)} to ${day(m.t1_ms)} (UTC): the inbound leg after its Sun–Earth L2 phase, the ballistic lunar flyby of 2025 Dec 12 that tilted its orbit from 2° to 56° against the Moon’s orbit plane, and the year on the 26.82-day member of the Earth–Moon L2 vertical Lyapunov family, a figure-8 that crosses the Earth–Moon line about 35,000 km behind the Moon every 13.4 days.</p>`,
  `<p><strong>What is drawn.</strong> One trajectory reconstructed from ${m.n_obs} ground-based optical positions (${day(m.obs_first_ms)} to ${day(m.obs_last_ms)}), integrated with the Earth, Moon and Sun from JPL DE440s and solar radiation pressure. The ${ephem.burns.length} burns are the smallest set the astrometry requires (0.1–5.3 m/s), not measured burns. Before ${day(m.obs_first_ms)} the track is the first fitted orbit carried backward and is only indicative; after ${day(m.obs_last_ms)} it is a prediction with no further burn, which keeps the pattern for about two more passes. Dashed lines mark both.</p>`,
  '<p><strong>Frames.</strong> <em>ECI</em>: Earth-centred, ICRF axes, true distances; the path relative to the Moon over one revolution is drawn as a pale figure-8 carried with the Moon. <em>EM rotating</em>: the Moon stays on +x and the lunar orbit normal points up; lengths are divided by the instantaneous Earth–Moon distance and shown at 384,400 km, so the Moon and L1–L5 stay fixed and the orbit closes on itself. Readouts are always in true kilometres. Bodies are to scale; markers are enlarged.</p>',
  '<p><strong>Sky panels.</strong> Topocentric directions for the chosen site: the all-sky chart (north up, east left), the same sky centred on the Moon with the horizon, and the altitude over ±12 hours. RA and Dec are J2000 with light-time. Earth orientation uses precession and mean sidereal time only and there is no refraction, so altitudes are good to about 0.01° away from the horizon. Observable means at least 10° up with the Sun below −12°; brightness is not modelled.</p>',
  '<p><strong>Dynamics study.</strong> Why the orbit is a figure-8, which family it belongs to, how unstable it is and what a year of holding it cost: <a href="page/CE6_dynamics_v2.html">Chang’e 6 on an Earth–Moon L2 vertical Lyapunov orbit</a> (English / 中文).</p>',
  '<p><strong>Keys.</strong> <kbd>Space</kbd> play · <kbd>←</kbd> <kbd>→</kbd> one hour (with <kbd>Shift</kbd> one day) · <kbd>[</kbd> <kbd>]</kbd> previous and next event · <kbd>1</kbd> ECI · <kbd>2</kbd> EM rotating.</p>',
  `<p class="fine">Ephemeris JPL DE440s · stars ESA Hipparcos (V &lt; 6.6), constellation lines d3-celestial · Earth NASA Blue Marble and Earth Observatory night lights · Moon LROC WAC mosaic · three.js r170. Illustration: Mickey. Data built ${m.built_utc.slice(0, 10)}.</p>`,
].join('\n  ');
const fields = {
  ABOUT: about, EPHEM: safe(ephem), HIP: safe({ stars: hip.stars }), REF: safe({ lines: ref.lines, names: ref.names }),
  EARTH: await uri('assets/earth_day_4k.webp', 'image/webp'), NIGHT: await uri('assets/earth_night_4k.webp', 'image/webp'),
  MOON: await uri('assets/moon_2k.webp', 'image/webp'), MAP: await uri('assets/earth_map_1k.webp', 'image/webp'),
  // the notices travel with the page: this project's MIT licence, three.js (MIT), the star data (d3-celestial, BSD 3-clause)
  APP: `/* Chang'e 6 cislunar 3D view\n${ownLicense}\nthree.js r170\n${license}\nStar data\n${starLicense}*/\n`.replaceAll('</script', '') + result.outputFiles[0].text.replaceAll('</script', '<\\/script'),
};
const html = template.replace(/\{\{([A-Z_]+)\}\}/g, (_, k) => { if (!(k in fields)) throw new Error(`unknown field ${k}`); return fields[k]; });
const out = path.join(root, 'index.html');
await writeFile(out, html);
console.log(`built ${path.relative(root, out)}: ${(Buffer.byteLength(html) / 1048576).toFixed(2)} MiB`);
