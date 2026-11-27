#!/usr/bin/env python
"""Build the bilingual (English / 中文) dynamics page: one self-contained HTML file.

    python scripts/build_page.py        # page/src/template.html    -> page/CE6_dynamics.html     (full page)
    python scripts/build_page.py v2     # page/src/template_v2.html -> page/CE6_dynamics_v2.html  (short version)

What goes in
  - every figure named {{IMG:<png name>}} in the template, re-encoded as WebP (2400 px wide) and
    inlined; the page links each one to the full-resolution PNG in ../plots/
  - {{VIEWER_DATA}}: JSON for the 3D viewer (2026 track and the 2025 insertion in the rotating
    frame, 73 members of the L2 vertical family, burns, passes, L1/L2)
  - {{POSTER}}: a frame of plots/CE6_figure8_2026.mp4 as the video poster (the video itself is linked)
  - {{BUILT}}: build date
Needs plots/data/{year_traj_dv0.1,dyn_family,insertion}.npz.
"""
import base64, io, json, re, subprocess, sys, tempfile
from datetime import date
from pathlib import Path

import numpy as np
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parent))
import vis_common as V  # noqa: E402
import dyn_cr3bp as C  # noqa: E402

PAGE = V.ROOT / "page"
VARIANT = sys.argv[1] if len(sys.argv) > 1 else ""                      # "" = full page, "v2" = short version
SFX = f"_{VARIANT}" if VARIANT else ""
SRC, OUT = PAGE / "src" / f"template{SFX}.html", PAGE / f"CE6_dynamics{SFX}.html"
J0 = 2461000.5                                   # day offsets in the JSON are from this JD (UTC ~ TT here)


def webp_uri(png, width=2400, q=86):
    im = Image.open(png).convert("RGB")
    if im.width > width:
        im = im.resize((width, round(im.height * width / im.width)), Image.LANCZOS)
    b = io.BytesIO()
    im.save(b, "WEBP", quality=q, method=6)
    return "data:image/webp;base64," + base64.b64encode(b.getvalue()).decode(), im.size


def poster_uri():
    mp4 = V.PLOTS / "CE6_figure8_2026.mp4"
    if not mp4.exists():
        return ""
    with tempfile.TemporaryDirectory() as d:
        jpg = Path(d) / "p.jpg"
        subprocess.run(["ffmpeg", "-loglevel", "error", "-ss", "14", "-i", str(mp4), "-frames:v", "1", "-vf", "scale=1280:-1",
                        str(jpg)], check=True)
        im = Image.open(jpg).convert("RGB")
        b = io.BytesIO(); im.save(b, "WEBP", quality=80)
    return "data:image/webp;base64," + base64.b64encode(b.getvalue()).decode()


def rnd(a, k=4):
    return np.round(np.asarray(a, float), k).tolist()


def viewer_data():
    D = np.load(V.DATA / "year_traj_dv0.1.npz")
    jd, rot, y, ym, kind = D["jd"], D["rot"], D["y"], D["ym"], D["kind"]
    s = slice(None, None, 3)
    dE = np.linalg.norm(y[:, :3], axis=1) / 1e3; dM = np.linalg.norm(y[:, :3] - ym[:, :3], axis=1) / 1e3
    out = dict(j0=J0, ce6=dict(t=rnd(jd[s] - J0, 3), x=rnd(rot[s, 0]), y=rnd(rot[s, 1]), z=rnd(rot[s, 2]),
                                dE=rnd(dE[s], 1), dM=rnd(dM[s], 1), k=kind[s].astype(int).tolist()))
    # burns of the reconstruction
    nodes, act, dv = D["nodes"], D["active"], D["dv"]
    bt = nodes[act]
    out["burns"] = dict(t=rnd(bt - J0, 3), x=rnd(np.interp(bt, jd, rot[:, 0])), y=rnd(np.interp(bt, jd, rot[:, 1])),
                        z=rnd(np.interp(bt, jd, rot[:, 2])), dv=rnd(np.linalg.norm(dv[act], axis=1), 3))
    summ = json.load(open(V.DATA / "year_summary_dv0.1.json"))
    out["passes"] = dict(t=rnd([p["jd"] - J0 for p in summ["passes_final"]], 3), d=rnd([p["d_km"] / 1e3 for p in summ["passes_final"]], 2))
    # the 2025 insertion
    ip = V.DATA / "insertion.npz"
    if ip.exists():
        I = np.load(ip)
        m = (I["jd"] < jd[0]) & np.isfinite(I["rot_joint"][:, 0])
        r = I["rot_joint"][m][::2]; t = I["jd"][m][::2]
        yi = I["y_joint"][m][::2]; ymi = I["ym"][m][::2]
        out["ins"] = dict(t=rnd(t - J0, 3), x=rnd(r[:, 0]), y=rnd(r[:, 1]), z=rnd(r[:, 2]),
                          dE=rnd(np.linalg.norm(yi[:, :3], axis=1) / 1e3, 1), dM=rnd(np.linalg.norm(yi[:, :3] - ymi[:, :3], axis=1) / 1e3, 1))
    # the family: members every 2.5 deg of inclination, geocentric rotating frame (Moon at x = 1)
    F = np.load(V.DATA / "dyn_family.npz")
    fam = []
    for inc in np.arange(0.5, 180.0, 2.5):
        i = int(np.argmin(np.abs(F["inc"] - inc)))
        m = C.member(F["q"][i], nsamp=145)
        tr = m["traj"]
        lam = lambda nu: nu + np.sqrt(max(nu * nu - 1, 0))  # noqa: E731
        T = m["T"] * C.TU
        n1, n2 = float(m["nu"][0].real), float(m["nu"][1].real)
        fam.append(dict(inc=round(float(F["inc"][i]), 2), T=round(T, 3), C=round(float(m["C"]), 4), nu1=round(n1, 2), nu2=round(n2, 3),
                        e1=round(T / np.log(lam(n1)), 2) if n1 > 1 else None, e2=round(T / np.log(lam(n2)), 2) if n2 > 1.0005 else None,
                        zmax=round(float(m["zmax"]), 3), dmoon=round(float(m["dmoon"]) * C.A_EM), x=rnd(tr[:, 0] + C.MU, 4),
                        y=rnd(tr[:, 1], 4), z=rnd(tr[:, 2], 4)))
    out["fam"] = fam
    out["pts"] = {"L1": V.LPTS["L1"], "L2": V.LPTS["L2"]}
    return out


def main():
    html = SRC.read_text()
    names = sorted(set(re.findall(r"\{\{IMG:([\w.\-]+)\}\}", html)))
    sizes = {}
    for n in names:
        png = V.PLOTS / f"{n}.png"
        if not png.exists():
            print(f"  MISSING figure {png.name}", file=sys.stderr)
            uri, size = "", (0, 0)
        else:
            uri, size = webp_uri(png)
        html = html.replace("{{IMG:%s}}" % n, uri)
        sizes[n] = size
        print(f"  {n}: {len(uri) / 1e3:.0f} kB", file=sys.stderr)
    html = html.replace("{{VIEWER_DATA}}", json.dumps(viewer_data(), separators=(",", ":")))
    if "{{POSTER}}" in html:
        html = html.replace("{{POSTER}}", poster_uri())
    html = html.replace("{{BUILT}}", date.today().isoformat())
    left = re.findall(r"\{\{[A-Z_]+[^}]*\}\}", html)
    if left:
        print("unfilled placeholders:", sorted(set(left)), file=sys.stderr)
    OUT.write_text(html)
    print(f"wrote {OUT}  {OUT.stat().st_size / 1e6:.1f} MB", file=sys.stderr)


if __name__ == "__main__":
    main()
