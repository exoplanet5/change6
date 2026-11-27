#!/usr/bin/env python
"""Run find_orb (fo) on one or more 80-col obs files as one object and summarise
the fit: geocentric elements, rms, and residuals per site-night.

Uses catch-atlas's private fo config dir (-x), so ~/.find_orb/sof.txt (shared
with the neocpsat pipeline) is never touched.

    fofit.py obs1.txt [obs2.txt ...] --out orbits/<window>/variants/NAME [--srp] [--mark CE6ATLS]
"""
import argparse, json, re, subprocess, sys
from collections import defaultdict
from pathlib import Path
import numpy as np

sys.path.insert(0, "/Users/mickey/solarsystem/ATALS-data")
from catch_atlas.ephem import FO_BIN, _private_fo_config  # noqa: E402


def run(obs, out, srp=False, extra=()):
    out = Path(out).resolve(); out.mkdir(parents=True, exist_ok=True)
    (out / "fo").mkdir(exist_ok=True)          # fo needs -O to exist
    for f in (out / "fo").glob("*"):
        f.unlink()
    comb = out / "obs.txt"
    lines = []
    for f in obs:
        lines += [ln.rstrip("\n") for ln in open(f) if len(ln.rstrip("\n")) >= 80 and not ln.startswith("#")]
    comb.write_text("\n".join(lines) + "\n")
    cmd = [FO_BIN, str(comb), "-c", "-O", str(out / "fo"), "-h", "3", "-q"]
    if srp:
        cmd += ["-g", "17"]
    cmd += list(extra) + ["-x", str(_private_fo_config()) + "/"]
    (out / "command.txt").write_text(" ".join(cmd) + "\n")
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=1800, cwd=str(out))
    (out / "fo_stdout.txt").write_text(r.stdout + "\n--- stderr\n" + r.stderr)
    return out


def summary(out, mark=None):
    out = Path(out)
    et = (out / "fo" / "elements.txt").read_text(errors="replace")
    g = lambda pat: (re.search(pat, et).group(1) if re.search(pat, et) else "?")  # noqa: E731
    used = re.search(r"(?:From )?(\d+) (?:of (\d+) )?observations", et)
    mr = re.search(r'mean residual\s+(\d*)"\.(\d+)', et)
    rms_s = f"{mr.group(1) or '0'}.{mr.group(2)}" if mr else "?"
    head = (f"i {g(r'Incl\.\s+([\d.]+)')}  Node {g(r'Node\s+([\d.]+)')}  e {g(r'\be\s+([\d.]+)')}  "
            f"P {g(r'P\s+([\d.]+)d')} d  q {g(r'\bq\s*([\d.]+)')}  Q {g(r'\bQ\s*([\d.]+)')}  "
            f"U {g(r'U\s+([\d.]+)')}  rms {rms_s}\"  "
            f"obs {used.group(1) if used else '?'}/{(used.group(2) or used.group(1)) if used else '?'}")
    jf = out / "fo" / "combined.json"
    d = json.load(open(jf if jf.exists() else out / "fo" / "total.json"))
    obj = next(iter(d["objects"].values()))
    res = obj["observations"]["residuals"]
    grp = defaultdict(list)
    for r in res:
        new = mark is not None and mark in r.get("packed", "")
        grp[(r["iso date"][:10], r["obscode"], "NEW" if new else "")].append(r)
    print(head)
    print(f"  {'date':10} {'site':4} {'':3} {'n':>3} {'used':>4} {'dRA':>7} {'dDec':>7} {'rms':>6} {'max':>6}")
    for (dt, code, tag), rr in sorted(grp.items()):
        a = np.array([[x["dRA"], x["dDec"]] for x in rr]); u = [x["incl"] for x in rr]
        tot = np.hypot(a[:, 0], a[:, 1])
        print(f"  {dt} {code:4} {tag:3} {len(rr):3d} {sum(u):4d} {a[:,0].mean():7.2f} {a[:,1].mean():7.2f} "
              f"{np.sqrt((tot**2).mean()):6.2f} {tot.max():6.2f}")
    return head


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("obs", nargs="+")
    ap.add_argument("--out", required=True)
    ap.add_argument("--srp", action="store_true")
    ap.add_argument("--mark", default="CE6ATLS")
    ap.add_argument("--fo-arg", action="append", default=[])
    a = ap.parse_args()
    o = run(a.obs, a.out, a.srp, a.fo_arg)
    summary(o, a.mark)
