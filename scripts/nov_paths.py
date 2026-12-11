"""Paths of the November 2026 orbit window, shared by novfit / nov_hpop / nov_clones / nov_ephem.

Since 2026-12-09 the window is Nov 22-30 (the four Z84 positions of Nov 30 added; it spans the
Nov 26 lunar pass).  The earlier Nov 22-25 fit is kept as it was in orbits/2026-11-22_to_11-25/.

orbits/2026-11-22_to_11-30/
  CE6_elements_epoch2026-11-24.0TT.txt   best orbit, fo elements + state vector (copy of best/elements.txt)
  CE6_state_epoch2026-11-24.0TT.json     best state (km, km/s) + 6x6 covariance
  ephem_*.csv                            HPOP ephemerides from the best orbit
  best/                                  fo run of the best fit (variant all_w)
  variants/<name>/                       other fo fits of the same window
  checks/                                HPOP check, clones, ephemeris checks, variant table
  obs/                                   fo input files built from obs/
orbits/_fo_cfg/                          private find_orb config used by fo_clean (all windows)
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ORBITS = ROOT / "orbits"
FO_CFG = ORBITS / "_fo_cfg"
WIN = ORBITS / "2026-11-22_to_11-30"
OBS = WIN / "obs"
BEST = WIN / "best"
VARIANTS = WIN / "variants"
CHECKS = WIN / "checks"
EPOCH_TAG = "epoch2026-11-24.0TT"
ELEMENTS = WIN / f"CE6_elements_{EPOCH_TAG}.txt"
STATE = WIN / f"CE6_state_{EPOCH_TAG}.json"
BEST_VARIANT = "all_w"


def fit_dir(name):
    """fo output directory of a fit variant; the adopted variant lives in best/."""
    return BEST if name == BEST_VARIANT else VARIANTS / name
