"""Point-mass ephemeris model with variational equations, for the CE6 stability study.

Earth-centred ICRF, km and km/s, time = JD TT.  Forces: Earth, Moon and Sun point masses (DE440s)
and optional cannonball SRP, the same model as dv_solve.py used through HPOP.  What HPOP does not
give is the state-transition matrix, which is integrated here with the state.

    from dyn_eph import Eph
    E = Eph(jd0, jd1)                        # ephemeris splines over [jd0, jd1]
    yf, phi = E.flow(y0, t0, t1, stm=True)   # state and d(yf)/d(y0)
"""
import os

import numpy as np
from jplephem.spk import SPK
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline

GM_E, GM_M, GM_S = 398600.435507, 4902.800118, 132712440041.279419
MU_EM = GM_M / (GM_E + GM_M)
AU = 149597870.7
P_SRP = 4.56e-6 * 1e-3            # N/m^2 at 1 au -> kg km / s^2 / m^2  (acc = P * AMR, km/s^2)
KERNEL = os.path.expanduser("~/JPLDE/de440s.bsp")
DAY = 86400.0


class Eph:
    def __init__(self, jd0, jd1, step=0.02, amr=0.0, cr=1.0):
        k = SPK.open(KERNEL)
        t = np.arange(jd0 - 1.0, jd1 + 1.0 + step, step)
        pe, ve = k[3, 399].compute_and_differentiate(t)          # EMB -> Earth
        pm, vm = k[3, 301].compute_and_differentiate(t)          # EMB -> Moon
        pb, vb = k[0, 3].compute_and_differentiate(t)            # SSB -> EMB
        ps, vs = k[0, 10].compute_and_differentiate(t)           # SSB -> Sun
        k.close()
        moon = (pm - pe).T; vmoon = (vm - ve).T / DAY
        sun = (ps - pb - pe).T; vsun = (vs - vb - ve).T / DAY
        self.moon = CubicHermiteSpline(t, moon, vmoon * DAY)
        self.sun = CubicHermiteSpline(t, sun, vsun * DAY)
        self.moon_v = self.moon.derivative()
        self.jd0, self.jd1 = jd0, jd1
        self.amr, self.cr = amr, cr

    def moon_state(self, jd):
        jd = np.atleast_1d(jd)
        return np.hstack([self.moon(jd), self.moon_v(jd) / DAY])

    def _acc(self, jd, r, grad):
        rm = self.moon(jd); rs = self.sun(jd)
        a = -GM_E * r / np.dot(r, r) ** 1.5
        G = _grad(r, GM_E) if grad else None
        for rb, gm in ((rm, GM_M), (rs, GM_S)):
            d = r - rb
            a += -gm * d / np.dot(d, d) ** 1.5 - gm * rb / np.dot(rb, rb) ** 1.5
            if grad:
                G += _grad(d, gm)
        if self.amr:
            d = r - rs
            dn = np.linalg.norm(d)
            a += self.cr * P_SRP * self.amr * (AU / dn) ** 2 * d / dn
        return a, G

    def rhs(self, t, y):                       # t in days from self._t0
        a, _ = self._acc(self._t0 + t, y[:3], False)
        return np.concatenate([y[3:6] * DAY, a * DAY])

    def rhs_stm(self, t, y):
        a, G = self._acc(self._t0 + t, y[:3], True)
        phi = y[6:].reshape(6, 6)
        dphi = np.empty((6, 6))
        dphi[:3] = phi[3:] * DAY
        dphi[3:] = G @ phi[:3] * DAY
        return np.concatenate([y[3:6] * DAY, a * DAY, dphi.ravel()])

    def flow(self, y0, t0, t1, stm=False, dense=False, t_eval=None, rtol=1e-11, atol=1e-9, events=None):
        """Propagate y0 (km, km/s) from JD t0 to t1.  Returns yf [, phi] or the solve_ivp solution
        if dense / t_eval / events is given (its time variable is days from t0)."""
        self._t0 = t0
        if stm:
            sol = solve_ivp(self.rhs_stm, (0, t1 - t0), np.concatenate([y0, np.eye(6).ravel()]), method="DOP853",
                            rtol=rtol, atol=atol, dense_output=dense, t_eval=None if t_eval is None else t_eval - t0)
            if dense or t_eval is not None:
                return sol
            return sol.y[:6, -1], sol.y[6:, -1].reshape(6, 6)
        sol = solve_ivp(self.rhs, (0, t1 - t0), y0, method="DOP853", rtol=rtol, atol=atol, dense_output=dense,
                        t_eval=None if t_eval is None else t_eval - t0, events=events)
        if dense or t_eval is not None or events is not None:
            return sol
        return sol.y[:, -1]

    # ------------------------------------------------------------ rotating (pulsating) frame
    def frame(self, jd):
        """Rotation matrices R (N,3,3) ICRF -> synodic, Earth-Moon distance d, and angular rate
        of the frame (rad/s) at JD TT."""
        ym = self.moon_state(jd)
        rm, vm = ym[:, :3], ym[:, 3:]
        d = np.linalg.norm(rm, axis=1)
        xh = rm / d[:, None]
        h = np.cross(rm, vm); hn = np.linalg.norm(h, axis=1)
        zh = h / hn[:, None]
        yh = np.cross(zh, xh)
        return np.stack([xh, yh, zh], 1), d, hn / d ** 2, ym

    def to_synodic(self, jd, y):
        """Geocentric ICRF states (N,6) -> pulsating synodic frame, barycentric, nondimensional:
        positions / Earth-Moon distance, velocities with the frame's rotation and pulsation
        removed, in units of (distance x angular rate).  This is the frame in which the elliptic
        problem looks like the circular one."""
        jd = np.atleast_1d(jd); y = np.atleast_2d(y)
        R, d, w, ym = self.frame(jd)
        r = np.einsum("nij,nj->ni", R, y[:, :3])
        v = np.einsum("nij,nj->ni", R, y[:, 3:])
        v = v - np.cross(np.column_stack([np.zeros_like(w), np.zeros_like(w), w]), r)     # rotation
        ddot = np.einsum("ni,ni->n", ym[:, :3], ym[:, 3:]) / d
        v = v - r * (ddot / d)[:, None]                                                    # pulsation
        out = np.hstack([r / d[:, None], v / (d * w)[:, None]])
        out[:, 0] -= MU_EM
        return out


def _grad(d, gm):
    r2 = np.dot(d, d)
    return gm * (3 * np.outer(d, d) / r2 ** 2.5 - np.eye(3) / r2 ** 1.5)
