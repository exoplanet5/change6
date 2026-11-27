"""Earth-Moon CR3BP: the L2 vertical Lyapunov family, its stability, and the member that
matches the Chang'e 6 orbiter.

Barycentric rotating frame, nondimensional: Earth at (-mu, 0, 0), Moon at (1-mu, 0, 0),
length unit = Earth-Moon distance, time unit = sidereal month / 2 pi.

    python scripts/dyn_cr3bp.py            # -> plots/data/dyn_family.npz (+ printed table)

The family is continued by pseudo-arclength from the linear vertical mode at L2, using the
double symmetry of these orbits: start on the x axis with velocity (0, vy, vz), and a quarter
period later the orbit meets the x-z plane perpendicularly (vx = vz = 0).
"""
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

GM_E, GM_M = 398600.4418, 4902.800066
MU = GM_M / (GM_E + GM_M)
A_EM = 384400.0                      # km, used only to quote lengths
T_SID = 27.321661                    # d
TU = T_SID / (2 * np.pi)             # d per time unit
VU = A_EM / (TU * 86400.0)           # km/s per velocity unit
DATA = Path(__file__).resolve().parents[1] / "plots" / "data"


def lpoint(mu=MU, which=2):
    f = lambda x: x - (1 - mu) * (x + mu) / abs(x + mu) ** 3 - mu * (x - 1 + mu) / abs(x - 1 + mu) ** 3  # noqa: E731
    if which == 1:
        return brentq(f, 0.5, 1 - mu - 1e-6)
    if which == 2:
        return brentq(f, 1 - mu + 1e-6, 1.5)
    return brentq(f, -1.5, -0.5)


def accel_jac(s, mu=MU):
    """Acceleration terms and the 3x3 Hessian of the effective potential at s[:3]."""
    x, y, z = s[0], s[1], s[2]
    d = np.array([x + mu, y, z]); r = np.array([x - 1 + mu, y, z])
    d3 = np.dot(d, d) ** 1.5; r3 = np.dot(r, r) ** 1.5
    g = -(1 - mu) * d / d3 - mu * r / r3
    g[0] += x; g[1] += y
    d5 = d3 * np.dot(d, d); r5 = r3 * np.dot(r, r)
    U = (-(1 - mu) / d3 - mu / r3) * np.eye(3) + 3 * (1 - mu) * np.outer(d, d) / d5 + 3 * mu * np.outer(r, r) / r5
    U[0, 0] += 1; U[1, 1] += 1
    return g, U


def rhs(t, y, mu=MU):
    g, _ = accel_jac(y, mu)
    return [y[3], y[4], y[5], g[0] + 2 * y[4], g[1] - 2 * y[3], g[2]]


def rhs_stm(t, y, mu=MU):
    g, U = accel_jac(y, mu)
    A = np.zeros((6, 6))
    A[:3, 3:] = np.eye(3); A[3:, :3] = U
    A[3, 4] = 2; A[4, 3] = -2
    phi = y[6:].reshape(6, 6)
    out = np.empty(42)
    out[:6] = [y[3], y[4], y[5], g[0] + 2 * y[4], g[1] - 2 * y[3], g[2]]
    out[6:] = (A @ phi).ravel()
    return out


def flow(s0, t, stm=False, dense=False, rtol=1e-12, atol=1e-13, mu=MU):
    if stm:
        y0 = np.concatenate([s0, np.eye(6).ravel()])
        sol = solve_ivp(rhs_stm, (0, t), y0, method="DOP853", rtol=rtol, atol=atol, args=(mu,), dense_output=dense)
        return (sol.y[:6, -1], sol.y[6:, -1].reshape(6, 6), sol) if dense else (sol.y[:6, -1], sol.y[6:, -1].reshape(6, 6))
    sol = solve_ivp(rhs, (0, t), s0, method="DOP853", rtol=rtol, atol=atol, args=(mu,), dense_output=dense)
    return (sol.y[:, -1], sol) if dense else sol.y[:, -1]


def jacobi(s, mu=MU):
    s = np.atleast_2d(s)
    x, y, z = s[:, 0], s[:, 1], s[:, 2]
    d = np.sqrt((x + mu) ** 2 + y * y + z * z); r = np.sqrt((x - 1 + mu) ** 2 + y * y + z * z)
    return x * x + y * y + 2 * (1 - mu) / d + 2 * mu / r - (s[:, 3:] ** 2).sum(1)


# ----------------------------------------------------------------- vertical family
def resid(q, mu=MU):
    """q = (x0, vy0, vz0, tq).  Residual: (y, vx, vz) at tq, and its Jacobian wrt q."""
    x0, vy0, vz0, tq = q
    s0 = np.array([x0, 0, 0, 0, vy0, vz0])
    sf, phi = flow(s0, tq, stm=True, mu=mu)
    f = np.array(rhs(0, sf, mu))
    F = np.array([sf[1], sf[3], sf[5]])
    J = np.column_stack([phi[[1, 3, 5], 0], phi[[1, 3, 5], 4], phi[[1, 3, 5], 5], f[[1, 3, 5]]])
    return F, J


def correct(q, tangent=None, qpred=None, mu=MU, tol=1e-11, itmax=25):
    """Newton; with a tangent, the pseudo-arclength condition (q - qpred).tangent = 0 is added."""
    q = np.array(q, float)
    for _ in range(itmax):
        F, J = resid(q, mu)
        if tangent is not None:
            F = np.append(F, np.dot(q - qpred, tangent)); J = np.vstack([J, tangent])
            dq = np.linalg.solve(J, -F)
        else:                                   # fixed vz0 (start of the family)
            dq = np.zeros(4)
            dq[[0, 1, 3]] = np.linalg.solve(J[:, [0, 1, 3]], -F)
        q += dq
        if np.abs(F).max() < tol:
            return q, J
    raise RuntimeError("no convergence")


def member(q, mu=MU, nsamp=721):
    """Properties of the family member q = (x0, vy0, vz0, T/4)."""
    x0, vy0, vz0, tq = q
    s0 = np.array([x0, 0, 0, 0, vy0, vz0]); T = 4 * tq
    sf, M, sol = flow(s0, T, stm=True, dense=True, mu=mu)
    lam = np.linalg.eigvals(M)
    # the two nontrivial reciprocal pairs: nu = (lambda + 1/lambda)/2, from the characteristic polynomial
    a = 2 - np.trace(M)
    b = 0.5 * (a * a + 2 - np.trace(M @ M))
    disc = np.sqrt(complex(a * a - 4 * b + 8))
    p, qq = (-a + disc) / 2, (-a - disc) / 2          # p = lambda1 + 1/lambda1, etc.
    nu = np.array([p / 2, qq / 2])
    nu = nu[np.argsort(-np.abs(nu))]
    tt = np.linspace(0, T, nsamp)
    s = sol.sol(tt)[:6].T
    # geocentric inertial inclination to the Moon's orbit plane, at maximum |z|
    k = np.argmax(np.abs(s[:, 2]))
    r = s[k, :3] + [mu, 0, 0]
    v = s[k, 3:] + np.cross([0, 0, 1.0], r)
    h = np.cross(r, v)
    inc = np.degrees(np.arccos(h[2] / np.linalg.norm(h)))
    dm = np.linalg.norm(s[:, :3] - [1 - mu, 0, 0], axis=1)
    return dict(q=np.array(q), s0=s0, T=T, C=jacobi(s0, mu)[0], nu=nu, lam=lam, M=M, traj=s, t=tt,
                zmax=np.abs(s[:, 2]).max(), ymax=np.abs(s[:, 1]).max(), xmin=s[:, 0].min(), xmax=s[:, 0].max(),
                inc=inc, dmoon=dm.min(), closure=np.abs(sf - s0).max(),
                vpass=np.linalg.norm(s0[3:]))


def family(mu=MU, ds=0.01, nmax=4000, verbose=True):
    xl = lpoint(mu, 2)
    _, U = accel_jac(np.array([xl, 0, 0, 0, 0, 0]), mu)
    wv = np.sqrt(-U[2, 2])
    out = []
    q, _ = correct([xl, 0.0, 1e-3, np.pi / (2 * wv)], mu=mu)
    q2, _ = correct([q[0], q[1], 2e-3, q[3]], mu=mu)
    tangent = (q2 - q) / np.linalg.norm(q2 - q)
    out.append(q); out.append(q2); q = q2
    step = ds
    while len(out) < nmax:
        qpred = q + step * tangent
        try:
            qn, J = correct(qpred, tangent, qpred, mu=mu)
        except (RuntimeError, np.linalg.LinAlgError):
            step *= 0.5
            if step < 1e-6:
                break
            continue
        tn = qn - q; tn /= np.linalg.norm(tn)
        if np.dot(tn, tangent) < 0.8:               # too sharp a turn: shorten the step
            step *= 0.5
            if step < 1e-6:
                break
            continue
        tangent, q = tn, qn
        out.append(q)
        step = min(ds, step * 1.3)
        if abs(q[2]) < 5e-4 and len(out) > 50:      # vz0 -> 0: the family meets the planar orbit
            break
    if verbose:
        print(f"family: {len(out)} members, wv = {wv:.5f}, L2 at {xl:.6f}", file=sys.stderr)
    return np.array(out)


def find_member(fam, T_target, mu=MU):
    """Family member with period T_target (first crossing along the family)."""
    T = 4 * fam[:, 3]
    k = np.where((T[:-1] - T_target) * (T[1:] - T_target) <= 0)[0]
    res = []
    for i in k:
        # Newton with the period fixed: unknowns (x0, vy0, vz0)
        w = (T_target - T[i]) / (T[i + 1] - T[i])
        q = fam[i] + w * (fam[i + 1] - fam[i]); q[3] = T_target / 4
        for _ in range(20):
            F, J = resid(q, mu)
            q[:3] += np.linalg.solve(J[:, :3], -F)
            if np.abs(F).max() < 1e-12:
                break
        res.append(q.copy())
    return res


def main():
    fam = family()
    rows = []
    keep = dict(q=[], T=[], C=[], nu1=[], nu2=[], zmax=[], ymax=[], xmin=[], xmax=[], inc=[], dmoon=[], vpass=[])
    for i, q in enumerate(fam):
        m = member(q, nsamp=361)
        keep["q"].append(q); keep["T"].append(m["T"]); keep["C"].append(m["C"])
        keep["nu1"].append(m["nu"][0]); keep["nu2"].append(m["nu"][1])
        for k in ("zmax", "ymax", "xmin", "xmax", "inc", "dmoon", "vpass"):
            keep[k].append(m[k])
        rows.append(m)
    K = {k: np.array(v) for k, v in keep.items()}
    DATA.mkdir(parents=True, exist_ok=True)
    np.savez(DATA / "dyn_family.npz", mu=MU, TU=TU, A_EM=A_EM, **K)
    idx = np.unique(np.linspace(0, len(fam) - 1, 45).astype(int))
    print(" x0      vy0     vz0     T     T(d)    C       zmax   ymax   xmin   inc   dMoon(km)  nu1        nu2")
    for i in idx:
        print(f"{K['q'][i,0]:.5f} {K['q'][i,1]:+.4f} {K['q'][i,2]:.4f} {K['T'][i]:.4f} {K['T'][i]*TU:6.2f} {K['C'][i]:+.4f} "
              f"{K['zmax'][i]:.3f} {K['ymax'][i]:.3f} {K['xmin'][i]:.3f} {K['inc'][i]:6.1f} {K['dmoon'][i]*A_EM:9.0f} "
              f"{K['nu1'][i].real:10.3f}{'' if abs(K['nu1'][i].imag)<1e-6 else 'c'} {K['nu2'][i].real:8.4f}{'' if abs(K['nu2'][i].imag)<1e-6 else 'c'}")


if __name__ == "__main__":
    main()
