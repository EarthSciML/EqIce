"""Measure what QUESTIONS.md Q1 costs: PISM's enthalpy column step solved on its 62-level fine grid (with
the storage -> fine -> storage interpolation of ColumnInterpolation, linear) and on the 61 storage levels,
both in numpy from the C++ inputs of step n, for the columns of a window; the fine-grid result reproduces
the C++ output (to ~1e-11 J/kg), so the storage-grid result's difference from it is the grid choice alone.
Columns with a Neumann base, no drainage: exact on step 1; from step 2 the temperate, wet dome base (Dirichlet or zero-flux, drainage) is outside this replica, so compare steps there with the model instead.

usage: python3 energy_grid_difference.py <step> <i0> <j0> <N>
"""
import sys
import os

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dumps  # noqa: E402

rho, c, k, ratio, g, beta, Tm, T0 = 910., 2009., 2.1, 0.1, 9.81, 7.9e-8, 273.15, 223.15
dx = 58064.51612903226
zc = np.arange(61) * 4000 / 60
zf = np.arange(62) * 4000 / 61


def c2f(x, kmax):
    out = np.empty(62)
    for kk in range(62):
        m = min(np.searchsorted(zc, zf[kk], side="right") - 1, 60)
        out[kk] = x[m] if (kk > kmax or m == 60) else x[m] + (zf[kk] - zc[m]) / (zc[m + 1] - zc[m]) * (x[m + 1] - x[m])
    return out


def f2c(x):
    out = np.empty(61)
    for kk in range(60):
        m = min(np.searchsorted(zf, zc[kk], side="right") - 1, 60)
        out[kk] = x[m] + (zc[kk] - zf[m]) / (zf[m + 1] - zf[m]) * (x[m + 1] - x[m])
    out[60] = x[min(np.searchsorted(zf, zc[60], side="right") - 1, 61)]
    return out


def column(z, dz, dt, Ec, uc, vc, wc, sc, Ee, Ew, En, Es, Hc, q, fb, Ts):
    Mz = len(Ec)
    ks = min(int(Hc // dz), Mz - 1)
    if ks == 0:
        return np.full(Mz, c * (min(Ts, Tm - beta * rho * g * Hc) - T0))
    p = rho * g * (Hc - z)
    Esat = np.where(np.arange(Mz) <= ks, c * (Tm - beta * p - T0), c * (Tm - T0))
    lam = 1.0
    for kk in range(ks + 1):
        if Ec[kk] > Esat[kk]:
            lam = 0.0
            break
        lam = min(lam, 2 * k / ((abs(wc[kk]) + 1e-6 / 3.15569259747e7) * rho * c * dz))
    Rc = k / c * dt / (dz ** 2 * rho)
    Rv = np.array([Rc if Ec[kk] < Esat[kk] else ratio * Rc for kk in range(Mz)])
    Rv[0] = Rc if Ec[1] < Esat[1] else ratio * Rc
    nu = dt / dz
    A = np.zeros((ks + 1, ks + 1))
    b = np.zeros(ks + 1)
    up = lambda uu, Em, E_, Ep: uu / dx * ((Ep - E_) if uu < 0 else (E_ - Em))
    for kk in range(1, ks):
        Rm, Rp, nw = 0.5 * (Rv[kk - 1] + Rv[kk]), 0.5 * (Rv[kk] + Rv[kk + 1]), nu * wc[kk]
        Al, Ad, Au = (0.5 * lam - 1, 1 - lam, 0.5 * lam) if wc[kk] >= 0 else (-0.5 * lam, lam - 1, 1 - 0.5 * lam)
        A[kk, kk - 1], A[kk, kk], A[kk, kk + 1] = -Rm + nw * Al, 1 + Rm + Rp + nw * Ad, -Rp + nw * Au
        b[kk] = Ec[kk] + dt * (sc[kk] / rho - up(uc[kk], Ew[kk], Ec[kk], Ee[kk]) - up(vc[kk], Es[kk], Ec[kk], En[kk]))
    G = -(q + fb) / (rho * dz ** 2 * Rv[0] / dt)
    Rm, Rp, mu = Rv[0], 0.5 * (Rv[0] + Rv[1]), 0.5 * nu * wc[0]
    Ad, Au, Ab = (lam - 1, 1 - lam, -lam) if wc[0] < 0 else (1 - lam, lam - 1, lam - 2)
    A[0, 0], A[0, 1] = 1 + Rm + Rp + 2 * mu * Ad, -Rm - Rp + 2 * mu * Au
    b[0] = Ec[0] + 2 * G * dz * (-Rm + mu * Ab) + dt * (sc[0] / rho - up(uc[0], Ew[0], Ec[0], Ee[0]) - up(vc[0], Es[0], Ec[0], En[0]))
    Eks = c * (min(Ts, Tm - beta * rho * g * (Hc - ks * dz)) - T0)
    A[ks, ks], b[ks] = 1, Eks
    out = np.full(Mz, Eks)
    out[:ks + 1] = np.linalg.solve(A, b)
    return out


def main(n, i0, j0, N):
    R = lambda v: dumps.read_netcdf(f"energy/inputs_step{n}.nc", v)
    E, Eo, H, u, v, w, sig, Fb, q, Ts = (R(x) for x in ("enthalpy_in", "enthalpy", "thk", "uvel", "vvel", "wvel_rel",
                                                       "strain_heating", "bfrict", "heat_flux_from_bedrock", "ice_surface_temp"))
    dt = 31536000.0
    worst_f, worst_s, worst_s_int = 0.0, 0.0, 0.0
    for i in range(i0, i0 + N):
        for j in range(j0, j0 + N):
            ksf = min(int(H[i, j] // (4000 / 61)), 61)
            f = lambda a: c2f(a, ksf)
            xf = f2c(column(zf, 4000 / 61, dt, f(E[i, j]), f(u[i, j]), f(v[i, j]), f(w[i, j]), f(sig[i, j]),
                            f(E[i + 1, j]), f(E[i - 1, j]), f(E[i, j + 1]), f(E[i, j - 1]), H[i, j], q[i, j], Fb[i, j], Ts[i, j]))
            xs = column(zc, 4000 / 60, dt, E[i, j], u[i, j], v[i, j], w[i, j], sig[i, j],
                        E[i + 1, j], E[i - 1, j], E[i, j + 1], E[i, j - 1], H[i, j], q[i, j], Fb[i, j], Ts[i, j])
            worst_f = max(worst_f, np.abs(xf - Eo[i, j]).max())
            d = np.abs(xs - Eo[i, j])
            worst_s = max(worst_s, d.max())
            ks = int(H[i, j] // (4000 / 60))
            if ks > 3:
                worst_s_int = max(worst_s_int, d[:ks - 2].max())
    print(f"fine-grid replica vs C++: max |dE| {worst_f:.3e} J/kg")
    print(f"storage-grid scheme vs C++: max |dE| {worst_s:.3e} J/kg; below the top three ice levels {worst_s_int:.3e} J/kg")


if __name__ == "__main__":
    a = [int(x) for x in sys.argv[1:5]]
    main(*a)
