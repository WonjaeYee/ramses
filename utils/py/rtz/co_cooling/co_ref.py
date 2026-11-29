"""Non-LTE CO cooling per molecule, for make_co_cooling_table.py (RTZ, rtz_co_cooling.f90): the poptrans escape-probability Newton solver, called point by point.

The level system, lines and collision rates come from pop2_transition/poptrans/lines.py (read only).
Data set 'co26b' (default): Meudon CO v = 0 (J <= 40) and v = 1 (J <= 22), H2 rates of the Meudon files,
H of Walker+15 (v = 0) and Song+15 (v = 1 -> 0), He of Cecchi-Pestellini+02. 'co': same levels, H2 / H
v = 1 -> 0 of Neufeld & Hollenbach 94 / Hollenbach & McKee 79 (the laws in Koyama's vibrational terms).

The escape probability depends on the column only through N / b (tau = kappa N / b). Everything here is
written in Ntil = N(CO) / b [cm^-2 / (km/s)], so a microturbulent b is part of the input.

Colliders: H = (1 - f) n_H, He = y_He n_H, H2 = f n_H / 2 split ortho : para = 3 : 1 (as the poptrans
tables), f = 2 n(H2) / n_H.
"""
from __future__ import annotations

import math
import os
import sys
from pathlib import Path

import numpy as np

# The solver and the CO data come from the pop2_transition project (poptrans/lines.py, data/rates/lines), which
# needs pyCALIMA on the path: POPTRANS_DIR (the folder that holds poptrans/) and PYCALIMA_SRC (pyCALIMA's src/).
POP2 = os.environ.get("POPTRANS_DIR")
PYCALIMA = os.environ.get("PYCALIMA_SRC")
if not POP2:
    sys.exit("co_ref: set POPTRANS_DIR to the pop2_transition folder (and PYCALIMA_SRC to pyCALIMA's src/)")
for q in (PYCALIMA, POP2):
    if q and q not in sys.path:
        sys.path.insert(0, q)
# keep numba's cache out of the pop2_transition tree
os.environ.setdefault("NUMBA_CACHE_DIR", str(Path(os.environ.get("TMPDIR", "/tmp")) / "co_cooling_numba"))

import numba as nb  # noqa: E402
import poptrans.lines as L  # noqa: E402

KB = 1.380649e-16
AMU = 1.66053907e-24
M_CO = 28.010 * AMU
Y_HE = 0.0833            # n_He / n_H (RTZ: X = 0.76 -> y = 0.079; the default of the poptrans tables)
ORTHO = 0.75


def b_thermal_kms(T):
    return np.sqrt(2.0 * KB * np.asarray(T, float) / M_CO) / 1e5


_SYS = {}


def system(tag="co26b"):
    """(arrays tuple for _level_cooling_newton, E1 [K], v array)."""
    if tag not in _SYS:
        s, _ = L._parts(tag, L.MASS_AMU["CO"])[0]
        arrs = (s.g, s.E, s.up, s.lo, s.A, s.dE, s.kappa, s.cu, s.cl, s.logk, s.lgrid)
        _SYS[tag] = (arrs, float(s.dE.min()), s.v.copy(), s)
    return _SYS[tag]


@nb.njit(parallel=True, cache=False)
def _batch(g, E, up, lo, A, dE, kappa, cu, cl, logk, lgrid, T, nH, f, ntil, Tcmb, yhe, tol, max_iter):
    n = T.size
    net = np.empty(n)
    em = np.empty(n)
    ab = np.empty(n)
    its = np.empty(n, dtype=np.int64)
    for i in nb.prange(n):
        x = np.empty(g.size)
        ncoll = np.empty(4)
        ncoll[0] = max(1.0 - f[i], 0.0) * nH[i]         # h
        ncoll[1] = yhe * nH[i]                         # he
        ncoll[2] = 0.75 * 0.5 * f[i] * nH[i]           # oh2
        ncoll[3] = 0.25 * 0.5 * f[i] * nH[i]           # ph2
        # column / b with b = 1 km/s: column = Ntil [cm^-2 per km/s]
        e_, a_, c_, it = L._level_cooling_newton(g, E, up, lo, A, dE, kappa, cu, cl, logk, lgrid, ncoll, T[i],
                                                 Tcmb[i], ntil[i], 1.0e5, x, False, tol, max_iter, 0)
        net[i] = c_
        em[i] = e_
        ab[i] = a_
        its[i] = it
    return net, em, ab, its


def net_per_molecule(T, nH, f, ntil, Tcmb, tag="co26b", yhe=Y_HE, tol=1e-9, max_iter=100, full=False):
    """Net CO cooling per molecule [erg s^-1] (negative: CMB heating). Arrays broadcast.
    ntil = N(CO) / b [cm^-2 (km/s)^-1]."""
    arrs, _, _, _ = system(tag)
    T, nH, f, ntil, Tcmb = np.broadcast_arrays(*[np.asarray(a, float) for a in (T, nH, f, ntil, Tcmb)])
    shape = T.shape
    out = _batch(*arrs, T.ravel().copy(), nH.ravel().copy(), f.ravel().copy(), ntil.ravel().copy(),
                 Tcmb.ravel().copy(), yhe, tol, max_iter)
    if full:
        return tuple(o.reshape(shape) for o in out)
    return out[0].reshape(shape)


def cmb_D(E1, T, Tcmb):
    """D = exp(-E1/T) - exp(-E1/Tcmb): the sign and the zero of the net cooling."""
    T = np.asarray(T, float)
    Tcmb = np.asarray(Tcmb, float)
    with np.errstate(over="ignore", divide="ignore"):
        a = np.exp(-E1 / T)
        b = np.where(Tcmb > 0, np.exp(-E1 / np.where(Tcmb > 0, Tcmb, 1.0)), 0.0)
    return a - b


def koyama00(nH, nH2, nHI, nCO, T):
    """RTZ's CO_cooling_koyama_00 [erg cm^-3 s^-1] (rtz_coolrates_module.f90), for comparisons."""
    T = np.asarray(T, float)
    Ts = T / 1e3
    a = 3.3e6 * np.sqrt(Ts * np.sqrt(Ts)) / nH
    rot = nH * nCO * 4.0 * (KB * T) ** 2 * 9.7e-8 / (nH * 2.76 * KB * (1 + a + 1.5 * np.sqrt(a)))
    Tp = 3080.0
    with np.errstate(over="ignore"):
        vib_h2 = nH2 * nCO * Tp * KB * 4.3e-14 * T * np.exp(-(3.14e5 / T) ** (1 / 3)) * np.exp(-Tp / T)
        vib_h = nHI * nCO * Tp * KB * 3.0e-12 * np.sqrt(T) * np.exp(-(2000.0 / T) ** 3.43) * np.exp(-Tp / T)
    return np.maximum(rot + vib_h2 + vib_h, 1e-100)


if __name__ == "__main__":
    import time
    arrs, E1, v, s = system()
    t = time.time()
    r = net_per_molecule([10.0, 4.0, 30.0], 3e4, 1.0, [1e15, 1e17, 1e17], 2.725)
    print("warm-up", time.time() - t, r)
    N = 20000
    rng = np.random.default_rng(1)
    T = 10 ** rng.uniform(0.5, 3.5, N)
    t = time.time()
    r = net_per_molecule(T, 1e4, 0.9, 1e16, 2.725)
    print(f"{N} solves in {time.time() - t:.2f} s on {nb.get_num_threads()} threads")
