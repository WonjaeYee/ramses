"""tests/dust_gsd/kernel: the GSD drift kernels (calima/dust_gsd_closure.f90) against their pyCALIMA mirror.

RAMSES runs in its kernel-test mode (calima_params: gsd_kernel_test=.true.), which reads bin states and node drifts
from gsd_kernel_test.in, writes each state's profile (lambda, spike, u_spike), its flux moments P(1:4), Q(1:4)
(gsd_flux_moments), the law's max |w| and the mass-weighted mean u, and stops at start-up. The mirror computes the
same with pycalima.gsd.drift (_profile with beta_tables, _flux_moments, law_max_abs), on a one-bin grid per RAMSES
bin built from the M/Ntilde bounds RAMSES prints (m_ref = 1, so N = Ntilde).

The states per bin: in-bin states s = (m_bar/m_min - 1)/(eta - 1) over [0, 1] (both edges and the spike states next to
them included) and, for half of them, the log mean mass q = ln(m_bar/m_min)/ln(eta) uniform over [0, 1] (in a wide bin
uniform s leaves the lower half of the bin empty); an empty bin; node drifts with no sign change, one, and two (a
maximum inside the bin), at several amplitudes.
PASS if lambda, u_spike, P, Q, max |w| and the mean u agree to 1e-10, and the spike flags agree (RAMSES against the
mirror with the same tables), and if P and Q from the tables are within 1e-3 of their scale of the mirror's with beta
solved for each state, in every bin with eta <= 1e3 (the tables against the closure itself: a table that is wrong in
both codes alike passes the parity, as the linear-s table did in wide bins). Wider bins are reported only: there the
257-point table's lambda is off by ~0.2 % next to the upper edge (beta ~ 1/(1 - q)), which a cubic law changing sign
twice turns into up to 4e-2 of scale (2026-11-27). The flux moments
are compared relative to the larger of their value and their natural scale max|w|^k (k = 1, 2): where the integral
nearly cancels (a value 1e-7 of its scale, in a bin 50 wide in radius, or lambda next to -1), both codes keep only
round-off of that scale, and differ by it.

    python run_kernel.py EXE OUTDIR [--law linear|quadratic|cubic] [--n 400]

EXE: a 1D NGSD=1 build of the passive-scalar suite's HHeCO_gsd set (tests/passive_scalars/build.sh). Needs
pyCALIMA (PYTHONPATH=<pyCALIMA-gsd>/src) and $RTZ_DATA, as the suite.
"""
import argparse
import os
import re
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "passive_scalars", "common"))
import ps_cases as C  # noqa: E402

LAW_T = {"linear": (0.0, 0.5, 1.0), "quadratic": (0.0, 0.5, 1.0), "cubic": (0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0)}


def states(n, n_bins, t_nodes, seed=3):
    """[(bin 1-based, s or None for empty, node drifts)]: n per bin."""
    rng = np.random.default_rng(seed)
    out = []
    shapes = [lambda t: 1.0 + 2.0 * t, lambda t: -3.0 + 2.0 * t ** 2, lambda t: -1.0 + 3.0 * t,
              lambda t: 2.0 - 3.5 * t ** 1.5, lambda t: -1.0 + 9.0 * t * (1.0 - t) + 0.5 * t]
    n_s = (n - 7) // 2
    s_list = [0.0, 1.0, 1e-9, 1.0 - 1e-9, 1e-4, 1.0 - 1e-4] + list(rng.uniform(0.0, 1.0, n_s)) + \
        [("q", float(q)) for q in rng.uniform(0.0, 1.0, n - 7 - n_s)] + [None]
    for k in range(1, n_bins + 1):
        for j, s in enumerate(s_list):
            f = shapes[j % len(shapes)]
            amp = 10.0 ** rng.uniform(-2, 4) * rng.choice([-1.0, 1.0])
            w = amp * np.array([f(x) for x in t_nodes]) * (1.0 + 0.05 * rng.normal(size=len(t_nodes)))
            out.append((k, s, w))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("exe"); ap.add_argument("out")
    ap.add_argument("--law", default="linear", choices=sorted(LAW_T))
    ap.add_argument("--n", type=int, default=400)
    a = ap.parse_args()
    from pycalima.gsd import drift as D
    from pycalima.gsd.grid import MassGrid

    d = os.path.join(os.path.abspath(a.out), a.law)
    os.makedirs(os.path.join(d, "SEDtables"), exist_ok=True)
    lay = C.Layout("HHeCO_gsd")
    nml = os.path.join(d, "kernel.nml")
    C.write_namelist(nml, lay, os.path.join(HERE, "..", "..", "passive_scalars", "advect", "advect.nml"),
                     levelmin=3, levelmax=3, tend=1.0, delta_tout=1.0, slope=1, riemann="hllc", crossings=0,
                     rtz_cooling=".false.", hydro_extra="", refine="", boundary="nboundary=0", rt_extra="",
                     calima_extra=f"gsd_kernel_test=.true.\ngsd_drift_law='{a.law}'\n")
    st = states(a.n, lay.ndust + lay.npah, LAW_T[a.law])
    # the bins' bounds come from the run's log, so the states are written after a first, empty run
    with open(os.path.join(d, "gsd_kernel_test.in"), "w") as o:
        o.write("0\n")
    env = dict(os.environ, GFORTRAN_UNBUFFERED_ALL="1")     # the run ends in clean_stop: keep its log
    subprocess.run([os.path.abspath(a.exe), "kernel.nml"], cwd=d, stdout=open(os.path.join(d, "run0.log"), "w"),
                   stderr=subprocess.STDOUT, timeout=600, env=env)
    bounds = {}
    for line in open(os.path.join(d, "run0.log"), errors="replace"):
        m = re.match(r"\s*CALIMA GSD bin\s+(\d+): slots M, N\s+\d+\s+\d+; M/Ntilde bounds\s+(\S+)\s+(\S+)", line)
        if m:
            bounds[int(m.group(1))] = (float(m.group(2)), float(m.group(3)))
    assert bounds, "no GSD bins in the log (an NGSD=1 build?)"
    rows = []
    for k, s, w in st:
        lo, hi = bounds[k]
        if s is None:
            nt, mm = 0.0, 0.0
        elif isinstance(s, tuple):
            nt = 1.0
            mm = nt * lo * (hi / lo) ** s[1]
        else:
            nt = 1.0
            mm = nt * lo * (1.0 + s * (hi / lo - 1.0))
        rows.append((k, nt, mm, w))
    with open(os.path.join(d, "gsd_kernel_test.in"), "w") as o:
        o.write(f"{len(rows)}\n")
        for k, nt, mm, w in rows:
            o.write(f"{k} {nt:.17e} {mm:.17e} " + " ".join(f"{x:.17e}" for x in w) + "\n")
    subprocess.run([os.path.abspath(a.exe), "kernel.nml"], cwd=d, stdout=open(os.path.join(d, "run.log"), "w"),
                   stderr=subprocess.STDOUT, timeout=600, env=env)
    got = [ln.split() for ln in open(os.path.join(d, "gsd_kernel_test.out"))]
    assert len(got) == len(rows), f"{len(got)} outputs for {len(rows)} states"

    worst = dict(lam=0.0, us=0.0, P=0.0, Q=0.0, wmax=0.0, umean=0.0)
    worst_table, worst_table_wide = 0.0, 0.0     # the tables against the solved closure, P and Q over their scale;
                                                 # bins with eta <= 1e3, and wider
    n_spike_bad = 0
    grids = {k: MassGrid(np.array([lo, hi]), 1.0) for k, (lo, hi) in bounds.items()}
    tabs = {k: D.beta_tables(g) for k, g in grids.items()}
    from pycalima.gsd.pl2m import int_pow

    for (k, nt, mm, w), g_out in zip(rows, got, strict=True):
        g = grids[k]
        lam, spike, us = D._profile(g, np.array([nt]), np.array([mm]), tabs[k])
        P, Q = D._flux_moments((lam, spike, us), g, w[None, :], a.law)
        Pe, Qe = D._flux_moments(D._profile(g, np.array([nt]), np.array([mm]), None), g, w[None, :], a.law)
        wmax = float(D.law_max_abs(g, w[None, :], a.law)[0])
        uR = g.etas[0] ** (1.0 / 3.0)
        um = float(np.clip(us[0], 1.0, uR)) if spike[0] else \
            float(int_pow(lam[0] + 4.0, 1.0, uR) / int_pow(lam[0] + 3.0, 1.0, uR))
        f = [float(x) for x in g_out[1:2]] + [float(x) for x in g_out[3:]]
        sp = g_out[2] == "T"
        n_spike_bad += int(sp != bool(spike[0]))
        rel = lambda x, y, floor: abs(x - y) / max(abs(y), floor)    # noqa: E731
        scale = max(np.abs(w).max(), 1e-300)
        worst["lam"] = max(worst["lam"], rel(f[0], lam[0], 1e-12))
        worst["us"] = max(worst["us"], rel(f[1], us[0], 1e-12))
        for j in range(4):
            fl = scale ** (1 + j // 2)
            worst["P"] = max(worst["P"], rel(f[2 + j], P[j][0], fl))
            worst["Q"] = max(worst["Q"], rel(f[6 + j], Q[j][0], fl))
            if nt > 0:
                e_tab = max(abs(P[j][0] - Pe[j][0]) / fl, abs(Q[j][0] - Qe[j][0]) / fl)
                if g.etas[0] <= 1e3:
                    worst_table = max(worst_table, e_tab)
                else:
                    worst_table_wide = max(worst_table_wide, e_tab)
        worst["wmax"] = max(worst["wmax"], rel(f[10], wmax, 1e-12 * scale))
        worst["umean"] = max(worst["umean"], rel(f[11], um, 1e-12))
    ok = n_spike_bad == 0 and all(v < 1e-10 for v in worst.values()) and worst_table < 1e-3
    lines = [f"GSD kernel parity ({a.law}, {len(rows)} states over {len(bounds)} bins): worst relative differences "
             + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()) + f"; spike flags differing: {n_spike_bad}; "
             f"tables against the solved closure: P, Q within {worst_table:.1e} of scale (eta <= 1e3; "
             f"{worst_table_wide:.1e} in wider bins)",
             f"{'PASS' if ok else 'FAIL'} gsd_kernel_{a.law}"]
    open(os.path.join(d, "result.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
