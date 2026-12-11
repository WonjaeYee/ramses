"""tests/dust_gsd/drift: the GSD bins' per-moment TVA drift in RAMSES against its pyCALIMA mirror (gsd.drift).

RAMSES (an NGSD=1 build of the passive-scalar suite's HHeCO_gsd set: 2 PAH and 4 grain bins) runs the TVA with the
size-dependent test drift w(a) = w0 (a / a0 - offset) (use_w_drift_test, gsd_w_test_a0, gsd_w_test_offset) through
a periodic box of static gas, with an output every coarse step. The mirror takes the first output as its initial
state and steps each bin on its own with RAMSES's time steps (the outputs' times), the bin's bounds and the law's
radii as RAMSES prints them:
- uniform grid (128 cells): pycalima.gsd.drift.tva_step;
- AMR (128 coarse cells, a static patch at twice the resolution around x = 0.5): the two-level step of RAMSES's
  amr_step, as CALIMA_GSD_dev studies/drift_20261127/scripts/d1_amr.py: the fine level's two steps first, its ghost
  cells the children of the coarse neighbours at the start of the coarse step, then the coarse step with the fine
  fluxes through the coarse-fine faces (refluxing), then the covered coarse cells the mean of their children. The
  ghosts are injected (interpol_type=0), so the mirror is exact; the 'amr_mc' runs (interpol_type=2, RAMSES's
  parent-s prolongation with MC slopes) are checked for their invariants only.

Velocity laws (as D1): A, w = w0 a / 1 um, every grain moves right, the 1 um grains at w0 and the PAHs barely;
B, w = w0 (a / 1 um - 0.1), the grains below 0.1 um move left, so the two grain bins that span 0.1 um hold grains
moving both ways; and the physical drift (uniform grid only): Epstein drag in a pressure profile p = rho (1 + 0.5
sin 2 pi x), in the barycentric frame, 'phys' with rho = 250 (the 1 um grains at ~0.4 c_s) and 'physcap' with rho = 25
(their drift capped at tva_wmax_cs c_s). For these the mirror computes each cell's node drifts every step as RAMSES
does (t_s = sqrt(pi gamma / 8) rho_s a / (rho_g c_s) at the law radii, <t_s> from each bin's mass-weighted mean
radius, the centred pressure gradient, the cap, and a capped cell's law scaled to the cap where it exceeds it between
the nodes), from RAMSES's pressure at the start of the step (the static gas
only changes through the drift's enthalpy flux) and the mirror's own dust. Each with the three in-bin drift laws
(gsd_drift_law). The in-bin states vary across the box,
from near a bin's lower edge to near its upper edge (in log mass), in a smooth profile and in steps.

PASS (tolerances set before the run):
- mirror: every bin's N and M within 1e-10 of the mirror's, relative to the bin's largest value, at every checked
  output (not for amr_mc). 1e-10 since the user's flog/fexp (2026-12-10; calima/dust_gsd_closure.f90): fexp is up to
  656 ulp (1.5e-13) off exp per call, a bias that the drift adds up step by step, about 1.9e-11 over the 128 steps of
  uniform_A_cubic_smooth_slope2 (the worst case; 1.1e-12 with the double-double pow before) and at most
  182 x 1.5e-13 = 2.7e-11 over the longest runs; 1e-10 keeps a 5x margin over the worst measured and 3.7x over that
  bound. It was 1e-11;
- realisable: no bin clipped by RAMSES ('GSD check'), and every cell's M/Ntilde inside the bin's bounds (1e-12);
- conserved: each bin's box N and M (leaf cells) constant to 1e-12.

    python run_drift.py EXEDIR LABEL OUTDIR [--quick] [--match SUBSTR] [--keep]

EXEDIR/<LABEL>_HHeCO_gsd_1d is the executable (tests/passive_scalars/build.sh; LABEL base, the hydro solver: the TVA
does not run with MHD yet, a separate branch). Needs pyCALIMA
(PYTHONPATH=<pyCALIMA-gsd>/src) and $RTZ_DATA, as the suite. Without --keep only the checked outputs are kept.
"""
import argparse
import itertools
import json
import os
import re
import shutil
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "passive_scalars", "common"))
sys.path.insert(0, os.path.join(HERE, "..", "..", "visu"))
import ps_cases as C  # noqa: E402

TOL_MIRROR, TOL_REAL, TOL_CONS = 1e-10, 1e-12, 1e-12
VLAWS = {"A": (1e-4, 0.0), "B": (1e-4, 0.1)}        # (a0 [cm], offset)
PHYS = {"phys": 250.0, "physcap": 25.0}              # rho of the physical-drift runs
UNIT_L, UNIT_D, GAMMA, WMAX_CS = 3.0857e18, 1.66e-24, 1.4, 1.0     # drift.nml's units, gamma; tva_wmax_cs's default
S_PAH, S_DUST = 2.0, 2.2                             # the suite's bins' material densities (ps_cases.calima_block)
PI_RAMSES = 6.2831853 / 2.0                          # amr/constants.f90's pi (twopi = 6.2831853d0: 1.1e-9 off), in
                                                     # epstein_coef; with numpy's pi the runs part by 5e-12 a step
W0 = 1.0                                             # code units: the box crossed in 1 code time at w0
LEVEL = 7
Q_PARCELS = (0.12, 0.88, 0.5)                        # the parcels' in-bin states: ln(m_bar/m_lo) / ln(eta)
CHECK_EVERY = 16


def cases(quick=False):
    out = []
    for grid, vlaw, law, prof, slope in itertools.product(["uniform", "amr", "amr_mc"], list(VLAWS) + list(PHYS),
                                                           ["linear", "quadratic", "cubic"], ["smooth", "step"],
                                                           [1, 2]):
        if slope == 2 and law != "cubic":
            continue
        if grid != "uniform" and prof == "smooth":
            continue
        if grid == "amr_mc" and law != "cubic":
            continue
        if vlaw in PHYS and grid != "uniform":
            continue
        if quick and not (vlaw == "B" and law in ("linear", "cubic") and prof == "step" and slope == 1):
            continue
        out.append(dict(grid=grid, vlaw=vlaw, law=law, prof=prof, slope=slope))
    for c in out:
        c["id"] = f"{c['grid']}_{c['vlaw']}_{c['law']}_{c['prof']}_slope{c['slope']}"
    return out


def run_exe(exe, d, nml, timeout=900):
    env = dict(os.environ, GFORTRAN_UNBUFFERED_ALL="1")
    with open(os.path.join(d, "run.log"), "w") as lg:
        r = subprocess.run([os.path.abspath(exe), os.path.basename(nml)], cwd=d, stdout=lg, stderr=subprocess.STDOUT,
                           timeout=timeout, env=env)
    return r.returncode


def bins_from_log(path):
    """{bin (1-based): (r_lo, r_hi)} and {bin: law radii [cm]} from a run's log (calima/dust_gsd*.f90, dust_init)."""
    bounds, radii = {}, {}
    for line in open(path, errors="replace"):
        m = re.match(r"\s*CALIMA GSD bin\s+(\d+): slots M, N\s+\d+\s+\d+; M/Ntilde bounds\s+(\S+)\s+(\S+)", line)
        if m:
            bounds[int(m.group(1))] = (float(m.group(2)), float(m.group(3)))
        m = re.match(r"\s*CALIMA GSD bin\s+(\d+): drift law radii \[cm\](.*)", line)
        if m:
            radii[int(m.group(1))] = np.array([float(v) for v in m.group(2).split()])
    return bounds, radii


def initial_table(lay, bounds, prof, ncell, rho0=None):
    """rho, u, p, natural fractions of the box: the suite's three solar parcels (ps_cases), each bin's number set
    from the parcel's in-bin state (Q_PARCELS), mixed as ps_cases.profile's smooth (m = 2) or step3 profiles."""
    x = (np.arange(ncell) + 0.5) / ncell
    dx = 1.0 / ncell
    parcels = []
    for c, q in zip(C.CONCENTRATIONS["solar"], Q_PARCELS):
        f = C.composition(lay, **c)
        for j, (k, kn) in enumerate(lay.gsd_pairs):
            lo, hi = bounds[j + 1]
            f[kn] = f[k] / (lo * (hi / lo) ** q)
        parcels.append(f)
    if prof == "smooth":
        wb = 0.4 * (0.5 + 0.5 * np.sin(2 * np.pi * 2 * x))
        wc = 0.4 * (0.5 + 0.5 * np.cos(2 * np.pi * 2 * x + 1.0))
    else:
        wb = ((x > 0.25) & (x < 0.25 + 2 * dx)).astype(float)
        wc = ((x >= 0.25 + 2 * dx) & (x < 0.75)).astype(float)
    f = C.mix(lay, parcels, [1 - wb - wc, wb, wc])
    if rho0 is not None:
        return x, np.full(ncell, rho0), np.zeros(ncell), rho0 * (1.0 + 0.5 * np.sin(2 * np.pi * x)), f
    return x, np.ones(ncell), np.zeros(ncell), np.full(ncell, 1e-4), f


def write_namelist(path, lay, case, tend):
    if case["grid"] == "uniform":
        lmax, refine = LEVEL, ""
    else:
        lmax = LEVEL + 1
        refine = ("m_refine=1d0\nmass_sph=1d30\nx_refine=0.5\nr_refine=0.2\na_refine=1d0\nexp_refine=2d0\n"
                  "interpol_var=0\ninterpol_type=" + ("0" if case["grid"] == "amr" else "2"))
    if case["vlaw"] in PHYS:
        extra = f"dust_tva=.true.\ngsd_drift_law='{case['law']}'\n"
    else:
        a0, off = VLAWS[case["vlaw"]]
        extra = (f"dust_tva=.true.\nuse_w_drift_test=.true.\nw_drift_test={W0},0.0,0.0\ngsd_w_test_a0={a0}\n"
                 f"gsd_w_test_offset={off}\ngsd_drift_law='{case['law']}'\n")
    C.write_namelist(path, lay, os.path.join(HERE, "drift.nml"), levelmin=LEVEL, levelmax=lmax, tend=tend,
                     slope=case["slope"], refine=refine, calima_extra=extra)


def outputs(d):
    return sorted(int(o.split("_")[-1]) for o in os.listdir(d) if re.fullmatch(r"output_\d{5}", o))


def out_time(d, n):
    for line in open(os.path.join(d, f"output_{n:05d}", f"info_{n:05d}.txt")):
        if line.startswith("time"):
            return float(line.split("=")[1])
    raise RuntimeError(f"no time in output {n}")


def load(d, n, lay, gas=False):
    """Leaf cells sorted by x: x, dx, and N, M [cell, bin]; with gas, also rho and p."""
    import contextlib
    import io

    import visu_ramses as V
    cwd = os.getcwd()
    os.chdir(d)
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            dd = V.load_snapshot(n)["data"]
    finally:
        os.chdir(cwd)
    o = np.argsort(dd["x"])
    rho = dd["density"][o]
    M = np.stack([rho * dd[lay.rnames[k]][o] for k, _ in lay.gsd_pairs], axis=1)
    N = np.stack([rho * dd[lay.rnames[kn]][o] for _, kn in lay.gsd_pairs], axis=1)
    if gas:
        return dd["x"][o], dd["dx"][o], N, M, rho, dd["pressure"][o]
    return dd["x"][o], dd["dx"][o], N, M


class Mirror:
    """The mirror of one run, bin by bin (module doc)."""

    def __init__(self, case, bounds, radii, x, dx, N, M):
        from pycalima.gsd import drift as D
        from pycalima.gsd.grid import MassGrid
        self.D, self.case = D, case
        self.grids = [MassGrid(np.array(bounds[j + 1]), 1.0) for j in range(N.shape[1])]
        self.tabs = [D.beta_tables(g) for g in self.grids]
        self.radii = [radii[j + 1] for j in range(N.shape[1])]
        if case["vlaw"] in VLAWS:
            a0, off = VLAWS[case["vlaw"]]
            self.w = [W0 * (radii[j + 1] / a0 - off) for j in range(N.shape[1])]
        self.dx_c = 1.0 / 2 ** LEVEL
        if case["grid"] == "uniform":
            self.N, self.M = N.copy(), M.copy()
            self.fine = None
        else:
            fine = np.isclose(dx, self.dx_c / 2)
            idx = np.where(fine)[0]
            assert len(idx) > 0 and np.all(np.diff(idx) == 1), "the patch is not one block of fine cells"
            self.i0 = int(round((x[idx[0]] - dx[idx[0]] / 2) / self.dx_c))
            self.i1 = int(round((x[idx[-1]] + dx[idx[-1]] / 2) / self.dx_c))
            nc = 2 ** LEVEL
            self.Nc, self.Mc = np.zeros((nc, N.shape[1])), np.zeros((nc, N.shape[1]))
            cc = np.where(~fine)[0]
            ic = np.round((x[cc] - self.dx_c / 2) / self.dx_c).astype(int)
            self.Nc[ic], self.Mc[ic] = N[cc], M[cc]
            self.Nf, self.Mf = N[idx].copy(), M[idx].copy()
            self.Nc[self.i0:self.i1] = 0.5 * (self.Nf[0::2] + self.Nf[1::2])
            self.Mc[self.i0:self.i1] = 0.5 * (self.Mf[0::2] + self.Mf[1::2])
            self.fine = idx
        self.clips = 0

    def phys_nodes(self, rho, p, npah):
        """The Epstein drift at every bin's law radii [cell, K] per bin, as calculate_gsd_drag_fluxes, from the gas
        (rho = the mixture density, p) and the mirror's dust (uniform grid)."""
        from pycalima.gsd.pl2m import int_pow
        coef = np.sqrt(PI_RAMSES * GAMMA / 8.0)
        eps = self.M / rho[:, None]
        eps_tot = np.clip(eps.sum(1), 0.0, 1.0 - 1e-10)
        rho_g = rho * (1.0 - eps_tot)
        c_s = np.sqrt(GAMMA * p / rho_g)
        D = (np.roll(p, -1) - np.roll(p, 1)) / (2.0 * self.dx_c) / rho
        ts_mean = np.zeros_like(eps)
        ts_nodes = []
        for j, g in enumerate(self.grids):
            s_code = (S_PAH if j < npah else S_DUST) / UNIT_D
            lam, spk, us = self.D._profile(g, self.N[:, j:j + 1], self.M[:, j:j + 1], self.tabs[j])
            uR = g.etas[0] ** (1.0 / 3.0)
            um = np.where(spk[:, 0], np.clip(us[:, 0], 1.0, uR),
                          int_pow(lam[:, 0] + 4.0, 1.0, uR) / int_pow(lam[:, 0] + 3.0, 1.0, uR))
            a_min = self.radii[j][0] / UNIT_L
            ts_mean[:, j] = coef * s_code * a_min * um / (rho_g * c_s)
            ts_nodes.append(coef * s_code * (self.radii[j] / UNIT_L)[None, :] / (rho_g * c_s)[:, None])
        avg = (eps * ts_mean).sum(1)
        cap = WMAX_CS * c_s
        out = []
        for j, t in enumerate(ts_nodes):
            w = np.clip((t - avg[:, None]) * D[:, None], -cap[:, None], cap[:, None])
            # a capped cell's law is scaled to the cap where it exceeds it between the nodes
            capped = np.abs(w).max(axis=1) >= cap
            if capped.any():
                wl = self.D.law_max_abs(self.grids[j], w[:, None, :], self.case["law"])[:, 0]
                scale = np.where(capped & (wl > cap), cap / np.where(wl > 0, wl, 1.0), 1.0)
                w = w * scale[:, None]
            out.append(w)
        return out

    def step(self, dt, w=None):
        c = dt / self.dx_c
        if self.case["grid"] == "uniform":
            for j, g in enumerate(self.grids):
                wj = self.w[j] if w is None else w[j][:, None, :]
                n, m, k = self.D.tva_step(g, self.N[:, j:j + 1], self.M[:, j:j + 1], wj, c,
                                          self.case["slope"], True, self.tabs[j], self.case["law"])
                self.N[:, j:j + 1], self.M[:, j:j + 1] = n, m
                self.clips += k
            return
        i0, i1, D = self.i0, self.i1, self.D
        for j, g in enumerate(self.grids):
            Nc, Mc = self.Nc[:, j:j + 1], self.Mc[:, j:j + 1]
            Nf, Mf = self.Nf[:, j:j + 1], self.Mf[:, j:j + 1]
            kf = Nf.shape[0]
            gl = (np.repeat(Nc[i0 - 1:i0], 2, axis=0), np.repeat(Mc[i0 - 1:i0], 2, axis=0))     # injected ghosts
            gr = (np.repeat(Nc[i1:i1 + 1], 2, axis=0), np.repeat(Mc[i1:i1 + 1], 2, axis=0))
            f_in, f_out = np.zeros((2, 1)), np.zeros((2, 1))
            for _ in range(2):                                     # the fine level: two steps of dt/2, the same c
                Np, Mp = np.concatenate([gl[0], Nf, gr[0]]), np.concatenate([gl[1], Mf, gr[1]])
                FN, FM = D.tva_fluxes(g, Np, Mp, self.w[j], c, self.case["slope"], False, self.tabs[j],
                                      self.case["law"])
                f_in += np.array([FN[2], FM[2]])
                f_out += np.array([FN[kf + 2], FM[kf + 2]])
                FN, FM = FN[2:kf + 3], FM[2:kf + 3]
                Nf, Mf = Nf + (FN[:-1] - FN[1:]), Mf + (FM[:-1] - FM[1:])
                lo, hi = Nf * g.m_edges[0], Nf * g.m_edges[1]
                self.clips += int(((Mf > 0) & ((Mf < lo * (1 - 1e-12)) | (Mf > hi * (1 + 1e-12)))).sum())
            FN, FM = D.tva_fluxes(g, Nc, Mc, self.w[j], c, self.case["slope"], True, self.tabs[j], self.case["law"])
            FN[i0], FM[i0] = 0.5 * f_in[0], 0.5 * f_in[1]          # refluxing: the fine fluxes, coarse density units
            FN[i1], FM[i1] = 0.5 * f_out[0], 0.5 * f_out[1]
            Nc, Mc, k = D._update(g, Nc, Mc, FN, FM, True)
            self.clips += k
            Nc[i0:i1], Mc[i0:i1] = 0.5 * (Nf[0::2] + Nf[1::2]), 0.5 * (Mf[0::2] + Mf[1::2])     # restriction
            self.Nc[:, j:j + 1], self.Mc[:, j:j + 1], self.Nf[:, j:j + 1], self.Mf[:, j:j + 1] = Nc, Mc, Nf, Mf

    def leaves(self):
        """N, M on RAMSES's leaf cells (sorted by x)."""
        if self.fine is None:
            return self.N, self.M
        keep = np.ones(2 ** LEVEL, bool)
        keep[self.i0:self.i1] = False
        N = np.concatenate([self.Nc[:self.i0], self.Nf, self.Nc[self.i1:]])
        M = np.concatenate([self.Mc[:self.i0], self.Mf, self.Mc[self.i1:]])
        return N, M


def check_case(case, exe, out, bounds, keep=False):
    lay = C.Layout("HHeCO_gsd")
    d = os.path.join(out, case["id"])
    if os.path.isdir(d):
        shutil.rmtree(d)
    os.makedirs(os.path.join(d, "SEDtables"))
    phys = case["vlaw"] in PHYS
    x, rho, u, p, f = initial_table(lay, bounds, case["prof"], 2 ** LEVEL, PHYS.get(case["vlaw"]))
    C.write_ic_table(os.path.join(d, "ic_table.dat"), lay, x, rho, u, p, f)
    tend = 0.5
    nml = os.path.join(d, "drift.nml")
    write_namelist(nml, lay, case, tend)
    rc = run_exe(exe, d, nml)
    res = dict(case=case, rc=rc)
    outs = outputs(d)
    if rc != 0 or len(outs) < 2:
        res["verdict"] = "FAIL (run)"
        return res
    b_run, radii = bins_from_log(os.path.join(d, "run.log"))
    clips_ramses = 0
    for line in open(os.path.join(d, "run.log"), errors="replace"):
        m = re.match(r"\s*GSD check: bins clipped to their bounds\s+(\d+)", line)
        if m:
            clips_ramses += int(m.group(1))
    times = [out_time(d, n) for n in outs]
    checked = sorted(set(outs[::CHECK_EVERY]) | {outs[-1]})
    x, dxs, N0, M0, rho_g, p_g = load(d, outs[0], lay, gas=True)
    mir = Mirror(case, b_run, radii, x, dxs, N0, M0)
    tot0 = np.concatenate([(N0 * dxs[:, None]).sum(0), (M0 * dxs[:, None]).sum(0)])
    worst = dict(mirror_N=0.0, mirror_M=0.0, real=0.0, cons=0.0)
    hist = []
    lo = np.array([b_run[j + 1][0] for j in range(N0.shape[1])])
    hi = np.array([b_run[j + 1][1] for j in range(N0.shape[1])])
    for i, n in enumerate(outs):
        if i > 0:
            dt = times[i] - times[i - 1]
            if dt > 0:
                mir.step(dt, mir.phys_nodes(rho_g, p_g, lay.npah) if phys else None)
        if phys and i > 0:
            _, _, _, _, rho_g, p_g = load(d, n, lay, gas=True)       # the gas at the start of the next step
        if n not in checked:
            continue
        x, dxs, N, M = load(d, n, lay)
        Nm, Mm = mir.leaves()
        eN = np.max(np.abs(N - Nm), axis=0) / np.maximum(np.max(np.abs(Nm), axis=0), 1e-300)
        eM = np.max(np.abs(M - Mm), axis=0) / np.maximum(np.max(np.abs(Mm), axis=0), 1e-300)
        ok = M > 0
        r = np.where(ok, M / np.where(N > 0, N, 1e-300), 1.0)
        real = np.max(np.where(ok, np.maximum(np.maximum(lo / r - 1.0, r / hi - 1.0), 0.0), 0.0))
        tot = np.concatenate([(N * dxs[:, None]).sum(0), (M * dxs[:, None]).sum(0)])
        cons = float(np.max(np.abs(tot / tot0 - 1.0)))
        worst["mirror_N"] = max(worst["mirror_N"], float(eN.max()))
        worst["mirror_M"] = max(worst["mirror_M"], float(eM.max()))
        worst["real"] = max(worst["real"], float(real))
        worst["cons"] = max(worst["cons"], cons)
        hist.append(dict(out=n, t=times[i], eN=eN.tolist(), eM=eM.tolist(), real=float(real), cons=cons))
    np.savez(os.path.join(d, "final.npz"), x=x, dx=dxs, N=N, M=M, Nm=Nm, Mm=Mm, N0=N0, M0=M0, lo=lo, hi=hi,
             times=np.array(times))
    if not keep:
        for n in outs:
            if n not in (outs[0], outs[-1]):
                shutil.rmtree(os.path.join(d, f"output_{n:05d}"))
    exact = case["grid"] != "amr_mc"
    passed = dict(mirror=(not exact) or max(worst["mirror_N"], worst["mirror_M"]) <= TOL_MIRROR,
                  realisable=clips_ramses == 0 and worst["real"] <= TOL_REAL, conserved=worst["cons"] <= TOL_CONS)
    res.update(steps=len(outs) - 1, clips_ramses=clips_ramses, clips_mirror=mir.clips, worst=worst, hist=hist,
               passed=passed, verdict="PASS" if all(passed.values()) else "FAIL")
    return res


def bounds_prerun(exe, out):
    """The bins' bounds, from a run that stops at start-up (gsd_kernel_test with no states)."""
    lay = C.Layout("HHeCO_gsd")
    d = os.path.join(out, "_bounds")
    os.makedirs(os.path.join(d, "SEDtables"), exist_ok=True)
    nml = os.path.join(d, "kernel.nml")
    C.write_namelist(nml, lay, os.path.join(HERE, "..", "..", "passive_scalars", "advect", "advect.nml"),
                     levelmin=3, levelmax=3, tend=1.0, delta_tout=1.0, slope=1, riemann="hllc", crossings=0,
                     rtz_cooling=".false.", hydro_extra="", refine="", boundary="nboundary=0", rt_extra="",
                     calima_extra="gsd_kernel_test=.true.\n")
    with open(os.path.join(d, "gsd_kernel_test.in"), "w") as o:
        o.write("0\n")
    run_exe(exe, d, nml, timeout=600)
    b, _ = bins_from_log(os.path.join(d, "run.log"))
    assert b, "no GSD bins in the log (an NGSD=1 build?)"
    return b


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("exes"); ap.add_argument("label"); ap.add_argument("out")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--match", default="")
    ap.add_argument("--keep", action="store_true")
    a = ap.parse_args()
    exe = os.path.join(a.exes, f"{a.label}_HHeCO_gsd_1d")
    out = os.path.abspath(a.out)
    os.makedirs(out, exist_ok=True)
    bounds = bounds_prerun(exe, out)
    results = []
    for case in cases(a.quick):
        if a.match not in case["id"]:
            continue
        r = check_case(case, exe, out, bounds, a.keep)
        results.append(r)
        w = r.get("worst", {})
        print(f"{r['verdict']:4s} {case['id']}: steps {r.get('steps')}, mirror N {w.get('mirror_N', np.nan):.1e} "
              f"M {w.get('mirror_M', np.nan):.1e}, real {w.get('real', np.nan):.1e}, cons {w.get('cons', np.nan):.1e}, "
              f"clips RAMSES {r.get('clips_ramses')} mirror {r.get('clips_mirror')}", flush=True)
    json.dump(results, open(os.path.join(out, f"results_{a.label}.json"), "w"), indent=1)
    npass = sum(r["verdict"] == "PASS" for r in results)
    print(f"gsd drift ({a.label}): {npass} PASS, {len(results) - npass} FAIL")


if __name__ == "__main__":
    main()
