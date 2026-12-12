#!/usr/bin/env python3
"""
Cold-clump advection & Sod shock-tube benchmark for RAMSES hydro.

Compares standard MUSCL + HLLC against THINC-BVD reconstruction and the
Low-Mach HLLC (LHLLC) Riemann solver in both 2D and 3D, across subsonic
(M_hot = 0.1) and supersonic (M_hot = 2.0) advection regimes.

Each RAMSES output directory is deleted immediately after reading so disk
usage stays minimal (<10 MB).
"""

import argparse
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# Use repo's visu_ramses loader
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, os.path.join(REPO_ROOT, "tests", "visu"))
import visu_ramses  # noqa: E402


GAMMA = 5.0 / 3.0
CS_HOT = math.sqrt(GAMMA)  # rho_hot = 1, P = 1
RHO_HOT = 1.0
RHO_COLD = 100.0
P0 = 1.0


CONFIGS = [
    ("MUSCL(minmod)+HLLC", dict(riemann="hllc",  thinc_bvd=False, thinc_only_contact=False, thinc_beta=1.2, slope_type=1)),
    ("MUSCL+HLLC",         dict(riemann="hllc",  thinc_bvd=False, thinc_only_contact=False, thinc_beta=1.2, slope_type=2)),
    ("MUSCL+LHLLC",        dict(riemann="lhllc", thinc_bvd=False, thinc_only_contact=False, thinc_beta=1.2, slope_type=2)),
    ("THINC-BVD+HLLC",     dict(riemann="hllc",  thinc_bvd=True,  thinc_only_contact=False, thinc_beta=1.2, slope_type=2)),
    ("THINC-BVD+LHLLC",    dict(riemann="lhllc", thinc_bvd=True,  thinc_only_contact=False, thinc_beta=1.2, slope_type=2)),
    ("THINC-cont+LHLLC",   dict(riemann="lhllc", thinc_bvd=True,  thinc_only_contact=True,  thinc_beta=1.2, slope_type=2)),
]

MINMOD_CONFIGS = [
    ("MUSCL(minmod)+HLLC", dict(riemann="hllc",  thinc_bvd=False, thinc_only_contact=False, thinc_beta=1.2, slope_type=1)),
    ("THINC(minmod)+LHLLC",dict(riemann="lhllc", thinc_bvd=True,  thinc_only_contact=True,  thinc_beta=1.2, slope_type=1)),
]

V2_CONFIGS = [
    ("MUSCL(MC)+HLLC",       dict(riemann="hllc",  thinc_bvd=False, thinc_only_contact=False, thinc_beta=1.2, thinc_beta2=0.0, thinc_time_trace=False, char_limit=False, slope_type=2)),
    ("THINC-1st(1.2)",       dict(riemann="lhllc", thinc_bvd=True,  thinc_only_contact=True,  thinc_beta=1.2, thinc_beta2=0.0, thinc_time_trace=False, char_limit=False, slope_type=2)),
    ("THINC-2st(1.1/1.6)",   dict(riemann="lhllc", thinc_bvd=True,  thinc_only_contact=True,  thinc_beta=1.1, thinc_beta2=1.6, thinc_time_trace=False, char_limit=False, slope_type=2)),
    ("THINC-2st+TT",         dict(riemann="lhllc", thinc_bvd=True,  thinc_only_contact=True,  thinc_beta=1.1, thinc_beta2=1.6, thinc_time_trace=True,  char_limit=False, slope_type=2)),
    ("THINC-2st+TT+CharLim", dict(riemann="lhllc", thinc_bvd=True,  thinc_only_contact=True,  thinc_beta=1.1, thinc_beta2=1.6, thinc_time_trace=True,  char_limit=True,  slope_type=2)),
]


def fbool(val):
    return ".true." if val else ".false."


def make_clump_nml(ndim, mach_hot, cfg, level=6):
    """Build a compact periodic cold-clump advection namelist.

    Advection vector is oblique (2, 1) in 2D and (2, 1, 1) in 3D, returning
    the clump to its exact starting center (0.5, 0.5[, 0.5]) after traveling
    sqrt(5) box lengths (2D) or sqrt(6) box lengths (3D).
    """
    v_mag = mach_hot * CS_HOT
    if ndim == 2:
        norm = math.sqrt(5.0)
        ux, uy, uz = 2.0 * v_mag / norm, 1.0 * v_mag / norm, 0.0
        # For subsonic 2D, 1 crossing along (1,1)/sqrt(2) keeps runtime ~3-5s
        if mach_hot < 0.5:
            norm = math.sqrt(2.0)
            ux, uy = v_mag / norm, v_mag / norm
            tend = norm / v_mag
        else:
            tend = norm / v_mag
        radius = 0.15
        ngridmax = 4000
        cfl = 0.5
        geom = (
            f"x_center=0.5,0.5\n"
            f"y_center=0.5,0.5\n"
            f"length_x=1.0,{2.0*radius:.4f}\n"
            f"length_y=1.0,{2.0*radius:.4f}\n"
            f"u_region={ux:.10e},{ux:.10e}\n"
            f"v_region={uy:.10e},{uy:.10e}\n"
        )
    else:
        if mach_hot < 0.5:
            norm = math.sqrt(3.0)
            ux = uy = uz = v_mag / norm
            tend = norm / v_mag
        else:
            norm = math.sqrt(6.0)
            ux, uy, uz = 2.0 * v_mag / norm, 1.0 * v_mag / norm, 1.0 * v_mag / norm
            tend = norm / v_mag
        radius = 0.18
        ngridmax = 12000
        cfl = 0.4
        geom = (
            f"x_center=0.5,0.5\n"
            f"y_center=0.5,0.5\n"
            f"z_center=0.5,0.5\n"
            f"length_x=1.0,{2.0*radius:.4f}\n"
            f"length_y=1.0,{2.0*radius:.4f}\n"
            f"length_z=1.0,{2.0*radius:.4f}\n"
            f"u_region={ux:.10e},{ux:.10e}\n"
            f"v_region={uy:.10e},{uy:.10e}\n"
            f"w_region={uz:.10e},{uz:.10e}\n"
        )

    return f"""&RUN_PARAMS
hydro=.true.
nremap=0
nsubcycle=10*1
/

&AMR_PARAMS
levelmin={level}
levelmax={level}
ngridmax={ngridmax}
boxlen=1.0
/

&INIT_PARAMS
nregion=2
region_type(1)='square'
region_type(2)='square'
exp_region=10.0,2.0
{geom}d_region={RHO_HOT:.1f},{RHO_COLD:.1f}
p_region={P0:.1f},{P0:.1f}
var_region(1,1)=0.0
var_region(2,1)=1.0
/

&OUTPUT_PARAMS
noutput=2
tout=0.0,{tend:.10e}
/

&HYDRO_PARAMS
gamma={GAMMA:.12f}
courant_factor={cfl}
slope_type={cfg.get("slope_type", 2)}
scheme='muscl'
riemann='{cfg["riemann"]}'
pressure_fix=.true.
thinc_bvd={fbool(cfg["thinc_bvd"])}
thinc_beta={cfg["thinc_beta"]:.4f}
thinc_beta2={cfg.get("thinc_beta2", 0.0):.4f}
thinc_only_contact={fbool(cfg["thinc_only_contact"])}
thinc_time_trace={fbool(cfg.get("thinc_time_trace", False))}
char_limit={fbool(cfg.get("char_limit", False))}
/
"""


def make_cloudwind2d_nml(cfg):
    """2D subsonic cloud-wind shear test (64^2, M_hot=0.2, chi=10) exercising LHLLC & char_limit."""
    u_wind = 0.2 * CS_HOT
    return f"""&RUN_PARAMS
hydro=.true.
nremap=0
nsubcycle=10*1
/

&AMR_PARAMS
levelmin=6
levelmax=6
ngridmax=4000
boxlen=1.0
/

&INIT_PARAMS
nregion=2
region_type(1)='square'
region_type(2)='square'
exp_region=10.0,2.0
x_center=0.5,0.35
y_center=0.5,0.5
length_x=1.0,0.30
length_y=1.0,0.30
d_region=1.0,10.0
p_region=1.0,1.0
u_region={u_wind:.10e},0.0
v_region=0.0,0.0
var_region(1,1)=0.0
var_region(2,1)=1.0
/

&OUTPUT_PARAMS
noutput=2
tout=0.0,2.0
/

&HYDRO_PARAMS
gamma={GAMMA:.12f}
courant_factor=0.5
slope_type={cfg.get("slope_type", 2)}
scheme='muscl'
riemann='{cfg["riemann"]}'
pressure_fix=.true.
thinc_bvd={fbool(cfg["thinc_bvd"])}
thinc_beta={cfg["thinc_beta"]:.4f}
thinc_beta2={cfg.get("thinc_beta2", 0.0):.4f}
thinc_only_contact={fbool(cfg["thinc_only_contact"])}
thinc_time_trace={fbool(cfg.get("thinc_time_trace", False))}
char_limit={fbool(cfg.get("char_limit", False))}
/
"""


def make_sod2d_nml(cfg):
    """Compact 2D x-aligned Sod shock tube sanity check (128 x 128)."""
    return f"""&RUN_PARAMS
hydro=.true.
nremap=0
nsubcycle=10*1
/

&AMR_PARAMS
levelmin=7
levelmax=7
ngridmax=12000
boxlen=1.0
/

&INIT_PARAMS
nregion=2
region_type(1)='square'
region_type(2)='square'
exp_region=10.0,10.0
x_center=0.25,0.75
y_center=0.5,0.5
length_x=0.5,0.5
length_y=1.0,1.0
d_region=1.0,0.125
p_region=1.0,0.1
u_region=0.0,0.0
v_region=0.0,0.0
/

&BOUNDARY_PARAMS
nboundary=2
ibound_min=-1,+1
ibound_max=-1,+1
jbound_min=0,0
jbound_max=0,0
bound_type=2,2
/

&OUTPUT_PARAMS
noutput=2
tout=0.0,0.2
/

&HYDRO_PARAMS
gamma=1.4
courant_factor=0.5
slope_type={cfg.get("slope_type", 2)}
scheme='muscl'
riemann='{cfg["riemann"]}'
pressure_fix=.false.
thinc_bvd={fbool(cfg["thinc_bvd"])}
thinc_beta={cfg["thinc_beta"]:.4f}
thinc_beta2={cfg.get("thinc_beta2", 0.0):.4f}
thinc_only_contact={fbool(cfg["thinc_only_contact"])}
thinc_time_trace={fbool(cfg.get("thinc_time_trace", False))}
char_limit={fbool(cfg.get("char_limit", False))}
/
"""


def grid_from_snapshot(d, ndim, level):
    """Map uniform-level RAMSES leaf cells onto a regular (N,N[,N]) array."""
    n = 2 ** level
    ix = np.clip(np.floor(d["x"] * n).astype(int), 0, n - 1)
    iy = np.clip(np.floor(d["y"] * n).astype(int), 0, n - 1)
    if ndim == 2:
        shape = (n, n)
        idx = (iy, ix)
    else:
        iz = np.clip(np.floor(d["z"] * n).astype(int), 0, n - 1)
        shape = (n, n, n)
        idx = (iz, iy, ix)

    out = {}
    for key in ("density", "pressure", "velocity_x", "velocity_y"):
        if key in d:
            arr = np.empty(shape, dtype=np.float64)
            arr[idx] = d[key]
            out[key] = arr
    if ndim == 3 and "velocity_z" in d:
        arr = np.empty(shape, dtype=np.float64)
        arr[idx] = d["velocity_z"]
        out["velocity_z"] = arr
    # Pick the first passive scalar key present
    for key in sorted(d.keys()):
        if key.startswith("scalar_"):
            arr = np.empty(shape, dtype=np.float64)
            arr[idx] = d[key]
            out["scalar"] = arr
            break
    return out


def compute_metrics(g0, g1, ndim):
    rho0, p0, z0 = g0["density"], g0["pressure"], g0["scalar"]
    rho1, p1, z1 = g1["density"], g1["pressure"], g1["scalar"]

    t0 = p0 / rho0  # T_cold = 0.01, T_hot = 1.0
    t1 = p1 / rho1
    t_cold = P0 / RHO_COLD
    t_hot = P0 / RHO_HOT

    # Mass fractions
    m_tot0 = float(np.sum(rho0))
    m_tot1 = float(np.sum(rho1))
    m_cold0 = float(np.sum(rho0[t0 < 2.0 * t_cold]))
    m_cold1 = float(np.sum(rho1[t1 < 2.0 * t_cold]))
    m_mix1 = float(np.sum(rho1[(t1 >= 2.0 * t_cold) & (t1 <= 0.5 * t_hot)]))

    # Passive scalar mass conservation & L1 error
    mz0 = float(np.sum(rho0 * z0))
    mz1 = float(np.sum(rho1 * z1))
    z_l1 = float(np.mean(np.abs(z1 - z0)))
    rho_l1 = float(np.mean(np.abs(rho1 - rho0)) / np.mean(rho0))

    # Total energy conservation
    v2_0 = g0["velocity_x"] ** 2 + g0["velocity_y"] ** 2 + (g0["velocity_z"] ** 2 if ndim == 3 else 0.0)
    v2_1 = g1["velocity_x"] ** 2 + g1["velocity_y"] ** 2 + (g1["velocity_z"] ** 2 if ndim == 3 else 0.0)
    etot0 = float(np.sum(p0 / (GAMMA - 1.0) + 0.5 * rho0 * v2_0))
    etot1 = float(np.sum(p1 / (GAMMA - 1.0) + 0.5 * rho1 * v2_1))

    # Interface sharpness: fraction of clump boundary cells with 0.05 < Z < 0.95
    n_mixed_cells = int(np.sum((z1 > 0.05) & (z1 < 0.95)))

    return dict(
        rho_peak_frac=float(np.max(rho1) / np.max(rho0)),
        cold_mass_frac=m_cold1 / m_cold0,
        mix_mass_frac=m_mix1 / m_cold0,
        z_l1=z_l1,
        rho_l1=rho_l1,
        n_mixed_cells=n_mixed_cells,
        dm_rel=abs(m_tot1 - m_tot0) / m_tot0,
        de_rel=abs(etot1 - etot0) / etot0,
        dmz_rel=abs(mz1 - mz0) / mz0 if mz0 > 0 else 0.0,
        p_max_dev=float(np.max(np.abs(p1 - P0)) / P0),
    )


def run_case(exe, nml_text, ndim, level):
    workdir = tempfile.mkdtemp(prefix="ramses_clump_")
    try:
        nml_path = os.path.join(workdir, "run.nml")
        with open(nml_path, "w") as f:
            f.write(nml_text)
        t0 = time.time()
        res = subprocess.run(
            [exe, "run.nml"],
            cwd=workdir,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            check=True,
        )
        elapsed = time.time() - t0
        orig_cwd = os.getcwd()
        try:
            os.chdir(workdir)
            s0 = visu_ramses.load_snapshot(1)["data"]
            s1 = visu_ramses.load_snapshot(2)["data"]
        finally:
            os.chdir(orig_cwd)
        g0 = grid_from_snapshot(s0, ndim, level)
        g1 = grid_from_snapshot(s1, ndim, level)
        return g0, g1, elapsed
    finally:
        shutil.rmtree(workdir, ignore_errors=True)


def plot_clump_comparison(results_by_case, title, out_png):
    names = list(results_by_case.keys())
    ncols = len(names)
    fig, axes = plt.subplots(2, ncols, figsize=(3.2 * ncols, 6.2), constrained_layout=True)
    for col, name in enumerate(names):
        g1 = results_by_case[name]["g1"]
        rho = g1["density"]
        z = g1["scalar"]
        if rho.ndim == 3:
            mid = rho.shape[0] // 2
            rho = rho[mid]
            z = z[mid]
        im0 = axes[0, col].imshow(
            np.log10(np.clip(rho, 0.5, 200.0)),
            origin="lower", extent=[0, 1, 0, 1], vmin=0.0, vmax=2.0, cmap="inferno",
        )
        axes[0, col].set_title(name, fontsize=10)
        axes[0, col].set_xticks([])
        axes[0, col].set_yticks([])
        if col == 0:
            axes[0, col].set_ylabel(r"$\log_{10}(\rho)$")

        im1 = axes[1, col].imshow(
            z, origin="lower", extent=[0, 1, 0, 1], vmin=0.0, vmax=1.0, cmap="viridis",
        )
        m = results_by_case[name]["metrics"]
        axes[1, col].set_xlabel(
            f"cold={m['cold_mass_frac']:.2f}, mix={m['mix_mass_frac']:.2f}\nZ_L1={m['z_l1']:.4f}",
            fontsize=8,
        )
        axes[1, col].set_xticks([])
        axes[1, col].set_yticks([])
        if col == 0:
            axes[1, col].set_ylabel("Passive scalar Z")

    fig.colorbar(im0, ax=axes[0, :], fraction=0.015, pad=0.01, label=r"$\log_{10}\rho$")
    fig.colorbar(im1, ax=axes[1, :], fraction=0.015, pad=0.01, label="Z")
    fig.suptitle(title, fontsize=12)
    fig.savefig(out_png, dpi=150)
    plt.close(fig)


def exact_sod(x, t=0.2, gamma=1.4, x0=0.5):
    """Exact 1D Sod shock tube solution at time t."""
    # Exact star-state values for (rhoL=1, pL=1, uL=0), (rhoR=0.125, pR=0.1, uR=0), gamma=1.4
    rhoL, pL, uL = 1.0, 1.0, 0.0
    rhoR, pR, uR = 0.125, 0.1, 0.0
    cL = math.sqrt(gamma * pL / rhoL)
    cR = math.sqrt(gamma * pR / rhoR)
    # Solve for p_star via Newton-Raphson
    gm1, gp1 = gamma - 1.0, gamma + 1.0
    p = 0.3
    for _ in range(30):
        fL = (2.0 * cL / gm1) * ((p / pL) ** (gm1 / (2.0 * gamma)) - 1.0)
        dfL = (1.0 / (rhoL * cL)) * (p / pL) ** (-(gp1) / (2.0 * gamma))
        AL = 2.0 / (gp1 * rhoR)
        BL = (gm1 / gp1) * pR
        sq = math.sqrt(AL / (p + BL))
        fR = (p - pR) * sq
        dfR = sq * (1.0 - 0.5 * (p - pR) / (p + BL))
        p -= (fL + fR) / (dfL + dfR)
    u_star = 0.5 * (uL + uR) + 0.5 * (fR - fL)
    rho_starL = rhoL * (p / pL) ** (1.0 / gamma)
    c_starL = cL * (p / pL) ** (gm1 / (2.0 * gamma))
    rho_starR = rhoR * ((p / pR + gm1 / gp1) / (gm1 / gp1 * p / pR + 1.0))
    s_shock = uR + cR * math.sqrt((gp1 / (2.0 * gamma)) * (p / pR) + gm1 / (2.0 * gamma))

    xi = (x - x0) / t
    rho = np.empty_like(x)
    u = np.empty_like(x)
    pr = np.empty_like(x)
    for i, s in enumerate(xi):
        if s <= -cL:
            rho[i], u[i], pr[i] = rhoL, uL, pL
        elif s <= u_star - c_starL:
            u[i] = (2.0 / gp1) * (cL + s)
            c = (2.0 / gp1) * (cL - 0.5 * gm1 * s)
            rho[i] = rhoL * (c / cL) ** (2.0 / gm1)
            pr[i] = pL * (c / cL) ** (2.0 * gamma / gm1)
        elif s <= u_star:
            rho[i], u[i], pr[i] = rho_starL, u_star, p
        elif s <= s_shock:
            rho[i], u[i], pr[i] = rho_starR, u_star, p
        else:
            rho[i], u[i], pr[i] = rhoR, uR, pR
    return rho, u, pr


def plot_sod_comparison(sod_results, out_png):
    fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.6), constrained_layout=True)
    x_ex = np.linspace(0.0, 1.0, 1000)
    r_ex, u_ex, p_ex = exact_sod(x_ex, t=0.2)
    axes[0].plot(x_ex, r_ex, "k--", lw=1.2, label="Exact")
    axes[1].plot(x_ex, u_ex, "k--", lw=1.2, label="Exact")
    axes[2].plot(x_ex, p_ex, "k--", lw=1.2, label="Exact")
    for name, g1 in sod_results.items():
        n = g1["density"].shape[0]
        x = (np.arange(n) + 0.5) / n
        mid = n // 2
        axes[0].plot(x, g1["density"][mid], label=name, lw=1.4)
        axes[1].plot(x, g1["velocity_x"][mid], label=name, lw=1.4)
        axes[2].plot(x, g1["pressure"][mid], label=name, lw=1.4)
        r_e, u_e, p_e = exact_sod(x, t=0.2)
        l1_r = np.mean(np.abs(g1["density"][mid] - r_e))
        print(f"  Sod L1(rho) {name:<18}: {l1_r:.5f}")
    axes[0].set_title("Density")
    axes[1].set_title("Velocity x")
    axes[2].set_title("Pressure")
    for ax in axes:
        ax.set_xlabel("x")
        ax.grid(alpha=0.3)
    axes[0].legend(fontsize=8)
    fig.suptitle("2D Sod Shock Tube vs. Exact Solution (t = 0.2, 128x128)", fontsize=11)
    fig.savefig(out_png, dpi=150)
    plt.close(fig)


def print_table(label, results):
    print(f"\n=== {label} ===")
    hdr = f"{'Config':<18} {'PeakRho':>7} {'ColdM':>7} {'MixM':>7} {'Z_L1':>8} {'MixCell':>7} {'dP/P':>8} {'dM/M':>9} {'dE/E':>9} {'Time':>6}"
    print(hdr)
    print("-" * len(hdr))
    for name, entry in results.items():
        m = entry["metrics"]
        print(
            f"{name:<18} {m['rho_peak_frac']:7.3f} {m['cold_mass_frac']:7.3f} "
            f"{m['mix_mass_frac']:7.3f} {m['z_l1']:8.4f} {m['n_mixed_cells']:7d} "
            f"{m['p_max_dev']:8.2e} {m['dm_rel']:9.2e} {m['de_rel']:9.2e} {entry['elapsed']:5.1f}s"
        )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe2d", required=True)
    ap.add_argument("--exe3d", required=False)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--sod-only", action="store_true")
    ap.add_argument("--minmod-only", action="store_true")
    ap.add_argument("--v2", action="store_true")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    if args.v2:
        # 2D Subsonic & Supersonic Clump Advection (64^2)
        for mach, tag in [(0.1, "2d_subsonic_v2"), (2.0, "2d_supersonic_v2")]:
            res = {}
            for name, cfg in V2_CONFIGS:
                g0, g1, dt = run_case(args.exe2d, make_clump_nml(2, mach, cfg, level=6), 2, 6)
                res[name] = dict(g0=g0, g1=g1, metrics=compute_metrics(g0, g1, 2), elapsed=dt)
            print_table(f"2D Clump Advection v2 (64^2, chi=100, M_hot={mach})", res)
            plot_clump_comparison(
                res,
                f"2D Clump Advection Upgrades (64x64, chi=100, M_hot={mach})",
                os.path.join(args.outdir, f"clump_{tag}.png"),
            )

        # 2D Sod Shock Tube (128^2)
        sod_cfgs = [
            ("MUSCL+HLLC",           dict(riemann="hllc",  thinc_bvd=False, thinc_only_contact=False, thinc_beta=1.1, thinc_beta2=0.0, thinc_time_trace=False, char_limit=False, slope_type=2)),
            ("MUSCL+CharLim+HLLC",   dict(riemann="hllc",  thinc_bvd=False, thinc_only_contact=False, thinc_beta=1.1, thinc_beta2=0.0, thinc_time_trace=False, char_limit=True,  slope_type=2)),
            ("THINC-2st+TT+CL+LHLLC",dict(riemann="lhllc", thinc_bvd=True,  thinc_only_contact=True,  thinc_beta=1.1, thinc_beta2=1.6, thinc_time_trace=True,  char_limit=True,  slope_type=2)),
        ]
        sod_res = {}
        for name, cfg in sod_cfgs:
            g0, g1, dt = run_case(args.exe2d, make_sod2d_nml(cfg), 2, 7)
            sod_res[name] = g1
            print(f"2D Sod {name:<22}: min(rho)={g1['density'].min():.4f}, max(rho)={g1['density'].max():.4f}, min(P)={g1['pressure'].min():.4f} ({dt:.1f}s)")
        plot_sod_comparison(sod_res, os.path.join(args.outdir, "sod_2d_v2.png"))

        # 2D Subsonic Cloud-Wind Shear Test (64^2, M_hot=0.2, chi=10)
        cw_cfgs = [
            ("MUSCL+HLLC",           dict(riemann="hllc",  thinc_bvd=False, thinc_only_contact=False, thinc_beta=1.1, thinc_beta2=0.0, thinc_time_trace=False, char_limit=False, slope_type=2)),
            ("MUSCL+LHLLC",          dict(riemann="lhllc", thinc_bvd=False, thinc_only_contact=False, thinc_beta=1.1, thinc_beta2=0.0, thinc_time_trace=False, char_limit=False, slope_type=2)),
            ("THINC-2st+TT+HLLC",    dict(riemann="hllc",  thinc_bvd=True,  thinc_only_contact=True,  thinc_beta=1.1, thinc_beta2=1.6, thinc_time_trace=True,  char_limit=True,  slope_type=2)),
            ("THINC-2st+TT+LHLLC",   dict(riemann="lhllc", thinc_bvd=True,  thinc_only_contact=True,  thinc_beta=1.1, thinc_beta2=1.6, thinc_time_trace=True,  char_limit=True,  slope_type=2)),
        ]
        cw_res = {}
        print("\n=== 2D Subsonic Cloud-Wind Shear (64^2, chi=10, M_hot=0.2, t=2.0) ===")
        for name, cfg in cw_cfgs:
            g0, g1, dt = run_case(args.exe2d, make_cloudwind2d_nml(cfg), 2, 6)
            rho1, p1, z1 = g1["density"], g1["pressure"], g1["scalar"]
            vx1, vy1 = g1["velocity_x"], g1["velocity_y"]
            dvydx = np.roll(vy1, -1, axis=1) - np.roll(vy1, 1, axis=1)
            dvxdy = np.roll(vx1, -1, axis=0) - np.roll(vx1, 1, axis=0)
            enstrophy = float(np.mean((dvydx - dvxdy) ** 2))
            m_dense = float(np.sum(rho1[rho1 > 5.0]) / np.sum(g0["density"][g0["density"] > 5.0]))
            n_mix = int(np.sum((z1 > 0.05) & (z1 < 0.95)))
            cw_res[name] = dict(g0=g0, g1=g1, metrics=dict(cold_mass_frac=m_dense, mix_mass_frac=0.0, z_l1=enstrophy), elapsed=dt)
            print(f"  {name:<22}: DenseM(rho>5)={m_dense:.3f}, PeakRho={rho1.max():.2f}, MixCells={n_mix:4d}, Enstrophy={enstrophy:.4e} ({dt:.1f}s)")
        plot_clump_comparison(
            cw_res,
            "2D Subsonic Cloud-Wind Shear (64x64, chi=10, M_hot=0.2, t=2.0)",
            os.path.join(args.outdir, "cloudwind_2d_v2.png"),
        )

        # 3D Supersonic Clump Advection (32^3, M_hot=2.0)
        res3d = {}
        for name in ("MUSCL(MC)+HLLC", "THINC-1st(1.2)", "THINC-2st+TT+CharLim"):
            cfg = dict(V2_CONFIGS)[name]
            g0, g1, dt = run_case(args.exe3d, make_clump_nml(3, 2.0, cfg, level=5), 3, 5)
            res3d[name] = dict(g0=g0, g1=g1, metrics=compute_metrics(g0, g1, 3), elapsed=dt)
        print_table("3D Supersonic Clump Advection v2 (32^3, chi=100, M_hot=2.0)", res3d)
        plot_clump_comparison(
            res3d,
            "3D Supersonic Clump Advection Upgrades (32^3 midplane, chi=100, M_hot=2.0)",
            os.path.join(args.outdir, "clump_3d_supersonic_v2.png"),
        )
        return

    active_configs = MINMOD_CONFIGS if args.minmod_only else CONFIGS
    suffix = "_minmod" if args.minmod_only else ""

    if args.sod_only:
        sod_cfgs = [
            ("MUSCL+HLLC",           dict(riemann="hllc",  thinc_bvd=False, thinc_only_contact=True, thinc_beta=1.1, thinc_beta2=0.0, thinc_time_trace=False, char_limit=False, slope_type=2)),
            ("MUSCL+CharLim+HLLC",   dict(riemann="hllc",  thinc_bvd=False, thinc_only_contact=True, thinc_beta=1.1, thinc_beta2=0.0, thinc_time_trace=False, char_limit=True,  slope_type=2)),
            ("THINC-2st+TT+CL+LHLLC",dict(riemann="lhllc", thinc_bvd=True,  thinc_only_contact=True, thinc_beta=1.1, thinc_beta2=1.6, thinc_time_trace=True,  char_limit=True,  slope_type=2)),
        ]
        sod_res = {}
        for name, cfg in sod_cfgs:
            g0, g1, dt = run_case(args.exe2d, make_sod2d_nml(cfg), 2, 7)
            sod_res[name] = g1
            print(f"2D Sod {name:<22}: min(rho)={g1['density'].min():.4f}, max(rho)={g1['density'].max():.4f}, min(P)={g1['pressure'].min():.4f} ({dt:.1f}s)")
        plot_sod_comparison(sod_res, os.path.join(args.outdir, "sod_2d_v2.png"))
        return

    # 1. 2D Subsonic (M_hot = 0.1) and 2D Supersonic (M_hot = 2.0) on 64^2
    for mach, tag in [(0.1, "2d_subsonic"), (2.0, "2d_supersonic")]:
        res = {}
        for name, cfg in active_configs:
            nml = make_clump_nml(2, mach, cfg, level=6)
            g0, g1, dt = run_case(args.exe2d, nml, 2, 6)
            res[name] = dict(g0=g0, g1=g1, metrics=compute_metrics(g0, g1, 2), elapsed=dt)
        print_table(f"2D Cold Clump Advection (64^2, chi=100, M_hot={mach})", res)
        plot_clump_comparison(
            res,
            f"2D Cold Clump Advection (64x64, chi=100, M_hot={mach})",
            os.path.join(args.outdir, f"clump_{tag}{suffix}.png"),
        )

    # 2. 2D Sod shock-tube sanity check
    sod_res = {}
    sod_names = ("MUSCL(minmod)+HLLC", "THINC(minmod)+LHLLC") if args.minmod_only else ("MUSCL+HLLC", "THINC-BVD+HLLC", "THINC-BVD+LHLLC")
    for name in sod_names:
        cfg = dict(active_configs)[name]
        g0, g1, dt = run_case(args.exe2d, make_sod2d_nml(cfg), 2, 7)
        sod_res[name] = g1
        print(f"2D Sod {name:<18}: min(rho)={g1['density'].min():.4f}, max(rho)={g1['density'].max():.4f}, min(P)={g1['pressure'].min():.4f} ({dt:.1f}s)")
    plot_sod_comparison(sod_res, os.path.join(args.outdir, f"sod_2d{suffix}.png"))

    # 3. 3D Subsonic (M_hot = 0.2) and 3D Supersonic (M_hot = 2.0) on 32^3
    for mach, tag in [(0.2, "3d_subsonic"), (2.0, "3d_supersonic")]:
        res = {}
        for name, cfg in active_configs:
            nml = make_clump_nml(3, mach, cfg, level=5)
            g0, g1, dt = run_case(args.exe3d, nml, 3, 5)
            res[name] = dict(g0=g0, g1=g1, metrics=compute_metrics(g0, g1, 3), elapsed=dt)
        print_table(f"3D Cold Clump Advection (32^3, chi=100, M_hot={mach})", res)
        plot_clump_comparison(
            res,
            f"3D Cold Clump Advection (32^3 midplane, chi=100, M_hot={mach})",
            os.path.join(args.outdir, f"clump_{tag}{suffix}.png"),
        )


if __name__ == "__main__":
    main()
