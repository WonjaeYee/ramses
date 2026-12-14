#!/usr/bin/env python3
"""
MHD benchmark & 3-way movie suite for RAMSES MHD:
  1. 2D Magnetized Oblique Cold-Clump Advection (64^2, chi=100, beta=2, M_hot=2.0)
     -> mhd_clump_3way.mp4 + mhd_clump_3way_slice.png
  2. 2D Magnetized Subsonic Cloud-Wind Interaction (128^2, chi=10, beta=10, M_hot=0.2)
     -> mhd_cloudwind_3way.mp4 + mhd_cloudwind_3way_final.png
  3. 3D Magnetized Supersonic Cold-Clump Advection (32^3, chi=100, beta=2, M_hot=2.0)
     -> mhd_clump_3d.png + quantitative table
  4. 2D Orszag-Tang MHD Vortex sanity check (128^2, t=0.5)
     -> mhd_orszag_tang.png + div(B) check

Compares:
  - minmod + HLLD
  - moncen + HLLD
  - THINC-2st+TT+CL+LHLLD (new preferred settings)

All raw RAMSES outputs and movie .map frames are deleted immediately after
reading/encoding to keep disk usage minimal.
"""

import argparse
import glob
import math
import os
import shutil
import struct
import subprocess
import sys
import tempfile
import time

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, os.path.join(REPO_ROOT, "tests", "visu"))
import visu_ramses  # noqa: E402


GAMMA = 5.0 / 3.0
CS_HOT = math.sqrt(GAMMA)

THREE_WAY_MHD = [
    ("minmod + HLLD", dict(
        slope_type=1, riemann="hlld", thinc_bvd=False,
        thinc_beta=1.1, thinc_beta2=0.0, thinc_only_contact=True,
        thinc_time_trace=False, char_limit=False,
    )),
    ("moncen + HLLD", dict(
        slope_type=2, riemann="hlld", thinc_bvd=False,
        thinc_beta=1.1, thinc_beta2=0.0, thinc_only_contact=True,
        thinc_time_trace=False, char_limit=False,
    )),
    ("THINC-2st+TT+CL+LHLLD", dict(
        slope_type=2, riemann="lhlld", thinc_bvd=True,
        thinc_beta=1.1, thinc_beta2=1.6, thinc_only_contact=True,
        thinc_time_trace=True, char_limit=True,
    )),
]


def fbool(v):
    return ".true." if v else ".false."


def read_ramses_map(path):
    with open(path, "rb") as f:
        rec1 = struct.unpack("<i", f.read(4))[0]
        t, delx, dely, delz = struct.unpack("<4d", f.read(rec1))
        f.read(4)
        rec2 = struct.unpack("<i", f.read(4))[0]
        nw, nh = struct.unpack("<2i", f.read(rec2))
        f.read(4)
        rec3 = struct.unpack("<i", f.read(4))[0]
        data = np.frombuffer(f.read(rec3), dtype="<f4").reshape((nh, nw), order="F")
    return t, data.T


def make_mhd_clump_nml(ndim, cfg, level, nframes=0):
    v_mag = 2.0 * CS_HOT
    # Plasma beta = 2 P / B^2 = 2 -> |B| = 1.0 (for P=1.0)
    if ndim == 2:
        norm = math.sqrt(5.0)
        ux, uy, uz = 2.0 * v_mag / norm, 1.0 * v_mag / norm, 0.0
        tend = norm / v_mag
        bx, by, bz = 1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0), 0.0
        ngridmax = 4000
        cfl = 0.5
        geom = (
            f"x_center=0.5,0.5\n"
            f"y_center=0.5,0.5\n"
            f"length_x=1.0,0.30\n"
            f"length_y=1.0,0.30\n"
            f"u_region={ux:.10e},{ux:.10e}\n"
            f"v_region={uy:.10e},{uy:.10e}\n"
            f"w_region=0.0,0.0\n"
        )
    else:
        norm = math.sqrt(6.0)
        ux, uy, uz = 2.0 * v_mag / norm, 1.0 * v_mag / norm, 1.0 * v_mag / norm
        tend = norm / v_mag
        bx = by = bz = 1.0 / math.sqrt(3.0)
        ngridmax = 12000
        cfl = 0.4
        geom = (
            f"x_center=0.5,0.5\n"
            f"y_center=0.5,0.5\n"
            f"z_center=0.5,0.5\n"
            f"length_x=1.0,0.36\n"
            f"length_y=1.0,0.36\n"
            f"length_z=1.0,0.36\n"
            f"u_region={ux:.10e},{ux:.10e}\n"
            f"v_region={uy:.10e},{uy:.10e}\n"
            f"w_region={uz:.10e},{uz:.10e}\n"
        )

    movie_block = ""
    if nframes > 0:
        movie_block = f"""
&MOVIE_PARAMS
movie=.true.
imovout={nframes}
tstartmov=0.0
tendmov={tend:.10e}
nw_frame=128
nh_frame=128
proj_axis='z'
movie_vars_txt='dens'
xcentre_frame=0.5,0.0,0.0,0.0
ycentre_frame=0.5,0.0,0.0,0.0
deltax_frame=1.0,0.0
deltay_frame=1.0,0.0
/
"""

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
{geom}d_region=1.0,100.0
p_region=1.0,1.0
A_region={bx:.10e},{bx:.10e}
B_region={by:.10e},{by:.10e}
C_region={bz:.10e},{bz:.10e}
var_region(1,1)=0.0
var_region(2,1)=1.0
/

&OUTPUT_PARAMS
noutput=2
tout=0.0,{tend:.10e}
/
{movie_block}
&HYDRO_PARAMS
gamma={GAMMA:.12f}
courant_factor={cfl}
slope_type={cfg["slope_type"]}
scheme='muscl'
riemann='{cfg["riemann"]}'
riemann2d='hlld'
pressure_fix=.true.
thinc_bvd={fbool(cfg["thinc_bvd"])}
thinc_beta={cfg["thinc_beta"]:.4f}
thinc_beta2={cfg["thinc_beta2"]:.4f}
thinc_only_contact={fbool(cfg["thinc_only_contact"])}
thinc_time_trace={fbool(cfg["thinc_time_trace"])}
char_limit={fbool(cfg["char_limit"])}
/
"""


def make_mhd_cloudwind_nml(cfg, nframes=60):
    """2D magnetized subsonic cloud-wind (128^2, chi=10, M_hot=0.2, beta=10, transverse By)."""
    u_wind = 0.2 * CS_HOT
    by = math.sqrt(2.0 * 1.0 / 10.0)  # beta = 2P / B^2 = 10
    tend = 3.5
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
exp_region=10.0,2.0
x_center=0.5,0.30
y_center=0.5,0.5
length_x=1.0,0.24
length_y=1.0,0.24
d_region=1.0,10.0
p_region=1.0,1.0
u_region={u_wind:.10e},0.0
v_region=0.0,0.0
w_region=0.0,0.0
A_region=0.0,0.0
B_region={by:.10e},{by:.10e}
C_region=0.0,0.0
var_region(1,1)=0.0
var_region(2,1)=1.0
/

&OUTPUT_PARAMS
noutput=2
tout=0.0,{tend:.10e}
/

&MOVIE_PARAMS
movie=.true.
imovout={nframes}
tstartmov=0.0
tendmov={tend:.10e}
nw_frame=128
nh_frame=128
proj_axis='z'
movie_vars_txt='dens'
xcentre_frame=0.5,0.0,0.0,0.0
ycentre_frame=0.5,0.0,0.0,0.0
deltax_frame=1.0,0.0
deltay_frame=1.0,0.0
/

&HYDRO_PARAMS
gamma={GAMMA:.12f}
courant_factor=0.5
slope_type={cfg["slope_type"]}
scheme='muscl'
riemann='{cfg["riemann"]}'
riemann2d='hlld'
pressure_fix=.true.
thinc_bvd={fbool(cfg["thinc_bvd"])}
thinc_beta={cfg["thinc_beta"]:.4f}
thinc_beta2={cfg["thinc_beta2"]:.4f}
thinc_only_contact={fbool(cfg["thinc_only_contact"])}
thinc_time_trace={fbool(cfg["thinc_time_trace"])}
char_limit={fbool(cfg["char_limit"])}
/
"""


def make_orszag_tang_nml(cfg):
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
condinit_kind='orzag_tang'
nregion=2
/

&OUTPUT_PARAMS
noutput=2
tout=0.0,0.5
/

&HYDRO_PARAMS
gamma={GAMMA:.12f}
courant_factor=0.5
slope_type={cfg["slope_type"]}
scheme='muscl'
riemann='{cfg["riemann"]}'
riemann2d='hlld'
thinc_bvd={fbool(cfg["thinc_bvd"])}
thinc_beta={cfg["thinc_beta"]:.4f}
thinc_beta2={cfg["thinc_beta2"]:.4f}
thinc_only_contact={fbool(cfg["thinc_only_contact"])}
thinc_time_trace={fbool(cfg["thinc_time_trace"])}
char_limit={fbool(cfg["char_limit"])}
/
"""


def grid_from_mhd_snap(d, ndim, level):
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
    for k in ("density", "pressure", "velocity_x", "velocity_y", "velocity_z"):
        if k in d:
            arr = np.empty(shape, dtype=np.float64)
            arr[idx] = d[k]
            out[k] = arr
    # Face-centered B fields -> cell-centered B and exact discrete div(B)
    dx = 1.0 / n
    divb = np.zeros(shape, dtype=np.float64)
    b2 = np.zeros(shape, dtype=np.float64)
    for ax in ("x", "y", "z"):
        kl, kr = f"B_{ax}_left", f"B_{ax}_right"
        if kl in d and kr in d:
            bl = np.empty(shape, dtype=np.float64)
            br = np.empty(shape, dtype=np.float64)
            bl[idx] = d[kl]
            br[idx] = d[kr]
            bc = 0.5 * (bl + br)
            out[f"B_{ax}"] = bc
            b2 += bc * bc
            if ax == "x" or (ax == "y" and ndim >= 2) or (ax == "z" and ndim == 3):
                divb += (br - bl) / dx
    out["B_mag"] = np.sqrt(b2)
    out["max_divB"] = float(np.max(np.abs(divb)))

    for k in sorted(d.keys()):
        if k.startswith("scalar_"):
            arr = np.empty(shape, dtype=np.float64)
            arr[idx] = d[k]
            out["scalar"] = arr
            break
    return out


def compute_mhd_metrics(g0, g1):
    rho0, p0, z0 = g0["density"], g0["pressure"], g0["scalar"]
    rho1, p1, z1 = g1["density"], g1["pressure"], g1["scalar"]
    t0, t1 = p0 / rho0, p1 / rho1
    t_cold, t_hot = 0.01, 1.0

    m0 = float(np.sum(rho0))
    m1 = float(np.sum(rho1))
    mc0 = float(np.sum(rho0[t0 < 2.0 * t_cold]))
    mc1 = float(np.sum(rho1[t1 < 2.0 * t_cold]))
    mm1 = float(np.sum(rho1[(t1 >= 2.0 * t_cold) & (t1 <= 0.5 * t_hot)]))

    v2_0 = g0["velocity_x"]**2 + g0["velocity_y"]**2 + g0["velocity_z"]**2
    v2_1 = g1["velocity_x"]**2 + g1["velocity_y"]**2 + g1["velocity_z"]**2
    e0 = float(np.sum(p0 / (GAMMA - 1.0) + 0.5 * rho0 * v2_0 + 0.5 * g0["B_mag"]**2))
    e1 = float(np.sum(p1 / (GAMMA - 1.0) + 0.5 * rho1 * v2_1 + 0.5 * g1["B_mag"]**2))

    return dict(
        rho_peak_frac=float(np.max(rho1) / np.max(rho0)),
        cold_mass_frac=mc1 / mc0,
        mix_mass_frac=mm1 / mc0,
        z_l1=float(np.mean(np.abs(z1 - z0))),
        n_mixed_cells=int(np.sum((z1 > 0.05) & (z1 < 0.95))),
        max_divB=g1["max_divB"],
        dm_rel=abs(m1 - m0) / m0,
        de_rel=abs(e1 - e0) / e0,
    )


def run_mhd_case(exe, nml_text, ndim, level, load_movie=False):
    workdir = tempfile.mkdtemp(prefix="ramses_mhd_")
    try:
        with open(os.path.join(workdir, "run.nml"), "w") as f:
            f.write(nml_text)
        t0 = time.time()
        subprocess.run(
            [exe, "run.nml"],
            cwd=workdir,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            check=True,
        )
        elapsed = time.time() - t0
        orig = os.getcwd()
        try:
            os.chdir(workdir)
            s0 = visu_ramses.load_snapshot(1)["data"]
            s1 = visu_ramses.load_snapshot(2)["data"]
        finally:
            os.chdir(orig)
        g0 = grid_from_mhd_snap(s0, ndim, level)
        g1 = grid_from_mhd_snap(s1, ndim, level)
        frames = []
        if load_movie:
            map_files = sorted(glob.glob(os.path.join(workdir, "movie1", "dens_*.map")))
            frames = [read_ramses_map(p) for p in map_files]
        return g0, g1, frames, elapsed
    finally:
        shutil.rmtree(workdir, ignore_errors=True)


def encode_3way_movie(all_frames, names, title, vmin, vmax, out_mp4, fps=15):
    nframes = min(len(all_frames[n]) for n in names)
    framedir = tempfile.mkdtemp(prefix="ramses_mhdpng_")
    try:
        for idx in range(nframes):
            fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.8), constrained_layout=True)
            t_val = all_frames[names[0]][idx][0]
            for col, name in enumerate(names):
                _, arr = all_frames[name][idx]
                im = axes[col].imshow(
                    np.log10(np.clip(arr, 10**vmin, 10**vmax)),
                    origin="lower", extent=[0, 1, 0, 1],
                    vmin=vmin, vmax=vmax, cmap="inferno",
                )
                axes[col].set_title(name, fontsize=11)
                axes[col].set_xticks([])
                axes[col].set_yticks([])
            fig.colorbar(im, ax=axes, fraction=0.02, pad=0.01, label=r"$\log_{10}(\rho)$")
            fig.suptitle(f"{title}   (t = {t_val:.3f})", fontsize=12)
            fig.savefig(os.path.join(framedir, f"frame_{idx:04d}.png"), dpi=120)
            plt.close(fig)

        subprocess.run(
            [
                "ffmpeg", "-y", "-framerate", str(fps),
                "-i", os.path.join(framedir, "frame_%04d.png"),
                "-vf", "pad=ceil(iw/2)*2:ceil(ih/2)*2",
                "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "20",
                out_mp4,
            ],
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=True,
        )
        print(f"Wrote {out_mp4} ({nframes} frames)")
    finally:
        shutil.rmtree(framedir, ignore_errors=True)


def plot_clump_slice(runs, names, title, out_png):
    fig = plt.figure(figsize=(11.0, 6.8), constrained_layout=True)
    gs = fig.add_gridspec(2, 3, height_ratios=[1.15, 1.0])
    for col, name in enumerate(names):
        ax = fig.add_subplot(gs[0, col])
        rho = runs[name]["g1"]["density"]
        if rho.ndim == 3:
            rho = rho[rho.shape[0] // 2]
        im = ax.imshow(
            np.log10(np.clip(rho, 0.5, 200.0)),
            origin="lower", extent=[0, 1, 0, 1], vmin=0.0, vmax=2.0, cmap="inferno",
        )
        ax.axhline(0.5, color="cyan", ls="--", lw=0.8, alpha=0.8)
        ax.set_title(name, fontsize=11)
        ax.set_xticks([])
        ax.set_yticks([])
        if col == 0:
            ax.set_ylabel(r"$\log_{10}(\rho)$")
    fig.colorbar(im, ax=fig.axes[:3], fraction=0.02, pad=0.01, label=r"$\log_{10}(\rho)$")

    ref_rho = runs[names[0]]["g0"]["density"]
    ref_z = runs[names[0]]["g0"]["scalar"]
    if ref_rho.ndim == 3:
        mid = ref_rho.shape[0] // 2
        ref_rho = ref_rho[mid]
        ref_z = ref_z[mid]
    n = ref_rho.shape[0]
    x = (np.arange(n) + 0.5) / n
    mid = n // 2

    ax_rho = fig.add_subplot(gs[1, 0:2])
    ax_rho.plot(x, ref_rho[mid], "k--", lw=1.4, label="Exact (t=0)")
    for name in names:
        r1 = runs[name]["g1"]["density"]
        if r1.ndim == 3:
            r1 = r1[r1.shape[0] // 2]
        ax_rho.plot(x, r1[mid], lw=1.8, label=name)
    ax_rho.set_xlim(0.15, 0.85)
    ax_rho.set_xlabel("x (slice through center)")
    ax_rho.set_ylabel("Density")
    ax_rho.set_title("1D Density Cross-Section")
    ax_rho.grid(alpha=0.3)
    ax_rho.legend(fontsize=8.5)

    ax_z = fig.add_subplot(gs[1, 2])
    ax_z.plot(x, ref_z[mid], "k--", lw=1.4, label="Exact")
    for name in names:
        z1 = runs[name]["g1"]["scalar"]
        if z1.ndim == 3:
            z1 = z1[z1.shape[0] // 2]
        ax_z.plot(x, z1[mid], lw=1.8, label=name)
    ax_z.set_xlim(0.15, 0.85)
    ax_z.set_xlabel("x (slice through center)")
    ax_z.set_ylabel("Passive Scalar Z")
    ax_z.set_title("1D Passive Scalar Slice")
    ax_z.grid(alpha=0.3)

    fig.suptitle(title, fontsize=12)
    fig.savefig(out_png, dpi=150)
    plt.close(fig)
    print(f"Wrote {out_png}")


def plot_cloudwind_mhd_final(runs, names, out_png):
    fig, axes = plt.subplots(3, 3, figsize=(10.8, 9.6), constrained_layout=True)
    for col, name in enumerate(names):
        g1 = runs[name]["g1"]
        im0 = axes[0, col].imshow(
            np.log10(np.clip(g1["density"], 0.5, 20.0)),
            origin="lower", extent=[0, 1, 0, 1], vmin=0.0, vmax=1.15, cmap="inferno",
        )
        axes[0, col].set_title(name, fontsize=11)
        im1 = axes[1, col].imshow(
            g1["scalar"], origin="lower", extent=[0, 1, 0, 1], vmin=0.0, vmax=1.0, cmap="viridis",
        )
        im2 = axes[2, col].imshow(
            g1["B_mag"], origin="lower", extent=[0, 1, 0, 1], vmin=0.2, vmax=1.4, cmap="magma",
        )
        for r in range(3):
            axes[r, col].set_xticks([])
            axes[r, col].set_yticks([])
    axes[0, 0].set_ylabel(r"$\log_{10}(\rho)$")
    axes[1, 0].set_ylabel("Passive Scalar Z")
    axes[2, 0].set_ylabel(r"$|\mathbf{B}|$")
    fig.colorbar(im0, ax=axes[0, :], fraction=0.02, pad=0.01, label=r"$\log_{10}(\rho)$")
    fig.colorbar(im1, ax=axes[1, :], fraction=0.02, pad=0.01, label="Z")
    fig.colorbar(im2, ax=axes[2, :], fraction=0.02, pad=0.01, label=r"$|\mathbf{B}|$")
    fig.suptitle("2D Magnetized Subsonic Cloud-Wind (128x128, chi=10, beta=10, M_hot=0.2, t=3.5)", fontsize=12)
    fig.savefig(out_png, dpi=150)
    plt.close(fig)
    print(f"Wrote {out_png}")


def plot_orszag_tang(runs, names, out_png):
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.6), constrained_layout=True)
    for col, name in enumerate(names):
        g1 = runs[name]["g1"]
        im = axes[col].imshow(
            g1["density"], origin="lower", extent=[0, 1, 0, 1], cmap="inferno",
        )
        axes[col].set_title(f"{name}\nmax|divB|={g1['max_divB']:.1e}", fontsize=9.5)
        axes[col].set_xticks([])
        axes[col].set_yticks([])
    fig.colorbar(im, ax=axes, fraction=0.02, pad=0.01, label="Density")
    fig.suptitle("2D Orszag-Tang MHD Vortex (128x128, t=0.5)", fontsize=12)
    fig.savefig(out_png, dpi=150)
    plt.close(fig)
    print(f"Wrote {out_png}")


def print_mhd_table(label, runs):
    print(f"\n=== {label} ===")
    hdr = f"{'Config':<22} {'PeakRho':>7} {'ColdM':>7} {'MixM':>7} {'Z_L1':>8} {'MixCell':>7} {'max|divB|':>10} {'dM/M':>9} {'dE/E':>9} {'Time':>6}"
    print(hdr)
    print("-" * len(hdr))
    for name, e in runs.items():
        m = e["metrics"]
        print(
            f"{name:<22} {m['rho_peak_frac']:7.3f} {m['cold_mass_frac']:7.3f} "
            f"{m['mix_mass_frac']:7.3f} {m['z_l1']:8.4f} {m['n_mixed_cells']:7d} "
            f"{m['max_divB']:10.2e} {m['dm_rel']:9.2e} {m['de_rel']:9.2e} {e['elapsed']:5.1f}s"
        )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe2d", required=True)
    ap.add_argument("--exe3d", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    names = [n for n, _ in THREE_WAY_MHD]

    # 1. 2D Magnetized Clump Advection + Movie (64^2)
    c2_runs, c2_frames = {}, {}
    for name, cfg in THREE_WAY_MHD:
        g0, g1, frames, dt = run_mhd_case(args.exe2d, make_mhd_clump_nml(2, cfg, level=6, nframes=60), 2, 6, load_movie=True)
        c2_runs[name] = dict(g0=g0, g1=g1, metrics=compute_mhd_metrics(g0, g1), elapsed=dt)
        c2_frames[name] = frames
    print_mhd_table("2D Magnetized Clump Advection (64^2, chi=100, beta=2, M_hot=2.0)", c2_runs)
    encode_3way_movie(
        c2_frames, names,
        "2D Magnetized Cold-Clump Advection (64x64, chi=100, beta=2, M_hot=2.0)",
        vmin=0.0, vmax=2.0,
        out_mp4=os.path.join(args.outdir, "mhd_clump_3way.mp4"),
    )
    plot_clump_slice(
        c2_runs, names,
        "2D Magnetized Cold-Clump Advection (64x64, chi=100, beta=2, M_hot=2.0)",
        os.path.join(args.outdir, "mhd_clump_3way_slice.png"),
    )

    # 2. 2D Magnetized Subsonic Cloud-Wind + Movie (128^2)
    cw_runs, cw_frames = {}, {}
    print("\n=== 2D Magnetized Subsonic Cloud-Wind (128^2, chi=10, beta=10, M_hot=0.2, t=3.5) ===")
    for name, cfg in THREE_WAY_MHD:
        g0, g1, frames, dt = run_mhd_case(args.exe2d, make_mhd_cloudwind_nml(cfg, nframes=60), 2, 7, load_movie=True)
        cw_runs[name] = dict(g0=g0, g1=g1, elapsed=dt)
        cw_frames[name] = frames
        vx, vy = g1["velocity_x"], g1["velocity_y"]
        enst = float(np.mean(((np.roll(vy, -1, 1) - np.roll(vy, 1, 1)) - (np.roll(vx, -1, 0) - np.roll(vx, 1, 0)))**2))
        print(f"  {name:<22}: PeakRho={g1['density'].max():.2f}, max|B|={g1['B_mag'].max():.2f}, Enst={enst:.3e}, max|divB|={g1['max_divB']:.2e} ({dt:.1f}s)")
    encode_3way_movie(
        cw_frames, names,
        "2D Magnetized Subsonic Cloud-Wind (128x128, chi=10, beta=10, M_hot=0.2)",
        vmin=0.0, vmax=1.15,
        out_mp4=os.path.join(args.outdir, "mhd_cloudwind_3way.mp4"),
    )
    plot_cloudwind_mhd_final(cw_runs, names, os.path.join(args.outdir, "mhd_cloudwind_3way_final.png"))

    # 3. 2D Orszag-Tang MHD Vortex sanity check (128^2)
    ot_runs = {}
    print("\n=== 2D Orszag-Tang MHD Vortex (128^2, t=0.5) ===")
    for name, cfg in THREE_WAY_MHD:
        g0, g1, _, dt = run_mhd_case(args.exe2d, make_orszag_tang_nml(cfg), 2, 7, load_movie=False)
        ot_runs[name] = dict(g0=g0, g1=g1, elapsed=dt)
        print(f"  {name:<22}: min(rho)={g1['density'].min():.4f}, max(rho)={g1['density'].max():.4f}, max|divB|={g1['max_divB']:.2e} ({dt:.1f}s)")
    plot_orszag_tang(ot_runs, names, os.path.join(args.outdir, "mhd_orszag_tang.png"))

    # 4. 3D Magnetized Supersonic Clump Advection (32^3)
    c3_runs = {}
    for name, cfg in THREE_WAY_MHD:
        g0, g1, _, dt = run_mhd_case(args.exe3d, make_mhd_clump_nml(3, cfg, level=5, nframes=0), 3, 5, load_movie=False)
        c3_runs[name] = dict(g0=g0, g1=g1, metrics=compute_mhd_metrics(g0, g1), elapsed=dt)
    print_mhd_table("3D Magnetized Clump Advection (32^3, chi=100, beta=2, M_hot=2.0)", c3_runs)
    plot_clump_slice(
        c3_runs, names,
        "3D Magnetized Cold-Clump Advection (32^3 midplane, chi=100, beta=2, M_hot=2.0)",
        os.path.join(args.outdir, "mhd_clump_3d.png"),
    )


if __name__ == "__main__":
    main()
