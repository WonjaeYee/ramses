#!/usr/bin/env python3
"""
Generate 3-way side-by-side comparison movies (using RAMSES's built-in movie
routine) and static slice figures for:
  1. 2D Oblique Cold-Clump Advection (64^2, chi=100, M_hot=2.0)
  2. 2D Subsonic Cloud-Wind / Cloud-Crushing (128^2, chi=10, M_hot=0.2)

Compares:
  - MUSCL (minmod) + HLLC
  - MUSCL (moncen) + HLLC
  - New Preferred: THINC-2st(1.1/1.6) + TimeTrace + CharLim + LHLLC

All raw RAMSES outputs and movie .map frames are deleted immediately after
encoding to keep disk usage minimal.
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

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, os.path.join(REPO_ROOT, "tests", "visu"))
import visu_ramses  # noqa: E402


GAMMA = 5.0 / 3.0
CS_HOT = math.sqrt(GAMMA)

THREE_WAY = [
    ("minmod + HLLC", dict(
        slope_type=1, riemann="hllc", thinc_bvd=False,
        thinc_beta=1.1, thinc_beta2=0.0, thinc_only_contact=True,
        thinc_time_trace=False, char_limit=False,
    )),
    ("moncen + HLLC", dict(
        slope_type=2, riemann="hllc", thinc_bvd=False,
        thinc_beta=1.1, thinc_beta2=0.0, thinc_only_contact=True,
        thinc_time_trace=False, char_limit=False,
    )),
    ("THINC-2st+TT+CL+LHLLC", dict(
        slope_type=2, riemann="lhllc", thinc_bvd=True,
        thinc_beta=1.1, thinc_beta2=1.6, thinc_only_contact=True,
        thinc_time_trace=True, char_limit=True,
    )),
]


def fbool(v):
    return ".true." if v else ".false."


def read_ramses_map(path):
    """Read a RAMSES Fortran unformatted movie .map file."""
    with open(path, "rb") as f:
        # Record 1: t, delx, dely, delz (4 x float64)
        rec1_len = struct.unpack("<i", f.read(4))[0]
        t, delx, dely, delz = struct.unpack("<4d", f.read(rec1_len))
        f.read(4)
        # Record 2: nw_frame, nh_frame (2 x int32)
        rec2_len = struct.unpack("<i", f.read(4))[0]
        nw, nh = struct.unpack("<2i", f.read(rec2_len))
        f.read(4)
        # Record 3: float32 array (nw * nh)
        rec3_len = struct.unpack("<i", f.read(4))[0]
        data = np.frombuffer(f.read(rec3_len), dtype="<f4").reshape((nh, nw), order="F")
    return t, data.T  # transpose so [iy, ix] matches imshow(origin='lower')


def make_clump_movie_nml(cfg, nframes=60):
    v_mag = 2.0 * CS_HOT
    norm = math.sqrt(5.0)
    ux, uy = 2.0 * v_mag / norm, 1.0 * v_mag / norm
    tend = norm / v_mag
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
x_center=0.5,0.5
y_center=0.5,0.5
length_x=1.0,0.30
length_y=1.0,0.30
d_region=1.0,100.0
p_region=1.0,1.0
u_region={ux:.10e},{ux:.10e}
v_region={uy:.10e},{uy:.10e}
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
pressure_fix=.true.
thinc_bvd={fbool(cfg["thinc_bvd"])}
thinc_beta={cfg["thinc_beta"]:.4f}
thinc_beta2={cfg["thinc_beta2"]:.4f}
thinc_only_contact={fbool(cfg["thinc_only_contact"])}
thinc_time_trace={fbool(cfg["thinc_time_trace"])}
char_limit={fbool(cfg["char_limit"])}
/
"""


def make_cloudwind_movie_nml(cfg, nframes=60):
    u_wind = 0.2 * CS_HOT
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
pressure_fix=.true.
thinc_bvd={fbool(cfg["thinc_bvd"])}
thinc_beta={cfg["thinc_beta"]:.4f}
thinc_beta2={cfg["thinc_beta2"]:.4f}
thinc_only_contact={fbool(cfg["thinc_only_contact"])}
thinc_time_trace={fbool(cfg["thinc_time_trace"])}
char_limit={fbool(cfg["char_limit"])}
/
"""


def load_uniform_2d(workdir, snap_idx, level):
    orig = os.getcwd()
    try:
        os.chdir(workdir)
        d = visu_ramses.load_snapshot(snap_idx)["data"]
    finally:
        os.chdir(orig)
    n = 2 ** level
    ix = np.clip(np.floor(d["x"] * n).astype(int), 0, n - 1)
    iy = np.clip(np.floor(d["y"] * n).astype(int), 0, n - 1)
    out = {}
    for k in ("density", "pressure"):
        arr = np.empty((n, n), dtype=np.float64)
        arr[iy, ix] = d[k]
        out[k] = arr
    for k in sorted(d.keys()):
        if k.startswith("scalar_"):
            arr = np.empty((n, n), dtype=np.float64)
            arr[iy, ix] = d[k]
            out["scalar"] = arr
            break
    return out


def run_with_movie(exe, nml_text, level):
    workdir = tempfile.mkdtemp(prefix="ramses_mov_")
    try:
        with open(os.path.join(workdir, "run.nml"), "w") as f:
            f.write(nml_text)
        subprocess.run(
            [exe, "run.nml"],
            cwd=workdir,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            check=True,
        )
        g0 = load_uniform_2d(workdir, 1, level)
        g1 = load_uniform_2d(workdir, 2, level)
        map_files = sorted(glob.glob(os.path.join(workdir, "movie1", "dens_*.map")))
        frames = [read_ramses_map(p) for p in map_files]
        return g0, g1, frames
    finally:
        shutil.rmtree(workdir, ignore_errors=True)


def encode_3way_movie(all_frames, names, title, vmin, vmax, out_mp4, fps=15):
    nframes = min(len(all_frames[n]) for n in names)
    if nframes == 0:
        raise RuntimeError(f"No RAMSES movie frames found for {title}")
    framedir = tempfile.mkdtemp(prefix="ramses_png_")
    try:
        for idx in range(nframes):
            fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.8), constrained_layout=True)
            t_val = all_frames[names[0]][idx][0]
            for col, name in enumerate(names):
                _, arr = all_frames[name][idx]
                im = axes[col].imshow(
                    np.log10(np.clip(arr, 10 ** vmin, 10 ** vmax)),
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
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            check=True,
        )
        print(f"Wrote {out_mp4} ({nframes} frames)")
    finally:
        shutil.rmtree(framedir, ignore_errors=True)


def plot_clump_3way_slice(runs, names, out_png):
    fig = plt.figure(figsize=(11.0, 6.8), constrained_layout=True)
    gs = fig.add_gridspec(2, 3, height_ratios=[1.15, 1.0])
    for col, name in enumerate(names):
        ax = fig.add_subplot(gs[0, col])
        rho = runs[name]["g1"]["density"]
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

    # 1D slice through y = 0.5
    n = runs[names[0]]["g0"]["density"].shape[0]
    x = (np.arange(n) + 0.5) / n
    mid = n // 2

    ax_rho = fig.add_subplot(gs[1, 0:2])
    ax_rho.plot(x, runs[names[0]]["g0"]["density"][mid], "k--", lw=1.4, label="Exact (t=0)")
    for name in names:
        ax_rho.plot(x, runs[name]["g1"]["density"][mid], lw=1.8, label=name)
    ax_rho.set_xlim(0.2, 0.8)
    ax_rho.set_xlabel("x (slice at y = 0.5)")
    ax_rho.set_ylabel("Density")
    ax_rho.set_title("1D Density Cross-Section Through Clump Center")
    ax_rho.grid(alpha=0.3)
    ax_rho.legend(fontsize=8.5)

    ax_z = fig.add_subplot(gs[1, 2])
    ax_z.plot(x, runs[names[0]]["g0"]["scalar"][mid], "k--", lw=1.4, label="Exact")
    for name in names:
        ax_z.plot(x, runs[name]["g1"]["scalar"][mid], lw=1.8, label=name)
    ax_z.set_xlim(0.2, 0.8)
    ax_z.set_xlabel("x (slice at y = 0.5)")
    ax_z.set_ylabel("Passive Scalar Z")
    ax_z.set_title("1D Passive Scalar Slice")
    ax_z.grid(alpha=0.3)

    fig.suptitle("2D Oblique Cold-Clump Advection (64x64, chi=100, M_hot=2.0)", fontsize=12)
    fig.savefig(out_png, dpi=150)
    plt.close(fig)
    print(f"Wrote {out_png}")


def plot_cloudwind_3way_final(runs, names, out_png):
    fig, axes = plt.subplots(2, 3, figsize=(10.8, 6.8), constrained_layout=True)
    for col, name in enumerate(names):
        rho = runs[name]["g1"]["density"]
        z = runs[name]["g1"]["scalar"]
        im0 = axes[0, col].imshow(
            np.log10(np.clip(rho, 0.5, 20.0)),
            origin="lower", extent=[0, 1, 0, 1], vmin=0.0, vmax=1.15, cmap="inferno",
        )
        axes[0, col].set_title(name, fontsize=11)
        axes[0, col].set_xticks([])
        axes[0, col].set_yticks([])
        if col == 0:
            axes[0, col].set_ylabel(r"$\log_{10}(\rho)$")

        im1 = axes[1, col].imshow(
            z, origin="lower", extent=[0, 1, 0, 1], vmin=0.0, vmax=1.0, cmap="viridis",
        )
        axes[1, col].set_xticks([])
        axes[1, col].set_yticks([])
        if col == 0:
            axes[1, col].set_ylabel("Passive Scalar Z")

    fig.colorbar(im0, ax=axes[0, :], fraction=0.02, pad=0.01, label=r"$\log_{10}(\rho)$")
    fig.colorbar(im1, ax=axes[1, :], fraction=0.02, pad=0.01, label="Z")
    fig.suptitle("2D Subsonic Cloud-Wind Interaction (128x128, chi=10, M_hot=0.2, t=3.5)", fontsize=12)
    fig.savefig(out_png, dpi=150)
    plt.close(fig)
    print(f"Wrote {out_png}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe2d", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    names = [n for n, _ in THREE_WAY]

    # 1. 2D Clump Advection movie + 1D slice figure
    clump_runs = {}
    clump_frames = {}
    for name, cfg in THREE_WAY:
        g0, g1, frames = run_with_movie(args.exe2d, make_clump_movie_nml(cfg, nframes=60), level=6)
        clump_runs[name] = dict(g0=g0, g1=g1)
        clump_frames[name] = frames
        print(f"Clump {name}: loaded {len(frames)} movie frames")
    encode_3way_movie(
        clump_frames, names,
        "2D Oblique Cold-Clump Advection (64x64, chi=100, M_hot=2.0)",
        vmin=0.0, vmax=2.0,
        out_mp4=os.path.join(args.outdir, "clump_advect_3way.mp4"),
        fps=15,
    )
    plot_clump_3way_slice(clump_runs, names, os.path.join(args.outdir, "clump_advect_3way_slice.png"))

    # 2. 2D Subsonic Cloud-Wind movie + final figure (128^2)
    cw_runs = {}
    cw_frames = {}
    for name, cfg in THREE_WAY:
        g0, g1, frames = run_with_movie(args.exe2d, make_cloudwind_movie_nml(cfg, nframes=60), level=7)
        cw_runs[name] = dict(g0=g0, g1=g1)
        cw_frames[name] = frames
        print(f"Cloud-Wind {name}: loaded {len(frames)} movie frames")
    encode_3way_movie(
        cw_frames, names,
        "2D Subsonic Cloud-Wind Interaction (128x128, chi=10, M_hot=0.2)",
        vmin=0.0, vmax=1.15,
        out_mp4=os.path.join(args.outdir, "cloudwind_3way.mp4"),
        fps=15,
    )
    plot_cloudwind_3way_final(cw_runs, names, os.path.join(args.outdir, "cloudwind_3way_final.png"))


if __name__ == "__main__":
    main()
