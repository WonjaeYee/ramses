#!/usr/bin/env python3
"""
Head-to-head comparison of:
  - moncen + HLLC/HLLD
  - 1D THINC-2st + TT + CL + LHLLC/LHLLD
  - 2D/3D THINC/QQ + TT + CL + LHLLC/LHLLD

Tests 2D oblique hydro clump (+ 60-frame RAMSES movie), 2D magnetized clump,
and 3D oblique hydro clump, reporting diffusion metrics, circular symmetry,
conservation, div(B), and runtime.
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


def fbool(v):
    return ".true." if v else ".false."


def read_ramses_map(path):
    with open(path, "rb") as f:
        rec1 = struct.unpack("<i", f.read(4))[0]
        t, *_ = struct.unpack("<4d", f.read(rec1))
        f.read(4)
        rec2 = struct.unpack("<i", f.read(4))[0]
        nw, nh = struct.unpack("<2i", f.read(rec2))
        f.read(4)
        rec3 = struct.unpack("<i", f.read(4))[0]
        data = np.frombuffer(f.read(rec3), dtype="<f4").reshape((nh, nw), order="F")
    return t, data.T


def make_nml(ndim, cfg, level, mhd=False, nframes=0):
    v_mag = 2.0 * CS_HOT
    if ndim == 2:
        norm = math.sqrt(5.0)
        ux, uy, uz = 2.0 * v_mag / norm, 1.0 * v_mag / norm, 0.0
        tend = norm / v_mag
        ngridmax, cfl = 4000, 0.5
        geom = (
            f"x_center=0.5,0.5\ny_center=0.5,0.5\n"
            f"length_x=1.0,0.30\nlength_y=1.0,0.30\n"
            f"u_region={ux:.10e},{ux:.10e}\nv_region={uy:.10e},{uy:.10e}\n"
        )
        if mhd:
            bx = by = 1.0 / math.sqrt(2.0)
            geom += f"w_region=0.0,0.0\nA_region={bx:.10e},{bx:.10e}\nB_region={by:.10e},{by:.10e}\nC_region=0.0,0.0\n"
    else:
        norm = math.sqrt(6.0)
        ux, uy, uz = 2.0 * v_mag / norm, 1.0 * v_mag / norm, 1.0 * v_mag / norm
        tend = norm / v_mag
        ngridmax, cfl = 12000, 0.4
        geom = (
            f"x_center=0.5,0.5\ny_center=0.5,0.5\nz_center=0.5,0.5\n"
            f"length_x=1.0,0.36\nlength_y=1.0,0.36\nlength_z=1.0,0.36\n"
            f"u_region={ux:.10e},{ux:.10e}\nv_region={uy:.10e},{uy:.10e}\nw_region={uz:.10e},{uz:.10e}\n"
        )
    mov = ""
    if nframes > 0:
        mov = f"""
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
    r2d = "riemann2d='hlld'\n" if mhd else ""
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
var_region(1,1)=0.0
var_region(2,1)=1.0
/

&OUTPUT_PARAMS
noutput=2
tout=0.0,{tend:.10e}
/
{mov}
&HYDRO_PARAMS
gamma={GAMMA:.12f}
courant_factor={cfl}
slope_type=2
scheme='muscl'
riemann='{cfg["riemann"]}'
{r2d}pressure_fix=.true.
thinc_bvd={fbool(cfg["thinc_bvd"])}
thinc_qq={fbool(cfg["thinc_qq"])}
thinc_beta={cfg["thinc_beta"]:.4f}
thinc_beta2={cfg["thinc_beta2"]:.4f}
thinc_only_contact=.true.
thinc_time_trace={fbool(cfg["thinc_time_trace"])}
char_limit={fbool(cfg["char_limit"])}
/
"""


def load_grid(d, ndim, level, mhd=False):
    n = 2 ** level
    ix = np.clip(np.floor(d["x"] * n).astype(int), 0, n - 1)
    iy = np.clip(np.floor(d["y"] * n).astype(int), 0, n - 1)
    if ndim == 2:
        shape, idx = (n, n), (iy, ix)
    else:
        iz = np.clip(np.floor(d["z"] * n).astype(int), 0, n - 1)
        shape, idx = (n, n, n), (iz, iy, ix)
    out = {}
    for k in ("density", "pressure"):
        arr = np.empty(shape, dtype=np.float64)
        arr[idx] = d[k]
        out[k] = arr
    for k in sorted(d.keys()):
        if k.startswith("scalar_"):
            arr = np.empty(shape, dtype=np.float64)
            arr[idx] = d[k]
            out["scalar"] = arr
            break
    if mhd:
        dx = 1.0 / n
        divb = np.zeros(shape, dtype=np.float64)
        for ax in ("x", "y"):
            bl = np.empty(shape); br = np.empty(shape)
            bl[idx] = d[f"B_{ax}_left"]; br[idx] = d[f"B_{ax}_right"]
            divb += (br - bl) / dx
        out["max_divB"] = float(np.max(np.abs(divb)))
    return out


def metrics(g0, g1):
    r0, p0, z0 = g0["density"], g0["pressure"], g0["scalar"]
    r1, p1, z1 = g1["density"], g1["pressure"], g1["scalar"]
    t0, t1 = p0 / r0, p1 / r1
    mc0 = float(np.sum(r0[t0 < 0.02]))
    mc1 = float(np.sum(r1[t1 < 0.02]))
    mm1 = float(np.sum(r1[(t1 >= 0.02) & (t1 <= 0.5)]))
    # Symmetry error: L1 difference between rho and its 180-deg rotation around center
    if r1.ndim == 2:
        r_rot = np.rot90(r1, 2)
    else:
        r_rot = r1[::-1, ::-1, ::-1]
    asym = float(np.mean(np.abs(r1 - r_rot)) / np.mean(r0))
    return dict(
        peak=float(np.max(r1) / np.max(r0)),
        cold=mc1 / mc0,
        mix=mm1 / mc0,
        z_l1=float(np.mean(np.abs(z1 - z0))),
        mix_cells=int(np.sum((z1 > 0.05) & (z1 < 0.95))),
        asym=asym,
        dm=abs(float(np.sum(r1)) - float(np.sum(r0))) / float(np.sum(r0)),
        divB=g1.get("max_divB", 0.0),
    )


def run_one(exe, nml, ndim, level, mhd=False, movie=False):
    wd = tempfile.mkdtemp(prefix="ramses_qq_")
    try:
        with open(os.path.join(wd, "run.nml"), "w") as f:
            f.write(nml)
        t0 = time.time()
        subprocess.run([exe, "run.nml"], cwd=wd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, check=True)
        dt = time.time() - t0
        orig = os.getcwd()
        try:
            os.chdir(wd)
            s0 = visu_ramses.load_snapshot(1)["data"]
            s1 = visu_ramses.load_snapshot(2)["data"]
        finally:
            os.chdir(orig)
        g0 = load_grid(s0, ndim, level, mhd=mhd)
        g1 = load_grid(s1, ndim, level, mhd=mhd)
        frames = [read_ramses_map(p) for p in sorted(glob.glob(os.path.join(wd, "movie1", "dens_*.map")))] if movie else []
        return g0, g1, frames, dt
    finally:
        shutil.rmtree(wd, ignore_errors=True)


def plot_3way_slice(runs, names, title, out_png):
    fig = plt.figure(figsize=(11.0, 6.8), constrained_layout=True)
    gs = fig.add_gridspec(2, 3, height_ratios=[1.15, 1.0])
    for col, name in enumerate(names):
        ax = fig.add_subplot(gs[0, col])
        rho = runs[name]["g1"]["density"]
        if rho.ndim == 3:
            rho = rho[rho.shape[0] // 2]
        im = ax.imshow(np.log10(np.clip(rho, 0.5, 200.0)), origin="lower", extent=[0, 1, 0, 1], vmin=0.0, vmax=2.0, cmap="inferno")
        ax.axhline(0.5, color="cyan", ls="--", lw=0.8, alpha=0.8)
        m = runs[name]["m"]
        ax.set_title(f"{name}\ncold={m['cold']:.2f}, asym={m['asym']:.4f}", fontsize=10)
        ax.set_xticks([]); ax.set_yticks([])
        if col == 0:
            ax.set_ylabel(r"$\log_{10}(\rho)$")
    fig.colorbar(im, ax=fig.axes[:3], fraction=0.02, pad=0.01, label=r"$\log_{10}(\rho)$")

    ref_r = runs[names[0]]["g0"]["density"]
    ref_z = runs[names[0]]["g0"]["scalar"]
    if ref_r.ndim == 3:
        ref_r, ref_z = ref_r[ref_r.shape[0] // 2], ref_z[ref_z.shape[0] // 2]
    n = ref_r.shape[0]; x = (np.arange(n) + 0.5) / n; mid = n // 2

    ax1 = fig.add_subplot(gs[1, 0:2])
    ax1.plot(x, ref_r[mid], "k--", lw=1.4, label="Exact (t=0)")
    for name in names:
        r1 = runs[name]["g1"]["density"]
        if r1.ndim == 3:
            r1 = r1[r1.shape[0] // 2]
        ax1.plot(x, r1[mid], lw=1.8, label=name)
    ax1.set_xlim(0.18, 0.82); ax1.set_xlabel("x"); ax1.set_ylabel("Density")
    ax1.set_title("1D Density Cross-Section"); ax1.grid(alpha=0.3); ax1.legend(fontsize=8.5)

    ax2 = fig.add_subplot(gs[1, 2])
    ax2.plot(x, ref_z[mid], "k--", lw=1.4, label="Exact")
    for name in names:
        z1 = runs[name]["g1"]["scalar"]
        if z1.ndim == 3:
            z1 = z1[z1.shape[0] // 2]
        ax2.plot(x, z1[mid], lw=1.8, label=name)
    ax2.set_xlim(0.18, 0.82); ax2.set_xlabel("x"); ax2.set_ylabel("Passive Scalar Z")
    ax2.set_title("1D Passive Scalar Slice"); ax2.grid(alpha=0.3)

    fig.suptitle(title, fontsize=12)
    fig.savefig(out_png, dpi=150)
    plt.close(fig)
    print(f"Wrote {out_png}")


def encode_movie(all_frames, names, title, out_mp4):
    nf = min(len(all_frames[n]) for n in names)
    fd = tempfile.mkdtemp(prefix="ramses_qqpng_")
    try:
        for i in range(nf):
            fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.8), constrained_layout=True)
            tv = all_frames[names[0]][i][0]
            for c, name in enumerate(names):
                _, arr = all_frames[name][i]
                im = axes[c].imshow(np.log10(np.clip(arr, 1.0, 100.0)), origin="lower", extent=[0, 1, 0, 1], vmin=0.0, vmax=2.0, cmap="inferno")
                axes[c].set_title(name, fontsize=10.5); axes[c].set_xticks([]); axes[c].set_yticks([])
            fig.colorbar(im, ax=axes, fraction=0.02, pad=0.01, label=r"$\log_{10}(\rho)$")
            fig.suptitle(f"{title}   (t = {tv:.3f})", fontsize=12)
            fig.savefig(os.path.join(fd, f"frame_{i:04d}.png"), dpi=120)
            plt.close(fig)
        subprocess.run(
            ["ffmpeg", "-y", "-framerate", "15", "-i", os.path.join(fd, "frame_%04d.png"),
             "-vf", "pad=ceil(iw/2)*2:ceil(ih/2)*2", "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "20", out_mp4],
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=True,
        )
        print(f"Wrote {out_mp4} ({nf} frames)")
    finally:
        shutil.rmtree(fd, ignore_errors=True)


def print_tbl(label, runs, show_divb=False):
    print(f"\n=== {label} ===")
    extra = f" {'max|divB|':>10}" if show_divb else ""
    hdr = f"{'Config':<22} {'PeakRho':>7} {'ColdM':>7} {'MixM':>7} {'Z_L1':>8} {'Asym':>8} {'MixCell':>7}{extra} {'dM/M':>9} {'Time':>6}"
    print(hdr); print("-" * len(hdr))
    for name, e in runs.items():
        m = e["m"]
        ex = f" {m['divB']:10.2e}" if show_divb else ""
        print(f"{name:<22} {m['peak']:7.3f} {m['cold']:7.3f} {m['mix']:7.3f} {m['z_l1']:8.4f} {m['asym']:8.4f} {m['mix_cells']:7d}{ex} {m['dm']:9.2e} {e['dt']:5.1f}s")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe2d", required=True)
    ap.add_argument("--exe3d", required=True)
    ap.add_argument("--exemhd2d", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    hydro_cfgs = [
        ("moncen + HLLC",        dict(riemann="hllc",  thinc_bvd=False, thinc_qq=False, thinc_beta=1.1, thinc_beta2=0.0, thinc_time_trace=False, char_limit=False)),
        ("1D THINC-2st + LHLLC", dict(riemann="lhllc", thinc_bvd=True,  thinc_qq=False, thinc_beta=1.1, thinc_beta2=1.6, thinc_time_trace=True,  char_limit=True)),
        ("THINC/QQ + LHLLC",     dict(riemann="lhllc", thinc_bvd=True,  thinc_qq=True,  thinc_beta=1.1, thinc_beta2=1.6, thinc_time_trace=True,  char_limit=True)),
    ]
    names_h = [n for n, _ in hydro_cfgs]

    # 1. 2D Hydro Oblique Clump + Movie
    r2, f2 = {}, {}
    for name, cfg in hydro_cfgs:
        g0, g1, fr, dt = run_one(args.exe2d, make_nml(2, cfg, 6, mhd=False, nframes=60), 2, 6, mhd=False, movie=True)
        r2[name] = dict(g0=g0, g1=g1, m=metrics(g0, g1), dt=dt); f2[name] = fr
    print_tbl("2D Hydro Oblique Clump (64^2, chi=100, M_hot=2.0)", r2)
    encode_movie(f2, names_h, "2D Oblique Clump: moncen vs 1D THINC vs THINC/QQ", os.path.join(args.outdir, "clump_qq_3way.mp4"))
    plot_3way_slice(r2, names_h, "2D Oblique Clump: moncen vs 1D THINC vs THINC/QQ (64x64)", os.path.join(args.outdir, "clump_qq_3way_slice.png"))

    # 2. 2D MHD Oblique Clump (divB check)
    mhd_cfgs = [
        ("moncen + HLLD",        dict(riemann="hlld",  thinc_bvd=False, thinc_qq=False, thinc_beta=1.1, thinc_beta2=0.0, thinc_time_trace=False, char_limit=False)),
        ("1D THINC-2st + LHLLD", dict(riemann="lhlld", thinc_bvd=True,  thinc_qq=False, thinc_beta=1.1, thinc_beta2=1.6, thinc_time_trace=True,  char_limit=True)),
        ("THINC/QQ + LHLLD",     dict(riemann="lhlld", thinc_bvd=True,  thinc_qq=True,  thinc_beta=1.1, thinc_beta2=1.6, thinc_time_trace=True,  char_limit=True)),
    ]
    rm2 = {}
    for name, cfg in mhd_cfgs:
        g0, g1, _, dt = run_one(args.exemhd2d, make_nml(2, cfg, 6, mhd=True, nframes=0), 2, 6, mhd=True, movie=False)
        rm2[name] = dict(g0=g0, g1=g1, m=metrics(g0, g1), dt=dt)
    print_tbl("2D MHD Oblique Clump (64^2, chi=100, beta=2, M_hot=2.0)", rm2, show_divb=True)

    # 3. 3D Hydro Oblique Clump (32^3)
    r3 = {}
    for name, cfg in hydro_cfgs:
        g0, g1, _, dt = run_one(args.exe3d, make_nml(3, cfg, 5, mhd=False, nframes=0), 3, 5, mhd=False, movie=False)
        r3[name] = dict(g0=g0, g1=g1, m=metrics(g0, g1), dt=dt)
    print_tbl("3D Hydro Oblique Clump (32^3, chi=100, M_hot=2.0)", r3)
    plot_3way_slice(r3, names_h, "3D Oblique Clump: moncen vs 1D THINC vs THINC/QQ (32^3 midplane)", os.path.join(args.outdir, "clump_qq_3d.png"))


if __name__ == "__main__":
    main()
