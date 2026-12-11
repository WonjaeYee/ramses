#!/usr/bin/env python3
"""Make a movie of the RAMSES on-the-fly movie frames of a tests/sink_cell run.

    python3 movie.py <run dir> [--var dens] [--fps 12] [--vmin LOG] [--vmax LOG]

Reads <run dir>/movie1/<var>_NNNNN.map (written with &MOVIE_PARAMS movie=.true.) and
the sink positions written alongside (movie1/sink_NNNNN.txt), and writes
<run dir>/movie_<var>.mp4 plus the PNG frames in <run dir>/movie1/png_<var>/.

Density is shown as log10 rho [g/cm^3] (mass-weighted mean along the projection axis
over the slab deltaz_frame). Each sink is drawn as a circle of radius r_acc =
ir_cloud * dx(nlevelmax_sink), labelled with its id; a sink born since the previous
frame is drawn in a different colour. The title gives t, t/t_ff (if the run's
sinktest_ic.txt, or that of the run the restart links to, is found) and the number of
sinks. The colour range is fixed over the movie (1st-99.9th percentile of all frames
unless given).
"""
import argparse
import glob
import os
import re
import subprocess
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle


def read_map(fname):
    with open(fname, "rb") as f:
        def rec(dtype):
            n = np.fromfile(f, np.int32, 1)[0]
            a = np.fromfile(f, dtype, n // np.dtype(dtype).itemsize)
            f.read(4)
            return a
        t, delx, dely, delz = rec(np.float64)
        nw, nh = rec(np.int32)
        data = rec(np.float32).reshape((nh, nw))  # Fortran data_frame(nw,nh): [j=y, i=x]
    return t, delx, dely, data


def read_sinks(fname):
    if not os.path.exists(fname):
        return np.zeros((0, 5))
    rows = []
    with open(fname) as f:
        for line in f:
            if line.lstrip().startswith("#") or not line.strip():
                continue
            v = line.replace(",", " ").split()
            rows.append([float(v[0]), float(v[1]), float(v[2]), float(v[3]), float(v[4])])
    return np.array(rows).reshape(-1, 5)  # id, m, x, y, z


def nml_value(text, key, default=None):
    m = re.search(r"^\s*" + key + r"\s*=\s*([^\s!,/]+)", text, re.M | re.I)
    if not m:
        return default
    s = m.group(1).replace("d", "e").replace("D", "e")
    if "*" in s:
        s = s.split("*")[1]
    return float(s)


def find_tff(run):
    cands = [os.path.join(run, "sinktest_ic.txt")]
    for o in sorted(glob.glob(os.path.join(run, "output_*"))):
        if os.path.islink(o):
            cands.append(os.path.join(os.path.dirname(os.path.realpath(o)), "sinktest_ic.txt"))
    for c in cands:
        if os.path.exists(c):
            kv = {}
            for line in open(c):
                p = line.split()
                if len(p) >= 2 and not p[0].startswith("#"):
                    kv[p[0]] = p[1:]
            if kv.get("profile", [""])[0] == "boss_bodenheimer":
                rho0 = float(kv["rho_edge"][0])
                return np.sqrt(3 * np.pi / (32 * rho0))
            if "rho_c" in kv and float(kv["rho_c"][0]) > 0:
                return np.sqrt(3 * np.pi / (32 * float(kv["rho_c"][0])))
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("--var", default="dens")
    ap.add_argument("--movie", type=int, default=1, help="projection index (movieN directory)")
    ap.add_argument("--fps", type=int, default=12)
    ap.add_argument("--vmin", type=float)
    ap.add_argument("--vmax", type=float)
    a = ap.parse_args()
    run = os.path.abspath(a.run)

    nmls = [f for f in glob.glob(os.path.join(run, "*.nml"))]
    text = open(nmls[0]).read() if nmls else ""
    boxlen = nml_value(text, "boxlen", 1.0)
    udens = nml_value(text, "units_density", 1.0)
    lmax_sink = nml_value(text, "nlevelmax_sink", nml_value(text, "levelmax", 10))
    ir_cloud = nml_value(text, "ir_cloud", 4)
    xc = nml_value(text, "xcentre_frame", 0.0) or boxlen / 2
    yc = nml_value(text, "ycentre_frame", 0.0) or boxlen / 2
    r_acc = ir_cloud * boxlen / 2 ** lmax_sink
    tff = find_tff(run)

    maps = sorted(glob.glob(os.path.join(run, "movie%d" % a.movie, a.var + "_*.map")))
    if not maps:
        sys.exit("no movie1/%s_*.map in %s" % (a.var, run))
    frames = [read_map(m) for m in maps]
    conv = udens if a.var == "dens" else 1.0
    allv = np.concatenate([np.log10(np.maximum(f[3], 1e-300) * conv).ravel() for f in frames])
    vmin = a.vmin if a.vmin is not None else np.percentile(allv, 1)
    vmax = a.vmax if a.vmax is not None else np.percentile(allv, 99.9)

    pngdir = os.path.join(run, "movie%d" % a.movie, "png_" + a.var)
    os.makedirs(pngdir, exist_ok=True)
    for f in glob.glob(os.path.join(pngdir, "*.png")):
        os.remove(f)
    seen = set()
    for k, (mfile, (t, delx, dely, data)) in enumerate(zip(maps, frames)):
        num = re.search(r"_(\d+)\.map$", mfile).group(1)
        sinks = read_sinks(os.path.join(run, "movie1", "sink_%s.txt" % num))
        ext = [xc - delx / 2, xc + delx / 2, yc - dely / 2, yc + dely / 2]
        fig, ax = plt.subplots(figsize=(7.0, 6.0), dpi=120)
        fig.subplots_adjust(left=0.12, right=0.86, bottom=0.1, top=0.92)
        im = ax.imshow(np.log10(np.maximum(data, 1e-300) * conv), origin="lower", extent=ext,
                       cmap="magma", vmin=vmin, vmax=vmax, interpolation="nearest")
        cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
        cb.set_label(r"log$_{10}\,\rho$ [g cm$^{-3}$]" if a.var == "dens" else a.var)
        for s in sinks:
            sid = int(s[0])
            new = sid not in seen
            col = "#4fc3f7" if new else "white"
            ax.add_patch(Circle((s[2], s[3]), r_acc, fill=False, ec=col, lw=1.2))
            ax.text(s[2] + 1.2 * r_acc, s[3] + 1.2 * r_acc, str(sid), color=col, fontsize=7)
            seen.add(sid)
        ax.set_xlim(ext[0], ext[1]); ax.set_ylim(ext[2], ext[3])
        ax.set_xlabel("x [code length]"); ax.set_ylabel("y [code length]")
        title = "t = %.4e" % t
        if tff:
            title += "  (%.3f t$_{ff}$)" % (t / tff)
        title += "   sinks: %d" % len(sinks)
        ax.set_title(title, fontsize=10)
        fig.text(0.01, 0.01, os.path.basename(run) + "   circles: r_acc; blue = born since previous frame",
                 fontsize=7, color="0.3")
        fig.savefig(os.path.join(pngdir, "f_%05d.png" % k))
        plt.close(fig)

    out = os.path.join(run, ("movie%d_%s.mp4" % (a.movie, a.var)) if a.movie > 1 else ("movie_%s.mp4" % a.var))
    cmd = ["ffmpeg", "-y", "-loglevel", "error", "-framerate", str(a.fps), "-i",
           os.path.join(pngdir, "f_%05d.png"), "-vf", "pad=ceil(iw/2)*2:ceil(ih/2)*2",
           "-pix_fmt", "yuv420p", "-vcodec", "libx264", out]
    subprocess.run(cmd, check=True)
    print("wrote", out, "(%d frames, log10 range %.2f..%.2f)" % (len(maps), vmin, vmax))


if __name__ == "__main__":
    main()
