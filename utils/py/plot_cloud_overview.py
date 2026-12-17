#!/usr/bin/env python3
"""
Fast, low-memory RAMSES 3D cloud overview script:
  - Streams 1 CPU file at a time (fseek-skips unneeded variables & ghost zones)
  - Produces a 4-panel figure:
      1) Column density projection log10(N_H [cm^-2]) along z
      2) Mass-weighted temperature projection log10(T/mu [K]) along z
      3) Midplane slice of log10(n_H [cm^-3]) at z = boxlen/2
      4) Mass-weighted 2D phase diagram: log10(n_H [cm^-3]) vs log10(T/mu [K])

Usage:
    python3 plot_cloud_overview.py output_00003 [-o overview_00003.png] [--npix 512] [--nproc 4]
"""
import argparse
import os
import struct
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

M_H = 1.6735575e-24   # g
K_B = 1.380649e-16    # erg/K
M_SUN = 1.98847e33    # g
X_H_DEFAULT = 0.7383  # default hydrogen mass fraction if scalar not read


def read_rec(f, dtype=None):
    hdr = f.read(4)
    if len(hdr) < 4:
        raise EOFError("Unexpected EOF reading Fortran record header")
    nbytes = struct.unpack("<i", hdr)[0]
    raw = f.read(nbytes)
    f.seek(4, os.SEEK_CUR)
    if dtype is None:
        return raw
    return np.frombuffer(raw, dtype=dtype)


def skip_rec(f, n=1):
    for _ in range(n):
        hdr = f.read(4)
        if len(hdr) < 4:
            raise EOFError("Unexpected EOF skipping Fortran record")
        nbytes = struct.unpack("<i", hdr)[0]
        f.seek(nbytes + 4, os.SEEK_CUR)


def parse_info(outdir, outnum):
    info_path = os.path.join(outdir, f"info_{outnum:05d}.txt")
    if not os.path.exists(info_path):
        info_path = os.path.join(outdir, "group_00001", f"info_{outnum:05d}.txt")
    info = {}
    with open(info_path) as f:
        for line in f:
            if "=" in line:
                k, v = line.split("=", 1)
                k = k.strip()
                v = v.strip()
                try:
                    info[k] = int(v) if k in ("ncpu", "ndim", "levelmin", "levelmax", "ngridmax", "nstep_coarse") else float(v)
                except ValueError:
                    info[k] = v
    return info


def parse_hydro_descriptor(outdir):
    desc_path = os.path.join(outdir, "hydro_file_descriptor.txt")
    if not os.path.exists(desc_path):
        desc_path = os.path.join(outdir, "group_00001", "hydro_file_descriptor.txt")
    idx_rho, idx_p = None, None
    with open(desc_path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#") or s.startswith("version") or s.startswith("nvar"):
                continue
            parts = [p.strip() for p in s.split(",")]
            if len(parts) >= 2:
                try:
                    iv = int(parts[0]) - 1
                except ValueError:
                    continue
                name = parts[1].lower()
                if name == "density":
                    idx_rho = iv
                elif name in ("thermal_pressure", "pressure"):
                    idx_p = iv
    if idx_rho is None or idx_p is None:
        raise RuntimeError(f"Could not find density/thermal_pressure in {desc_path} (got {idx_rho}, {idx_p})")
    return idx_rho, idx_p


def find_cpu_file(outdir, prefix, outnum, icpu):
    direct = os.path.join(outdir, f"{prefix}_{outnum:05d}.out{icpu:05d}")
    if os.path.exists(direct):
        return direct
    # Check group_XXXXX subdirectories (IOGROUPSIZEREP > 0)
    for entry in os.listdir(outdir):
        if entry.startswith("group_"):
            cand = os.path.join(outdir, entry, f"{prefix}_{outnum:05d}.out{icpu:05d}")
            if os.path.exists(cand):
                return cand
    raise FileNotFoundError(f"Cannot locate {prefix}_{outnum:05d}.out{icpu:05d} in {outdir}")


def process_chunk(args):
    outdir, outnum, cpu_ids, idx_rho, idx_p, info, npix, nh_edges, t_edges, x_h = args
    boxlen = info["boxlen"]
    unit_l = info["unit_l"]
    unit_d = info["unit_d"]
    unit_t = info["unit_t"]
    unit_v2 = (unit_l / unit_t) ** 2
    t2_factor = unit_v2 * (M_H / K_B)  # P/rho * t2_factor = T/mu [K]
    nh_factor = unit_d * x_h / M_H     # rho * nh_factor = n_H [cm^-3]
    mass_factor = unit_d * (unit_l ** 3) / M_SUN  # rho * dx^3 * mass_factor = M [M_sun]
    col_factor = nh_factor * unit_l    # rho * dx * col_factor = N_H [cm^-2]

    col_map = np.zeros((npix, npix), dtype=np.float64)
    tnum_map = np.zeros((npix, npix), dtype=np.float64)
    tden_map = np.zeros((npix, npix), dtype=np.float64)
    slice_map = np.zeros((npix, npix), dtype=np.float64)
    slice_w = np.zeros((npix, npix), dtype=np.float64)
    hist2d = np.zeros((len(nh_edges) - 1, len(t_edges) - 1), dtype=np.float64)
    n_leaf_total = 0

    z_mid = 0.5 * boxlen
    cell_offsets = np.array([
        [-0.5, -0.5, -0.5],
        [+0.5, -0.5, -0.5],
        [-0.5, +0.5, -0.5],
        [+0.5, +0.5, -0.5],
        [-0.5, -0.5, +0.5],
        [+0.5, -0.5, +0.5],
        [-0.5, +0.5, +0.5],
        [+0.5, +0.5, +0.5],
    ], dtype=np.float64)

    for icpu in cpu_ids:
        amr_path = find_cpu_file(outdir, "amr", outnum, icpu)
        hyd_path = find_cpu_file(outdir, "hydro", outnum, icpu)
        with open(amr_path, "rb") as fa, open(hyd_path, "rb") as fh:
            ncpu = int(read_rec(fa, "<i4")[0])
            ndim = int(read_rec(fa, "<i4")[0])
            nx, ny, nz = read_rec(fa, "<i4")
            nlevelmax = int(read_rec(fa, "<i4")[0])
            _ngridmax = int(read_rec(fa, "<i4")[0])
            nboundary = int(read_rec(fa, "<i4")[0])
            _ngrid_cur = int(read_rec(fa, "<i4")[0])
            _boxlen = float(read_rec(fa, "<f8")[0])
            skip_rec(fa, 11)  # noutput..mass_sph (11 records)
            skip_rec(fa, 2)   # headl, taill
            numbl = read_rec(fa, "<i4").reshape((nlevelmax, ncpu))
            skip_rec(fa, 1)   # numbtot
            if nboundary > 0:
                skip_rec(fa, 2)  # headb, tailb
                numbb = read_rec(fa, "<i4").reshape((nlevelmax, nboundary))
            else:
                numbb = None
            skip_rec(fa, 1)   # headf..used_mem_tot
            ordering = read_rec(fa).decode("ascii", errors="ignore").strip()
            skip_rec(fa, 5 if ordering.startswith("bisection") else 1)
            skip_rec(fa, 3)   # coarse son, flag1, cpu_map

            # Hydro header
            _ncpu_h = int(read_rec(fh, "<i4")[0])
            nvar_h = int(read_rec(fh, "<i4")[0])
            _ndim_h = int(read_rec(fh, "<i4")[0])
            _nlev_h = int(read_rec(fh, "<i4")[0])
            _nbnd_h = int(read_rec(fh, "<i4")[0])
            _gamma_h = float(read_rec(fh, "<f8")[0])

            twotondim = 1 << ndim
            amr_skip_per_bound = 3 + ndim + 1 + 2 * ndim + 3 * twotondim
            xbound = np.array([int(nx / 2), int(ny / 2), int(nz / 2)], dtype=np.float64)

            for ilevel in range(1, nlevelmax + 1):
                dx_code = boxlen * (0.5 ** ilevel)
                dvol = dx_code ** 3
                for ibound in range(1, ncpu + nboundary + 1):
                    ncache = int(numbl[ilevel - 1, ibound - 1]) if ibound <= ncpu else int(numbb[ilevel - 1, ibound - ncpu - 1])
                    # Hydro always writes ilevel and ncache records
                    _lev_h = int(read_rec(fh, "<i4")[0])
                    ncache_h = int(read_rec(fh, "<i4")[0])
                    if ncache == 0:
                        continue
                    if ibound != icpu:
                        skip_rec(fa, amr_skip_per_bound)
                        skip_rec(fh, twotondim * nvar_h)
                        continue

                    # Read owned grids
                    skip_rec(fa, 3)  # ind_grid, next, prev
                    xg = np.empty((ncache, ndim), dtype=np.float64)
                    for idim in range(ndim):
                        xg[:, idim] = read_rec(fa, "<f8")
                    skip_rec(fa, 1 + 2 * ndim)  # father, nbor
                    sons = np.empty((twotondim, ncache), dtype=np.int32)
                    for ind in range(twotondim):
                        sons[ind, :] = read_rec(fa, "<i4")
                    skip_rec(fa, 2 * twotondim)  # cpu_map, flag1

                    # Read only density & thermal pressure from hydro
                    for ind in range(twotondim):
                        rho = None
                        pres = None
                        for ivar in range(nvar_h):
                            if ivar == idx_rho:
                                rho = read_rec(fh, "<f8")
                            elif ivar == idx_p:
                                pres = read_rec(fh, "<f8")
                            else:
                                skip_rec(fh, 1)

                        leaf = (sons[ind, :] == 0)
                        if not np.any(leaf):
                            continue
                        n_leaf_total += int(np.count_nonzero(leaf))

                        r_l = np.maximum(rho[leaf], 1e-30)
                        p_l = np.maximum(pres[leaf], 1e-30)
                        nh = r_l * nh_factor
                        t_mu = (p_l / r_l) * t2_factor
                        mass = r_l * dvol * mass_factor

                        # 2D phase diagram (mass-weighted)
                        h, _, _ = np.histogram2d(
                            np.log10(nh), np.log10(t_mu),
                            bins=(nh_edges, t_edges), weights=mass
                        )
                        hist2d += h

                        # Cell coordinates in [0, boxlen]
                        xc = (xg[leaf, 0] - xbound[0]) * boxlen + cell_offsets[ind, 0] * dx_code
                        yc = (xg[leaf, 1] - xbound[1]) * boxlen + cell_offsets[ind, 1] * dx_code
                        zc = (xg[leaf, 2] - xbound[2]) * boxlen + cell_offsets[ind, 2] * dx_code

                        # Deposit onto 2D maps (covers multiple pixels if cell > pixel)
                        pix_dx = boxlen / npix
                        x0 = np.clip(np.floor((xc - 0.5 * dx_code) / pix_dx + 1e-9).astype(np.int32), 0, npix - 1)
                        x1 = np.clip(np.ceil((xc + 0.5 * dx_code) / pix_dx - 1e-9).astype(np.int32), 1, npix)
                        y0 = np.clip(np.floor((yc - 0.5 * dx_code) / pix_dx + 1e-9).astype(np.int32), 0, npix - 1)
                        y1 = np.clip(np.ceil((yc + 0.5 * dx_code) / pix_dx - 1e-9).astype(np.int32), 1, npix)

                        # Fast path when cell <= pixel (levels >= log2(npix))
                        if dx_code <= pix_dx * 1.001:
                            ix = np.clip((xc / pix_dx).astype(np.int32), 0, npix - 1)
                            iy = np.clip((yc / pix_dx).astype(np.int32), 0, npix - 1)
                            area_frac = (dx_code / pix_dx) ** 2
                            col_w = r_l * dx_code * col_factor * area_frac
                            np.add.at(col_map, (iy, ix), col_w)
                            np.add.at(tnum_map, (iy, ix), col_w * t_mu)
                            np.add.at(tden_map, (iy, ix), col_w)

                            in_sl = np.abs(zc - z_mid) <= 0.5 * dx_code
                            if np.any(in_sl):
                                np.add.at(slice_map, (iy[in_sl], ix[in_sl]), nh[in_sl] * area_frac)
                                np.add.at(slice_w, (iy[in_sl], ix[in_sl]), area_frac)
                        else:
                            # Coarse cells spanning multiple pixels
                            col_c = r_l * dx_code * col_factor
                            in_sl = np.abs(zc - z_mid) <= 0.5 * dx_code
                            for m in range(len(r_l)):
                                ys = slice(y0[m], y1[m])
                                xs = slice(x0[m], x1[m])
                                col_map[ys, xs] += col_c[m]
                                tnum_map[ys, xs] += col_c[m] * t_mu[m]
                                tden_map[ys, xs] += col_c[m]
                                if in_sl[m]:
                                    slice_map[ys, xs] += nh[m]
                                    slice_w[ys, xs] += 1.0

    return col_map, tnum_map, tden_map, slice_map, slice_w, hist2d, n_leaf_total


def main():
    ap = argparse.ArgumentParser(description="RAMSES 3D cloud maps + mass-weighted density-temperature phase diagram")
    ap.add_argument("outdir", help="Path to output_XXXXX directory")
    ap.add_argument("-o", "--out", default=None, help="Output PNG filename")
    ap.add_argument("--npix", type=int, default=512, help="Map resolution (default: 512)")
    ap.add_argument("--nproc", type=int, default=4, help="Parallel worker processes (default: 4)")
    ap.add_argument("--xh", type=float, default=X_H_DEFAULT, help="Hydrogen mass fraction (default: 0.7383)")
    args = ap.parse_args()

    outdir = args.outdir.rstrip("/")
    outnum = int(os.path.basename(outdir).split("_")[-1])
    out_png = args.out or f"cloud_overview_{outnum:05d}.png"

    t0 = time.time()
    info = parse_info(outdir, outnum)
    idx_rho, idx_p = parse_hydro_descriptor(outdir)
    ncpu = int(info["ncpu"])
    time_myr = info["time"] * info["unit_t"] / (3.1556926e13)
    print(f"Reading {outdir} (ncpu={ncpu}, levels={info['levelmin']}..{info['levelmax']}, t={time_myr:.3f} Myr)")

    nh_edges = np.linspace(-1.0, 8.0, 220)
    t_edges = np.linspace(0.5, 6.5, 220)

    chunks = [list(range(1, ncpu + 1))[i::args.nproc] for i in range(args.nproc)]
    chunks = [c for c in chunks if c]
    tasks = [(outdir, outnum, c, idx_rho, idx_p, info, args.npix, nh_edges, t_edges, args.xh) for c in chunks]

    col_map = np.zeros((args.npix, args.npix), dtype=np.float64)
    tnum_map = np.zeros((args.npix, args.npix), dtype=np.float64)
    tden_map = np.zeros((args.npix, args.npix), dtype=np.float64)
    slice_map = np.zeros((args.npix, args.npix), dtype=np.float64)
    slice_w = np.zeros((args.npix, args.npix), dtype=np.float64)
    hist2d = np.zeros((len(nh_edges) - 1, len(t_edges) - 1), dtype=np.float64)
    n_leaf = 0

    if len(tasks) == 1:
        res_list = [process_chunk(tasks[0])]
    else:
        with ProcessPoolExecutor(max_workers=len(tasks)) as ex:
            res_list = list(ex.map(process_chunk, tasks))

    for cm, tn, td, sm, sw, h, nl in res_list:
        col_map += cm
        tnum_map += tn
        tden_map += td
        slice_map += sm
        slice_w += sw
        hist2d += h
        n_leaf += nl

    t_proj = tnum_map / np.maximum(tden_map, 1e-30)
    nh_slice = slice_map / np.maximum(slice_w, 1e-30)
    tot_mass = float(np.sum(hist2d))
    print(f"Done in {time.time() - t0:.1f}s: {n_leaf:,} leaf cells, M_tot = {tot_mass:.1f} Msun")

    box_pc = info["boxlen"] * info["unit_l"] / 3.0856776e18
    ext = [0.0, box_pc, 0.0, box_pc]

    fig, axes = plt.subplots(2, 2, figsize=(11.5, 10.2), dpi=160)

    # 1. Column density
    ax = axes[0, 0]
    im0 = ax.imshow(np.log10(np.maximum(col_map, 1e18)), origin="lower", extent=ext, cmap="inferno")
    ax.set_title(r"Column Density $\log_{10}(N_{\rm H}\ [{\rm cm}^{-2}])$")
    ax.set_xlabel("x [pc]"); ax.set_ylabel("y [pc]")
    fig.colorbar(im0, ax=ax, fraction=0.046, pad=0.04)

    # 2. Mass-weighted temperature projection
    ax = axes[0, 1]
    im1 = ax.imshow(np.log10(np.maximum(t_proj, 1.0)), origin="lower", extent=ext, cmap="coolwarm")
    ax.set_title(r"Mass-Weighted Temp $\log_{10}(T/\mu\ [{\rm K}])$")
    ax.set_xlabel("x [pc]"); ax.set_ylabel("y [pc]")
    fig.colorbar(im1, ax=ax, fraction=0.046, pad=0.04)

    # 3. Midplane density slice
    ax = axes[1, 0]
    im2 = ax.imshow(np.log10(np.maximum(nh_slice, 1e-2)), origin="lower", extent=ext, cmap="viridis")
    ax.set_title(r"Midplane Slice $\log_{10}(n_{\rm H}\ [{\rm cm}^{-3}])$")
    ax.set_xlabel("x [pc]"); ax.set_ylabel("y [pc]")
    fig.colorbar(im2, ax=ax, fraction=0.046, pad=0.04)

    # 4. Mass-weighted 2D density-temperature histogram
    ax = axes[1, 1]
    pos = hist2d[hist2d > 0]
    vmin = max(float(np.percentile(pos, 1)), 1e-6) if len(pos) else 1e-4
    vmax = float(np.max(pos)) if len(pos) else 1.0
    im3 = ax.pcolormesh(nh_edges, t_edges, hist2d.T, cmap="magma", norm=LogNorm(vmin=vmin, vmax=vmax), shading="auto")
    # Auto-zoom to occupied phase space
    if len(pos):
        ix_nz, iy_nz = np.where(hist2d > 0)
        ax.set_xlim(nh_edges[max(ix_nz.min() - 4, 0)], nh_edges[min(ix_nz.max() + 5, len(nh_edges) - 1)])
        ax.set_ylim(t_edges[max(iy_nz.min() - 4, 0)], t_edges[min(iy_nz.max() + 5, len(t_edges) - 1)])
    ax.set_title(r"Mass-Weighted Phase Diagram [$M_\odot$ / bin]")
    ax.set_xlabel(r"$\log_{10}(n_{\rm H}\ [{\rm cm}^{-3}])$")
    ax.set_ylabel(r"$\log_{10}(T/\mu\ [{\rm K}])$")
    ax.grid(alpha=0.25, ls="--")
    fig.colorbar(im3, ax=ax, fraction=0.046, pad=0.04, label=r"Gas Mass [$M_\odot$]")

    fig.suptitle(f"{os.path.basename(outdir)}  |  t = {time_myr:.3f} Myr  |  M = {tot_mass:.0f} Msun", fontsize=12)
    plt.tight_layout()
    plt.savefig(out_png, bbox_inches="tight")
    print(f"Saved {out_png}")


if __name__ == "__main__":
    main()
