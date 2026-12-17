#!/usr/bin/env python3
"""
Fast, parallel RAMSES 2D phase diagram (log10 n_H vs log10 T/mu, mass-weighted)
with per-level peak density diagnostics and sink-formation Jeans/virial lines.

Usage:
    python3 plot_rho_T_hist.py output_00005 [-o rho_T_00005.png] [--nbins 100] [--nproc 16]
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
G_CGS = 6.67430e-8    # cm^3 g^-1 s^-2
X_H_DEFAULT = 0.7383  # default hydrogen mass fraction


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
                k, v = k.strip(), v.strip()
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
    for entry in os.listdir(outdir):
        if entry.startswith("group_"):
            cand = os.path.join(outdir, entry, f"{prefix}_{outnum:05d}.out{icpu:05d}")
            if os.path.exists(cand):
                return cand
    raise FileNotFoundError(f"Cannot locate {prefix}_{outnum:05d}.out{icpu:05d} in {outdir}")


def process_chunk(args):
    outdir, outnum, cpu_ids, idx_rho, idx_p, info, nh_edges, t_edges, x_h = args
    boxlen = info["boxlen"]
    unit_l = info["unit_l"]
    unit_d = info["unit_d"]
    unit_t = info["unit_t"]
    nlevelmax = info["levelmax"]
    unit_v2 = (unit_l / unit_t) ** 2
    t2_factor = unit_v2 * (M_H / K_B)             # (P/rho) * t2_factor = T/mu [K]
    nh_factor = unit_d * x_h / M_H                # rho * nh_factor = n_H [cm^-3]
    mass_factor = unit_d * (unit_l ** 3) / M_SUN  # rho * dx^3 * mass_factor = M [M_sun]

    hist2d = np.zeros((len(nh_edges) - 1, len(t_edges) - 1), dtype=np.float64)
    nleaf_lev = np.zeros(nlevelmax + 1, dtype=np.int64)
    max_d_lev = np.zeros(nlevelmax + 1, dtype=np.float64)
    t_at_max_lev = np.zeros(nlevelmax + 1, dtype=np.float64)

    for icpu in cpu_ids:
        amr_path = find_cpu_file(outdir, "amr", outnum, icpu)
        hyd_path = find_cpu_file(outdir, "hydro", outnum, icpu)
        with open(amr_path, "rb") as fa, open(hyd_path, "rb") as fh:
            ncpu = int(read_rec(fa, "<i4")[0])
            ndim = int(read_rec(fa, "<i4")[0])
            _nx, _ny, _nz = read_rec(fa, "<i4")
            nlev_a = int(read_rec(fa, "<i4")[0])
            _ngridmax = int(read_rec(fa, "<i4")[0])
            nboundary = int(read_rec(fa, "<i4")[0])
            _ngrid_cur = int(read_rec(fa, "<i4")[0])
            _boxlen = float(read_rec(fa, "<f8")[0])
            skip_rec(fa, 11)  # noutput..mass_sph
            skip_rec(fa, 2)   # headl, taill
            numbl = read_rec(fa, "<i4").reshape((nlev_a, ncpu))
            skip_rec(fa, 1)   # numbtot
            if nboundary > 0:
                skip_rec(fa, 2)  # headb, tailb
                numbb = read_rec(fa, "<i4").reshape((nlev_a, nboundary))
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
            amr_skip_to_sons = 3 + ndim + 1 + 2 * ndim

            for ilevel in range(1, nlev_a + 1):
                dx_code = boxlen * (0.5 ** ilevel)
                dvol = dx_code ** 3
                for ibound in range(1, ncpu + nboundary + 1):
                    ncache = int(numbl[ilevel - 1, ibound - 1]) if ibound <= ncpu else int(numbb[ilevel - 1, ibound - ncpu - 1])
                    _lev_h = int(read_rec(fh, "<i4")[0])
                    _ncache_h = int(read_rec(fh, "<i4")[0])
                    if ncache == 0:
                        continue
                    if ibound != icpu:
                        skip_rec(fa, amr_skip_per_bound)
                        skip_rec(fh, twotondim * nvar_h)
                        continue

                    skip_rec(fa, amr_skip_to_sons)
                    sons = np.empty((twotondim, ncache), dtype=np.int32)
                    for ind in range(twotondim):
                        sons[ind, :] = read_rec(fa, "<i4")
                    skip_rec(fa, 2 * twotondim)  # cpu_map, flag1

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
                        nleaf_lev[ilevel] += int(np.count_nonzero(leaf))

                        r_l = np.maximum(rho[leaf], 1e-30)
                        p_l = np.maximum(pres[leaf], 1e-30)
                        nh = r_l * nh_factor
                        t_mu = (p_l / r_l) * t2_factor
                        mass = r_l * dvol * mass_factor

                        imax = int(np.argmax(r_l))
                        if r_l[imax] > max_d_lev[ilevel]:
                            max_d_lev[ilevel] = float(r_l[imax])
                            t_at_max_lev[ilevel] = float(t_mu[imax])

                        h, _, _ = np.histogram2d(
                            np.log10(nh), np.log10(t_mu),
                            bins=(nh_edges, t_edges), weights=mass
                        )
                        hist2d += h

    return hist2d, nleaf_lev, max_d_lev, t_at_max_lev


def main():
    ap = argparse.ArgumentParser(description="Fast parallel RAMSES density-temperature 2D histogram")
    ap.add_argument("outdir", help="Path to output_XXXXX directory")
    ap.add_argument("-o", "--output", default=None, help="Output PNG path")
    ap.add_argument("--nbins", type=int, default=100, help="Number of bins per axis (default: 100)")
    ap.add_argument("--nproc", type=int, default=min(16, os.cpu_count() or 1), help="Parallel worker processes")
    ap.add_argument("--nh-min", type=float, default=-1.0, help="Min log10(n_H [cm^-3]) (default: -1)")
    ap.add_argument("--nh-max", type=float, default=8.5, help="Max log10(n_H [cm^-3]) (default: 8.5)")
    ap.add_argument("--t-min", type=float, default=0.3, help="Min log10(T/mu [K]) (default: 0.3)")
    ap.add_argument("--t-max", type=float, default=5.5, help="Max log10(T/mu [K]) (default: 5.5)")
    ap.add_argument("--xh", type=float, default=X_H_DEFAULT, help="Hydrogen mass fraction X_H (default: 0.7383)")
    ap.add_argument("--d-sink", type=float, default=2016.0, help="d_sink in code units for reference line (default: 2016)")
    ap.add_argument("--resolve-jeans", type=float, default=16.0, help="resolve_jeans_by for reference line (default: 16)")
    args = ap.parse_args()

    t0 = time.time()
    outdir = args.outdir.rstrip("/")
    base = os.path.basename(outdir)
    outnum = int(base.split("_")[-1])
    out_png = args.output or f"rho_T_hist_{outnum:05d}.png"

    info = parse_info(outdir, outnum)
    idx_rho, idx_p = parse_hydro_descriptor(outdir)
    ncpu = info["ncpu"]
    nlevelmax = info["levelmax"]
    t_myr = info["time"] * info["unit_t"] / (3.15576e7 * 1e6)
    nh_factor = info["unit_d"] * args.xh / M_H
    print(f"Reading {outdir} (ncpu={ncpu}, levels={info['levelmin']}..{nlevelmax}, t={t_myr:.3f} Myr, nproc={args.nproc})")

    nh_edges = np.linspace(args.nh_min, args.nh_max, args.nbins + 1)
    t_edges = np.linspace(args.t_min, args.t_max, args.nbins + 1)

    all_cpus = list(range(1, ncpu + 1))
    chunks = [all_cpus[i::args.nproc] for i in range(args.nproc) if all_cpus[i::args.nproc]]
    tasks = [(outdir, outnum, ch, idx_rho, idx_p, info, nh_edges, t_edges, args.xh) for ch in chunks]

    if len(tasks) > 1:
        with ProcessPoolExecutor(max_workers=len(tasks)) as ex:
            results = list(ex.map(process_chunk, tasks))
    else:
        results = [process_chunk(tasks[0])]

    hist2d = np.zeros((args.nbins, args.nbins), dtype=np.float64)
    nleaf_lev = np.zeros(nlevelmax + 1, dtype=np.int64)
    max_d_lev = np.zeros(nlevelmax + 1, dtype=np.float64)
    t_at_max_lev = np.zeros(nlevelmax + 1, dtype=np.float64)

    for h, nl, md, tm in results:
        hist2d += h
        nleaf_lev += nl
        for lev in range(1, nlevelmax + 1):
            if md[lev] > max_d_lev[lev]:
                max_d_lev[lev] = md[lev]
                t_at_max_lev[lev] = tm[lev]

    print(f"Done reading in {time.time() - t0:.1f} s | total leaf cells = {nleaf_lev.sum():,} | total mass = {hist2d.sum():.1f} M_sun")
    print("\nLevel   Leaf cells      max d_code     max n_H [cm^-3]   T/mu @ max [K]")
    print("-" * 74)
    for lev in range(info["levelmin"], nlevelmax + 1):
        if nleaf_lev[lev] > 0:
            print(f"{lev:5d}   {nleaf_lev[lev]:10,d}   {max_d_lev[lev]:12.3e}   {max_d_lev[lev]*nh_factor:15.3e}   {t_at_max_lev[lev]:14.2f}")

    # Plot
    fig, ax = plt.subplots(figsize=(8.0, 6.2))
    hplot = np.where(hist2d > 0, hist2d, np.nan)
    vmin = max(np.nanmin(hplot), np.nanmax(hplot) * 1e-6) if np.any(hist2d > 0) else 1e-6
    vmax = np.nanmax(hplot) if np.any(hist2d > 0) else 1.0
    pcm = ax.pcolormesh(
        nh_edges, t_edges, hplot.T,
        norm=LogNorm(vmin=vmin, vmax=vmax),
        cmap="inferno", shading="flat", rasterized=True
    )
    cbar = fig.colorbar(pcm, ax=ax)
    cbar.set_label(r"Gas mass per bin [$M_\odot$]", fontsize=11)

    # Exact sink-formation reference lines on (n_H, T/mu):
    # lambda_J = sqrt(pi * k_B * (T/mu) / (G * rho * m_H)) = N_J * dx_max
    # => T/mu = (G * m_H / (pi * k_B)) * (N_J * dx_max_cgs)^2 * (n_H * m_H / X_H)
    dx_max_cgs = info["boxlen"] * (0.5 ** nlevelmax) * info["unit_l"]
    nh_line = np.logspace(args.nh_min, args.nh_max, 200)
    rho_line = nh_line * M_H / args.xh
    t_coeff = (G_CGS * M_H / (np.pi * K_B))

    for n_j, ls, col, lbl in [
        (32.0, ":",  "cyan",    rf"lv {nlevelmax} refine ($\lambda_J = 32\,\Delta x_{{{nlevelmax}}}$)"),
        (args.resolve_jeans, "--", "lime", rf"Jeans sink ($\lambda_J = {args.resolve_jeans:g}\,\Delta x_{{{nlevelmax}}}$)"),
        (5.0,  "-",  "deepskyblue", rf"Virial / Truelove ($\lambda_J \approx 5\,\Delta x_{{{nlevelmax}}}$)"),
    ]:
        t_mu_line = t_coeff * (n_j * dx_max_cgs) ** 2 * rho_line
        ax.plot(np.log10(nh_line), np.log10(t_mu_line), ls=ls, color=col, lw=1.6, label=lbl)

    if args.d_sink > 0:
        ax.axvline(np.log10(args.d_sink * nh_factor), color="white", ls="-.", lw=1.2, alpha=0.85,
                   label=rf"$d_{{\rm sink}} = {args.d_sink:g}$ ($n_{{\rm H}}={args.d_sink*nh_factor:.1e}$)")

    ax.set_xlim(args.nh_min, args.nh_max)
    ax.set_ylim(args.t_min, args.t_max)
    ax.set_xlabel(r"$\log_{10}(n_{\rm H}\ [{\rm cm}^{-3}])$", fontsize=12)
    ax.set_ylabel(r"$\log_{10}(T/\mu\ [{\rm K}])$", fontsize=12)
    ax.set_title(
        f"{base}  |  t = {t_myr:.3f} Myr  |  "
        rf"$\max(n_{{\rm H}}) = {max_d_lev.max()*nh_factor:.2e}\ {{\rm cm}}^{{-3}}$ "
        f"(lv {int(np.argmax(max_d_lev))})",
        fontsize=11
    )
    ax.legend(loc="upper left", fontsize=8.5, framealpha=0.75, facecolor="black", labelcolor="white")
    ax.grid(alpha=0.2, ls=":")

    fig.tight_layout()
    fig.savefig(out_png, dpi=160)
    print(f"\nSaved {out_png}")


if __name__ == "__main__":
    main()
