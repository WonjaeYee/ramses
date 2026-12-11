#!/usr/bin/env python3
"""One summary figure of the three tests/sink_cell runs.

    python3 summary_plot.py <be_static run> <be_collapse run> <n>:<sis run> [<n>:<sis run> ...] [out.png]

<n> is the jeans_refine of each SIS run (same levelmax), for the resolution panel.

Code units, G = 1. Every number on the figure is computed from the run outputs.
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import analyze as A  # noqa: E402

BLUE, ORANGE = '#257de0', '#f47230'          # categorical slots 1, 2
RAMP = ['#9dc8f7', '#519ced', '#1757ac']     # one-hue sequential steps (early -> late)
REF = '#555555'                              # reference curves
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.grid': True, 'grid.color': '#e4e4e4', 'grid.linewidth': 0.6,
                     'lines.linewidth': 2, 'legend.frameon': False, 'legend.fontsize': 8})


def static_panels(run, ax_prof, ax_err):
    ic = A.read_ic(run); cs2 = ic['cs2']; R = ic['r_sph']; c = ic['centre']; cs = np.sqrt(cs2)
    xi, psi = A.lane_emden(ic['xi_max'])
    a = np.sqrt(cs2 / (4 * np.pi * ic['rho_c']))
    dxmax = ic['boxlen'] * 0.5**int(ic['levelmax'])
    rb = np.linspace(0.5 * dxmax, 0.95 * R, 18)
    outs = A.outputs(run)
    picks = [outs[0], outs[len(outs) // 2], outs[-1]]
    for col, (n, t, s) in zip(RAMP, picks):
        r_, rho, _ = A.profile(A.load(run, n), c, rb, ic['boxlen'])
        ana = ic['rho_c'] * np.exp(-np.interp(r_ / a, xi, psi))
        ax_prof.plot(r_ / R, rho / ana, color=col, label=f't = {t*cs/R:.1f} R/c_s')
    ax_prof.axhline(1, color=REF, ls='--', lw=1, label='Lane–Emden')
    ax_prof.set_ylim(0.9, 1.1)
    ax_prof.set_xlabel('r / R'); ax_prof.set_ylabel(r'$\rho / \rho_{\rm Lane-Emden}$')
    ax_prof.set_title('(a) Static BE sphere (ξ_max = 3): density / Lane–Emden', loc='left')
    ax_prof.legend(loc='lower left')
    ts, err, ns = [], [], []
    inside = None
    for n, t, s in outs:
        r_, rho, _ = A.profile(A.load(run, n), c, np.linspace(0.5 * dxmax, 0.8 * R, 14), ic['boxlen'])
        ana = ic['rho_c'] * np.exp(-np.interp(r_ / a, xi, psi))
        ts.append(t * cs / R); err.append(100 * np.nanmax(np.abs(rho / ana - 1))); ns.append(len(s))
    ax_err.plot(ts, err, 'o-', color=BLUE, ms=4)
    ax_err.set_xlabel('t  [R / c_s]'); ax_err.set_ylabel(r'max $|\rho/\rho_{\rm LE}-1|$ inside 0.8 R  [%]')
    ax_err.set_ylim(0, max(5, 1.2 * max(err)))
    ax_err.set_title(f'(b) Static BE: worst deviation; sinks formed: {max(ns)}', loc='left')


def slice_panel(run, ax):
    ic = A.read_ic(run); c = ic['centre']; R = ic['r_sph']
    outs = A.outputs(run)
    n, t, s = [o for o in outs if len(o[2])][0]
    d = A.load(run, n)
    half = 0.15 * R
    z0 = s[0, 4]
    k = (np.abs(d['z'] - z0) <= 0.5 * d['dx']) & (np.abs(d['x'] - c[0]) < half + d['dx']) & \
        (np.abs(d['y'] - c[1]) < half + d['dx'])
    npx = 300
    img = np.full((npx, npx), np.nan)
    ext = (c[0] - half, c[0] + half, c[1] - half, c[1] + half)
    px = (ext[1] - ext[0]) / npx
    order = np.argsort(d['dx'][k])[::-1]  # coarse first, fine cells paint over
    xs, ys, hs, rs = d['x'][k][order], d['y'][k][order], d['dx'][k][order], d['density'][k][order]
    for x, y, h, rho in zip(xs, ys, hs, rs):
        i0 = int(np.floor((x - 0.5 * h - ext[0]) / px)); i1 = int(np.ceil((x + 0.5 * h - ext[0]) / px))
        j0 = int(np.floor((y - 0.5 * h - ext[2]) / px)); j1 = int(np.ceil((y + 0.5 * h - ext[2]) / px))
        img[max(j0, 0):min(j1, npx), max(i0, 0):min(i1, npx)] = rho
    im = ax.imshow(np.log10(img), origin='lower', extent=[(e - cc) / R for e, cc in zip(ext, (c[0], c[0], c[1], c[1]))],
                   cmap='Blues', interpolation='nearest')
    cb = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.03); cb.set_label(r'log$_{10}\,\rho$ [code]')
    racc = 4 * ic['boxlen'] * 0.5**int(ic['levelmax'])
    th = np.linspace(0, 2 * np.pi, 200)
    ax.plot((s[0, 2] - c[0]) / R, (s[0, 3] - c[1]) / R, 'o', ms=8, mfc=ORANGE, mec='white', mew=2,
            label=f'sink (1 of {len(s)})')
    ax.plot((s[0, 2] - c[0] + racc * np.cos(th)) / R, (s[0, 3] - c[1] + racc * np.sin(th)) / R,
            color=ORANGE, lw=1.2, label='accretion radius')
    ax.set_xlabel('x / R'); ax.set_ylabel('y / R'); ax.grid(False)
    ax.set_title(f'(c) BE collapse: slice through the sink, t = {t:.3f}', loc='left')
    ax.legend(loc='upper right', fontsize=7)


def be_accretion_panels(run, ax_m, ax_md):
    ic = A.read_ic(run); cs = np.sqrt(ic['cs2']); M = ic['m_sph']
    outs = A.outputs(run)
    tform = [o for o in outs if len(o[2])][0][2][:, 11].min()
    ts = np.array([t for n, t, s in outs if len(s)]); ms = np.array([s[:, 1].sum() for n, t, s in outs if len(s)])
    ns = max(len(s) for n, t, s in outs)
    ax_m.plot(ts - tform, ms / M, 'o-', color=BLUE, ms=4)
    ax_m.axhline(1, color=REF, ls='--', lw=1)
    ax_m.text(0.005, 1.01, 'sphere mass', color=REF, fontsize=8, va='bottom')
    ax_m.set_ylim(0, 1.1)
    ax_m.set_xlabel('t − t_form  [code]'); ax_m.set_ylabel('M_sink / M_sphere')
    ax_m.set_title(f'(d) BE collapse: sink mass; sinks formed: {ns}', loc='left')
    md = np.gradient(ms, ts) / cs**3
    ax_md.semilogy(ts - tform, md, 'o-', color=BLUE, ms=4, label='simulation')
    ax_md.axhline(A.LP_MDOT, color=REF, ls='--', lw=1, label='Larson–Penston, t→0⁺: 46.9')
    ax_md.axhline(A.SHU_MDOT, color=REF, ls=':', lw=1.2, label='Shu (SIS): 0.975')
    ax_md.set_ylim(0.03, 100)
    ax_md.set_xlabel('t − t_form  [code]'); ax_md.set_ylabel(r'$\dot M\;G / c_s^3$')
    ax_md.set_title('(e) BE collapse: accretion rate', loc='left')
    ax_md.legend(loc='lower left')


def sis_rates(run):
    """Mdot of the sink and of sink + gas within 4 dx_max, fitted over 0.1-0.7 R/c_s [c_s^3/G]."""
    ic = A.read_ic(run); cs = np.sqrt(ic['cs2']); R = ic['r_sph']; c = ic['centre']
    dxm = ic['boxlen'] * 0.5**int(ic['levelmax']); tR = R / cs
    ts, ms, mz = [], [], []
    for n, t, s in A.outputs(run):
        d = A.load(run, n)
        r = np.sqrt((d['x'] - c[0])**2 + (d['y'] - c[1])**2 + (d['z'] - c[2])**2)
        ts.append(t); ms.append(s[:, 1].sum()); mz.append((d['density'] * d['dx']**3)[r < 4 * dxm].sum())
    ts, ms, mz = map(np.array, (ts, ms, mz))
    k = (ts > 0.1 * tR) & (ts < 0.7 * tR)
    return (np.polyfit(ts[k], ms[k], 1)[0] / cs**3, np.polyfit(ts[k], ms[k] + mz[k], 1)[0] / cs**3)


def sis_panel(runs, ax):
    """runs: list of (jeans_refine, run dir) at the same levelmax."""
    nj = np.array([n for n, r in runs], float)
    rates = np.array([sis_rates(r) for n, r in runs])
    ax.axhline(1.0, color=REF, ls='--', lw=1.2)
    ax.text(nj.min(), 1.003, 'Shu (1977): 0.975 c_s³/G', color=REF, fontsize=8, va='bottom')
    ax.plot(nj, rates[:, 1] / A.SHU_MDOT, 'o-', color=BLUE, ms=6, label='sink + gas in accretion zone')
    ax.plot(nj, rates[:, 0] / A.SHU_MDOT, 's-', color=ORANGE, ms=6, label='sink alone')
    for x, y in zip(nj, rates[:, 1] / A.SHU_MDOT):
        ax.annotate(f'{y:.3f}', (x, y), textcoords='offset points', xytext=(0, 7), ha='center', fontsize=8)
    ax.set_xscale('log', base=2)
    ax.set_xticks(nj); ax.set_xticklabels([f'{int(n)}\n({n/4.44:.1f})' for n in nj])
    ax.set_xlabel('jeans_refine   (cells per radius)')
    ax.set_ylabel(r'$\dot M$ / Shu, fit over 0.1–0.7 R/c$_s$')
    ax.set_ylim(0.8, 1.03)
    ax.set_title('(f) SIS + central sink: accretion rate vs resolution', loc='left')
    ax.legend(loc='lower right')


def main(static, collapse, sis_runs, out):
    fig, ax = plt.subplots(2, 3, figsize=(15, 8.6))
    static_panels(static, ax[0, 0], ax[0, 1])
    slice_panel(collapse, ax[0, 2])
    be_accretion_panels(collapse, ax[1, 0], ax[1, 1])
    sis_panel(sis_runs, ax[1, 2])
    fig.suptitle("tests/sink_cell: sink_formation='cell' on isothermal-sphere collapses (code units, G = 1)",
                 x=0.01, ha='left', fontsize=11)
    fig.tight_layout()
    fig.savefig(out, dpi=120)
    print('wrote', os.path.abspath(out))


if __name__ == '__main__':
    # summary_plot.py <be_static run> <be_collapse run> <n1>:<sis run> [<n2>:<sis run> ...] [out.png]
    a = sys.argv[1:]
    out = a[-1] if a[-1].endswith('.png') else os.path.join(HERE, 'summary.png')
    sis = [(int(x.split(':', 1)[0]), x.split(':', 1)[1]) for x in a[2:] if ':' in x]
    main(a[0], a[1], sis, out)
