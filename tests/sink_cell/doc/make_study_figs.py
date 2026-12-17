"""Figures for sink_criteria_study.tex, from the run logs and analysis tables of the study.

    python3 make_study_figs.py <scratch dir> <task-output dir>

Writes figs/*.pdf next to this script. Sink births are read from the 'newborn' lines of each run.log
(time = the last 'Fine step ... t=' before it); HII-region radii from the saved analysis tables.
"""
import os, re, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

S, T = sys.argv[1], sys.argv[2]
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'figs'); os.makedirs(OUT, exist_ok=True)
INK, INK2, GRID = '#1f1f1f', '#6b6b6b', '#ececec'
C = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac']        # validated categorical order
LS = ['-', '--', '-.', ':', (0, (5, 1.5, 1, 1.5))]
TFF = 6.2e-3 / 1.74          # BB free-fall time in code units (tests/sink_cell: tend 6.2e-3 = 1.74 t_ff)
plt.rcParams.update({'font.size': 9, 'axes.edgecolor': '#c8c8c8', 'axes.labelcolor': INK2,
                     'xtick.color': INK2, 'ytick.color': INK2, 'axes.titlecolor': INK, 'axes.titlesize': 10})


def style(ax):
    ax.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True)
    for sp in ('top', 'right'): ax.spines[sp].set_visible(False)


def births(run):
    """list of (t [code], lamj/dx, d/dthr, rsink/dx) for every newborn of run/run.log"""
    t, out = np.nan, []
    for line in open(os.path.join(S, run, 'run.log'), errors='replace'):
        if 'Fine step' in line:
            m = re.search(r't=\s*([0-9.E+-]+)', line)
            if m: t = float(m.group(1))
        elif 'newborn ' in line and 'd/dthr=' in line:
            def g(k):
                v = re.search(k + r'\s*([0-9.E+-]+)', line).group(1)
                try: return float(v)
                except ValueError: return np.inf   # Fortran overflow, e.g. '1.059+158' (no sink yet)
            out.append((t, g('lamj/dx='), g('d/dthr='), g('rsink/dx=')))
    return np.array(out) if out else np.zeros((0, 4))


def final_count(run):
    n = re.findall(r'Number of sink =\s*(\d+)', open(os.path.join(S, run, 'run.log'), errors='replace').read())
    return int(n[-1]) if n else 0


def cumulative(ax, runs, t0=3.0074e-3, t1=5.0e-3):
    for i, (run, lab) in enumerate(runs):
        b = births(run); tt = np.sort(b[:, 0]) if len(b) else np.array([])
        x = np.concatenate([[t0], np.repeat(tt, 2), [t1]]) / TFF
        y = np.concatenate([[0], np.repeat(np.arange(len(tt) + 1), 2)[1:]])
        y = np.maximum(y, 0.8)
        ax.plot(x, y, ls=LS[i], color=C[i], lw=2, label=lab)
        ax.text(t1 / TFF + 0.01, y[-1], f'{len(tt)} born / {final_count(run)} left', color=INK, fontsize=7.5, va='center')
    ax.set_yscale('log'); ax.set_ylim(0.8, 200); ax.set_xlim(t0 / TFF, t1 / TFF)
    ax.set_xlabel(r'$t\,/\,t_{\rm ff}$'); ax.set_ylabel('sinks born (cumulative)')
    style(ax)


# ---------------------------------------------------------------- Fig 1: production-regime BB
fig, ax = plt.subplots(figsize=(7.2, 3.6))
cumulative(ax, [('p2_novir', 'virial check off, exclusion 8 dx'),
                ('p1_prod', 'production settings (virial check on)'),
                ('p_novir_ex16', 'virial off, exclusion 32 dx (hides a collapse)'),
                ('q2_rjb3_ex4', r'$\lambda_J<3\Delta x$, exclusion 4 dx, absorb 4 dx'),
                ('q5_rjb3_ex8', r'adopted: $\lambda_J<3\Delta x$, exclusion 8 dx, absorb 4 dx')])
ax.legend(frameon=False, fontsize=7.5, loc='upper left')
ax.set_title('Boss–Bodenheimer in the production regime: sinks born')
fig.tight_layout(rect=(0, 0, 0.86, 1)); fig.savefig(os.path.join(OUT, 'fig_prod_births.pdf')); plt.close(fig)

# ---------------------------------------------------------------- Fig 2: Jeans number at birth
fig, ax = plt.subplots(figsize=(7.2, 3.6))
for i, (run, lab) in enumerate([('p2_novir', 'virial check off'), ('p1_prod', 'production (virial check on)'),
                                ('q5_rjb3_ex8', 'adopted')]):
    b = births(run)
    ax.plot(b[:, 0] / TFF, b[:, 1], 'o', ms=4.5 if i else 3.5, mfc=C[i], mec='white', mew=0.6, ls='none', label=lab)
for y, lab, va in ((16, 'resolve_jeans_by = 16', 'bottom'), (4, 'Truelove (4 cells)', 'bottom'), (3, 'resolve_jeans_by = 3', 'top')):
    ax.axhline(y, color='#c8c8c8', lw=1, ls='--', zorder=0)
    ax.text(3.05e-3 / TFF, y * (1.04 if va == 'bottom' else 0.96), lab, color=INK2, fontsize=7.5, ha='left', va=va)
ax.set_yscale('log'); ax.set_ylim(2, 25); ax.set_yticks([2, 3, 4, 6, 10, 16, 25]); ax.set_yticklabels(['2', '3', '4', '6', '10', '16', '25'])
ax.set_xlim(3.0074e-3 / TFF, 5.0e-3 / TFF)
ax.set_xlabel(r'$t\,/\,t_{\rm ff}$'); ax.set_ylabel(r'$\lambda_J/\Delta x$ of the birth cell')
ax.set_title('Where sinks form: Jeans number of each newborn (production regime)')
ax.legend(frameon=False, fontsize=7.5, loc='upper center', bbox_to_anchor=(0.5, -0.2), ncol=3); style(ax)
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig_prod_lamj.pdf')); plt.close(fig)

# ---------------------------------------------------------------- Fig 3: threshold-regime BB, m2 and rj3
fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.3), sharey=True)
for ax, case, title in ((axs[0], 'm2', 'm2: exclusion 4 dx'), (axs[1], 'rj3', 'rj3: exclusion and absorption ~11 dx')):
    runs = [(f'nb_{case}_off', 'virial check off'), (f'nb_{case}_on', 'virial check on'),
            (f't1_{case}_rjb2.5', r'$\lambda_J<2.5\Delta x$'), (f't5_en_{case}', r'$3^3$ energy check')]
    for i, (run, lab) in enumerate(runs):
        b = births(run); tt = np.sort(b[:, 0]); t0, t1 = 3.0074e-3, 5.0e-3
        x = np.concatenate([[t0], np.repeat(tt, 2), [t1]]) / TFF
        y = np.maximum(np.concatenate([[0], np.repeat(np.arange(len(tt) + 1), 2)[1:]]), 0.8)
        ax.plot(x, y, ls=LS[i], color=C[i], lw=2, label=lab)
        ax.text(t1 / TFF + 0.005, y[-1], str(len(tt)), color=INK, fontsize=7.5, va='center')
    ax.set_yscale('log'); ax.set_ylim(0.8, 40); ax.set_xlim(1.10, t1 / TFF)
    ax.set_xlabel(r'$t\,/\,t_{\rm ff}$'); ax.set_title(title, fontsize=9); style(ax)
axs[0].set_ylabel('sinks born (cumulative)'); axs[0].legend(frameon=False, fontsize=7.5, loc='upper left')
fig.suptitle(r'Boss–Bodenheimer, threshold regime ($d_{\rm sink}=10^{-14}$ g cm$^{-3}$), level 10', color=INK, fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig_thr_births.pdf')); plt.close(fig)

# ---------------------------------------------------------------- Fig 4: SIS accretion rate vs Jeans resolution
n = np.array([8, 16, 32, 64]); frac = np.array([0.894, 0.918, 0.958, 0.983])   # sink + zone gas, levelmax 11 (README)
sink = np.array([0.888, 0.895, 0.927, 0.945]) / 0.975
fig, ax = plt.subplots(figsize=(4.6, 3.1))
ax.plot(n, frac, '-o', color=C[0], lw=2, ms=6, mec='white', label='sink + gas within 4 dx')
ax.plot(n, sink, '--o', color=C[1], lw=2, ms=6, mec='white', label='sink alone')
ax.axhline(1, color='#c8c8c8', lw=1, ls='--'); ax.text(9, 1.004, 'Shu (1977): 0.975 $c_s^3/G$', color=INK2, fontsize=7.5)
ax.set_xscale('log', base=2); ax.set_xticks(n); ax.set_xticklabels([str(v) for v in n])
ax.set_ylim(0.85, 1.02); ax.set_xlabel('jeans_refine (cells per Jeans length)'); ax.set_ylabel(r'$\dot M\,/\,0.975\,c_s^3/G$')
ax.set_title('SIS accretion rate (levelmax 11)'); ax.legend(frameon=False, fontsize=7.5, loc='lower right'); style(ax)
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig_sis.pdf')); plt.close(fig)

# ---------------------------------------------------------------- Fig 5: HII regions, ionised radius vs time since switch-on
def table(fname, start_marker=None, stop_marker=None):
    rows, on = [], start_marker is None
    for line in open(os.path.join(T, fname), errors='replace'):
        if start_marker and start_marker in line: on = True; continue
        if stop_marker and on and stop_marker in line and rows: break
        if on:
            p = line.split()
            if len(p) >= 2 and re.match(r'^\d+\.\d+$', p[0]) and re.match(r'^-?\d+\.\d+$', p[1]):
                rows.append((float(p[0]), float(p[1])))
    return np.array(rows)

series = [(table('brms7dix8.output'), 0.0, 'uniform gas, no gravity'),
          (table('bxrjx5s76.output', '######## case B', None), 3.03, 'collapsing envelope, star accreting'),
          (table('bxrjx5s76.output', '######## case A', '######## case B'), 3.03, 'collapsing envelope, no accretion (production rule)'),
          (table('bfpqvkonx.output'), 50.04, r'six-face inflow at 3$\times\dot M_{\rm crit}$ (non-spherical)'),
          (table('bqp9ajjmn.output', '#### sph_m10 phase 2', '#### sph_m30'), 8.07, r'spherical free fall at 8$\times\dot M_{\rm crit}$')]
fig, ax = plt.subplots(figsize=(7.2, 4.1))
for i, (d, ton, lab) in enumerate(series):
    m = d[:, 0] >= ton - 1e-6
    tt, rr = d[m, 0] - ton, np.maximum(d[m, 1], 0.05)
    ax.plot(tt, rr, ls=LS[i], color=C[i], lw=2, label=lab)
ax.axhline(1, color='#c8c8c8', lw=1, ls='--'); ax.text(0.3, 1.1, '1 cell (302 AU)', color=INK2, fontsize=7.5)
ax.set_yscale('log'); ax.set_ylim(0.2, 60); ax.set_xlim(0, 37)
ax.set_xlabel('time since the star switched on [kyr]'); ax.set_ylabel('ionised radius [cells]')
ax.set_title(r'HII region of a 20 M$_\odot$ star ($Q=10^{48}$ s$^{-1}$) at production resolution')
ax.legend(frameon=False, fontsize=7.5, loc='upper center', bbox_to_anchor=(0.5, -0.17), ncol=2); style(ax)
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig_hii.pdf')); plt.close(fig)
print('wrote', sorted(os.listdir(OUT)))
