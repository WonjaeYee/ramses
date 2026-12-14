#!/usr/bin/env python3
"""Analysis of the tests/sink_cell runs (sink_formation='cell').

    python3 analyze.py <run_dir>          # writes <run_dir>/analysis.png and prints the checks

Reads sinktest_ic.txt (written by patch/condinit.f90), every output_NNNNN and its
sink_NNNNN.csv. Everything is in code units with G = 1.

References (exact or asymptotic; see README.md):
  Lane-Emden      : static BE profile, rho = rho_c exp(-psi(r/a)), a = c_s/sqrt(4 pi G rho_c)
  Larson-Penston  : at core formation rho -> 8.86 c_s^2/(4 pi G r^2), v_r -> -3.28 c_s,
                    Mdot(t->0+) = 46.9 c_s^3/G (Hunter 1977)
  Shu (1977)      : SIS, rho = c_s^2/(2 pi G r^2) (i.e. 4 pi G r^2 rho/c_s^2 = 2),
                    Mdot = 0.975 c_s^3/G until the expansion wave reaches R (t ~ R/c_s)
"""
import os, sys, glob, re
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'visu'))
import visu_ramses  # noqa: E402

LP_RHO, LP_V, LP_MDOT = 8.86, -3.28, 46.9
SHU_RHO, SHU_MDOT = 2.0, 0.975


def read_ic(run):
    ic = {}
    for line in open(os.path.join(run, 'sinktest_ic.txt')):
        if line.startswith('#') or not line.strip():
            continue
        k, *v = line.split()
        ic[k] = v[0] if k == 'profile' else (np.array(v, float) if len(v) > 1 else float(v[0]))
    return ic


def lane_emden(xi_max, n=200000):
    """psi(xi) of the isothermal Lane-Emden equation by RK4 (same scheme as condinit)."""
    h = xi_max * 1.05 / (n - 1)
    xi = np.zeros(n); psi = np.zeros(n)
    x, y, z = h, h**2 / 6 - h**4 / 120, h / 3 - h**3 / 30
    xi[1], psi[1] = x, y
    f = lambda x, y, z: np.exp(-y) - 2 * z / x
    for i in range(2, n):
        k1y, k1z = z, f(x, y, z)
        k2y, k2z = z + .5 * h * k1z, f(x + .5 * h, y + .5 * h * k1y, z + .5 * h * k1z)
        k3y, k3z = z + .5 * h * k2z, f(x + .5 * h, y + .5 * h * k2y, z + .5 * h * k2z)
        k4y, k4z = z + h * k3z, f(x + h, y + h * k3y, z + h * k3z)
        y += h / 6 * (k1y + 2 * k2y + 2 * k3y + k4y)
        z += h / 6 * (k1z + 2 * k2z + 2 * k3z + k4z)
        x += h
        xi[i], psi[i] = x, y
    return xi, psi


def read_sinks(path):
    rows = [l for l in open(path) if l.strip() and not l.lstrip().startswith('#')]
    if not rows:
        return np.zeros((0, 13))
    return np.array([[float(x) for x in r.split(',')[:13]] for r in rows])


def outputs(run):
    outs = sorted(int(re.findall(r'output_(\d+)', d)[0]) for d in glob.glob(os.path.join(run, 'output_*')))
    res = []
    for n in outs:
        d = os.path.join(run, 'output_%05d' % n)
        t = None
        for line in open(os.path.join(d, 'info_%05d.txt' % n)):
            if line.startswith('time'):
                t = float(line.split('=')[1])
        s = read_sinks(os.path.join(d, 'sink_%05d.csv' % n)) if os.path.exists(os.path.join(d, 'sink_%05d.csv' % n)) else np.zeros((0, 13))
        res.append((n, t, s))
    return res


def load(run, n):
    cwd = os.getcwd()
    os.chdir(run)
    try:
        with open(os.devnull, 'w') as dn:
            so = sys.stdout; sys.stdout = dn
            try:
                d = visu_ramses.load_snapshot(n)['data']
            finally:
                sys.stdout = so
    finally:
        os.chdir(cwd)
    return d


def profile(d, c, rbins, boxlen):
    dx = np.array([d['x'] - c[0], d['y'] - c[1], d['z'] - c[2]])
    dx -= boxlen * np.round(dx / boxlen)  # periodic minimum image
    r = np.sqrt((dx**2).sum(0))
    m = d['density'] * d['dx']**3
    vr = (d['velocity_x'] * dx[0] + d['velocity_y'] * dx[1] + d['velocity_z'] * dx[2]) / np.maximum(r, 1e-300)
    vol = d['dx']**3
    idx = np.digitize(r, rbins) - 1
    nb = len(rbins) - 1
    rho = np.full(nb, np.nan); v = np.full(nb, np.nan)
    for b in range(nb):
        k = idx == b
        if k.sum() > 0:
            rho[b] = m[k].sum() / vol[k].sum()
            v[b] = (m[k] * vr[k]).sum() / m[k].sum()
    return 0.5 * (rbins[1:] + rbins[:-1]), rho, v


def main(run):
    ic = read_ic(run)
    cs2, R, M = ic['cs2'], ic['r_sph'], ic['m_sph']
    cs = np.sqrt(cs2)
    c = ic['centre']
    boxlen = ic['boxlen']
    dxmax = boxlen * 0.5**int(ic['levelmax'])
    mdot_unit = cs**3  # c_s^3/G with G = 1
    outs = outputs(run)
    print(f"run {run}: profile={ic['profile']}  c_s^2={cs2:.4e}  R={R:.4e}  M={M:.4e}  "
          f"dx_max={dxmax:.3e}  R/dx_max={R/dxmax:.1f}  outputs={len(outs)}")

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 2, figsize=(11, 9))
    rb = np.logspace(np.log10(0.5 * dxmax), np.log10(1.5 * R), 40)

    # Mass budget (gas + sinks) in the first and last output
    def mtot(n, s):
        d = load(run, n)
        return (d['density'] * d['dx']**3).sum(), s[:, 1].sum() if len(s) else 0.0
    g0, s0 = mtot(outs[0][0], outs[0][2])
    g1, s1 = mtot(outs[-1][0], outs[-1][2])
    print(f"  mass: (gas+sinks)_end/(gas+sinks)_start - 1 = {(g1 + s1) / (g0 + s0) - 1:.3e}   "
          f"sinks_end = {s1:.4e} = {s1 / M:.3f} M_sphere")

    nsink_end = len(outs[-1][2])
    print(f"  sinks at the end: {nsink_end}")

    if ic['profile'] == 'bonnor_ebert' and ic['be_perturb'] == 0.0:
        # ---------------- static test ----------------
        xi, psi = lane_emden(ic['xi_max'])
        a = np.sqrt(cs2 / (4 * np.pi * ic['rho_c']))
        rc_, rho0, _ = profile(load(run, outs[0][0]), c, rb, boxlen)
        inside = rc_ < 0.8 * R
        ana = ic['rho_c'] * np.exp(-np.interp(rc_ / a, xi, psi))
        ana[rc_ > R] = np.nan
        print(f"  t=0 vs Lane-Emden (r<0.8R): max |rho/rho_LE-1| = {np.nanmax(np.abs(rho0[inside] / ana[inside] - 1)):.3e}")
        for n, t, s in outs:
            r_, rho, v = profile(load(run, n), c, rb, boxlen)
            err = np.nanmax(np.abs(rho[inside] / ana[inside] - 1))
            vmax = np.nanmax(np.abs(v[inside])) / cs
            print(f"   t={t:8.4f} (= {t * cs / R:5.2f} R/c_s): max |rho/rho_LE-1| = {err:.3e}  max|<v_r>|/c_s = {vmax:.3e}  nsink={len(s)}")
            ax[0, 0].loglog(r_, rho, label=f't={t:.3f}')
        ax[0, 0].loglog(rc_, ana, 'k--', label='Lane-Emden')
        ax[0, 0].set_title('static BE: density')
    else:
        # ---------------- collapse tests ----------------
        tform = None
        for n, t, s in outs:
            if len(s):
                tform = s[:, 11].min()
                break
        pre = [o for o in outs if len(o[2]) == 0]
        if tform is not None:
            s = [o for o in outs if len(o[2])][0][2]
            off = np.sqrt(((s[:, 2:5] - c)**2).sum(1)) / dxmax
            print(f"  first sink formed at t = {tform:.5f}; sinks at that output: {len(s)}; "
                  f"distance from centre [dx_max]: {np.array2string(off, precision=2)}")
            se = outs[-1][2]
            offe = np.sqrt(((se[:, 2:5] - c)**2).sum(1)) / dxmax
            print(f"  distance from centre at the end [dx_max]: {np.array2string(offe, precision=2)}")
        else:
            print("  no sink formed")
        # profiles: last output before formation, plus a few earlier ones
        sel = pre[-1:] if pre else []
        sel = pre[::max(1, len(pre) // 4)][:-1] + sel
        if not pre:  # sink present from the start (SIS): profiles at a few times
            sel = outs[::max(1, len(outs) // 4)]
        for n, t, s in sel:
            r_, rho, v = profile(load(run, n), c, rb, boxlen)
            ax[0, 0].loglog(r_ / R, 4 * np.pi * r_**2 * rho / cs2, label=f't={t:.3f}')
            ax[0, 1].semilogx(r_ / R, v / cs, label=f't={t:.3f}')
        if pre:
            n, t, _ = pre[-1]
            r_, rho, v = profile(load(run, n), c, rb, boxlen)
            print(f"  last output before the sink (t={t:.5f}): 4 pi G r^2 rho / c_s^2 and v_r/c_s by radius")
            print("        r/dx_max     r/R    4piGr^2rho/cs^2    v_r/c_s")
            for k in range(0, len(r_), 3):
                if np.isfinite(rho[k]):
                    print(f"     {r_[k]/dxmax:10.1f} {r_[k]/R:8.4f}   {4*np.pi*r_[k]**2*rho[k]/cs2:12.3f}   {v[k]/cs:9.3f}")
        for a_ in (ax[0, 0],):
            a_.axhline(LP_RHO, color='k', ls='--', label='Larson-Penston 8.86')
            a_.axhline(SHU_RHO, color='k', ls=':', label='SIS 2')
        ax[0, 1].axhline(LP_V, color='k', ls='--', label='Larson-Penston -3.28')
        ax[0, 0].set_xlabel('r/R'); ax[0, 0].set_ylabel(r'$4\pi G r^2\rho/c_s^2$')
        ax[0, 1].set_xlabel('r/R'); ax[0, 1].set_ylabel(r'$v_r/c_s$')
        # sink mass history
        ts = np.array([t for n, t, s in outs if len(s)])
        ms = np.array([s[:, 1].sum() for n, t, s in outs if len(s)])
        if len(ts) > 2:
            mdot = np.gradient(ms, ts) / mdot_unit
            ax[1, 0].plot(ts - tform, ms / M, 'o-')
            ax[1, 0].set_xlabel('t - t_form'); ax[1, 0].set_ylabel('M_sink / M_sphere')
            ax[1, 1].plot(ts - tform, mdot, 'o-', label='simulation')
            ax[1, 1].axhline(SHU_MDOT, color='k', ls=':', label='Shu 0.975')
            ax[1, 1].axhline(LP_MDOT, color='k', ls='--', label='LP 46.9')
            ax[1, 1].set_yscale('log')
            ax[1, 1].set_xlabel('t - t_form'); ax[1, 1].set_ylabel(r'$\dot M\,G/c_s^3$')
            print("  sink accretion: t-t_form   M_sink/M_sph   Mdot G/c_s^3")
            for k in range(len(ts)):
                print(f"       {ts[k]-tform:9.4f}   {ms[k]/M:9.4f}   {mdot[k]:10.3f}")
            if ic['profile'] == 'sis':
                # Central sink from make_ic_sink.py: its initial mass must be the one condinit
                # used to complete M(<r) = 2 A c_s^2 r/G
                m0 = ms[0]
                print(f"  SIS: initial sink mass {m0:.6e}, condinit needs {ic['sis_msink0']:.6e} "
                      f"(rel. diff {m0/ic['sis_msink0']-1:.2e}); sinks at any output: "
                      f"max {max(len(s) for n, t, s in outs)}")
                # Shu (1977): mass at the centre grows as 0.975 c_s^3 t/G. The sink lags by the gas
                # in its accretion zone (r < r_core = r_acc), so also report sink + zone gas.
                racc = ic['sis_rcore']
                mz = []
                for n, t, s in outs:
                    d = load(run, n)
                    x0 = s[0, 2:5]
                    dxv = np.array([d['x'] - x0[0], d['y'] - x0[1], d['z'] - x0[2]])
                    rr = np.sqrt((dxv**2).sum(0))
                    mz.append((d['density'][rr < racc] * d['dx'][rr < racc]**3).sum())
                mz = np.array(mz)
                tR = R / cs
                ax[1, 0].plot(ts - tform, (m0 + SHU_MDOT * mdot_unit * (ts - tform)) / M, 'k:', label='Shu 0.975')
                ax[1, 0].plot(ts - tform, (ms + mz) / M, 's-', label='sink + zone gas')
                k = (ts - tform > 0.1 * tR) & (ts - tform < 0.7 * tR)
                print(f"  SIS: R/c_s = {tR:.4f}; zone radius {racc:.3e} = {racc/dxmax:.1f} dx_max")
                if k.sum() >= 3:
                    s1 = np.polyfit(ts[k], ms[k], 1)[0] / mdot_unit
                    s2 = np.polyfit(ts[k], ms[k] + mz[k], 1)[0] / mdot_unit
                    print(f"  SIS: mean Mdot over [0.1,0.7] R/c_s: sink {s1:.3f}, sink+zone gas {s2:.3f} c_s^3/G "
                          f"(Shu {SHU_MDOT}); ratios {s1/SHU_MDOT:.3f}, {s2/SHU_MDOT:.3f}")
    for a_ in ax.flat:
        if a_.lines:
            a_.legend(fontsize=7)
    fig.suptitle(os.path.basename(os.path.abspath(run)) + ' (' + ic['profile'] + ')')
    fig.tight_layout()
    fig.savefig(os.path.join(run, 'analysis.png'), dpi=110)
    print(f"  wrote {os.path.join(os.path.abspath(run), 'analysis.png')}")


if __name__ == '__main__':
    main(sys.argv[1])
