"""Consistency and conservation check of a RAMSES run (tests/passive_scalars).

    python ps_check.py RUNDIR            (RUNDIR/case.json written by ps_run.py)

Reads every output of RUNDIR, computes the metrics below over time and prints one line
per metric with PASS/FAIL against its tolerance, then an overall verdict; writes
RUNDIR/check.json and RUNDIR/check.png.

Metrics (outputs hold top species as fractions of rho and ion stages as fractions of
their element, in either storage convention):
  top        max |sum(elements, CO, dust, PAH)/rho - 1|
  child      max |sum(ion stages (+H2))/1 - 1| over cells holding the element
  child_abs  max |sum(ion stage densities) - rho_e| / max over the box of rho_e: the same
             error in units of the element's peak density, which is the scale of the
             round-off of a consistent flux-form scheme (where a cell is drained of an
             element, its content falls far below the fluxes that crossed it, and the
             relative error 'child' grows as the content falls)
  slot       max relative change of the box mass of every advected slot (in the x*rho
             convention the ion slot is x*rho, in the x*rho_element one the ion mass)
  ionmass    max relative change of the box mass of every ion stage, x*rho_e (what the
             chemistry sees), over stages holding > 1e-6 of their element
  mass       relative change of the box mass (rho)
  neg        min fraction (positivity)
  L1_top, L1_ion  (periodic advection over whole crossings) L1 error of the top fractions
             and of the ion mass densities with respect to the initial profile
Tolerances: round-off where the scheme guarantees the property; otherwise the measured
bound of the legacy scheme (bounds_legacy.json, if present), else reported only (INFO).
With PS_STRICT=1 every scheme is held to what the consistent scheme guarantees.
"""
import glob
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ps_cases as C  # noqa: E402

ROUNDOFF = dict(top=1e-12, child=1e-10, child_abs=1e-12, slot=1e-12, ionmass=1e-12, gsd_real=1e-12, gsd_state=1e-12,
                gsd_nmass=1e-12, gsd_clips=0.0, gsd_inflow=1e-10,
                mass=1e-12, neg=-1e-14)


def load(rundir):
    vis = os.environ.get("PS_VISU", os.path.join(HERE, "..", "..", "visu"))
    sys.path.insert(0, vis)
    import contextlib
    import io
    import visu_ramses as V
    outs = sorted(glob.glob(os.path.join(rundir, "output_0*")))
    snaps = []
    cwd = os.getcwd()
    os.chdir(rundir)
    try:
        for o in outs:
            n = int(o.split("_")[-1])
            with contextlib.redirect_stdout(io.StringIO()):
                d = V.load_snapshot(n)
            dd = d["data"]
            if "HYDROGEN" not in dd and "metallicity" in dd:   # NMETALS=1 builds (H only)
                dd["HYDROGEN"] = dd["metallicity"]
            snaps.append(dd)
    finally:
        os.chdir(cwd)
    return snaps


def scheme_of(rundir):
    """'cma' / 'legacyB' (fix build with passive_cma off) / 'legacy' (x*rho convention)."""
    log = open(os.path.join(rundir, "run.log"), errors="replace").read()
    if "ion slot = x_ion * rho_element" in log:
        return "cma" if "passive_cma = T" in log else "legacyB"
    return "legacy"


def guaranteed(scheme, case):
    g = {"slot", "mass", "neg"}
    if scheme == "cma":
        g |= {"top", "child_abs", "ionmass"}
        if case.get("drift") and not case.get("counterflux", True):
            g -= {"top"}
    if scheme == "legacyB":
        g |= {"ionmass"}
    if case.get("bc", "periodic") != "periodic":
        g -= {"slot", "mass", "ionmass"}
    if case.get("chem"):
        g -= {"ionmass", "slot"}      # the chemistry changes the ion masses
    if case.get("source"):
        g -= {"slot", "mass", "ionmass"}
    return g


def gsd_clips(rundir):
    """The GSD bins RAMSES clipped back to their bounds over the run (the 'GSD check' lines of the log)."""
    import re
    n = 0
    for line in open(os.path.join(rundir, "run.log"), errors="replace"):
        m = re.match(r"\s*GSD check: bins clipped to their bounds\s+(\d+)", line)
        if m:
            n += int(m.group(1))
    return n


def gsd_bounds(rundir):
    """{bin k (0-based): (r_lo, r_hi)} of the GSD bins' M/Ntilde, from the run log (calima/dust_gsd.f90)."""
    import re
    out = {}
    for line in open(os.path.join(rundir, "run.log"), errors="replace"):
        m = re.match(r"\s*CALIMA GSD bin\s+(\d+): slots M, N\s+\d+\s+\d+; M/Ntilde bounds\s+(\S+)\s+(\S+)", line)
        if m:
            out[int(m.group(1)) - 1] = (float(m.group(2)), float(m.group(3)))
    return out


def gsd_metrics(lay, snaps, case, bounds):
    """GSD (NGSD=1): the worst excursion of a bin's M/Ntilde beyond its bounds (gsd_real); the worst relative change of
    a number slot's box mass (gsd_nmass); for a uniform in-bin state, the worst |M/Ntilde / r0 - 1| (gsd_state). With
    the chemistry on (case 'chem': the dust update changes the in-bin state in time) gsd_state is the box's spread,
    max/min of M/Ntilde - 1 over the cells (a uniform box stays uniform). With an inflow (case bc 'inflow'), the worst
    |Ntilde/M - 1| of the 4 cells next to it at the last output (gsd_inflow): what flowed in from a ghost given
    masses only is at the single-moment state (Ntilde = M), through the gas flux and the drift alike."""
    ndim = case.get("ndim", 1)
    res = dict(gsd_real=[], gsd_nmass=[])
    if case.get("bc") == "inflow":
        res["gsd_inflow"] = []
    n0 = None
    if case.get("gsd") == "uniform":
        res["gsd_state"] = []
        r0 = C.GSD_STATES["uniform"][0]
    for d in snaps:
        real, state = 0.0, 0.0
        for j, (k, kn) in enumerate(lay.gsd_pairs):
            fm, fn = d[lay.rnames[k]], d[lay.rnames[kn]]
            ok = fm > 0
            r = fm[ok] / np.maximum(fn[ok], 1e-300)
            lo, hi = bounds[j]
            if r.size:                    # (a bin the dust update has emptied has no state)
                real = max(real, float(np.max(np.maximum(np.maximum(lo / r - 1.0, r / hi - 1.0), 0.0))))
            if "gsd_state" in res and r.size:
                if case.get("chem"):
                    state = max(state, float(r.max() / r.min() - 1.0))
                else:
                    state = max(state, float(np.max(np.abs(r / r0 - 1.0))))
        res["gsd_real"].append(real)
        if "gsd_inflow" in res and d is snaps[-1]:
            near = np.argsort(d["x"])[:4]
            res["gsd_inflow"].append(max(float(np.max(np.abs(d[lay.rnames[kn]][near] / d[lay.rnames[k]][near] - 1.0)))
                                         for k, kn in lay.gsd_pairs))
        nm = np.array([(d["density"] * d[lay.rnames[kn]] * d["dx"] ** ndim).sum() for _, kn in lay.gsd_pairs])
        n0 = nm if n0 is None else n0
        res["gsd_nmass"].append(float(np.max(np.abs(nm / n0 - 1.0))))
        if "gsd_state" in res:
            res["gsd_state"].append(state)
    return res


def metrics(lay, snaps, case, conv):
    ndim = case.get("ndim", 1)
    names = lay.rnames
    res = dict(t=[], top=[], child=[], child_abs=[], slot=[], ionmass=[], mass=[], neg=[])
    M0 = None
    for d in snaps:
        rho = d["density"]; dv = d["dx"] ** ndim
        f = np.array([d[nm] for nm in names])           # natural fractions (n, ncell)
        m = C.to_mass(lay, f)                            # mass fractions of every slot
        top = np.abs(f[lay.top].sum(axis=0) - 1).max()
        ch = 0.0; cha = 0.0
        for p, ks in lay.children.items():
            ok = f[p] > 0
            if ok.any():
                ch = max(ch, np.abs(f[ks][:, ok].sum(axis=0) - 1).max())
            ue = rho * f[p]; us = rho * m[ks].sum(axis=0)
            if ue.max() > 0:
                cha = max(cha, np.abs(us - ue).max() / ue.max())
        slotfrac = m.copy()
        if conv == "A":
            for p, ks in lay.children.items():
                slotfrac[ks] = f[ks]                     # x*rho slots
        slot_mass = (rho * slotfrac * dv).sum(axis=1)
        ion_mass = (rho * m * dv).sum(axis=1)
        mass = (rho * dv).sum()
        if M0 is None:
            M0 = (slot_mass, ion_mass, mass)
            el_mass = (rho * m * dv).sum(axis=1)
            sig = np.zeros(lay.n, bool)
            for p, ks in lay.children.items():
                sig[ks] = ion_mass[ks] > 1e-6 * el_mass[p]
            keep = np.abs(slot_mass) > 1e-14 * np.abs(slot_mass).sum()
            keep &= np.array([lay.kind[k] != "gsdN" for k in range(lay.n)])   # the GSD numbers: gsd_nmass
        res["t"].append(d["time"])
        res["top"].append(top); res["child"].append(ch); res["child_abs"].append(cha)
        res["slot"].append(np.max(np.abs(slot_mass[keep] - M0[0][keep]) / np.abs(M0[0][keep])))
        res["ionmass"].append(np.max(np.abs(ion_mass[sig] - M0[1][sig]) / M0[1][sig]) if sig.any() else 0.0)
        res["mass"].append(abs(mass - M0[2]) / M0[2])
        res["neg"].append(min(f[lay.top].min(), f[lay.parent >= 0].min() if (lay.parent >= 0).any() else 0))
    # accuracy over whole crossings of a periodic box (uniform grid only)
    if case.get("bc", "periodic") == "periodic" and case.get("crossings") and not case.get("drift") \
            and not case.get("source") and not case.get("chem") and case.get("levelmin") == case.get("levelmax"):
        d0, d1 = snaps[0], snaps[-1]
        o0, o1 = np.argsort(d0["x"]), np.argsort(d1["x"])
        f0 = np.array([d0[nm] for nm in names])[:, o0]; f1 = np.array([d1[nm] for nm in names])[:, o1]
        m0, m1 = C.to_mass(lay, f0), C.to_mass(lay, f1)
        e_top = np.mean([np.abs(f1[k] - f0[k]).sum() / np.abs(f0[k]).sum() for k in lay.top if f0[k].sum() > 0])
        ions = [k for k in range(lay.n) if lay.kind[k] == "ion" and sig[k]]
        e_ion = np.mean([np.abs(m1[k] - m0[k]).sum() / np.abs(m0[k]).sum() for k in ions]) if ions else 0.0
        res["L1_top"] = [float(e_top)]; res["L1_ion"] = [float(e_ion)]
    return res


def plot(rundir, lay, snaps, res, case, verdicts):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
    d = snaps[-1]
    o = np.argsort(d["x"])
    f = np.array([d[nm] for nm in lay.rnames])[:, o]
    x = d["x"][o]
    ax[0].semilogy(x, np.abs(f[lay.top].sum(axis=0) - 1) + 1e-17, label="|sum(top)/rho - 1|")
    ce = np.zeros_like(x)
    for p, ks in lay.children.items():
        okp = f[p] > 0
        ce = np.maximum(ce, np.where(okp, np.abs(f[ks].sum(axis=0) - 1), 0))
    ax[0].semilogy(x, ce + 1e-17, label="max_e |sum(ions)/rho_e - 1|")
    ax[0].set_xlabel("x"); ax[0].set_title(f"consistency at t={d['time']:.3g}"); ax[0].legend(fontsize=8)
    ax[0].set_ylim(1e-17, 1)
    t = np.array(res["t"])
    for k in ("top", "child", "slot", "ionmass", "mass"):
        ax[1].semilogy(t, np.array(res[k]) + 1e-17, marker="o", ms=3, label=k)
    ax[1].set_xlabel("t"); ax[1].set_title("max error vs time"); ax[1].legend(fontsize=8)
    ax[1].set_ylim(1e-17, 10)
    d0 = snaps[0]; o0 = np.argsort(d0["x"])
    for k in list(lay.top[:3]) + [ks[min(1, len(ks) - 1)] for ks in list(lay.children.values())[:2]]:
        ax[2].semilogy(d0["x"][o0], d0[lay.rnames[k]][o0], ":", lw=1)
        ax[2].semilogy(x, f[k], "-", lw=1, label=lay.rnames[k])
    ax[2].set_xlabel("x"); ax[2].set_title("fractions: t=0 (dotted), final (solid)"); ax[2].legend(fontsize=7)
    v = "PASS" if all(s == "PASS" or s == "INFO" for s in verdicts.values()) else "FAIL"
    fig.suptitle(f"{case.get('test')} {C.case_name(case)} [{scheme_of(rundir)}] -> {v}", fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(rundir, "check.png"), dpi=90)
    plt.close(fig)


def check(rundir, bounds_file=None, do_plot=True):
    case = json.load(open(os.path.join(rundir, "case.json")))
    lay = C.Layout(case["set"])
    snaps = load(rundir)
    if len(snaps) < 2:
        print(f"FAIL {rundir}: {len(snaps)} outputs"); return dict(verdict="FAIL", error="no outputs")
    sch = scheme_of(rundir)
    conv = "A" if sch == "legacy" else "B"
    res = metrics(lay, snaps, case, conv)
    g = guaranteed(sch, case)
    if lay.gsd_pairs:
        res.update(gsd_metrics(lay, snaps, case, gsd_bounds(rundir)))
        res["gsd_clips"] = [float(gsd_clips(rundir))]
        g |= {"gsd_real", "gsd_state"}
        if res["gsd_clips"][0] == 0 and not case.get("chem") and case.get("bc", "periodic") == "periodic":
            g |= {"gsd_nmass"}            # a clip, a dust update or an inflow moves the numbers
        if case.get("bc") == "inflow":
            g |= {"gsd_clips", "gsd_inflow"}   # the ghost's numbers (var_bound gives masses only)
    if os.environ.get("PS_STRICT"):     # hold any scheme to what the consistent scheme guarantees
        g = guaranteed("cma", case)
    bounds = {}
    if bounds_file and os.path.exists(bounds_file):
        bounds = json.load(open(bounds_file)).get(case["id"], {})
    verdicts = {}; vals = {}
    for k in ("top", "child", "child_abs", "slot", "ionmass", "mass", "neg", "L1_top", "L1_ion", "gsd_real",
              "gsd_state", "gsd_nmass", "gsd_clips", "gsd_inflow"):
        if k not in res:
            continue
        v = min(res[k]) if k == "neg" else max(res[k])
        vals[k] = float(v)
        if k in g:
            ok = v >= ROUNDOFF[k] if k == "neg" else v <= ROUNDOFF[k]
            verdicts[k] = "PASS" if ok else "FAIL"
            tol = ROUNDOFF[k]
        elif sch == "legacy" and k in bounds:
            tol = 2.0 * bounds[k] + 1e-15
            verdicts[k] = "PASS" if v <= tol else "FAIL"
        else:
            verdicts[k] = "INFO"; tol = None
        print(f"  {verdicts[k]:4s} {k:9s} {v: .3e}" + (f"  (tol {tol:.1e})" if tol is not None else ""))
    overall = "FAIL" if "FAIL" in verdicts.values() else "PASS"
    out = dict(id=case["id"], case=case, scheme=sch, values=vals, verdicts=verdicts, verdict=overall)
    json.dump(out, open(os.path.join(rundir, "check.json"), "w"), indent=1)
    if do_plot:
        try:
            plot(rundir, lay, snaps, res, case, verdicts)
        except Exception as e:  # plotting must never decide the verdict
            print("  (plot failed:", e, ")")
    print(f"{overall} {case['id']} [{sch}]")
    return out


if __name__ == "__main__":
    check(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
