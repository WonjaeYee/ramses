#!/usr/bin/env python3
"""One-cell CALIMA checks on the standalone driver's log (dust_onecell.nml; calima/dust_test.f90).

    check-dust_onecell.py [<ramses exe>] [--nml dust_onecell.nml]

Run in the directory of the finished dust_onecell.nml run (its dust_onecell_test.log). Checks:
  pah_charge  the '# PAHCHG' lines: compute_pah_charge_equilibrium and compute_pah_peh_equilibrium share one rate
              model, so their charge distributions must agree to round-off (before fix/calima-harley-review the PEH
              one took the PAH size in microns: its neutral and cation ionisation potentials were both 3.9 eV);
  split       only processes that move mass between bins are on, so the gas-phase elements must not change
              (relative to each element's total, gas + grains), nor the grains' total mass: dust_solver_type 4.
              (dust_solver_type 2 moves ~1e-3 of the carbon from the gas into the grains here: Harley's #9.)
With the executable, the script also runs here, in subdirectories:
  shatter     grain shattering in warm diffuse gas (shattering_test.nml's state), type 4. Fragments below the smallest
              bin go back to the gas (chi_frag_dest_out), so here each element's gas + grains must not change;
  type2, shatter_type2   the same with dust_solver_type 2: reported, not checked;
  ref         RK54 with errmax 1e-6 and 10x the steps: type 4's bins within ACC_TOL of it (the bins holding more
              than 1e-6 of the grain + PAH mass), at the type-4 output times.
Each check prints PASS:/FAIL:, and the script ends with RESULT: PASS or RESULT: FAIL.
"""
import argparse
import os
import re
import shutil
import subprocess
import sys

import numpy as np

CHG_TOL = 1e-12    # |f_chg - f_peh|, absolute (fractions)
SPLIT_TOL = 1e-10  # gas-phase change of an element / its total; grains' total change / itself (the log rows carry 17 digits)
ACC_TOL = 2e-2     # type 4 vs the converged RK54 run, relative, per bin
NUM = r"[-+]?\d*\.?\d+(?:[EeDd][-+]?\d+)?"


def parse(path):
    h = {"gas_mass": {}, "bin_el": {}, "pahchg": [], "npah": 0, "ndust": 0}
    rows = []
    for line in open(path):
        if line.startswith("# PAHCHG "):
            v = line.split()
            i_chg, i_peh, i_eff = v.index("chg"), v.index("peh"), v.index("Pinj/Pabs")
            h["pahchg"].append((int(v[3]), float(v[5]), float(v[7]), float(v[9]),
                                np.array(v[i_chg + 1:i_peh], float), np.array(v[i_peh + 1:i_eff], float),
                                float(v[i_eff + 1])))
            continue
        if line.startswith("#"):
            m = re.match(rf"# GasElement (\d+) atomic_number =\s+(-?\d+) mass_g =\s+({NUM})", line)
            if m:
                h["gas_mass"][int(m.group(1))] = max(float(m.group(3).replace("D", "E")), 0.0)   # -1: an empty slot
            m = re.match(rf"# Bin (\d+) element (\d+) index =\s+(\d+) mfraction =\s+({NUM})", line)
            if m:
                h["bin_el"].setdefault(int(m.group(1)), []).append((int(m.group(3)), float(m.group(4))))
            m = re.match(r"# (npah|ndust) = (\d+)", line)
            if m:
                h[m.group(1)] = int(m.group(2))
            continue
        if line.strip():
            rows.append([float(x.replace("D", "E")) for x in line.split()])
    a = np.array(rows)
    nel = len(h["gas_mass"])
    h["t"] = a[:, 0]
    h["gas"] = a[:, 2:2 + nel] * np.array([h["gas_mass"][i + 1] for i in range(nel)])   # g cm^-3
    h["dust"] = a[:, 2 + nel:2 + nel + h["ndust"]]
    h["pah"] = a[:, 2 + nel + h["ndust"]:2 + nel + h["ndust"] + h["npah"]]
    return h


def element_totals(h):
    """Each element's mass in the grains (g cm^-3) at every output; the PAHs are pure carbon (element 6)."""
    nel = h["gas"].shape[1]
    tot = np.zeros_like(h["gas"])
    for b, els in h["bin_el"].items():
        for iel, f in els:
            tot[:, iel - 1] += h["dust"][:, b - 1] * f
    tot[:, 5] += h["pah"].sum(axis=1)
    return tot


def check_split(name, h, report_only=False, gas_fixed=True):
    """gas_fixed: no process exchanges mass with the gas, so each element's gas phase and the grains' total must not
    change. Otherwise each element's gas + grains must not change."""
    solid = element_totals(h)
    total = h["gas"][0] + solid[0]
    present = np.where(total > 0)[0]
    dgas = np.abs(h["gas"][:, present] - h["gas"][0, present]).max(axis=0) / total[present]
    del_ = np.abs((h["gas"] + solid)[:, present] - total[present]).max(axis=0) / total[present]
    grains = h["dust"].sum(axis=1) + h["pah"].sum(axis=1)
    dgr = np.abs(grains - grains[0]).max() / grains[0]
    moved = np.abs(np.diff(np.c_[h["dust"], h["pah"]], axis=0)).sum() / grains[0]
    worst = present[np.argmax(dgas)] + 1
    msg = (f"{name}: gas-phase change {dgas.max():.2e} of the element's total (element {worst}), "
           f"grains' total {dgr:.2e}, gas + grains {del_.max():.2e}; mass moved between bins {moved:.2f} of the grains")
    if report_only:
        print(f"  {msg} (reported)")
        return True
    if gas_fixed:
        ok = dgas.max() <= SPLIT_TOL and dgr <= SPLIT_TOL
    else:
        ok = del_.max() <= SPLIT_TOL
    print(("PASS: " if ok else "FAIL: ") + msg + ("" if ok else f" (tolerance {SPLIT_TOL:g})"))
    if moved < 1e-3:
        print(f"FAIL: {name}: the bins hardly exchange mass ({moved:.1e}): the split check means nothing here")
        ok = False
    return ok


def set_keys(text, sets):
    for s in sets:
        grp, _, kv = s.partition(":")
        key, _, val = kv.partition("=")
        m = re.search(rf"(?msi)^&{grp}\b.*?^/", text)
        blk = m.group(0)
        pat = rf"(?mi)^(\s*){re.escape(key)}(\s*=).*$"
        if re.search(pat, blk):
            blk2 = re.sub(pat, lambda mm: f"{mm.group(1)}{key}{mm.group(2)}{val}", blk)
        else:
            blk2 = re.sub(rf"(?mi)^(&{grp}\b.*)$", lambda mm: mm.group(1) + f"\n{key}={val}", blk, count=1)
        text = text[:m.start()] + blk2 + text[m.end():]
    return text


def run_variant(name, exe, nml, sets):
    d = os.path.abspath(f"variant_{name}")
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    for f in ("rtz_data", "SEDtables"):
        if os.path.exists(f):
            os.symlink(os.path.abspath(f), os.path.join(d, f))
    open(os.path.join(d, nml), "w").write(set_keys(open(nml).read(), sets))
    with open(os.path.join(d, "run.log"), "w") as fh:
        subprocess.call([os.path.abspath(exe), nml], cwd=d, stdout=fh, stderr=subprocess.STDOUT)
    log = os.path.join(d, "dust_onecell_test.log")
    if not os.path.exists(log) or "# cpu_s" not in open(log).read():
        print(f"FAIL: variant {name} did not finish (see {d}/run.log)")
        return None
    return parse(log)


SHATTER = ["CALIMA_PARAMS:test_nH=1.0d1", "CALIMA_PARAMS:test_Tk=8.0d3", "CALIMA_PARAMS:test_ne=1.0d-1",
           "CALIMA_PARAMS:test_mu=1.2d0", "CALIMA_PARAMS:test_nsteps=100", "CALIMA_PARAMS:test_dt=1.0d6",
           "CALIMA_PARAMS:dust_coagulation=.false.", "CALIMA_PARAMS:dust_shattering=.true.",
           "CALIMA_PARAMS:pah_coalescence=.false.", "CALIMA_PARAMS:pah_cluster_evaporation=.false.",
           "CALIMA_PARAMS:pah_freezing=.false."]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("exe", nargs="?")
    ap.add_argument("--nml", default="dust_onecell.nml")
    a = ap.parse_args()
    ok = True
    if not os.path.exists("dust_onecell_test.log") or "# cpu_s" not in open("dust_onecell_test.log").read():
        print("FAIL: no finished dust_onecell_test.log (the driver did not run, or stopped early)")
        print("RESULT: FAIL")
        return 1
    h = parse("dust_onecell_test.log")

    # 1. PAH charges of the two routines
    if not h["pahchg"]:
        print("FAIL: pah_charge: no '# PAHCHG' lines (a build without RT, or a driver without the check)")
        ok = False
    else:
        d = max(np.abs(c - p).max() for _, _, _, _, c, p, _ in h["pahchg"])
        eff = [e for *_, e in h["pahchg"]]
        cat = max(c[2:].sum() for _, _, _, _, c, _, _ in h["pahchg"])
        msg = (f"pah_charge: the charge-only and PEH routines' PAH charges differ by {d:.2e} at most "
               f"({len(h['pahchg'])} fields; cation fraction up to {cat:.3f}; PEH photo-electron share of the "
               f"absorbed power {min(eff):.3f}-{max(eff):.3f})")
        if d <= CHG_TOL:
            print("PASS: " + msg)
        else:
            print("FAIL: " + msg + f" (tolerance {CHG_TOL:g})")
            ok = False

    # 2. the dust/gas split, type 4
    ok &= check_split("split (coagulation + PAH coalescence, cluster evaporation, freezing)", h)

    if a.exe:
        sh = run_variant("shatter", a.exe, a.nml, SHATTER)
        ok = ok and sh is not None and check_split("split (shattering; elements, gas + grains)", sh, gas_fixed=False)
        for name, sets in (("type2", []), ("shatter_type2", SHATTER)):
            v = run_variant(name, a.exe, a.nml, sets + ["CALIMA_PARAMS:dust_solver_type=2"])
            if v is not None:
                check_split(f"{name} (dust_solver_type=2)", v, report_only=True)
        ref = run_variant("ref", a.exe, a.nml, ["CALIMA_PARAMS:dust_solver_type=3", "CALIMA_PARAMS:errmax=1d-6",
                                                "CALIMA_PARAMS:test_nsteps=5000", "CALIMA_PARAMS:test_dt=1.0d3"])
        if ref is None:
            ok = False
        else:
            # the reference's rows at the type-4 output times (both logs start with the t = 0 row)
            idx = np.searchsorted(ref["t"], h["t"])
            keep = idx < len(ref["t"])
            idx, keep = idx[keep], np.where(keep)[0]
            keep, idx = keep[np.isclose(ref["t"][idx], h["t"][keep], rtol=1e-9)], idx[np.isclose(ref["t"][idx], h["t"][keep], rtol=1e-9)]
            if len(keep) < 2:
                print("FAIL: accuracy: the reference run has no rows at the type-4 output times")
                print("RESULT: FAIL")
                return 1
            y4 = np.c_[h["dust"], h["pah"]][keep]
            yr = np.c_[ref["dust"], ref["pah"]][idx]
            big = yr.max(axis=0) > 1e-6 * yr[0].sum()
            err = (np.abs(y4[:, big] - yr[:, big]) / np.maximum(yr[:, big], 1e-300)).max()
            msg = f"accuracy: dust_solver_type 4 against RK54 (errmax 1e-6, dt/10): {err:.2e} at most over the bins"
            print(("PASS: " if err <= ACC_TOL else "FAIL: ") + msg + ("" if err <= ACC_TOL else f" (tolerance {ACC_TOL:g})"))
            ok &= err <= ACC_TOL
    print("RESULT: PASS" if ok else "RESULT: FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
