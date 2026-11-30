"""tests/passive_scalars/gsd: the two-moment GSD's state (NGSD=1, calima/dust_gsd.f90) through the hydro step and AMR.

Every case of ps_cases.gsd_cases runs twice from the same initial conditions: with the NGSD=1 build (set HHeCO_gsd)
and with its NGSD=0 twin (set HHeCO, the same bins without their numbers). PASS if
- every field the twin has (rho, velocity, pressure, every passive scalar) is bit for bit the same in both runs, at
  every output: the number slots are passive and change nothing else (not in the cases with thermal sputtering,
  which NGSD=1 does by the GSD cell operator, RAMSES process 3: there the invariants below only);
- the GSD run passes ps_check, with the GSD metrics held to round-off: no bin's mean grain mass leaves the bin
  (gsd_real), a uniform in-bin state stays uniform (gsd_state), and every slot's box mass, the numbers' included, is
  conserved (slot).

    python run_gsd.py EXEDIR LABEL OUTDIR [--quick] [--match SUBSTR]

EXEDIR holds <prefix>_HHeCO_1d and <prefix>_HHeCO_gsd_1d (prefix: the label, as ps_run.py; 'mhd' for the MHD
builds, run with hlld).
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "common"))
import ps_cases as C  # noqa: E402
import ps_check  # noqa: E402
import ps_run  # noqa: E402


def twin_differences(gsd_dir, twin_dir):
    """The fields of the twin that differ from the GSD run's at some output (empty: bit for bit the same)."""
    s1, s2 = ps_check.load(gsd_dir), ps_check.load(twin_dir)
    if len(s1) != len(s2):
        return [f"{len(s1)} outputs against {len(s2)}"]
    bad = []
    for n, (d1, d2) in enumerate(zip(s1, s2)):
        for k, v2 in d2.items():
            if not isinstance(v2, np.ndarray):
                continue
            v1 = d1.get(k)
            if v1 is None or v1.shape != v2.shape or not np.array_equal(v1, v2):
                bad.append(f"{k} (output {n + 1})")
    return sorted(set(bad))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("exes"); ap.add_argument("label"); ap.add_argument("out")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--match", default="")
    a = ap.parse_args()
    prefix = ps_run.PREFIX.get(a.label, a.label)
    results = []
    for case in [c for c in C.gsd_cases(quick=a.quick) if a.match in c["id"]]:
        twin = dict(case, set="HHeCO")
        rundir = os.path.join(a.out, a.label, "gsd", case["id"])
        exe_g = os.path.join(a.exes, f"{prefix}_HHeCO_gsd_1d")
        exe_t = os.path.join(a.exes, f"{prefix}_HHeCO_1d")
        rc_g, dt = ps_run.run(case, exe_g, os.path.join(rundir, "gsd"), a.label)
        rc_t, _ = ps_run.run(twin, exe_t, os.path.join(rundir, "twin"), a.label)
        if rc_g or rc_t:
            print(f"FAIL {case['id']}: exit {rc_g} (gsd), {rc_t} (twin)")
            results.append(dict(id=case["id"], verdict="FAIL", error="exit")); continue
        print(f"--- {case['id']} ({dt:.1f} s)")
        r = ps_check.check(os.path.join(rundir, "gsd"), do_plot=False)
        if "dust_sputtering=.true." in case.get("calima_extra", ""):
            # NGSD=1 sputters the grains by the GSD cell operator (process 3): the twin differs by design
            print("  SKIP twin      (thermal sputtering: the GSD remap with NGSD=1, the ODE in the twin)")
            r["twin"] = "SKIP"
        elif case.get("drift"):
            # NGSD=1 drifts N and M per moment (process 2), NGSD=0 one TVA per bin: the twin differs by design
            print("  SKIP twin      (drift: the per-moment TVA with NGSD=1)")
            r["twin"] = "SKIP"
        else:
            diff = twin_differences(os.path.join(rundir, "gsd"), os.path.join(rundir, "twin"))
            print(f"  {'PASS' if not diff else 'FAIL'} twin      " + ("bit for bit" if not diff else ", ".join(diff[:6])))
            r["twin"] = "PASS" if not diff else "FAIL"
            if diff:
                r["verdict"] = "FAIL"
        results.append(r)
    os.makedirs(os.path.join(a.out, a.label, "gsd"), exist_ok=True)
    json.dump(results, open(os.path.join(a.out, a.label, "gsd", "summary.json"), "w"), indent=1)
    n_fail = sum(r["verdict"] != "PASS" for r in results)
    print(f"gsd: {len(results) - n_fail} PASS, {n_fail} FAIL")


if __name__ == "__main__":
    main()
