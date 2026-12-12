"""tests/dust_gsd/refusals: the NGSD=1 start-up refusals (calima/dust_init.f90, check_params_dust) fire.

Each case is the passive-scalar suite's first gsd case (set HHeCO_gsd, uniform grid) with one switch that NGSD=1
refuses added to &CALIMA_PARAMS. PASS if the run stops at start-up (no 'Fine step' line) and its log carries the
switch's own 'Error: ...' line. A control run (the same case, no switch) must reach its first step with no 'Error:'
line, so that a refusal cannot pass by the case failing for another reason; it is stopped after its first steps.

Refused at NGSD=1 (merged audit CODE D1): dust_SNdest, dust_inSN, dust_inSNIa, dust_inSW, dust_shattering_SN.

    python run_refusals.py EXE TABLES OUTDIR

EXE: an NGSD=1 build of the passive-scalar suite's HHeCO_gsd set, 1-D (tests/passive_scalars/build.sh <tree>
HHeCO_gsd 1 <exe>); TABLES: a gsd_tables_dir the build starts with (since process 5 an NGSD=1 build with RT reads
the pseudo-bin optics there: the regressions' tables_p3b_hheco). Needs $RTZ_DATA, as the suite.
"""
import argparse
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "passive_scalars", "common"))
import ps_cases as C  # noqa: E402
import ps_run  # noqa: E402

# (label, the &CALIMA_PARAMS lines, the error line it must print)
SWITCHES = [(s, f"{s}=.true.\n", rf"Error: {s} is not available with NGSD=1")
            for s in ("dust_SNdest", "dust_inSN", "dust_inSNIa", "dust_inSW", "dust_shattering_SN")]
STEP = re.compile(r"^ Fine step=", re.M)
ERROR = re.compile(r"^ *Error:.*$", re.M)


def base_case(tables):
    c = dict(next(c for c in C.gsd_cases() if c.get("grid") == "uniform"))
    c["calima_extra"] = f"gsd_tables_dir='{tables}'\n"
    return c


def run(case, exe, d, timeout):
    nml = ps_run.prepare(case, d)
    env = dict(os.environ, GFORTRAN_UNBUFFERED_ALL="1")
    with open(os.path.join(d, "run.log"), "w") as lg:
        r = subprocess.run(["timeout", str(timeout), os.path.abspath(exe), os.path.basename(nml)], cwd=d, stdout=lg,
                           stderr=subprocess.STDOUT, env=env)
    return r.returncode, open(os.path.join(d, "run.log"), errors="replace").read()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("exe"); ap.add_argument("tables"); ap.add_argument("out")
    a = ap.parse_args()
    tables = os.path.abspath(a.tables).rstrip("/") + "/"
    base = base_case(tables)
    lines, ok = [], True
    # the control: reaches its first step, no error line (stopped by the timeout after that)
    rc, log = run(base, a.exe, os.path.join(a.out, "control"), 60)
    errs = ERROR.findall(log)
    good = bool(STEP.search(log)) and not errs
    ok &= good
    lines.append(f"  {'PASS' if good else 'FAIL'} control              exit {rc}, "
                 f"{'reaches a step' if STEP.search(log) else 'no step'}, {len(errs)} error lines"
                 + (f": {errs[0].strip()}" if errs else ""))
    for lab, extra, msg in SWITCHES:
        c = dict(base, calima_extra=base["calima_extra"] + extra)
        rc, log = run(c, a.exe, os.path.join(a.out, lab), 60)
        hit = re.search(msg, log)
        stopped = not STEP.search(log)
        good = bool(hit) and stopped
        ok &= good
        lines.append(f"  {'PASS' if good else 'FAIL'} {lab:20s} exit {rc}, "
                     f"{'stopped at start-up' if stopped else 'ran a step'}, "
                     f"{'its error line' if hit else 'no error line for it'}")
    txt = "\n".join(["tests/dust_gsd/refusals: the NGSD=1 start-up refusals"] + lines + ["PASS" if ok else "FAIL"])
    os.makedirs(a.out, exist_ok=True)
    open(os.path.join(a.out, "refusals_summary.txt"), "w").write(txt + "\n")
    print(txt)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
