"""tests/dust_gsd/refusals: the NGSD=1 start-up refusals fire.

Each case is the passive-scalar suite's first gsd case (set HHeCO_gsd, uniform grid) with one change that NGSD=1
refuses. PASS if the run stops at start-up (no 'Fine step' line) and its log carries the case's own error line. A
control run (the same case, nothing changed) must reach its first step with no error line, so that a refusal cannot
pass by the case failing for another reason; it is stopped after its first steps.

- The switches (calima/dust_init.f90, check_params_dust; merged audit CODE D1): dust_SNdest, dust_inSN, dust_inSNIa,
  dust_inSW, dust_shattering_SN, each added to &CALIMA_PARAMS; and (CODE C4) gsd_coulomb_explosion=.false. with the
  field emission left on (its default: the emission needs the explosion's samples).
- The table contract (calima/dust_gsd_optics.f90, gsd_optics_init; merged audit CODE B2): a copy of TABLES (every
  file a symlink) where one table is another layout's of the same bin count, or lacks its contract:
  - tdust_edges: chain 2's T_d table is chain 1's (the same two bins on other edges);
  - tdust_material: chain 2's T_d table with its material line 'silicate';
  - tdust_rho: chain 2's T_d table at another density (3.3);
  - optics_edges: dust bin 3's pseudo-bin 1 optics is dust bin 1's;
  - optics_pseudo: dust bin 3's pseudo-bins 1 and 2 swapped;
  - tdust_no_contract: chain 1's T_d table without its contract lines (a table written before them).

    python run_refusals.py EXE TABLES OUTDIR

EXE: an NGSD=1 build of the passive-scalar suite's HHeCO_gsd set, 1-D (tests/passive_scalars/build.sh <tree>
HHeCO_gsd 1 <exe>); TABLES: a gsd_tables_dir of the HHeCO sets' layout the build starts with (their two carbon
chains, with the contract lines: pyCALIMA gsd.export_ramses from its B2 commit on). Needs $RTZ_DATA, as the suite.
"""
import argparse
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "passive_scalars", "common"))
import ps_cases as C  # noqa: E402
import ps_run  # noqa: E402

# (label, the &CALIMA_PARAMS lines, the error line it must print)
SWITCHES = [(s, f"{s}=.true.\n", rf"Error: {s} is not available with NGSD=1")
            for s in ("dust_SNdest", "dust_inSN", "dust_inSNIa", "dust_inSW", "dust_shattering_SN")]
# the field emission (on by default) without the Coulomb explosion, whose samples it erodes along (CODE C4)
SWITCHES.append(("emission_no_explosion", "gsd_coulomb_explosion=.false.\n",
                 r"Error: gsd_field_emission needs gsd_coulomb_explosion"))


def _same(src):
    return lambda txt, base: open(os.path.join(base, src)).read()


def _sub(pat, rep):
    return lambda txt, base: re.sub(pat, rep, txt, count=1, flags=re.M)


def _strip_contract(txt, base):
    return "".join(ln for ln in txt.splitlines(keepends=True) if not ln.startswith("#@"))


# (label, {file: its new text from (its text, TABLES)}, the error line it must print)
TABLE_CASES = [
    ("tdust_edges", {"gsd_tdust_Chain_02.dat": _same("gsd_tdust_Chain_01.dat")},
     r"gsd_tdust_Chain_02\.dat is for another layout: a_edges"),
    ("tdust_material", {"gsd_tdust_Chain_02.dat": _sub(r"^#@ material .*$", "#@ material silicate")},
     r"gsd_tdust_Chain_02\.dat is for another layout: material"),
    ("tdust_rho", {"gsd_tdust_Chain_02.dat": _sub(r"^#@ rho .*$", "#@ rho 3.3")},
     r"gsd_tdust_Chain_02\.dat is for another layout: rho"),
    ("optics_edges", {"gsd_optics_DustBin_03_P1.txt": _same("gsd_optics_DustBin_01_P1.txt")},
     r"gsd_optics_DustBin_03_P1\.txt is for another layout: a_edges"),
    ("optics_pseudo", {"gsd_optics_DustBin_03_P1.txt": _same("gsd_optics_DustBin_03_P2.txt"),
                       "gsd_optics_DustBin_03_P2.txt": _same("gsd_optics_DustBin_03_P1.txt")},
     r"gsd_optics_DustBin_03_P1\.txt is for another layout: pseudo"),
    ("tdust_no_contract", {"gsd_tdust_Chain_01.dat": _strip_contract},
     r"gsd_tdust_Chain_01\.dat has no contract line #@ gsd_contract"),
]
STEP = re.compile(r"^ Fine step=", re.M)
ERROR = re.compile(r"^ *(Error:|ERROR|CALIMA GSD: .*(another layout|no contract)).*$", re.M)


def base_case(tables):
    c = dict(next(c for c in C.gsd_cases() if c.get("grid") == "uniform"))
    c["calima_extra"] = f"gsd_tables_dir='{tables}'\n"
    return c


def edited_tables(tables, d, edits):
    """A copy of TABLES in d (symlinks) with the edited files written in place of theirs."""
    if os.path.exists(d):
        shutil.rmtree(d)
    os.makedirs(d)
    for f in os.listdir(tables):
        if f not in edits:
            os.symlink(os.path.realpath(os.path.join(tables, f)), os.path.join(d, f))
    for f, how in edits.items():
        txt = open(os.path.join(tables, f)).read()
        open(os.path.join(d, f), "w").write(how(txt, tables))
    return d.rstrip("/") + "/"


def run(case, exe, d, timeout):
    nml = ps_run.prepare(case, d)
    env = dict(os.environ, GFORTRAN_UNBUFFERED_ALL="1")
    with open(os.path.join(d, "run.log"), "w") as lg:
        r = subprocess.run(["timeout", str(timeout), os.path.abspath(exe), os.path.basename(nml)], cwd=d, stdout=lg,
                           stderr=subprocess.STDOUT, env=env)
    return r.returncode, open(os.path.join(d, "run.log"), errors="replace").read()


def refused(lab, case, exe, d, msg):
    rc, log = run(case, exe, d, 60)
    hit = re.search(msg, log)
    stopped = not STEP.search(log)
    good = bool(hit) and stopped
    return good, (f"  {'PASS' if good else 'FAIL'} {lab:20s} exit {rc}, {'stopped at start-up' if stopped else 'ran a step'}, "
                  f"{'its error line' if hit else 'no error line for it'}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("exe"); ap.add_argument("tables"); ap.add_argument("out")
    a = ap.parse_args()
    tables = os.path.abspath(a.tables).rstrip("/") + "/"
    out = os.path.abspath(a.out)
    base = base_case(tables)
    lines, ok = [], True
    # the control: reaches its first step, no error line (stopped by the timeout after that)
    rc, log = run(base, a.exe, os.path.join(out, "control"), 60)
    errs = ERROR.findall(log)
    good = bool(STEP.search(log)) and not errs
    ok &= good
    lines.append(f"  {'PASS' if good else 'FAIL'} control              exit {rc}, "
                 f"{'reaches a step' if STEP.search(log) else 'no step'}, {len(errs)} error lines")
    for lab, extra, msg in SWITCHES:
        c = dict(base, calima_extra=base["calima_extra"] + extra)
        good, ln = refused(lab, c, a.exe, os.path.join(out, lab), msg)
        ok &= good
        lines.append(ln)
    for lab, edits, msg in TABLE_CASES:
        t = edited_tables(tables, os.path.join(out, lab, "tables"), edits)
        c = dict(base, calima_extra=f"gsd_tables_dir='{t}'\n")
        good, ln = refused(lab, c, a.exe, os.path.join(out, lab), msg)
        ok &= good
        lines.append(ln)
    txt = "\n".join(["tests/dust_gsd/refusals: the NGSD=1 start-up refusals"] + lines + ["PASS" if ok else "FAIL"])
    os.makedirs(out, exist_ok=True)
    open(os.path.join(out, "refusals_summary.txt"), "w").write(txt + "\n")
    print(txt)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
