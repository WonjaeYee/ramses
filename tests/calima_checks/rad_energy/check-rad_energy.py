#!/usr/bin/env python3
"""The radiation energy budget of the CALIMA grains and PAHs (rad_energy.nml).

    check-rad_energy.py [<ramses exe>] [--nml rad_energy.nml]

Run in the directory of the finished rad_energy.nml run. The box is uniform, periodic, at fixed T, and its gas
absorbs no photon: every photon the grains and PAHs absorb must come back in the IR group, so the total radiation
energy E = sum_g egy_g N_g stays constant while the starlight (groups 2-4 at t = 0) is absorbed. With the executable, the script
also runs here, in subdirectories:
  peh   pah_pe_heating=.true. (the full PAH PEH model on the local groups): the photo-electrons take part of what
        the PAHs absorb, so E may fall by a few % of what the PAHs absorb, but must not rise;
  isrf  pah_pe_heating=.true., pah_pe_heating_isrf=.true. (the ISRF-table PEH): reported only (its re-emission
        comes from the tables at the local G0, not from the photons removed);
  nopah no PAHs: the grains alone, reported (the PAHs' share of the absorption).
Each check prints PASS:/FAIL:, and the script ends with RESULT: PASS or RESULT: FAIL.
Before fix/calima-harley-review the base run lost the PAHs' absorbed energy (Prad_pah = 0 without PEH) and the
peh run gained up to (4 pi - 1) times it (a solid-angle factor in the PAH rates).
"""
import argparse
import glob
import os
import re
import shutil
import subprocess
import sys

import numpy as np

TOL_BASE = 2e-3   # |E(t) - E(0)| / absorbed(t): the grains and PAHs return what they absorb
PEH_MAX_LOSS = 0.10   # peh: (E(0) - E(t)) / absorbed by the PAHs(t), the photo-electrons' share, at most
PEH_MAX_GAIN = 2e-3   # peh: and no gain beyond round-off/time discretisation (relative to all absorbed)


def read_info(path):
    txt = open(path).read()
    out = {k: float(re.search(rf"^\s*{k}\s*=\s*(\S+)", txt, re.M).group(1))
           for k in ("nGroups", "nRTvar", "unit_np", "unit_pf", "rt_c_frac")}
    out["egy"] = np.array([float(v) for v in re.findall(r"^\s*egy\s+\[eV\]\s*=\s*(\S+)", txt, re.M)])
    out["time"] = float(re.search(r"^time\s*=\s*(\S+)", open(path.replace("info_rt_", "info_")).read(), re.M).group(1))
    return out


def records(buf):
    i = 0
    while i < len(buf):
        (m,) = np.frombuffer(buf, dtype=np.int32, count=1, offset=i)
        yield i + 4, m
        i += 8 + m


def photon_density(outdir, ndim=1):
    """Mean photon density of each group over the leaf cells of a uniform grid [cm^-3]."""
    tag = outdir.rstrip("/")[-5:]
    info = read_info(os.path.join(outdir, f"info_rt_{tag}.txt"))
    ng, nrt = int(info["nGroups"]), int(info["nRTvar"])
    buf = open(os.path.join(outdir, f"rt_{tag}.out00001"), "rb").read()
    rec = records(buf)
    hdr = [next(rec) for _ in range(6)]
    ncpu, _, _, nlevelmax, nboundary = [int(np.frombuffer(buf, np.int32, 1, off)[0]) for off, _ in hdr[:5]]
    t2d = 2 ** ndim
    cells = []
    for ilevel in range(1, nlevelmax + 1):
        for ib in range(nboundary + ncpu):
            next(rec)
            off, _ = next(rec)
            ncache = int(np.frombuffer(buf, np.int32, 1, off)[0])
            if ncache == 0:
                continue
            var = np.empty((ncache, t2d, nrt))
            for ind in range(t2d):
                for iv in range(nrt):
                    off, nb = next(rec)
                    var[:, ind, iv] = np.frombuffer(buf, np.float64, ncache, off)
            if ib < ncpu and ilevel == nlevelmax:
                cells.append(var.reshape(ncache * t2d, nrt))
    c = np.concatenate(cells).reshape(-1, ng, 1 + ndim)
    # photon_flux_NN is rt_c * Np in unit_pf * unit_np
    Np = c[:, :, 0] * info["unit_pf"] * info["unit_np"] / (info["rt_c_frac"] * 2.99792458e10)
    return Np.mean(axis=0), info


def budget(run_dir):
    """t [code], E [eV cm^-3], E_uv (every group but the IR one) at every output, and E_ir (group 1)."""
    rows = []
    for o in sorted(glob.glob(os.path.join(run_dir, "output_0*"))):
        N, info = photon_density(o)
        e = info["egy"] * N
        rows.append((info["time"], e.sum(), e[1:].sum(), e[0]))
    return np.array(rows)


def set_keys(text, sets):
    """key=value in the namelist group of the key ('GROUP:key=value'): replaced, or added at the group's start."""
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
        rc = subprocess.call([os.path.abspath(exe), nml], cwd=d, stdout=fh, stderr=subprocess.STDOUT)
    if rc != 0 or not glob.glob(os.path.join(d, "output_0*")):
        print(f"FAIL: variant {name} did not run (exit {rc}; see {d}/run.log)")
        return None
    return budget(d)


def report(name, b):
    E0, Euv0 = b[0, 1], b[0, 2]
    print(f"  {name:6s} t[kyr]  absorbed/E_uv(0)  (E-E0)/absorbed   E_ir/E")
    for t, E, Euv, Eir in b[1:]:
        A = Euv0 - Euv
        print(f"  {'':6s} {t*1e3:6.2f}  {A/Euv0:12.4f}  {(E-E0)/max(A,1e-300):+15.3e}  {Eir/E:10.4f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("exe", nargs="?")
    ap.add_argument("--nml", default="rad_energy.nml")
    a = ap.parse_args()
    ok = True

    base = budget(".")
    report("base", base)
    A = base[0, 2] - base[1:, 2]
    dev = np.abs(base[1:, 1] - base[0, 1]) / A
    if A[-1] / base[0, 2] < 0.5:
        print(f"FAIL: base: only {A[-1]/base[0,2]:.2f} of the UV absorbed by the end (the test needs most of it)")
        ok = False
    if dev.max() <= TOL_BASE:
        print(f"PASS: base (PAH PEH off): the grains and PAHs return what they absorb, |dE|/absorbed <= {dev.max():.2e}")
    else:
        print(f"FAIL: base (PAH PEH off): |dE|/absorbed up to {dev.max():.3e} (> {TOL_BASE:g}): "
              f"absorbed energy {'lost' if (base[1:,1]-base[0,1]).min() < 0 else 'created'}")
        ok = False

    if a.exe:
        nopah = run_variant("nopah", a.exe, a.nml, ["INIT_PARAMS:var_region(1,12)=0.0", "INIT_PARAMS:var_region(1,13)=0.0"])
        peh = run_variant("peh", a.exe, a.nml, ["CALIMA_PARAMS:pah_pe_heating=.true."])
        isrf = run_variant("isrf", a.exe, a.nml, ["CALIMA_PARAMS:pah_pe_heating=.true.",
                                                  "CALIMA_PARAMS:pah_pe_heating_isrf=.true."])
        if nopah is not None:
            report("nopah", nopah)
            share = 1 - (nopah[0, 2] - nopah[1, 2]) / (base[0, 2] - base[1, 2])
            print(f"  the PAHs' share of the absorption over the first output: {share:.3f}")
        else:
            ok = False
        if peh is not None:
            report("peh", peh)
            Ap = peh[0, 2] - peh[1:, 2]
            dE = peh[1:, 1] - peh[0, 1]
            # what the PAHs absorb: the absorbed energy minus that of the grains alone (nopah), at each output
            Apah = Ap - (nopah[0, 2] - nopah[1:, 2]) if nopah is not None else Ap
            gain = (dE / Ap).max()
            loss = (-dE / np.maximum(Apah, 1e-300)).max()
            if gain <= PEH_MAX_GAIN and loss <= PEH_MAX_LOSS:
                print(f"PASS: peh (full PAH PEH): no energy created (max gain {gain:+.2e} of absorbed), "
                      f"photo-electrons take <= {loss:.3f} of the PAHs' absorption")
            else:
                print(f"FAIL: peh (full PAH PEH): gain {gain:+.3e} of absorbed (max {PEH_MAX_GAIN:g}), "
                      f"loss {loss:.3e} of the PAHs' absorption (max {PEH_MAX_LOSS:g})")
                ok = False
        else:
            ok = False
        if isrf is not None:
            report("isrf", isrf)
            dE = (isrf[1:, 1] - isrf[0, 1]) / (isrf[0, 2] - isrf[1:, 2])
            print(f"  isrf (ISRF-table PEH, not checked): (E-E0)/absorbed from {dE.min():+.3e} to {dE.max():+.3e}")
    print("RESULT: PASS" if ok else "RESULT: FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
