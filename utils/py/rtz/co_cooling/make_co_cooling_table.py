#!/usr/bin/env python
"""The CO cooling table of RTZ's rtz_co_cooling_model = 'nlte_table' (rtz/rtz_co_cooling.f90).

    net cooling per CO molecule [erg s^-1] = Q(T, n_H, f, Ntil; T_cmb) * D,   D = exp(-E1/T) - exp(-E1/T_cmb)

with E1 = 5.48 K, f = 2 n(H2)/n_H and Ntil = N(CO)/b [cm^-2 (km/s)^-1]. Each node is one non-LTE escape-probability
solve of the CO levels (co_ref.py: the poptrans Newton solver, data set co26b: v = 0, J <= 40 and v = 1, J <= 22 of
the Meudon PDR code, H2 rates of the Meudon files, H of Walker et al. 2015 (v = 0) and Song et al. 2015
(v = 1 -> 0), He of Cecchi-Pestellini et al. 2002; colliders H = (1 - f) n_H, He = y_He n_H, H2 = f n_H / 2 at
ortho : para = 3 : 1; absorption and stimulated emission of the CMB). Q is smooth and positive: D carries the
first level's Boltzmann factor and the zero at T_cmb (near T_cmb, Q comes from two solves at T (1 +- 0.004)).

Default axes (validated in studies/wonjae_bake_eq_20261128/co_cooling_design of RAMSES_dev: p99 ~4% against the
direct solves for molecular-cloud and warm high-z gas, z = 0-30):
  log T 0-3.7 (0.1), log n_H -2 to 12 (0.5), f {0, 0.5, 0.9, 0.99, 0.999, 1}, log Ntil 10-22 (0.5),
  T_cmb = 2.725 x 10^(0.1 i) K, i = 0..20 (z = 0-99).
Build: ~6 s per T_cmb slice on 8 cores (numba threads: NUMBA_NUM_THREADS).

Needs the pop2_transition project (poptrans, its CO data) and pyCALIMA: POPTRANS_DIR, PYCALIMA_SRC (co_ref.py).
The header records the SHA-256 of poptrans/lines.py and of the CO data files, since poptrans has no version tag.

Output (RTZ data directory, co_cooling/co_rtz_v2.bin): unformatted stream, little-endian:
  char[16] 'RTZ_CO_TABLE_V2 ', int32 nTc, nT, nn, nf, nNt, nmeta, float64 E1, qmin, qstep,
  float64 T_cmb[nTc] (ascending), logT[nT], logn_H[nn], f[nf], logNtil[nNt], char[nmeta] metadata (JSON),
  int16 k[nTc][nNt][nf][nn][nT] (C order, i.e. Fortran (nT, nn, nf, nNt, nTc): T fastest),
  log10 Q = qmin + qstep (k + 32768), qstep = (max - min of log10 Q) / 65535 (~3e-4 dex: < 0.04% in Q, against the
  table's ~4% p99). A slice is 2 nT nn nf nNt bytes (0.33 MB); the reader takes only the slices a run needs.

Usage:
  python make_co_cooling_table.py --out co_rtz_v2.bin                  build (default axes) and write
  python make_co_cooling_table.py --out co_rtz_v2.bin --npz built.npz  write from a table built before (npz with
                                                                         logq (tcmb, T, n, f, N), tcmb, lt, ln, f, lnt)
"""
from __future__ import annotations

import argparse
import hashlib
import json
import time
from pathlib import Path

import numpy as np

MAGIC = b"RTZ_CO_TABLE_V2 "
TCMB0 = 2.725
AX_LT = np.round(np.arange(0.0, 3.70001, 0.1), 6)
AX_LN = np.round(np.arange(-2.0, 12.0001, 0.5), 6)
AX_F = np.array([0.0, 0.5, 0.9, 0.99, 0.999, 1.0])
AX_LNT = np.round(np.arange(10.0, 22.0001, 0.5), 6)
AX_TCMB = TCMB0 * 10.0 ** (0.1 * np.arange(21))


def build_slice(co_ref, Tcmb, lt, ln, fax, lnt, tag):
    """log10 Q on the axes at one T_cmb."""
    _, E1, _, _ = co_ref.system(tag)
    LT, LN, F, LNT = np.meshgrid(lt, ln, fax, lnt, indexing="ij")
    T = 10.0 ** LT
    t0 = time.time()
    net, _, _, its = co_ref.net_per_molecule(T, 10.0 ** LN, F, 10.0 ** LNT, Tcmb, tag=tag, full=True)
    D = co_ref.cmb_D(E1, T, Tcmb)
    near = np.abs(T - Tcmb) < 2e-3 * T                      # D ~ 0: Q from two solves around T_cmb
    with np.errstate(divide="ignore", invalid="ignore"):
        Q = net / D
    if near.any():
        q2 = [co_ref.net_per_molecule(T[near] * s, 10.0 ** LN[near], F[near], 10.0 ** LNT[near], Tcmb, tag=tag)
              / co_ref.cmb_D(E1, T[near] * s, Tcmb) for s in (1.004, 1.0 / 1.004)]
        Q[near] = 0.5 * (q2[0] + q2[1])
    bad = ~(Q > 0.0)
    print(f"  T_cmb = {Tcmb:8.3f} K: {T.size} nodes in {time.time() - t0:.1f} s; unconverged {(its > 100).sum()}, "
          f"Q <= 0: {bad.sum()}", flush=True)
    if bad.any():
        raise SystemExit("Q <= 0 at some nodes: refine the solver tolerance or the axes")
    return np.log10(Q), E1


def sources_digest():
    """SHA-256 (first 16 hex) of poptrans/lines.py and of the CO data files it reads."""
    import os
    pop2 = Path(os.environ["POPTRANS_DIR"])
    out = {}
    files = [pop2 / "poptrans" / "lines.py"] + sorted((pop2 / "data" / "rates" / "lines").glob("co*"))
    for f in files:
        if f.is_file():
            out[str(f.relative_to(pop2))] = hashlib.sha256(f.read_bytes()).hexdigest()[:16]
    return out


def quantize(logq):
    """(qmin, qstep, int16 k) with log10 Q = qmin + qstep (k + 32768)."""
    qmin, qmax = float(np.min(logq)), float(np.max(logq))
    qstep = (qmax - qmin) / 65535.0
    k = np.rint((logq - qmin) / qstep) - 32768.0
    return qmin, qstep, np.clip(k, -32768, 32767).astype("<i2")


def write_table(path, tcmb, lt, ln, fax, lnt, logq, E1, meta):
    """logq: (tcmb, T, n, f, N), tcmb ascending."""
    assert np.all(np.diff(tcmb) > 0), "T_cmb must ascend"
    qmin, qstep, k = quantize(logq)
    meta_b = json.dumps(meta, sort_keys=True).encode()
    with open(path, "wb") as fh:
        fh.write(MAGIC)
        np.array([len(tcmb), len(lt), len(ln), len(fax), len(lnt), len(meta_b)], dtype="<i4").tofile(fh)
        np.array([E1, qmin, qstep], dtype="<f8").tofile(fh)
        for ax in (tcmb, lt, ln, fax, lnt):
            np.asarray(ax, dtype="<f8").tofile(fh)
        fh.write(meta_b)
        np.ascontiguousarray(np.transpose(k, (0, 4, 3, 2, 1))).tofile(fh)


def read_table(path):
    """(tcmb, lt, ln, f, lnt, logq (tcmb, T, n, f, N), E1, meta), to check a file."""
    with open(path, "rb") as fh:
        assert fh.read(16) == MAGIC, "not an RTZ CO table"
        nTc, nT, nn, nf, nNt, nmeta = np.fromfile(fh, "<i4", 6)
        E1, qmin, qstep = (float(x) for x in np.fromfile(fh, "<f8", 3))
        axes = [np.fromfile(fh, "<f8", k) for k in (nTc, nT, nn, nf, nNt)]
        meta = json.loads(fh.read(nmeta).decode())
        k = np.fromfile(fh, "<i2", nTc * nT * nn * nf * nNt).reshape(nTc, nNt, nf, nn, nT)
        lq = qmin + qstep * (k.astype(float) + 32768.0)
    return (*axes, np.transpose(lq, (0, 4, 3, 2, 1)), E1, meta)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--npz", help="write from this npz instead of building")
    ap.add_argument("--tag", default="co26b")
    a = ap.parse_args()
    if a.npz:
        d = np.load(a.npz, allow_pickle=False)
        tcmb, lt, ln, fax, lnt = (np.asarray(d[k], float) for k in ("tcmb", "lt", "ln", "f", "lnt"))
        logq = np.asarray(d["logq"], float)
        E1 = float(d["E1"])
        meta = json.loads(str(d["meta"])) if "meta" in d.files else {}
        meta["converted_from"] = Path(a.npz).name
    else:
        import co_ref
        tcmb, lt, ln, fax, lnt = AX_TCMB, AX_LT, AX_LN, AX_F, AX_LNT
        t0 = time.time()
        slices = []
        for tc in tcmb:
            lq, E1 = build_slice(co_ref, tc, lt, ln, fax, lnt, a.tag)
            slices.append(lq)
        logq = np.stack(slices)
        meta = dict(tag=a.tag, y_He=co_ref.Y_HE, ortho_H2=co_ref.ORTHO, solver="poptrans.lines._level_cooling_newton",
                    built=time.strftime("%Y-%m-%d %H:%M"), seconds=round(time.time() - t0, 1))
    try:
        meta["sources_sha256"] = sources_digest()
    except Exception as e:                                       # converting without the poptrans tree
        meta.setdefault("sources_sha256", f"unavailable ({type(e).__name__})")
    meta["definition"] = ("net cooling per CO molecule [erg/s] = 10^logQ * (exp(-E1/T) - exp(-E1/Tcmb)); "
                          "Ntil = N(CO)/b [cm^-2/(km/s)]; f = 2 n(H2)/n_H")
    write_table(a.out, tcmb, lt, ln, fax, lnt, logq, E1, meta)
    back = read_table(a.out)
    err = np.max(np.abs(back[5] - logq))
    print(f"wrote {a.out}: {len(tcmb)} T_cmb ({tcmb[0]:.3f}-{tcmb[-1]:.3f} K) x {logq[0].size} nodes, "
          f"{Path(a.out).stat().st_size / 1e6:.1f} MB; int16 round trip max |d log10 Q| = {err:.2e}")


if __name__ == "__main__":
    main()
