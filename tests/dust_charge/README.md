# WDB06rt / LG5 grain-charge drivers

Stand-alone drivers of the CALIMA grain-charge solvers of `calima/dust_charging.f90` (`charging_model='WDB06rt'`):
`rtgroups_solve_bin` (WDB06rt) and `rtgroups_solve_lg` (the lattice closure LG5, `rtg_lattice`). They read cell
states from a file of 68-double records (the layout below) and solve each bin as `dust_interface` does.

| file | |
|---|---|
| `lgx_bench.f90` | every bin solved at each cell state: <Z>, sigma, Gamma, Lambda, the Coulomb factors, alpha and the time of the solve (modes 0, 1); the prediction test (modes 2, 3); the replay of single records, e.g. those of the `dust_debug` charge check (mode 4) |
| `lgx_scan.f90` | the continuity of the closures: the jumps of each output along paths in T and in the radiation (x e^[-0.25, 0.25], 501 cold solves) through every wide bin of a cell |

The usage, the modes and the output columns are in the header of each source file.

## Building

Build RAMSES first (any `bin_*` directory whose Makefile has `NDUST` = the number of bins of the tables, RT with
the 8 groups the drivers assume, `L0`/`L1` in the sources). Then compile a driver against that directory's module
files and link it with its objects, all but `ramses.o`:

    B=<RAMSES build directory>; D=<this directory>
    mpif90 -cpp -O3 -ffree-line-length-none -I$B -J. -c $D/lgx_bench.f90 -o lgx_bench.o
    mpif90 -O3 -o lgx_bench lgx_bench.o $(ls $B/*.o | grep -v -e '/ramses.o$' -e '_bench.o$' -e '_scan.o$')

(`lgx_scan` alike.) With ifort, `-fpp` for `-cpp`, `-module .` for `-J.`.

## Running

    lgx_bench <bins file> <tables dir> <records.bin> <out.bin> [ncell = 3000] [mode = 0] [nrep = 1] [wants = 1]
    lgx_scan  <bins file> <tables dir> <records.bin> <out.txt> [nsc = 40] [mode = 0]

- **bins file:** one line per dust bin, in the run's order: the table label (`dust_charging_rtgroups_<label>.dat`
  in the tables directory), the material (bins of the same material in a row share the cold-start guess), the
  grain radius [cm], then two numbers that are read and not used (the bin's Zmin, Zmax). For example
  `Bin22_01 1 5.14111435928499471e-07 -36.0 1759.0`.
- **tables dir:** the WDB06rt tables of the bins (pyCALIMA `export_dust_charging_rtgroups`).
- **records:** a file in the layout below (the `dust_debug` records, or any file written in it). Modes 0-3 and
  `lgx_scan` take as cell states the records of kind 0 of bin 1, at most `ncell` (`nsc`) of them evenly through the
  file, and solve every bin cold; they read slots 1, 2 and 5-28 only. Mode 4 replays each record of kind 0 or 1 at
  its own bin, guess, warm state and d ln T, and compares the replay with the record's result.

## Records (68 doubles, 1-based; stream, little-endian)

| | |
|---|---|
| 1 | kind: 0 a WDB06rt solve (`rtgroups_solve_bin`), 1 an LG5 solve (`rtgroups_solve_lg`) |
| 2 | the bin |
| 3 | d ln T of the solve (0: no d/d ln T, as in `rtg_debug_check`, the uniform-background table and `dust_charge_moments`) |
| 4 | the Coulomb factors 59-62 are the factors themselves (1) or a ratio over the Gaussian ones (0) |
| 5-12 | T, n_e, n(H+), n(He+), n(He++), c_red, G0 of the UV background, the guess Z_guess |
| 13-20, 21-28 | the photon density and the mean energy of each of the 8 groups (a run with more groups: truncated; fewer: 0) |
| 29-34 | the warm state on entry: valid, discrete, Z*, wlo, whi, sigma (0 for LG5, which has none) |
| 35, 36, 37 | sens, the Coulomb factors wanted (cratio / with_D), alpha_mode |
| 38, 39 | unused (0) |
| 40-49 | the result: <Z>, sigma, Gamma, Lambda, Lambda_auto, Z*, and the d/d ln T of <Z>, sigma, Gamma, Lambda + auto |
| 50 | discrete |
| 51-58 | d/d ln S, then d/d ln N, of <Z>, sigma, Gamma, Lambda + auto |
| 59-62 | the solve's Coulomb factors of impactor charges -1, 1, 2, 3 (see 4) |
| 63, 64 | the window wlo, whi of a discrete WDB06rt P(Z) (0 otherwise) |
| 65-68 | unused (0) |

Slots 1-37 are what a replay needs; 40-64 are the result it is compared with (`rtgroups_record_result`).

## The `dust_debug` charge check

With `dust_debug=.true.` (`&CALIMA_PARAMS`) every WDB06rt and LG5 solve checks its result (`check_solve`): every
output finite; Zmin <= <Z> <= Zmax; sigma >= 0; Gamma and alpha >= 0 (not Lambda, which is net of the secondary
electrons' energy and of an autoionisation that can be negative); the Coulomb factors at or above their floor (1e-10
for those of `tail_sums`, else 0). (A P(Z) is normalised just before its moments are taken: a broken sum shows as
non-finite outputs.) A solve that fails appends its record to `charge_check_<rank>.bin` in the run directory (kept
across restarts; at most 100 per rank and run) and prints which check failed, the record's index and the file; a NaN
stops the run. A file that cannot be written gives one warning, and the failures are still reported. To reproduce a
failure:

    lgx_bench <bins file> <tables dir> charge_check_00001.bin out.bin 1000 4

solves every record again with the same inputs (out.bin: the 32 output columns of the header, one row per
record), in a debugger if need be, and says whether each replay reproduced the record. The bins file and tables
must be the run's. A run without 8 photon groups is warned once that its records cannot be replayed exactly.

Not checked: the predicted and served bins of `dust_interface` (`rtgroups_predict`, the T(1 +- 1e-5) calls of the
cooling solver), which are not solves; `dust_debug`'s `rtg_debug_check` compares a sample of them with full solves.
