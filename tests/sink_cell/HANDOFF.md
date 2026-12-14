# Handoff: per-cell sink formation (`sink_formation='cell'`), state at 2026-12-11

Branch `better_sink_formation`, all changes uncommitted in the working tree (Harley commits).
Plan: `/Users/harleykatz/.claude/plans/ok-the-goal-for-linear-flamingo.md`. Test details: `README.md` here.

## What was built

Sinks (individual stars with `-DINDIVIDUAL_SINK_STARS`) form every fine step at `nlevelmax_sink`
from per-cell criteria, instead of once per coarse step through the PHEW clump finder.
Select with `create_sinks=.true.`, `sink_formation='cell'` (default `'clump'` = old path, unchanged).

**Criteria** (`pm/sink_formation_fine.f90`), on leaf cells at `nlevelmax_sink`:
1. density above the threshold from `n_sink`/`rho_sink`/`d_sink` (evaluated each call, cosmology-safe)
2. local density maximum (no face neighbour denser) and div(rho v) <= 0 — the 'dencon' checks of
   `patch/rt/stars-are-sinks/star_formation.f90:691-718`
3. Jeans length < `resolve_jeans_by`·dx (thermal, or turbulent with `sf_jeans_turb`)
3b. virial test of `pm/star_formation.f90` `sf_model=3` (alpha < 1, lap(rho) < 0), `sink_virial_check`
4. no accreting sink (INDI: |evolution_flag|==1) within `sink_excl_racc`·r_acc; newborns of the same
   step separated by the same radius (gathered on all ranks, sorted by density then position, greedy)

**Birth mid-step, made consistent with coarser levels that are mid-step:** clouds attached to the
deepest existing grid holding them (deepest-claim rule across ranks, then an exactly-once count
check that aborts if violated); per-level `weighted_*` and `fsink_partial` set for the newborn on
levels levelmin..L (+ L+1 averages); coarse-level accretion scaled by the lifetime fraction
`(t-t_birth)/dtnew` in `accrete_sink`; pre-birth cloud drift removed via `sink_jump`. Seed =
`sink_seed_frac` of the host cell (tiny); growth by accretion — **use `accretion_scheme='flux'`**
(Bondi ∝ M² never grows a tiny seed; measured).

**New namelist parameters** (`&SINK_PARAMS`): `sink_formation`, `sf_jeans_turb` (default .true.),
`sink_excl_racc` (2.0, must be > 0), `sink_seed_frac` (1e-10), `sink_virial_check` (.true.);
`resolve_jeans_by` now available without INDI.

**Other code changes:** `nsinkmax` double-count fix; `synchronize_sink_info` also broadcasts
`t_birth` and the INDI stellar arrays; threshold accretion skipped for non-accreting INDI stars
(changes clump-mode threshold runs too — revert if unwanted); IMF draw moved to
`draw_sink_final_mass` (unchanged arithmetic); `clean_merged_sinks` shifts `t_birth`; cell mode
skips the clump finder and the creation accretion in `create_sink`.

Files: `pm/sink_formation_fine.f90` (new), `pm/sink_particle.f90`, `pm/pm_parameters.f90`,
`pm/pm_commons.f90`, `pm/init_sink.f90`, `pm/synchro_fine.f90`, `amr/amr_step.f90`,
`bin_*/Makefile` (`sink_formation_fine.o` in PMOBJ). **Production `Makefile_261210` needs
`sink_formation_fine.o` added to PMOBJ.** After changing `pm_parameters.f90` do `make clean`.

## Verified (measured)

- Clump mode bit-for-bit identical to pristine (plain-hydro collapse; `tests/sink_indi` both tests,
  300 files; both still PASS their analytic checks).
- Static BE: no sink, profile within 2.8% of Lane–Emden over 3.2 crossing times.
- BE collapse: one sink at the centre, accretes 99.5% of the sphere; mass conserved to 4e-12.
- SIS (central sink): Mdot converges to Shu's 0.975 c_s³/G with Jeans resolution (0.982 extrapolated).
- Mid-step birth: coarse-level averages/forces reproduce a full recomputation exactly (check build);
  lifetime interval exact to 1e-14; 1 vs 4 ranks agree to 11 digits; births spanning 2–4 ranks.
- INDI production build (MHD+RTZ+CALIMA, outflow boundaries): runs; IMF draws incl. degenerate
  branch; sink metallicity = gas to 4e-11 (old criteria); a main-sequence star stops blocking.
- Boss–Bodenheimer levelmax 10, production sink settings, to 1.74 t_ff:
  clump 5 sinks; cell (no virial) 24; **cell + virial 5**; cell ir_cloud=4 14; **ir_cloud=4 + virial 6**.

## Open / not done

1. **Boss–Bodenheimer reference is a binary (2 fragments).** Clump and cell+virial both give 5–6 at
   levelmax 10 isothermal. Cause unknown (resolution, no high-density stiffening, accretion). Cell
   sinks sit closer than clump sinks (median 6.6 vs 26.9 cells).
2. **Rerun with the final code** (criteria changed today after these passed): be_static, be_collapse,
   sis_collapse (`bash run.sh <case> 6`), and the INDI BE collapse (clean rebuild first).
3. Never run: restart after fine-step births (`t_birth` not in outputs; resets to -1d30); drift
   correction magnitude; `nlevelmax > nlevelmax_sink`; cosmology; >6 ranks.
4. Unexplained: BE sink drift ~10 cells; INDI metallicity offsets (2e-3, 8e-2) once a star is on the
   main sequence (likely wind-enriched gas — compare with local gas, not initial).
5. Not changed (reviewer findings, minor/out of production path): threshold accretion not capped at
   M_F and ignores life_frac; direct-force newborns lack coarse force for one step; turbulent-Jeans
   dispersion spacing next to coarser neighbours; sinks placed at cell centre.
6. Pre-existing, reported only: data package lacks `Nomoto2013_PopIII_HN.dat` (PopIII HN and PISN
   yields never load); RT-compiled builds crash with `rt=.false.` on first de-refinement
   (`amr/refine_utils.f90:1001`); `ic_sink_indi` required on fresh start; `tests/sink/*` ship `ic_sink`.

## Practicalities

- Laptop: GNU `mpif90`, strip `-mcmodel=medium` (arm64), `USE_TURB=0` (no FFTW), ≤6 ranks.
  Python with numpy+matplotlib: `~/.pyenv/versions/3.13.2/bin/python3`.
- Disk fills fast (INDI outputs ~500 MB each). Use sparse outputs; the sink table is in `run.log`.
  Guarded runner (kills a run below 8 GB free): `tests/sink_cell/run_guarded.sh`.
- RTZ data: `~/Downloads/for RAMSES-RTZ+CALIMA/` (zip + 261027 MIST sample); INDI test namelist
  `tests/sink_cell/indi_be_collapse.nml` (link `rtz_data`, `mist_sample.unf`, make `SEDtables/`).
- Run dirs kept here: `run_bb_l10_*` (levelmax-10 BB results), `run_bb_dencon_excl4_np2` (final output),
  `run_bb_oldcriteria_np2/run.log`. Delete when no longer needed.
