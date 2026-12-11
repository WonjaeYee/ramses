# sink_cell: tests of `sink_formation='cell'`

Isothermal spheres that collapse into one sink, with known analytic limits, to test the
per-cell, every-fine-step sink formation (`pm/sink_formation_fine.f90`).

| case | IC | what must happen |
|---|---|---|
| `be_static` | stable Bonnor–Ebert sphere, xi_max = 3, unperturbed | stays on the Lane–Emden profile, v_r ~ 0, **no sink** |
| `be_collapse` | critical BE sphere (xi_max = 6.451), density raised by 10% | collapses; inner profile tends to Larson–Penston; **one** sink at the centre; it accretes the sphere |
| `boss_bodenheimer` | Boss & Bodenheimer (1979) / Bate & Burkert (1997): 1 M☉ rotating uniform sphere, m = 2 perturbation of 10%, α = 0.26, β = 0.16, isothermal; production sink settings (`resolve_jeans_by = jeans_refine = 16`, `ir_cloud = 2`, `sf_jeans_turb` default) | the bar fragments into a binary at ~1.2–1.3 t_ff: the number of sinks is the check (no analytic solution) |
| `sis_collapse` | singular isothermal sphere at rest (A = 1), flat inside the accretion radius r_acc, with a central sink holding the rest of the mass inside r_acc, (4/3) c_s² r_acc/G, so that M(<r) = 2c_s²r/G outside r_acc; truncated at R | inside-out collapse; the central mass grows at Mdot = 0.975 c_s^3/G (Shu 1977) until the expansion wave reaches R (t ~ R/c_s); no second sink forms (exclusion around the accreting sink). Tests accretion, not formation. |

## Setup

- `patch/condinit.f90` (`condinit_kind='bonnor_ebert'|'sis'`, parameters in `&SINKTEST_PARAMS`):
  integrates the isothermal Lane–Emden equation with RK4 at start-up and sets the profile.
  Outside the sphere the density is `rho_edge/ambient_contrast`, the pressure `rho_edge c_s^2`.
  It writes the IC parameters (c_s^2, R, M, rho_edge, centre, ...) to `sinktest_ic.txt`.
- `patch/eos.f90`: `barotropic_eos_form='custom'` has two isothermal phases: T_eos for
  rho >= rho_edge/sqrt(C) (the sphere) and C·T_eos below (the ambient, at rho_edge/C, so at the
  sphere's edge pressure), C = `ambient_contrast`. The ambient stays isothermal when compressed by
  up to sqrt(C), so it can sit in hydrostatic equilibrium. (A first version with an isobaric branch
  starting at the ambient density let the ambient lose pressure support and pile onto the sphere:
  the static sphere's central density rose by 17% in 3 sound-crossing times.) condinit sets `polytrope_rho` (= rho_edge) and `polytrope_index`
  (= ambient_contrast) itself; **on a restart** give them the values printed at start-up.
- With `barotropic_eos=.true.` the internal energy is reset to the EOS temperature in every
  cooling call (`hydro/cooling_fine.f90:1827-1830`).
- Units: pc, Myr, 1.505e-20 g/cm^3, so G = 1 in code units (G·ρ·t² = 0.997). All analysis is in
  code units with G = 1, c_s^2 = T2_eos/scale_T2.
- The box is ~10 R (be_collapse, sis) or 22 R (be_static): gravity is periodic, and the
  mean-density subtraction then perturbs the sphere's own gravity at the 1% level.
- Sinks: `nlevelmax_sink = levelmax`, `resolve_jeans_by = 4`, `sf_jeans_turb = .false.` (see below), `sink_excl_racc = 2`,
  `accretion_scheme = 'flux'` (Bondi with the tiny seed does not grow), `sink_refine`.
- `make_ic_sink.py` writes `ic_sink_indi`: the central sink for `sis`, otherwise zero sinks (two
  comment lines; `pm/init_sink.f90` needs the file on a fresh start, pre-existing behaviour).
  `analyze.py` checks the sink's initial mass against the value condinit wrote to `sinktest_ic.txt`.
- Why the SIS needs the central sink: sampled on the grid, a gas-only SIS loses a fixed mass at the
  centre (gravity 16% short at 8 cells, measured), and even with cell-averaged densities the inner
  1–2 cells cannot be held in discrete balance; the A = 1 sphere then expands from the centre
  instead of collapsing.

## Running

    PYTHON=<python with numpy+matplotlib> bash run.sh <case> [nproc=4]

builds `build/ramses_sinkcell3d` once (plain hydro, `PATCH=patch`), runs in `run_<case>_np<nproc>`
and calls `analyze.py <run dir>`, which prints the checks and writes `<run dir>/analysis.png`.
Delete `build/ramses_sinkcell3d` after changing the sources. Keep `nproc <= 6` on the laptop.

`summary_plot.py <be_static run> <be_collapse run> <n>:<sis run> [<n>:<sis run> ...]` writes
`summary.png` (six panels; the last is the SIS rate against `jeans_refine` = n, one run per n).

## What analyze.py reports

- mass: (gas + sinks) at the end / at the start − 1
- number of sinks and their distance from the sphere centre in units of dx at levelmax
- `be_static`: max |rho/rho_LE − 1| and max |<v_r>|/c_s inside 0.8 R for every output
- collapse: 4πG r²ρ/c_s² and v_r/c_s by radius in the last output before the sink
  (Larson–Penston: 8.86 and −3.28; SIS: 2 and 0), the sink mass and Mdot·G/c_s³ against time,
  and for `sis_collapse` the mean Mdot over 0.1–0.7 R/c_s, of the sink alone and of sink + gas inside
  r_acc, against 0.975

Reference values (Larson 1969, Penston 1969, Hunter 1977, Shu 1977, Foster & Chevalier 1993):
LP density coefficient 8.86, LP infall −3.28 c_s, LP Mdot(t→0+) 46.9 c_s³/G, Shu Mdot 0.975 c_s³/G.
The BE collapse approaches LP only in the inner region near core formation and at finite
resolution only approximately; the SIS Mdot is the cleanest quantitative check.

## Other tests these setups support

- **Criteria**: make one unreachable (e.g. `d_sink` above any density, `resolve_jeans_by` tiny)
  and check that no sink forms.
- **MPI boundary**: the centre is at the box centre, which the Hilbert decomposition cuts for
  nproc > 1; the `ranks creating clouds per sink` line of `run.log` shows it. Compare `np 1` and `np 4`.
- **Single sink**: at the centre many neighbouring cells pass every test in the same step; one sink
  must form (exclusion and same-step selection).
- **Accretion zone across levels**: the `newborn clouds ... by level` line of `run.log`.

## Finding: `sf_jeans_turb` blocks formation in a clean collapse

With `sf_jeans_turb=.true.` the BE sphere collapsed to rho = 3.2e6 at levelmax (thermal Jeans
length 0.6 cells, div v < 0) without forming a sink: the cell-scale velocity dispersion is built from
the full velocity-gradient tensor, so the ordered infall gives sigma^2 = 61 c_s^2 and a turbulent
Jeans length of 7.3 cells (> resolve_jeans_by = 4), growing with the collapse. The tests therefore
use the thermal Jeans length.

## SIS accretion rate: resolution study

The SIS inflow converges to Shu's rate at first order in the Jeans resolution (`jeans_refine` = n
gives n/4.44 cells per radius at every radius of an r^-2 profile). Mdot in c_s^3/G over 0.1–0.7 R/c_s,
`tend=0.25`, 6 ranks:

| jeans_refine | levelmax | sink | sink + gas < 4 dx | fraction of 0.975 (sink + gas) | wall |
|---|---|---|---|---|---|
| 8  | 11 | 0.888 | 0.872 | 0.894 | 92 s |
| 16 | 11 | 0.895 | 0.895 | 0.918 | 101 s |
| 32 | 11 | 0.927 | 0.934 | 0.958 | 158 s |
| 64 | 11 | 0.945 | 0.958 | 0.983 | – |
| 16 | 10 | 0.850 | 0.893 | 0.916 | – |

- The shortfall of sink + zone gas roughly halves per doubling of n; extrapolating 32 -> 64 gives
  0.982. levelmax does not change the inflow at fixed n (0.893 vs 0.895).
- The sink alone lags its inflow (gas collects in the accretion zone): 1.3% at n = 64, levelmax 11;
  4.8% at levelmax 10, where the zone is twice as coarse. This is the `flux` accretion scheme.
- `sis_collapse.nml` uses `jeans_refine = 32`.

## Finding: over-fragmentation with production sink settings, and the dencon criteria

`boss_bodenheimer` with the first criteria (velocity divergence < 0, no local-maximum test) formed
the first pair at t = 4.168e-3 (1.16 t_ff), then a new pair on 25 fine steps until t = 4.184e-3
and stopped at `nsinkmax = 50` (`run_bb_oldcriteria_np2/run.log`). A BE core on the production build
formed 7. With `resolve_jeans_by = 16` the Jeans-unresolved region extends far beyond the
newborn separation 2 r_acc = 4 cells. The criteria are now those of the 'dencon' branch of
`patch/rt/stars-are-sinks/star_formation.f90`: the cell must be a local density maximum (no face
neighbour denser) and div(rho v) <= 0 from the neighbours' momenta. `run_bb_dencon_np2` restarts
the same run from t = 4.0e-3 (before any sink) with these criteria.

`sis_resolution.sh` reruns the SIS resolution study.
