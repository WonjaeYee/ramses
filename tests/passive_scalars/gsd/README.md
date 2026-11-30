# gsd

The two-moment grain-size distribution's state (`NGSD=1`, `calima/dust_gsd.f90`). Every PAH and dust bin also carries
its number, as Ñ = N·m_ref, beside its mass M.

`run_gsd.py` runs every case of `ps_cases.gsd_cases` twice from the same initial conditions: with the `NGSD=1` build
(set `HHeCO_gsd`) and with its `NGSD=0` twin (set `HHeCO`, the same bins without their numbers). The cases:
- the profiles `step3` (density contrast 100), `smooth` and `spike`, solar and extreme concentrations, advected one
  crossing on a uniform grid and on an AMR grid refined on the contacts (prolongation, coarse-fine fluxes,
  restriction);
- three sets of in-bin states for the three parcels (`ps_cases.GSD_STATES`): one state, three different ones, and
  states next to the bins' bounds;
- hot dense gas with grain and PAH sputtering (the dust update moves the masses only; the PAH bins empty during the
  run).
- an imposed inflow (`bound_type=3`) whose `var_bound` gives the bins' masses only, with the dust drifting: the ghost
  takes the single-moment state (`gsd_fill_number`, as an initial condition), and the cells next to the inflow hold it
  to round-off (gsd_inflow), with no clip. No twin (the drift is NGSD=1's per-moment TVA). The hydro faces and the
  drift already take a cell with mass and no number at that state, so this case does not tell the boundary fill from
  its absence in those cells; it guards what flows in.

PASS if:
- **twin**: every field the twin has (rho, velocity, pressure, every passive scalar) is bit for bit the same in both
  runs, at every output. The number slots are passive and change nothing else.
- **gsd_real**: no bin's mean grain mass (M/Ñ) leaves the bin's bounds, which RAMSES prints at start-up.
- **gsd_state**: a uniform in-bin state stays uniform to round-off.
- **gsd_nmass**: the numbers' box masses are conserved to round-off (pure transport, and only when RAMSES clipped no
  bin: `GSD check` in the log).
- the passive-scalar suite's own checks (`ps_check`), on the `NGSD=1` run.

The restart test covers the numbers too: `restart/run_restart.py EXEDIR LABEL OUTDIR --set HHeCO_gsd`.

## How the numbers move

- **With the gas.** A face's number is its mass times the in-bin state Ñ/M of the face's cell. Every Riemann
  solver's passive flux is a part from the left state and a part from the right, so each cell sheds packets of its
  own state. The mass is reconstructed at second order, the in-bin state at first (upwind). A uniform state is exact,
  and a cell stays realisable as long as what it keeps of its own mass is not negative.
- **If a bin is still outside.** The hydro step at its Courant number can in principle leave a bin outside its
  bounds: a cell can shed more than its own mass at a sharp contact, and the inflow makes up for it. In the
  consistency check before the chemistry, such a bin's number is moved to the nearest bound and counted (`GSD check`).
  None of these cases needed a clip.
- **On refinement.** The children take their parent's in-bin state ("parent s"). The restriction averages, as for
  every slot.
- **In the dust update.** The update moves the masses only (until RAMSES process 3), and the numbers follow at a
  fixed in-bin state.

## Running

    build.sh <tree> HHeCO 1 <exes>/base_HHeCO_1d
    build.sh <tree> HHeCO_gsd 1 <exes>/base_HHeCO_gsd_1d
    python gsd/run_gsd.py <exes> base <outdir> [--quick] [--match SUBSTR]

The MHD builds take `SOLVER=mhd`, are named `mhd_*`, and run with label `mhd` (hlld).
