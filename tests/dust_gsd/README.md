# dust_gsd

The per-moment TVA drift of the two-moment GSD (`NGSD=1`): each bin's number and mass move at the drift of their
own grains (`calima/dust_gsd_closure.f90`, `calculate_gsd_drag_fluxes` in `calima/dust_dynamics.f90`). The pyCALIMA
mirror is `pycalima.gsd.drift` (branch `feature/gsd`).

## How the drift works

- **The in-bin profile.** A bin state (Ñ, M) is a power law dN/du ∝ u^λ in u = a/a_min. The exponent comes from a
  β(q) table built at start-up, as the mirror's, in the log mean mass q = ln(m̄/m_min)/ln η. A state too close to an
  edge for any power law is a spike at its mean mass.
- **The drift law.** Inside a bin, w(a) is a polynomial through its values at the law's radii:
  - `linear`: piecewise linear through the edges and the geometric centre;
  - `quadratic`: through the same three radii;
  - `cubic` (the default since 2026-11-28): through the edges and the geometric thirds (`gsd_drift_law`).

  The radii are printed at start-up (`CALIMA GSD bin k: drift law radii [cm]`). The drift is the Epstein one, in
  the barycentric frame. With `use_w_drift_test` and `gsd_w_test_a0 > 0` it is the test drift
  w(a) = w_drift_test (a / gsd_w_test_a0 - gsd_w_test_offset).
- **The faces.** N takes its full limited slope. M's limited slope is clipped so that both of the cell's face states'
  mean masses stay within the range of the cell's and its neighbours' (the user's construction; clamped into the bin
  against round-off). The face's law is the mean of its two cells'.
- **The fluxes, grain by grain.** The right-moving grains of the left cell and the left-moving grains of the right
  cell, each at its own w, with the MUSCL-Hancock predictor (closed-form moments of the power law). The room and
  positivity limiters are those of the single-moment TVA, applied to a packet's N and M alike.
- **The guarantee.** While c·max|w| ≤ 1/(2 ndim), every grain size's new cell is a positive combination of
  realisable states, so no bin leaves its bounds. `get_dust_courant_dt` uses the bins' edge grains for this bound.
  - Uncapped, the Epstein drift is linear in a, which every law holds exactly.
  - Where `tva_wmax_cs` caps a node, a quadratic or cubic law can exceed the cap between the nodes. That cell's law
    is then scaled to the cap.
- **Not available with `NGSD=1` yet** (refused at start-up): `dust_radpressure` (and so the Draine drag), and
  `tva_test_mode`.
- **Not with MHD.** The TVA crashes with MHD at refinement boundaries, on staging too, and that is for a separate
  branch. These tests are built with the hydro solver only.

## Tests

- **`kernel/run_kernel.py`, L2.** The kernels against the mirror, through `gsd_kernel_test=.true.`, which reads
  states and node drifts from `gsd_kernel_test.in`, writes the outputs and stops. There are 400 states per bin over
  6 bins:
  - half uniform in s and half uniform in q, with the edges, spikes and an empty bin;
  - drifts with 0, 1 and 2 sign changes.

  PASS if:
  - every output agrees with the mirror's to 1e-10 (for the flux moments, measured against their scale max|w|^k);
  - and, in bins with η ≤ 1e3, the tables' flux moments are within 1e-3 of the closure solved for each state. This
    catches a table error that both codes share; wider bins are reported only.

      python kernel/run_kernel.py EXE OUTDIR --law linear|quadratic|cubic

- **`drift/run_drift.py`, L4.** RAMSES and the mirror step by step, through static gas with an output every step.
  - The test drift: law A, w ∝ a; and law B, w ∝ (a/1 µm − 0.1), whose sign changes inside the two grain bins that
    span 0.1 µm.
  - The Epstein drift in a pressure profile, with and without the cap.
  - The three in-bin laws; smooth and step profiles, with in-bin states from near a bin's lower edge to near its
    upper one.
  - The grids: uniform; `amr` (a static 2× patch, ghosts by injection, which the mirror's two-level step matches
    exactly); and `amr_mc` (interpol_type=2, invariants only).

  PASS if:
  - N and M agree with the mirror's to 1e-10, relative to the bin's largest value (1e-11 before the user's `fexp`, which
    is up to 656 ulp off exp: about 1.9e-11 over 128 steps);
  - nothing is clipped, and every state is inside its bounds;
  - the box N and M are constant to 1e-12.

      python drift/run_drift.py EXEDIR base OUTDIR [--quick]

EXE: the passive-scalar suite's `HHeCO_gsd` set, 1-D (`tests/passive_scalars/build.sh <tree> HHeCO_gsd 1 <exe>`). Both scripts need pyCALIMA (`PYTHONPATH=<pyCALIMA-gsd>/src`) and `$RTZ_DATA`, as the
suite.
