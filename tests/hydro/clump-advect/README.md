# Cold-Clump Advection Benchmark (`tests/hydro/clump-advect`)

Quantitative benchmark for numerical diffusion in RAMSES hydro when advecting a cold, dense clump ($\rho_c/\rho_h = 100$, pressure equilibrium, passive scalar $Z = 1$ inside clump / $0$ outside) obliquely across a periodic box.

## Regimes
- **Subsonic**: $M_{\mathrm{hot}} = 0.1$ ($M_{\mathrm{cold}} = 1.0$)
- **Supersonic**: $M_{\mathrm{hot}} = 2.0$ ($M_{\mathrm{cold}} = 20.0$, with `pressure_fix=.true.`)
- **2D** ($64^2$) and **3D** ($32^3$), plus a **2D Sod shock-tube** sanity check ($128^2$).

## Usage
```bash
python3 tests/hydro/clump-advect/run_benchmark.py \
  --exe2d /path/to/ramses2d \
  --exe3d /path/to/ramses3d \
  --outdir /path/to/plots
```

Each RAMSES `output_*` directory is read into memory and immediately deleted to keep disk usage minimal.
