# MHD Cold-Clump Advection & Cloud-Wind Benchmark (`tests/mhd/clump-advect`)

3-way comparison (`minmod + HLLD`, `moncen + HLLD`, `THINC-2st+TT+CL+LHLLD`) with RAMSES `movie=.true.` MP4 generation and discrete $\nabla\cdot\mathbf{B}=0$ verification across:
- 2D magnetized oblique cold-clump advection ($64^2$, $\chi=100$, $\beta=2$, $M_{\mathrm{hot}}=2.0$)
- 2D magnetized subsonic cloud-wind interaction ($128^2$, $\chi=10$, $\beta=10$, $M_{\mathrm{hot}}=0.2$)
- 2D Orszag–Tang MHD vortex ($128^2$, $t=0.5$)
- 3D magnetized supersonic cold-clump advection ($32^3$, $\chi=100$, $\beta=2$, $M_{\mathrm{hot}}=2.0$)
