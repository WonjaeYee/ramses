module hydro_parameters

#ifdef grackle
  use grackle_parameters
#endif
  use amr_parameters
  use collapse_parameters

  ! Number of independant variables

  ! Euler variables: density, velocity, pressure
  integer,parameter::neul=ndim+2
#ifndef NHYDRO
  integer,parameter::nhydro=neul
#else
  integer,parameter::nhydro=NHYDRO
#endif
  ! non-thermal energies
#ifndef NENER
  integer,parameter::nener=0
#else
  integer,parameter::nener=NENER
#endif
  ! metals
#if NMETALS > 0
  integer,parameter::nmetals=NMETALS          
#else
   integer,parameter::nmetals=0 
#endif
  ! total amount of variables
#ifndef NVAR
  integer,parameter::nvar=nhydro+nener
#else
  integer,parameter::nvar=NVAR
#endif
  integer,parameter::nvar_all=nvar
#ifndef NVARNOADVECT
  integer,parameter::nvarnoadvect=0
  integer::nvarnoadvect_og=-1 ! Non-advected scalars in the restart file (-1: from its variable count)
#else
  integer,parameter::nvarnoadvect=NVARNOADVECT
  integer::nvarnoadvect_og=-1 ! Non-advected scalars in the restart file (-1: from its variable count)
#endif

  ! Global parameters that need to be use by RTZ and CALIMA
  integer, parameter :: n_elements = 27
#ifdef CALIMA
#ifndef NDUST
#error CALIMA requires NDUST to be defined and >= 0
#endif
#ifndef NPAH
#error CALIMA requires NPAH to be defined and >= 0
#endif
#if NDUST < 0
#error CALIMA requires NDUST to be defined and >= 0
#endif
#if NPAH < 0
#error CALIMA requires NPAH to be defined and >= 0
#endif
#if NDUST <= 0
#if NPAH <= 0
#error CALIMA requires at least one of NDUST or NPAH to be > 0
#endif
#endif
#ifdef NDCHEMTYPE
  integer, parameter :: ndchemtype = NDCHEMTYPE
#else
  integer, parameter :: ndchemtype = 1
#endif
  integer, parameter :: ndust = NDUST
  integer, parameter :: npah = NPAH
  ! NGSD=1: the two-moment grain-size distribution, every PAH and dust bin also carrying its number
  ! (calima/dust_gsd.f90); NGSD=0: one mass density per bin
#ifndef NGSD
#define NGSD 0
#endif
#if NGSD != 0 && NGSD != 1
#error NGSD must be 0 or 1
#endif
  integer, parameter :: ngsd = NGSD
  ! the bins of the RT optics: a dust bin's own (NGSD=0), or its 5 PL2M pseudo-bins (NGSD=1, RAMSES process 5:
  ! optical bin (i - 1) * 5 + k + 1 is dust bin i's pseudo-bin k = 0 .. 4, s_k = (1 - cos(pi k / 4)) / 2)
  integer, parameter :: ndust_opt = ndust*(1 + 4*ngsd)
#endif

  ! Where the tables for RTZ and CALIMA are stored
  character(LEN=256)::data_dir='../data/'

  ! Size of hydro kernel
  integer,parameter::iu1=-1
  integer,parameter::iu2=+4
  integer,parameter::ju1=(1-ndim/2)-1*(ndim/2)
  integer,parameter::ju2=(1-ndim/2)+4*(ndim/2)
  integer,parameter::ku1=(1-ndim/3)-1*(ndim/3)
  integer,parameter::ku2=(1-ndim/3)+4*(ndim/3)
  integer,parameter::if1=1
  integer,parameter::if2=3
  integer,parameter::jf1=1
  integer,parameter::jf2=(1-ndim/2)+3*(ndim/2)
  integer,parameter::kf1=1
  integer,parameter::kf2=(1-ndim/3)+3*(ndim/3)

  ! Imposed boundary condition variables
  real(dp),dimension(1:MAXBOUND,1:nvar)::boundary_var
  real(dp),dimension(1:MAXBOUND)::d_bound=0
  real(dp),dimension(1:MAXBOUND)::p_bound=0
  real(dp),dimension(1:MAXBOUND)::u_bound=0
  real(dp),dimension(1:MAXBOUND)::v_bound=0
  real(dp),dimension(1:MAXBOUND)::w_bound=0
  ! TODO allow other variables in inflow:
#if NENER>0
  real(dp),dimension(1:MAXBOUND,1:NENER)::prad_bound=0
#endif
#if NVAR>NHYDRO+NENER
  real(dp),dimension(1:MAXBOUND,1:NVAR-NHYDRO-NENER)::var_bound=0
#endif
  ! Refinement parameters for hydro
  real(dp)::err_grad_d=-1.0d0  ! Density gradient
  real(dp)::err_grad_u=-1.0d0  ! Velocity gradient
  real(dp)::err_grad_p=-1.0d0  ! Pressure gradient
  real(dp)::floor_d=1d-10     ! Density floor
  real(dp)::floor_u=1d-10     ! Velocity floor
  real(dp)::floor_p=1d-10     ! Pressure floor
  real(dp)::mass_sph=0.0d0     ! mass_sph
  ! TODO allow for discontinuity-based refine on non-standard hydro vars:
#if NENER>0
  real(dp),dimension(1:NENER)::err_grad_prad=-1
#endif
#if NVAR>NHYDRO+NENER
  real(dp),dimension(1:NVAR-NHYDRO-NENER)::err_grad_var=-1
  real(dp),dimension(1:NVAR-NHYDRO-NENER)::err_grad_floor=0
#endif
  real(dp),dimension(1:MAXLEVEL)::jeans_refine=-1
  real(dp),dimension(1:MAXLEVEL)::strom_refine=-1

  ! Initial conditions hydro variables
  real(dp),dimension(1:MAXREGION)::d_region=0
  real(dp),dimension(1:MAXREGION)::u_region=0
  real(dp),dimension(1:MAXREGION)::v_region=0
  real(dp),dimension(1:MAXREGION)::w_region=0
  real(dp),dimension(1:MAXREGION)::p_region=0
#if NENER>0
  real(dp),dimension(1:MAXREGION,1:NENER)::prad_region=0
#endif
#if NVAR>NHYDRO+NENER
  real(dp),dimension(1:MAXREGION,1:NVAR-NHYDRO-NENER)::var_region=0
#endif
  ! Hydro solver parameters
  integer ::niter_riemann=10
  integer ::slope_type=1
  real(dp)::slope_theta=1.5d0
  real(dp)::gamma=1.4d0
  real(dp),dimension(1:512)::gamma_rad=1.33333333334d0
  real(dp)::courant_factor=0.5d0
  real(dp)::difmag=0
  real(dp)::smallc=1.0d-10
  real(dp)::smallr=1.0d-10
  character(LEN=10)::scheme='muscl'
  character(LEN=10)::riemann='llf'

  ! Passive-scalar consistency (RTZ: elements + CO + dust + PAH = rho, ions + H2 = element)
  ! passive_cma: Consistent Multi-fluid Advection (Plewa & Mueller 1999) at the face
  !   states, nested over the constraint tree, the matching AMR prolongation and the
  !   gas counter-flux of the TVA drift. passive_renorm: renormalise the cell values in
  !   cooling_fine if they drift beyond passive_tol (a non-conservative safety net,
  !   counted and reported either way).
  logical ::passive_cma=.true.
  logical ::passive_renorm=.false.
  real(dp)::passive_tol=1d-10

  ! Interpolation parameters
  integer ::interpol_var=0
  integer ::interpol_type=1

  ! Passive variables index
  integer::imetal=nhydro+1
  integer::iCO=nhydro+1
  integer::idelay=nhydro+1
  integer::ixion=nhydro+1
  integer::ichem=nhydro+1
  integer::ivirial1=nhydro+1
  integer::ivirial2=nhydro+1
  integer::inener=nhydro+1
#ifdef CALIMA
  integer::idust=nhydro+1
  integer::ipah=nhydro+1
  integer::ingsd=nhydro+1 ! the first GSD number slot (NGSD=1)
#endif

  real(dp)::noadvect_init=-1.d0

end module hydro_parameters
