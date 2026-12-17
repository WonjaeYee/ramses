module pm_parameters
  use amr_parameters, ONLY: dp, huge_num
  integer::nsinkmax=2000            ! Maximum number of sinks
  integer::npartmax=0               ! Maximum number of particles
  integer::npart=0                  ! Actual number of particles
  integer::nsink=0                  ! Actual number of sinks
  integer::iseed=0                  ! Seed for stochastic star formation
  integer::tseed=0                  ! Seed for MC tracers
  integer::nstar_tot=0              ! Total number of star particles
  real(dp)::mstar_tot=0             ! Total star mass
  real(dp)::mstar_lost=0            ! Missing star mass

  integer::ntracer_tot=0            ! Total number of tracers
  ! More sink related parameters, can all be set in namelist file

  integer::ir_cloud=4                        ! Radius of cloud region in unit of grid spacing (i.e. the ACCRETION RADIUS)
  integer::ir_cloud_massive=4                ! Radius of massive cloud region in unit of grid spacing for PM sinks
  real(dp)::sink_soft=2                      ! Sink grav softening length in dx at levelmax for "direct force" sinks
  real(dp)::mass_sink_direct_force=-1        ! mass above which sinks are treated as "direct force" objects
  integer::nlevelmax_sink=0                  ! HACK to put sinks at coarser level (for sims which are not fully refined)
  logical::sink_constant_phys_radius=.true.  ! Whether to make the sink injection radius constant in physical or comoving coordinates

  logical::create_sinks=.false.              ! turn formation of new sinks on
  logical::check_energies=.true.             ! when flagging clumps for sink formation, check whether their gravitational energy is dominant

  real(dp)::merging_timescale=-1             ! time during which sinks are considered for merging (only when 'timescale' is used),
                                             ! used also as contraction timescale in creation
  real(dp)::cont_speed=0                     ! Clump contraction rate

  character(LEN=15)::accretion_scheme='none' ! Sink accretion scheme; options: 'none', 'bondi', 'threshold', 'flux'
  logical::threshold_accretion=.false.       ! NOT A NAMELIST PARAMETER
  logical::bondi_accretion=.false.           ! NOT A NAMELIST PARAMETER
  logical::flux_accretion=.false.           ! NOT A NAMELIST PARAMETER
  logical::bondi_use_vrel=.true.             ! Use v_rel^2 in the denominator of Bondi formula
  real(dp)::c_acc=0.75                       ! "courant factor" for sink accretion
                                             ! gives fraction of available gas that can be accreted in one timestep
  real(dp)::mass_sink_seed=0                 ! Initial sink mass
  real(dp)::mass_smbh_seed=0                 ! Initial SMBH mass
  real(dp)::mass_merger_vel_check=huge_num      ! Threshold for velocity check in merging in M_sun; default: don't check

  logical::eddington_limit=.false.           ! Switch for Eddington limit for the smbh case
  logical::clump_core=.false.                ! Trims the clump (for star formation)
  logical::verbose_AGN=.false.               ! Controls print verbosity for the SMBH case
  real(dp)::acc_sink_boost=1                 ! Boost coefficient for accretion
  real(dp)::eddington_cap=1                  ! Set the accretion cap in units of the Eddington limit

  real(dp)::AGN_fbk_frac_ener=1              ! Fraction of AGN feedback released as thermal blast
  real(dp)::AGN_fbk_frac_mom=0               ! Fraction of AGN feedback released as momentum injection

  real(dp)::T2_min=1d7                      ! Minimum temperature of the gas to trigger AGN blast; in K
  real(dp)::T2_max=1d9                      ! Maximum allowed temperature of the AGN blast; in K
  real(dp)::T2_AGN=1d12                     ! AGN blast temperature; in K
  real(dp)::v_max=2000                      ! Maximum allowed velocity of the AGN jet; in km/s

  real(dp)::cone_opening=180d0              ! Outflow cone opening angle; in deg
  real(dp)::epsilon_kin=1                    ! Efficiency of kinetic feedback
  real(dp)::kin_mass_loading=100d0           ! Mass loading of the jet
  real(dp)::AGN_fbk_mode_switch_threshold=0.01d0 ! M_Bondi/M_Edd ratio to switch between feedback modes
                                                 ! if rate gt <value> is thermal, else is momentum;
                                                 ! if <value> le 0 then not active

  real(dp)::mass_halo_AGN=1d10              ! Minimum mass of the halo for sink creation
  real(dp)::mass_clump_AGN=1d10             ! Minimum mass of the clump for sink creation
  real(dp)::mass_star_AGN=0d0               ! Minimum mass of stars in the clump for sink creation

  real(dp)::boost_threshold_density=0.1d0   ! Accretion boost threshold for Bondi
  logical::use_bondi_correction=.false.     ! Whether to switch to bondi when sonic radius is not resolved (Kang+2025)

  real(dp)::max_mass_nsc=1d15               ! Maximum mass of the Nuclear Star Cluster (msink)

  logical::sink_descent=.false.             ! Switch for the sink descent
  real(dp)::gamma_grad_descent=0.0d0        ! Step for the gradient descent
  real(dp)::fudge_graddescent=1.0d0         ! Fudge factor for the for the BB gradient descent

  character(LEN=15)::agn_acc_method='mass'
  character(LEN=15)::agn_inj_method='volume'

  ! Sink formation path (see pm/sink_formation_fine.f90)
  ! 'clump': PHEW clump finder + flag_formation_sites, once per coarse step (create_sink)
  ! 'cell' : per-cell criteria at nlevelmax_sink, every fine step (sink_formation_fine)
  character(LEN=15)::sink_formation='clump'
  logical::sf_jeans_turb=.false.            ! 'cell': Jeans length with c_s^2 and the cell-scale velocity
                                            ! dispersion (Federrath & Klessen 2012 eq. 36); .false.: thermal only
  real(dp)::sink_excl_racc=2.0d0            ! 'cell': no formation within this many accretion radii
                                            ! (ir_cloud*dx_min) of an accreting sink or of another newborn
  logical::sink_virial_check=.true.         ! 'cell': also require the sf_model=3 virial test of
                                            ! pm/star_formation.f90 (alpha < 1, lap(rho) < 0)
  logical::sink_phimin=.false.              ! 'cell': also require a local minimum of the gravitational potential
  logical::sink_absorb=.false.              ! absorb young sinks into an older accreting sink (absorb_young_sinks)
  real(dp)::sink_absorb_tff=2.0d0           ! 'young': age < this many free-fall times at the formation threshold
  real(dp)::sink_absorb_rjeans=0.0d0        ! >0: absorption radius = this many Jeans lengths at the formation
                                            ! threshold density (sound speed of the birth cell); else sink_absorb_racc
  real(dp)::sink_absorb_racc=4.0d0          ! absorption radius in accretion radii (ir_cloud*dx_min)
  logical::sink_tidal=.false.               ! 'cell': also require a compressive tidal tensor (3 negative eigenvalues)
  logical::sink_tff_check=.false.           ! 'cell': STARFORGE criterion vi (Grudic et al. 2021): the cell's free-fall
                                            ! time is shorter than r/|v_rel| and sqrt(r^3/G(m_sink+m_cell)) of every sink
  logical::sink_cv_stencil=.false.          ! 'cell': on the 3^3 cube around the cell, density max and potential min over
                                            ! the 26 neighbours, and dv_i/dx_i<0 along each axis
  logical::sink_cv_energy=.false.           ! 'cell': Gong & Ostriker (2013)-type energies of the 3^3 cube around the cell:
                                            ! |E_grav|>2E_th and E_grav+E_th+E_kin+E_mag<0 (E_kin relative to the cube's v_cm)
  logical::sink_cv_phigrav=.false.          ! 'cell', with sink_cv_energy: E_grav = sum m (phi - phi0) with phi from the
                                            ! Poisson solver and phi0 its mean over the surrounding 5^3 shell (Gong &
                                            ! Ostriker 2013), instead of the cube's own pairwise self-gravity
  real(dp)::sink_excl_lamj=0.0d0            ! 'cell': >0: the exclusion radius does not apply to a cell whose thermal
                                            ! Jeans length is below this many cells (unresolved gas may always form)
  real(dp)::sink_excl_rinner=4.0d0          ! 'cell': inside this many r_acc of a sink sink_excl_lamj never lifts the exclusion
  logical::sink_conv3d=.false.              ! 'cell': also require converging flow along all three principal
                                            ! axes (symmetric velocity-gradient tensor negative definite)
  real(dp)::sink_seed_frac=1d-10            ! 'cell': newborn mass as a fraction of the host cell's gas mass
  real(dp)::resolve_jeans_by=1.0d0          ! form sinks if the Jeans length is smaller than this many cells
                                            ! (used by the INDIVIDUAL_SINK_STARS clump check and by 'cell')

  type part_t
     ! We store these two things contiguously in memory
     ! because they are fetched at similar times
     integer(1) :: family
     integer(1) :: tag
  end type part_t

  ! MC Tracer
  character(LEN=1025) :: tracer_feed             ! Filename to read the tracer from
  character(LEN=  10) :: tracer_feed_fmt='ascii' ! Format of the input (ascii or binary)
  real(dp)::tracer_mass=-1.0                     ! Mass of the tracers, used for outputs and seed

  integer :: tracer_first_balance_levelmin = -1  ! Set to >0 to add more weight on level finer than this
  integer :: tracer_first_balance_part_per_cell = 0 ! Typical initial number of parts per cell

#ifdef INDIVIDUAL_SINK_STARS
  real(dp) :: p3_mchar=20.d0 ! Characteristic mass of Pop III stars
  real(dp) :: z_crit_pop3 = 4.69 ! 10^-4 Zsol
  real(dp) :: group_mass = 4.d0
  real(dp) :: lp_mass = 20.d0
  real(dp) :: imf_m0 = 0.1d0
  real(dp) :: imf_m1 = 0.5d0
  real(dp) :: imf_m2 = 300.d0
  real(dp) :: imf_a1 = -1.3d0
  real(dp) :: imf_a2 = -2.3d0
  integer :: uniform_rand_seed = 42
#endif

end module pm_parameters
