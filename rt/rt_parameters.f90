module rt_parameters
  use hydro_parameters
  use constants
#ifdef RTZ
  use rtz_module
#endif

#ifdef NGROUPS
  integer,parameter::nGroups=NGROUPS          ! # of photon groups (set in Makefile)
#else
  integer,parameter::nGroups=1
#endif
  integer,parameter::nRTvar=nGroups*(1+ndim) ! # of RT variables (photon density and flux)

  real(dp),dimension(1:MAXLEVEL)::rt_c=0.,rt_c2=0.!RT  const. (user units, set in init_rt)
  real(dp),dimension(1:MAXLEVEL)::rt_c_cgs=c_cgs           !   Reduced lightspeed [cm s-1]
  real(dp),parameter::one_over_c_cgs=3.335640484668562d-11 !         Save some computation
  real(dp),allocatable,dimension(:,:)::lambda1,lambda4                   ! HLL eigenvalues
#ifndef NPRE
  real(dp),parameter::smallNp=1d-30                 !               Minimum photon density
#else
#if NPRE==4
  real(dp),parameter::smallNp=1d-30                 !               Minimum photon density
#else
  real(dp),parameter::smallNp=1d-50                 !               Minimum photon density
#endif
#endif
  ! Ion species---------------------------------------------------------------------------
#ifdef NIONS
  integer,parameter::nIons=NIONS                    !   # of ion species (set in Makefile)
#else
  integer,parameter::nIons=3                        !   HII and optionally HI, HeII, HeIII
#endif
  integer::nIonsUsed=0                              ! # species used (as opposed to alloc)
  integer::iIons=6                                  !    Starting index of ion states in U
  ! Ionization energies
#ifdef RTZ
  real(dp),dimension(1:27,1:27)::ionEvs             !                       Set in rt_init
#else
  real(dp),dimension(nIons)::ionEvs                 !                       Set in rt_init
#endif
  real(dp),parameter::ionEv_HI    = 11.20d0
  real(dp),parameter::ionEv_HII   = 13.60d0
  real(dp),parameter::ionEv_HeII  = 24.59d0
  real(dp),parameter::ionEv_HeIII = 54.42d0
  logical::isHe=.true.                              !     He ionization fractions tracked?
  logical::isH2=.false.                             !                          H2 tracked?
  integer::ixHI=0, ixHII=0, ixHeII=0, ixHeIII=0     !      Indexes of ionization fractions
  logical::is_SED_single_Z=.false.                  !                   Tracks if single Z
                                                    !                 in SED interpolation

  ! RT_PARAMS namelist--------------------------------------------------------------------
  logical::rt_advect=.false.           ! Advection of photons?                           !
  logical::rt_smooth=.false.           ! Smooth the discrete RT update of op. splitting  !
  real(dp)::rt_Tconst=-1               ! If pos. use this value for all T-depend. rates  !
  logical::rt_isTconst=.false.         ! Const rates activated?                          !
  logical::rt_star=.false.             ! Activate radiation from star particles?         !
  logical::rt_AGN=.false.              ! Activate radiation from sink particles on central cloud !
  logical::rt_sink=.false.             ! Activate radiation from sinks
  logical::rt_sink_central_cloud=.true.! Radiation from sinks only on central cloud particle !
  real(dp)::rt_esc_frac=1d0            ! Escape fraction of light from stellar particles !
  logical::rt_is_init_xion=.false.     ! Initialize ionization from T profile?           !
  character(LEN=10)::rt_flux_scheme='glf'                                                !
  logical::rt_use_hll=.false.          ! Use hll flux (or the default glf)               !
  logical::rt_second_order=.false.     ! Enable 2nd-order MUSCL-Hancock RT advection     !
  integer::rt_slope_type=1             ! TVD slope limiter for RT (1=minmod, 2=moncen)   !
  logical::rt_time_trace=.true.        ! Half-step flux-slope MUSCL-Hancock predictor    !
  real(dp)::rt_divf_gate=0.25d0        ! div(f)/(ndim-1) threshold for 1st-order near srcs !
  integer(kind=8)::rt_nfloor_hits=0    ! Diagnostic count of Np < smallNp floor hits     !
  integer(kind=8)::rt_nrescale_hits=0  ! Diagnostic count of |F| > c*Np rescales         !
  
  logical::rt_is_vacuum_bound=.false.
  !! if true, boundary ghost cells are treated as vacuum to prevent any artificial inward flux

  logical::rt_is_outflow_bound=.false. ! Make all boundaries=outflow for RT              !
  real(dp)::rt_courant_factor=0.8d0    ! Courant factor for RT timesteps                 !
  logical::rt_refine=.false.           ! Refine on RT-related conditions?                !
  real(dp)::rt_err_grad_cn=-1.0        ! Photon flux gradient for refinement             !
  real(dp)::rt_floor_cn=1d-10          ! Photon flux floor for refinement                !
  real(dp)::rt_err_grad_xHI=-1.0       ! Ionization state gradient for refinement        !
  real(dp)::rt_err_grad_xHII=-1.0      ! Ionization state gradient for refinement        !
  real(dp)::rt_refine_aexp=-1.0        ! Start a for RT gradient refinement              !
  real(dp)::rt_floor_xHI=1d-10         ! Ionization state floor for refinement           !
  real(dp)::rt_floor_xHII=1d-10        ! Ionization state floor for refinement           !
  real(dp),dimension(1:MAXLEVEL)::rt_c_fraction=1d0  ! Lightspeed fraction for RT        !
  ! Light-speed ramp, Rosdahl & Teyssier 2015 sec. 3.7: "We start the experiment
  ! at a full light speed and converge exponentially towards c~ over 3e4 RHD
  ! time-steps. We do this specifically to capture the sudden and short lived
  ! pile-up of trapped photons by the gas". rt_c_ramp_nstep <= 0 disables it, so
  ! runs that do not ask for it are unaffected.
  integer ::rt_c_ramp_nstep=0                        ! RHD steps to converge over
  real(dp)::rt_c_ramp_start=1d0                      ! initial lightspeed fraction
  real(dp),dimension(1:MAXLEVEL)::rt_c_fraction_tgt=1d0 ! target, saved at init
  integer::rt_nsubcycle=1              ! Maximum number of RT-steps during one hydro/    !
                                       ! gravity/etc timestep                            !
  logical::rt_otsa=.true.              ! Use on-the-spot approximation                   !
  logical::rt_isDiffuseUVsrc=.false.   ! UV emission from low-density cells              !
  real(dp)::rt_UVsrc_nHmax=-1d0        ! Density threshold for UV emission               !
  logical::upload_equilibrium_x=.false.! Enforce equilibrium xion when uploading         !
  integer::heat_unresolved_HII=0       ! Subgrid model heating unresolved HII regions    !
  integer::iHIIheat=6                  ! Var index for HII heating                       !
  logical::cosmic_rays=.false.         ! Include cosmic ray ionisation                   !

  character(LEN=128)::hll_evals_file=''! File HLL eigenvalues                            !
  character(LEN=128)::sed_dir=''       ! Dir containing stellar energy distributions     !
  character(LEN=128)::uv_file=''       ! File containing stellar energy distributions    !

  ! RT_GROUPS namelist--------------------------------------------------------------------
  integer::sedprops_update=-1                      ! Update sedprops from star populations
  ! negative: never update, 0:update on init, pos x: update every x coarse steps
  logical::SED_isEgy=.false. ! Integrate energy out of SEDs rather than photon count
  ! Grop props: avg and energy weigthed photoionization c-section (cm2), avg. energy (ev).
  ! Indexes nGroups, nIons stand for photon group vs species (e.g. 1=H, 2=He).
  integer,dimension(nGroups)::iGroups=1                          ! Start indices of groups
#ifdef RTZ
  real(dp),dimension(nGroups,1:27,1:27)::group_csn=0, group_cse=0! Cross sections (cm2)
  real(dp),dimension(nGroups,3)::group_csn_dust=0   !    Cross sections (cm2)
#else
  real(dp),dimension(nGroups,nIons)::group_csn=0, group_cse=0    !    Cross sections (cm2)
#endif
  real(dp),dimension(nGroups)::group_egy=0                       !  Avg photon energy (ev)
  real(dp),dimension(nGroups)::group_egy_AGNfrac=0               !  Fraction of AGN energy
  real(dp),dimension(nGroups)::groupL0=13.60                     ! Wavelength lower limits
  real(dp),dimension(nGroups)::groupL1=0                         ! Wavelength upper limits
  integer,dimension(nIons)::spec2group=0                 !Ion -> group # in recombinations

  ! Imposed boundary condition variables
  real(dp),dimension(1:MAXBOUND,1:nrtvar)::rt_boundary_var
  real(dp),dimension(1:MAXBOUND)::rt_n_bound=0.0d0
  real(dp),dimension(1:MAXBOUND)::rt_u_bound=0.0d0
  real(dp),dimension(1:MAXBOUND)::rt_v_bound=0.0d0
  real(dp),dimension(1:MAXBOUND)::rt_w_bound=0.0d0
  ! photon flux [# cm-2 s-1] of each group through an imposed boundary (bound_type=3), along rt_u_bound:
  ! sets every group's photon density and flux there (rt_n_bound sets group 1's only)
  real(dp),dimension(1:MAXBOUND,1:nGroups)::rt_flux_bound=0.0d0

  ! Initial condition RT regions parameters----------------------------------------------
  integer                           ::rt_nregion=0
  character(LEN=10),dimension(1:MAXREGION)::rt_region_type='square'
  real(dp),dimension(1:MAXREGION)   ::rt_reg_x_center=0.
  real(dp),dimension(1:MAXREGION)   ::rt_reg_y_center=0.
  real(dp),dimension(1:MAXREGION)   ::rt_reg_z_center=0.
  real(dp),dimension(1:MAXREGION)   ::rt_reg_length_x=1.E10
  real(dp),dimension(1:MAXREGION)   ::rt_reg_length_y=1.E10
  real(dp),dimension(1:MAXREGION)   ::rt_reg_length_z=1.E10
  real(dp),dimension(1:MAXREGION)   ::rt_exp_region=2.0
  integer,dimension(1:MAXREGION)    ::rt_reg_group=1
  real(dp),dimension(1:MAXREGION)   ::rt_n_region=0.                      ! Photon density
  real(dp),dimension(1:MAXREGION)   ::rt_u_region=0.                         ! Photon flux
  real(dp),dimension(1:MAXREGION)   ::rt_v_region=0.                         ! Photon flux
  real(dp),dimension(1:MAXREGION)   ::rt_w_region=0.                         ! Photon flux

   ! RT source regions parameters----------------------------------------------------------
  integer                           ::rt_nsource=0
  character(LEN=10),dimension(1:MAXREGION)::rt_source_type='square'
  real(dp),dimension(1:MAXREGION)   ::rt_src_x_center=0.
  real(dp),dimension(1:MAXREGION)   ::rt_src_y_center=0.
  real(dp),dimension(1:MAXREGION)   ::rt_src_z_center=0.
  real(dp),dimension(1:MAXREGION)   ::rt_src_length_x=1.E10
  real(dp),dimension(1:MAXREGION)   ::rt_src_length_y=1.E10
  real(dp),dimension(1:MAXREGION)   ::rt_src_length_z=1.E10
  real(dp),dimension(1:MAXREGION)   ::rt_exp_source=2.0
  integer, dimension(1:MAXREGION)   ::rt_src_group=1
  real(dp),dimension(1:MAXREGION)   ::rt_n_source=0.                      ! Photon density
  real(dp),dimension(1:MAXREGION)   ::rt_u_source=0.                         ! Photon flux
  real(dp),dimension(1:MAXREGION)   ::rt_v_source=0.                         ! Photon flux
  real(dp),dimension(1:MAXREGION)   ::rt_w_source=0.                         ! Photon flux

  ! Indexing in flux_module
  integer,parameter::ifrt1=0                                                           ! 0
  integer,parameter::jfrt1=1-ndim/2                                               ! 0 or 1
  integer,parameter::kfrt1=1-ndim/3                                               ! 0 or 1

  ! Cooling statistics: avg loop # per cell, maximum loop #, # of cooling calls-----------
  logical::rt_output_coolstats=.false.    ! Output cooling statistics                     !
  integer*8::tot_cool_loopcnt=0,max_cool_loopcnt=0,n_cool_cells=0
  integer*8,dimension(20)::loopCodes=0

  ! SED statistics: Radiation emitted, total, last coarse step [#photons/10^50]-----------
  logical::showSEDstats=.true.
  real(dp)::tot_nPhot, step_nPhot, step_nStar, step_mStar

  ! H2 parameters ------------------------------------------------------------------------
  ! Self-shielding factor, see Nickerson, Teyssier, & Rosdahl (2018)
  ! Array to track which groups are in the Lyman-Werner band, 11.2 eV to 13.6 eV
  real(dp),dimension(1:NGROUPS)::ssh2 = 1d0
#ifndef RTZ
  real(dp),dimension(1:NGROUPS)::isLW = 0d0
#endif

  ! RT dust / IR parameters -------------------------------------------------------------
  ! Declared unconditionally. These are plain-RT quantities, not RTZ ones: they were
  ! inside the #ifdef RTZ below and duplicated verbatim in rt_cooling_module, because
  ! rt_cooling_module.f90 is not compiled in an RTZ build (MODOBJ adds it only under
  ! RT=1). That duplication blocked an RT+CALIMA-without-RTZ build and had already caused
  ! one "has no IMPLICIT type" error. rt_cooling_module now re-exports these names via its
  ! public list instead of redeclaring them, so every existing consumer is unaffected.
  logical::rt_isoPress=.false.         ! Use cE, not F, for rad. pressure
  real(dp)::rt_pressBoost=1d0          ! Boost on RT pressure
  logical::rt_isIR=.false.             ! Using IR scattering on dust?
  logical::rt_isIRtrap=.false.         ! IR trapping in NENER variable?
  logical::is_kIR_T=.false.            ! k_IR propto T^2?
  ! Reproduce Rosdahl & Teyssier 2015 eq. 79 EXACTLY, as their sec. 3.7 patch
  ! did: kappa_IR = kappa(iIR)*(T/10K)^2 with NO exp(-T_R/1000K) sublimation
  ! cutoff (that was added later), and, in rt_cooling_module, with the GAS
  ! temperature rather than the radiation temperature -- which is what their
  ! version used, and what rt_T_rad=.false. selects there. cooling_fine's
  ! trapping optical depth uses T_rad in their version either way. Default
  ! .false., so nothing else changes.
  logical::rt_kIR_RT15=.false.
  logical::rt_T_rad=.false.            ! Use T_gas = T_rad
  real(dp),dimension(nGroups)::kappaAbs=0! Dust absorption opacity
  real(dp),dimension(nGroups)::kappaSc=0 ! Dust scattering opacity
  logical::rt_vc=.false.               ! (semi-) relativistic RT
  integer::iIRtrapVar=1                !  Trapped IR energy variable index
  integer,parameter::iIR=1             !                    IR group index

#ifdef RTZ
  ! RTZ parameters -----------------------------------------------------------------------
  logical::rtz_cooling=.false. ! RTZ Non-equilibrium cooling ------------
  integer::rtz_equilibrium_test=-1 ! RTZ EQM test ------------------
  ! Shielding configuration (for equilibrium-test comparisons). The dust inside the cell: MW dust
  ! with 0, the local CALIMA dust and PAHs with 1-3 (MW without CALIMA), in the FUV band for the
  ! grains' processes, the LW band for the H2 and the CO band for the CO:
  !  0 = MW dust; NO shielding applied to CO photodissociation
  !  1 = local dust; NO shielding applied to CO
  !  2 = local dust; comp_SCO line shielding applied to CO (no dust)
  !  3 = full (default): local dust; comp_SCO times the CO-band dust transmission applied to CO
  integer::rtz_shielding_config=3
  logical::rtz_include_collisional_ionization=.true.
  logical::rtz_include_photoionization=.true.
  logical::rtz_include_cosmic_ray_ionization=.true.
  logical::rtz_include_charge_exchange=.true.
  logical::rtz_include_dust_recombination=.true.
  logical::rtz_include_HM12_UVB=.true.
  logical::isH2_rtz=.false.
  integer,dimension(1:NGROUPS)::isLW=0
  logical::isCO_rtz=.false.
  real(dp)::rtz_H2_clumping=1.d0
  real(dp)::rtz_UV_background_G0=0.d0
  real(dp)::rtz_primary_cosmic_ray_ionization_rate=0.d0
  real(dp)::rtz_max_cool_timestep=1.d11
  integer::rtz_eqm_min_its=50
  ! Diagnostic: set .false. to run with metals but no dust at all -- removes the
  ! grain opacity AND, consistently, the depletion of metals onto grains.  In
  ! this model both derive from dust_to_gas_scale_RR14, so they go together.
  logical::rtz_include_dust=.true.
  ! Temperature of the blackbody that group_csn, group_cse, group_egy and
  ! group_csn_dust are integrated over in rt_init.  Defaults to the value that
  ! used to be hardcoded there.  Set it to the source temperature so that the
  ! group properties describe the spectrum the run is actually driven by.
  real(dp)::rtz_source_temperature=1.d5
  ! Substep acceptance of rtz_solve_cooling: a substep is rejected (and halved) when T2, an ion or
  ! electron fraction, or a photon density / flux changes by more than this fraction. The defaults
  ! are the values that were compile-time constants in rtz_cooling_module (single-precision literals,
  ! kept so for bit-identical results). They bias an H II front by ~10% (0.01/0.01/0.02 is within
  ! 1% of converged): see notebooks/matched/README.md, "The substep tolerance".
  real(dp)::rtz_T_frac=0.1, rtz_x_frac=0.1, rtz_Np_frac=0.2, rtz_Fp_frac=0.5
  ! rtz_Fp_check_cN: measure each group's flux change in the substep check against c (Np + Np_MIN), the largest
  ! flux its photons can carry (reduce_flux keeps |Fp| <= c Np), instead of |Fp| + c Np_MIN. The check is then never
  ! stricter than the original one, and a flux far below c Np (a diffuse field, or one the gas absorbs within the
  ! substep, as with rt_otsa=.false. in dense dusty gas) no longer forces many substeps. The IR group (rt_isIR)
  ! keeps the original check: with IR trapping its Np holds the trapped photons during the solve, its Fp does not.
  ! .false. (default): the original check.
  logical::rtz_Fp_check_cN=.false.
  ! H and He by a coupled implicit solve in each substep, in place of the per-stage update.
  ! rtz_hhe_nsub: its sub-steps per substep (rates frozen); a stage alone relaxes exactly, so they only cut the
  ! error of the coupling between stages
  logical::rtz_hhe_implicit=.true.
  integer::rtz_hhe_nsub=4
  ! dC/dT of the semi-implicit temperature update: .false. a forward difference, C(T) and C(T(1 + 1e-5));
  ! .true. a central one, C(T(1 +- 1e-5)), one cooling call more per substep
  logical::rtz_dCdT_central=.false.
  ! rtz_rate_tables: the charge-exchange fits and the metals' recombination rates from cubic Hermite tables in
  ! log10 T (relative error ~1e-8); .false. evaluates the fits at every call, as before
  logical::rtz_rate_tables=.true.
  logical::rtz_single_cell_test=.false.
  character(len=256)::rtz_single_cell_test_file=''
  ! rtz_ode_solver: 'legacy' (default, original split solver) or 'ros2_core' (coupled 15-var L-stable ROS2 core)
  character(len=16)::rtz_ode_solver='legacy'
  real(dp)::rtz_ode_rtol=3.d-2
  real(dp)::rtz_ros2_gamma=1.7071067811865475d0   ! Verwer+1999: 1 + 1/sqrt(2) (monotone stiff stage-1 damping); 1 - 1/sqrt(2) = 0.2928932188134525d0
  real(dp)::rtz_dust_cache_tol=0.d0               ! per-cell compute_dust_precool drift tolerance (0 = disabled, default)
  real(dp),dimension(nGroups,1:27,1:27)::signc,sigec,PHrate
#endif

end module rt_parameters
