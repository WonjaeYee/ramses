! Non-equlibrium (in H2, H, He, e, C, N, O, Ne, Mg, Si, S, & Fe)
! cooling module for radiation-hydrodynamics.
! For details, see Rosdahl et al. (2013), Rosdahl & Teyssier (2015),
! Katz et al. (2017), Nickerson, Teyssier, & Rosdahl (2018), 
! Katz (2022), and Katz et al. (2022)
! Joki Rosdahl, Sarah Nickerson, Andreas Bleuler, Romain Teyssier
! and Harley Katz
! NOTE: T2=T/mu, Np = photon density, Fp = photon flux,
module rtz_cooling_module
   use amr_parameters, only: ndim, dp, nvector, condinit_kind
   use rt_parameters
   use constants
   use rtz_module
   use safe_math, only: safe_exp
   use molecules_module, only: comp_SH2, comp_SCO, lw_transmission, tau_dust_lw_mw, co_dust_to_lw
   use rtz_ode_solver_module, only: rtz_lu_factor, rtz_lu_solve, rtz_wrms_norm, rtz_pi_step_accept, rtz_pi_step_reject, rtz_tridiag_ros2
#ifdef CALIMA
   use dust_commons, only: dust_helper,tva_wdrift_batch,ntva,dust_ion_recombination,sigca_dust,sigcs_dust,sigcr_dust,&
                           sigcrat_dust,sigca_pah,sigcs_pah,sigcr_pah,&
                           group_csa_dust, group_css_dust, group_csr_dust,&
                           group_csa_pah, group_css_pah, group_csr_pah,&
                           att_len_dust
   use dust_init, only: init_dust_depletion_tests
   use dust_optics, only: get_IR_mean_cross_sections
#endif
   implicit none
#ifndef CALIMA
   ! without CALIMA there is no grain charge balance: grain recombination is always the fit
   logical, parameter :: dust_ion_recombination = .false.
#endif

   private   ! default
   public rtz_solve_cooling, rtz_set_model, PHrate, T2_min_fix, signc_dust, &
          rtz_run_single_cell_test, rtg_consts_level, rtz_code_hist
   integer*8, save :: rtz_code_hist(0:10) = 0

   ! real(dp),parameter::T2_min_fix=1d-2 ! Min temperature [K]
   real(dp),parameter::T2_min_fix=1d0 ! Min temperature [K]
   real(dp),parameter::T_min=0.1
   real(dp),parameter::x_MIN=1d-20, x_fm=1d-6
   real(dp),parameter::Np_min=1d-13
   ! The substep tolerances T_frac, x_frac, Np_frac, Fp_frac are namelist parameters now
   ! (rtz_T_frac, rtz_x_frac, rtz_Np_frac, rtz_Fp_frac in &RT_PARAMS, rt_parameters.f90)
   real(dp),dimension(nGroups, 3)::signc_dust
   ! the level whose group constants (rtz_updateRTGroups_CoolConstants) are current: set by cooling_fine for the
   ! duration of its call (the group properties do not change within it), -1 otherwise
   integer, save :: rtg_consts_level = -1
   real(dp), save :: t_rad = 0.0_dp
   real(dp), save :: t_cool = 0.0_dp
   real(dp), save :: t_dust = 0.0_dp
   real(dp), save :: t_mol = 0.0_dp
   real(dp), save :: t_ion = 0.0_dp
   real(dp), save :: t_last = 0.0_dp
#ifdef CALIMA
   real(dp), save :: t_dust_rad_rates = 0.0_dp
   real(dp), save :: t_dust_anisotropy = 0.0_dp
   real(dp), save :: t_dust_precool = 0.0_dp
   real(dp), save :: t_dust_update = 0.0_dp
#endif
   ! Mode 3 shielding test: last rtz_cool_step call values for output comparison
   real(dp), save :: eqm_dust_to_gas_mw = 1.0_dp
#ifdef CALIMA
   real(dp), save :: eqm_tau_dust_LW_new = 0.0_dp, eqm_tau_dust_CO_new = 0.0_dp
#endif
   ! The recombination and collisional-ionisation rate of each (ion, element) at the last
   ! temperature it was evaluated at: at fixed temperature (rt_Tconst) the ion update asks for the
   ! same rates at every substep and in every cell (as charge_exchange_module does for its rates)
   real(dp), dimension(27,27), save :: rec_T = -1d0, rec_rate = 0d0
   real(dp), dimension(27,27), save :: cion_T = -1d0, cion_rate = 0d0

  
  ! temporal brutal force trial
  ! real(dp),parameter::T2_min_fix=1d-2 ! Min temperature [K]
  ! real(dp),parameter::T_min=0.1, T_frac=10.0
  ! real(dp),parameter::x_min=1d-20, x_fm=1d-6, x_frac=10.0
  ! real(dp),parameter::Np_min=1d-13, Np_frac=2.0
  ! real(dp),parameter::Fp_frac=5.0

CONTAINS

   SUBROUTINE rtz_set_model(h, omegab, omega0, omegaL, astart_sim, T2_sim)
   ! Initialize cooling. All these parameters are unused at the moment and
   ! are only there for the original cooling-module.
   ! h (dble)            => H0/100
   ! omegab (dble)       => Omega Baryons
   ! omega0 (dble)       => Omega Matter total
   ! omegaL (dble)       => Omega Lambda
   ! astart_sim (dble)   => Redshift at which we start the simulation
   ! T2_sim (dble)      <=  Starting temperature in simulation?
   !-------------------------------------------------------------------------
   integer::ilevel
   real(dp) :: h, omegab, omega0, omegaL, astart_sim, T2_sim
   real(dp) :: z_decoupling, z_start_sim
   real(dp) :: astart=0.0001, aend, dasura, mu=1., ne
   !-------------------------------------------------------------------------

   ! Calculate initial temperature
   if (astart_sim < astart) then
      write(*,*) 'ERROR in set_model : astart_sim is too small.'
      write(*,*) 'astart     =',astart
      write(*,*) 'astart_sim =',astart_sim
      STOP
   endif
   aend=astart_sim
   dasura=0.02d0

   call update_rt_c

   if(nrestart==0 .and. cosmo) then
         ! Use approximate temperature evolution from 
         ! https://arxiv.org/pdf/astro-ph/0608032
         ! This ignores compton cooling but should be ok
         ! Just don't start the simulation at too high of redshift
         z_decoupling = 150.d0 * ((omegab * h * h /0.023d0)**(2.d0/5.d0))
         z_decoupling = z_decoupling - 1.d0

         z_start_sim = (1.d0 / astart_sim) - 1.d0

         ! If redshift is less than the decoupling redshift, scale by (1+z)^2      
         if (z_start_sim .lt. z_decoupling) then
            T2_sim = 2.725 * (1.d0 + z_decoupling)
            T2_sim = T2_sim * ((1.d0 + z_start_sim)/(1.d0 + z_decoupling))**2.d0
         ! If redshift is greater than the decoupling redshift, use CMB temp.
         else
            T2_sim = 2.725 * (1.d0 + z_start_sim)
         end if
   end if                                   

   END SUBROUTINE rtz_set_model

!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
SUBROUTINE rtz_solve_cooling(T2, aexp, xion, nElement, nCO, &
#ifdef RT
      & Np, Fp, p_gas, dNpdt, dFpdt, ilevel, &
#endif
      & dt, nCell, dx_SS_H2, &
      err_idx &
#ifdef CALIMA
      , sigma &
      , rho_dust &
      , rho_pah &
      , sigma_strain &
#endif
      , ddt_initial &
      , tleft_initial &
   )
   ! Semi-implicitly solve for new temperature, ionization states,
   ! photon density/flux, and gas velocity in a number of cells.
   ! Parameters:
   ! T2     <=> T/mu [K]
   ! xion   <=> 27x27 array with all of the mass fractions of each ionization state
   ! Np     <=> nGroups photon number densities [cm-3]
   ! Fp     <=> nGroups * ndim photon number fluxes [cm-2 s-1]
   ! p_gas  <=> ndim gas momentum densities [cm s-1 g cm-3]
   ! dNpdt   =>  Op split increment in photon densities during dt
   ! dFpdt   =>  Op split increment in photon flux magnitudes during dt
   ! nElement=>  Number density of each element [cm^-3] (length 27)
   ! c_switch=>  Cooling switch (1 for cool/heat, 0 for no cool/heat) (OFF)
   ! dt      =>  Timestep size             [s]
   ! nCell   =>  Number of cells (length of all the above vectors)
   ! ilevel  =>  Refinement levels
   ! dx_SS_H2=>  Cell size [cm] used for H2 self shielding 
   !
   ! We use a slightly modified method of Anninos et al. (1997).
   !-------------------------------------------------------------------------
#ifdef CALIMA
   use dust_commons, only: dust_log, dust_log_tdust_solver_print_reset
   use dust_interface, only: rtgroups_reset_warm
#endif
   implicit none
   real(dp):: aexp
   real(dp),dimension(1:nvector):: T2
   real(dp),dimension(1:n_elements, 1:n_elements, 1:nvector):: xion
   real(dp),dimension(1:n_elements, 1:nvector):: nElement 
   real(dp),dimension(1:nvector):: nH
   real(dp),dimension(1:nvector):: nCO
#ifdef RT
   real(dp),dimension(1:ndim, 1:nvector):: p_gas
   real(dp),dimension(1:nGroups, 1:nvector):: Np, dNpdt
   real(dp),dimension(1:ndim, 1:nGroups, 1:nvector):: Fp, dFpdt
   integer::ilevel
   real(dp),dimension(1:nvector):: dx_SS_H2 
#endif
   !  logical,dimension(1:nvector):: c_switch
   real(dp)::dt
   integer::ncell
#ifdef CALIMA
   real(dp),dimension(1:nvector),intent(in) :: sigma
   real(dp),dimension(1:nvector,1:ndust),intent(inout) :: rho_dust
   real(dp),dimension(1:nvector,1:npah),intent(inout) :: rho_pah
   real(dp),dimension(1:nvector),intent(in),optional :: sigma_strain
#endif
   ! Optional: seed the sub-timestep for crash replay (crash-time ddt and tleft)
   real(dp), intent(in), optional :: ddt_initial, tleft_initial
!--------------------------------------------------------
   real(dp),dimension(1:nvector):: tLeft, ddt
   logical:: dt_ok
   real(dp):: dt_rec
   real(dp):: dT2
   real(dp),dimension(1:n_elements,1:n_elements):: dXion
   real(dp),dimension(1:n_elements):: dnElement 
   real(dp)::dCO
   integer::i, ia, nAct, nAct_next, loopcnt, code
   integer,dimension(1:nvector):: indAct              ! Active cell indexes
   real(dp):: one_over_x_FRAC, one_over_T_FRAC
#ifdef RT
   integer::ig
   real(dp):: one_over_rt_c_cgs, one_over_egy_IR_erg
   real(dp):: one_over_Np_FRAC, one_over_Fp_FRAC
   real(dp),dimension(1:ndim):: dp_gas
   real(dp),dimension(nGroups):: dNp
   real(dp),dimension(1:ndim, 1:nGroups):: dFp
   real(dp),dimension(1:nGroups):: group_egy_ratio, group_egy_erg
#endif
   integer*8,dimension(0:20)::loopCodes=0
   integer, dimension(1:nvector) :: cellcnt    ! per-cell failure count
   integer :: last_code                        ! code from last cell's last step
   integer::iElement, ion_fracs
   real(dp)::current_mass_frac
   integer:: i_interp, convergence_counter
   integer :: eqm_minutes
   real(dp) :: eqm_tstart, eqm_tend, eqm_elapsed, eqm_seconds
   integer :: base_unit = 100
   integer :: element_unit, j, iIon
   character(len=50) :: element_filename
   integer :: dust_unit, pah_unit
   character(len=50) :: dust_filename, pah_filename
   real(dp), allocatable :: ytmp(:)
   real(dp), dimension(1:50)::saved_cooling_rates
   character(len=20), dimension(1:50)::saved_cooling_rates_names
   real(dp)::TK_to_save(1:nvector), mu_to_save(1:nvector)
#ifdef CALIMA
   real(dp),dimension(1:ndust)::drho_dust
   real(dp),dimension(1:npah)::drho_pah
#endif
   ! Mode 3 shielding output
   integer :: shld_unit
   real(dp) :: N_H_col, N_H2_col, tau_shld_old, tau_shld_new, f_SH2_out, f_CO_out

   integer::nx_loc
   real(dp)::scale, dx_loc, vol_loc
   real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v

   ! temporal index to check problem
   integer::err_idx
   integer,parameter::loopcnt_limit=100000

   ! print not only the loopCodes but also details
   integer::loopCode_idx1,loopCode_idx2
   integer*8,dimension(1:nGroups):: loopCodes01
   integer*8,dimension(1:nGroups,1:ndim):: loopCodes02
   ! Indexed by ion stage, 1..n_ions, and n_ions reaches 27 (Fe) with the full networks
   integer*8,dimension(1:n_elements,1:n_elements):: loopCodes08,loopCodes09
   integer*8,dimension(1:n_elements,0:n_elements):: loopCodes10
   logical:: lc_detail_inited, use_ros2_core
   real(dp),dimension(1:nvector):: ros2_E_prev
   real(dp):: ros2_E_cur, ros2_ne_core
   integer:: s0_precool_cell
  logical:: s0_precool_cached
#ifdef CALIMA
   real(dp):: s0_T_dust(1:max(ndust,1)), s0_Pcoll_dust(1:max(ndust,1)), s0_Prad_dust(1:max(ndust,1))
   real(dp):: s0_Pinj_dust(1:max(ndust,1)), s0_Prec_dust(1:max(ndust,1)), s0_H2_form_rate
   real(dp):: s0_Z_dust(1:max(ndust,1)), s0_Z_sigma(1:max(ndust,1)), s0_rec_ion_rate(1:n_elements)
   real(dp):: s0_Pinj_pah(1:max(npah,1)), s0_Prad_pah(1:max(npah,1)), s0_Prec_pah(1:max(npah,1))
   ! Stage 4: strictly per-cell compute_dust_precool drift cache (reset every rtz_solve_cooling call -> cool_queue=2 safe)
   integer:: dc_cell
   real(dp):: dc_TK, dc_ne, dc_G0, dc_xHI, dc_trans_dust, dc_f_shd, dc_f_shd_CO
   real(dp):: dc_rdust(1:max(ndust,1)), dc_rpah(1:max(npah,1))
#ifdef RT
   real(dp):: dc_Np(1:nGroups)
#endif
#endif
   ! Physical-time & steady-state stopping variables for rtz_equilibrium_test > 0
   real(dp):: t_eqm_elapsed, t_eqm_chk, eqm_T2_chk, eqm_xHI_chk, eqm_xH2_chk, eqm_rel_chg
   integer:: n_eqm_acc, eqm_max_its
#ifdef CALIMA
   real(dp):: eqm_rdust_chk(1:max(ndust,1)), eqm_rpah_chk(1:max(npah,1))
#endif
   ! Stage 0 + ddt-independent Stage 1 retry cache across rejected substeps (same cell, unchanged state)
   integer:: s0_cache_cell
   real(dp):: s0_rho, s0_Zsolar, s0_Z_over_Zsun, s0_dtg_mw, s0_dtm_mw
   real(dp):: s0_ne, s0_mu, s0_mu_dust_fac, s0_TK, s0_dT2, s0_xe, s0_phi_s
   real(dp):: s0_tot_cr, s0_H2_cr, s0_cr_scale, s0_ss_factor
   real(dp):: s0_tau_FUV, s0_tau_LW, s0_tau_CO, s0_trans_dust, s0_sh2_loc, s0_f_shd, s0_sco_loc, s0_f_shd_CO
   real(dp):: s0_bg_dust, s0_bg_CO, s0_adv_G0
   logical:: s0_band_later
   real(dp):: s0_nElement_dep(n_elements)
#ifdef RT
   real(dp),dimension(nGroups):: s0_dustAbs, s0_dustSc, s0_dustRp
   real(dp),dimension(nGroups):: s0_recRad, s0_recE, s0_phAbs, s0_phSc
#ifndef CALIMA
   real(dp),dimension(nGroups):: s0_kAbs_loc, s0_kSc_loc
#endif
   real(dp):: s0_rec_charge
   logical:: s0_has_s1
#endif
#ifdef CALIMA
   real(dp):: s0_rho_dust_tot
   real(dp),dimension(1:nGroups):: s0_pahAbs, s0_pahSc, s0_pahRp
  real(dp),dimension(1:max(npah,1),1:nGroups):: s0_pahAbs_bin
   real(dp),allocatable,save:: s0_fcharge_pah(:,:)
#endif
   
   ! the slots above nslot are never read; keep them defined for the whole-array updates of the
   ! equilibrium mode
   dXion(:,nslot+1:n_elements) = 0d0

   ! get cell size
   nx_loc = (icoarse_max-icoarse_min+1)
   scale = boxlen/dble(nx_loc)
   dx_loc = (0.5d0**ilevel)*scale
   vol_loc = dx_loc**ndim

   call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)

   ! if it is not initialized, it can be accumulated for all cells(?)
   loopCodes = 0

   loopCodes01 = 0
   loopCodes02 = 0
   ! Lazy zeroing of loopCodes08/09/10 (17.7 KB): only zeroed if a rejection hits code 8/9/10
   lc_detail_inited = .false.
   use_ros2_core = (trim(rtz_ode_solver) == 'ros2_core')
   ros2_E_prev(1:ncell) = 1.d0
   s0_cache_cell = -1
   s0_precool_cell = -1
   s0_precool_cached = .false.
#ifdef CALIMA
   dc_cell = -1
#endif

#ifdef RT
   if (rtg_consts_level /= ilevel) call rtz_updateRTGroups_CoolConstants(ilevel)
#endif
   ! Store some temporary variables reduce computations
   one_over_T_FRAC = 1d0 / rtz_T_frac
   one_over_x_FRAC = 1d0 / rtz_x_frac
#ifdef RT
   one_over_Np_FRAC = 1d0 / rtz_Np_frac
   one_over_Fp_FRAC = 1d0 / rtz_Fp_frac
   one_over_rt_c_cgs = 1d0 / rt_c_cgs(ilevel)
   group_egy_erg(1:nGroups) = group_egy(1:nGroups) * eV2erg
   if(rt_isIR) then
      group_egy_ratio(1:nGroups) = group_egy(1:nGroups) / group_egy(iIR)
      one_over_egy_IR_erg = 1d0 / group_egy_erg(iIR)
   endif
#endif
!-----------------------------------------------------------------------

   ! Check if we are running in equilibrium mode
   if (rtz_equilibrium_test.gt.0) then
      t_rad = 0.0_dp
      t_cool = 0.0_dp
      t_dust = 0.0_dp
      t_mol = 0.0_dp
      t_ion = 0.0_dp
      t_last = 0.0_dp
#ifdef CALIMA
      t_dust_rad_rates = 0.0_dp
      t_dust_anisotropy = 0.0_dp
      t_dust_precool = 0.0_dp
      t_dust_update = 0.0_dp
#endif
      call cpu_time(eqm_tstart)

      ! Open files for all elements
      do iElement= 1, n_elements
         if (elements(iElement)%atomic_number .gt. 0) then
            element_unit = base_unit + iElement
            write(element_filename, '("element_", I0, "_ions.dat")') iElement
            open(unit=element_unit, file=element_filename, status='unknown')
         end if
      end do

      ! Open file to save cooling and heating rates
      open(unit=base_unit+100, file='coolrates.dat', status='unknown')
#ifdef CALIMA
      dust_unit = base_unit + 200
      pah_unit = base_unit + 201
      open(unit=dust_unit, file='dust_rho.dat', status='unknown')
      open(unit=pah_unit, file='pah_rho.dat', status='unknown')
#endif
      if (rtz_equilibrium_test .eq. 3) then
         shld_unit = base_unit + 202
         open(unit=shld_unit, file='shielding_factors.dat', status='replace')
         write(shld_unit,'(A)') '# nH  N_H  N_H2  x_H2  x_HI  x_CO  TK  Z_dust  ' // &
              'tau_dust_old  tau_dust_new  f_SH2  f_shd_old  f_shd_new  ' // &
              'f_shd_CO  local_G0_old  local_G0_new'
      end if

      if (rtz_equilibrium_test.eq.1 .or. rtz_equilibrium_test.eq.3) then
         !!! USE FOR EQM TESTS WITH COOLING AT CONSTANT RHO (modes 1 and 3)
         T2 = 1.d4 ! --> initialize at high temperature
         ! Set the ionization states to neutral
         xion = 0.d0
         do iElement=1,n_elements
            if (elements(iElement)%atomic_number .gt. 0) then
               xion(iElement,1,:) = 1.d0
            end if
         end do
      end if

      do i_interp = 1,300
         ! Initialize the convergence counter
         convergence_counter = 0

         if (rtz_equilibrium_test.eq.2) then
            !!! USE FOR EQM TESTS AT CONSTANT T
            ! Set the temperature
            rt_isTconst = .true.
            ! rt_Tconst = 10.d0**(((8.d0 - 2.d0) * (real(i_interp,dp) - 1.d0)/(300.d0-1.d0)) + 2.d0)
            rt_Tconst = 10.d0**(((8.d0 - 2.d0) * (300.d0 - real(i_interp,dp))/(299.d0)) + 2.d0)
         end if

         if (rtz_equilibrium_test.eq.1 .or. rtz_equilibrium_test.eq.3) then
            !!! USE FOR EQM TESTS WITH COOLING AT CONSTANT RHO (modes 1 and 3)
            ! Interpolate over density
            nElement(1:n_elements,1:ncell)  = 0.d0  ! Initialize to zero
            nElement(1,1:ncell)  = 10.d0**(((10.d0 - (-3.d0)) * (real(i_interp,dp) - 1.d0)/(300.d0-1.d0)) + (-3.d0))
            nElement(2,1:ncell)  = nElement(1,1:ncell) * 8.51d-02 ! Helium
            nElement(6,1:ncell)  = nElement(1,1:ncell) * 2.69d-04 * z_ave ! Carbon
            nElement(7,1:ncell)  = nElement(1,1:ncell) * 6.76d-05 * z_ave ! Nitrogen
            nElement(8,1:ncell)  = nElement(1,1:ncell) * 4.90d-04 * z_ave ! Oxygen
            nElement(10,1:ncell) = nElement(1,1:ncell) * 8.51d-05 * z_ave ! Neon
            nElement(12,1:ncell) = nElement(1,1:ncell) * 3.98d-05 * z_ave ! Magnesium
            nElement(14,1:ncell) = nElement(1,1:ncell) * 3.24d-05 * z_ave ! Silicon
            nElement(16,1:ncell) = nElement(1,1:ncell) * 1.32d-05 * z_ave ! Sulfur
            nElement(26,1:ncell) = nElement(1,1:ncell) * 3.16d-05 * z_ave ! Iron
            nCO(1:ncell) = 0.0 ! CO
#ifdef CALIMA
            call init_dust_depletion_tests(nElement,rho_dust,rho_pah)
#endif
         end if

         tleft(1:ncell) = 1.d40             ! Set to an arbitrarily large number
         ddt(1:ncell) = 10000.d0 * 365.25d0 * 60.d0 * 60.d0 ! First guess at sub-timestep lengths

         do i=1,ncell
            indact(i) = i                   !      Set up indexes of active cells

            ! set nH
            nH(i) = nElement(1,i)

            ! Ensure all state vars are legal:
            T2(i) = MAX(T2(i), T2_min_fix)

            ! Make sure the ionization fractions don't go below the min or max
            xion(1:n_elements,1:n_elements,i) = MIN(MAX(xion(1:n_elements,1:n_elements,i), x_MIN),1d0)

            ! Loop over each element and ensure that the ionization fractions sum to 1
            ! do iElement=1,n_elements
            !    ! Check if we are actually using that element
            !    if (elements(iElement)%atomic_number .gt. 0) then
            !       ! REDUCE SO THAT IONIZATION FRACTIONS SUM TO 1
            !       ion_fracs = elements(iElement)%n_ions + elements(iElement)%n_mol
            !       current_mass_frac = sum(xion(iElement,1:ion_fracs,i))
            !       do iIon=1,ion_fracs
            !          xion(iElement,iIon,i) = xion(iElement,iIon,i) + ((1.d0 - current_mass_frac) * (xion(iElement,iIon,i) / current_mass_frac))
            !       end do
            !    end if
            ! end do
         end do

         ! Loop until all cells have tleft=0
         ! **********************************************
         nAct=nCell                                      ! Currently active cells
         loopcnt=0 !; n_cool_cells=n_cool_cells+nCell     !             Statistics
         s0_cache_cell = -1
         s0_precool_cell = -1
         s0_precool_cached = .false.
#ifdef CALIMA
         dc_cell = -1
#endif
         t_eqm_elapsed = 0.d0
         t_eqm_chk = 0.d0
         n_eqm_acc = 0
         eqm_max_its = max(50000, 5*rtz_eqm_min_its)
         eqm_T2_chk = T2(1)
         eqm_xHI_chk = xion(1,1,1)
         eqm_xH2_chk = xion(1,3,1)
#ifdef CALIMA
         if (ndust > 0) eqm_rdust_chk(1:ndust) = rho_dust(1,1:ndust)
         if (npah  > 0) eqm_rpah_chk(1:npah)   = rho_pah(1,1:npah)
#endif
         do while (nAct .gt. 0)      ! Iterate while there are still active cells
            loopcnt=loopcnt+1 !  ;   tot_cool_loopcnt=tot_cool_loopcnt+nAct
            nAct_next=0                     ! Active cells for the next iteration
            do ia=1,nAct                             ! Loop over the active cells
               i = indAct(ia)                        !                 Cell index
               call rtz_cool_step(i)
               if(.not. dt_ok) then
                  ddt(i)=ddt(i)/2.                    ! Try again with smaller dt
                  if (loopcnt < eqm_max_its .and. ddt(i) > 0.d0) then
                     nAct_next=nAct_next+1 ; indAct(nAct_next) = i
                  end if
                  loopCodes(code) = loopCodes(code)+1
            rtz_code_hist(code) = rtz_code_hist(code) + 1
                  cycle
               endif
               n_eqm_acc = n_eqm_acc + 1
               t_eqm_elapsed = t_eqm_elapsed + ddt(i)
               s0_cache_cell = -1
               s0_precool_cell = -1
               s0_precool_cached = .false.
               ! Update the cell state (advance the time by ddt):
               T2(i) = T2(i) + dT2
               ! Check for convergence
               xion(:,:,i) = xion(:,:,i) + dXion(:,:)
               nElement(:,i) = nElement(:,i) + dnElement(:)
#ifdef CO
               nCO(i) = nCO(i) + dCO
#endif
#ifdef CALIMA
               rho_dust(i,1:ndust) = rho_dust(i,1:ndust) + drho_dust(1:ndust)
               rho_pah(i,1:npah) = rho_pah(i,1:npah) + drho_pah(1:npah)
#endif
               ! Stop when physical time reaches 1 Gyr, OR after >= 10 Myr once relative change
               ! over a >= 0.1 Myr / 200-step window is < 1e-3, OR at hard iteration cap.
               if (t_eqm_elapsed >= 1.d9 * 3.15576d7 .or. loopcnt >= eqm_max_its) then
                  tleft(i) = 0.0
               else if (mod(n_eqm_acc, 200) == 0) then
                  eqm_rel_chg = abs(T2(i) - eqm_T2_chk) / max(abs(T2(i)), 1.d-30)
                  eqm_rel_chg = max(eqm_rel_chg, abs(xion(1,1,i) - eqm_xHI_chk) / max(xion(1,1,i), 1.d-6))
                  if (isH2_rtz) eqm_rel_chg = max(eqm_rel_chg, abs(xion(1,3,i) - eqm_xH2_chk) / max(xion(1,3,i), 1.d-6))
#ifdef CALIMA
                  if (ndust > 0) eqm_rel_chg = max(eqm_rel_chg, maxval(abs(rho_dust(i,1:ndust) - eqm_rdust_chk(1:ndust)) &
                                                   / max(rho_dust(i,1:ndust), 1.d-3 * sum(rho_dust(i,1:ndust)) + 1.d-40)))
                  if (npah  > 0) eqm_rel_chg = max(eqm_rel_chg, maxval(abs(rho_pah(i,1:npah) - eqm_rpah_chk(1:npah)) &
                                                   / max(rho_pah(i,1:npah), 1.d-3 * (sum(rho_dust(i,1:ndust)) + sum(rho_pah(i,1:npah))) + 1.d-40)))
#endif
                  if (t_eqm_elapsed >= min(1.d7, max(1.d4, 4.35d9 / sqrt(max(nH(i), 1.d0)))) * 3.15576d7 &
                      .and. (t_eqm_elapsed - t_eqm_chk) >= min(1.d5, max(1.d2, 4.35d7 / sqrt(max(nH(i), 1.d0)))) * 3.15576d7 &
                      .and. eqm_rel_chg < 1.d-3) then
                     tleft(i) = 0.0
                  else
                     t_eqm_chk = t_eqm_elapsed
                     eqm_T2_chk = T2(i) ; eqm_xHI_chk = xion(1,1,i) ; eqm_xH2_chk = xion(1,3,i)
#ifdef CALIMA
                     if (ndust > 0) eqm_rdust_chk(1:ndust) = rho_dust(i,1:ndust)
                     if (npah  > 0) eqm_rpah_chk(1:npah)   = rho_pah(i,1:npah)
#endif
                     tleft(i) = max(tleft(i) - ddt(i), ddt(i))
                  end if
               else
                  tleft(i) = max(tleft(i) - ddt(i), ddt(i))
               end if
               if(tleft(i) .gt. 0.) then           ! Not finished with this cell
                  nAct_next=nAct_next+1 ; indAct(nAct_next) = i
               else if(tleft(i) .lt. 0.) then        ! Overshot by abs(tleft(i))
                  print*,'In rtz_solve_cooling: tleft < 0  !!'
                  stop
               endif
               ddt(i)=min(dt_rec,tleft(i))    ! Use recommended dt from rtz_cool_step
            end do ! end loop over active cells
            nAct=nAct_next
         end do ! end iterative loop

         ! Write for debugging
         if (rtz_equilibrium_test.eq.2) then
            if (isH2_rtz .and. .not. use_ros2_core) then 
               write(*,*) rt_Tconst, loopcnt, xion(1,1,1), xion(1,2,1), xion(1,3,1)
            else
               write(*,*) rt_Tconst, loopcnt, xion(1,1,1), xion(1,2,1)
            end if
#ifdef CALIMA
            if (ndust > 0) write(dust_unit,'(*(ES15.6, ", "))') rt_Tconst, real(loopcnt,dp), rho_dust(i,1:ndust), dust_helper%T_dust(1:ndust)
            if (npah > 0) write(pah_unit,'(*(ES15.6, ", "))') rt_Tconst, real(loopcnt,dp), rho_pah(i,1:npah)
#endif
         end if

         if (rtz_equilibrium_test.eq.1 .or. rtz_equilibrium_test.eq.3) then
            write(*,*) nH(i), TK_to_save(i), T2(i), mu_to_save(i), loopcnt, xion(1,1,1), xion(1,2,1), xion(1,3,1)

            ! Write the cooling and heating rates to file
            if (i_interp.eq.1) write(base_unit+100,'(*(A20, ", "))') 'rho', 'T', 'Tmu', 'mu', saved_cooling_rates_names
            write(base_unit+100,'(*(ES15.6E3, ", "))') nH(i), TK_to_save(i), T2(i), mu_to_save(i), saved_cooling_rates
#ifdef CALIMA
            if (ndust > 0) write(dust_unit,'(*(ES15.6E3, ", "))') nH(i), TK_to_save(i), T2(i), mu_to_save(i), rho_dust(i,1:ndust), dust_helper%T_dust(1:ndust)
            if (npah > 0) write(pah_unit,'(*(ES15.6E3, ", "))') nH(i), TK_to_save(i), T2(i), mu_to_save(i), rho_pah(i,1:npah)
#endif
         end if

         ! Mode 3: write shielding factors at equilibrium
         if (rtz_equilibrium_test .eq. 3) then
            N_H_col  = nElement(1, i) * dx_SS_H2(i)
            N_H2_col = 0.5d0 * nElement(1, i) * xion(1, 3, i) * dx_SS_H2(i)
            ! "old": MW dust (Draine & Bertoldi 1996); "new": the run's (per-bin CALIMA) dust
            tau_shld_old = tau_dust_lw_mw(nElement(1,i), dx_SS_H2(i), eqm_dust_to_gas_mw)
#ifdef CALIMA
            tau_shld_new = eqm_tau_dust_LW_new
#else
            tau_shld_new = tau_shld_old   ! non-CALIMA: old and new are identical
#endif
            f_SH2_out = comp_SH2(0.5d0*nElement(1,i)*xion(1,3,i), dx_SS_H2(i))
            ! f_CO_out = line shielding × dust continuum (isotropic), as in rtz_cool_step
#ifdef CALIMA
            f_CO_out  = comp_SCO(nCO(i), 0.5d0*nElement(1,i)*xion(1,3,i), dx_SS_H2(i)) &
                      * lw_transmission(eqm_tau_dust_CO_new, 0d0)
#else
            f_CO_out  = comp_SCO(nCO(i), 0.5d0*nElement(1,i)*xion(1,3,i), dx_SS_H2(i)) &
                      * lw_transmission(co_dust_to_lw * tau_shld_new, 0d0)
#endif
            write(shld_unit, '(*(ES15.7," "))') nElement(1,i), N_H_col, N_H2_col, &
                 xion(1,3,i), xion(1,1,i), nCO(i)/nElement(1,i), TK_to_save(i), eqm_dust_to_gas_mw, &
                 tau_shld_old, tau_shld_new, f_SH2_out, &
                 f_SH2_out*lw_transmission(tau_shld_old, 0d0), f_SH2_out*lw_transmission(tau_shld_new, 0d0), &
                 f_CO_out, rtz_UV_background_G0*lw_transmission(tau_shld_old, 0d0), &
                 rtz_UV_background_G0*lw_transmission(tau_shld_new, 0d0)
         end if

         ! Write data to file
         do iElement = 1, n_elements
            if (elements(iElement)%atomic_number .gt. 0) then
               element_unit = base_unit + iElement
               if (rtz_equilibrium_test.eq.2) then
                  write(element_unit,'(ES15.6, I14, *(ES15.6))') rt_Tconst, loopcnt, &
                     (xion(iElement,j,1), j=1,elements(iElement)%n_ions + elements(iElement)%n_mol)
               else if (rtz_equilibrium_test.eq.1 .or. rtz_equilibrium_test.eq.3) then
                  write(element_unit,'(ES15.6, ES15.6, I14, *(ES15.6))') nH(i), TK_to_save(i), loopcnt, &
                     (xion(iElement,j,1), j=1,elements(iElement)%n_ions + elements(iElement)%n_mol)
               end if
            end if
         end do

      end do

      ! Close all element files
      do i = iElement, n_elements
         if (elements(iElement)%atomic_number .gt. 0) then
            close(base_unit + iElement)
         end if
      end do

      close(unit=base_unit+100)
#ifdef CALIMA
      close(unit=dust_unit)
      close(unit=pah_unit)
#endif
      if (rtz_equilibrium_test .eq. 3) close(unit=shld_unit)

      write(*,*) '!************************************************!'
      call cpu_time(eqm_tend)
      eqm_elapsed = max(0d0, eqm_tend - eqm_tstart)
      eqm_minutes = int(eqm_elapsed / 60d0)
      eqm_seconds = eqm_elapsed - 60d0 * real(eqm_minutes, dp)
      write(*,'(A,I0,A,F8.3,A)') 'rtz_equilibrium_test total runtime: ', eqm_minutes, ' min ', eqm_seconds, ' s'
#ifdef DEBUG
      write(*,*) '--- Timing Breakdown ---'
      write(*,'(A,F10.3,A)') '  RT/Radiation update:   ', t_rad, ' s'
      write(*,'(A,F10.3,A)') '  Cooling/all_cooling:   ', t_cool, ' s'
      write(*,'(A,F10.3,A)') '  Dust update (CALIMA):  ', t_dust, ' s'
      write(*,'(A,F10.3,A)') '  Molecules chemistry:   ', t_mol, ' s'
      write(*,'(A,F10.3,A)') '  Gas-phase ionizations: ', t_ion, ' s'
#ifdef CALIMA
      write(*,*) '  --- CALIMA Dust Subroutines Breakdown ---'
      write(*,'(A,F10.3,A)') '    compute_dust_rad_rates:      ', t_dust_rad_rates, ' s'
      write(*,'(A,F10.3,A)') '    compute_local_anisotropy:    ', t_dust_anisotropy, ' s'
      write(*,'(A,F10.3,A)') '    compute_dust_precool:        ', t_dust_precool, ' s'
      write(*,'(A,F10.3,A)') '    compute_dust_update:         ', t_dust_update, ' s'
#endif
      write(*,*) '------------------------'
#endif
      stop "Program terminated due to equilibrium test"

   ! Otherwise perform the normal loop
   else
#ifdef CALIMA
      call rtgroups_reset_warm(ncell)    ! WDB06rt: a new vector of cells
#endif
      tleft(1:ncell) = dt                !       Time left in dt for each cell
      ddt(1:ncell) = dt                  ! First guess at sub-timestep lengths
      if (present(ddt_initial)) ddt(1:ncell) = ddt_initial
      if (present(tleft_initial)) tleft(1:ncell) = tleft_initial

      do i=1,ncell
         indact(i) = i                   !      Set up indexes of active cells

         ! set nH
         nH(i) = nElement(1,i)

         ! Ensure all state vars are legal:
         T2(i) = MAX(T2(i), T2_min_fix)

         ! Make sure the ionization fractions don't go below the min or max
         xion(1:n_elements,1:nslot,i) = MIN(MAX(xion(1:n_elements,1:nslot,i), x_MIN),1d0)

         ! Loop over each element and ensure that the ionization fractions
         ! sum to 1
         ! do iElement=1,n_elements
         !    ! Check if we are actually using that element
         !    if (elements(iElement)%atomic_number .gt. 0) then
         !       ! REDUCE SO THAT IONIZATION FRACTIONS SUM TO 1
         !       ion_fracs = elements(iElement)%n_ions + elements(iElement)%n_mol

         !       ! New Method
         !       current_mass_frac = sum(xion(iElement,2:ion_fracs,i))
         !       xion(iElement,1,i) = 0.d0
         !       if (current_mass_frac.ge.0.d0 .and. current_mass_frac.le.1.d0) then
         !          xion(iElement,1,i) = 1.d0 - current_mass_frac
         !       else if (current_mass_frac.gt.1.d0) then
         !          do iIon=2,ion_fracs
         !             xion(iElement,iIon,i) = xion(iElement,iIon,i) + ((1.d0 - current_mass_frac) * (xion(iElement,iIon,i) / current_mass_frac))
         !          end do
         !       else 
         !          write(*,*) "NEGATIVE ION FRACTIONS...BIG PROBLEM"
         !       end if

         !       ! Old Method
         !       ! current_mass_frac = sum(xion(iElement,1:ion_fracs,i))
         !       ! do iIon=1,ion_fracs
         !       !    xion(iElement,iIon,i) = xion(iElement,iIon,i) + ((1.d0 - current_mass_frac) * (xion(iElement,iIon,i) / current_mass_frac))
         !       ! end do
         !    end if
         ! end do
#ifdef RT
         do ig=1,nGroups
            Np(ig,i) = MAX(smallNp, Np(ig,i))
            call reduce_flux(Fp(:,ig,i),Np(ig,i)*rt_c_cgs(ilevel))
         end do
#endif
      end do

      ! (The *_init copies that were made here for the crash dump were never read: the dump writes
      ! the crash-time state. Removed with their declarations.)

      ! Loop until all cells have tleft=0
      ! **********************************************
      nAct=nCell                                      ! Currently active cells
      cellcnt(1:nCell) = 0
      last_code = 0
      loopcnt=0 ; n_cool_cells=n_cool_cells+nCell     !             Statistics
      do while (nAct .gt. 0)      ! Iterate while there are still active cells
         loopcnt=loopcnt+1   ;   tot_cool_loopcnt=tot_cool_loopcnt+nAct
         ! if (rtz_single_cell_test .and. mod(loopcnt,50)==0) then
         if (rtz_single_cell_test) then
            i = indAct(1)
            write(*,'(A,I6,A,I3,A,ES10.3,A,ES10.3,A,ES12.5)') &
               'iter:', loopcnt, ' code:', last_code, &
               ' ddt:', ddt(i), ' tleft:', tLeft(i), ' T2:', T2(i)
#ifdef RT
            if (mod(loopcnt,500)==0) write(*,*) '  Np:', Np(1:nGroups, i)
#endif
#ifdef CALIMA
            if (mod(loopcnt,500)==0) then
               write(*,*) '  Z_dust:', dust_helper%Z_dust(1:ndust)
               write(*,*) '  T_dust:', dust_helper%T_dust(1:ndust)
            end if
#endif
            write(*,*) 'loopCode_idx1:', loopCode_idx1
            write(*,*) 'loopCode_idx2:', loopCode_idx2
         end if
         if (loopcnt.gt.loopcnt_limit) then
            ! Find the active cell with the most individual failures
            ia = maxloc(cellcnt(indAct(1:nAct)), dim=1)
            i = indAct(ia)
            write(*,*)ilevel,rt_c_cgs(ilevel)
            write(*,*) "Too high loopcnt:", loopcnt
            write(*,*) 'This is raised in `rtz_solve_cooling`'
            write(*,*) '  nAct:', nAct
            write(*,*) '   tleft(active):', tLeft(indAct(1:nAct))
            write(*,*) '     ddt(active):', ddt(indAct(1:nAct))
            write(*,*) '  dt_rec:', dt_rec, new_line('')
            write(*,*) 'code:', code
#ifdef CALIMA
            write(*,*) 'dust_T    :', dust_helper%T_dust(1:ndust)
            write(*,*) 'dust_Z    :', dust_helper%Z_dust(1:ndust)
            write(*,*) 'Pinj_dust :', dust_helper%Pinj_dust(1:ndust)
            write(*,*) 'Prad_dust :', dust_helper%Prad_dust(1:ndust)
            write(*,*) 'Prec_dust :', dust_helper%Prec_dust(1:ndust)
            write(*,*) 'Pcoll_dust:', dust_helper%Pcoll_dust(1:ndust)
#endif
            write(*,"(A11, *(X, I6))") ' loopCodes:', loopCodes(0:10)
            write(*,*) '(from code 0)'
            write(*,"(A11, *(X, I6))") 'loopCodes01:', loopCodes01
            write(*,*) '(Np update: nGroups)'
            write(*,"(A11)") 'loopCodes02:'
            do loopCode_idx1=1,nGroups
               write(*,"(*(X, I6))") loopCodes02(loopCode_idx1, 1:ndim)
            end do
            write(*,*) '(Fp update: nGroups, ndim)'
            if (.not. lc_detail_inited) then
               loopCodes08(:,1:nslot) = 0; loopCodes09(:,1:nslot) = 0; loopCodes10(:,0:nslot) = 0
               lc_detail_inited = .true.
            end if
            write(*,"(A11)") 'loopCodes08:'
            do loopCode_idx1=1,n_elements
               if (elements(loopCode_idx1)%atomic_number > 0) then
                  write(*,"(I2, A, *(X,I6))") loopCode_idx1, ':', loopCodes08(loopCode_idx1, 1:elements(loopCode_idx1)%n_ions)
               end if
            end do
            write(*,*) '(xion update: n_elements, n_ions)'
            write(*,"(A11)") 'loopCodes09:'
            do loopCode_idx1=1,n_elements
               if (elements(loopCode_idx1)%atomic_number > 0) then
                  write(*,"(I2, A, *(X,I6))") loopCode_idx1, ':', loopCodes09(loopCode_idx1, 1:elements(loopCode_idx1)%n_ions)
               end if
            end do
            write(*,*) '(ne update: n_elements, n_ions)'
            write(*,"(A11)") 'loopCodes10:'
            do loopCode_idx1=1,n_elements
               if (elements(loopCode_idx1)%atomic_number > 0) then
                  write(*,"(I2, A, *(X,I6))") loopCode_idx1, ':', loopCodes10(loopCode_idx1, 0:elements(loopCode_idx1)%n_ions)
               end if
            end do
            write(*,*) '(negative density from dust update: n_elements, n_ions)'
            ! Wonjae error message above
            ! Curro error message below
            write(*,*) 'max per-cell failures:', cellcnt(i), &
                       '  mean:', sum(cellcnt(indAct(1:nAct)))/nAct
            write(*,*) 'per-cell failures (active):', cellcnt(indAct(1:nAct))
            ! ---- machine-readable crash cell dump for single-cell replay ----
            ! Writes the CRASH-TIME state (T2/Np/rho_dust at the point of
            ! loopcnt>100000) plus crash-time ddt and tleft, so the replay
            ! starts at the exact stuck state and reproduces the crash.
            block
               integer, parameter :: dump_unit = 998
               open(unit=dump_unit, file='rtz_crash_cell_dump.dat', &
                    status='replace', action='write')
               write(dump_unit,*) n_elements, nGroups, ndim
               write(dump_unit,*) aexp, dt, dx_SS_H2(i), ilevel, nCell, rt_c_cgs(ilevel), &
                                  ddt(i), tLeft(i)
               write(dump_unit,*) T2(i)
               write(dump_unit,*) xion(1:n_elements, 1:n_elements, i)
               write(dump_unit,*) nElement(1:n_elements, i)
               write(dump_unit,*) nCO(i)
#ifdef RT
               write(dump_unit,*) Np(1:nGroups, i)
               write(dump_unit,*) Fp(1:ndim, 1:nGroups, i)
               write(dump_unit,*) p_gas(1:ndim, i)
               write(dump_unit,*) dNpdt(1:nGroups, i)
               write(dump_unit,*) dFpdt(1:ndim, 1:nGroups, i)
#endif
#ifdef CALIMA
               write(dump_unit,*) sigma(i)
#if NDUST>0
               write(dump_unit,*) rho_dust(i, 1:ndust)
#endif
#if NPAH>0
               write(dump_unit,*) rho_pah(i, 1:npah)
#endif
#endif
               close(dump_unit)
               write(*,*) 'Crash-time cell state written to rtz_crash_cell_dump.dat'
            end block
            ! ---- end crash cell dump ----
            err_idx = i
            return ! to check other quantities, return instead of stop
         end if
         nAct_next=0                     ! Active cells for the next iteration
         do ia=1,nAct                             ! Loop over the active cells
            i = indAct(ia)                        !                 Cell index

#ifdef RTZ_ONE_CELL_TEST
            write(*,"(A10, X, I6, A10, X, E22.15)") "loopcnt:", loopcnt, "ddt:", ddt(i)
#endif

            call rtz_cool_step(i)

#ifdef RTZ_ONE_CELL_TEST
            write(*,"(A10, X, I6, A10, X, E22.15)") "code:", code, "dt_rec:", dt_rec
            write(*,*) ''
#endif

            loopCodes(code) = loopCodes(code)+1
            rtz_code_hist(code) = rtz_code_hist(code) + 1
            ! start index with 0 to print code=0 case
            ! details of them (e.g., loopCodes01) are counted
            ! when we return from rtz_cool_step

            if(.not. dt_ok) then
               if (use_ros2_core) then
                  if (code == 1 .or. code == 3 .or. code == 9) then
                     ddt(i) = rtz_pi_step_reject(ddt(i), ros2_E_cur)
                  else
                     ddt(i) = max(dt_rec, 0.1d0 * ddt(i))
                  end if
               else
                  ddt(i) = ddt(i)/2.                    ! Try again with smaller dt
               end if
               ! Guard: ddt underflow to IEEE zero — can't make progress, bail.
               ! Halving never makes ddt negative, so the test must catch zero (and NaN): with
               ! "ddt < 0" a cell that fails at any substep length spun to loopcnt_limit.
               if (.not. (ddt(i) > 0d0)) then
                  write(*,*) 'rtz_solve_cooling: the substep of cell', i, 'underflowed to zero, code', code
                  write(*,*) '  n_H =', nH(i), 'cm^-3, T2 =', T2(i), 'K'
                  ! With no hydrogen every rate is 0/0 (x_e = n_e/n_H): the clamp in the ion update
                  ! turns the NaN into x_MIN and the step fails (code 8) whatever its length. This
                  ! is what initial conditions without element mass fractions (var_region(1,:)=0)
                  ! give once the network is on.
                  if (.not. (nH(i) > 0d0)) write(*,*) '  no hydrogen: RTZ needs the element (and ion)', &
                     ' mass fractions in the initial conditions, e.g. var_region'
                  err_idx = i
                  return
               end if
               nAct_next=nAct_next+1 ; indAct(nAct_next) = i
               cellcnt(i) = cellcnt(i) + 1
               last_code = code
               cycle
            endif
            last_code = 0   ! successful step
            s0_cache_cell = -1   ! cell state is about to be updated; invalidate Stage 0 retry cache
            s0_precool_cell = -1
            s0_precool_cached = .false.
            ! Update the cell state (advance the time by ddt):
            T2(i) = T2(i) + dT2
            xion(:,1:nslot,i) = xion(:,1:nslot,i) + dXion(:,1:nslot)
            nElement(:,i) = nElement(:,i) + dnElement(:)
#ifdef CO
            nCO(i) = nCO(i) + dCO
#endif
#ifdef RT
            Np(:,i) = Np(:,i) + dNp(:)
            Fp(:,:,i) = Fp(:,:,i) + dFp(:,:)
            p_gas(:,i) = p_gas(:,i) + dp_gas(:)
#endif
#ifdef CALIMA
            rho_dust(i,1:ndust) = rho_dust(i,1:ndust) + drho_dust(1:ndust)
            rho_pah(i,1:npah) = rho_pah(i,1:npah) + drho_pah(1:npah)
#endif
            tleft(i)=tleft(i)-ddt(i)
            if(tleft(i) .gt. 0.) then           ! Not finished with this cell
               nAct_next=nAct_next+1 ; indAct(nAct_next) = i
            else if(tleft(i) .lt. 0.) then        ! Overshot by abs(tleft(i))
               print*,'In rtz_solve_cooling: tleft < 0  !!'
               stop
            endif
            ddt(i)=min(dt_rec,tleft(i))    ! Use recommended dt from rtz_cool_step
         end do ! end loop over active cells
         nAct=nAct_next
      end do ! end iterative loop
#ifdef CALIMA
      dust_helper%icell = 0              ! WDB06rt: past this vector, no cell's warm state applies
#endif

      ! loop statistics
      max_cool_loopcnt=max(max_cool_loopcnt,loopcnt)

#ifdef RTZ_ONE_CELL_TEST
      write(*,*) "`rtz_cool_step` is done with loopcnt:", loopcnt
      write(*,"(A11, *(X, I6))") ' loopCodes:', loopCodes
      write(*,*) '(from code 0)'
      write(*,"(A11, *(X, I6))") 'loopCodes01:', loopCodes01
      write(*,*) '(Np update: nGroups)'
      write(*,"(A11)") 'loopCodes02:'
      do loopCode_idx1=1,nGroups
         write(*,"(*(X, I6))") loopCodes02(loopCode_idx1, 1:ndim)
      end do
      write(*,*) '(Fp update: nGroups, ndim)'
      if (.not. lc_detail_inited) then
         loopCodes08(:,1:nslot) = 0; loopCodes09(:,1:nslot) = 0; loopCodes10(:,0:nslot) = 0
         lc_detail_inited = .true.
      end if
      write(*,"(A11)") 'loopCodes08:'
      do loopCode_idx1=1,n_elements
         if (elements(loopCode_idx1)%atomic_number > 0) then
            write(*,"(I2, A, *(X,I6))") loopCode_idx1, ':', loopCodes08(loopCode_idx1, 1:elements(loopCode_idx1)%n_ions)
         end if
      end do
      write(*,*) '(xion update: n_elements, n_ions)'
      write(*,"(A11)") 'loopCodes09:'
      do loopCode_idx1=1,n_elements
         if (elements(loopCode_idx1)%atomic_number > 0) then
            write(*,"(I2, A, *(X,I6))") loopCode_idx1, ':', loopCodes09(loopCode_idx1, 1:elements(loopCode_idx1)%n_ions)
         end if
      end do
      write(*,*) '(ne update: n_elements, n_ions)'
      write(*,"(A11)") 'loopCodes10:'
      do loopCode_idx1=1,n_elements
         if (elements(loopCode_idx1)%atomic_number > 0) then
            write(*,"(I2, A, *(X,I6))") loopCode_idx1, ':', loopCodes10(loopCode_idx1, 0:elements(loopCode_idx1)%n_ions)
         end if
      end do
      write(*,*) '(negative density from dust update: n_elements, n_ions)'
      ! Wonjae error message above
#endif

   end if

   contains

!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
   SUBROUTINE rtz_cool_step(icell)
      ! Compute change in cell state in timestep ddt(icell), or set in dt_rec
      ! a recommendation for new timestep if ddt(icell) proves too large.
      ! T2      => T/mu [K]                               -- dT2 is new value
      ! xion    => nion ionization fractions              --     dXion is new
      ! Np      => nGroups photon number densities [cm-3]  -- dNp is new value
      ! Fp      => nGroups * ndim photon fluxes [cm-2 s-1] -- dFp is new value
      ! p_gas   => ndim gas momenta [cm s-1 g cm-3]       --    dp_gas is new
      ! dNpdt   =>  Op split increment in photon densities during dt
      ! dFpdt   =>  Op split increment in photon flux magnitudes during dt
      ! nH      =>  Hydrogen number densities [cm-3]
      ! c_switch=>  Cooling switch (1 for cool/heat, 0 for no cool/heat) (OFF)
      ! dt      =>  Timestep size [s]
      ! dt_ok   <=  .f. if timestep constraints were broken, .t. otherwise
      ! dt_rec  <=  Recommended timesteps for next iteration
      ! code    <= Error code in cool step, if dt_ok=.f.
      !
      ! The original values, T2, xion etc, must stay unchanged, while dT2,
      ! dxion etc contain the new values (the difference at the end of the
      ! routine).
      !-----------------------------------------------------------------------
      use amr_commons
      use const
      use collisional_ionization_module
      use recombination_module
      use charge_exchange_module
      use dust_recombination_module
      use photoionization_UVB_module
      use cosmic_ray_ionization_module
      use molecules_module
      ! use auger_ionization_module
      use rtz_coolrates_module, only: all_cooling, TIndepHeat
#ifdef CALIMA
      use dust_commons, only: GD_solar,H2ondust,dust_ratd,dust_pe_heating,dust_solver_type,pah_fion_vec,&
                             &ndust_processes,npah_processes
      use dust_interface
#endif
      implicit none
      integer, intent(in):: icell
      !-----------------------------------------------------------------------
      real(dp):: dUU, fracMax
      real(dp):: mu, TK, ne, neInit
      !  real(dp):: xHI,dxHI, xH2=0d0,dXH2=0d0, xHeI,dxHeI
      real(dp):: Crate, Crate_prime, Crate_prime_a, Crate_prime_b, dCdT2, X_nHkb, rate, dRate, cr, de=0d0
      real(dp), dimension(1:50):: prime_cooling_rates            ! the rates of the T(1 +- 1e-5) calls (unsaved)
      character(len=20), dimension(1:50):: prime_cooling_rates_names
      type(TIndepHeat):: t_indep                                 ! all_cooling's T-independent terms at T, for the dC/dT calls
      real(dp):: ss_factor, f_dust
#ifdef RT
      integer::igroup,idim
      real(dp),dimension(ndim):: dmom
      real(dp),dimension(nGroups):: recRad, phAbs, phSc, dustAbs
      real(dp),dimension(nGroups):: dustSc, kAbs_loc, kSc_loc,dustRp
      real(dp):: TR, one_over_C_v, E_rad, dE_T
#ifdef CALIMA
      ! IR-group mean cross sections at the local radiation temperature [cm^2]
      real(dp),dimension(max(1,ndust))  :: sigR_IR_dust, sigP_IR_dust
      real(dp),dimension(max(1,2*npah)) :: sigR_IR_pah,  sigP_IR_pah
      real(dp):: E_IR_loc, T_rad_loc
#endif
      !  real(dp):: G0, eff_peh
      real(dp):: fluxMag, mom_fact
#endif
      real(dp):: rho
      !-----------------------------------------------------------------------
      ! Variables specific to RTZ
      real(dp):: xe, x_eq, x_old
      ! the coupled H/He solve (rtz_hhe_implicit)
      real(dp):: x_hhe(2,3), x_hhe_start(2,3), x_hhe_prev(2,3), x_row(3)
      real(dp):: ne_hhe, ne_metals, ne_prev, conv_hhe, x_H_atomic, h_sub, G_dustrec, nHI_hhe, nHII_hhe
      real(dp):: Ifix_hhe(2,3), Rgrain_hhe(2,3), Ik(3), Rk(3), Lk(3), Sk(3)
      real(dp):: ct_ion_hhe(1:n_elements,1:n_elements), ct_rec_hhe(1:n_elements,1:n_elements)
      real(dp):: TK_hhe, ph_prev, ph_cur
      integer:: el_h, st_h, oel_h, ost_h, it_hhe, ns_h, isub_hhe, i_act
      logical:: hhe_converged, he_on, has_ct_hhe, pah_fion_changed
      ! Coupled L-stable ROS2 core (T2, Np[1:nGroups], HI, HII, 2H2, HeI, HeII, HeIII)
#ifdef RT
      integer, parameter :: n_core_max = 7 + nGroups
      integer, parameter :: iH_core = 2 + nGroups
      real(dp) :: phAbs_met(nGroups), phAbs_st(nGroups, 2), s_IR_rate
#else
      integer, parameter :: n_core_max = 7
      integer, parameter :: iH_core = 2
#endif
      real(dp) :: y0_c(n_core_max), y1_c(n_core_max), ynew_c(n_core_max), ycur_c(n_core_max)
      real(dp) :: f0_c(n_core_max), f1_c(n_core_max), fcur_c(n_core_max)
      real(dp) :: k1_c(n_core_max), k2_c(n_core_max), err_c(n_core_max), atol_c(n_core_max)
      real(dp) :: J_c(n_core_max, n_core_max), M_c(n_core_max, n_core_max)
      integer  :: ipiv_c(n_core_max), ist_c, ic_j, ig_c
      logical  :: lu_ok_c
      real(dp) :: h_c, gam_c, xHI_c, xHII_c, x2H2_c, xHeI_c, xHeII_c, xHeIII_c
      real(dp) :: nH_c, nHe_c, ion_H_c, rec_H_c, ion_He1_c, rec_He2_c, ion_He2_c, rec_He3_c
      real(dp) :: cion_H, rec_H, cion_He1, rec_He2, cion_He2, rec_He3, rg_H, rg_He2, rg_He3
      real(dp) :: ik_ct_c, rk_ct_c, cti_He1, ctr_He2, cti_He2, ctr_He3
      real(dp) :: ph_H_c, ph_He1_c, ph_He2_c, ph_H2_c, s_H_c, s_He_c, dmu_den, dmu_dx_c(6)
      real(dp) :: alpha_mid_c, exp_f_c, ph_heat_g, h2_form_r, h2_dest_r, ntot_p_c
      real(dp) :: h2_rate_s0, dH2form_dT2, ncrit_h2_c
      real(dp) :: I_met(27), R_met(27), x0_met(27), xnew_met(27), err_met(27), atol_met(27), err_m_norm, min_met_raw
      real(dp) :: TK_s1_c, ne_s1_c, dc_tol_loc, dc_T_tol, G0_eff_c
      logical  :: skip_co_carbon, dc_hit, s2_precomp_ok
      logical:: ne_sync                       ! the next ion update sums ne over all ions again
      real(dp):: inv_nH_ion                   ! 1/n_H in the element loop
      real(dp):: dust_effective_number_density, dust_to_gas_mass_ratio_over_mw
      real(dp):: HI_number_density, HII_number_density
      real(dp):: paired_ion_number_density
      real(dp):: total_cosmic_ray_ionization_rate, H2_cosmic_ray_ionization_rate
      real(dp):: phi_s, cosmic_ray_scale_factor, primary_cosmic_ray_ionization_rate
      real(dp):: UV_background_G0
      integer:: atomic_number, n_ions, i_other_Element, i_other_Ion, i_current_Element
      integer:: i_current_Ion
      real(dp):: Zsolar, advected_G0
      ! Zsolar below is log10(Z/Zsun).  Z_over_Zsun is the LINEAR ratio, needed
      ! wherever a metallicity multiplies an opacity.  dust_to_metal_over_mw is
      ! the dust-to-METAL ratio relative to the MW, which is what the depletion
      ! formula needs; dust_to_gas_mass_ratio_over_mw is dust-to-GAS, and the two
      ! differ by Z/Zsun (see the comment at the depletion loop below).
      real(dp):: Z_over_Zsun, dust_to_metal_over_mw
      real(dp):: alpha_H2_loc, beta_H2_loc, cr_H2, de_H2, xH2_loc, xH2_loc_eq, f_shd, f_shd_CO, sh2_loc
      real(dp):: tau_dust_FUV, tau_dust_LW, tau_dust_CO, sco_loc
      real(dp) :: trans_dust
      logical :: band_later   ! the CALIMA block sets trans_dust and f_shd_CO's dust factor (P3)
      real(dp) :: bg_dust, bg_CO   ! mode 3: the background's shielding for the grains and metals, and for CO
#ifdef CALIMA
      integer :: n_lw, n_fuv
      logical :: in_fuv
      real(dp) :: trans_fuv, trans_lw, trans_co, trans_g
      real(dp) :: sum_lw, wsum_lw, mean_lw, sum_fuv, wsum_fuv, mean_fuv
#endif
      real(dp):: nElement_dep(n_elements)
#ifdef CO
      real(dp):: cr_CO, de_CO, f_CO_Cp, delta_CO, n_H2, n_OI, nCO_new, tot_O
      ! the C0/C+/CO block of the carbon ion update (co_implicit)
      real(dp):: L0_C, krec_C, kout_C, S_C, nC_gas, nC_new, N0_new, N1_new, NCO_old, dtb
      real(dp):: a_co, b_co, c_co, d_co
      logical :: co_implicit
      integer :: jIon
#endif
      logical :: carbon_block
      real(dp),dimension(1:27,10):: saved_rates
      real(dp),dimension(1:27,1:10,1:NGROUPS)::auger_yields
      real(dp)::loc_auger_prob
      integer::i_a
      real(dp) :: t_now
      real(dp) :: dvdr_strain_loc, T_rad_bg_loc, W_rad_bg_loc, L_max_loc, T_rad_tmp, T_d_mean, rho_d_tot, mu_dust_fac
      logical :: update_COspecies=.false.
      !-----------------------------------------------------------------------
      !-----------------------------------------------------------------------
      ! Variables specific to CALIMA
#ifdef CALIMA
      integer::ii
      real(dp)::rho_dust_tot,rho_total_check
      real(dp),dimension(1:nGroups)::pahAbs,pahSc,pahRp
      real(dp),dimension(1:max(npah,1))::pah_fion_pre
      logical::dust_step_ok
      real(dp)::t_sub_start, t_sub_end
#endif
      !-----------------------------------------------------------------------
      real(dp)::alpha
      real(dp),dimension(nGroups)::recrad_f, recrad_g, recrad_fe, recrad_ge, recE
      real(dp)::rec_charge, aN_g, aE_g
      real(dp)::ots_PH, ots_heat, ots_dHe, ots_Hrate   ! rt_otsa: the He photons that ionize H, on the spot
      real(dp)::ots_dH, kd136, capH                    ! rt_otsa: H's own ground-state photons the dust takes; the H cap
      real(dp)::x_low                                   ! the less ionized state in the ion update's creation terms
      real(dp)::crl
      real(dp)::kd584
      integer::g584

      ! RTZ variable initialization
#ifdef DEBUG
      if (rtz_equilibrium_test.gt.0) then
         call cpu_time(t_last)
      end if
#endif
      ! Fast retry path: when the previous substep for this exact cell was rejected, the start-of-substep
      ! cell state is unchanged, so Stage 0 (density, ne, mu, TK, shielding, CR, G0, IR opacity, dust_rad_rates)
      ! and ddt-independent Stage 1 (recRad, phAbs, phSc, rec_charge when .not. rt_OTSA) are bit-identical.
      if (s0_cache_cell == icell .and. rtz_equilibrium_test <= 0) then
         dt_ok = .false.
         dT2 = s0_dT2 ; dXion(:,1:nslot) = xion(:,1:nslot,icell)
         dnElement(:) = nElement(:,icell)
#ifdef CO
         dCO = nCO(icell)
#endif
#ifdef RT
         dNp(:) = Np(:,icell) ; dFp(:,:) = Fp(:,:,icell)
         dp_gas(:) = p_gas(:,icell)
#endif
         primary_cosmic_ray_ionization_rate = rtz_primary_cosmic_ray_ionization_rate
         UV_background_G0 = rtz_UV_background_G0
         rho = s0_rho ; Zsolar = s0_Zsolar ; Z_over_Zsun = s0_Z_over_Zsun
         dust_to_gas_mass_ratio_over_mw = s0_dtg_mw ; dust_to_metal_over_mw = s0_dtm_mw
         nElement_dep(:) = s0_nElement_dep(:)
         ne = s0_ne ; neInit = s0_ne ; mu = s0_mu ; mu_dust_fac = s0_mu_dust_fac ; TK = s0_TK
         tau_dust_FUV = s0_tau_FUV ; tau_dust_LW = s0_tau_LW ; tau_dust_CO = s0_tau_CO
         band_later = s0_band_later ; trans_dust = s0_trans_dust
         sh2_loc = s0_sh2_loc ; f_shd = s0_f_shd ; sco_loc = s0_sco_loc ; f_shd_CO = s0_f_shd_CO
         bg_dust = s0_bg_dust ; bg_CO = s0_bg_CO ; fracMax = 0d0 ; ss_factor = s0_ss_factor
         xe = s0_xe ; phi_s = s0_phi_s
         total_cosmic_ray_ionization_rate = s0_tot_cr
         H2_cosmic_ray_ionization_rate = s0_H2_cr
         cosmic_ray_scale_factor = s0_cr_scale
         advected_G0 = s0_adv_G0
#ifdef CALIMA
         rho_dust_tot = s0_rho_dust_tot
         if (npah > 0) dust_helper%Pabs_pah = 0d0
         dust_helper%icell = icell
         dust_helper%G0_background = UV_background_G0
         dust_helper%local_sigma = sigma(icell)
         dust_helper%smallNp = smallNp
         dust_helper%local_mu = mu
         if (ndust > 0) then
            drho_dust(:) = rho_dust(icell,1:ndust)
            dust_helper%rho_dust = rho_dust(icell,1:ndust)
         end if
         if (npah > 0) then
            drho_pah(:) = rho_pah(icell,1:npah)
            dust_helper%rho_pah = rho_pah(icell,1:npah)
            if (allocated(s0_fcharge_pah)) dust_helper%fcharge_pah = s0_fcharge_pah
         end if
#ifdef RT
         dustAbs = s0_dustAbs ; dustSc = s0_dustSc ; dustRp = s0_dustRp
         pahAbs = s0_pahAbs ; pahSc = s0_pahSc ; pahRp = s0_pahRp
         if (ndust > 0) dust_helper%dustAbs = s0_dustAbs
         if (npah > 0) then
            dust_helper%pahAbs = s0_pahAbs
            dust_helper%pahAbs_bin(1:npah, 1:nGroups) = s0_pahAbs_bin(1:npah, 1:nGroups)
         end if
#endif
#elif defined(RT)
         kAbs_loc = s0_kAbs_loc ; kSc_loc = s0_kSc_loc
         dustAbs = s0_dustAbs ; dustSc = s0_dustSc ; dustRp = s0_dustRp
#endif
      else
      pah_fion_changed = .false.
      rho = get_rho_rtz(nElement(:,icell))
#ifndef CALIMA
      ! Include dust if we are tracking oxygen
      if (elements(8)%atomic_number .lt. 1) then
         dust_to_gas_mass_ratio_over_mw = 0.d0
         dust_to_metal_over_mw = 0.d0
         Zsolar = 1.d-40
         Z_over_Zsun = 0.d0
         nElement_dep(1:n_elements) = nElement(1:n_elements,icell)
      else
         Zsolar = 12.d0 + log10((nElement(8, icell)+nCO(icell)+1.d-20)/(nElement(1, icell)+1.d-20))
         dust_to_gas_mass_ratio_over_mw = dust_to_gas_scale_RR14(Zsolar)
         Zsolar = Zsolar - 8.69d0
         Z_over_Zsun = 10.d0**Zsolar
         ! dust_to_gas_scale_RR14 returns (D/G)/(D/G)_MW, which is what the dust
         ! OPACITY needs.  The depletion formula below, 1 - (1-f_MW)*x, returns MW
         ! depletion at x=1 and none at x=0, so its argument is the fraction of the
         ! MW's per-metal lock-up that is realised -- the dust-to-METAL ratio.  The
         ! two differ by Z/Zsun, so passing the dust-to-gas value under-depletes by
         ! that factor: harmless at solar, a factor 10 at 0.1 Zsun.  Above the RR14
         ! knee alpha_H = 1, so D/G is proportional to Z and this correctly returns 1.
         dust_to_metal_over_mw = max(min(dust_to_gas_mass_ratio_over_mw &
                                         / max(Z_over_Zsun, 1.d-30), 1.d0), 0.d0)
         ! Diagnostic switch: run the metals with no dust at all.  Zeroing both
         ! ratios removes the grain opacity (dustAbs/dustSc/dustRp below) and,
         ! consistently, the depletion of metals onto those grains -- in this
         ! model they are the same quantity, so they must be turned off together.
         if (.not. rtz_include_dust) then
            dust_to_gas_mass_ratio_over_mw = 0.d0
            dust_to_metal_over_mw = 0.d0
         end if
         do iElement=1,n_elements
! we don't need to distinguish C and O from other elements...?
!            if (iElement .eq. 6 .or. iElement .eq. 8) then
!               nElement_dep(iElement) = (nElement(iElement,icell) + nCO(icell)) * (1.d0 - ((1.d0 - elements(iElement)%depletion) * dust_to_gas_mass_ratio_over_mw)) - nCO(icell)
!            else
               nElement_dep(iElement) = nElement(iElement,icell) * (1.d0 - ((1.d0 - elements(iElement)%depletion) * dust_to_metal_over_mw))
!            end if
         end do
      end if
#else
      ! In the case of using CALIMA, we need to add to the
      ! total density the contribution from dust and PAHs
      ! 1. Get the dust helper ready for this cool step. No full reset: each field is written
      !    before it is read within the step, except Pabs_pah, which the PAH model adds to
      if (npah > 0) dust_helper%Pabs_pah = 0d0
      dust_helper%icell = icell          ! WDB06rt: warm state of this cell

      mu_dust_fac = 1.d0
      ! 2. Compute the total density and metallicity
      rho_dust_tot = 0.d0
      rho_dust_tot = sum(rho_dust(icell,1:ndust))
      rho_dust_tot = rho_dust_tot + sum(rho_pah(icell,1:npah))
      rho = rho + rho_dust_tot
      mu_dust_fac = rho / max(rho - rho_dust_tot, 1.d-40)
      dust_to_gas_mass_ratio_over_mw = rho_dust_tot / rho * GD_solar
      Zsolar = 12.d0 + log10((nElement(8, icell)+nCO(icell)+1.d-20)/(nElement(1, icell)+1.d-20))
      Zsolar = Zsolar - 8.69d0
      Z_over_Zsun = 10.d0**Zsolar
      ! CALIMA carries the dust explicitly, so no depletion factor is applied here
      dust_to_metal_over_mw = 0.d0
      do iElement=1,n_elements
         nElement_dep(iElement) = nElement(iElement,icell)
      end do
#endif

      ! Mode 3: save Z/Z_MW for shielding diagnostic output
#ifndef CALIMA
      mu_dust_fac = 1.d0
#endif
      if (rtz_equilibrium_test .eq. 3) eqm_dust_to_gas_mw = dust_to_gas_mass_ratio_over_mw

      primary_cosmic_ray_ionization_rate = rtz_primary_cosmic_ray_ionization_rate

      UV_background_G0 = rtz_UV_background_G0
      advected_G0 = 0.0_dp

      ! END RTZ variable initialization

      dt_ok=.false.
      ! U contains the original values, dU the updated ones
      dT2 = T2(icell) ; dXion(:,1:nslot) = xion(:,1:nslot,icell)
      dnElement(:) = nElement(:,icell)
#ifdef CO
      dCO = nCO(icell)
#endif
#ifdef CALIMA
      dust_helper%G0_background = UV_background_G0
      dust_helper%local_sigma = sigma(icell)
      dust_helper%smallNp = smallNp
      if (ndust > 0) then
         drho_dust(:) = rho_dust(icell,1:ndust)
         dust_helper%rho_dust = rho_dust(icell,1:ndust)
         dust_helper%csa_dust = sigca_dust
         dust_helper%css_dust = sigcs_dust
         dust_helper%csr_dust = sigcr_dust
         if (dust_ratd) dust_helper%csrat_dust = sigcrat_dust
         if (dust_pe_heating) dust_helper%l_a = att_len_dust
      end if
      if (npah > 0) then
         drho_pah(:) = rho_pah(icell,1:npah)
         dust_helper%rho_pah = rho_pah(icell,1:npah)
         dust_helper%csa_pah = sigca_pah
         dust_helper%css_pah = sigcs_pah
         dust_helper%csr_pah = sigcr_pah
      end if
#endif

#ifdef RT
      dNp(:) = Np(:,icell) ; dFp(:,:) = Fp(:,:,icell)
      dp_gas(:) = p_gas(:,icell)
#endif

      ne = getNe(dXion, nElement_dep(:))
      neInit = ne
#ifdef CO
      mu = getMu_RTZ(ne, nElement_dep, dXion, isH2_rtz, dCO) * mu_dust_fac
#else
      mu = getMu_RTZ(ne, nElement_dep, dXion, isH2_rtz) * mu_dust_fac
#endif
#ifdef CALIMA
      dust_helper%local_mu = mu
#endif
      TK = dT2 * mu                                        !      Temperature
      if(rt_isTconst) TK=rt_Tconst                         ! Force constant T

      ! Dust shielding inside the cell, of the advected field only (the UV background stays
      ! unattenuated), over dx_SS_H2 = min(Jeans length, cell size): the RT already removes the
      ! photons absorbed between cells. In three bands (dust_shield_tau): FUV (5.6-13.6 eV, the band of
      ! G0) for the grains' processes (grain recombination, PE heating, dust cooling, CALIMA's field),
      ! LW for the H2 and the CO photodissociation band, from the local dust and PAHs under CALIMA.
      ! The field is isotropic here (lw_transmission with f = 0); with RT groups in a band the
      ! transmission is recomputed below from the groups. Line shielding: H2, Gnedin et al. (2009);
      ! CO, Lee et al. (1996), in N(CO) and N(H2).
      f_shd = 1.d0 ; f_shd_CO = 1.d0
      call dust_shield_tau(nElement_dep(1), dx_SS_H2(icell), dust_to_gas_mass_ratio_over_mw, icell, &
                           tau_dust_FUV, tau_dust_LW, tau_dust_CO)
#ifdef CALIMA
      if (rtz_equilibrium_test .eq. 3) then
         eqm_tau_dust_LW_new = tau_dust_LW ; eqm_tau_dust_CO_new = tau_dust_CO
      end if
#endif
      ! the grains' FUV field: advected_G0 * trans_dust + UV_background_G0 (times bg_dust in mode 3). With CALIMA
      ! and RT the block before the cooling sets trans_dust and the dust factor of f_shd_CO from the groups
      ! (its condition: band_later), and nothing reads them before: not computed here then
      band_later = .false.
#if defined(CALIMA) && defined(RT)
      band_later = rt_advect .and. rtz_equilibrium_test .le. 0 .and. rt_c_cgs(ilevel) > 0d0
#endif
      trans_dust = 1d0
      if (.not. band_later) trans_dust = lw_transmission(tau_dust_FUV, 0d0)
      ! local H2 line self-shielding
      sh2_loc = 1d0
      if (isH2_rtz) &
         sh2_loc = comp_SH2(0.5d0*nElement_dep(1)*dXion(1,3), dx_SS_H2(icell))
      if (isH2_rtz) f_shd = sh2_loc * lw_transmission(tau_dust_LW, 0d0)
      sco_loc = 1d0
      if (isCO_rtz) then
         ! rtz_shielding_config 0,1: no CO shielding (f_shd_CO stays 1); 2: CO line shielding only;
         ! 3 [default]: line shielding and dust in the CO band
         if (rtz_shielding_config .ge. 2) then
            sco_loc = comp_SCO(nCO(icell), 0.5d0*nElement_dep(1)*dXion(1,3), dx_SS_H2(icell))
            f_shd_CO = sco_loc
            if (rtz_shielding_config .ge. 3 .and. .not. band_later) f_shd_CO = sco_loc * lw_transmission(tau_dust_CO, 0d0)
         end if
      end if
      ! Mode 3: the background is the field of the test and is shielded as the rest is: through the dust
      ! for the grains and the metals' photoionization, through f_shd_CO for CO (the H2 through f_shd)
      bg_dust = 1d0 ; bg_CO = 1d0
      if (rtz_equilibrium_test .eq. 3) then
         bg_dust = trans_dust ; bg_CO = f_shd_CO
#ifdef CALIMA
         dust_helper%G0_background = UV_background_G0 * bg_dust
#endif
      end if
      fracMax = 0d0 ! Max fractional update, to check if dt can be increased
      ss_factor = 1d0                  ! UV background self_shielding factor
      if (rtz_equilibrium_test.lt.0) then 
         if(self_shielding) ss_factor = exp(-nH(icell)/1d-2)
      end if

      ! RTZ -- initialize cosmic ray variables
      ! Measure phi_s for secondary CR ionization
      xe = ne / nElement_dep(1)
      phi_s = secondary_cr_rates(xe)
      ! Now calculate the total CR ionization rate
      total_cosmic_ray_ionization_rate = primary_cosmic_ray_ionization_rate * (1.d0 + phi_s)
      H2_cosmic_ray_ionization_rate = 2.d0 * primary_cosmic_ray_ionization_rate * (1.d0 + phi_s)
      cosmic_ray_scale_factor = (H2_cosmic_ray_ionization_rate / 1.d-16) * merge(min(max(dXion(1,3), 0.d0), 1.d0), 0.d0, isH2_rtz)
      ! END RTZ

#ifdef RT
      ! Update total G0 --> TODO(code) this isn't quite right we sould be checking bounds
      if (rt_advect) then
         do igroup=1,nGroups
            if (group_egy(igroup).gt.5.6d0 .and. group_egy(igroup).lt.13.6d0) then 
               advected_G0 = advected_G0 + (dNp(igroup) * rt_c_cgs(ilevel) * group_egy(igroup) * eV2erg / (1.6d-3))
            end if
         end do  
      end if
#endif


#ifdef RT
#ifdef CALIMA
      ! In the case of using CALIMA, dust optical properties are
      ! computed based on the local dust and PAH properties
      if (rt_advect) then
         dust_helper%local_c = rt_c_cgs(ilevel)
         dust_helper%group_eV(:) = group_egy(:)
         ! For the IR group the band-weighted group_cs*_dust/pah values are
         ! the wrong spectral weight (they are averaged over the group band
         ! with a hot blackbody or the stellar SED). Replace that one column
         ! with the T_rad-dependent mean opacities: Rosseland for the flux /
         ! momentum channel and Planck for absorption and emission, following
         ! the kappa_R / kappa_F vs kappa_P split of Rosdahl & Teyssier 2015
         ! (eqs. 12, 21). Done here, inside cool_step, so the opacity tracks
         ! dNp(iIR) on every substep -- the same place RAMSES-RT recomputes
         ! kAbs_loc(iIR) in its non-CALIMA branch. At this point dNp(iIR) is
         ! the total IR, since cooling_fine de-partitioned the trapped photons
         ! back in before the solve.
         if (rt_isIR) then
            E_IR_loc = group_egy_erg(iIR) * dNp(iIR)
            call get_IR_mean_cross_sections(E_IR_loc, rt_c_fraction(ilevel), &
                                            sigR_IR_dust, sigP_IR_dust,      &
                                            sigR_IR_pah,  sigP_IR_pah, T_rad_loc)
            if (ndust > 0) then
               dust_helper%csr_dust(:,iIR) = sigR_IR_dust(1:ndust) * rt_c_cgs(ilevel)
               dust_helper%csa_dust(:,iIR) = sigP_IR_dust(1:ndust) * rt_c_cgs(ilevel)
            end if
            if (npah > 0) then
               dust_helper%csr_pah(:,iIR) = sigR_IR_pah(1:2*npah) * rt_c_cgs(ilevel)
               dust_helper%csa_pah(:,iIR) = sigP_IR_pah(1:2*npah) * rt_c_cgs(ilevel)
            end if
         end if
#ifdef DEBUG
         if (rtz_equilibrium_test.gt.0) then
            call cpu_time(t_sub_start)
         end if
#endif
         call compute_dust_rad_rates(dust_helper,advected_G0+UV_background_G0,Tk,ne,&
                                    &dustAbs,dustSc,dustRp,&
                                    &pahAbs,pahSc,pahRp)
         if (npah > 0) then
            pah_fion_pre(1:npah) = max(pah_fion_vec(icell, 1:npah), 0d0)
            call store_pah_ion_fraction(dust_helper, icell)
            pah_fion_changed = any(max(pah_fion_vec(icell, 1:npah), 0d0) /= pah_fion_pre(1:npah))
         end if
#ifdef DEBUG
         if (rtz_equilibrium_test.gt.0) then
            call cpu_time(t_sub_end)
            t_dust_rad_rates = t_dust_rad_rates + (t_sub_end - t_sub_start)
         end if
#endif
      end if
#else
      ! Set dust opacities--------------------------------------------------
      kAbs_loc = kappaAbs
      kSc_loc = kappaSc
      if(is_kIR_T) then                            ! k_IR depends on T_rad
            ! For the radiation temperature,  weigh the energy in each group
               ! by its opacity over IR opacity (derived from IR temperature)
         E_rad = group_egy_erg(iIR) * dNp(iIR)
         TR = max(0d0,(E_rad*rt_c_fraction(ilevel)/a_r)**0.25)      ! IR temperature
         kAbs_loc(iIR) = kappaAbs(iIR) * (TR/10d0)**2
         do iGroup=1,nGroups
            if(iGroup .ne. iIR)                                            &
                  E_rad = E_rad + kAbs_loc(iGroup) / kAbs_loc(iIR)          &
                  * group_egy_erg(iGroup) * dNp(iGroup)
         end do
         TR = max(0d0,(E_rad*rt_c_fraction(ilevel)/a_r)**0.25)  ! Rad. temperature
         if(rt_T_rad) then      ! Use radiation temperature for everything
            dT2 = TR/mu ;   TK = TR
         endif
                  ! Set the IR opacities according to the rad. temperature:
         kAbs_loc(iIR) = kappaAbs(iIR) * (TR/10d0)**2 * exp(-TR/1d3)
         kSc_loc(iIR)  = kappaSc(iIR)  * (TR/10d0)**2 * exp(-TR/1d3)
      endif ! if(is_kIR_T)
                           ! Set dust absorption and scattering rates [s-1]:

      if (TK.lt.1.d6) then 
         dustAbs(:) = signc_dust(:,1)*nElement(1,icell)*dust_to_gas_mass_ratio_over_mw ! [cm2/H * H/cm^3 * cm/s]
         dustSc(:)  = signc_dust(:,2)*nElement(1,icell)*dust_to_gas_mass_ratio_over_mw ! [cm2/H * H/cm^3 * cm/s]
         dustRp(:)  = signc_dust(:,3)*nElement(1,icell)*dust_to_gas_mass_ratio_over_mw ! [cm2/H * H/cm^3 * cm/s]
      else
         dustAbs(:) = 0.d0
         dustSc(:)  = 0.d0
         dustRp(:)  = 0.d0
      endif

#endif
      ! Populate Stage 0 retry cache for this cell (skip if store_pah_ion_fraction changed
      ! pah_fion_vec, since a retry would otherwise see a different tau_dust_LW in dust_shield_tau)
      if (rtz_equilibrium_test <= 0 .and. .not. pah_fion_changed) then
         s0_rho = rho ; s0_Zsolar = Zsolar ; s0_Z_over_Zsun = Z_over_Zsun
         s0_dtg_mw = dust_to_gas_mass_ratio_over_mw ; s0_dtm_mw = dust_to_metal_over_mw
         s0_nElement_dep(:) = nElement_dep(:)
         s0_ne = ne ; s0_mu = mu ; s0_mu_dust_fac = mu_dust_fac ; s0_TK = TK ; s0_dT2 = dT2
         s0_tau_FUV = tau_dust_FUV ; s0_tau_LW = tau_dust_LW ; s0_tau_CO = tau_dust_CO
         s0_band_later = band_later ; s0_trans_dust = trans_dust
         s0_sh2_loc = sh2_loc ; s0_f_shd = f_shd ; s0_sco_loc = sco_loc ; s0_f_shd_CO = f_shd_CO
         s0_bg_dust = bg_dust ; s0_bg_CO = bg_CO ; s0_ss_factor = ss_factor
         s0_xe = xe ; s0_phi_s = phi_s
         s0_tot_cr = total_cosmic_ray_ionization_rate
         s0_H2_cr = H2_cosmic_ray_ionization_rate
         s0_cr_scale = cosmic_ray_scale_factor
         s0_adv_G0 = advected_G0
#ifdef CALIMA
         s0_rho_dust_tot = rho_dust_tot
         if (npah > 0 .and. allocated(dust_helper%fcharge_pah)) then
            if (.not. allocated(s0_fcharge_pah)) then
               allocate(s0_fcharge_pah(size(dust_helper%fcharge_pah,1), size(dust_helper%fcharge_pah,2)))
            end if
            s0_fcharge_pah = dust_helper%fcharge_pah
         end if
#ifdef RT
         s0_dustAbs = dustAbs ; s0_dustSc = dustSc ; s0_dustRp = dustRp
         s0_pahAbs = pahAbs ; s0_pahSc = pahSc ; s0_pahRp = pahRp
        if (npah > 0) s0_pahAbs_bin(1:npah, 1:nGroups) = dust_helper%pahAbs_bin(1:npah, 1:nGroups)
#endif
#elif defined(RT)
         s0_kAbs_loc = kAbs_loc ; s0_kSc_loc = kSc_loc
         s0_dustAbs = dustAbs ; s0_dustSc = dustSc ; s0_dustRp = dustRp
#endif
#ifdef RT
         s0_has_s1 = .false.
#endif
         s0_cache_cell = icell
         s0_precool_cached = .false.
      end if
      end if  ! end Stage 0 cache check

      ! 1D RMS symmetric strain velocity gradient [s^-1] and domain-size cap L_max [cm]
      ! for optically thick line cooling. (T_rad_bg_loc and W_rad_bg_loc are computed below,
      ! strictly AFTER compute_dust_precool has updated dust_helper%T_dust for this cell.)
      dvdr_strain_loc = 0.d0
      T_rad_bg_loc = 0.d0
      W_rad_bg_loc = 0.d0
      L_max_loc = boxlen * scale_l
#ifdef CALIMA
      if (present(sigma_strain)) then
         dvdr_strain_loc = sigma_strain(icell) / (sqrt(3.d0) * max(dx_loc * scale_l, 1.d-30))
      else
         dvdr_strain_loc = sigma(icell) / (sqrt(3.d0) * max(dx_loc * scale_l, 1.d-30))
      end if
#endif

      if (use_ros2_core) then
         ! =====================================================================
         ! STAGE 2 COUPLED STIFF CORE: 2-stage L-stable ROS2 on
         !   y = [T2, Np(1:nGroups) (+CALIMA IR), x_HI, x_HII, x_2H2, x_HeI, x_HeII, x_HeIII]
         ! =====================================================================
         h_c   = ddt(icell)
         gam_c = rtz_ros2_gamma
         nH_c  = nElement_dep(1)
         he_on = (elements(2)%atomic_number > 0 .and. nElement_dep(2) > 0.d0)
         nHe_c = merge(nElement_dep(2), 0.d0, he_on)
         X_nHkb = 1.d0 / (1.5d0 * (rho / mH) * kB)
         dust_effective_number_density = nH_c * dust_to_gas_mass_ratio_over_mw
#ifdef RT
         phSc = 0.d0
#ifndef CALIMA
         if (rt_isIR) then
            phSc(iIR) = dustSc(iIR)
            dustSc(iIR) = 0.d0
         end if
#endif
#endif

#ifdef CALIMA
         ! Unified anisotropic shielding + compute_dust_precool ONCE per macro-step
         ! (Stage 4: strictly per-cell drift cache across substeps + exact per-bin rho_dust rescaling)
         dc_tol_loc = rtz_dust_cache_tol
         if (.not. (s0_precool_cached .and. s0_precool_cell == icell)) then
            dc_hit = .false.
            if (dc_cell == icell .and. dc_tol_loc > 0.d0) then
               dc_T_tol = merge(0.5d0 * dc_tol_loc, dc_tol_loc, isH2_rtz .and. H2ondust .and. TK < 50.d0)
               G0_eff_c = advected_G0 * dc_trans_dust + UV_background_G0 * bg_dust
               dc_hit = (abs(TK - dc_TK) <= dc_T_tol * max(TK, dc_TK)) &
                  .and. (abs(ne - dc_ne) <= dc_tol_loc * max(ne, dc_ne)) &
                  .and. (abs(G0_eff_c - dc_G0) <= dc_tol_loc * max(G0_eff_c, dc_G0, 1.d-30)) &
                  .and. (abs(dXion(1,1) - dc_xHI) <= dc_tol_loc * max(dXion(1,1), dc_xHI, 1.d-6))
               if (dc_hit .and. ndust > 0 .and. TK <= 1.d4) then
                  if (any(abs(rho_dust(icell,1:ndust) - dc_rdust(1:ndust)) &
                      > 2.d0 * dc_tol_loc * (max(rho_dust(icell,1:ndust), dc_rdust(1:ndust)) + 1.d-40))) dc_hit = .false.
               end if
               if (dc_hit .and. npah > 0 .and. TK <= 1.d4) then
                  if (any(abs(rho_pah(icell,1:npah) - dc_rpah(1:npah)) &
                      > 2.d0 * dc_tol_loc * (max(rho_pah(icell,1:npah), dc_rpah(1:npah)) + 1.d-40))) dc_hit = .false.
               end if
#ifdef RT
               if (dc_hit .and. rt_advect) then
                  if (any(abs(dNp(1:nGroups) - dc_Np(1:nGroups)) &
                      > dc_tol_loc * (max(dNp(1:nGroups), dc_Np(1:nGroups)) + 1.d-30))) dc_hit = .false.
               end if
#endif
            end if
            if (dc_hit) then
               trans_dust = dc_trans_dust ; f_shd = dc_f_shd ; f_shd_CO = dc_f_shd_CO
               s0_trans_dust = trans_dust ; s0_f_shd = f_shd ; s0_f_shd_CO = f_shd_CO
               if (ndust > 0) then
                  do ii = 1, ndust
                     if (dc_rdust(ii) > 1.d-40) then
                        dust_helper%Pcoll_dust(ii) = s0_Pcoll_dust(ii) * (rho_dust(icell,ii) / dc_rdust(ii))
                        dust_helper%Prad_dust(ii)  = s0_Prad_dust(ii)  * (rho_dust(icell,ii) / dc_rdust(ii))
                        dust_helper%Pinj_dust(ii)  = s0_Pinj_dust(ii)  * (rho_dust(icell,ii) / dc_rdust(ii))
                        dust_helper%Prec_dust(ii)  = s0_Prec_dust(ii)  * (rho_dust(icell,ii) / dc_rdust(ii))
                     else
                        dust_helper%Pcoll_dust(ii) = 0.d0 ; dust_helper%Prad_dust(ii) = 0.d0
                        dust_helper%Pinj_dust(ii)  = 0.d0 ; dust_helper%Prec_dust(ii) = 0.d0
                     end if
                  end do
                  dust_helper%T_dust(1:ndust)     = s0_T_dust(1:ndust)
                  dust_helper%Z_dust(1:ndust)     = s0_Z_dust(1:ndust)
                  dust_helper%Z_sigma(1:ndust)    = s0_Z_sigma(1:ndust)
                  dust_helper%H2_formation_rate   = s0_H2_form_rate
                  dust_helper%rec_ion_rate(1:n_elements) = s0_rec_ion_rate(1:n_elements)
               end if
               if (npah > 0) then
                  do ii = 1, npah
                     if (dc_rpah(ii) > 1.d-40) then
                        dust_helper%Pinj_pah(ii) = s0_Pinj_pah(ii) * (rho_pah(icell,ii) / dc_rpah(ii))
                        dust_helper%Prad_pah(ii) = s0_Prad_pah(ii) * (rho_pah(icell,ii) / dc_rpah(ii))
                        dust_helper%Prec_pah(ii) = s0_Prec_pah(ii) * (rho_pah(icell,ii) / dc_rpah(ii))
                     else
                        dust_helper%Pinj_pah(ii) = 0.d0 ; dust_helper%Prad_pah(ii) = 0.d0 ; dust_helper%Prec_pah(ii) = 0.d0
                     end if
                  end do
                  if (allocated(s0_fcharge_pah)) dust_helper%fcharge_pah = s0_fcharge_pah
               end if
               s0_precool_cached = .true.
               s0_precool_cell = icell
            else
            xH2_loc = dXion(1,3) / 2.d0
#ifdef RT
            if (.not. all(dNp .le. dust_helper%smallNp)) then
               call compute_local_anisotropy_factor(dust_helper, dFp, dNp)
            else
               dust_helper%local_rad_ani(:) = 0.d0
               dust_helper%local_solid_angle(:) = 0.d0
            end if
            if (rt_advect .and. rtz_equilibrium_test <= 0 .and. dust_helper%local_c > 0.d0) then
               n_lw = 0 ; n_fuv = 0 ; sum_lw = 0.d0 ; wsum_lw = 0.d0 ; mean_lw = 0.d0
               sum_fuv = 0.d0 ; wsum_fuv = 0.d0 ; mean_fuv = 0.d0
               do igroup = 1, nGroups
                  in_fuv = group_egy(igroup) > 5.6d0 .and. group_egy(igroup) < 13.6d0
                  if (isLW(igroup) /= 1 .and. .not. in_fuv) cycle
                  trans_g = lw_transmission(dustRp(igroup) / dust_helper%local_c * dx_SS_H2(icell), &
                                            dust_helper%local_rad_ani(igroup))
                  if (isLW(igroup) == 1) then
                     n_lw = n_lw + 1 ; mean_lw = mean_lw + trans_g
                     wsum_lw = wsum_lw + dNp(igroup) ; sum_lw = sum_lw + dNp(igroup) * trans_g
                  end if
                  if (in_fuv) then
                     n_fuv = n_fuv + 1 ; mean_fuv = mean_fuv + trans_g
                     wsum_fuv = wsum_fuv + dNp(igroup) * group_egy(igroup)
                     sum_fuv = sum_fuv + dNp(igroup) * group_egy(igroup) * trans_g
                  end if
               end do
               if (n_lw == 0 .or. n_fuv == 0) then
                  call dust_shield_tau(nH_c, dx_SS_H2(icell), dust_to_gas_mass_ratio_over_mw, 0, &
                                       tau_dust_FUV, tau_dust_LW, tau_dust_CO)
                  trans_fuv = lw_transmission(tau_dust_FUV, 0.d0)
                  trans_lw  = lw_transmission(tau_dust_LW, 0.d0)
                  trans_co  = lw_transmission(tau_dust_CO, 0.d0)
               end if
               if (n_lw > 0) then
                  trans_lw = mean_lw / n_lw
                  if (wsum_lw > 0.d0) trans_lw = sum_lw / wsum_lw
                  trans_co = trans_lw
               end if
               if (n_fuv > 0) then
                  trans_fuv = mean_fuv / n_fuv
                  if (wsum_fuv > 0.d0) trans_fuv = sum_fuv / wsum_fuv
               end if
               trans_dust = trans_fuv
               if (isH2_rtz) f_shd = sh2_loc * trans_lw
               if (isCO_rtz .and. rtz_shielding_config >= 3) f_shd_CO = sco_loc * trans_co
            end if
            call compute_dust_precool(dust_helper, advected_G0*trans_dust+UV_background_G0*bg_dust, TK, ne, nElement_dep, &
                                      dXion, xH2_loc * nH_c, nCO(icell), dNp)
#else
            call compute_dust_precool(dust_helper, advected_G0*trans_dust+UV_background_G0*bg_dust, TK, ne, nElement_dep, &
                                      dXion, xH2_loc * nH_c, nCO(icell))
#endif
            s0_precool_cached = .true.
            s0_precool_cell = icell
            s0_trans_dust = trans_dust ; s0_f_shd = f_shd ; s0_f_shd_CO = f_shd_CO
            dc_cell = icell ; dc_TK = TK ; dc_ne = ne ; dc_xHI = dXion(1,1)
            dc_G0 = advected_G0*trans_dust + UV_background_G0*bg_dust
            dc_trans_dust = trans_dust ; dc_f_shd = f_shd ; dc_f_shd_CO = f_shd_CO
            if (ndust > 0) dc_rdust(1:ndust) = rho_dust(icell,1:ndust)
            if (npah  > 0) dc_rpah(1:npah)   = rho_pah(icell,1:npah)
#ifdef RT
            dc_Np(1:nGroups) = dNp(1:nGroups)
#endif
            if (ndust > 0) then
               s0_T_dust(1:ndust)     = dust_helper%T_dust(1:ndust)
               s0_Pcoll_dust(1:ndust) = dust_helper%Pcoll_dust(1:ndust)
               s0_Prad_dust(1:ndust)  = dust_helper%Prad_dust(1:ndust)
               s0_Pinj_dust(1:ndust)  = dust_helper%Pinj_dust(1:ndust)
               s0_Prec_dust(1:ndust)  = dust_helper%Prec_dust(1:ndust)
               s0_Z_dust(1:ndust)     = dust_helper%Z_dust(1:ndust)
               s0_Z_sigma(1:ndust)    = dust_helper%Z_sigma(1:ndust)
               s0_H2_form_rate        = dust_helper%H2_formation_rate
               s0_rec_ion_rate(1:n_elements) = dust_helper%rec_ion_rate(1:n_elements)
            end if
            if (npah > 0) then
               s0_Pinj_pah(1:npah)    = dust_helper%Pinj_pah(1:npah)
               s0_Prad_pah(1:npah)    = dust_helper%Prad_pah(1:npah)
               s0_Prec_pah(1:npah)    = dust_helper%Prec_pah(1:npah)
               if (allocated(s0_fcharge_pah)) s0_fcharge_pah = dust_helper%fcharge_pah
            end if
            end if
         else
            ! Restore y0_c precool outputs in case a previous rejected attempt mutated dust_helper
            ! and invalidate T_dust/WDB06rt derivative linearizations from the rejected Stage-2 state.
            call invalidate_dust_caches()
            if (ndust > 0) then
               dust_helper%T_dust(1:ndust)     = s0_T_dust(1:ndust)
               dust_helper%Pcoll_dust(1:ndust) = s0_Pcoll_dust(1:ndust)
               dust_helper%Prad_dust(1:ndust)  = s0_Prad_dust(1:ndust)
               dust_helper%Pinj_dust(1:ndust)  = s0_Pinj_dust(1:ndust)
               dust_helper%Prec_dust(1:ndust)  = s0_Prec_dust(1:ndust)
               dust_helper%Z_dust(1:ndust)     = s0_Z_dust(1:ndust)
               dust_helper%Z_sigma(1:ndust)    = s0_Z_sigma(1:ndust)
               dust_helper%H2_formation_rate   = s0_H2_form_rate
               dust_helper%rec_ion_rate(1:n_elements) = s0_rec_ion_rate(1:n_elements)
            end if
            if (npah > 0) then
               dust_helper%Pinj_pah(1:npah)    = s0_Pinj_pah(1:npah)
               dust_helper%Prad_pah(1:npah)    = s0_Prad_pah(1:npah)
               dust_helper%Prec_pah(1:npah)    = s0_Prec_pah(1:npah)
               if (allocated(s0_fcharge_pah)) dust_helper%fcharge_pah = s0_fcharge_pah
            end if
         end if
#ifdef RT
         ! Resolution-independent diluted IR background (T_bg, W_bg) using THIS cell's T_dust
         if (rt_isIR) then
            T_rad_tmp = max(0.d0, (group_egy_erg(iIR) * dNp(iIR) * rt_c_fraction(ilevel) / a_r))**0.25d0
            rho_d_tot = 0.d0
            T_d_mean = 0.d0
            if (ndust > 0) then
               rho_d_tot = sum(rho_dust(icell, 1:ndust))
               if (rho_d_tot > 0.d0) then
                  T_d_mean = sum(rho_dust(icell, 1:ndust) * dust_helper%T_dust(1:ndust)) / rho_d_tot
               end if
            end if
            if (T_rad_tmp > 0.d0) then
               if (T_d_mean > T_rad_tmp) then
                  T_rad_bg_loc = T_d_mean
                  W_rad_bg_loc = (T_rad_tmp / T_d_mean)**4
               else
                  T_rad_bg_loc = T_rad_tmp
                  W_rad_bg_loc = 1.d0
               end if
            end if
         end if
#endif
#endif

         ! Metal-ion absorption & charge-exchange contributions (frozen across the core step)
#ifdef RT
         phAbs_met = 0.d0
         if (rt_advect .and. condinit_kind /= 'dustyspress') then
            do igroup = 1, nGroups
               do i_act = 1, n_active
                  i_current_Element = active_elements(i_act)
                  if (i_current_Element <= 2) cycle
                  do i_current_Ion = 1, elements(i_current_Element)%n_ions - 1
                     phAbs_met(igroup) = phAbs_met(igroup) + nElement_dep(i_current_Element) &
                        * dXion(i_current_Element, i_current_Ion) * signc(igroup, i_current_Element, i_current_Ion) &
                        * merge(trans_dust, 1.d0, group_egy(igroup) < 13.6d0)
                  end do
               end do
            end do
         end if
#endif
         ! Pack initial core state y0_c and per-species absolute trace floors atol_c
         y0_c(1) = dT2
#ifdef RT
         y0_c(2:1+nGroups) = dNp(1:nGroups)
         ntot_p_c = sum(max(dNp(1:nGroups), 0.d0))
         atol_c(2:1+nGroups) = max(smallNp, 1.d-6 * ntot_p_c)
#endif
         y0_c(iH_core)     = dXion(1,1)
         y0_c(iH_core + 1) = dXion(1,2)
         y0_c(iH_core + 2) = merge(dXion(1,3), 0.d0, isH2_rtz)
         y0_c(iH_core + 3) = merge(dXion(2,1), 0.d0, he_on)
         y0_c(iH_core + 4) = merge(dXion(2,2), 0.d0, he_on)
         y0_c(iH_core + 5) = merge(dXion(2,3), 0.d0, he_on)
         atol_c(1) = max(1.d-2 / max(mu, 0.5d0), 1.d-2 * T2_min_fix)
         atol_c(iH_core:iH_core+5) = min(x_FM, 1.d-10)

         ! Precompute metal charge-exchange sums at starting TK (also cached for Stage 7b!)
         has_ct_hhe = .false. ; TK_hhe = TK
         ik_ct_c = 0.d0 ; rk_ct_c = 0.d0
         cti_He1 = 0.d0 ; ctr_He2 = 0.d0 ; cti_He2 = 0.d0 ; ctr_He3 = 0.d0
         if (rtz_include_charge_exchange) then
            has_ct_hhe = .true.
            do i_act = 1, n_active
               oel_h = active_elements(i_act)
               if (oel_h < 2) cycle
               do ost_h = 1, elements(oel_h)%n_ions
                  ct_ion_hhe(ost_h, oel_h) = charge_transfer_ionization(ost_h, oel_h, TK)
                  ct_rec_hhe(ost_h, oel_h) = charge_transfer_recombination(ost_h, oel_h, TK)
                  if (oel_h >= 3) then
                     ik_ct_c = ik_ct_c + ct_rec_hhe(ost_h, oel_h) * nElement_dep(oel_h) * dXion(oel_h, ost_h)
                     rk_ct_c = rk_ct_c + ct_ion_hhe(ost_h, oel_h) * nElement_dep(oel_h) * dXion(oel_h, ost_h)
                  end if
               end do
            end do
            if (he_on) then
               cti_He1 = ct_ion_hhe(1, 2) ; ctr_He2 = ct_rec_hhe(2, 2)
               cti_He2 = ct_ion_hhe(2, 2) ; ctr_He3 = ct_rec_hhe(3, 2)
            end if
         end if

         ! ROS2 2-stage loop: ist_c = 1 evaluates f0 & J at y0_c and solves k1; ist_c = 2 evaluates f1 at y1_c and solves k2
         do ist_c = 1, 2
            if (ist_c == 1) then
               ycur_c = y0_c
            else
               ycur_c = max(y1_c, 0.d0)
               ycur_c(1) = max(y1_c(1), T2_min_fix)
#ifdef RT
               ycur_c(2:1+nGroups) = max(y1_c(2:1+nGroups), smallNp)
#endif
            end if
            dT2 = ycur_c(1)
#ifdef RT
            dNp(1:nGroups) = ycur_c(2:1+nGroups)
            advected_G0 = 0.d0
            if (rt_advect) then
               do igroup = 1, nGroups
                  if (group_egy(igroup) > 5.6d0 .and. group_egy(igroup) < 13.6d0) then
                     advected_G0 = advected_G0 + dNp(igroup) * rt_c_cgs(ilevel) * group_egy(igroup) * eV2erg / 1.6d-3
                  end if
               end do
            end if
#endif
            xHI_c   = ycur_c(iH_core)     ; xHII_c  = ycur_c(iH_core + 1) ; x2H2_c  = ycur_c(iH_core + 2)
            xHeI_c  = ycur_c(iH_core + 3) ; xHeII_c = ycur_c(iH_core + 4) ; xHeIII_c = ycur_c(iH_core + 5)
            dXion(1,1) = xHI_c ; dXion(1,2) = xHII_c
            if (isH2_rtz) dXion(1,3) = x2H2_c
            if (he_on) then
               dXion(2,1) = xHeI_c ; dXion(2,2) = xHeII_c ; dXion(2,3) = xHeIII_c
            end if
            ne = getNe(dXion, nElement_dep(:))
#ifdef CO
            mu = getMu_RTZ(ne, nElement_dep, dXion, isH2_rtz, dCO) * mu_dust_fac
#else
            mu = getMu_RTZ(ne, nElement_dep, dXion, isH2_rtz) * mu_dust_fac
#endif
            TK = dT2 * mu
            if (rt_isTconst) TK = rt_Tconst
            xe = ne / nH_c
            phi_s = secondary_cr_rates(xe)
            total_cosmic_ray_ionization_rate = primary_cosmic_ray_ionization_rate * (1.d0 + phi_s)
            H2_cosmic_ray_ionization_rate = 2.d0 * primary_cosmic_ray_ionization_rate * (1.d0 + phi_s)
            cosmic_ray_scale_factor = (H2_cosmic_ray_ionization_rate / 1.d-16) * merge(min(max(x2H2_c, 0.d0), 1.d0), 0.d0, isH2_rtz)

            ! Recombination emission & OTSA + gas absorption for current core state
            rec_charge = 0.d0 ; ots_heat = 0.d0 ; ots_dHe = 0.d0 ; ots_Hrate = 0.d0 ; ots_dH = 0.d0
#ifdef RT
            recRad = 0.d0 ; recE = 0.d0 ; phAbs = phAbs_met
            if (rt_advect) then
               if (.not. rt_OTSA) then
                  call recrad_fractions(TK, 1, nGroups, recrad_f, recrad_fe)
                  alpha = recombination(TK, 2, 1)
                  recRad = recRad + alpha * nH_c * xHII_c * ne * recrad_f
                  recE   = recE   + alpha * nH_c * xHII_c * ne * recrad_fe
                  if (he_on) then
                     call recrad_fractions(TK, 2, nGroups, recrad_f, recrad_fe)
                     kd584 = 0.d0 ; g584 = 0
                     do igroup = 1, nGroups
                        if (groupL0(igroup) <= 21.22d0 .and. (21.22d0 < groupL1(igroup) .or. groupL1(igroup) == 0.d0)) g584 = igroup
                     end do
                     if (g584 > 0) kd584 = dustAbs(g584) / rt_c_cgs(ilevel)
                     call heI_recrad_cell(TK, ne, nH_c*xHI_c, nHe_c*xHeI_c, kd584, groupL0, groupL1, nGroups, recrad_g, recrad_ge)
                     alpha = recombination(TK, 2, 2)
                     recRad = recRad + alpha * nHe_c * xHeII_c * ne * (recrad_f + recrad_g)
                     recE   = recE   + alpha * nHe_c * xHeII_c * ne * (recrad_fe + recrad_ge)
                     call recrad_fractions(TK, 3, nGroups, recrad_f, recrad_fe)
                     alpha = recombination(TK, 3, 2)
                     recRad = recRad + alpha * nHe_c * xHeIII_c * ne * recrad_f
                     recE   = recE   + alpha * nHe_c * xHeIII_c * ne * recrad_fe
                  end if
               else
                  kd136 = 0.d0
                  do igroup = 1, nGroups
                     if (groupL0(igroup) <= 13.598d0 .and. (13.598d0 < groupL1(igroup) .or. groupL1(igroup) == 0.d0)) &
                        kd136 = dustAbs(igroup) / rt_c_cgs(ilevel)
                  end do
                  ots_dH = otsa_h_dust_alpha(TK, nH_c * xHI_c, kd136)
                  if (he_on) then
                     kd584 = 0.d0
                     do igroup = 1, nGroups
                        if (groupL0(igroup) <= 21.22d0 .and. (21.22d0 < groupL1(igroup) .or. groupL1(igroup) == 0.d0)) &
                           kd584 = dustAbs(igroup) / rt_c_cgs(ilevel)
                     end do
                     call otsa_he_photons(TK, ne, nH_c*xHI_c, nHe_c*xHeI_c, nHe_c*xHeII_c, nHe_c*xHeIII_c, &
                                          kd584, groupL0, groupL1, nGroups, ots_PH, ots_heat, ots_dHe)
                     capH = recombination(TK, 2, 1) * ne * nH_c * xHII_c + nH_c * xHI_c / h_c
                     if (ots_PH > capH) then
                        ots_heat = ots_heat * capH / ots_PH
                        ots_PH = capH
                     end if
                     if (nH_c * xHI_c > 0.d0) ots_Hrate = ots_PH / (nH_c * xHI_c)
                  end if
               end if
               if (condinit_kind /= 'dustyspress') then
                  do igroup = 1, nGroups
                     phAbs(igroup) = phAbs(igroup) + nH_c * xHI_c * signc(igroup, 1, 1)
                     if (he_on) then
                        phAbs(igroup) = phAbs(igroup) + nHe_c * (xHeI_c * signc(igroup, 2, 1) + xHeII_c * signc(igroup, 2, 2))
                     end if
                     if (isH2_rtz) then
                        if (isLW(igroup) == 1) then
                           phAbs(igroup) = phAbs(igroup) + 0.5d0 * nH_c * x2H2_c * signc(igroup, 1, 3) * f_shd
                        else
                           phAbs(igroup) = phAbs(igroup) + 0.5d0 * nH_c * x2H2_c * signc(igroup, 1, 3)
                        end if
                     end if
                  end do
               end if
               if (.not. rt_OTSA) then
                  do igroup = 1, nGroups
                     if (recRad(igroup) <= 0.d0 .or. groupL0(igroup) < 13.55d0) cycle
                     aN_g = 0.d0 ; aE_g = 0.d0
                     do i_act = 1, n_active
                        i_current_Element = active_elements(i_act)
                        do i_current_Ion = 1, elements(i_current_Element)%n_ions - 1
                           aN_g = aN_g + nElement_dep(i_current_Element)*dXion(i_current_Element,i_current_Ion) * signc(igroup,i_current_Element,i_current_Ion)
                           aE_g = aE_g + nElement_dep(i_current_Element)*dXion(i_current_Element,i_current_Ion) * sigec(igroup,i_current_Element,i_current_Ion)
                        end do
                     end do
                     if (aN_g > 0.d0) rec_charge = rec_charge + eV2erg &
                        * (recRad(igroup)*group_egy(igroup)*aE_g - recE(igroup)*aN_g) / (aN_g + dustAbs(igroup))
                  end do
               end if
               phAbs_st(:, ist_c) = phAbs(:)
            end if
#endif

            ! Thermal cooling/heating rate (stage 1 uses precomputed precool; stage 2 reuses if drift < tol)
            if (.not. rt_isTconst .and. .not. rt_T_rad) then
#ifdef CALIMA
               if (ist_c == 1) then
                  TK_s1_c = TK ; ne_s1_c = ne
                  dust_helper%use_precomp = .true.
                  s2_precomp_ok = .false.
               else
                  dc_T_tol = merge(1.d-3, dc_tol_loc, isH2_rtz .and. H2ondust .and. TK_s1_c < 50.d0)
                  s2_precomp_ok = (dc_tol_loc > 0.d0) &
                     .and. (abs(TK - TK_s1_c) <= dc_T_tol * max(TK, TK_s1_c)) &
                     .and. (abs(ne - ne_s1_c) <= dc_tol_loc * max(ne, ne_s1_c))
#ifdef RT
                  if (s2_precomp_ok .and. rt_advect) then
                     if (any(abs(dNp(1:nGroups) - y0_c(2:1+nGroups)) &
                         > dc_tol_loc * (max(dNp(1:nGroups), y0_c(2:1+nGroups)) + 1.d-30))) s2_precomp_ok = .false.
                  end if
#endif
                  if (s2_precomp_ok) then
                     if (ndust > 0) then
                        dust_helper%T_dust(1:ndust)     = s0_T_dust(1:ndust)
                        dust_helper%Pcoll_dust(1:ndust) = s0_Pcoll_dust(1:ndust)
                        dust_helper%Prad_dust(1:ndust)  = s0_Prad_dust(1:ndust)
                        dust_helper%Pinj_dust(1:ndust)  = s0_Pinj_dust(1:ndust)
                        dust_helper%Prec_dust(1:ndust)  = s0_Prec_dust(1:ndust)
                        dust_helper%H2_formation_rate   = s0_H2_form_rate
                     end if
                     if (npah > 0) then
                        dust_helper%Pinj_pah(1:npah)    = s0_Pinj_pah(1:npah)
                        dust_helper%Prad_pah(1:npah)    = s0_Prad_pah(1:npah)
                        dust_helper%Prec_pah(1:npah)    = s0_Prec_pah(1:npah)
                     end if
                     dust_helper%use_precomp = .true.
                  else
                     dust_helper%use_precomp = .false.
                  end if
               end if
#endif
               call all_cooling(TK, ne, aexp, nElement_dep(1:n_elements), dXion, nCO(icell), f_shd, trans_dust, advected_G0, &
                                UV_background_G0, dust_to_gas_mass_ratio_over_mw, xe, primary_cosmic_ray_ionization_rate, &
                                H2_cosmic_ray_ionization_rate, ss_factor, dNp, ilevel, Crate, saved_cooling_rates, &
                                saved_cooling_rates_names, t_indep_out=t_indep, &
                                dvdr_in=dvdr_strain_loc, T_rad_bg_in=T_rad_bg_loc, W_rad_bg_in=W_rad_bg_loc, L_max_in=L_max_loc, L_ion_in=dx_loc*scale_l)
               fcur_c(1) = (Crate - rec_charge + ots_heat) * X_nHkb
            else
               fcur_c(1) = 0.d0
            end if

            ! Photon density RHS (with implicit CALIMA IR emission!)
#ifdef RT
            s_IR_rate = 0.d0
#ifdef CALIMA
            if (rt_isIR) then
               if (ndust > 0) s_IR_rate = s_IR_rate + sum(dust_helper%Prad_dust(1:ndust)) * one_over_egy_IR_erg
               if (npah  > 0) s_IR_rate = s_IR_rate + sum(dust_helper%Prad_pah(1:npah))   * one_over_egy_IR_erg
            end if
#endif
            if (rt_advect) then
               do igroup = 1, nGroups
#ifdef CALIMA
                  fcur_c(1 + igroup) = dNpdt(igroup, icell) + recRad(igroup) &
                     - (phAbs(igroup) + dustAbs(igroup)) * dNp(igroup)
                  if (rt_isIR .and. igroup == iIR) fcur_c(1 + igroup) = fcur_c(1 + igroup) + s_IR_rate
#else
                  fcur_c(1 + igroup) = dNpdt(igroup, icell) + recRad(igroup) - (phAbs(igroup) + dustAbs(igroup)) * dNp(igroup)
#endif
               end do
            else
               fcur_c(2:1+nGroups) = 0.d0
            end if
#endif

            ! H / H2 / He rates (strictly stoichiometric: sum(f_H)=0, sum(f_He)=0)
            cion_H = merge(collisional_ionization(TK, 1, 1), 0.d0, rtz_include_collisional_ionization)
            rec_H  = recombination(TK, 2, 1) + ots_dH
            rg_H = 0.d0 ; rg_He2 = 0.d0 ; rg_He3 = 0.d0
            G_dustrec = advected_G0 * trans_dust + UV_background_G0 * bg_dust
            if (rtz_include_dust_recombination) then
#ifdef CALIMA
               if (dust_ion_recombination) then
                  rg_H = dust_helper%rec_ion_rate(1)
                  if (he_on) then
                     rg_He2 = dust_helper%rec_ion_rate(2)
                     if (dust_effective_number_density > 0.d0) rg_He3 = dust_recombination(3, 2, TK, G_dustrec, ne) * dust_effective_number_density
                  end if
               else if (dust_effective_number_density > 0.d0) then
                  rg_H = dust_recombination(2, 1, TK, G_dustrec, ne) * dust_effective_number_density
                  if (he_on) then
                     rg_He2 = dust_recombination(2, 2, TK, G_dustrec, ne) * dust_effective_number_density
                     rg_He3 = dust_recombination(3, 2, TK, G_dustrec, ne) * dust_effective_number_density
                  end if
               end if
#else
               if (dust_effective_number_density > 0.d0) then
                  rg_H = dust_recombination(2, 1, TK, G_dustrec, ne) * dust_effective_number_density
                  if (he_on) then
                     rg_He2 = dust_recombination(2, 2, TK, G_dustrec, ne) * dust_effective_number_density
                     rg_He3 = dust_recombination(3, 2, TK, G_dustrec, ne) * dust_effective_number_density
                  end if
               end if
#endif
            end if
            ph_H_c = 0.d0 ; ph_He1_c = 0.d0 ; ph_He2_c = 0.d0 ; ph_H2_c = 0.d0
            if (rtz_include_HM12_UVB) then
               ph_H_c = ph_H_c + HM12_UVB_z(1,1,1) * ss_factor
               if (he_on) then
                  ph_He1_c = ph_He1_c + HM12_UVB_z(2,1,1) * ss_factor
                  ph_He2_c = ph_He2_c + HM12_UVB_z(2,2,1) * ss_factor
               end if
            end if
            if (rtz_include_photoionization) then
               ph_H_c = ph_H_c + UV_background_G0 * bg_dust * elements(1)%G0_photo_rate
               if (he_on) ph_He1_c = ph_He1_c + UV_background_G0 * bg_dust * elements(2)%G0_photo_rate
            end if
            if (rtz_include_cosmic_ray_ionization) then
               ph_H_c = ph_H_c + cosmic_ray_ionization_rates(1,1) * total_cosmic_ray_ionization_rate &
                               + cosmic_ray_ionization_rates_induced_UV(1) * cosmic_ray_scale_factor
               if (he_on) then
                  ph_He1_c = ph_He1_c + cosmic_ray_ionization_rates(2,1) * total_cosmic_ray_ionization_rate &
                                      + cosmic_ray_ionization_rates_induced_UV(2) * cosmic_ray_scale_factor
                  ph_He2_c = ph_He2_c + cosmic_ray_ionization_rates(2,2) * total_cosmic_ray_ionization_rate
               end if
            end if
#ifdef RT
            if (rtz_include_photoionization .and. rt_advect) then
               ph_H_c = ph_H_c + sum(signc(:, 1, 1) * dNp) + ots_Hrate
               if (he_on) then
                  ph_He1_c = ph_He1_c + sum(signc(:, 2, 1) * dNp)
                  ph_He2_c = ph_He2_c + sum(signc(:, 2, 2) * dNp)
               end if
            end if
#endif
            ion_H_c = ph_H_c + cion_H * ne + ik_ct_c + nHe_c * (ctr_He2 * xHeII_c + ctr_He3 * xHeIII_c)
            rec_H_c = rec_H * ne + rg_H + rk_ct_c + nHe_c * (cti_He1 * xHeI_c + cti_He2 * xHeII_c)

            ! H2 formation & destruction rates (on 2*x_H2 = x2H2_c)
            h2_form_r = 0.d0 ; h2_dest_r = 0.d0
            if (isH2_rtz) then
#ifdef CALIMA
               if (H2ondust) then
                  alpha_H2_loc = alpha_H2(TK, 0.d0, xe, H2_cosmic_ray_ionization_rate, &
                                 advected_G0*trans_dust + UV_background_G0*bg_dust, xHI_c, xHII_c, nH_c) &
                               + dust_helper%H2_formation_rate * xHI_c * nH_c
               else
                  alpha_H2_loc = alpha_H2(TK, dust_to_gas_mass_ratio_over_mw, xe, H2_cosmic_ray_ionization_rate, &
                                 advected_G0*trans_dust + UV_background_G0*bg_dust, xHI_c, xHII_c, nH_c)
               end if
#else
               alpha_H2_loc = alpha_H2(TK, dust_to_gas_mass_ratio_over_mw, xe, H2_cosmic_ray_ionization_rate, &
                              advected_G0*trans_dust + UV_background_G0*bg_dust, xHI_c, xHII_c, nH_c)
#endif
               h2_form_r = 2.d0 * alpha_H2_loc
               if (rtz_include_collisional_ionization) then
                  h2_dest_r = h2_dest_r + beta_H2(TK, nH_c, xHI_c, 0.5d0*x2H2_c, &
                                (nHe_c*xHeI_c)/max(nH_c, 1.d-30), ne, &
                                xHI_c*nH_c, 0.5d0*x2H2_c*nH_c, nHe_c*xHeI_c)
               end if
               if (rtz_include_photoionization) then
                  if (rtz_equilibrium_test == 3) then
                     h2_dest_r = h2_dest_r + UV_background_G0 / G0_draine * 5.68d-11 * f_shd
                  else
                     h2_dest_r = h2_dest_r + UV_background_G0 / G0_draine * 5.68d-11
                  end if
#ifdef RT
                  if (rt_advect) then
                     do igroup = 1, nGroups
                        if (isLW(igroup) == 1) then
                           ph_H2_c = ph_H2_c + signc(igroup, 1, 3) * dNp(igroup) * f_shd
                        else
                           ph_H2_c = ph_H2_c + signc(igroup, 1, 3) * dNp(igroup)
                        end if
                     end do
                     h2_dest_r = h2_dest_r + ph_H2_c
                  end if
#endif
               end if
               if (rtz_include_cosmic_ray_ionization) h2_dest_r = h2_dest_r + H2_cosmic_ray_ionization_rate
            end if

            fcur_c(iH_core)     = rec_H_c * xHII_c - ion_H_c * xHI_c + h2_dest_r * x2H2_c - h2_form_r
            fcur_c(iH_core + 1) = ion_H_c * xHI_c  - rec_H_c * xHII_c
            fcur_c(iH_core + 2) = h2_form_r        - h2_dest_r * x2H2_c

            if (he_on) then
               cion_He1 = merge(collisional_ionization(TK, 1, 2), 0.d0, rtz_include_collisional_ionization)
               cion_He2 = merge(collisional_ionization(TK, 2, 2), 0.d0, rtz_include_collisional_ionization)
               rec_He2  = recombination(TK, 2, 2) + ots_dHe
               rec_He3  = recombination(TK, 3, 2)
               ion_He1_c = ph_He1_c + cion_He1 * ne + cti_He1 * nH_c * xHII_c
               rec_He2_c = rec_He2 * ne + rg_He2 + ctr_He2 * nH_c * xHI_c
               ion_He2_c = ph_He2_c + cion_He2 * ne + cti_He2 * nH_c * xHII_c
               rec_He3_c = rec_He3 * ne + rg_He3 + ctr_He3 * nH_c * xHI_c
               fcur_c(iH_core + 3) = rec_He2_c * xHeII_c - ion_He1_c * xHeI_c
               fcur_c(iH_core + 4) = ion_He1_c * xHeI_c - (rec_He2_c + ion_He2_c) * xHeII_c + rec_He3_c * xHeIII_c
               fcur_c(iH_core + 5) = ion_He2_c * xHeII_c - rec_He3_c * xHeIII_c
            else
               fcur_c(iH_core+3:iH_core+5) = 0.d0
            end if

            if (ist_c == 1) then
               f0_c = fcur_c
               ! Assemble hybrid W-method N_core x N_core Jacobian J_c at y0_c
               ! (ROS2 stays 2nd-order accurate with an approximate Jacobian; direct dC/dx and He->ne in H rows omitted)
               J_c = 0.d0
               ! Row 1: d(dT2/dt)/d(T2, Np, x_H/He/H2) via 1-sided dC/dT + exact d(mu)/d(x_k) + H2-formation heating
               if (.not. rt_isTconst .and. .not. rt_T_rad) then
#ifdef CALIMA
                  h2_rate_s0 = dust_helper%H2_formation_rate
                  call rtgroups_derivative_calls(.true.)
#endif
                  call all_cooling(TK * (1.d0 + 1.d-5), ne, aexp, nElement_dep(1:n_elements), dXion, nCO(icell), f_shd, &
                                   trans_dust, advected_G0, UV_background_G0, dust_to_gas_mass_ratio_over_mw, xe, &
                                   primary_cosmic_ray_ionization_rate, H2_cosmic_ray_ionization_rate, ss_factor, dNp, ilevel, &
                                   Crate_prime_a, prime_cooling_rates, prime_cooling_rates_names, t_indep_in=t_indep, &
                                   dvdr_in=dvdr_strain_loc, T_rad_bg_in=T_rad_bg_loc, W_rad_bg_in=W_rad_bg_loc, L_max_in=L_max_loc, L_ion_in=dx_loc*scale_l)
#ifdef CALIMA
                  call rtgroups_derivative_calls(.false.)
#endif
                  Crate_prime = (Crate_prime_a - Crate) / (1.d-5 * TK)
                  J_c(1, 1) = Crate_prime * mu * X_nHkb
                  ! Exact d(mu)/d(x_k): mu = (rho/mH) / n_tot_particles => d(mu)/d(n_p) = -mu^2 / (rho/mH)
                  dmu_den = -(mu * mu) / (rho / mH)
                  dmu_dx_c(1) = dmu_den * nH_c
                  dmu_dx_c(2) = dmu_den * 2.d0 * nH_c
                  dmu_dx_c(3) = dmu_den * 0.5d0 * nH_c
                  dmu_dx_c(4) = dmu_den * nHe_c
                  dmu_dx_c(5) = dmu_den * 2.d0 * nHe_c
                  dmu_dx_c(6) = dmu_den * 3.d0 * nHe_c
                  J_c(1, iH_core:iH_core+5) = Crate_prime * dT2 * dmu_dx_c(1:6) * X_nHkb
#ifdef CALIMA
                  if (isH2_rtz .and. H2ondust .and. ndust > 0) then
                     ! Coupled (T2 <-> T_dust <-> H2) Jacobian terms: close the Cazaux & Tielens T_dust~7K cliff!
                     dH2form_dT2 = (dust_helper%H2_formation_rate - h2_rate_s0) / (1.d-5 * TK) * mu
                     J_c(iH_core,     1) = -2.d0 * dH2form_dT2 * xHI_c * nH_c
                     J_c(iH_core + 2, 1) =  2.d0 * dH2form_dT2 * xHI_c * nH_c
                     ncrit_h2_c = 1.d0 / (1.d0 + (1.1d5 / sqrt(max(TK, 1.d0) / 1.d3)) / max(nH_c, 1.d-30))
                     J_c(1, iH_core) = J_c(1, iH_core) + h2_rate_s0 * (0.2d0 + 4.48d0 * ncrit_h2_c) &
                                     * eV2erg * nH_c * nH_c * X_nHkb
                     dust_helper%H2_formation_rate = h2_rate_s0
                  end if
#endif
#ifdef RT
                  if (rt_advect) then
                     do igroup = 1, nGroups
                        ph_heat_g = 0.d0
                        do i_act = 1, n_active
                           i_current_Element = active_elements(i_act)
                           do i_current_Ion = 1, elements(i_current_Element)%n_ions - 1
                              ph_heat_g = ph_heat_g + nElement_dep(i_current_Element) * dXion(i_current_Element, i_current_Ion) &
                                                    * PHrate(igroup, i_current_Element, i_current_Ion) &
                                                    * merge(trans_dust, 1.d0, i_current_Element >= 3 .and. group_egy(igroup) < 13.6d0)
                           end do
                        end do
                        J_c(1, 1 + igroup) = ph_heat_g * X_nHkb
                     end do
                  end if
#endif
               end if

               ! Rows 2..1+nGroups: d(dNp/dt)/d(Np, x_H/He/H2)
               ! (With CALIMA, IR emission uses frozen Prad_dust+Prad_pah rather than dustAbs*Np, so no UV->IR off-diagonal)
#ifdef RT
               if (rt_advect) then
                  do igroup = 1, nGroups
                     J_c(1 + igroup, 1 + igroup) = -(phAbs(igroup) + dustAbs(igroup))
                     if (condinit_kind /= 'dustyspress') then
                        J_c(1 + igroup, iH_core) = -nH_c * signc(igroup, 1, 1) * dNp(igroup)
                        if (isH2_rtz) then
                           if (isLW(igroup) == 1) then
                              J_c(1 + igroup, iH_core + 2) = -0.5d0 * nH_c * signc(igroup, 1, 3) * f_shd * dNp(igroup)
                           else
                              J_c(1 + igroup, iH_core + 2) = -0.5d0 * nH_c * signc(igroup, 1, 3) * dNp(igroup)
                           end if
                        end if
                        if (he_on) then
                           J_c(1 + igroup, iH_core + 3) = -nHe_c * signc(igroup, 2, 1) * dNp(igroup)
                           J_c(1 + igroup, iH_core + 4) = -nHe_c * signc(igroup, 2, 2) * dNp(igroup)
                        end if
                     end if
                  end do
               end if
#endif

               ! Rows iH_core..iH_core+5: exact analytic H/H2/He Jacobian
               J_c(iH_core,     iH_core)     = -ion_H_c - h2_form_r / max(xHI_c, 1.d-30)
               J_c(iH_core,     iH_core + 1) =  rec_H_c + (rec_H * xHII_c - cion_H * xHI_c) * nH_c
               J_c(iH_core,     iH_core + 2) =  h2_dest_r
               J_c(iH_core + 1, iH_core)     =  ion_H_c
               J_c(iH_core + 1, iH_core + 1) = -rec_H_c - (rec_H * xHII_c - cion_H * xHI_c) * nH_c
               J_c(iH_core + 2, iH_core)     =  h2_form_r / max(xHI_c, 1.d-30)
               J_c(iH_core + 2, iH_core + 2) = -h2_dest_r
#ifdef RT
               if (rtz_include_photoionization .and. rt_advect) then
                  do igroup = 1, nGroups
                     J_c(iH_core,     1 + igroup) = -signc(igroup, 1, 1) * xHI_c
                     J_c(iH_core + 1, 1 + igroup) =  signc(igroup, 1, 1) * xHI_c
                     if (isH2_rtz) then
                        if (isLW(igroup) == 1) then
                           J_c(iH_core,     1 + igroup) = J_c(iH_core, 1 + igroup) + signc(igroup, 1, 3) * f_shd * x2H2_c
                           J_c(iH_core + 2, 1 + igroup) = -signc(igroup, 1, 3) * f_shd * x2H2_c
                        else
                           J_c(iH_core,     1 + igroup) = J_c(iH_core, 1 + igroup) + signc(igroup, 1, 3) * x2H2_c
                           J_c(iH_core + 2, 1 + igroup) = -signc(igroup, 1, 3) * x2H2_c
                        end if
                     end if
                  end do
               end if
#endif
               if (he_on) then
                  J_c(iH_core + 3, iH_core + 3) = -ion_He1_c
                  J_c(iH_core + 3, iH_core + 4) =  rec_He2_c
                  J_c(iH_core + 4, iH_core + 3) =  ion_He1_c
                  J_c(iH_core + 4, iH_core + 4) = -(rec_He2_c + ion_He2_c)
                  J_c(iH_core + 4, iH_core + 5) =  rec_He3_c
                  J_c(iH_core + 5, iH_core + 4) =  ion_He2_c
                  J_c(iH_core + 5, iH_core + 5) = -rec_He3_c
#ifdef RT
                  if (rtz_include_photoionization .and. rt_advect) then
                     do igroup = 1, nGroups
                        J_c(iH_core + 3, 1 + igroup) = -signc(igroup, 2, 1) * xHeI_c
                        J_c(iH_core + 4, 1 + igroup) =  signc(igroup, 2, 1) * xHeI_c - signc(igroup, 2, 2) * xHeII_c
                        J_c(iH_core + 5, 1 + igroup) =  signc(igroup, 2, 2) * xHeII_c
                     end do
                  end if
#endif
               end if

               ! Build M_c = I - gamma * h * J_c, factor once, solve stage 1
               M_c = -gam_c * h_c * J_c
               do ic_j = 1, n_core_max
                  M_c(ic_j, ic_j) = M_c(ic_j, ic_j) + 1.d0
               end do
               call rtz_lu_factor(n_core_max, M_c, ipiv_c, lu_ok_c)
               if (.not. lu_ok_c) then
                  dt_ok = .false. ; code = 3 ; ros2_E_cur = 4.d0 ; return
               end if
               call rtz_lu_solve(n_core_max, M_c, ipiv_c, f0_c, k1_c)
               y1_c = y0_c + h_c * k1_c
               if (any(y1_c < -atol_c) .or. y1_c(1) < 0.5d0 * T2_min_fix) then
                  dt_ok = .false. ; code = 1 ; ros2_E_cur = 4.d0 ; return
               end if
            else
               ! Stage 2 solve reusing LU of M_c
               f1_c = fcur_c
               call rtz_lu_solve(n_core_max, M_c, ipiv_c, f1_c - 2.d0 * k1_c, k2_c)
               ynew_c = y0_c + 1.5d0 * h_c * k1_c + 0.5d0 * h_c * k2_c
               err_c  = 0.5d0 * h_c * (k1_c + k2_c)
               if (any(ynew_c < -atol_c) .or. ynew_c(1) < 0.5d0 * T2_min_fix) then
                  dt_ok = .false. ; code = 1 ; ros2_E_cur = 4.d0 ; return
               end if
               ! Per-block error norm (max of T2, photon-group WRMS, and H/He ion WRMS)
               ! so T2 error is not diluted by sqrt(n_core_max) across 15 components.
               ros2_E_cur = abs(err_c(1)) / (rtz_ode_rtol * max(abs(y0_c(1)), abs(ynew_c(1))) + atol_c(1))
#ifdef RT
               ros2_E_cur = max(ros2_E_cur, rtz_wrms_norm(nGroups, err_c(2:1+nGroups), &
                    y0_c(2:1+nGroups), ynew_c(2:1+nGroups), rtz_ode_rtol, atol_c(2:1+nGroups)))
#endif
               ros2_E_cur = max(ros2_E_cur, rtz_wrms_norm(6, err_c(iH_core:iH_core+5), &
                    y0_c(iH_core:iH_core+5), ynew_c(iH_core:iH_core+5), rtz_ode_rtol, atol_c(iH_core:iH_core+5)))
               if (ros2_E_cur > 1.d0 .or. .not. (ros2_E_cur == ros2_E_cur)) then
                  dt_ok = .false. ; code = 1 ; return
               end if
               ! Clamp tiny negative trace values within [-atol, 0] and preserve exact H/He sums
               ynew_c(1) = max(ynew_c(1), T2_min_fix)
#ifdef RT
               ynew_c(2:1+nGroups) = max(ynew_c(2:1+nGroups), smallNp)
#endif
               ynew_c(iH_core:iH_core+5) = max(ynew_c(iH_core:iH_core+5), x_MIN)
               if (.not. isH2_rtz) ynew_c(iH_core + 2) = 0.d0
               s_H_c = ynew_c(iH_core) + ynew_c(iH_core + 1) + ynew_c(iH_core + 2)
               if (s_H_c > 0.d0) ynew_c(iH_core:iH_core+2) = ynew_c(iH_core:iH_core+2) / s_H_c
               if (he_on) then
                  s_He_c = ynew_c(iH_core + 3) + ynew_c(iH_core + 4) + ynew_c(iH_core + 5)
                  if (s_He_c > 0.d0) ynew_c(iH_core+3:iH_core+5) = ynew_c(iH_core+3:iH_core+5) / s_He_c
               end if
               ! Unpack accepted core state
               dT2 = ynew_c(1)
#ifdef RT
               dNp(1:nGroups) = ynew_c(2:1+nGroups)
               advected_G0 = 0.d0
               if (rt_advect) then
                  do igroup = 1, nGroups
                     if (group_egy(igroup) > 5.6d0 .and. group_egy(igroup) < 13.6d0) then
                        advected_G0 = advected_G0 + dNp(igroup) * rt_c_cgs(ilevel) * group_egy(igroup) * eV2erg / 1.6d-3
                     end if
                  end do
               end if
#endif
               dXion(1,1) = ynew_c(iH_core) ; dXion(1,2) = ynew_c(iH_core + 1)
               if (isH2_rtz) dXion(1,3) = ynew_c(iH_core + 2)
               if (he_on) then
                  dXion(2,1) = ynew_c(iH_core + 3) ; dXion(2,2) = ynew_c(iH_core + 4) ; dXion(2,3) = ynew_c(iH_core + 5)
               end if
               ne = getNe(dXion, nElement_dep(:))
               ros2_ne_core = ne
#ifdef CO
               mu = getMu_RTZ(ne, nElement_dep, dXion, isH2_rtz, dCO) * mu_dust_fac
#else
               mu = getMu_RTZ(ne, nElement_dep, dXion, isH2_rtz) * mu_dust_fac
#endif
               TK = dT2 * mu
               if (rt_isTconst) TK = rt_Tconst
               ! Refresh xe and CR rates at the accepted core state for downstream CO/metal/dust updates
               xe = ne / max(nElement_dep(1), 1.d-30)
               phi_s = secondary_cr_rates(xe)
               total_cosmic_ray_ionization_rate = primary_cosmic_ray_ionization_rate * (1.d0 + phi_s)
               H2_cosmic_ray_ionization_rate = 2.d0 * primary_cosmic_ray_ionization_rate * (1.d0 + phi_s)
               cosmic_ray_scale_factor = (H2_cosmic_ray_ionization_rate / 1.d-16) * merge(min(max(dXion(1,3), 0.d0), 1.d0), 0.d0, isH2_rtz)

               ! Exact midpoint exponential update for photon fluxes Fp & radiation pressure p_gas
#ifdef RT
               if (rt_advect) then
                  dmom(1:ndim) = 0.d0
                  do igroup = 1, nGroups
#ifdef CALIMA
                     if (rt_isIR .and. igroup == iIR) then
                        ! Use T_rad-dependent Rosseland transport extinction for IR flux damping,
                        ! matching momentum deposition and rt_isIRtrap (dustSc(iIR) is a stale band average).
                        alpha_mid_c = 0.5d0 * (phAbs_st(igroup, 1) + phAbs_st(igroup, 2)) + phSc(igroup) + dustRp(igroup)
                     else
                        alpha_mid_c = 0.5d0 * (phAbs_st(igroup, 1) + phAbs_st(igroup, 2)) + phSc(igroup) + dustAbs(igroup) + dustSc(igroup)
                     end if
#else
                     alpha_mid_c = 0.5d0 * (phAbs_st(igroup, 1) + phAbs_st(igroup, 2)) + phSc(igroup) + dustAbs(igroup) + dustSc(igroup)
#endif
                     if (alpha_mid_c * h_c > 1.d-6) then
                        exp_f_c = exp(-alpha_mid_c * h_c)
                        do idim = 1, ndim
                           dFp(idim, igroup) = Fp(idim, igroup, icell) * exp_f_c &
                              + dFpdt(idim, igroup, icell) * (1.d0 - exp_f_c) / alpha_mid_c
                        end do
                     else
                        do idim = 1, ndim
                           dFp(idim, igroup) = (h_c * dFpdt(idim, igroup, icell) + Fp(idim, igroup, icell)) / (1.d0 + alpha_mid_c * h_c)
                        end do
                     end if
                     call reduce_flux(dFp(:, igroup), dNp(igroup) * rt_c_cgs(ilevel))
                     if (rt_pressBoost > 0.d0) then
                        mom_fact = h_c * (0.5d0*(phAbs_st(igroup,1)+phAbs_st(igroup,2)) + phSc(igroup) + dustRp(igroup)) &
                                 * group_egy_erg(igroup) * one_over_clight
                        if (rt_isoPress .and. .not. (rt_isIR .and. igroup == iIR)) then
                           fluxMag = sqrt(sum((dFp(:, igroup))**2))
                           if (fluxMag > 0.d0) then
                              mom_fact = mom_fact * dNp(igroup) / fluxMag
                           else
                              mom_fact = 0.d0
                           end if
                        else
                           mom_fact = mom_fact * one_over_rt_c_cgs
                        end if
                        do idim = 1, ndim
                           dmom(idim) = dmom(idim) + dFp(idim, igroup) * mom_fact
                        end do
                     end if
                  end do
                  if (rt_pressBoost > 0.d0) dp_gas(1:ndim) = dp_gas(1:ndim) + dmom(1:ndim) * rt_pressBoost
               end if
#endif
            end if
         end do
      else
      ! UPDATE PHOTON DENSITY AND FLUX *************************************
      rec_charge = 0d0     ! set below when recombination photons are emitted
      ots_heat = 0d0 ; ots_dHe = 0d0 ; ots_Hrate = 0d0 ; ots_dH = 0d0
      if(rt_advect) then
         if (s0_cache_cell == icell .and. s0_has_s1) then
            recRad = s0_recRad ; recE = s0_recE
            phAbs = s0_phAbs ; phSc = s0_phSc
            rec_charge = s0_rec_charge
#ifndef CALIMA
            dustAbs = 0d0
            if (rt_isIR) then
               dustSc(iIR) = 0d0
               dustRp(iIR) = 0d0
            end if
#endif
         else
         recRad(1:nGroups)=0. ; phAbs(1:nGroups)=0.
         ! Scattering rate; reduce the photon flux, but not photon density:
         phSc(1:nGroups)=0.

         ! With rt_OTSA the ground-state recombination photons are not emitted here, and
         ! recombination() returns the case-B rate instead (the on-the-spot approximation).

         ! Emission from recombining gas, re-entering the radiation field.
         !
         ! The emission is spread over the groups using the table built at
         ! startup (recombination_module::init_recrad_table): recombinations
         ! straight to the ground state give a photon at the ionization edge,
         ! the rest cascade and fluoresce to lower energies.  Some of the
         ! helium fluorescence (He I 584 A at 21.2 eV, He II Ly-alpha at
         ! 40.8 eV, the He II n=2 continuum at 13.6 eV) lands above the
         ! hydrogen edge and ionizes hydrogen; the previous single-bin
         ! treatment discarded all of it.
         !
         ! The rate is the case-A total, the same alpha the chemistry uses, so
         ! emission and destruction are consistent by construction.
         recE(1:nGroups) = 0d0    ! the physical energy of the emitted photons [eV cm-3 s-1]
         if (.not.rt_OTSA .and. rt_advect) then
            call recrad_fractions(TK, 1, nGroups, recrad_f, recrad_fe)
            alpha = recombination(TK, 2, 1)                     ! H II -> H I
            recRad(1:nGroups) = recRad(1:nGroups) &
                 + alpha * nElement_dep(1)*dXion(1,2) * ne * recrad_f(1:nGroups)
            recE(1:nGroups) = recE(1:nGroups) &
                 + alpha * nElement_dep(1)*dXion(1,2) * ne * recrad_fe(1:nGroups)

            if (elements(2)%atomic_number > 0) then
               call recrad_fractions(TK, 2, nGroups, recrad_f, recrad_fe)
               ! the He I case-B cascade: 19.8 eV, 584 A and two-photon photons, from the
               ! cell's T, n_e and its H0 and He0 (the 584 A photons survive the resonance
               ! scattering on He0 only if H0 or dust destroys them first)
               kd584 = 0d0
               g584 = 0
               do igroup = 1, nGroups
                  if (groupL0(igroup) <= 21.22d0 .and. (21.22d0 < groupL1(igroup) .or. groupL1(igroup) == 0d0)) g584 = igroup
               end do
               if (g584 > 0) kd584 = dustAbs(g584)/rt_c_cgs(ilevel)
               call heI_recrad_cell(TK, ne, nElement_dep(1)*dXion(1,1), nElement_dep(2)*dXion(2,1), kd584, &
                    groupL0, groupL1, nGroups, recrad_g, recrad_ge)
               alpha = recombination(TK, 2, 2)                  ! He II -> He I
               recRad(1:nGroups) = recRad(1:nGroups) &
                    + alpha * nElement_dep(2)*dXion(2,2) * ne * (recrad_f(1:nGroups) + recrad_g(1:nGroups))
               recE(1:nGroups) = recE(1:nGroups) &
                    + alpha * nElement_dep(2)*dXion(2,2) * ne * (recrad_fe(1:nGroups) + recrad_ge(1:nGroups))

               call recrad_fractions(TK, 3, nGroups, recrad_f, recrad_fe)
               alpha = recombination(TK, 3, 2)                  ! He III -> He II
               recRad(1:nGroups) = recRad(1:nGroups) &
                    + alpha * nElement_dep(2)*dXion(2,3) * ne * recrad_f(1:nGroups)
               recE(1:nGroups) = recE(1:nGroups) &
                    + alpha * nElement_dep(2)*dXion(2,3) * ne * recrad_fe(1:nGroups)
            end if
         end if

         ! Under OTSA the helium recombination photons that ionize hydrogen (the He I case-B cascade, the
         ! H0 share of the He I ground-state photons, the He II case-B ones) are absorbed where they are made
         ! (recombination_module::otsa_he_photons), as the ground-state photons are by recombination()
         ! and H's own ground-state photons go to the dust by its share of the opacity at 13.6 eV
         ! (recombination_module::otsa_h_dust_alpha)
         if (rt_OTSA) then
            kd136 = 0d0
            do igroup = 1, nGroups
               if (groupL0(igroup) <= 13.598d0 .and. (13.598d0 < groupL1(igroup) .or. groupL1(igroup) == 0d0)) &
                    kd136 = dustAbs(igroup)/rt_c_cgs(ilevel)
            end do
            ots_dH = otsa_h_dust_alpha(TK, nElement_dep(1)*dXion(1,1), kd136)
         end if
         if (rt_OTSA .and. elements(2)%atomic_number > 0) then
            kd584 = 0d0
            do igroup = 1, nGroups
               if (groupL0(igroup) <= 21.22d0 .and. (21.22d0 < groupL1(igroup) .or. groupL1(igroup) == 0d0)) &
                    kd584 = dustAbs(igroup)/rt_c_cgs(ilevel)
            end do
            call otsa_he_photons(TK, ne, nElement_dep(1)*dXion(1,1), nElement_dep(2)*dXion(2,1), &
                 nElement_dep(2)*dXion(2,2), nElement_dep(2)*dXion(2,3), kd584, groupL0, groupL1, nGroups, &
                 ots_PH, ots_heat, ots_dHe)
            ! On the spot, H can take at most what it can absorb in the step: its recombinations plus its neutral
            ! atoms. In gas where hydrogen is only a trace (a pure-He slab) the helium photons are ~1e4 times that,
            ! and giving them all to the trace H0 broke the ion update; the excess escapes. Never reached where H
            ! dominates (there the helium photons are ~10% of H's recombinations).
            capH = recombination(TK, 2, 1) * ne * nElement_dep(1)*dXion(1,2) + nElement_dep(1)*dXion(1,1)/ddt(icell)
            if (ots_PH > capH) then
               ots_heat = ots_heat * capH/ots_PH
               ots_PH = capH
            end if
            if (nElement_dep(1)*dXion(1,1) > 0d0) ots_Hrate = ots_PH / (nElement_dep(1)*dXion(1,1))
         end if

         ! ABSORPTION/SCATTERING OF PHOTONS BY GAS
         if (condinit_kind .ne. 'dustyspress') then
            do igroup=1,nGroups       ! ----------------Ionization absorbtion
               do i_act=1,n_active
                  i_current_Element = active_elements(i_act)
                  do i_current_Ion=1,elements(i_current_Element)%n_ions-1 ! loop over ions
                     phAbs(igroup) = phAbs(igroup) + nElement_dep(i_current_Element) * dXion(i_current_Element, i_current_Ion) * signc(igroup,i_current_Element,i_current_Ion)  ! s-1
                  end do  ! end loop over ions
               end do ! end loop over elements

               ! Deal with molecules separately
               if (elements(1)%atomic_number.gt.0 .and. isH2_rtz) then
                  if (isLW(igroup).eq.1) then
                     phAbs(igroup) = phAbs(igroup) + 0.5d0 * nElement_dep(1) * dXion(1, 3) * signc(igroup,1,3) * f_shd  ! s-1
                  else
                     phAbs(igroup) = phAbs(igroup) + 0.5d0 * nElement_dep(1) * dXion(1, 3) * signc(igroup,1,3)
                  end if
               end if
            end do
         end if

         ! The recombination photons heat, where they are absorbed, with their group's mean energy
         ! (group_egy sigec/signc - the absorber's edge, PHrate) instead of their own (the edge, a line,
         ! or the edge + kT; recrad_efrac). The difference is charged to the gas here, for the cell's own
         ! absorbers (gas by n signc, dust by its absorption, which does not heat the gas): a reabsorbed
         ! photon then deposits its physical energy, and the electron's kinetic energy of a ground-state
         ! recombination, absent from the case-B recombination cooling, is returned exactly. Without it,
         ! the H ground-state photons heat 0.73 eV each and the He I ones 3.8 eV (He0) or 3.4 eV (H0) too
         ! much: 11-13% of the heating of a self-T H+He H II region (RAMSES_dev/studies/heI_heating).
         rec_charge = 0d0
         if (.not.rt_OTSA .and. rt_advect) then
            do igroup=1,nGroups
               ! the H-ionizing groups only: there H0, He0 and He+ absorb the photons in the nebula. Below
               ! 13.6 eV the only gas absorbers are trace metals, and most photons leave the region.
               if (recRad(igroup) <= 0d0 .or. groupL0(igroup) < 13.55d0) cycle
               aN_g = 0d0 ; aE_g = 0d0
               do i_act=1,n_active
                  i_current_Element = active_elements(i_act)
                  do i_current_Ion=1,elements(i_current_Element)%n_ions-1
                     aN_g = aN_g + nElement_dep(i_current_Element)*dXion(i_current_Element,i_current_Ion) &
                                   * signc(igroup,i_current_Element,i_current_Ion)
                     aE_g = aE_g + nElement_dep(i_current_Element)*dXion(i_current_Element,i_current_Ion) &
                                   * sigec(igroup,i_current_Element,i_current_Ion)
                  end do
               end do
               if (aN_g > 0d0) rec_charge = rec_charge + eV2erg &
                    * (recRad(igroup)*group_egy(igroup)*aE_g - recE(igroup)*aN_g) / (aN_g + dustAbs(igroup))
            end do
         end if
#ifndef CALIMA
         ! IR, optical and UV depletion by dust absorption: ----------------
         ! IR scattering/abs on dust (abs after T update)
         if(rt_isIR) then 
            phSc(iIR)  = phSc(iIR) + dustSc(iIR)
            dustSc(iIR) = 0.d0
            dustRp(iIR) = 0.d0
         end if
         do igroup=1,nGroups      ! Deplete photons, since they go into IR
            if( .not. (rt_isIR .and. igroup.eq.iIR) ) & ! IR done elsewhere
                  phAbs(igroup) = phAbs(igroup) + dustAbs(igroup)
         end do
         dustAbs(:) = 0d0 ! Set to zero since we have already included it in the absorption rates
#endif
         if (rtz_equilibrium_test <= 0 .and. .not. rt_OTSA) then
            s0_recRad = recRad ; s0_recE = recE
            s0_phAbs = phAbs ; s0_phSc = phSc
            s0_rec_charge = rec_charge
            s0_has_s1 = .true.
         end if
         end if  ! end Stage 1 ddt-independent cache check

         dmom(1:ndim)=0d0
         do igroup=1,nGroups     ! ----------------- Do the update of N and F
            dNp(igroup)= MAX(smallNp,                                      &
                           (ddt(icell)*(recRad(igroup)+dNpdt(igroup,icell)) &
                                       +dNp(igroup))                        &
                           / (1d0+ddt(icell)*(phAbs(igroup)+dustAbs(igroup))))
            dUU = ABS(dNp(igroup)-Np(igroup,icell))                        &
                  /(Np(igroup,icell)+Np_MIN) * one_over_Np_FRAC
            fracMax=MAX(fracMax,dUU)      ! To check if ddt can be increased
            if(dUU .gt. 1d0) then
               dt_rec = 0.9d0 * ddt(icell) / sqrt(2.d0+fracMax)
               dt_rec = min(dt_rec,0.5d0*ddt(icell))
#ifdef DEBUG
               if (rtz_equilibrium_test.gt.0) then
                  call cpu_time(t_now)
                  t_rad = t_rad + (t_now - t_last)
               end if
#endif
               code=1

               ! update loop counts under rtz_cool_step
               ! not after returning to rtz_solve_cooling
               loopCodes01(igroup) = loopCodes01(igroup) + 1

               ! print some before return
               if (loopcnt>=loopcnt_limit .and. rtz_equilibrium_test<0) then
                  write(*,*) 'This is raised in `rtz_cool_step`'
                  write(*,*) 'icell:', icell
                  write(*,*) ' code:', code
                  write(*,*) '-> from photon density `Np` update'

                  write(*,*) '    Np:', Np(:, i)
                  write(*,*) '   dNp:', dNp(:)
                  write(*,*) 'recRad:', recRad(:)
                  write(*,*) ' dNpdt:', dNpdt(:, i)
                  write(*,*) ' phAbs:', phAbs(:)
                  ! write(*,*) ':', 
               end if
               
               RETURN                        ! ddt(icell) too big
            endif

#ifdef CALIMA
            if (rt_isIR .and. igroup == iIR) then
               do idim=1,ndim
                  dFp(idim,igroup) = &
                        (ddt(icell)*dFpdt(idim,igroup,icell)+dFp(idim,igroup)) &
                        /(1d0+ddt(icell)*(phAbs(igroup)+phSc(igroup)+dustRp(igroup)))
               end do
            else
               do idim=1,ndim
                  dFp(idim,igroup) = &
                        (ddt(icell)*dFpdt(idim,igroup,icell)+dFp(idim,igroup)) &
                        /(1d0+ddt(icell)*(phAbs(igroup)+phSc(igroup) &
                        +dustAbs(igroup)+dustSc(igroup)))
               end do
            end if
#else
            do idim=1,ndim
               dFp(idim,igroup) = &
                     (ddt(icell)*dFpdt(idim,igroup,icell)+dFp(idim,igroup)) &
                     /(1d0+ddt(icell)*(phAbs(igroup)+phSc(igroup) &
                     +dustAbs(igroup)+dustSc(igroup)))
            end do
#endif
            call reduce_flux(dFp(:,igroup),dNp(igroup)*rt_c_cgs(ilevel))

            do idim=1,ndim
               if (rtz_Fp_check_cN .and. .not. (rt_isIR .and. igroup == iIR)) then
                  ! the change against c (Np + Np_MIN), the largest flux the photons can carry (rt_parameters)
                  dUU = ABS(dFp(idim,igroup)-Fp(idim,igroup,icell))           &
                        / (Np(igroup,icell)*rt_c_cgs(ilevel)+Np_MIN*rt_c_cgs(ilevel)) &
                        * one_over_Fp_FRAC
               else
                  dUU = ABS(dFp(idim,igroup)-Fp(idim,igroup,icell))           &
                     / (ABS(Fp(idim,igroup,icell))+Np_MIN*rt_c_cgs(ilevel))         &
                     * one_over_Fp_FRAC
               end if
               fracMax=MAX(fracMax,dUU)   ! To check if ddt can be increased
               if(dUU .gt. 1d0) then
                  dt_rec = 0.9d0 * ddt(icell) / sqrt(2.d0+fracMax)
                  dt_rec = min(dt_rec,0.5d0*ddt(icell))
#ifdef DEBUG
                  if (rtz_equilibrium_test.gt.0) then
                     call cpu_time(t_now)
                     t_rad = t_rad + (t_now - t_last)
                  end if
#endif
                  code=2

                  loopCodes02(igroup,idim) = loopCodes02(igroup,idim) + 1

                  ! print some before return
                  if (loopcnt>=loopcnt_limit .and. rtz_equilibrium_test<0) then
                     write(*,*) 'This is raised in `rtz_cool_step`'
                     write(*,*) 'icell:', icell
                     write(*,*) ' code:', code
                     write(*,*) '-> from photon flux `Fp` update'
                     
                     write(*,*) '   Fp:', Fp(:, :, i)
                     write(*,*) '  dFp:', dFp(:, :)
                     write(*,*) 'dFpdt:', dFpdt(:, :, i)
                     write(*,*) 'phAbs:', phAbs(:)
                     write(*,*) ' phSc:', phSc(:)
                     ! write(*,*) ':', 
                  end if
                  
                  RETURN                     ! ddt(icell) too big
               endif
            end do

         end do

         do igroup=1,nGroups ! -------Momentum transfer from photons to gas:
            mom_fact = ddt(icell) * (phAbs(igroup) + phSc(igroup) + dustRp(igroup)) &
                  * group_egy_erg(igroup) * one_over_clight

            if(rt_isoPress .and. .not. (rt_isIR .and. igroup==iIR)) then
               ! rt_isoPress: assume f=1, where f is reduced flux.
               fluxMag=sqrt(sum((dFp(:,igroup))**2))
               if(fluxMag .gt. 0d0) then
                  mom_fact = mom_fact * dNp(igroup) / fluxMag
               else
                  mom_fact = 0d0
               endif
            else
               mom_fact = mom_fact * one_over_rt_c_cgs
            end if

            do idim = 1, ndim
               dmom(idim) = dmom(idim) + dFp(idim,igroup) * mom_fact
            end do
         end do
         dp_gas = dp_gas + dmom * rt_pressBoost      ! update gas momentum

         ! Add absorbed UV/optical energy to IR:----------------------------
         if(rt_isIR) then
#ifndef CALIMA
            do igroup=iIR+1,nGroups
               dNp(iIR) = dNp(iIR) + dustAbs(igroup) * ddt(icell)          &
                     * dNp(igroup) * group_egy_ratio(igroup)
            end do
#endif
         endif
         ! -----------------------------------------------------------------
      endif !if(rt)
#endif
#ifdef DEBUG
      if (rtz_equilibrium_test.gt.0) then
         call cpu_time(t_now)
         t_rad = t_rad + (t_now - t_last)
         t_last = t_now
      end if
#endif
#ifdef CALIMA
      ! Prepare CALIMA variables for cooling rate calculations
      xH2_loc = dXion(1,3) / 2d0
      if (.not. all(dNp .le. dust_helper%smallNp)) then
#ifdef DEBUG
         if (rtz_equilibrium_test.gt.0) then
            call cpu_time(t_sub_start)
         end if
#endif
         call compute_local_anisotropy_factor(dust_helper, dFp, dNp)
#ifdef DEBUG
         if (rtz_equilibrium_test.gt.0) then
            call cpu_time(t_sub_end)
            t_dust_anisotropy = t_dust_anisotropy + (t_sub_end - t_sub_start)
         end if
#endif
      else
         dust_helper%local_rad_ani(:) = 0d0
         dust_helper%local_solid_angle(:) = 0d0
      end if

      ! With RT, the dust transmission of each group from its attenuation rate dustRp (C_abs + (1-g) C_sca
      ! of the dust and of the PAHs at this substep's charges) and the local anisotropy f = |Fp|/(c Np):
      !   T = f e^-tau + (1 - f) E2(tau),  tau = (dustRp / local_c) dx_SS_H2,
      ! exact in the beam (f = 1) and isotropic (f = 0) limits. A band's transmission is that of its
      ! groups weighted by their share of the field: their photons for the LW groups (the H2, and the
      ! CO, whose band the groups do not separate from the LW one), their G0 for the FUV groups (those
      ! of advected_G0). A band without a group keeps the isotropic value, now from the PAH charges of
      ! this substep. Needs rt_advect (dustRp from compute_dust_rad_rates); the equilibrium tests
      ! keep the isotropic values above.
      if (rt_advect .and. rtz_equilibrium_test.le.0 .and. dust_helper%local_c > 0d0) then
         n_lw = 0 ; n_fuv = 0
         sum_lw = 0d0 ; wsum_lw = 0d0 ; mean_lw = 0d0
         sum_fuv = 0d0 ; wsum_fuv = 0d0 ; mean_fuv = 0d0
         do igroup = 1, nGroups
            in_fuv = group_egy(igroup).gt.5.6d0 .and. group_egy(igroup).lt.13.6d0
            if (isLW(igroup).ne.1 .and. .not. in_fuv) cycle
            trans_g = lw_transmission(dustRp(igroup) / dust_helper%local_c * dx_SS_H2(icell), &
                                      dust_helper%local_rad_ani(igroup))
            if (isLW(igroup).eq.1) then
               n_lw = n_lw + 1 ; mean_lw = mean_lw + trans_g
               wsum_lw = wsum_lw + dNp(igroup) ; sum_lw = sum_lw + dNp(igroup) * trans_g
            end if
            if (in_fuv) then
               n_fuv = n_fuv + 1 ; mean_fuv = mean_fuv + trans_g
               wsum_fuv = wsum_fuv + dNp(igroup) * group_egy(igroup)
               sum_fuv = sum_fuv + dNp(igroup) * group_egy(igroup) * trans_g
            end if
         end do
         ! a band without groups: the isotropic transmission of the local grains
         if (n_lw == 0 .or. n_fuv == 0) then
            call dust_shield_tau(nElement_dep(1), dx_SS_H2(icell), dust_to_gas_mass_ratio_over_mw, 0, &
                                 tau_dust_FUV, tau_dust_LW, tau_dust_CO)
            trans_fuv = lw_transmission(tau_dust_FUV, 0d0)
            trans_lw  = lw_transmission(tau_dust_LW, 0d0)
            trans_co  = lw_transmission(tau_dust_CO, 0d0)
         end if
         ! no photons in the band: the plain mean over its groups
         if (n_lw > 0) then
            trans_lw = mean_lw / n_lw
            if (wsum_lw > 0d0) trans_lw = sum_lw / wsum_lw
            trans_co = trans_lw
         end if
         if (n_fuv > 0) then
            trans_fuv = mean_fuv / n_fuv
            if (wsum_fuv > 0d0) trans_fuv = sum_fuv / wsum_fuv
         end if
         trans_dust = trans_fuv
         if (isH2_rtz) f_shd = sh2_loc * trans_lw
         if (isCO_rtz .and. rtz_shielding_config .ge. 3) f_shd_CO = sco_loc * trans_co
      end if

#ifdef DEBUG
      if (rtz_equilibrium_test.gt.0) then
         call cpu_time(t_sub_start)
      end if
#endif
      call compute_dust_precool(dust_helper, advected_G0*trans_dust+UV_background_G0*bg_dust, TK, ne, nElement_dep, &
                                 dXion,  xH2_loc * nElement_dep(1), nCO(icell)&
#ifdef RT
                                 ,dNp)
#ifdef DEBUG
      if (rtz_equilibrium_test.gt.0) then
         call cpu_time(t_sub_end)
         t_dust_precool = t_dust_precool + (t_sub_end - t_sub_start)
      end if
#endif
      if (rt_isIR) then
         if (ndust > 0) then
            do ii = 1, ndust
               dNp(iIR) = dNp(iIR) + dust_helper%Prad_dust(ii) * ddt(icell) * &
                     one_over_egy_IR_erg
            end do
         end if
         if (npah > 0) then
            do ii = 1, npah
               dNp(iIR) = dNp(iIR) + dust_helper%Prad_pah(ii) * ddt(icell) * &
                     one_over_egy_IR_erg
            end do
         end if
         ! Resolution-independent diluted IR background (T_bg, W_bg) using THIS cell's T_dust
         T_rad_tmp = max(0.d0, (group_egy_erg(iIR) * dNp(iIR) * rt_c_fraction(ilevel) / a_r))**0.25d0
         rho_d_tot = 0.d0
         T_d_mean = 0.d0
         if (ndust > 0) then
            rho_d_tot = sum(rho_dust(icell, 1:ndust))
            if (rho_d_tot > 0.d0) then
               T_d_mean = sum(rho_dust(icell, 1:ndust) * dust_helper%T_dust(1:ndust)) / rho_d_tot
            end if
         end if
         if (T_rad_tmp > 0.d0) then
            if (T_d_mean > T_rad_tmp) then
               T_rad_bg_loc = T_d_mean
               W_rad_bg_loc = (T_rad_tmp / T_d_mean)**4
            else
               T_rad_bg_loc = T_rad_tmp
               W_rad_bg_loc = 1.d0
            end if
         end if
      end if
#else
                    & )
#ifdef DEBUG
      if (rtz_equilibrium_test.gt.0) then
         call cpu_time(t_sub_end)
         t_dust_precool = t_dust_precool + (t_sub_end - t_sub_start)
      end if
#endif
#endif
#endif
      ! UPDATE TEMPERATURE *************************************************
      !if(c_switch(icell) .and. .not. rt_isTconst .and. .not. rt_T_rad) then
      if(.not. rt_isTconst .and. .not. rt_T_rad) then
         ! C(T) first (CALIMA: the dust of the precool call at T), whose rates are saved; then dC/dT
         ! from C(T (1 + 1e-5)) by a forward difference, or with rtz_dCdT_central from C(T (1 +- 1e-5))
         ! by a central one, one all_cooling call more (their difference is of relative order 1e-5)
         if (rtz_equilibrium_test > 0) saved_cooling_rates = 0.d0
#ifdef CALIMA
         dust_helper%use_precomp = .true.
#endif
         call all_cooling(TK, ne, aexp, nElement_dep(1:n_elements), dXion, nCO(icell), f_shd, trans_dust, advected_G0, UV_background_G0, dust_to_gas_mass_ratio_over_mw, xe, &
                           primary_cosmic_ray_ionization_rate, H2_cosmic_ray_ionization_rate, &
                           ss_factor, dNp, ilevel, Crate, saved_cooling_rates, saved_cooling_rates_names, &
                           t_indep_out=t_indep, dvdr_in=dvdr_strain_loc, T_rad_bg_in=T_rad_bg_loc, W_rad_bg_in=W_rad_bg_loc, L_max_in=L_max_loc, L_ion_in=dx_loc*scale_l)
         if (rtz_equilibrium_test > 0) prime_cooling_rates = 0.d0
#ifdef CALIMA
         call rtgroups_derivative_calls(.true.)    ! WDB06rt: served from the precool solve
#endif
         call all_cooling(TK + (1.d-5*TK), ne, aexp, nElement_dep(1:n_elements), dXion, nCO(icell), f_shd, trans_dust, advected_G0, UV_background_G0, dust_to_gas_mass_ratio_over_mw, xe, &
                           primary_cosmic_ray_ionization_rate, H2_cosmic_ray_ionization_rate, &
                           ss_factor, dNp, ilevel, Crate_prime_a, prime_cooling_rates, prime_cooling_rates_names, &
                           t_indep_in=t_indep, dvdr_in=dvdr_strain_loc, T_rad_bg_in=T_rad_bg_loc, W_rad_bg_in=W_rad_bg_loc, L_max_in=L_max_loc, L_ion_in=dx_loc*scale_l)
         if (rtz_dCdT_central) then
            if (rtz_equilibrium_test > 0) prime_cooling_rates = 0.d0
            call all_cooling(TK - (1.d-5*TK), ne, aexp, nElement_dep(1:n_elements), dXion, nCO(icell), f_shd, trans_dust, advected_G0, UV_background_G0, dust_to_gas_mass_ratio_over_mw, xe, &
                              primary_cosmic_ray_ionization_rate, H2_cosmic_ray_ionization_rate, &
                              ss_factor, dNp, ilevel, Crate_prime_b, prime_cooling_rates, prime_cooling_rates_names, &
                              t_indep_in=t_indep, dvdr_in=dvdr_strain_loc, T_rad_bg_in=T_rad_bg_loc, W_rad_bg_in=W_rad_bg_loc, L_max_in=L_max_loc, L_ion_in=dx_loc*scale_l)
         end if
#ifdef CALIMA
         call rtgroups_derivative_calls(.false.)
#endif
         ! the heat the recombination photons deposit beyond their physical energy (above), and under OTSA the
         ! photoheating of the helium photons that ionize hydrogen on the spot (otsa_he_photons)
         Crate = Crate - rec_charge + ots_heat
         Crate_prime_a = Crate_prime_a - rec_charge + ots_heat
         if (rtz_dCdT_central) then
            Crate_prime_b = Crate_prime_b - rec_charge + ots_heat
            Crate_prime = (Crate_prime_a - Crate_prime_b) / (2.d-5*TK)
         else
            Crate_prime = (Crate_prime_a - Crate) / (1.d-5*TK)
         end if
         dCdT2 = Crate_prime * mu                            ! dC/dT2 = mu * dC/dT

         X_nHkb = 1.d0/(1.5d0 * (rho/mH) * kB)
         rate  = X_nHkb*Crate
         dRate = X_nHkb*dCdT2                         ! dRate/dT2 
                                                      ! 1st order dt constr
         dUU   = ABS(MAX(T2_min_fix, T2(icell)+rate*ddt(icell))-T2(icell))
                                                               ! New T2 value
         dT2   = MAX(T2_min_fix &
                     ,T2(icell)+rate*ddt(icell)/(1.d0-dRate*ddt(icell)))
! initialization problem seems to happen here
!          dT2 = T2(icell)+rate*ddt(icell)/(1.d0-dRate*ddt(icell))
!          if (dT2 <= T2_min_fix .and. loopcnt>=100000) then
!             write(*,*) '[WJ] Too small `dT2`'
!             write(*,*) '          dT2:', dT2
!             write(*,*) '    T2(icell): ', T2(icell)
!             write(*,*) '   ddt(icell): ', ddt(icell)
!             write(*,*) '         rate: ', rate
!             write(*,*) '        dRate: ', dRate
!             write(*,*) '       X_nHkb: ', X_nHkb
!             write(*,*) '        Crate: ', Crate
!             write(*,*) '        dCdT2: ', dCdT2
!             write(*,*) '          rho: ', rho
!             write(*,*) '           mH: ', mH
!             write(*,*) '           kB: ', kB
!             write(*,*) '  Crate_prime: ', Crate_prime
!             write(*,*) 'Crate_prime_a: ', Crate_prime_a
!             write(*,*) 'Crate_prime_b: ', Crate_prime_b
!             write(*,*) '           TK: ', TK
!          end if
!          dT2 = max(T2_min_fix, dT2)
!       
         dUU   = MAX(dUU, ABS(dT2-T2(icell))) / (T2(icell)+T_MIN) &
                           *one_over_T_FRAC
         
         ! 2026.05.29
         dUU = max(dUU, abs(dRate*ddt(icell)*one_over_T_FRAC))
         
         fracMax=MAX(fracMax,dUU)
         if(dUU .gt. 1.) then                                     ! 10% rule
            !  write(*,*) "Broken Temperature", T2(icell), nH(icell), dT2, ddt(icell)/(365.25d0*24.d0*60.d0*60.d0), Crate, loopcnt, dUU
            dt_rec = 0.9d0 * ddt(icell) / sqrt(2.d0+fracMax)
            dt_rec = min(dt_rec,0.5d0*ddt(icell))
#ifdef DEBUG
            if (rtz_equilibrium_test.gt.0) then
               call cpu_time(t_now)
               t_cool = t_cool + (t_now - t_last)
            end if
#endif
            code=3

            ! print some before return
            if (loopcnt>=loopcnt_limit .and. rtz_equilibrium_test<0) then
               write(*,*) 'This is raised in `rtz_cool_step`'
               write(*,*) 'icell:', icell
               write(*,*) ' code:', code
               write(*,*) '-> from temperature `T2` update'
               
               write(*,*) '    T2:', T2(i)
               write(*,*) '   dT2:', dT2
               write(*,*) '  rate:', rate
               write(*,*) ' dRate:', dRate
               write(*,*) ' Crate:', Crate
               write(*,*) ' dCdT2:', dCdT2
               write(*,*) 'X_nHkb:', X_nHkb
               ! write(*,*) ':', 
            end if
            
            RETURN
         endif
         TK=dT2*mu
         if(rt_isTconst) TK=rt_Tconst                         ! Force constant T
      endif

! In a CALIMA build the IR<->dust energy exchange comes from the explicit dust
! temperature instead: compute_dust_precool solves T_dust and fills %Prad_dust,
! which is added into dNp(iIR) above. This one-temperature (T_dust = T_gas) block
! is the NON-CALIMA closure and must not also run, or IR absorption and re-emission
! are counted twice. It is also unsafe under CALIMA as written: kAbs_loc is a plain
! local of rtz_cool_step, assigned ONLY in the #else (non-CALIMA) arm of the opacity
! fork above, so the test below read stack garbage at -O3 (no -finit-real).
#if defined(RT) && !defined(CALIMA)
      if(rt_isIR) then
         if(kAbs_loc(iIR) .gt. 0d0 .and. .not. rt_T_rad) then
            ! Evolve IR-Dust equilibrium temperature------------------------
            ! Delta (Cv T)= ( c_red/lambda E - c/lambda a T^4)
            !           / ( 1/Delta t + 4 c/lambda/C_v a T^3 + c_red/lambda)
            one_over_C_v = mH*mu*(gamma-1d0) / (rho*kB)
            E_rad = group_egy_erg(iIR) * dNp(iIR)
            dE_T = (rt_c_cgs(ilevel) * E_rad - c_cgs*a_r*TK**4)                    &
                  ! Z_over_Zsun, not Zsolar: the latter is log10(Z/Zsun), which is
                  ! negative below solar and exactly zero at solar.
                  /(1d0/(kAbs_loc(iIR) * Z_over_Zsun * rho * ddt(icell))  &
                  +4d0*c_cgs * one_over_C_v *a_r*TK**3+rt_c_cgs(ilevel))
            dT2 = dT2 + 1d0/mu * one_over_C_v * dE_T
            dNp(iIR) = dNp(iIR) - dE_T * one_over_egy_IR_erg

            dT2 = max(T2_min_fix,dT2)
            dNp(iIR) = max(dNp(iIR), smallNp)
            ! 10% rule for photon density:
            dUU = ABS(dNp(iIR)-Np(iIR,icell)) / (Np(iIR,icell)+Np_MIN)     &
                                             * one_over_Np_FRAC
            fracMax=MAX(fracMax,dUU)
            if(dUU .gt. 1.) then
               dt_rec = 0.9d0 * ddt(icell) / sqrt(2.d0+fracMax)
               dt_rec = min(dt_rec,0.5d0*ddt(icell))
#ifdef DEBUG
               if (rtz_equilibrium_test.gt.0) then
                  call cpu_time(t_now)
                  t_cool = t_cool + (t_now - t_last)
               end if
#endif
               code=4

               ! print some before return
               if (loopcnt>=loopcnt_limit .and. rtz_equilibrium_test<0) then
                  write(*,*) 'This is raised in `rtz_cool_step`'
                  write(*,*) 'icell:', icell
                  write(*,*) ' code:', code
                  write(*,*) '-> from photon density `Np` update (when rt_isIR)'
                  
                  write(*,*) '                 Np:', Np(iIR, i)
                  write(*,*) '                dNp:', dNp(iIR)
                  write(*,*) '               dE_T:', dE_T
                  write(*,*) 'one_over_egy_IR_erg:', one_over_egy_IR_erg
                  ! write(*,*) ':', 
               end if
               
               RETURN
            endif

            dUU   = ABS(dT2-T2(icell)) / (T2(icell)+T_MIN) * one_over_T_FRAC
            fracMax=MAX(fracMax,dUU)
            if(dUU .gt. 1.) then                           ! 10% rule for T2
               dt_rec = 0.9d0 * ddt(icell) / sqrt(2.d0+fracMax)
               dt_rec = min(dt_rec,0.5d0*ddt(icell))
#ifdef DEBUG
               if (rtz_equilibrium_test.gt.0) then
                  call cpu_time(t_now)
                  t_cool = t_cool + (t_now - t_last)
               end if
#endif
               code=5

               ! print some before return
               if (loopcnt>=loopcnt_limit .and. rtz_equilibrium_test<0) then
                  write(*,*) 'This is raised in `rtz_cool_step`'
                  write(*,*) 'icell:', icell
                  write(*,*) ' code:', code
                  write(*,*) '-> from temperature `T2` update (if rt_isIR)'
                  
                  write(*,*) '  T2:', T2(i)
                  write(*,*) ' dT2:', dT2
                  write(*,*) '  mu:', mu
                  write(*,*) 'dE_T:', dE_T
                  ! write(*,*) ':', 
               end if
               
               RETURN
            endif
            TK=dT2*mu
            if(rt_isTconst) TK=rt_Tconst                         ! Force constant T
            call reduce_flux(dFp(:,iIR),dNp(iIR)*rt_c_cgs(ilevel))
         endif
      endif
#endif
      end if  ! end (.not. use_ros2_core) legacy Stages 1-3

#ifdef DEBUG
      if (rtz_equilibrium_test.gt.0) then
         call cpu_time(t_now)
         t_cool = t_cool + (t_now - t_last)
         t_last = t_now
      end if
#endif

#ifdef CALIMA
      !/////////////////////////////////////////
      !//          UPDATE DUST & PAHs         //
      !/////////////////////////////////////////
      ! Restore y0 precool grain state (T_dust, Z_dust, Z_sigma, fcharge_pah) so Stage-2
      ! rates_only evaluations do not leave a mixed y0/y1 state for compute_dust_update.
      if (use_ros2_core .and. s0_precool_cached .and. s0_precool_cell == icell) then
         if (ndust > 0) then
            dust_helper%T_dust(1:ndust)  = s0_T_dust(1:ndust)
            dust_helper%Z_dust(1:ndust)  = s0_Z_dust(1:ndust)
            dust_helper%Z_sigma(1:ndust) = s0_Z_sigma(1:ndust)
         end if
         if (npah > 0 .and. allocated(s0_fcharge_pah)) then
            dust_helper%fcharge_pah = s0_fcharge_pah
         end if
      end if
      dust_helper%local_Tk = TK
      dust_helper%local_nH = nH(icell)
      dust_helper%local_rho = rho
      dust_helper%local_dx = dx_loc*scale_l ! dx_SS_H2(icell)
      dust_helper%local_vol = (dx_loc*scale_l)**3 ! (dx_SS_H2(icell)*dx_SS_H2(icell)) * dx_SS_H2(icell)
      dust_helper%local_Jeans = 4.81973044d19 * sqrt(Tk/nH(icell)) ! Prefactor is sqrt(kB*pi/(G*mH**2))
      ! CALIMA's field: the advected FUV through the dust inside the cell, as the rest of the grains'
      ! processes see it (trans_dust), plus the unattenuated background
      dust_helper%local_G0 = advected_G0 * trans_dust + UV_background_G0 * bg_dust
      dust_helper%local_ne = ne
      dust_helper%local_nCO = nCO(icell)
      ! TVA drift of every species in this cell, for the grain-grain collisions
      dust_helper%has_drift = .false.
      if (allocated(tva_wdrift_batch) .and. rtz_equilibrium_test <= 0) then
         if (.not. allocated(dust_helper%w_drift)) allocate(dust_helper%w_drift(1:ntva,1:ndim))
         dust_helper%w_drift = tva_wdrift_batch(icell,1:ntva,1:ndim)
         dust_helper%has_drift = .true.
      end if
      if (ndust_processes .gt. 0 .or. npah_processes .gt. 0) then
#ifdef DEBUG
         if (rtz_equilibrium_test.gt.0) then
            call cpu_time(t_sub_start)
         end if
#endif
         
#ifdef RTZ_ONE_CELL_TEST
         write(*,"(A14)") 'before update:'
         write(*,"(A11, *(X, 1PE22.15))") 'rho_dust:', dust_helper%rho_dust
         write(*,"(A11, *(X, 1PE22.15))") ' rho_pah:', dust_helper%rho_pah
         write(*,"(A11, *(X, 1PE22.15))") 'n(C):', nElement_dep(6)
#endif

         call compute_dust_update(dust_helper,nElement_dep,dXion,ddt(icell)&
#ifdef RT
                                 ,dNp&
#endif
                                 ,step_ok=dust_step_ok, dUU=dUU)

#ifdef RTZ_ONE_CELL_TEST
         write(*,"(A14)") ' after update:'
         write(*,"(A11, *(X, 1PE22.15))") 'rho_dust:', dust_helper%rho_dust
         write(*,"(A11, *(X, 1PE22.15))") ' rho_pah:', dust_helper%rho_pah
         write(*,"(A11, *(X, 1PE22.15))") 'n(C):', nElement_dep(6)
#endif

#ifdef DEBUG
         if (rtz_equilibrium_test.gt.0) then
            call cpu_time(t_sub_end)
            t_dust_update = t_dust_update + (t_sub_end - t_sub_start)
         end if
#endif
      else
         dust_step_ok = .true.
         dUU = 0d0
      end if

      ! Scale dUU from a raw fractional change (returned by compute_dust_update in
      ! dust_interface.f90) to the RTZ convergence metric (divided by x_FRAC).
      dUU = dUU * one_over_x_FRAC
      fracMax = max(fracMax, dUU)

#ifdef RTZ_ONE_CELL_TEST
      write(*,*) "from dust part,"
      write(*,"(A11, X, 1PE22.15)") "fracMax:", fracMax
      write(*,"(A11, X, 1PE22.15)") "dt_rec:", 0.9d0 * ddt(icell) / ((0.07d0 + fracMax)**0.3d0)
#endif

      if ((.not. dust_step_ok).or.(dUU>1.0d0)) then
#ifdef DEBUG
         if (rtz_equilibrium_test.gt.0) then
            call cpu_time(t_now)
            t_dust = t_dust + (t_now - t_last)
         end if
#endif
         dt_rec = 0.5d0 * ddt(icell)
         code = 10

         ! main reason why dust_step_ok becomes .false.
         ! is the nElement_dep becoming negative by too much of dust formation...
         ! we don't need compute_dust_update to return indices
         ! check negative ones here and count on loopCodes10
         if (.not. lc_detail_inited) then
            loopCodes08(:,1:nslot) = 0; loopCodes09(:,1:nslot) = 0; loopCodes10(:,0:nslot) = 0
            lc_detail_inited = .true.
         end if
         do loopCode_idx1=1,n_elements
            if (elements(loopCode_idx1)%atomic_number > 0) then

               if (nElement_dep(loopCode_idx1) < 0.0) then
                  loopCodes10(loopCode_idx1, 0) = loopCodes10(loopCode_idx1, 0) + 1
               end if

               do loopCode_idx2=1,elements(loopCode_idx1)%n_ions
                  if (dXion(loopCode_idx1,loopCode_idx2) < 0.0) then
                     loopCodes10(loopCode_idx1, loopCode_idx2) = loopCodes10(loopCode_idx1, loopCode_idx2) + 1
                  end if
               end do

               end if
         end do
         ! dust_step_ok=.false. means the anninos solver detected a negative species
         ! density after the full RTZ dt.  RTZ will reduce dt and retry this cell.
         ! The proposed (bad) dust state is discarded; rho_dust/rho_pah are unchanged.

         ! if the trial solution is not negative but does not satisfy 10% rule,
         ! that will only count up loopCodes, not loopCodes10

         ! print some before return
         if (loopcnt>=loopcnt_limit .and. rtz_equilibrium_test<0) then
            write(*,*) 'This is raised in `rtz_cool_step`'
            write(*,*) 'icell:', icell
            write(*,*) ' code:', code
            write(*,*) '-> from dust update'
            
            write(*,*) 'rho_dust:', rho_dust(i,1:ndust)
            write(*,*) 'drho_dust :', drho_dust(1:ndust)
            ! write(*,*) ':', 
         end if
         
         RETURN
      end if
      ! Propagate changes in nElement_dep to dnElement
      dnElement = nElement_dep
      if (ndust > 0) drho_dust(:) = dust_helper%rho_dust
      if (npah  > 0) drho_pah(:)  = dust_helper%rho_pah
      ! Get the new free electron fraction
      ne = getNe(dXion, nElement_dep(:))
      ! Get the new mean molecular weight
#ifdef CO
      mu = getMu_RTZ(ne, nElement_dep, dXion, isH2_rtz, dCO) * mu_dust_fac
#else
      mu = getMu_RTZ(ne, nElement_dep, dXion, isH2_rtz) * mu_dust_fac
#endif

      ! Check that we are correctly conserving total mass
      rho_total_check = 0.d0
      do iElement = 1,n_elements
         if (elements(iElement)%atomic_number > 0) then
            rho_total_check = rho_total_check + dnElement(iElement) * elements(iElement)%atomic_mass_g
         end if
      end do
      if (ndust > 0) rho_total_check = rho_total_check + sum(drho_dust(:))
      if (npah  > 0) rho_total_check = rho_total_check + sum(drho_pah(:))
      if (ABS(rho_total_check - rho) / rho > 1.d-6) then
         write(*,*) "ERROR: Mass conservation violated in dust update"
         write(*,*) "       rho_total_check = ", rho_total_check
         write(*,*) "       rho               = ", rho
         call clean_stop
      end if


#ifdef DEBUG
      if (rtz_equilibrium_test.gt.0) then
         call cpu_time(t_now)
         t_dust = t_dust + (t_now - t_last)
         t_last = t_now
      end if
#endif
#endif
      !/////////////////////////////////////////
      !//           UPDATE MOLECULES          //
      !/////////////////////////////////////////
      dUU = 0.d0
      alpha_H2_loc = 0.d0
      beta_H2_loc = 0.d0
      cr_H2 = 0.d0
      de_H2 = 0.d0
      if (isH2_rtz .and. .not. use_ros2_core) then
         xH2_loc = dXion(1,3) / 2.d0 ! Note that we actually store 2 * xH2

         !! Creation !!

         ! Contains formation on dust and via the primordial channel
#ifdef CALIMA
         if (H2ondust) then
            alpha_H2_loc = alpha_H2(TK, 0d0, xe, H2_cosmic_ray_ionization_rate, &
                           advected_G0*trans_dust + UV_background_G0*bg_dust, dXion(1,1), dXion(1,2), nElement_dep(1)) 
            alpha_H2_loc = alpha_H2_loc + dust_helper%H2_formation_rate * dXion(1,1) * nElement_dep(1)
         else
            alpha_H2_loc = alpha_H2(TK, dust_to_gas_mass_ratio_over_mw, xe, H2_cosmic_ray_ionization_rate, &
                           advected_G0*trans_dust + UV_background_G0*bg_dust, dXion(1,1), dXion(1,2), nElement_dep(1))
         end if
#else 
         alpha_H2_loc = alpha_H2(TK, dust_to_gas_mass_ratio_over_mw, xe, H2_cosmic_ray_ionization_rate, &
                           advected_G0*trans_dust + UV_background_G0*bg_dust, dXion(1,1), dXion(1,2), nElement_dep(1)) 
#endif
         cr_H2 = cr_H2 + alpha_H2_loc

         !! Destruction !!

         ! Collisional dissociation
         if (rtz_include_collisional_ionization) then
            if (elements(2)%atomic_number.gt.0) then
               beta_H2_loc = beta_H2(TK, nElement_dep(1), dXion(1,1), xH2_loc, &
                             (dXion(2,1)*nElement_dep(2))/max(nElement_dep(1), 1.d-30), ne, &
                             dXion(1,1)*nElement_dep(1), xH2_loc*nElement_dep(1), dXion(2,1)*nElement_dep(2))
            else
               beta_H2_loc = beta_H2(TK, nElement_dep(1), dXion(1,1), xH2_loc, 0.d0, ne, &
                             dXion(1,1)*nElement_dep(1), xH2_loc*nElement_dep(1), 0.d0)
            end if
            de_H2 = de_H2 + beta_H2_loc
         end if

         ! Photodissociation (mode 3: apply H2 shielding so equilibrium is self-consistent)
         if (rtz_include_photoionization) then
            if (rtz_equilibrium_test .eq. 3) then
               de_H2 = de_H2 + (UV_background_G0 / G0_draine * 5.68d-11 * f_shd)
            else
               de_H2 = de_H2 + (UV_background_G0 / G0_draine * 5.68d-11)
            end if
         end if

         ! Cosmic ray destruction
         if (rtz_include_cosmic_ray_ionization) then 
            de_H2 = de_H2 + H2_cosmic_ray_ionization_rate
         end if

#ifdef RT
         ! Photodissociation from the local radiation field
         if (rtz_include_photoionization.and.rt_advect) then
            do igroup=1,nGroups
               if (isLW(igroup).eq.1) then
                  de_H2 = de_H2 + signc(igroup,1,3) * dNp(igroup) * f_shd
               else
                  de_H2 = de_H2 + signc(igroup,1,3) * dNp(igroup)
               end if  
            end do
         end if
#endif

         ! Update xH2 and store in dXion
         if (de_H2 * ddt(icell) < 1.d-6) then
            xH2_loc = (xH2_loc + cr_H2 * ddt(icell)) / (1.d0 + de_H2 * ddt(icell))
         else
            xH2_loc_eq = cr_H2 / de_H2
            xH2_loc = xH2_loc_eq + (xH2_loc - xH2_loc_eq) * exp(-de_H2*ddt(icell))
         end if
         dXion(1,3) = 2.d0 * min(max(xH2_loc,x_MIN),0.5d0)

         ! Check for convergence
         if (xion(1,3,icell).gt.1.d-10) then 
            dUU = ABS((dXion(1,3)-xion(1,3,icell))/(xion(1,3,icell)+x_FM))
            dUU = dUU * one_over_x_FRAC
            fracMax=MAX(fracMax,dUU)
            if(dUU .gt. 1.d0) then
               ! write(*,*) "Broken H2", TK, dXion(1,3), xion(1,3,icell), ABS((dXion(1,3)-xion(1,3,icell))/(xion(1,3,icell)+x_FM))
               dt_rec = 0.9d0 * ddt(icell) / sqrt(2.d0+fracMax)
               dt_rec = min(dt_rec,0.5d0*ddt(icell))
#ifdef DEBUG
               if (rtz_equilibrium_test.gt.0) then
                  call cpu_time(t_now)
                  t_mol = t_mol + (t_now - t_last)
               end if
#endif
               code=6

               ! print some before return
               if (loopcnt>=loopcnt_limit .and. rtz_equilibrium_test<0) then
                  write(*,*) 'This is raised in `rtz_cool_step`'
                  write(*,*) 'icell:', icell
                  write(*,*) ' code:', code
                  write(*,*) '-> from H2 update'
                  
                  write(*,*) '   xion:', xion(1,3,i)
                  write(*,*) '  dXion:', dXion(1,3)
                  write(*,*) 'xH2_loc:', xH2_loc
                  write(*,*) '  cr_H2:', cr_H2
                  write(*,*) '  de_H2:', de_H2
                  ! write(*,*) ':', 
               end if
               
               RETURN
            end if
         end if

         ! Update mu and T
#ifdef CO
         mu = getMu_RTZ(ne, nElement_dep, dXion, isH2_rtz, dCO) * mu_dust_fac
#else
         mu = getMu_RTZ(ne, nElement_dep, dXion, isH2_rtz) * mu_dust_fac
#endif
         TK = dT2 * mu  
         if(rt_isTconst) TK=rt_Tconst                         ! Force constant T 
      end if

      if ((nElement_dep(6) + nCO(icell))/nElement_dep(1).gt.1d-10 .or. &
         (nElement_dep(8) + nCO(icell))/nElement_dep(1).gt.1d-10) then
        update_COspecies = .true.
      else
        update_COspecies = .false.
      end if
#ifdef CO
      cr_CO = 0.d0
      de_CO = 0.d0
      f_CO_Cp = 0.d0
      co_implicit = .false.
      if (isCO_rtz) then
         if (update_COspecies) then
            ! CO is updated with C0 and C+ in the carbon ion update below (co_implicit); here its
            ! formation rate per C+ [s-1] (Nelson & Langer 1997) and its destruction rate [s-1]
            n_OI  = nElement_dep(8) * dXion(8,1)
            n_H2  = 0.5d0 * nElement_dep(1) * dXion(1,3)
            cr_CO = alpha_CO(advected_G0*trans_dust + UV_background_G0*bg_dust, H2_cosmic_ray_ionization_rate, 1d0, n_H2, n_OI)
            de_CO = beta_CO(advected_G0*f_shd_CO + UV_background_G0*bg_CO, H2_cosmic_ray_ionization_rate)
            ! the share of the destruction that gives C+: the cosmic-ray term, for He+ + CO -> C+ + O + He,
            ! the main channel in shielded gas (Gong+17); the FUV photodissociation gives C + O
            f_CO_Cp = beta_CO(0d0, H2_cosmic_ray_ionization_rate) / de_CO
            co_implicit = .true.
         end if
      end if
#endif

#ifdef DEBUG
      if (rtz_equilibrium_test.gt.0) then
         call cpu_time(t_now)
         t_mol = t_mol + (t_now - t_last)
         t_last = t_now
      end if
#endif
      !/////////////////////////////////////////
      !//       UPDATE IONIZATION STATES      //
      !/////////////////////////////////////////

      ! Get the effective dust number density
      dust_effective_number_density = nElement_dep(1) * dust_to_gas_mass_ratio_over_mw
      ! dust_ion_recombination (CALIMA, checked against charging_model at start-up): X+ -> X on the
      ! grains from the WDB06 charge balance (all ten elements, dust bins only, dust_helper%rec_ion_rate)
      ! in place of the fit; the higher ions keep the fit

      ! Coupled H/He solve (rtz_hhe_implicit). Each stage obeys its own balance,
      !    dx_k/dt = I_{k-1} x_{k-1} + R_{k+1} x_{k+1} - (I_k + R_k + L_k) x_k + S_k,
      ! so a trace stage (He I next to a massive star) is solved for, not left as 1 - ions. H and He are coupled
      ! through n_e and the H-He charge exchange and iterated together; the metals follow with the new n_e.
      if (rtz_hhe_implicit .and. .not. use_ros2_core) then
         x_hhe = 0d0
         x_hhe(1,1:2) = dXion(1,1:2); x_hhe(2,1:3) = dXion(2,1:3)
         x_hhe_start = x_hhe
         he_on = nElement_dep(2) >= 1d-10 * nElement_dep(1)   ! He is skipped where absent, as the metals are
         ne_metals = max(getNe(dXion, nElement_dep(:)) - nElement_dep(1)*dXion(1,2) &
                     - nElement_dep(2)*(dXion(2,2)+2d0*dXion(2,3)), 0d0)
         ne_hhe = hhe_ne(ne_metals, nElement_dep(1), nElement_dep(2), x_hhe)
         G_dustrec = advected_G0*trans_dust + UV_background_G0*bg_dust
         ! the rates that depend neither on n_e nor on the H/He fractions, once per substep
         Ifix_hhe = 0d0; Rgrain_hhe = 0d0; ct_ion_hhe = 0d0; ct_rec_hhe = 0d0
         do el_h = 1, 2
            ns_h = elements(el_h)%n_ions
            do st_h = 1, ns_h
               if (st_h < ns_h) then
                  if (cion_T(st_h,el_h) /= TK) then
                     cion_rate(st_h,el_h) = collisional_ionization(TK, st_h, el_h); cion_T(st_h,el_h) = TK
                  end if
                  if (rec_T(st_h+1,el_h) /= TK) then
                     rec_rate(st_h+1,el_h) = recombination(TK, st_h+1, el_h); rec_T(st_h+1,el_h) = TK
                  end if
                  if (rtz_include_HM12_UVB) Ifix_hhe(el_h,st_h) = Ifix_hhe(el_h,st_h) + HM12_UVB_z(el_h,st_h,1) * ss_factor
                  if (rtz_include_photoionization .and. st_h == 1) Ifix_hhe(el_h,st_h) = Ifix_hhe(el_h,st_h) &
                     + UV_background_G0 * bg_dust * elements(el_h)%G0_photo_rate
                  if (rtz_include_cosmic_ray_ionization) then
                     Ifix_hhe(el_h,st_h) = Ifix_hhe(el_h,st_h) &
                        + cosmic_ray_ionization_rates(el_h,st_h) * total_cosmic_ray_ionization_rate
                     if (st_h == 1) Ifix_hhe(el_h,st_h) = Ifix_hhe(el_h,st_h) &
                        + cosmic_ray_ionization_rates_induced_UV(el_h) * cosmic_ray_scale_factor
                  end if
#ifdef RT
                  if (rtz_include_photoionization .and. rt_advect) then
                     Ifix_hhe(el_h,st_h) = Ifix_hhe(el_h,st_h) + SUM(signc(:,el_h,st_h)*dNp)
                     if (el_h == 1 .and. st_h == 1) Ifix_hhe(el_h,st_h) = Ifix_hhe(el_h,st_h) + ots_Hrate
                  end if
#endif
               end if
               if (st_h > 1 .and. rtz_include_dust_recombination) then
#ifdef CALIMA
                  if (dust_ion_recombination .and. st_h == 2) then
                     Rgrain_hhe(el_h,st_h) = dust_helper%rec_ion_rate(el_h)
                  else
                     Rgrain_hhe(el_h,st_h) = dust_recombination(st_h, el_h, TK, G_dustrec, ne) * dust_effective_number_density
                  end if
#else
                  Rgrain_hhe(el_h,st_h) = dust_recombination(st_h, el_h, TK, G_dustrec, ne) * dust_effective_number_density
#endif
               end if
            end do
         end do
         has_ct_hhe = .false.
         TK_hhe = TK
         if (rtz_include_charge_exchange) then
            has_ct_hhe = .true.
            do i_act = 1, n_active
               oel_h = active_elements(i_act)
               if (oel_h < 2) cycle
               do ost_h = 1, elements(oel_h)%n_ions
                  ct_ion_hhe(ost_h,oel_h) = charge_transfer_ionization(ost_h, oel_h, TK)
                  ct_rec_hhe(ost_h,oel_h) = charge_transfer_recombination(ost_h, oel_h, TK)
               end do
            end do
         end if
         ! rtz_hhe_nsub sub-steps with the rates frozen; in each, passes alternate H (with the latest He and n_e)
         ! and He (with the latest H and n_e) until every fraction and n_e change by < 1e-8
         h_sub = ddt(icell)/max(rtz_hhe_nsub, 1)
         do isub_hhe = 1, max(rtz_hhe_nsub, 1)
            if (isub_hhe > 1) x_hhe_start = x_hhe
            hhe_converged = .false.
            do it_hhe = 1, 50
               x_hhe_prev = x_hhe; ne_prev = ne_hhe
               ! H I, H II
               Ik = 0d0; Rk = 0d0; Lk = 0d0; Sk = 0d0
               Ik(1) = Ifix_hhe(1,1)
               if (rtz_include_collisional_ionization) Ik(1) = Ik(1) + cion_rate(1,1) * ne_hhe
               Rk(2) = (rec_rate(2,1) + ots_dH) * ne_hhe + Rgrain_hhe(1,2)
               if (rtz_include_charge_exchange) then
                  ! X^+ + H -> X + H+ ionises H; X + H+ -> X^+ + H recombines it
                  do i_act = 1, n_active
                     oel_h = active_elements(i_act)
                     if (oel_h < 2) cycle
                     do ost_h = 1, elements(oel_h)%n_ions
                        if (oel_h == 2) then
                           Ik(1) = Ik(1) + ct_rec_hhe(ost_h,oel_h) * nElement_dep(2) * x_hhe(2,ost_h)
                           Rk(2) = Rk(2) + ct_ion_hhe(ost_h,oel_h) * nElement_dep(2) * x_hhe(2,ost_h)
                        else
                           Ik(1) = Ik(1) + ct_rec_hhe(ost_h,oel_h) * nElement_dep(oel_h) * dXion(oel_h,ost_h)
                           Rk(2) = Rk(2) + ct_ion_hhe(ost_h,oel_h) * nElement_dep(oel_h) * dXion(oel_h,ost_h)
                        end if
                     end do
                  end do
               end if
               x_H_atomic = 1d0
               if (isH2_rtz .and. .not. use_ros2_core) then   ! H2 formation is a sink of H I, its destruction a source
                  Lk(1) = 2.0d0 * alpha_H2_loc / (x_hhe_start(1,1) + 1d-40)
                  Sk(1) = de_H2 * dXion(1,3)
                  x_H_atomic = 1d0 - dXion(1,3)
               end if
               call rtz_hhe_solve(2, h_sub, Ik, Rk, Lk, Sk, x_hhe_start(1,:), x_H_atomic, x_row)
               x_hhe(1,:) = x_row
               ne_hhe = hhe_ne(ne_metals, nElement_dep(1), nElement_dep(2), x_hhe)
               ! He I, He II, He III
               if (he_on) then
                  nHI_hhe = nElement_dep(1) * x_hhe(1,1); nHII_hhe = nElement_dep(1) * x_hhe(1,2)
                  Ik = 0d0; Rk = 0d0; Lk = 0d0; Sk = 0d0
                  Ik(1:2) = Ifix_hhe(2,1:2)
                  if (rtz_include_collisional_ionization) Ik(1:2) = Ik(1:2) + cion_rate(1:2,2) * ne_hhe
                  Rk(2) = (rec_rate(2,2) + ots_dHe) * ne_hhe + Rgrain_hhe(2,2)
                  Rk(3) = rec_rate(3,2) * ne_hhe + Rgrain_hhe(2,3)
                  if (rtz_include_charge_exchange) then
                     Ik(1:2) = Ik(1:2) + ct_ion_hhe(1:2,2) * nHII_hhe
                     Rk(2:3) = Rk(2:3) + ct_rec_hhe(2:3,2) * nHI_hhe
                  end if
                  call rtz_hhe_solve(3, h_sub, Ik, Rk, Lk, Sk, x_hhe_start(2,:), 1d0, x_row)
                  x_hhe(2,:) = x_row
                  ne_hhe = hhe_ne(ne_metals, nElement_dep(1), nElement_dep(2), x_hhe)
               end if
               conv_hhe = abs(ne_hhe - ne_prev) / max(ne_hhe, 1d-30)
               do el_h = 1, merge(2, 1, he_on)
                  do st_h = 1, elements(el_h)%n_ions
                     conv_hhe = max(conv_hhe, abs(x_hhe(el_h,st_h) - x_hhe_prev(el_h,st_h)) / max(x_hhe(el_h,st_h), 1d-12))
                  end do
               end do
               if (conv_hhe < 1d-8) then
                  hhe_converged = .true.
                  exit
               end if
            end do
            if (.not. hhe_converged) exit
         end do
         if (.not. hhe_converged) then   ! not converged in 50 passes: retry with half the substep
            dt_rec = 0.5d0 * ddt(icell)
            code = 8
            RETURN
         end if
         dXion(1,1:2) = max(x_hhe(1,1:2), x_MIN); dXion(2,1:3) = max(x_hhe(2,1:3), x_MIN)
         ne = getNe(dXion, nElement_dep(:))
         xe = ne / nElement_dep(1)
         phi_s = secondary_cr_rates(xe)
         total_cosmic_ray_ionization_rate = primary_cosmic_ray_ionization_rate * (1.d0 + phi_s)
#ifdef CO
         mu = getMu_RTZ(ne, nElement_dep, dXion, isH2_rtz, dCO) * mu_dust_fac
#else
         mu = getMu_RTZ(ne, nElement_dep, dXion, isH2_rtz) * mu_dust_fac
#endif
         TK = dT2 * mu
         if (rt_isTconst) TK = rt_Tconst
         ! the substep's 10% rule on every H and He stage, the neutrals included (they are now as accurate as
         ! the ions), and on n_e
         do el_h = 1, merge(2, 1, he_on)
            do st_h = 1, elements(el_h)%n_ions
               if (xion(el_h,st_h,icell) > 1.d-10) then
                  dUU = ABS((dXion(el_h,st_h)-xion(el_h,st_h,icell))/(xion(el_h,st_h,icell)+x_FM)) * one_over_x_FRAC
                  fracMax = MAX(fracMax,dUU)
                  if (dUU .gt. 1.) then
                     dt_rec = 0.9d0 * ddt(icell) / sqrt(2.d0+fracMax)
                     dt_rec = min(dt_rec,0.5d0*ddt(icell))
                     code = 8
                     if (.not. lc_detail_inited) then
                        loopCodes08(:,1:nslot) = 0; loopCodes09(:,1:nslot) = 0; loopCodes10(:,0:nslot) = 0
                        lc_detail_inited = .true.
                     end if
                     loopCodes08(el_h,st_h) = loopCodes08(el_h,st_h) + 1
                     RETURN
                  end if
               end if
            end do
         end do
         if (neInit.gt.1.d-10) then
            dUU = ABS((ne-neInit)) / (neInit+x_FM) * one_over_x_FRAC
            fracMax = MAX(fracMax,dUU)
            if (dUU .gt. 1.) then
               dt_rec = 0.9d0 * ddt(icell) / sqrt(2.d0+fracMax)
               dt_rec = min(dt_rec,0.5d0*ddt(icell))
               code = 9
               RETURN
            end if
         end if
      end if

      if (.not. rtz_hhe_implicit) has_ct_hhe = .false.
      ! Loop over all elements
      inv_nH_ion = 1.d0 / nElement_dep(1)                    ! for x_e after each ion update
      do i_act = 1, n_active
         iElement = active_elements(i_act)
         if (elements(iElement)%atomic_number > 0) then
            if ((rtz_hhe_implicit .or. use_ros2_core) .and. iElement <= 2) cycle   ! solved above
            if (iElement /= 6 .and. iElement /= 8) then
               if (nElement_dep(iElement)/nElement_dep(1) .lt. 1d-10) then
                  cycle
               end if
            else if (.not. update_COspecies) then
               cycle
            end if
            ! Get the atomic number
            atomic_number = elements(iElement)%atomic_number

            ! Get the number of ions
            n_ions = elements(iElement)%n_ions

            ! Stage 3: 2nd-order positive conservative L-stable tridiagonal ROS2 for metals
            ! (Carbon with active CO stays on the exact implicit C0/C+/CO block below)
            skip_co_carbon = .false.
#ifdef CO
            if (iElement == 6 .and. isCO_rtz .and. co_implicit) skip_co_carbon = .true.
#endif
            if (use_ros2_core .and. iElement >= 3 .and. .not. skip_co_carbon) then
               I_met(1:n_ions) = 0.d0
               R_met(1:n_ions) = 0.d0
               x0_met(1:n_ions) = dXion(iElement, 1:n_ions)
               HI_number_density  = dXion(1, 1) * nElement_dep(1)
               HII_number_density = dXion(1, 2) * nElement_dep(1)
               do iIon = 1, n_ions
                  if (iIon < n_ions) then
                     if (rtz_include_collisional_ionization) then
                        if (cion_T(iIon, iElement) /= TK) then
                           cion_rate(iIon, iElement) = collisional_ionization(TK, iIon, iElement)
                           cion_T(iIon, iElement) = TK
                        end if
                        I_met(iIon) = I_met(iIon) + cion_rate(iIon, iElement) * ne
                     end if
                     if (rtz_include_HM12_UVB) then
                        I_met(iIon) = I_met(iIon) + HM12_UVB_z(iElement, iIon, 1) * ss_factor
                     end if
                     if (rtz_include_photoionization .and. iIon == 1) then
                        I_met(iIon) = I_met(iIon) + UV_background_G0 * bg_dust * elements(iElement)%G0_photo_rate
                     end if
                     if (rtz_include_cosmic_ray_ionization) then
                        I_met(iIon) = I_met(iIon) + cosmic_ray_ionization_rates(iElement, iIon) * total_cosmic_ray_ionization_rate
                        if (iIon == 1) I_met(iIon) = I_met(iIon) + cosmic_ray_ionization_rates_induced_UV(iElement) * cosmic_ray_scale_factor
                     end if
#ifdef RT
                     if (rtz_include_photoionization .and. rt_advect) then
                        do igroup = 1, nGroups
                           I_met(iIon) = I_met(iIon) + signc(igroup, iElement, iIon) * dNp(igroup) &
                                       * merge(trans_dust, 1.d0, group_egy(igroup) < 13.6d0)
                        end do
                     end if
#endif
                     if (rtz_include_charge_exchange) then
                        if (has_ct_hhe .and. TK == TK_hhe) then
                           I_met(iIon) = I_met(iIon) + ct_ion_hhe(iIon, iElement) * HII_number_density
                        else
                           I_met(iIon) = I_met(iIon) + charge_transfer_ionization(iIon, iElement, TK) * HII_number_density
                        end if
                     end if
                  end if
                  if (iIon > 1) then
                     if (rec_T(iIon, iElement) /= TK) then
                        rec_rate(iIon, iElement) = recombination(TK, iIon, iElement)
                        rec_T(iIon, iElement) = TK
                     end if
                     R_met(iIon) = R_met(iIon) + rec_rate(iIon, iElement) * ne
                     if (rtz_include_dust_recombination) then
                        if (dust_ion_recombination .and. iIon == 2) then
#ifdef CALIMA
                           R_met(iIon) = R_met(iIon) + dust_helper%rec_ion_rate(iElement)
#endif
                        else if (dust_effective_number_density > 0.d0) then
                           R_met(iIon) = R_met(iIon) + dust_recombination(iIon, iElement, TK, &
                                         advected_G0*trans_dust + UV_background_G0*bg_dust, ne) * dust_effective_number_density
                        end if
                     end if
                     if (rtz_include_charge_exchange) then
                        if (has_ct_hhe .and. TK == TK_hhe) then
                           R_met(iIon) = R_met(iIon) + ct_rec_hhe(iIon, iElement) * HI_number_density
                        else
                           R_met(iIon) = R_met(iIon) + charge_transfer_recombination(iIon, iElement, TK) * HI_number_density
                        end if
                     end if
                  end if
               end do

               call rtz_tridiag_ros2(n_ions, ddt(icell), rtz_ros2_gamma, I_met(1:n_ions), R_met(1:n_ions), &
                                     x0_met(1:n_ions), xnew_met(1:n_ions), err_met(1:n_ions), min_met_raw)
               atol_met(1:n_ions) = x_FM
               err_m_norm = rtz_wrms_norm(n_ions, err_met(1:n_ions), x0_met(1:n_ions), xnew_met(1:n_ions), &
                                          rtz_ode_rtol, atol_met(1:n_ions))
               if (min_met_raw < -x_FM) err_m_norm = max(err_m_norm, 4.d0)
               ros2_E_cur = max(ros2_E_cur, err_m_norm)
               if (err_m_norm > 1.d0 .or. .not. (err_m_norm == err_m_norm)) then
                  dt_ok = .false.
                  code = 8
                  dt_rec = rtz_pi_step_reject(ddt(icell), ros2_E_cur)
                  if (.not. lc_detail_inited) then
                     loopCodes08(:,1:nslot) = 0; loopCodes09(:,1:nslot) = 0; loopCodes10(:,0:nslot) = 0
                     lc_detail_inited = .true.
                  end if
                  loopCodes08(iElement, 1) = loopCodes08(iElement, 1) + 1
                  RETURN
               end if
               dXion(iElement, 1:n_ions) = min(max(xnew_met(1:n_ions), x_MIN), 1.d0)
               dXion(iElement, 1:n_ions) = dXion(iElement, 1:n_ions) / sum(dXion(iElement, 1:n_ions))
               ne = getNe(dXion, nElement_dep(:))
               xe = ne * inv_nH_ion
               phi_s = (1.d0 - xe * (1.d0 / 1.2d0)) * (0.670d0 / (1.d0 + 20.d0 * xe))
               total_cosmic_ray_ionization_rate = primary_cosmic_ray_ionization_rate * (1.d0 + phi_s)
               H2_cosmic_ray_ionization_rate = 2.d0 * primary_cosmic_ray_ionization_rate * (1.d0 + phi_s)
               cosmic_ray_scale_factor = (H2_cosmic_ray_ionization_rate / 1.d-16) * merge(min(max(dXion(1,3), 0.d0), 1.d0), 0.d0, isH2_rtz)
               cycle
            end if

            ! Loop over the ions and get the relevant rates (rows 1..n_ions, rates 1..3 are the
            ! ones used: zeroing all 27 x 10 for every element was ~2% of a slab run)
            saved_rates(1:n_ions,1:3) = 0.d0
            ! ne is summed again at this element's first update (it catches up the renormalisation of
            ! the previous element, and the CO chemistry before the first), then follows its updates
            ne_sync = .true.

            ! Initialize collisional ionization before the loop
            ! recombination rates are 0 for ground state
            if (cion_T(1,iElement) /= TK) then
               cion_rate(1,iElement) = collisional_ionization(TK, 1, iElement)
               cion_T(1,iElement) = TK
            end if
            saved_rates(1,2) = cion_rate(1,iElement)

            ! Compute the Auger yields
            !  if (rtz_include_auger_ionization) then 
            !     call get_auger_yields(iElement,n_ions,group_egy,auger_yields)
            !  end if

            ! Loop over the number of ions
            ph_prev = 0d0
            do iIon = 1,n_ions
               ! Make sure we have the rates of all next ions
               ! previous ions are already computed
               if (iIon.lt.n_ions) then
                  if (rec_T(iIon+1,iElement) /= TK) then
                     rec_rate(iIon+1,iElement) = recombination(TK, iIon+1, iElement)
                     rec_T(iIon+1,iElement) = TK
                  end if
                  saved_rates(iIon+1,1) = rec_rate(iIon+1,iElement)
                  ! OTSA: the He I ground-state photons H0 (or dust) takes do not re-ionize He0
                  if (iElement == 2 .and. iIon == 1) saved_rates(2,1) = saved_rates(2,1) + ots_dHe
                  ! OTSA with dust: the share of H's own ground-state photons the grains take
                  if (iElement == 1 .and. iIon == 1) saved_rates(2,1) = saved_rates(2,1) + ots_dH
                  if (iIon.lt.n_ions-1) then
                     if (cion_T(iIon+1,iElement) /= TK) then
                        cion_rate(iIon+1,iElement) = collisional_ionization(TK, iIon+1, iElement)
                        cion_T(iIon+1,iElement) = TK
                     end if
                     saved_rates(iIon+1,2) = cion_rate(iIon+1,iElement)
                  end if
                  ! the WD01b fit depends on G0 sqrt(T)/ne: the local field as well as the background
                  ! (at the background alone every grain is as in the dark, with its largest rate);
                  ! the local field through the dust inside the cell, as for the H2
                  if (rtz_include_dust_recombination .and. dust_effective_number_density > 0.d0 .and. .not. (dust_ion_recombination .and. iIon == 1)) &
                     saved_rates(iIon+1,3) = dust_recombination(iIon+1, iElement, TK, advected_G0*trans_dust + UV_background_G0*bg_dust, ne)
               end if

               ! Initialize the change to zero
               dUU = 0.d0

               ! The less ionized state of the creation terms (H and He: see the implicit form before the update)
               x_low = 0d0
               if (iIon > 1) then
                  x_low = dXion(iElement,iIon-1)
               end if
               !/////////////////////////
               !//       Creation      //
               !/////////////////////////
               cr = 0.d0
               crl = 0.d0     ! the creation rate coefficients of the less ionized state (times x_low below)
               ! Account for molecular hydrogen
               if (iElement.eq.1 .and. iIon.eq.1 .and. isH2_rtz) then
                  ! Note: no factor of 2 needed since is 2*xH2
                  cr = cr + (de_H2 * dXion(1,3))
               end if

               ! Recombination of the more excited ionization state
               if (iIon.lt.n_ions) then  
                  !  cr = cr + (recombination(TK, iIon+1, iElement) * ne * dXion(iElement,iIon+1))
                  cr = cr + (saved_rates(iIon+1,1) * ne * dXion(iElement,iIon+1))
               end if

               ! Collisional ionization of the less excited state
               if (rtz_include_collisional_ionization) then
                  if (iIon.gt.1) then 
                     ! cr = cr + (collisional_ionization(TK, iIon-1, iElement) * ne * dXion(iElement,iIon-1))
                     crl = crl + (saved_rates(iIon-1,2) * ne)
                  end if
               end if

               ! UVB Photoionization of the less excited state
               if (rtz_include_HM12_UVB) then 
                  if (iIon.gt.1) then 
                     crl = crl + (HM12_UVB_z(iElement,iIon-1,1) * ss_factor)
                  end if
               end if

               ! Photoionization by sub-ionizing ISRF --> only impacts lowest ionization states
               if (rtz_include_photoionization) then 
                  if (iIon.eq.2) then 
                     crl = crl + (UV_background_G0 * bg_dust * elements(iElement)%G0_photo_rate)
                  end if
               end if

               ! Cosmic ray ionization of the less excited state
               if (rtz_include_cosmic_ray_ionization) then 
                  if (iIon > 1) then 
                     crl = crl + (cosmic_ray_ionization_rates(iElement,iIon-1) * total_cosmic_ray_ionization_rate)
                  end if
               end if

               ! Cosmic ray ionization of the less excited state from induced UV
               if (rtz_include_cosmic_ray_ionization) then 
                  if (iIon.eq.2) then 
                     crl = crl + (cosmic_ray_ionization_rates_induced_UV(iElement) * cosmic_ray_scale_factor)
                  end if
               end if

               ! Recombination on dust from the more excited state
               if (rtz_include_dust_recombination) then 
                  if (dust_ion_recombination .and. iIon == 1) then
#ifdef CALIMA
                     if (n_ions > 1) cr = cr + dust_helper%rec_ion_rate(iElement) * dXion(iElement,2)
#endif
                  else if (iIon.lt.n_ions) then 
                     ! cr = cr + (dust_recombination(iIon+1, iElement, TK, UV_background_G0, ne) * dust_effective_number_density * dXion(iElement,iIon+1))
                     cr = cr + (saved_rates(iIon+1,3) * dust_effective_number_density * dXion(iElement,iIon+1))
                  end if
               end if

#ifdef RT
               ! Photoionization of less excited state from the local radiation field
               if (rtz_include_photoionization.and.rt_advect) then
                  if (iIon .gt. 1) then 
                     !  if (rtz_include_auger_ionization .and. iElement.gt.2) then 
                     !     do igroup=1,nGroups ! Loop over groups
                     !        do i_a = iIon-1,1,-1 ! Loop over lesser ions
                     !           if (iIon - i_a .le. 10) then 
                     !              loc_auger_prob = auger_yields(i_a,iIon - i_a,igroup)
                     !              cr = cr + (dXion(iElement,iIon-1) * signc(igroup,iElement,iIon-1)*dNp(igroup)) * loc_auger_prob
                     !           end if
                     !        end do ! End loop over lesser ions
                     !    end do ! End loop over groups
                     !  else
                        crl = crl + ph_prev
                        ! OTSA: H0 photoionized on the spot by helium recombination photons
                        if (iElement == 1 .and. iIon == 2) crl = crl + ots_Hrate
                     !end if
                  end if
               end if
#endif

               !/////////////////////////
               !//     Destruction     //
               !/////////////////////////
               de = 0.d0

               ! Account for molecular hydrogen
               if (iElement.eq.1 .and. iIon.eq.1 .and. isH2_rtz) then
                  de = de + 2.0d0 * alpha_H2_loc / (dXion(1,1) + 1d-40)
               end if

               ! Collisional ionization 
               if (rtz_include_collisional_ionization) then
                  if (iIon .lt. n_ions) then 
                     ! de = de + (collisional_ionization(TK, iIon, iElement) * ne)
                     de = de + (saved_rates(iIon,2) * ne)
                  end if
               end if

               ! UVB Photoionization
               if (rtz_include_HM12_UVB) then 
                  if (iIon .lt. n_ions) then 
                     de = de + (HM12_UVB_z(iElement,iIon,1) * ss_factor)
                  end if
               end if

               ! Photoionization by sub-ionizing ISRF --> only impacts lowest ionization states
               if (rtz_include_photoionization) then 
                  if (iIon .eq. 1) then
                     de = de + (UV_background_G0 * bg_dust * elements(iElement)%G0_photo_rate)
                  end if
               end if

               ! Recombination
               if (iIon .gt. 1) then 
                  !  de = de + (recombination(TK, iIon, iElement) * ne)
                  de = de + (saved_rates(iIon,1) * ne)
               end if 

               ! Cosmic ray ionization
               if (rtz_include_cosmic_ray_ionization) then 
                  if (iIon .lt. n_ions) then
                     de = de + (cosmic_ray_ionization_rates(iElement,iIon) * total_cosmic_ray_ionization_rate)
                  end if
               end if

               ! Cosmic ray ionization from induced UV
               if (rtz_include_cosmic_ray_ionization) then 
                  if (iIon .eq. 1) then 
                     de = de + (cosmic_ray_ionization_rates_induced_UV(iElement) * cosmic_ray_scale_factor)
                  end if
               end if
               
               ! Recombination on dust
               if (rtz_include_dust_recombination) then 
                  if (dust_ion_recombination .and. iIon == 2) then
#ifdef CALIMA
                     de = de + dust_helper%rec_ion_rate(iElement)
#endif
                  else if (iIon .gt. 1) then 
                     ! de = de + (dust_recombination(iIon, iElement, TK, UV_background_G0, ne) * dust_effective_number_density)
                     de = de + (saved_rates(iIon,3) * dust_effective_number_density)
                  end if
               end if

#ifdef RT
               ! Photoionization  from the local radiation field
               if (rtz_include_photoionization.and.rt_advect) then
                  if (iIon .lt. n_ions) then 
                     ph_cur = 0.d0
                     do igroup = 1, nGroups
                        ph_cur = ph_cur + signc(igroup, iElement, iIon) * dNp(igroup) &
                               * merge(trans_dust, 1.d0, iElement >= 3 .and. group_egy(igroup) < 13.6d0)
                     end do
                     de = de + ph_cur
                     if (iElement == 1 .and. iIon == 1) de = de + ots_Hrate
                     ph_prev = ph_cur
                  else
                     ph_prev = 0d0
                  end if
               end if
#endif

               !/////////////////////////
               !//   Charge Transfer   //
               !/////////////////////////
               ! Note, this was split off due to cross species
               ! coupling. Saves us an extra double loop
               if (rtz_include_charge_exchange) then
                  if (iElement.eq.1) then !If element is hydrogen
                     ! Loop over all other elements
                     do i_other_Element = 2,n_elements
                        if (elements(i_other_Element)%atomic_number > 0) then
                           ! Loop over all other ionization states
                           do i_other_Ion = 1,elements(i_other_Element)%n_ions
                              ! Get the number density of the other ion
                              paired_ion_number_density = nElement_dep(i_other_Element) * dXion(i_other_Element,i_other_Ion)

                              if (iIon.eq.1) then !H
                                 cr = cr + (charge_transfer_ionization(i_other_Ion,i_other_Element,TK) * dXion(iElement,iIon+1) * paired_ion_number_density) ! Example:  O + H+ => O+ + H
                                 de = de + (charge_transfer_recombination(i_other_Ion,i_other_Element,TK) * paired_ion_number_density) ! Example:  O+ + H => O + H+
                              else !H+
                                 de = de + (charge_transfer_ionization(i_other_Ion,i_other_Element,TK) * paired_ion_number_density) ! Example:  O + H+ => O+ + H
                                 cr = cr + (charge_transfer_recombination(i_other_Ion,i_other_Element,TK) * dXion(iElement,iIon-1) * paired_ion_number_density) ! Example:  O+ + H => O + H+
                              end if

                           end do !end loop over ionization states
                        end if
                     end do ! end loop over other elements
                  else !All other elements
                     HI_number_density = dXion(1,1) * nElement_dep(1)
                     HII_number_density = dXion(1,2) * nElement_dep(1)

                     if (has_ct_hhe .and. TK == TK_hhe) then
                        if (iIon.gt.1) then
                           cr = cr + (ct_ion_hhe(iIon-1,iElement) * dXion(iElement,iIon-1) * HII_number_density)
                           de = de + (ct_rec_hhe(iIon,iElement) * HI_number_density)
                        end if
                        if (iIon.lt.n_ions) then
                           de = de + (ct_ion_hhe(iIon,iElement) * HII_number_density)
                           cr = cr + (ct_rec_hhe(iIon+1,iElement) * dXion(iElement,iIon+1) * HI_number_density)
                        end if
                     else
                        if (iIon.gt.1) then
                           ! Ionization from less excited state
                           cr = cr + (charge_transfer_ionization(iIon-1,iElement,TK) * dXion(iElement,iIon-1) * HII_number_density) ! Example:  O + H+ => O+ + H   

                           ! Charge exchange recombination 
                           de = de + (charge_transfer_recombination(iIon,iElement,TK) * HI_number_density) ! Example:  O+ + H => O + H+
                        end if

                        if (iIon.lt.n_ions) then
                           ! Charge exchange ionization
                           de = de + (charge_transfer_ionization(iIon,iElement,TK) * HII_number_density) ! Example:  O + H+ => O+ + H   

                           ! Charge exchange recombination from the more excited state
                           cr = cr + (charge_transfer_recombination(iIon+1,iElement,TK) * dXion(iElement,iIon+1) * HI_number_density) ! Example:  O+ + H => O + H+
                        end if
                     end if
                  end if
               end if

               !/////////////////////////
               !//       Update        //
               !/////////////////////////
               ! The creation from the less ionized state. For H and He the first ion is solved implicitly against
               ! the neutral fraction 1 - x(ion) - x(others) (the value the fractions are reset to after this loop,
               ! and the one the photon absorption uses): the ionizations booked equal the photons absorbed, and the
               ! fraction stays in [0, 1]. This loop's own neutral update gave an intermediate value that booked ~0.7%
               ! fewer ionizations than photons absorbed (1D H+He slab, T = 1e4 K).
               if (iElement <= 2 .and. iIon == 2) then
                  cr = cr + crl * max(0d0, 1d0 - sum(dXion(iElement,3:elements(iElement)%n_ions + elements(iElement)%n_mol)))
                  de = de + crl
               else
                  cr = cr + crl * x_low
               end if
               x_old = dXion(iElement,iIon)
               carbon_block = .false.
#ifdef CO
               if (co_implicit .and. iElement == 6 .and. iIon == 1) then
                  ! C0 is updated with C+ and CO (iIon = 2): its destruction rate, and the C+ -> C0 rate
                  ! (every creation term of C0 is a recombination of C+)
                  L0_C = de
                  krec_C = cr / max(dXion(6,2), x_MIN)
                  cycle
               end if
               if (co_implicit .and. iElement == 6 .and. iIon == 2) then
                  ! C0, C+ and CO by backward Euler, rates frozen over the substep: CO forms from C+ and its
                  ! destruction gives C0 and C+ (f_CO_Cp); C+ also exchanges with the higher ions. CO formed from
                  ! the C+ of the start of the substep oscillated with period 2 for ddt above ~1/cr_CO in cold dense gas
                  carbon_block = .true.
                  nC_gas = nElement_dep(6)
                  NCO_old = nCO(icell)
                  S_C = max(cr - L0_C*dXion(6,1), 0d0) * nC_gas   ! into C+ from the higher ions [cm-3 s-1]
                  kout_C = max(de - krec_C, 0d0)                   ! C+ to C2+ and above [s-1]
                  dtb = ddt(icell)
                  a_co = NCO_old / (1d0 + dtb*de_CO)
                  b_co = dtb*cr_CO / (1d0 + dtb*de_CO)
                  c_co = (dXion(6,1)*nC_gas + dtb*(1d0-f_CO_Cp)*de_CO*a_co) / (1d0 + dtb*L0_C)
                  d_co = dtb*(krec_C + (1d0-f_CO_Cp)*de_CO*b_co) / (1d0 + dtb*L0_C)
                  N1_new = (dXion(6,2)*nC_gas + dtb*S_C + dtb*L0_C*c_co + dtb*f_CO_Cp*de_CO*a_co) &
                         / (1d0 + dtb*(krec_C + kout_C + cr_CO) - dtb*L0_C*d_co - dtb*f_CO_Cp*de_CO*b_co)
                  N0_new = c_co + d_co*N1_new
                  nCO_new = a_co + b_co*N1_new
                  delta_CO = nCO_new - NCO_old
                  ! no more CO than the atomic O or remaining gas-phase C allows (leftover stays in C+)
                  if (delta_CO > min(max(n_OI - 1d-30, 0d0), max(nC_gas - 1d-30, 0d0))) then
                     N1_new = N1_new + delta_CO - min(max(n_OI - 1d-30, 0d0), max(nC_gas - 1d-30, 0d0))
                     delta_CO = min(max(n_OI - 1d-30, 0d0), max(nC_gas - 1d-30, 0d0))
                     nCO_new = NCO_old + delta_CO
                  end if
                  ! the fractions are of the carbon outside CO; the higher ions keep their densities
                  nC_new = max(nC_gas - delta_CO, 1d-30)
                  dXion(6,3:n_ions) = min(max(dXion(6,3:n_ions) * nC_gas / nC_new, x_MIN), 1.d0)
                  dXion(6,1) = min(max(N0_new / nC_new, x_MIN), 1.d0)
                  dXion(iElement,iIon) = min(max(N1_new / nC_new, x_MIN), 1.d0)
                  dXion(6,1:n_ions) = dXion(6,1:n_ions) / max(sum(dXion(6,1:n_ions)), 1.d-30)
                  ! CO formed takes O from O0; CO destroyed returns O to neutral O0 only
                  if (delta_CO /= 0.0_dp) then
                     tot_O = max(nElement_dep(8) - delta_CO, 1.d-30)
                     do jIon = 2, elements(8)%n_ions
                        dXion(8,jIon) = min(max(nElement_dep(8) * dXion(8,jIon) / tot_O, x_MIN), 1.d0)
                     end do
                     dXion(8,1) = min(max((n_OI - delta_CO) / tot_O, x_MIN), 1.d0)
                     dXion(8,1:elements(8)%n_ions) = dXion(8,1:elements(8)%n_ions) / max(sum(dXion(8,1:elements(8)%n_ions)), 1.d-30)
                  end if
                  dCO = nCO_new
                  dnElement(6) = dnElement(6) - delta_CO
                  nElement_dep(6) = nC_new
                  dnElement(8) = dnElement(8) - delta_CO
                  nElement_dep(8) = nElement_dep(8) - delta_CO
                  ! Check for convergence -- fractional change in CO and C0 (C+ below)
                  if (nCO(icell).gt.1.d-10) then
                     dUU = ABS((nCO_new-nCO(icell))/(nCO(icell)+x_FM)) * one_over_x_FRAC
                     fracMax = MAX(fracMax,dUU)
                     if (dUU .gt. 1.d0) then
                        dt_rec = 0.9d0 * ddt(icell) / sqrt(2.d0+fracMax)
                        dt_rec = min(dt_rec,0.5d0*ddt(icell))
#ifdef DEBUG
                        if (rtz_equilibrium_test.gt.0) then
                           call cpu_time(t_now)
                           t_ion = t_ion + (t_now - t_last)
                        end if
#endif
                        code=7
                        RETURN
                     end if
                  end if
                  if (xion(6,1,icell).gt.1.d-10) then
                     dUU = ABS((dXion(6,1)-xion(6,1,icell))/(xion(6,1,icell)+x_FM)) * one_over_x_FRAC
                     fracMax = MAX(fracMax,dUU)
                     if (dUU .gt. 1.d0) then
                        dt_rec = 0.9d0 * ddt(icell) / sqrt(2.d0+fracMax)
                        dt_rec = min(dt_rec,0.5d0*ddt(icell))
#ifdef DEBUG
                        if (rtz_equilibrium_test.gt.0) then
                           call cpu_time(t_now)
                           t_ion = t_ion + (t_now - t_last)
                        end if
#endif
                        code=8
                        if (.not. lc_detail_inited) then
                           loopCodes08(:,1:nslot) = 0; loopCodes09(:,1:nslot) = 0; loopCodes10(:,0:nslot) = 0
                           lc_detail_inited = .true.
                        end if
                        loopCodes08(6,1) = loopCodes08(6,1) + 1
                        RETURN
                     end if
                  end if
               end if
#endif
               if (.not. carbon_block) then
                  if (de * ddt(icell) < 1.d-6) then
                     dXion(iElement,iIon) = (dXion(iElement,iIon) + cr * ddt(icell)) / (1.d0 + de * ddt(icell))
                  else
                     x_eq = cr / de
                     dXion(iElement,iIon) = x_eq + (dXion(iElement,iIon) - x_eq) * exp(-de * ddt(icell))
                  end if
               end if
               dXion(iElement,iIon) = min(max(dXion(iElement,iIon),x_MIN),1.d0)

               ! Get the new electron fraction
               if (ne_sync) then
                  ne = getNe(dXion, nElement_dep(:))
                  ne_sync = .false.
               else
                  ne = ne + nElement_dep(iElement) * (dXion(iElement,iIon) - x_old) * real(iIon - 1, dp)
               end if
               xe = ne * inv_nH_ion                     ! inv_nH_ion = 1/n_H, set before the element loop
               phi_s = (1.d0 - xe * (1.d0 / 1.2d0)) * (0.670d0 / (1.d0 + 20.d0 * xe))   ! secondary_cr_rates
               total_cosmic_ray_ionization_rate = primary_cosmic_ray_ionization_rate * (1.d0 + phi_s)
               H2_cosmic_ray_ionization_rate = 2.d0 * primary_cosmic_ray_ionization_rate * (1.d0 + phi_s)
               cosmic_ray_scale_factor = (H2_cosmic_ray_ionization_rate / 1.d-16) * merge(min(max(dXion(1,3), 0.d0), 1.d0), 0.d0, isH2_rtz)

               ! Update mu and T --> only H and He (others don't matter)
               if (iElement.lt.3) then 
#ifdef CO
                  mu = getMu_RTZ(ne, nElement_dep, dXion, isH2_rtz, dCO) * mu_dust_fac
#else
                  mu = getMu_RTZ(ne, nElement_dep, dXion, isH2_rtz) * mu_dust_fac
#endif
                  TK = dT2 * mu  
                  if(rt_isTconst) TK=rt_Tconst                         ! Force constant T 
               end if

               ! Check for convergence -- fractional change in ion. Not the neutral stage of He and the metals,
               ! whose change mirrors the ions' (as a trace it held the substep); H I keeps it, the only limit at
               ! an ionisation front, where H II is below 1d-10 and unchecked.
               if ((iIon > 1 .or. iElement == 1) .and. xion(iElement,iIon,icell).gt.1.d-10) then
                  dUU = ABS((dXion(iElement,iIon)-xion(iElement,iIon,icell))/(xion(iElement,iIon,icell)+x_FM))
                  dUU = dUU * one_over_x_FRAC
                  fracMax=MAX(fracMax,dUU)
                  if(dUU .gt. 1.) then
                     !write(*,*) "Broken element/ion", Tk, iElement, iIon, dXion(iElement,iIon), xion(iElement,iIon,icell), dUU, ddt(icell)/(365.25d0*24.d0*60.d0*60.d0)
                     dt_rec = 0.9d0 * ddt(icell) / sqrt(2.d0+fracMax)
                     dt_rec = min(dt_rec,0.5d0*ddt(icell))
#ifdef DEBUG
                     if (rtz_equilibrium_test.gt.0) then
                        call cpu_time(t_now)
                        t_ion = t_ion + (t_now - t_last)
                     end if
#endif
                     code=8 !TODO(code) update this code for each ion

                     if (.not. lc_detail_inited) then
                        loopCodes08(:,1:nslot) = 0; loopCodes09(:,1:nslot) = 0; loopCodes10(:,0:nslot) = 0
                        lc_detail_inited = .true.
                     end if
                     loopCodes08(iElement,iIon) = loopCodes08(iElement,iIon) + 1
                     
#ifdef RTZ_ONE_CELL_TEST
                     ! print out evolution of problematic ionizations
                     write(*,"(2(A10, X, I6))") "loopcnt:", loopcnt, "code:", code
                     write(*,"(2(A10, X, I6))") "iElement:", iElement, "iIon:", iIon
                     write(*,"(3(A10, X, E22.15))"), "cr:", cr, "de:", de, "ddt:", ddt(icell)
                     write(*,"(A10, *(X, E22.15))") "xion:", xion(iElement, 1:7, icell)
                     write(*,"(A10, *(X, E22.15))") "dXion:", dXion(iElement, 1:7)
                     write(*,"(2(A10, X, E22.15))") "TK:", TK, "dT2:", dT2
                     write(*,*) ''
#endif

                     ! print some before return
                     if (loopcnt>=loopcnt_limit .and. rtz_equilibrium_test<0) then
                     ! if (rtz_single_cell_test) then
                        write(*,*) 'This is raised in `rtz_cool_step`'
                        write(*,*) 'icell:', icell
                        write(*,*) ' code:', code
                        write(*,*) '-> from ion fraction `xion` update'
                        
                        write(*,*) 'iElement:', iElement
                        write(*,*) '    iIon:', iIon
                        write(*,*) '    xion:', xion(iElement, iIon, i)
                        write(*,*) '   dXion:', dXion(iElement, iIon)
                        write(*,*) '      cr:', cr
                        write(*,*) '      de:', de
                        write(*,*) 'dnElement:', dnElement(iElement)
                        write(*,*) 'nElement_dep:', nElement_dep(iElement)
                        ! write(*,*) ':', 
                     end if
                     
                     RETURN
                  end if
               end if

               ! Check for convergence -- Fractional change in electrons
               if (neInit.gt.1.d-10) then 
                  dUU=ABS((ne-neInit)) / (neInit+x_FM) * one_over_x_FRAC
                  fracMax=MAX(fracMax,dUU)
                  if(dUU .gt. 1.) then
                     !write(*,*) "Broken electron", TK, ABS((ne-neInit)) / (neInit+x_FM), dUU
                     dt_rec = 0.9d0 * ddt(icell) / sqrt(2.d0+fracMax)
                     dt_rec = min(dt_rec,0.5d0*ddt(icell))
#ifdef DEBUG
                     if (rtz_equilibrium_test.gt.0) then
                        call cpu_time(t_now)
                        t_ion = t_ion + (t_now - t_last)
                     end if
#endif
                     code=9

                     if (.not. lc_detail_inited) then
                        loopCodes08(:,1:nslot) = 0; loopCodes09(:,1:nslot) = 0; loopCodes10(:,0:nslot) = 0
                        lc_detail_inited = .true.
                     end if
                     loopCodes09(iElement,iIon) = loopCodes09(iElement,iIon) + 1

#ifdef RTZ_ONE_CELL_TEST
                     ! print out evolution of problematic ionizations
                     write(*,"(2(A10, X, I6))") "loopcnt:", loopcnt, "code:", code
                     write(*,"(2(A10, X, I6))") "iElement:", iElement, "iIon:", iIon
                     write(*,"(3(A10, X, E22.15))"), "cr:", cr, "de:", de, "ddt:", ddt(icell)
                     write(*,"(A10, *(X, E22.15))") 'neInit:', neInit
                     write(*,"(A10, *(X, E22.15))") 'ne:', ne
                     write(*,*) ''
#endif

                     ! print some before return
                     if (loopcnt>=loopcnt_limit .and. rtz_equilibrium_test<0) then
                        write(*,*) 'This is raised in `rtz_cool_step`'
                        write(*,*) 'icell:', icell
                        write(*,*) ' code:', code
                        write(*,*) '-> from electron `ne` update'

                        write(*,*) '    iElement:', iElement
                        write(*,*) '        iIon:', iIon
                        write(*,*) '      neInit:', neInit
                        write(*,*) '          ne:', ne
                        write(*,*) '        xion:', xion(:, :, i)
                        write(*,*) '       dXion:', dXion(:, :)
                        write(*,*) 'nElement_dep:', nElement_dep(:)
                        ! write(*,*) ':', 
                     end if
                     
                     RETURN
                  end if
               end if

            end do ! END ION LOOP

            ! REDUCE SO THAT IONIZATION FRACTIONS SUM TO 1
            ion_fracs = elements(iElement)%n_ions + elements(iElement)%n_mol

            if (iElement.le.2) then 
                  current_mass_frac = sum(dXion(iElement,2:ion_fracs))

                  dXion(iElement,1) = 0.d0

                  if (current_mass_frac.ge.0.d0) then
                     if (current_mass_frac.le.1.d0) then
                        dXion(iElement,1) = 1.d0 - current_mass_frac
                     else
                        do iIon=1,ion_fracs
                           dXion(iElement,iIon) = dXion(iElement,iIon) / current_mass_frac
                        end do
                     end if
                  else
                     dXion(iElement,1) = 1.d0
                     dXion(iElement,2:ion_fracs) = 0.d0
                  end if
               ! end if
            else 
               current_mass_frac = sum(dXion(iElement,1:ion_fracs))
               do iIon=1,ion_fracs
                  !  dXion(iElement,iIon) = dXion(iElement,iIon) + ((1.d0 - current_mass_frac) * (dXion(iElement,iIon) / current_mass_frac))
                  dXion(iElement,iIon) = dXion(iElement,iIon) / current_mass_frac
               end do
            end if
         end if
      end do ! END ELEMENT LOOP

      ! UPDATE FINAL MU AND TEMPERATURE ************************************
#ifdef CO
      mu = getMu_RTZ(ne, nElement_dep, dXion, isH2_rtz, dCO) * mu_dust_fac
#else
      mu = getMu_RTZ(ne, nElement_dep, dXion, isH2_rtz) * mu_dust_fac
#endif
      if(rt_isTconst)then
         dT2 = rt_Tconst/mu
         TK = rt_Tconst
      else
         TK = dT2 * mu
      endif

      ! CLEAN UP AND RETURN ************************************************
#ifdef DEBUG
      if (rtz_equilibrium_test.gt.0) then
         call cpu_time(t_now)
         t_ion = t_ion + (t_now - t_last)
      end if
#endif
      if (use_ros2_core) then
         ! Explicit core<->metals electron-density splitting check (critical in PDRs / neutral gas)
         ne = getNe(dXion, nElement_dep(:))
         dUU = abs(ne - ros2_ne_core) / (rtz_ode_rtol * max(ne, ros2_ne_core) + 1.d-6 * nElement_dep(1))
         ros2_E_cur = max(ros2_E_cur, dUU)
         if (ros2_E_cur > 1.d0) then
            dt_ok = .false.
            code = 9
            dt_rec = rtz_pi_step_reject(ddt(icell), ros2_E_cur)
            return
         end if
      end if
      dT2 = dT2-T2(icell) ; dXion(:,1:nslot) = dXion(:,1:nslot)-xion(:,1:nslot,icell)
      dnElement(:) = dnElement(:) - nElement(:,icell)
#ifdef CO
      dCO = dCO - nCO(icell)
#endif
#ifdef RT
      dNp(:) = dNp(:)-Np(:,icell) ; dFp(:,:) = dFp(:,:)-Fp(:,:,icell)
      dp_gas(:)= dp_gas(:)-p_gas(:,icell)
#endif
#ifdef CALIMA
      if (ndust > 0) then
         drho_dust(:) = drho_dust(:) - rho_dust(icell,:)
      end if
      if (npah > 0) then
         drho_pah(:) = drho_pah(:) - rho_pah(icell,:)
      end if
#endif
      ! Now the dUs are really changes, not new values
      if (use_ros2_core) then
         dt_rec = min(rtz_pi_step_accept(ddt(icell), ros2_E_cur, ros2_E_prev(icell)), &
                      0.9d0 * ddt(icell) / ((0.07d0 + fracMax)**0.3d0))
         ros2_E_prev(icell) = max(ros2_E_cur, 1.d-4)
      else
         dt_rec = 0.9d0 * ddt(icell) / ((0.07d0 + fracMax)**0.3d0)
      end if
      dt_rec = min(dt_rec,rtz_max_cool_timestep)
      ! Don't let timestep go above 100 years in very dense gas!!!
      ! if (nH(icell).ge.8.d4) then 
      !    dt_rec = min(dt_rec,100.d0 * yr2sec * 1.d5 / nH(icell))
      ! end if
      ! dt_rec = min(dt_rec,10.d0**(-0.57142857 * log10(nH(icell)) + 10.85714286))
      dt_ok = .true.
      code=0

      ! Save T and mu
      TK_to_save(icell)=TK
      mu_to_save(icell)=mu

      ! print some before return
      if (loopcnt>=loopcnt_limit .and. rtz_equilibrium_test<0) then
         write(*,*) 'This is raised in `rtz_cool_step`'
         write(*,*) 'icell:', icell
         write(*,*) ' code:', code
         write(*,*) '-> too small timestep'
         
         ! write(*,*) ':', 
      end if

   END SUBROUTINE rtz_cool_step

   SUBROUTINE rtz_hhe_solve(n, h, I, R, L, src, x0, tgt, x)
      ! One implicit step h for the n stages of one element: stage k ionises at I_k, recombines at R_k, has an
      ! extra sink L_k and source src_k. Row k advances over h_k = (exp(h D_k) - 1)/D_k, D_k its total loss rate,
      ! so a stage on its own relaxes exactly (x0 exp(-h D_k)) and a stiff one lands on its equilibrium. The
      ! tridiagonal elimination adds positive terms only (e_k = d_k - h_k I_k is kept apart), so a trace stage
      ! keeps its relative precision. The result is rescaled to the element's total tgt.
      integer, intent(in) :: n
      real(dp), intent(in) :: h, I(3), R(3), L(3), src(3), x0(3), tgt
      real(dp), intent(out) :: x(3)
      real(dp) :: e(3), d(3), g(3), sm, hk(3), Dk, a
      integer :: k
      x = 0d0
      do k = 1, n
         Dk = L(k) + R(k)
         if (k < n) Dk = Dk + I(k)
         a = h*Dk
         if (a < 1d-5) then
            hk(k) = h * (1d0 + 0.5d0*a)
         else
            hk(k) = (exp(min(a, 500d0)) - 1d0) / Dk   ! beyond a = 500 the row is at its equilibrium
         end if
      end do
      e(1) = 1d0 + hk(1)*L(1)
      d(1) = e(1) + hk(1)*I(1)
      g(1) = (x0(1) + hk(1)*src(1)) / d(1)
      do k = 2, n
         e(k) = 1d0 + hk(k)*L(k) + hk(k)*R(k)*e(k-1)/d(k-1)
         d(k) = e(k) + hk(k)*I(k)
         g(k) = (x0(k) + hk(k)*src(k) + hk(k)*I(k-1)*g(k-1)) / d(k)
      end do
      x(n) = g(n)
      do k = n-1, 1, -1
         x(k) = g(k) + (hk(k)*R(k+1)/d(k)) * x(k+1)
      end do
      sm = sum(x(1:n))
      if (sm > 0d0) x(1:n) = x(1:n) * (tgt / sm)
   END SUBROUTINE rtz_hhe_solve

   PURE REAL(dp) FUNCTION hhe_ne(ne_metals, nH, nHe, x)
      ! n_e: the metals' electrons (frozen over the substep) and those of H II, He II and He III
      real(dp), intent(in) :: ne_metals, nH, nHe, x(2,3)
      hhe_ne = ne_metals + nH*x(1,2) + nHe*(x(2,2)+2d0*x(2,3))
   END FUNCTION hhe_ne

   END SUBROUTINE rtz_solve_cooling


#ifdef RT
   SUBROUTINE reduce_flux(Fp, cNp)
      ! Make sure the reduced photon flux is less than one
      !------------------------------------------------------------------------
      use rt_parameters
      implicit none
      real(dp),dimension(ndim):: Fp
      real(dp):: cNp, fred
      !------------------------------------------------------------------------
      fred = sqrt(sum(Fp**2))/cNp
      if(fred .gt. 1d0) Fp = Fp/fred
   END SUBROUTINE reduce_flux

   !=========================================================================
   SUBROUTINE dust_shield_tau(nH_tot, dx_SS, d2g_mw, icell, tau_fuv, tau_lw, tau_co)
   ! The dust optical depths over dx_SS of the in-cell shielding, in the FUV (5.6-13.6 eV), LW and CO
   ! bands. Under CALIMA (rtz_shielding_config >= 1), from the local dust and PAH bins and their band
   ! cross-sections (dust_band_tau), the PAHs weighted by their ion fraction: with icell > 0 that of
   ! the cell's last charge solve (pah_fion_vec; neutral before the first), with icell = 0 that of the
   ! charges just computed (dust_helper, compute_dust_rad_rates). Otherwise (no CALIMA, no optical
   ! tables, or rtz_shielding_config 0) MW dust scaled by the dust-to-gas ratio: Draine & Bertoldi
   ! (1996) in the LW (tau_dust_lw_mw), and in units of A_V exp(-1.8 A_V) in the FUV and exp(-3.53 A_V)
   ! for CO (fuv_dust_to_lw, co_dust_to_lw).
   ! nH_tot : hydrogen nuclei number density, all states [cm^-3]; dx_SS : shielding length [cm];
   ! d2g_mw : dust-to-gas mass ratio in MW units
   !-------------------------------------------------------------------------
     use molecules_module, only: tau_dust_lw_mw, co_dust_to_lw, fuv_dust_to_lw
#ifdef CALIMA
     use dust_commons, only: dust_helper, pah_fion_vec, pahbins_props, nshield_band, SHB_FUV, SHB_LW, SHB_CO
     use dust_radiation, only: dust_band_tau
     use hydro_parameters, only: npah
#endif
     implicit none
     real(dp), intent(in) :: nH_tot, dx_SS, d2g_mw
     integer, intent(in) :: icell
     real(dp), intent(out) :: tau_fuv, tau_lw, tau_co
#ifdef CALIMA
     real(dp) :: tau(nshield_band), f_ion(max(npah,1))
     integer :: ii

     if (rtz_shielding_config .ge. 1) then
        f_ion = 0d0
        do ii = 1, npah
           if (icell > 0) then
              f_ion(ii) = max(pah_fion_vec(icell, ii), 0d0)
           else if (pahbins_props(ii)%cation_start_idx <= pahbins_props(ii)%ncharge_states) then
              f_ion(ii) = sum(dust_helper%fcharge_pah(pahbins_props(ii)%cation_start_idx: &
                                                      pahbins_props(ii)%ncharge_states, ii))
           end if
        end do
        call dust_band_tau(dust_helper%rho_dust, dust_helper%rho_pah, f_ion, dx_SS, tau)
        if (tau(1) >= 0d0) then
           tau_fuv = tau(SHB_FUV) ; tau_lw = tau(SHB_LW) ; tau_co = tau(SHB_CO)
           return
        end if
     end if
#endif
     tau_lw  = tau_dust_lw_mw(nH_tot, dx_SS, d2g_mw)
     tau_fuv = fuv_dust_to_lw * tau_lw
     tau_co  = co_dust_to_lw * tau_lw
   END SUBROUTINE dust_shield_tau
#endif

!***********************************************************************
SUBROUTINE rtz_run_single_cell_test(filename)
   ! Read a crash dump written by rtz_solve_cooling's loopcnt guard and
   ! replay just that one cell in isolation for diagnosis.
   use photoionization_UVB_module, only: update_UVB
   implicit none
   character(len=*), intent(in) :: filename

   real(dp), dimension(1:nvector) :: T2_1, nCO_1, dx_SS_H2_r
   real(dp), dimension(1:n_elements, 1:n_elements, 1:nvector) :: xion_1
   real(dp), dimension(1:n_elements, 1:nvector) :: nElement_1
#ifdef RT
   real(dp), dimension(1:nGroups, 1:nvector) :: Np_1, dNpdt_1
   real(dp), dimension(1:ndim, 1:nGroups, 1:nvector) :: Fp_1, dFpdt_1
   real(dp), dimension(1:ndim, 1:nvector) :: p_gas_1
#endif
#ifdef CALIMA
   ! Declared unconditionally: rtz_solve_cooling takes rho_dust/rho_pah as
   ! non-optional intent(inout) arguments, so they must exist and be passed
   ! whatever NDUST/NPAH are. Zero-size arrays are fine.
   real(dp), dimension(1:nvector) :: sigma_1
   real(dp), dimension(1:nvector, 1:ndust) :: rho_dust_1
   real(dp), dimension(1:nvector, 1:npah) :: rho_pah_1
#endif

   real(dp) :: aexp_r, dt_r, rt_c_cgs_r, ddt_r, tleft_r
   integer  :: ilevel_r, nCell_r, err_idx_out
   integer  :: n_elem_r, nGroups_r, ndim_r
   integer, parameter :: ru = 997

   write(*,*) '*** rtz_run_single_cell_test: reading ', trim(filename)

   open(unit=ru, file=trim(filename), status='old', action='read')

   read(ru,*) n_elem_r, nGroups_r, ndim_r
   if (n_elem_r /= n_elements .or. nGroups_r /= nGroups .or. ndim_r /= ndim) then
      write(*,*) 'ERROR: dump dimensions mismatch'
      write(*,*) '  file: n_elements=', n_elem_r, ' nGroups=', nGroups_r, ' ndim=', ndim_r
      write(*,*) '  code: n_elements=', n_elements, ' nGroups=', nGroups, ' ndim=', ndim
      close(ru); return
   end if

   T2_1=0d0; nCO_1=0d0; xion_1=0d0; nElement_1=0d0
#ifdef RT
   Np_1=0d0; dNpdt_1=0d0; Fp_1=0d0; dFpdt_1=0d0; p_gas_1=0d0
#endif
#ifdef CALIMA
   sigma_1=0d0
#if NDUST>0
   rho_dust_1=0d0
#endif
#if NPAH>0
   rho_pah_1=0d0
#endif
#endif

   read(ru,*) aexp_r, dt_r, dx_SS_H2_r(1), ilevel_r, nCell_r, rt_c_cgs_r, ddt_r, tleft_r
   read(ru,*) T2_1(1)
   read(ru,*) xion_1(1:n_elements, 1:n_elements, 1)
   read(ru,*) nElement_1(1:n_elements, 1)
   read(ru,*) nCO_1(1)
#ifdef RT
   read(ru,*) Np_1(1:nGroups, 1)
   read(ru,*) Fp_1(1:ndim, 1:nGroups, 1)
   read(ru,*) p_gas_1(1:ndim, 1)
   read(ru,*) dNpdt_1(1:nGroups, 1)
   read(ru,*) dFpdt_1(1:ndim, 1:nGroups, 1)
#endif
#ifdef CALIMA
   read(ru,*) sigma_1(1)
#if NDUST>0
   read(ru,*) rho_dust_1(1, 1:ndust)
#endif
#if NPAH>0
   read(ru,*) rho_pah_1(1, 1:npah)
#endif
#endif
   close(ru)

   ! Restore physics globals to crash-time values before replay
   rt_c_cgs(ilevel_r) = rt_c_cgs_r
   call update_UVB((1.d0/aexp_r) - 1.d0)

   write(*,*) '*** Crash-time state:'
   write(*,*) '    aexp=', aexp_r, '  dt=', dt_r
   write(*,*) '    ilevel=', ilevel_r, '  dx_SS_H2=', dx_SS_H2_r
   write(*,*) '    T2=', T2_1(1), '  nH=', nElement_1(1,1)
   write(*,*) '    rt_c_cgs=', rt_c_cgs_r
   write(*,*) '    ddt(crash)=', ddt_r, '  tleft(crash)=', tleft_r
   ! If the dump was written with ddt=0 (already underflowed at crash time),
   ! reset ddt to tleft so the replay actually integrates.
   if (ddt_r <= 0d0) ddt_r = tleft_r
#ifdef RT
   write(*,*) '    Np:', Np_1(1:nGroups, 1)
   write(*,*) '    dNpdt:', dNpdt_1(1:nGroups, 1)
#endif

   err_idx_out = 0
#ifdef RT
   ! As during a run's steps: at initialisation rt_advect is still .false., and rtz_cool_step then gives the
   ! grains no local FUV (G0 = 0: no PAH cluster evaporation, photolysis or local PE)
   rt_advect = .true.
#endif
   call rtz_solve_cooling( &
        T2_1, aexp_r, xion_1, nElement_1, nCO_1, &
#ifdef RT
        Np_1, Fp_1, p_gas_1, dNpdt_1, dFpdt_1, ilevel_r, &
#endif
        dt_r, 1, dx_SS_H2_r, err_idx_out &
#ifdef CALIMA
        ! rho_dust/rho_pah are intent(inout), not optional, so they must be
        ! passed whatever NDUST/NPAH are (zero-size arrays are fine). Guarding
        ! them made every NPAH=0 CALIMA+RTZ build fail to compile. Matches the
        ! call in hydro/cooling_fine.f90.
        , sigma=sigma_1 &
        , rho_dust=rho_dust_1 &
        , rho_pah=rho_pah_1 &
#endif
        , ddt_initial=ddt_r &
        , tleft_initial=tleft_r &
        )

   if (err_idx_out > 0) then
      write(*,*) '*** Single-cell test: crash reproduced (err_idx=', err_idx_out, ')'
   else
      write(*,*) '*** Single-cell test: cell converged successfully'
      write(*,*) '    Final T2=', T2_1(1)
   end if

END SUBROUTINE rtz_run_single_cell_test

END MODULE rtz_cooling_module

!************************************************************************
SUBROUTINE rtz_updateRTGroups_CoolConstants(ilevel)
   ! Update photon group cooling and heating constants, to reflect an update
   ! in rt_c_cgs and in the cross-sections and energies in the groups.
   !------------------------------------------------------------------------
   use rt_parameters
   use rtz_cooling_module, only: signc_dust
#ifdef CALIMA
   use dust_commons, only: sigca_dust,sigcs_dust,sigcr_dust,sigcrat_dust,&
                           sigca_pah,sigcs_pah,sigcr_pah,&
                           group_csa_dust, group_css_dust, group_csr_dust, &
                           group_csa_pah, group_css_pah, group_csr_pah, &
                           group_csrat_dust, dust_ratd
#endif
   implicit none
#ifdef RT
   !------------------------------------------------------------------------
   integer, intent(in)::ilevel
   integer::iP, iE, iI
   logical, save :: zeroed = .false.
   !------------------------------------------------------------------------
   ! This runs at every rtz_solve_cooling call, i.e. per cell with NVECTOR=1, and the whole-array
   ! products over nGroups x 27 x 27 were ~19% of a slab run. Only the entries the network reads
   ! are set: the photoionised ions 1..n_ions-1 of each tracked element, and the H2 slot (1,3).
   ! The rest of signc/sigec/PHrate is never read, and is zeroed once.
   if (.not. zeroed) then
      signc = 0d0 ; sigec = 0d0 ; PHrate = 0d0
      zeroed = .true.
   end if
   do iE = 1,n_elements
      if (elements(iE)%atomic_number.gt.0) then
         do iI = 1,elements(iE)%n_ions-1
            signc(:,iE,iI) = group_csn(:,iE,iI)*rt_c_cgs(ilevel)   ! [cm3 s-1]
            sigec(:,iE,iI) = group_cse(:,iE,iI)*rt_c_cgs(ilevel)   ! [cm3 s-1]
         end do
      end if
   end do
   if (elements(1)%atomic_number.gt.0 .and. isH2_rtz) then
      signc(:,1,3) = group_csn(:,1,3)*rt_c_cgs(ilevel)
      sigec(:,1,3) = group_cse(:,1,3)*rt_c_cgs(ilevel)
   end if
   signc_dust(:,:) = group_csn_dust*rt_c_cgs(ilevel) ! [cm3 s-1]

   !Photoheating rates for photons on ions
   !HK note -- photoheating ignored for molecules (accounted for elsewhere)
   do iP = 1,nGroups
      do iE = 1,n_elements
         if (elements(iE)%atomic_number.gt.0) then 
            do iI = 1,elements(iE)%n_ions-1
               PHrate(iP,iE,iI) =  eV2erg * &    ! See eq (19) in Aubert(08)
                  (sigec(iP,iE,iI) * group_egy(iP)  &
                  -signc(iP,iE,iI)*ionEvs(iE,iI))
               PHrate(iP,iE,iI) = max(PHrate(iP,iE,iI),0d0) !Heating > 0
            end do
         end if
      end do ! End element loop
   end do ! End group loop
#ifdef CALIMA
   if (ndust>0) then
      sigca_dust(:,:) = group_csa_dust * rt_c_cgs(ilevel)
      sigcs_dust(:,:) = group_css_dust * rt_c_cgs(ilevel)
      sigcr_dust(:,:) = group_csr_dust * rt_c_cgs(ilevel)
      if (dust_ratd) then
         sigcrat_dust(:,:) = group_csrat_dust * rt_c_cgs(ilevel)
      end if
   end if
   if (npah>0) then
      sigca_pah(:,:) = group_csa_pah * rt_c_cgs(ilevel)
      sigcs_pah(:,:) = group_css_pah * rt_c_cgs(ilevel)
      sigcr_pah(:,:) = group_csr_pah * rt_c_cgs(ilevel)
   end if
#endif
#endif
END SUBROUTINE rtz_updateRTGroups_CoolConstants