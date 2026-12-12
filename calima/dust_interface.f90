module dust_interface
    use amr_commons, only:dp,ndim
    use amr_parameters, only: nvector
    use dust_charging, only: RTGState, RTGResult, RTG_NRI, RTG_ALPHA_GAUSS, RTG_ALPHA_NONE, RTG_RECOMB_IMPORTANT, ISRF_ND, &
                                      RI_ATOMIC
    use dust_radiation, only: TdustLin
    use constants
    use dust_commons
#if NGSD > 0
    use dust_cooling, only: CollHeatPre, coll_heating_eval
#endif
    implicit none

    private

    public :: compute_dust_rad_rates,compute_dust_precool,&
            compute_dust_coolrates,compute_local_anisotropy_factor,&
            compute_dust_update,rtgroups_reset_warm,store_pah_ion_fraction,&
            rtgroups_derivative_calls,reset_cell_warm_starts

    ! Cache to avoid automatic array allocations in compute_dust_update
    real(dp), allocatable, save, target :: y_gas_cache(:,:), y_gas_out_cache(:,:)
    real(dp), allocatable, save, target :: y_dust_cache(:), y_dust_out_cache(:)
    ! WDB06rt: warm state of every bin in every cell of the RTZ vector (sub-step to
    ! sub-step); the last full solve of each bin, whose d/d ln T serves the cooling
    ! solver's calls at T(1 +- 1e-5) with the other inputs unchanged; the last root
    ! of each bin, the starting guess of a cold solve
    type(RTGState), allocatable, target, save :: rtg_warm(:,:)     ! (nvector + 1, ndust); nvector + 1: no cell index
    type RTGLast
        logical :: valid = .false.
        real(dp) :: T = 0d0, ne = 0d0, n_Hp = 0d0, n_Hep = 0d0, n_Hepp = 0d0, G0 = 0d0, c_red = 0d0
        real(dp) :: a = 0d0          ! NGSD=1: the area node of the solve
        real(dp), allocatable :: Np(:), egy(:)
        type(RTGResult) :: r
    end type RTGLast
    type(RTGLast), allocatable, save :: rtg_last(:)
    real(dp), allocatable, save :: rtg_Zguess(:)
    ! NGSD=1, the disruption law's charge cap (gsd_charge_cap 'law'; charge_rtgroups): per bin whether the main call's
    ! P(Z) was capped, the changes it made to <Z>, sigma, Gamma, Lambda + auto (cap_d; the T(1 +- 1e-5) calls add them
    ! to their served or tabulated values, labelled) and its recombination parts (keep, alpha over the capped and the
    ! exact P(Z): alpha = ac + keep (alpha - ae))
    logical, allocatable, save :: cap_on(:)
    real(dp), allocatable, save :: cap_d(:,:), cap_keep(:), cap_ac(:,:), cap_ae(:,:)
    ! compute_dust_update: the last accepted substep's recommended next-step size, the first guess of the
    ! next call (it skips the firstcall 1/kmax reduction at equilibrium for the explicit solvers)
    real(dp), save :: last_h_ode = 0.0_dp
    real(dp), parameter :: RTG_DLNT = 1d-5, RTG_SERVE = 1.5d-5
    real(dp), parameter :: RTG_SERVE_HI = exp(RTG_SERVE), RTG_SERVE_LO = exp(-RTG_SERVE)   ! rtg_served, without a log
    ! the dust temperatures of the last update_T_dust and the inputs it had: the cooling solver's
    ! T(1 +- 1e-5) calls with the same other inputs are served from it (serve_T_dust)
    type(TdustLin), allocatable, save :: td_lin(:)
    logical, save :: td_valid = .false., td_hasNp = .false.
    real(dp), save :: td_T = 0d0, td_ne = 0d0, td_G0 = 0d0, td_nH2 = 0d0, td_nCO = 0d0
    real(dp), allocatable, save :: td_nel(:), td_xion(:,:), td_Erad(:)
    ! The grain charge of the dust bins by charging model (compute_dust_precool): the charge (dinfo%Z_dust,
    ! Z_sigma) and, where the model gives them, the PE heating and recombination cooling per grain, the
    ! correction of the Coulomb factors of the low impactor charges ISRF_DCHARGE (Dmode 1: the Gaussian
    ! factors times D, the exact-P(Z) ratio; 2: D itself) and the grain-assisted recombination of the
    ! ions RI_ATOMIC per grain. The routines are chosen once from charging_model (charge_select).
    type ChargeOut
        logical :: has_pe = .false., has_alpha = .false.
        logical :: want_alpha = .false.   ! in: the call needs the grain-assisted recombination (alpha)
        real(dp) :: Pinj(1:ndust) = 0d0, Prec(1:ndust) = 0d0          ! erg/s per grain
        integer :: Dmode(1:ndust) = 0
        real(dp) :: D(ISRF_ND, 1:ndust) = 1d0
        real(dp) :: alpha(RTG_NRI, 1:ndust) = 0d0                    ! cm^3 s^-1 per grain
    end type ChargeOut
    abstract interface
        subroutine charge_routine(dinfo, G0_total, Tk, ne, nElement, xelem_ions, Np, co)
            import :: dp, DustChemistryInfo, ChargeOut
            class(DustChemistryInfo), intent(inout) :: dinfo
            real(dp), intent(in) :: G0_total, Tk, ne
            real(dp), intent(in) :: nElement(:), xelem_ions(:,:)
            real(dp), intent(in) :: Np(:)
            type(ChargeOut), intent(inout) :: co
        end subroutine charge_routine
    end interface
    ! with and without the cell's RT photon densities (Np present or not in compute_dust_precool)
    procedure(charge_routine), pointer, save :: charge_with_Np => null(), charge_without_Np => null()
    real(dp), dimension(0), save :: no_Np
    ! dust_debug: the charging paths taken (0 full solve, 1 uniform table, 2 served, 4 predicted) and, for
    ! every RTG_DBG_EVERY-th served or predicted bin, a full solve of the same inputs to compare with:
    ! the largest |d<Z>|, |dGamma|/Gamma and |dLambda|/Lambda seen, per path (rtg_debug_check)
    integer, parameter :: RTG_DBG_EVERY = 1000, RTG_DBG_REPORT = 100000
    integer(kind=8), save :: rtg_dbg_n(0:4) = 0
    real(dp), save :: rtg_dbg_max(3, 2) = 0d0      ! (dZ, dGamma, dLambda; served, predicted)
    ! .true. during the cooling solver's T(1 + 1e-5) call of an RTZ sub-step, and its T(1 - 1e-5) call
    ! with rtz_dCdT_central (rtgroups_derivative_calls)
    logical, save :: rtg_dT_calls = .false.
#if NGSD > 0
    ! NGSD=1: the GSD bins' emission per gram at the substep's dust temperature, and the CMB's absorbed power per gram
    ! (gsd_tdust; the IR group takes the difference) (gsd_precool's derivative calls)
    real(dp), dimension(1:max(ndust,1)), save :: gsd_pe = 0d0, gsd_pc = 0d0
    ! the bin whose grain energy terms gsd_grain_heat gives (gsd_precool sets them per bin; a module procedure, not an
    ! internal one passed to gsd_tdust: review B6): (Lambda - Gamma) w / M per gram, w, (a* / asize)^2, M [g cm^-3] and
    ! the collisional heating's law
    real(dp), save :: gh_extra = 0d0, gh_w = 0d0, gh_sc = 0d0, gh_rho = 1d0
    type(CollHeatPre), save :: gh_pre
#endif

contains
    pure elemental logical function finite_dp(x)
        ! ieee_is_finite without the IEEE module (whose USE costs an FPU-state save/restore per call of the
        ! procedure): false for NaN (x /= x) and +-Inf
        implicit none
        real(dp), intent(in) :: x
        finite_dp = (x == x) .and. (abs(x) <= huge(x))
    end function finite_dp

    subroutine store_pah_ion_fraction(dinfo, icell)
        ! Keep the ion fraction of each PAH bin of cell icell of the cooling vector (pah_fion_vec), from the
        ! charge distribution compute_dust_rad_rates has just set in dinfo
        implicit none
        class(DustChemistryInfo), intent(in) :: dinfo
        integer, intent(in) :: icell
        integer :: ii
        if (icell < 1 .or. icell > nvector) return
        do ii = 1, dinfo%npah
            pah_fion_vec(icell, ii) = 0d0
            if (pahbins_props(ii)%cation_start_idx <= pahbins_props(ii)%ncharge_states) &
                pah_fion_vec(icell, ii) = sum(dinfo%fcharge_pah(pahbins_props(ii)%cation_start_idx: &
                                                                pahbins_props(ii)%ncharge_states, ii))
        end do
    end subroutine store_pah_ion_fraction

    subroutine reset_cell_warm_starts()
        ! The guesses carried from one cell to the next (the ODE step of compute_dust_update, the grain-charge
        ! root of WDB06rt) start cold for one cell: with the cooling queue (cool_queue >= 1) a cell's result then
        ! does not depend on which cell was solved before it, i.e. on the rank that solves it or the order.
        ! The cold root search costs ~20% of the cooling in the WDB06rt H II box (a full bracketing per bin)
        implicit none
        last_h_ode = 0.0_dp
        if (allocated(rtg_Zguess)) rtg_Zguess = -huge(1d0)
    end subroutine reset_cell_warm_starts

    subroutine rtgroups_reset_warm(ncell)
        ! A new vector of ncell cells (rtz_solve_cooling): their warm states start cold. Only
        ! those cells' states and the no-cell slot (nvector + 1) are touched; a state is 84 + 2 NGROUPS
        ! reals (0.8 kB with 8 groups, most of them the prediction anchor), (nvector + 1) x ndust of them per rank.
        implicit none
        integer, intent(in) :: ncell
        if (allocated(rtg_warm)) then
            rtg_warm(1:min(ncell, nvector), :)%valid = .false.
            rtg_warm(1:min(ncell, nvector), :)%anchored = .false.
            rtg_warm(nvector + 1, :)%valid = .false.
            rtg_warm(nvector + 1, :)%anchored = .false.
        end if
        if (allocated(rtg_last)) rtg_last(:)%valid = .false.
        td_valid = .false.
    end subroutine rtgroups_reset_warm

    subroutine rtgroups_derivative_calls(on)
        ! WDB06rt: rtz_cool_step brackets the cooling solver's T(1 +- 1e-5) calls with on = .true.
        ! and .false. They need only dC/dT and have the inputs of the sub-step's precool solve but T
        ! (and, with rt_isIR, the dust IR emission it added to the IR group in between), so its bins
        ! are served from that solve's d/d ln T (rtg_served), instead of two more full solves whose
        ! warm-started roots need not agree.
        implicit none
        logical, intent(in) :: on
        rtg_dT_calls = on
    end subroutine rtgroups_derivative_calls

    subroutine compute_local_anisotropy_factor(dinfo,Fp,Np)
        ! Computes the local radiation anisotropy factor and solid angle 
        ! subtended by radiation sources based on the local radiation field
        ! dinfo --> the DustChemistryInfo instance to update with the computed values
        ! Fp --> the radiation flux vector (#/s/cm^2) for each radiation group
        ! Np --> the radiation energy density (#/cm^3) for each radiation group
        implicit none

        ! ---- Inputs -----
        class(DustChemistryInfo), intent(inout) :: dinfo
        real(dp), dimension(:,:), intent(in) :: Fp
        real(dp), dimension(:), intent(in) :: Np

        ! ---- Local variables ----
        integer :: i
        real(dp) :: rad_ani

        ! the groups at the floor (skipped below) are isotropic and get no solid angle
        dinfo%local_rad_ani = 0d0
        dinfo%local_solid_angle = 0d0
        if (all(Np.le.dinfo%smallNp)) return

        if (fixed_rad_ani .eq. -1d0) then
            do i = 1, size(Np)
                if (Np(i) .le. dinfo%smallNp) cycle
                rad_ani = sqrt(sum(Fp(:,i)**2d0)) / (Np(i) * dinfo%local_c)
                dinfo%local_rad_ani(i) = rad_ani
                dinfo%local_solid_angle(i) = 2d0 * pi * (1d0 + (1d0 - rad_ani)**2d0) 
            end do
        else
            dinfo%local_rad_ani = fixed_rad_ani
            dinfo%local_solid_angle = 2d0 * pi * (1d0 + (1d0 - fixed_rad_ani)**2d0)
        end if
    end subroutine compute_local_anisotropy_factor

    subroutine compute_dust_rad_rates(dinfo, G0, Tk, ne,&
                                        &dustAbs, dustSc, dustRp,&
                                        &pahAbs, pahSc, pahRp)
        ! Computes the dust and PAH radiative rates (absorption, 
        ! scattering, and radiation pressure) for each radiation group, 
        ! given the local dust properties and radiation field.
        ! dinfo --> the DustChemistryInfo instance containing the dust properties
        ! G0 --> local radiation field strength in units of the Habing field
        ! Tk --> local gas temperature (K)
        ! ne --> local electron density (cm^-3)
        ! dustAbs --> output array for dust absorption rates [1/s]
        ! dustSc --> output array for dust scattering rates [1/s]
        ! dustRp --> output array for dust radiation pressure rates [1/s]
        ! pahAbs --> output array for PAH absorption rates [1/s]
        ! pahSc --> output array for PAH scattering rates [1/s]
        ! pahRp --> output array for PAH radiation pressure rates [1/s]
        use pah_photoelectric_heating, only: interpolate_pah_charge_equilibrium, interpolate_pah_charge_all
        use dust_radiation, only: rad_dust_rate, rad_pah_rate

        implicit none

        ! ---- Inputs ----
        class(DustChemistryInfo), intent(inout) :: dinfo
        real(dp), intent(in) :: G0, Tk, ne
        ! ---- Outputs ----
        real(dp), dimension(:), intent(inout) :: dustAbs, dustSc, dustRp
        real(dp), dimension(:), intent(inout) :: pahAbs, pahSc, pahRp
        ! ---- Local variables ----
        integer :: ii, i, cs0, ns
        real(dp) :: nd(1:max(ndust,1)), npd(1:max(npah,1)), fi(1:max(npah,1)), ra, rs, rr

        ! 1. Compute and add the different dust radiative rates: rad_dust_rate of each group, with the
        !    number densities rho / m_grain once (the same quotients) and the same sums
        dustAbs = 0d0; dustSc = 0d0; dustRp = 0d0
        if (dinfo%ndust > 0) then
            do i = 1, ndust
                nd(i) = dinfo%rho_dust(i) / dustbins_props(i)%mgrain
            end do
            do ii = 1, dinfo%nGroups
                ra = 0d0; rs = 0d0; rr = 0d0
                do i = 1, ndust
                    ra = ra + dinfo%csa_dust(i,ii) * nd(i)
                    rs = rs + dinfo%css_dust(i,ii) * nd(i)
                    rr = rr + dinfo%csr_dust(i,ii) * nd(i)
                end do
                dustAbs(ii) = ra ! [1/s]
                dustSc (ii) = rs ! [1/s]
                dustRp (ii) = rr ! [1/s]
            end do
            dinfo%dustAbs = dustAbs
        end if

        ! 2. Compute the different PAH radiative rates
        pahAbs = 0d0; pahSc = 0d0; pahRp = 0d0
        if (dinfo%npah > 0) then
            ! Before we move onto computing the PAH contribution
            ! to absorption and scattering, we need to compute the
            ! PAH charge distribution, since the PAH cross-sections
            ! depend on the charge state
            ! TODO: currently we use the interpolation tables since
            ! it's sufficiently accurate and much faster, but we 
            ! could change to use the full calculation if we wanted
            ! every bin at once (log10 gamma once; bit-identical to the per-bin calls)
            call interpolate_pah_charge_all(dinfo%npah,G0,ne,Tk,dinfo%fcharge_pah)
            ! rad_pah_rate of each group, with each bin's ion fraction and number density once
            do i = 1, npah
                ns = pahbins_props(i)%ncharge_states
                cs0 = pahbins_props(i)%cation_start_idx
                if (cs0 <= ns) then
                    fi(i) = sum(dinfo%fcharge_pah(cs0:ns,i))
                else
                    fi(i) = 0d0
                end if
                npd(i) = dinfo%rho_pah(i) / pahbins_props(i)%mpah
            end do
            do ii = 1, dinfo%nGroups
                ra = 0d0; rs = 0d0; rr = 0d0
                do i = 1, npah
                    ra = ra + ((1d0-fi(i))*dinfo%csa_pah((i-1)*2+1,ii) + fi(i)*dinfo%csa_pah((i-1)*2+2,ii)) * npd(i)
                    rs = rs + ((1d0-fi(i))*dinfo%css_pah((i-1)*2+1,ii) + fi(i)*dinfo%css_pah((i-1)*2+2,ii)) * npd(i)
                    rr = rr + ((1d0-fi(i))*dinfo%csr_pah((i-1)*2+1,ii) + fi(i)*dinfo%csr_pah((i-1)*2+2,ii)) * npd(i)
                end do
                pahAbs(ii) = pahAbs(ii) + ra ! [1/s]
                pahSc (ii) = pahSc(ii) + rs ! [1/s]
                pahRp (ii) = pahRp(ii) + rr ! [1/s]
            end do
            dinfo%pahAbs = pahAbs
        end if

        ! 3. Add the contribution from dust and PAHs for the 
        !    returned absorption, scattering, and radiation pressure rates
        dustAbs = dustAbs + pahAbs
        dustSc = dustSc + pahSc
        dustRp = dustRp + pahRp
    end subroutine compute_dust_rad_rates

    subroutine compute_dust_precool(dinfo, G0_total, Tk, ne,&
                                    &nElement, xelem_ions, nH2, nCO, &
                                    & Np, rates_only)
        ! Pre-computes the dust and PAH cooling and heating rates for the given local conditions, 
        ! which can then be used in subsequent calls to compute_dust_coolrates to save computational time.
        ! dinfo --> the DustChemistryInfo instance to update with the computed rates
        ! G0_total --> local radiation field strength in units of the Habing field
        ! Tk --> local gas temperature (K)
        ! ne --> local electron density (cm^-3)
        ! nElement --> array of number densities for each element (cm^-3)
        ! xelem_ions --> array of ionization fractions for each element and ionization state
        ! nH2 --> local molecular hydrogen density (cm^-3)
        ! nCO --> local carbon monoxide density (cm^-3)
        ! Np --> the photon number density (#/cm^3) for each radiation group (dinfo%Erad: their energy density)
        use dust_charging, only: compute_Coulomb_focusing_ions, isrf_lookup, ISRF_ND, ISRF_DCHARGE
        use dust_photoelectric_heating, only: interpolate_dust_peh_rate
        use pah_photoelectric_heating, only: interpolate_pah_charge_equilibrium,&
                                            compute_pah_peh_equilibrium,&
                                            interpolate_pah_peh_equilibrium,&
                                            compute_pah_charge_equilibrium,&
                                            interpolate_pah_peh_all
        use dust_radiation, only: update_T_dust, serve_T_dust
        use dust_surface_chemistry, only: grain_h2_formation_rate
#ifdef RT
        use rt_parameters, only: rt_isIR
#ifdef RTZ
        use rt_parameters, only: rtz_equilibrium_test, rtz_single_cell_test
#endif
#endif

        implicit none

        ! ---- Inputs ----
        class(DustChemistryInfo), intent(inout) :: dinfo
        real(dp), intent(in) :: G0_total, Tk, ne
        real(dp), intent(in) :: nElement(:), xelem_ions(:,:)
        real(dp), intent(in) :: nH2, nCO
        real(dp), dimension(1:dinfo%nGroups), intent(in), optional :: Np
        logical, intent(in), optional :: rates_only   ! only the rates compute_dust_coolrates returns (not the Coulomb factors)

        ! ---- Local variables ----
        integer :: ii,j,jc
        integer :: i_neutral, i_charged   ! csa_pah row indices: neutral=2*ii-1, charged=2*ii
        real(dp) :: nHI
        logical :: skip_coulomb
        logical :: need_T, need_Z   ! the grain temperature, the grain charge, are used
        type(ChargeOut) :: co
        logical :: rec

        ! the grain-assisted ion recombination rates in the RTZ step's call at T only, not in the
        ! cooling solver's T(1 + 1e-5) call for the rates (rates_only)
        rec = dust_ion_recombination
        if (present(rates_only)) rec = rec .and. .not. rates_only

        ! the photon energy density of each group [erg/cm3], for the absorbed powers (T_dust, PAH PEH)
        if (present(Np)) dinfo%Erad = Np * dinfo%group_eV * eV2erg

#if NGSD > 0 && defined(RT)
        ! NGSD=1 with RT: the GSD bins' precool (gsd_precool); a call without the photons has no GSD counterpart yet
        ! (the no-RT path is on hold, DESIGN.md section 10)
        if (dinfo%ndust > 0 .and. .not. present(Np)) then
            write(*,*) 'CALIMA GSD: compute_dust_precool without the RT photons is not available with NGSD=1 and RT'
            call clean_stop()
        end if
        if (dinfo%ndust > 0) call gsd_precool(dinfo, G0_total, Tk, ne, nElement, xelem_ions, nH2, nCO, Np, rec)
        if (.false.) then
#else
        if (dinfo%ndust > 0) then
#endif
            do ii = 1, dinfo%ndust
                dinfo%n_dust(ii) = dinfo%rho_dust(ii) / dustbins_props(ii)%mgrain   ! grains per cm^3
            end do
            ! The grain temperature and charge only where something uses them: T_dust in the gas-grain
            ! collisional heating, H2 formation, the dust and PAH processes, the dust IR emission and
            ! the equilibrium-test output; the charge in those (through the T_dust balance), the PE
            ! heating and recombination cooling, the Coulomb factors, the grain-assisted recombination
            ! and charged sputtering. Otherwise both were solved in every RTZ substep and discarded
            ! (the TVA Draine drag solves its own charge, dust_radpressure).
            need_T = dust_coll_cooling .or. H2ondust .or. ndust_processes > 0 .or. npah_processes > 0
#ifdef RT
            need_T = need_T .or. rt_isIR
#ifdef RTZ
            need_T = need_T .or. rtz_equilibrium_test > 0 .or. rtz_single_cell_test
#endif
#endif
            need_Z = need_T .or. dust_pe_heating .or. Coulomb_precompute .or. dust_ion_recombination &
                     .or. dust_sputtering_charge
            ! 1. Compute the equilibrium dust charge
            co%has_pe = .false.
            co%has_alpha = .false.
            co%want_alpha = rec
            co%Dmode = 0
            co%alpha = 0d0
            if (need_Z) then
                ! the charging routines of the run's charging_model, chosen once (charge_select)
                if (.not. associated(charge_with_Np)) call charge_select()
                if (present(Np)) then
                    call charge_with_Np(dinfo, G0_total, Tk, ne, nElement, xelem_ions, Np, co)
                else
                    call charge_without_Np(dinfo, G0_total, Tk, ne, nElement, xelem_ions, no_Np, co)
                end if
            end if
            if (rec .and. co%has_alpha) then
                ! grain-assisted X+ -> X per X+ ion [s^-1]: sum over the bins of n_grain alpha (dust bins only)
                dinfo%rec_ion_rate = 0d0
                do ii = 1, dinfo%ndust
                    if (dinfo%rho_dust(ii) <= 0d0) cycle
                    do j = 1, RTG_NRI
                        dinfo%rec_ion_rate(RI_ATOMIC(j)) = dinfo%rec_ion_rate(RI_ATOMIC(j)) + dinfo%n_dust(ii)*co%alpha(j, ii)
                    end do
                end do
            end if

            ! 2. If needed, precompute the Coulomb factors, for compute_dust_update: not in a call for
            ! the rates only (the cooling solver's T(1 + 1e-5) call), whose factors differ from those
            ! at T only to first order; only of the bins whose factors a dust process reads (need_coulomb,
            ! dust_init), the others stay 1. The collisional heating (update_T_dust) does not read them.
            skip_coulomb = .false.
            if (present(rates_only)) skip_coulomb = rates_only
            if (.not. skip_coulomb) then
                dinfo%Coulomb_factor = 1d0
                if (Coulomb_precompute) then
                    ! up to the highest impactor charge a process reads (coulomb_jmax, dust_init); above, 1
                    jc = max(-1, min(dinfo%nion_charges, coulomb_jmax))
                    do ii = 1, dinfo%ndust
                        if (.not. dustbins_props(ii)%need_coulomb) cycle
                        call compute_Coulomb_focusing_ions(ii,Tk,dinfo%Z_dust(ii),dinfo%Z_sigma(ii),jc,&
                                                           dinfo%Coulomb_factor(ii,-1:jc))
                        ! the low impactor charges over the exact P(Z), where the Gaussian of <Z> and sigma_Z
                        ! misses the tail at the opposite sign (small grains in cold gas): the charging
                        ! routine's correction (Dmode 1) or factors (Dmode 2)
                        do j = 1, ISRF_ND
                            if (ISRF_DCHARGE(j) > jc) cycle
                            if (co%Dmode(ii) == 1) then
                                dinfo%Coulomb_factor(ii, ISRF_DCHARGE(j)) = &
                                    max(dinfo%Coulomb_factor(ii, ISRF_DCHARGE(j)) * co%D(j, ii), 1d-10)
                            else if (co%Dmode(ii) == 2) then
                                dinfo%Coulomb_factor(ii, ISRF_DCHARGE(j)) = max(co%D(j, ii), 1d-10)
                            end if
                        end do
                    end do
                end if
            end if

            ! 3. Compute the equilibrium dust photoelectric heating and recombination cooling rates
            if (dust_pe_heating .and. co%has_pe) then
                dinfo%Pinj_dust(1:dinfo%ndust) = co%Pinj(1:dinfo%ndust)
                dinfo%Prec_dust(1:dinfo%ndust) = co%Prec(1:dinfo%ndust)
            elseif (dust_pe_heating) then
                do ii = 1, dinfo%ndust
                    call interpolate_dust_peh_rate(ii,G0_total,ne,Tk,&
                                                    &dinfo%Pinj_dust(ii),&
                                                    &dinfo%Prec_dust(ii))
                end do
            end if

            ! 4. Compute the internal energy of the dust grain considering all heating and cooling processes
            if (.not. need_T) then
                ! nothing uses T_dust, P_rad or the collisional heating (0 without dust_coll_cooling)
            else if (td_served()) then
                ! the cooling solver's T(1 +- 1e-5) call: first order from the last update_T_dust
                call serve_T_dust(td_lin,Tk,dinfo%Prec_dust(:),dinfo%Pinj_dust(:),dinfo%Z_dust(:),dinfo%Pcoll_dust(:),&
                                  dinfo%Prad_dust(:),dinfo%T_dust(:))
            else
                if (.not. allocated(td_lin)) allocate(td_lin(1:dinfo%ndust), td_nel(size(nElement)), &
                                                      td_xion(size(xelem_ions,1), size(xelem_ions,2)))
                if (present(Np)) then
                    call update_T_dust(dinfo%G0_background,dinfo%Pcoll_dust(:),dinfo%Prec_dust(:),dinfo%Pinj_dust(:),dinfo%Prad_dust(:),&
                                        dinfo%T_dust(:),ne,nElement(:),xelem_ions(:,:),nH2,nCO,Tk,dinfo%Z_dust(:),&
                                        dinfo%Erad,dinfo%csa_dust(:,:),lin=td_lin)
                    if (.not. allocated(td_Erad)) allocate(td_Erad(dinfo%nGroups))
                    td_Erad = dinfo%Erad
                    td_G0 = dinfo%G0_background
                else
                    call update_T_dust(G0_total,dinfo%Pcoll_dust(:),dinfo%Prec_dust(:),dinfo%Pinj_dust(:),dinfo%Prad_dust(:),&
                                        dinfo%T_dust(:),ne,nElement(:),xelem_ions(:,:),nH2,nCO,Tk,dinfo%Z_dust(:),&
                                        lin=td_lin)
                    td_G0 = G0_total
                end if
                td_valid = .true.
                td_hasNp = present(Np)
                td_T = Tk
                td_ne = ne
                td_nH2 = nH2
                td_nCO = nCO
                td_nel = nElement
                td_xion = xelem_ions
            end if

            ! 5. Now convert all the rates from erg/s per grain to erg/s/cm3
            do ii = 1, dinfo%ndust
                dinfo%Pcoll_dust(ii) = dinfo%Pcoll_dust(ii) * dinfo%n_dust(ii)
                ! print*,'ii,dinfo%Pcoll_dust(ii),dinfo%n_dust(ii): ',ii,dinfo%Pcoll_dust(ii),dinfo%n_dust(ii)
                dinfo%Prec_dust(ii) = dinfo%Prec_dust(ii) * dinfo%n_dust(ii)
                dinfo%Pinj_dust(ii) = dinfo%Pinj_dust(ii) * dinfo%n_dust(ii)
                dinfo%Prad_dust(ii) = dinfo%Prad_dust(ii) * dinfo%n_dust(ii)
            end do

            ! 6. Compute the H2 formation rate on dust grains
            if (H2ondust) then
                nHI = nElement(1) * xelem_ions(1,1)
                dinfo%H2_formation_rate = grain_h2_formation_rate(nHI,nElement(1),Tk,dinfo%rho_dust(:),dinfo%T_dust(:))
            end if
        end if

        if (dinfo%npah > 0) then
            ! 7. Compute the PAH PEH model
            if (pah_pe_heating .and. present(Np)) then
                if (pah_pe_heating_isrf) then
                    ! We have rt, but we want to just use the ISRF-averaged model: every bin at once
                    ! (log10 gamma and the attachment rate once; bit-identical to the per-bin calls)
                    call interpolate_pah_peh_all(dinfo%npah,G0_total,ne,Tk,dinfo%fcharge_pah,&
                                                 dinfo%Pabs_pah(:,1),dinfo%Pinj_pah,dinfo%Prad_pah,dinfo%Prec_pah)
                else
                    ! We want the PAH PEH also have rt, so we use the full model
                    do ii = 1, dinfo%npah
                        i_neutral = 2*ii - 1  ! row for neutral PAH cross-sections in csa_pah
                        i_charged = 2*ii      ! row for charged PAH cross-sections in csa_pah
                        ! Consider the contribution from the UV background first
                        call interpolate_pah_peh_equilibrium(ii,dinfo%G0_background,&
                                                            ne,Tk,dinfo%fcharge_pah(:,ii),&
                                                            dinfo%Pabs_pah(ii,1),dinfo%Pinj_pah(ii),&
                                                            dinfo%Prad_pah(ii),dinfo%Prec_pah(ii))
                        ! As for the grains: the recombination cooling is added once, by the full
                        ! model below, at the charge state of the total field
                        dinfo%Prec_pah(ii) = 0d0
                        ! And now the full model for the local radiation field
                        call compute_pah_peh_equilibrium(ii,dinfo%csa_pah(i_neutral,:),&
                                                            dinfo%csa_pah(i_neutral,:),&
                                                            dinfo%csa_pah(i_charged,:),&
                                                            dinfo%csa_pah(i_charged,:),&
                                                            dinfo%nGroups,dinfo%local_solid_angle(:),&
                                                            Np(:),dinfo%group_eV(:),dinfo%Erad(:),&
                                                            dinfo%local_c,Tk,ne,dinfo%fcharge_pah(:,ii),&
                                                            dinfo%Pabs_pah(ii,:),dinfo%Pinj_pah(ii),&
                                                            dinfo%Prad_pah(ii),dinfo%Prec_pah(ii))
                    end do
                end if
            else if (pah_pe_heating) then
                ! We want PAH PEH but don't have rt
                do ii = 1, dinfo%npah
                    call interpolate_pah_peh_equilibrium(ii,dinfo%G0_background,&
                                                        ne,Tk,dinfo%fcharge_pah(:,ii),&
                                                        dinfo%Pabs_pah(ii,1),dinfo%Pinj_pah(ii),&
                                                        dinfo%Prad_pah(ii),dinfo%Prec_pah(ii))
                end do
            else if (present(Np)) then
                ! We don't want PAH PEH but have rt, so we still want to compute the PAH charge distribution
                do ii = 1, dinfo%npah
                    i_neutral = 2*ii - 1
                    i_charged = 2*ii
                    call compute_pah_charge_equilibrium(ii,dinfo%csa_pah(i_neutral,:),&
                                                        dinfo%csa_pah(i_neutral,:),&
                                                        dinfo%csa_pah(i_charged,:),&
                                                        dinfo%csa_pah(i_charged,:),&
                                                        dinfo%nGroups,dinfo%local_solid_angle(:),&
                                                        Np(:),dinfo%group_eV(:),dinfo%local_c,&
                                                        Tk,ne,dinfo%fcharge_pah(:,ii))
                end do
            else
                ! We don't want PAH PEH but don't have rt, so we just interpolate
                ! the ISRF-averaged PAH charge tables
                do ii = 1, dinfo%npah
                    call interpolate_pah_charge_equilibrium(ii,G0_total,ne,Tk,&
                       &dinfo%fcharge_pah(:,ii))
                end do
            end if

            ! 8. Now convert from erg/s to erg/s/cm3
            do ii = 1, dinfo%npah
                dinfo%n_pah(ii) = dinfo%rho_pah(ii) / pahbins_props(ii)%mpah
                dinfo%Pabs_pah(ii,:) = dinfo%Pabs_pah(ii,:) * dinfo%n_pah(ii)
                dinfo%Pinj_pah(ii) = dinfo%Pinj_pah(ii) * dinfo%n_pah(ii)
                dinfo%Prad_pah(ii) = dinfo%Prad_pah(ii) * dinfo%n_pah(ii)
                dinfo%Prec_pah(ii) = dinfo%Prec_pah(ii) * dinfo%n_pah(ii)
            end do
        end if
    contains


        logical function td_served()
            ! same inputs as the last update_T_dust but T, within RTG_SERVE in ln T (and the
            ! recombination and photoelectric terms and the grain charge, which serve_T_dust takes to
            ! first order). In the cooling solver's T(1 +- 1e-5) calls (rtg_dT_calls) the photon field
            ! may differ: with rt_isIR the precool adds the dust IR emission to the IR group in between.
            ! They are served as the grain charge is, so dC/dT is a derivative in T only.
            real(dp) :: x
            td_served = .false.
            if (.not. td_valid .or. (td_hasNp .neqv. present(Np))) return
            x = Tk/td_T
            if (x > RTG_SERVE_HI .or. x < RTG_SERVE_LO) return
            ! the derivative calls have the precool's other inputs by construction (as in rtg_served)
            if (rtg_dT_calls) then
                td_served = .true.
                return
            end if
            if (ne /= td_ne .or. nH2 /= td_nH2 .or. nCO /= td_nCO) return
            if (present(Np)) then
                if (dinfo%G0_background /= td_G0) return
                if (.not. rtg_dT_calls .and. any(dinfo%Erad /= td_Erad)) return
            else
                if (G0_total /= td_G0) return
            end if
            if (any(nElement /= td_nel) .or. any(xelem_ions /= td_xion)) return
            td_served = .true.
        end function td_served


    end subroutine compute_dust_precool

#if NGSD > 0 && defined(RT)
    subroutine gsd_precool(dinfo, G0_total, Tk, ne, nElement, xelem_ions, nH2, nCO, Np, rec)
        ! compute_dust_precool's dust bins with NGSD=1 and the RT photons (RAMSES process 5; the mirror: pyCALIMA
        ! gsd.cell.precool with grain_energy=True; CALIMA_GSD_dev studies/ramses_p5_20261130, DESIGN.md section 2.3):
        !  1. each chain's area nodes a* and weights w (dust_gsd_charging, from the closure's pieces) into the record;
        !  2. the charge at a* (charge_rtgroups, its GSD bins), per grain; the grain-assisted recombination w alpha;
        !  3. the Coulomb factors of the ODE's consumers at a* (WD99 over a*'s charge; staging's law, labelled);
        !  4. the dust temperature per gram (dust_gsd_optics): the absorbed power, the RT optics' blend (dinfo%csa_dust,
        !     rtz_cool_step) times the groups' energy, plus the background's and the CMB's at dinfo%T_cmb per gram (the
        !     IR group's source the net emission, Pe(T_d) - Pe(T_cmb)); with the grains' energy terms,
        !     (Lambda - Gamma) w / M and the collisional heating (staging's BH80 and hot-gas law of the bin at a*'s
        !     potential, times (a* / asize)^2: labelled) w / M;
        !  5. per volume: Gamma, Lambda and the collisional heating times w, the emission per gram times M;
        !  6. H2 formation on the area pi w a*^2.
        ! With growth (gsd_growth, RAMSES process 3b) the record also keeps, per bin, P(Z) at a* (charge_rtgroups, right
        ! after its solve; the bins without one, from the compact no-photon table or WDB06isrf, their <Z> and sigma:
        ! the Gaussian, labelled), the T_d of the empty bins (radiative: the mirror's balance has no energy terms
        ! without grains) and the bare fraction at every bin's T_d (the mirror's bare_fraction_h09: n_O = nElement(8),
        ! the local field G0_total, the gas T).
        ! The cooling solver's T(1 +- 1e-5) calls (rtg_dT_calls) keep the substep's a*, w, T_d and emission; the charge
        ! is served (charge_rtgroups) and the collisional heating taken at their T_gas.
        ! F22 (the user's decision of 2026-12-10; notes/staging_findings.md F22): a cell without RT photons (every
        ! photo-active group at or below dinfo%smallNp: dust_charging's gsd_photo_active, the UV groups, the user's
        ! choice of 2026-12-11, so the IR group alone does not count; rtgroups_gsd_photo has the threshold and why
        ! photodetachment is left out of it) and without a UV background (G0_background 0) has no photoprocess. Its
        ! charge is collisional only: charge_rtgroups solves it with no photons in any group (Npc = 0), not from the
        ! compact table, so it has no photoemission and no photoelectric heating (Gamma = 0), and its P(Z), cap and
        ! samples are the solve's; the Coulomb-explosion samples take no photons; the bare fraction has no
        ! photodesorption (gsd_bare_fraction's dark: no ice-free surface below 100 K). T_d keeps the CMB and every
        ! group's absorbed power (dinfo%Erad: the masked groups', such as the IR group's; the others' at most
        ! smallNp's).
        ! With a UV background and no RT photons the charge is the compact table at the background's G0, as before.
        use dust_gsd_update, only: gsd_nchain, chains, chain_d1, gsd_law_on, chain_law
        use dust_gsd_exchange, only: gsd_bare_fraction, gsd_growth_stick, gsd_growth_vbar
        use dust_gsd_pieces, only: gsd_pieces_t, gsd_pieces, GSD_NBMAX
        use dust_gsd_charging, only: gsd_area_nodes
        use dust_gsd_optics, only: gsd_tdust, gsd_bg_power
        use dust_cooling, only: CollHeatPre, coll_heating_prepare, coll_heating_eval, bh80_unit_flux
        use dust_charging, only: compute_Coulomb_focusing_ions, ISRF_DCHARGE, gsd_photo_active
        use dust_surface_chemistry, only: grain_h2_formation_rate
        use rt_parameters, only: rt_isIR
        use dust_commons, only: sigca_dust
#ifdef RTZ
        use rt_parameters, only: rtz_equilibrium_test, rtz_single_cell_test, rtz_include_dust_recombination
        use dust_charging, only: rtgroups_gsd_neff, rtgroups_gsd_ions, rtgroups_gsd_dz
#endif
        implicit none
        class(DustChemistryInfo), intent(inout) :: dinfo
        real(dp), intent(in) :: G0_total, Tk, ne
        real(dp), intent(in) :: nElement(:), xelem_ions(:,:)
        real(dp), intent(in) :: nH2, nCO
        real(dp), dimension(1:dinfo%nGroups), intent(in) :: Np
        logical, intent(in) :: rec
        type(ChargeOut) :: co
        type(gsd_pieces_t) :: P
        real(dp), dimension(1:GSD_NBMAX) :: Nb, as, ws
        real(dp), dimension(1:ndust) :: area
        real(dp) :: power, pbg, ubg, Td, Pe, Pc, flux_bh80, d1, Zeff, nHI
        real(dp), dimension(1:size(nElement)) :: n_z1, m_z1
        integer :: ic, i, j, g, jc, jd, ii
        logical :: need_T, need_Z, dT_call, f22
        real(dp), dimension(-1:1) :: dg1
        real(dp), dimension(1:dinfo%nGroups) :: Npc
        real(dp), dimension(-1:dinfo%nion_charges) :: cfb   ! a bin's Coulomb factors (contiguous: CODE B9 d)

        dT_call = rtg_dT_calls
        ! F22: no RT photons in the photo-active groups and no UV background -> every photon group of the charge and
        ! the samples is empty
        if (allocated(gsd_photo_active)) then
            f22 = all(Np .le. dinfo%smallNp .or. .not. gsd_photo_active) .and. dinfo%G0_background <= 0d0
        else
            f22 = all(Np .le. dinfo%smallNp) .and. dinfo%G0_background <= 0d0
        end if
        Npc = Np
        if (f22) Npc = 0d0
        do ii = 1, ndust
            dinfo%n_dust(ii) = dinfo%rho_dust(ii) / dustbins_props(ii)%mgrain
        end do
        need_T = dust_coll_cooling .or. H2ondust .or. ndust_processes > 0 .or. npah_processes > 0 .or. rt_isIR .or. &
            & gsd_growth
#ifdef RTZ
        need_T = need_T .or. rtz_equilibrium_test > 0 .or. rtz_single_cell_test
#endif
        ! (the Coulomb explosion's samples take the substep's charge solve: review B1)
        need_Z = need_T .or. dust_pe_heating .or. Coulomb_precompute .or. dust_ion_recombination .or. &
            & gsd_coulomb_explosion

        ! 1. the area nodes (the substep's: kept in its derivative calls)
        if (.not. dT_call) then
            do ic = 1, gsd_nchain
                j = chain_d1(ic)
                do i = 1, chains(ic)%nb
                    Nb(i) = dinfo%gsd_nt(npah + j + i - 1) / dustbins_props(j + i - 1)%mgrain
                    ! a bin with no mass is empty (merged audit CODE B4: no closure spike at the lower edge)
                    if (dinfo%rho_dust(j + i - 1) <= 0d0) Nb(i) = 0d0
                end do
                call gsd_pieces(chains(ic), Nb(1:chains(ic)%nb), dinfo%rho_dust(j:j + chains(ic)%nb - 1), P)
                call gsd_area_nodes(chains(ic), Nb(1:chains(ic)%nb), P, as, ws)
                dinfo%gsd_astar(j:j + chains(ic)%nb - 1) = as(1:chains(ic)%nb)
                dinfo%gsd_w(j:j + chains(ic)%nb - 1) = ws(1:chains(ic)%nb)
            end do
        end if
        area = pi * dinfo%gsd_w * dinfo%gsd_astar**2

        ! 2. the charge at the area nodes, per grain
        co%has_pe = .false.
        co%has_alpha = .false.
        co%want_alpha = rec
        co%Dmode = 0
        co%alpha = 0d0
        co%Pinj = 0d0
        co%Prec = 0d0
        if (need_Z) then
            if (.not. associated(charge_with_Np)) call charge_select()
            call charge_with_Np(dinfo, G0_total, Tk, ne, nElement, xelem_ions, Npc, co)
        end if
        if (gsd_growth .and. .not. dT_call) then
            ! the growth law's charge record: the bins whose charge left no P(Z) (charge_rtgroups: kind 1 from a solve,
            ! kept where the charge was served; none from the compact no-photon table, WDB06isrf, or a P(Z) wider than
            ! GSD_NPZ) take their <Z> and sigma (Gaussian)
            do ii = 1, ndust
                if (dinfo%gsd_pz_kind(ii) == 1) cycle
                dinfo%gsd_pz_kind(ii) = 2
                dinfo%gsd_pz_zm(ii) = dinfo%Z_dust(ii)
                dinfo%gsd_pz_zs(ii) = dinfo%Z_sigma(ii)
                dinfo%gsd_pz_T(ii) = Tk
            end do
        end if
        if (rec .and. co%has_alpha .and. .not. gsd_growth) then
            dinfo%rec_ion_rate = 0d0
            do ii = 1, ndust
                if (dinfo%rho_dust(ii) <= 0d0) cycle
                do j = 1, RTG_NRI
                    dinfo%rec_ion_rate(RI_ATOMIC(j)) = dinfo%rec_ion_rate(RI_ATOMIC(j)) + dinfo%gsd_w(ii)*co%alpha(j, ii)
                end do
            end do
        end if

        ! 2b. the main call's charges, for the collisions; the Coulomb-explosion samples of every chain (not in the
        !     derivative calls)
        if (.not. dT_call) then
            dinfo%gsd_zm = dinfo%Z_dust(1:ndust)
            dinfo%gsd_zs = dinfo%Z_sigma(1:ndust)
        end if
        if (gsd_coulomb_explosion .and. .not. dT_call) then
            if (gsd_law_on) then
                call disruption_samples()
            else
                call explosion_samples()
            end if
        end if

        ! 3. the Coulomb factors at a* (not in the derivative calls)
        if (.not. dT_call) then
            dinfo%Coulomb_factor = 1d0
            if (Coulomb_precompute) then
                jc = max(-1, min(dinfo%nion_charges, coulomb_jmax))
                do ii = 1, ndust
                    if (.not. dustbins_props(ii)%need_coulomb) cycle
                    cfb(-1:jc) = dinfo%Coulomb_factor(ii,-1:jc)
                    call compute_Coulomb_focusing_ions(ii, Tk, dinfo%Z_dust(ii), dinfo%Z_sigma(ii), jc, cfb(-1:jc), &
                                                       a_cm=dinfo%gsd_astar(ii))
                    dinfo%Coulomb_factor(ii,-1:jc) = cfb(-1:jc)
                    do jd = 1, ISRF_ND
                        if (ISRF_DCHARGE(jd) > jc) cycle
                        if (co%Dmode(ii) == 1) then
                            dinfo%Coulomb_factor(ii, ISRF_DCHARGE(jd)) = &
                                max(dinfo%Coulomb_factor(ii, ISRF_DCHARGE(jd)) * co%D(jd, ii), 1d-10)
                        else if (co%Dmode(ii) == 2) then
                            dinfo%Coulomb_factor(ii, ISRF_DCHARGE(jd)) = max(co%D(jd, ii), 1d-10)
                        end if
                    end do
                end do
            end if
        end if

        ! 4.-5. the dust temperature per gram, and the rates per volume
        if (dust_coll_cooling) flux_bh80 = bh80_unit_flux(nElement, xelem_ions)
        do ii = 1, ndust
            dinfo%Pinj_dust(ii) = 0d0
            dinfo%Prec_dust(ii) = 0d0
            dinfo%Pcoll_dust(ii) = 0d0
            dinfo%Prad_dust(ii) = 0d0
            if (dinfo%rho_dust(ii) <= 0d0) then
                if (gsd_growth .and. .not. dT_call) call empty_tdust()
                cycle
            end if
            if (dust_pe_heating) then
                dinfo%Pinj_dust(ii) = dinfo%gsd_w(ii) * co%Pinj(ii)
                dinfo%Prec_dust(ii) = dinfo%gsd_w(ii) * co%Prec(ii)
            end if
            if (.not. need_T) cycle
            ! the collisional heating of a grain at a*: the bin's law at a*'s potential (charge Z a* -> Z asize / a*),
            ! times (a* / asize)^2
            gh_sc = (dinfo%gsd_astar(ii) / dustbins_props(ii)%asize_cm)**2
            gh_w = dinfo%gsd_w(ii)
            gh_rho = dinfo%rho_dust(ii)
            if (dust_coll_cooling) then
                Zeff = dinfo%Z_dust(ii) * dustbins_props(ii)%asize_cm / dinfo%gsd_astar(ii)
                call coll_heating_prepare(ii, ne, nElement, xelem_ions, nH2, nCO, flux_bh80, Tk, Zeff, gh_pre)
            end if
            if (dT_call) then
                Td = dinfo%T_dust(ii)
                Pe = gsd_pe(ii)
                Pc = gsd_pc(ii)
            else
                power = 0d0
                do g = 1, dinfo%nGroups
                    power = power + dinfo%Erad(g) * dinfo%csa_dust(ii, g)
                end do
                call gsd_bg_power(ii, dinfo%gsd_ko(ii), dinfo%gsd_to(ii), pbg, ubg)
                power = power / dustbins_props(ii)%mgrain + dinfo%G0_background * pbg
                gh_extra = (dinfo%Prec_dust(ii) - dinfo%Pinj_dust(ii)) / dinfo%rho_dust(ii)
                if (dust_coll_cooling .or. dust_pe_heating) then
                    call gsd_tdust(ii, dinfo%gsd_ko(ii), dinfo%gsd_to(ii), power, dinfo%T_cmb, Td, Pe, Pc, &
                        & heat=gsd_grain_heat)
                else
                    call gsd_tdust(ii, dinfo%gsd_ko(ii), dinfo%gsd_to(ii), power, dinfo%T_cmb, Td, Pe, Pc)
                end if
                dinfo%T_dust(ii) = Td
                gsd_pe(ii) = Pe
                gsd_pc(ii) = Pc
            end if
            ! the IR group's source: the net emission (the CMB's absorption is no RT group's; dust_gsd_optics)
            dinfo%Prad_dust(ii) = max(Pe - Pc, 0d0) * dinfo%rho_dust(ii)
            if (dust_coll_cooling) dinfo%Pcoll_dust(ii) = dinfo%gsd_w(ii) * gh_sc * coll_heating_eval(gh_pre, Td)
        end do

        ! 5b. the bare fraction at every bin's T_d (growth)
        if (gsd_growth .and. .not. dT_call) then
            do ii = 1, ndust
                dinfo%gsd_fbare(ii) = gsd_bare_fraction(max(nElement(8), 0d0), Tk, G0_total, dinfo%T_dust(ii), dark=f22)
            end do
        end if

        ! 5c. growth (review P3): an ion that hits a grain sticks (the growth law's alpha s) or recombines and leaves,
        ! never both. The grain-assisted recombination w alpha of an ion whose element the bin's chain takes up is
        ! scaled by 1 - alpha s (gsd_growth_stick, at the bin's T_d and bare fraction); on RTZ's WD01-fit path (no
        ! dust_ion_recombination) the growth's uptake of the singly charged ions, sum_b area_b vbar alpha s D_1,b per ion
        ! (D_1 from the bin's charge record, as gsd_charge_focus takes it), comes off the fit's X+ -> X (rtz_cooling_module,
        ! floored at 0). The partners' alpha s is an upper bound on their sticking (labelled; gsd_growth_stick).
        if (gsd_growth) then
            if (rec .and. co%has_alpha) then
                dinfo%rec_ion_rate = 0d0
                do ic = 1, gsd_nchain
                    do ii = chain_d1(ic), chain_d1(ic) + chains(ic)%nb - 1
                        if (dinfo%rho_dust(ii) <= 0d0) cycle
                        do j = 1, RTG_NRI
                            dinfo%rec_ion_rate(RI_ATOMIC(j)) = dinfo%rec_ion_rate(RI_ATOMIC(j)) + dinfo%gsd_w(ii) * &
                                & co%alpha(j, ii) * (1d0 - gsd_growth_stick(ic, RI_ATOMIC(j), Tk, dinfo%T_dust(ii), &
                                & dinfo%gsd_fbare(ii)))
                        end do
                    end do
                end do
            end if
#ifdef RTZ
            if (.not. dT_call) then
                dinfo%gsd_ion_stick = 0d0
                if (rtz_include_dust_recombination .and. .not. dust_ion_recombination) then
                    do ic = 1, gsd_nchain
                        do ii = chain_d1(ic), chain_d1(ic) + chains(ic)%nb - 1
                            if (dinfo%rho_dust(ii) <= 0d0) cycle
                            d1 = 1d0
                            if (dinfo%gsd_pz_kind(ii) == 1) then
                                d1 = rtgroups_gsd_dz(dinfo%gsd_astar(ii), dinfo%gsd_pz_T(ii), 1d0, dinfo%gsd_pz_lo(ii), &
                                    & dinfo%gsd_pz_n(ii), dinfo%gsd_pz(:, ii))
                            else if (dinfo%gsd_pz_kind(ii) == 2) then
                                dg1 = 1d0
                                call compute_Coulomb_focusing_ions(ii, dinfo%gsd_pz_T(ii), dinfo%gsd_pz_zm(ii), &
                                    & dinfo%gsd_pz_zs(ii), 1, dg1, a_cm=dinfo%gsd_astar(ii))
                                d1 = dg1(1)
                            end if
                            do j = 1, RTG_NRI
                                dinfo%gsd_ion_stick(RI_ATOMIC(j)) = dinfo%gsd_ion_stick(RI_ATOMIC(j)) + area(ii) * d1 * &
                                    & gsd_growth_vbar(ic, RI_ATOMIC(j), Tk) * gsd_growth_stick(ic, RI_ATOMIC(j), Tk, &
                                    & dinfo%T_dust(ii), dinfo%gsd_fbare(ii))
                            end do
                        end do
                    end do
                end if
            end if
#endif
        end if

        ! 6. H2 formation on the grains' area
        if (H2ondust) then
            nHI = nElement(1) * xelem_ions(1,1)
            dinfo%H2_formation_rate = grain_h2_formation_rate(nHI, nElement(1), Tk, dinfo%rho_dust(:), dinfo%T_dust(:), &
                                                              area=area)
        end if
#ifdef RTZ
        ! the single-cell replay's trace (tests gsd_p5_onecell): per main call the cell ('GSD5 cell': T, n_e, the
        ! solve's ions n_eff, 0 and n(He++), c_red, G0_bg, G0_total, N_g, egy, E_rad, then per element the z = 1 ion
        ! density and mass that n_eff sums: rtgroups_gsd_ions) and per bin ('GSD5 bin': i, N, M, a*, w, the
        ! solve's <Z>, sigma, Gamma, Lambda + auto, discrete, s, the blend's optical bin and weight, the absorbed power,
        ! the energy terms per gram at T_d, T_d, the emission per gram, the collisional heating and the IR group's net
        ! emission per volume, T_cmb and the CMB's absorbed power per gram; 'GSD5 csa': i, the blended csa and the
        ! two pseudo-bins' rows; with growth 'GSD5 rec': P3's rates)
        if (rtz_single_cell_test .and. .not. dT_call) then
            call rtgroups_gsd_ions(nElement, xelem_ions, n_z1, m_z1)
            write(*,'(A,*(ES25.16E3))') 'GSD5 cell ', Tk, ne, rtgroups_gsd_neff(nElement, xelem_ions), 0d0, &
                nElement(2)*xelem_ions(2,3), dinfo%local_c, dinfo%G0_background, G0_total, Np, dinfo%group_eV, dinfo%Erad, &
                n_z1, m_z1
            do ii = 1, ndust
                if (dinfo%rho_dust(ii) <= 0d0) cycle
                gh_extra = (dinfo%Prec_dust(ii) - dinfo%Pinj_dust(ii)) / dinfo%rho_dust(ii)
                gh_sc = (dinfo%gsd_astar(ii) / dustbins_props(ii)%asize_cm)**2
                gh_w = dinfo%gsd_w(ii)
                gh_rho = dinfo%rho_dust(ii)
                if (dust_coll_cooling) then
                    Zeff = dinfo%Z_dust(ii) * dustbins_props(ii)%asize_cm / dinfo%gsd_astar(ii)
                    call coll_heating_prepare(ii, ne, nElement, xelem_ions, nH2, nCO, flux_bh80, Tk, Zeff, gh_pre)
                end if
                power = 0d0
                do g = 1, dinfo%nGroups
                    power = power + dinfo%Erad(g) * dinfo%csa_dust(ii, g)
                end do
                call gsd_bg_power(ii, dinfo%gsd_ko(ii), dinfo%gsd_to(ii), pbg, ubg)
                power = power / dustbins_props(ii)%mgrain + dinfo%G0_background * pbg
                write(*,'(A,I4,*(ES25.16E3))') 'GSD5 bin ', ii, dinfo%gsd_nt(npah + ii) / dustbins_props(ii)%mgrain, &
                    dinfo%rho_dust(ii), dinfo%gsd_astar(ii), dinfo%gsd_w(ii), rtg_last_out(ii), dinfo%gsd_s(ii), &
                    dble(dinfo%gsd_ko(ii)), dinfo%gsd_to(ii), power, gsd_grain_heat(dinfo%T_dust(ii)), dinfo%T_dust(ii), &
                    gsd_pe(ii), dinfo%Pcoll_dust(ii), dinfo%Prad_dust(ii), dinfo%T_cmb, gsd_pc(ii)
                write(*,'(A,I4,*(ES25.16E3))') 'GSD5 csa ', ii, dinfo%csa_dust(ii,:), sigca_dust(dinfo%gsd_ko(ii),:), &
                    sigca_dust(dinfo%gsd_ko(ii) + 1,:)
            end do
            if (gsd_coulomb_explosion) then
                do ic = 1, gsd_nchain
                    write(*,'(A,2I4,*(ES25.16E3))') 'GSD5 expl ', ic, dinfo%gsd_xn(ic), &
                        dinfo%gsd_xa(1:dinfo%gsd_xn(ic), ic), dinfo%gsd_xk(1:dinfo%gsd_xn(ic), ic)
                    ! the disruption law's samples: per sample its top, channel, first step charge and number of steps,
                    ! then the steps' ln k_n
                    if (gsd_law_on) then
                        write(*,'(A,2I4,*(I12))') 'GSD5 xlaw ', ic, dinfo%gsd_xn(ic), &
                            (dinfo%gsd_xz(j, ic), dinfo%gsd_xc(j, ic), dinfo%gsd_xf(j, ic), dinfo%gsd_xs(j, ic), &
                            j = 1, dinfo%gsd_xn(ic))
                        jd = 0
                        if (dinfo%gsd_xn(ic) > 0) jd = dinfo%gsd_xo(dinfo%gsd_xn(ic), ic) + &
                            dinfo%gsd_xs(dinfo%gsd_xn(ic), ic)
                        write(*,'(A,2I8,*(ES25.16E3))') 'GSD5 xlnk ', ic, jd, dinfo%gsd_xl(1:jd, ic)
                    end if
                end do
            end if
            ! with growth (review P3), per RTG ion (RI_ATOMIC): the grain recombination rec_ion_rate after the release
            ! fraction (dust_ion_recombination) and the growth's uptake gsd_ion_stick (the WD01-fit path) [s^-1]
            if (gsd_growth) write(*,'(A,*(ES25.16E3))') 'GSD5 rec ', &
                (dinfo%rec_ion_rate(RI_ATOMIC(j)), j = 1, RTG_NRI), (dinfo%gsd_ion_stick(RI_ATOMIC(j)), j = 1, RTG_NRI)
        end if
#endif
    contains
        subroutine disruption_samples()
            ! The disruption law's samples of every chain (dust_gsd_charging's gsd_disruption_samples; the mirror's
            ! gsd.cell._disruption_samples): the nodes' Z*, sigma from this cell's solve there (without local photons
            ! from the table's <Z> - 1/2 and sigma, which only bound P(Z)'s window: the rates are P(Z)'s own, as
            ! explosion_samples), every bin left at its area node; the steps' ln k_n into dinfo%gsd_xl (grown to fit)
            use dust_gsd_charging, only: gsd_disruption_samples, gsd_smp_l
            real(dp), dimension(1:GSD_NBMAX) :: zst, sgs
            logical, dimension(1:GSD_NBMAX) :: filled
            real(dp), allocatable :: tmp(:,:)
            real(dp) :: nHp, nHepp
            integer :: ns, nl, nb
            logical :: no_photons
            ! the bins' charge from the compact table: no RT photons and a UV background (F22's cells were solved)
            no_photons = all(Np .le. dinfo%smallNp) .and. .not. f22
#ifdef RTZ
            nHp = rtgroups_gsd_neff(nElement, xelem_ions)
#else
            nHp = nElement(1)*xelem_ions(1,2)
#endif
            nHepp = nElement(2)*xelem_ions(2,3)
            do ic = 1, gsd_nchain
                j = chain_d1(ic)
                nb = chains(ic)%nb
                do i = 1, nb
                    ii = j + i - 1
                    filled(i) = dinfo%gsd_nt(npah + ii) > 0d0 .and. dinfo%rho_dust(ii) > 0d0     ! (CODE B4)
                    if (no_photons) then
                        zst(i) = dinfo%Z_dust(ii) - 0.5d0
                        sgs(i) = dinfo%Z_sigma(ii)
                    else
                        zst(i) = rtg_last(ii)%r%Zstar
                        sgs(i) = rtg_last(ii)%r%Zsigma
                    end if
                end do
                call gsd_disruption_samples(chains(ic), chain_law(ic), j, filled, dinfo%gsd_astar(j:j + nb - 1), zst, sgs, Npc, &
                    & dinfo%group_eV, dinfo%local_c, Tk, ne, nHp, nHepp, dinfo%G0_background, ns, dinfo%gsd_xa(:, ic), &
                    & dinfo%gsd_xk(:, ic), dinfo%gsd_xz(:, ic), dinfo%gsd_xc(:, ic), dinfo%gsd_xf(:, ic), &
                    & dinfo%gsd_xs(:, ic), dinfo%gsd_xo(:, ic), nl)
                dinfo%gsd_xn(ic) = ns
                if (nl > size(dinfo%gsd_xl, 1)) then
                    allocate(tmp(2*nl, size(dinfo%gsd_xl, 2)))
                    tmp(1:size(dinfo%gsd_xl, 1), :) = dinfo%gsd_xl
                    call move_alloc(tmp, dinfo%gsd_xl)
                end if
                if (nl > 0) dinfo%gsd_xl(1:nl, ic) = gsd_smp_l(1:nl)
            end do
        end subroutine disruption_samples
        subroutine explosion_samples()
            ! The mirror's gsd.cell._explosion_samples (explosion_refine, its default): per chain, the rate at every
            ! bin's area node (from this cell's solve there, empty bins included; without local photons from the
            ! table's <Z> and sigma, which only bound P(Z)'s window: the rate is P(Z)'s own), then at the radius
            ! tables of each filled bin whose node explodes (k > K_EXPLODE_MIN) and of the bin above it, and at the
            ! chain's lower edge (one solve) when its first bin is filled and not refined: the lowest bin is refined
            ! then if the edge explodes. Sorted by radius, the first of equal radii kept (numpy's unique). The solves
            ! at other radii start from the bin's area-node Z* at the same potential (Z* a / a*), a cold search
            ! otherwise: their mode is the same. Every bin is left at its area node.
            use dust_charging, only: rtgroups_gsd_explosion, rtgroups_gsd_bin_radii, rtgroups_gsd_node
            real(dp), parameter :: K_EXPLODE_MIN = 1d-20
            real(dp), dimension(1:GSD_XMAX*ndust) :: xa, xk
            real(dp), dimension(1:GSD_NBMAX) :: kstar, zst
            logical, dimension(1:GSD_NBMAX) :: filled, hot, refine
            real(dp) :: rr(64), zs, sg, nHp, nHepp, sa, sk     ! (sa, sk: not ta, tk, which would hide Tk)
            integer :: ns, nr, q, ib, jb, kb, p
            logical :: no_photons
            ! the bins' charge from the compact table: no RT photons and a UV background (F22's cells were solved)
            no_photons = all(Np .le. dinfo%smallNp) .and. .not. f22
            ! the solve's ions (charge_rtgroups): every singly charged ion as one effective H+, and He++
#ifdef RTZ
            nHp = rtgroups_gsd_neff(nElement, xelem_ions)
#else
            nHp = nElement(1)*xelem_ions(1,2)
#endif
            nHepp = nElement(2)*xelem_ions(2,3)
            do ic = 1, gsd_nchain
                j = chain_d1(ic)
                ns = 0
                do i = 1, chains(ic)%nb
                    ii = j + i - 1
                    filled(i) = dinfo%gsd_nt(npah + ii) > 0d0 .and. dinfo%rho_dust(ii) > 0d0     ! (CODE B4)
                    if (no_photons) then
                        zs = dinfo%Z_dust(ii) - 0.5d0
                        sg = dinfo%Z_sigma(ii)
                    else
                        zs = rtg_last(ii)%r%Zstar
                        sg = rtg_last(ii)%r%Zsigma
                    end if
                    zst(i) = zs
                    call rtgroups_gsd_explosion(ii, dinfo%gsd_astar(ii), Npc, dinfo%group_eV, dinfo%local_c, Tk, ne, &
                        nHp, 0d0, nHepp, dinfo%G0_background, gsd_tensile_strength, .false., zs, sg, kstar(i))
                    ns = ns + 1
                    xa(ns) = dinfo%gsd_astar(ii)
                    xk(ns) = kstar(i)
                end do
                hot(1:chains(ic)%nb) = filled(1:chains(ic)%nb) .and. kstar(1:chains(ic)%nb) > K_EXPLODE_MIN
                refine(1:chains(ic)%nb) = hot(1:chains(ic)%nb)
                refine(2:chains(ic)%nb) = refine(2:chains(ic)%nb) .or. hot(1:chains(ic)%nb - 1)
                if (filled(1) .and. .not. refine(1)) then
                    ! the lower edge: the first bin's lowest radius table (the edge, as the table has it)
                    call rtgroups_gsd_bin_radii(j, nr, rr)
                    ns = ns + 1
                    xa(ns) = rr(1)
                    call rtgroups_gsd_explosion(j, xa(ns), Npc, dinfo%group_eV, dinfo%local_c, Tk, ne, nHp, 0d0, nHepp, &
                        dinfo%G0_background, gsd_tensile_strength, .true., zs, sg, xk(ns), &
                        Z_guess=zst(1)*xa(ns)/dinfo%gsd_astar(j))
                    refine(1) = xk(ns) > K_EXPLODE_MIN
                end if
                do i = 1, chains(ic)%nb
                    if (.not. (refine(i) .and. filled(i))) cycle
                    ii = j + i - 1
                    call rtgroups_gsd_bin_radii(ii, nr, rr)
                    do q = 1, nr
                        ns = ns + 1
                        xa(ns) = rr(q)
                        call rtgroups_gsd_explosion(ii, rr(q), Npc, dinfo%group_eV, dinfo%local_c, Tk, ne, nHp, 0d0, &
                            nHepp, dinfo%G0_background, gsd_tensile_strength, .true., zs, sg, xk(ns), &
                            Z_guess=zst(i)*rr(q)/dinfo%gsd_astar(ii))
                    end do
                end do
                do i = 1, chains(ic)%nb
                    call rtgroups_gsd_node(j + i - 1, dinfo%gsd_astar(j + i - 1))
                end do
                ! sorted (stable insertion sort), the first of equal radii kept
                do ib = 2, ns
                    sa = xa(ib); sk = xk(ib)
                    jb = ib - 1
                    do while (jb >= 1)
                        if (xa(jb) <= sa) exit
                        xa(jb + 1) = xa(jb); xk(jb + 1) = xk(jb)
                        jb = jb - 1
                    end do
                    xa(jb + 1) = sa; xk(jb + 1) = sk
                end do
                p = 0
                do kb = 1, ns
                    if (p > 0) then
                        if (xa(kb) == dinfo%gsd_xa(p, ic)) cycle
                    end if
                    p = p + 1
                    dinfo%gsd_xa(p, ic) = xa(kb)
                    dinfo%gsd_xk(p, ic) = xk(kb)
                end do
                dinfo%gsd_xn(ic) = p
            end do
        end subroutine explosion_samples
#ifdef RTZ
        function rtg_last_out(ib) result(v)
            ! bin ib's charge at its area node in this call: <Z>, sigma, Gamma, Lambda + auto (per grain), and the
            ! last solve's discrete flag (-1: from the no-photon table or WDB06isrf; F22's cells are solved)
            integer, intent(in) :: ib
            real(dp) :: v(5)
            v = (/dinfo%Z_dust(ib), dinfo%Z_sigma(ib), co%Pinj(ib), co%Prec(ib), -1d0/)
            if (trim(charging_model) == 'WDB06rt' .and. (f22 .or. .not. all(Np .le. dinfo%smallNp))) &
                v(5) = merge(1d0, 0d0, rtg_last(ib)%r%discrete)
        end function rtg_last_out
#endif
        subroutine empty_tdust()
            ! an empty bin ii's T_d (growth: the law's nodes and E(a) take every bin's): radiative, the absorbed power
            ! per gram of its blend and the background's
            power = 0d0
            do g = 1, dinfo%nGroups
                power = power + dinfo%Erad(g) * dinfo%csa_dust(ii, g)
            end do
            call gsd_bg_power(ii, dinfo%gsd_ko(ii), dinfo%gsd_to(ii), pbg, ubg)
            power = power / dustbins_props(ii)%mgrain + dinfo%G0_background * pbg
            call gsd_tdust(ii, dinfo%gsd_ko(ii), dinfo%gsd_to(ii), power, dinfo%T_cmb, Td, Pe, Pc)
            dinfo%T_dust(ii) = Td
            gsd_pe(ii) = Pe
            gsd_pc(ii) = Pc
        end subroutine empty_tdust
    end subroutine gsd_precool

    real(dp) function gsd_grain_heat(T)
        ! the grains' energy terms per gram at dust temperature T [K] of the bin gsd_precool set (gh_*): (Lambda - Gamma)
        ! w / M and the collisional heating w H(a*, T) / M [erg s^-1 g^-1] (gsd_tdust's heat)
        real(dp), intent(in) :: T
        gsd_grain_heat = gh_extra
        if (dust_coll_cooling) gsd_grain_heat = gsd_grain_heat + gh_w * gh_sc * coll_heating_eval(gh_pre, T) / gh_rho
    end function gsd_grain_heat
#endif

    subroutine charge_select()
        ! The charging routines of the run's charging_model (checked in dust_init): WDB06rt on the RT
        ! photon groups, and its (gamma, T) charge fits for a call without them; WDB06isrf in both cases
        implicit none
        if (trim(charging_model) == 'WDB06rt') then
            charge_with_Np => charge_rtgroups
            charge_without_Np => charge_fits
        else
            charge_with_Np => charge_isrf
            charge_without_Np => charge_isrf
        end if
    end subroutine charge_select

    subroutine charge_rtgroups(dinfo, G0_total, Tk, ne, nElement, xelem_ions, Np, co)
        ! charging_model = 'WDB06rt' with the cell's RT photons
        use dust_charging, only: rtgroups_solve_bin, rtgroups_refine_alpha, rtgroups_uniform_lookup, &
                                 rtgroups_predict, rtgroups_coulomb_ratio, isrf_lookup, isrf_have, rtgroups_solve_lg, &
                                 rtgroups_lg_fits, compute_Coulomb_focusing_ions, ISRF_DCHARGE
#if NGSD > 0
        use dust_charging, only: rtgroups_gsd_node, rtgroups_gsd_pz, rtgroups_gsd_cap, rtgroups_gsd_pz_set
        use dust_gsd_isrf, only: gsd_isrf_lookup, gsd_isrf_mat
        use dust_gsd_update, only: gsd_law_on, chain_law, chains, chain_d1, gsd_nchain
        use dust_gsd_sinks, only: gsd_law_top, gsd_law_atoms
#ifdef RTZ
        use dust_charging, only: rtgroups_gsd_neff
#endif
#endif
        implicit none
        class(DustChemistryInfo), intent(inout) :: dinfo
        real(dp), intent(in) :: G0_total, Tk, ne
        real(dp), intent(in) :: nElement(:), xelem_ions(:,:)
        real(dp), intent(in) :: Np(:)
        type(ChargeOut), intent(inout) :: co
        logical :: pzok
        real(dp) :: zz, ss, gg, ll, Dj_guess(ISRF_ND)
        real(dp) :: n_Hp, n_Hep, n_Hepp, h
        type(RTGState), pointer :: st
        type(RTGResult) :: rr
        integer :: path, ic
        integer, dimension(1:ndust) :: paths
        real(dp) :: rate(RTG_NRI, 1:ndust), tot(RTG_NRI)
        integer :: ii
        logical :: no_local, predict, ok, lg_dg
        real(dp) :: lg_D(ISRF_ND), lg_zg
        real(dp) :: dgau(-1:3)                  ! the Gaussian Coulomb factors of impactor charges -1 .. 3 (ISRF_DCHARGE)
        integer :: jd
        ! NGSD=1 (RAMSES process 5): every dust bin is a GSD bin, charged at its area node dinfo%gsd_astar (the precool's
        ! record): solved every substep (no prediction, no uniform-background table: the mirror has neither), from the
        ! last root as the guess but no warm window (its charges are another a*'s); served in the T(1 +- 1e-5) calls of
        ! the same substep (the same a*)
        logical :: gsd_bin
        type(RTGState) :: stc
        real(dp) :: zg
        ! the disruption law's charge cap (NGSD=1; the mirror's ChargeState.capped, Composition.charge_cap 'law'): each
        ! GSD bin's P(Z) at a* truncated at the law's top there, in the main call (rtgroups_gsd_cap: right after the
        ! solve; a bin charged from the no-photon table takes its exact P(Z) at the table's <Z> - 1/2 and sigma,
        ! rtgroups_gsd_pz_set); the derivative calls add the main call's changes (cap_d). The disruption samples take
        ! the solve's own Z*, sigma (rtg_last: uncapped, as the mirror's rates)
        logical :: cap_now, capped
        real(dp) :: cz(4), ckeep, cac(RTG_NRI), cae(RTG_NRI)
        integer :: clo, cn
#if NGSD > 0
        real(dp) :: cpz(GSD_NPZ)
#endif

        co%has_pe = .true.
        co%has_alpha = .true.
        cap_now = .false.
#if NGSD > 0
        cap_now = gsd_law_on .and. trim(gsd_charge_cap) == 'law'
#endif
        ! Local-field charge balance on the RT photon groups (WDB06 yields),
        ! which also gives the PE heating, recombination cooling and the
        ! grain-assisted ion recombination (rr%alpha; dust_ion_recombination: dinfo%rec_ion_rate, for the RTZ chemistry)
        n_Hp = nElement(1)*xelem_ions(1,2)
        n_Hep = nElement(2)*xelem_ions(2,2)
        n_Hepp = nElement(2)*xelem_ions(2,3)
#if NGSD > 0 && defined(RTZ)
        ! NGSD=1: every singly charged ion RTZ tracks, as one effective H+ (rtgroups_gsd_neff; He+ in it)
        n_Hp = rtgroups_gsd_neff(nElement, xelem_ions)
        n_Hep = 0d0
#endif
        no_local = all(Np .le. dinfo%smallNp)
        if (.not. allocated(rtg_warm)) call rtg_allocate()
        ic = dinfo%icell
        if (ic < 1 .or. ic > nvector) ic = nvector + 1
        predict = rtg_predict_tol > 0d0 .and. ic <= nvector
#if NGSD > 0
        predict = .false.          ! NGSD=1: rtgroups_predict has no area-node sensitivity (DESIGN Q2: measure first)
#endif
        do ii = 1, dinfo%ndust
            paths(ii) = -1
            co%Dmode(ii) = 0
            gsd_bin = .false.
#if NGSD > 0
            gsd_bin = .true.
#endif
            if (dinfo%rho_dust(ii) <= 0d0 .and. .not. gsd_bin) then
                ! empty bin: no charge or rates needed (a GSD bin's charge at its area node is: the mirror solves every
                ! bin, and its charges enter the explosion samples and the collisions' charge interpolation)
                dinfo%Z_dust(ii) = 0d0
                dinfo%Z_sigma(ii) = 0d0
                co%Pinj(ii) = 0d0
                co%Prec(ii) = 0d0
                cycle
            end if
            st => rtg_warm(ic, ii)
            if (ic == nvector + 1) st%valid = .false.
            rr = RTGResult()
            ok = .false.
#if NGSD > 0
            if (no_local .and. dinfo%G0_background > 0d0) then
                ! NGSD=1 without local photons, with a UV background: the compact table at a* (dust_gsd_isrf; the
                ! effective ion) at the background's G0, with its Coulomb factors (absolute) and alpha; every call (no
                ! serving). Without a background either (F22, the user's decision of 2026-12-10) the bin takes the
                ! solve below with no photons (gsd_precool passes them as 0): collisional charging only
                path = 1
                call gsd_isrf_lookup(gsd_isrf_mat(ii), dinfo%gsd_astar(ii), dinfo%G0_background, Tk, ne, &
                                     n_Hp, rr%Zmean, rr%Zsigma, rr%Gamma, rr%Lambda, co%D(:, ii), co%alpha(:, ii))
                co%Dmode(ii) = 2
                if (gsd_growth .and. .not. rtg_dT_calls) dinfo%gsd_pz_kind(ii) = 0      ! no P(Z): the Gaussian
                if (cap_now .and. .not. rtg_dT_calls) then
                    call rtgroups_gsd_node(ii, dinfo%gsd_astar(ii))
                    call rtgroups_gsd_pz_set(ii, Np, dinfo%group_eV, dinfo%local_c, Tk, ne, n_Hp, n_Hep, n_Hepp, &
                                             dinfo%G0_background, rr%Zmean - 0.5d0, rr%Zsigma)
                    call cap_bin(0d0, rr%Lambda)
                end if
                if (cap_now) then
                    if (cap_on(ii)) co%alpha(:, ii) = cap_ac(:, ii) + cap_keep(ii)*(co%alpha(:, ii) - cap_ae(:, ii))
                end if
            else if (no_local .and. .not. dust_ion_recombination .and. .not. gsd_bin) then
#else
            if (no_local .and. .not. dust_ion_recombination .and. .not. gsd_bin) then
#endif
                ! only the uniform background: start-up table in (T, ne), which has no alpha
                path = 1
                call rtgroups_uniform_lookup(ii, dinfo%G0_background, Tk, ne, rr%Zmean, rr%Zsigma, rr%Gamma, rr%Lambda)
                if (Coulomb_precompute .and. dustbins_props(ii)%need_coulomb) then
                    call isrf_lookup(ii, dinfo%G0_background, Tk, ne, zz, ss, gg, ll, co%D(:, ii))
                    co%Dmode(ii) = 2
                end if
            else if (rtg_served(ii)) then
                ! the cooling solver's T(1 +- 1e-5) call: first order in ln T from the last solve
                path = 2
                h = log(Tk/rtg_last(ii)%T)
                rr%Zmean = rtg_last(ii)%r%Zmean + h*rtg_last(ii)%r%dZmean
                rr%Zsigma = rtg_last(ii)%r%Zsigma + h*rtg_last(ii)%r%dZsigma
                rr%Gamma = rtg_last(ii)%r%Gamma + h*rtg_last(ii)%r%dGamma
                rr%Lambda = rtg_last(ii)%r%Lambda + rtg_last(ii)%r%Lambda_auto + h*rtg_last(ii)%r%dLambda
                rr%Zstar = h
            else
                ! first order from this cell's last full solve where the inputs changed little
                if (predict .and. .not. gsd_bin) call rtgroups_predict(ii, st, Np, dinfo%local_c, Tk, ne, n_Hp, n_Hep, &
                                                   n_Hepp, dinfo%G0_background, rtg_predict_tol, rtg_predict_tol_shape, rr, ok)
                if (ok) then
                    path = 4
                    if (Coulomb_precompute) then
                        co%D(:, ii) = st%Dratio
                        co%Dmode(ii) = 1      ! a ratio (a solve's absolute factors are turned into one)
                    end if
                else
                    ! full solve; the recombination of a wide P(Z) is the Gaussian estimate here
                    path = 0
                    ! CH1: a solve without a guess (a new cell in the queue paths, the first of a run) starts from
                    ! the uniform-ISRF table's <Z> at the cell's G0, T, n_e (deterministic in the cell's inputs)
                    if (rtg_Zguess(ii) == -huge(1d0) .and. .not. st%valid .and. isrf_have()) then
                        call isrf_lookup(ii, G0_total, Tk, ne, zz, ss, gg, ll, Dj_guess)
                        rtg_Zguess(ii) = zz
                    end if
#if NGSD > 0
                    ! the bin at its area node; the full solve from the last root, cold (stc)
                    call rtgroups_gsd_node(ii, dinfo%gsd_astar(ii))
                    zg = rtg_Zguess(ii)
                    if (st%valid) zg = st%Zstar
#endif
                    if (rtg_lattice .and. rtgroups_lg_fits(ii)) then
                        ! the lattice closure LG5 (no warm window; predictions from its anchor): its Coulomb factors
                        ! (absolute: kept as a ratio below), or the Gaussian ones for a wide P(Z) whose tail does not
                        ! carry them
                        lg_zg = rtg_Zguess(ii)
                        if (st%valid) lg_zg = st%Zstar
                        call rtgroups_solve_lg(ii, Np, dinfo%group_eV, dinfo%local_c, Tk, ne, n_Hp, n_Hep, n_Hepp, &
                                               dinfo%G0_background, lg_zg, RTG_DLNT, &
                                               merge(RTG_ALPHA_GAUSS, RTG_ALPHA_NONE, dust_ion_recombination), rr, &
                                               lg_D, lg_dg, with_D=Coulomb_precompute .and. dustbins_props(ii)%need_coulomb, &
                                               st=st, sens=predict)
                        st%valid = .true.
                        st%discrete = rr%discrete
                        st%Zstar = rr%Zstar
                        st%Zsigma = rr%Zsigma
                        if (.not. predict) st%anchored = .false.
                        st%Dratio = 1d0
                        st%Dabs = .false.
                        if (.not. lg_dg .and. Coulomb_precompute .and. dustbins_props(ii)%need_coulomb) then
                            st%Dratio = lg_D
                            st%Dabs = .true.
                        end if
                    else if (Coulomb_precompute .and. dustbins_props(ii)%need_coulomb) then
                        ! narrow P(Z): its exact Coulomb factors over the Gaussian ones (kept for the
                        ! predictions from this solve), from the solve's window; a wide one is close to its
                        ! Gaussian (1). Only for the bins whose Coulomb factors a process reads (need_coulomb)
#if NGSD > 0
                        stc = RTGState()
                        call rtgroups_solve_bin(ii, Np, dinfo%group_eV, dinfo%local_c, Tk, ne, &
                                                n_Hp, n_Hep, n_Hepp, dinfo%G0_background, zg, &
                                                stc, RTG_DLNT, merge(RTG_ALPHA_GAUSS, RTG_ALPHA_NONE, dust_ion_recombination), &
                                                rr, cratio=st%Dratio, dabs=st%Dabs)
                        call keep_root()
#else
                        call rtgroups_solve_bin(ii, Np, dinfo%group_eV, dinfo%local_c, Tk, ne, &
                                                n_Hp, n_Hep, n_Hepp, dinfo%G0_background, rtg_Zguess(ii), &
                                                st, RTG_DLNT, merge(RTG_ALPHA_GAUSS, RTG_ALPHA_NONE, dust_ion_recombination), &
                                                rr, sens=predict, cratio=st%Dratio, dabs=st%Dabs)
#endif
                    else
#if NGSD > 0
                        stc = RTGState()
                        call rtgroups_solve_bin(ii, Np, dinfo%group_eV, dinfo%local_c, Tk, ne, &
                                                n_Hp, n_Hep, n_Hepp, dinfo%G0_background, zg, &
                                                stc, RTG_DLNT, merge(RTG_ALPHA_GAUSS, RTG_ALPHA_NONE, dust_ion_recombination), &
                                                rr)
                        call keep_root()
#else
                        call rtgroups_solve_bin(ii, Np, dinfo%group_eV, dinfo%local_c, Tk, ne, &
                                                n_Hp, n_Hep, n_Hepp, dinfo%G0_background, rtg_Zguess(ii), &
                                                st, RTG_DLNT, merge(RTG_ALPHA_GAUSS, RTG_ALPHA_NONE, dust_ion_recombination), &
                                                rr, sens=predict)
#endif
                        st%Dratio = 1d0
                        st%Dabs = .false.
                    end if
                    if (Coulomb_precompute .and. st%Dabs) then
                        ! the solve's own factors (LG5, or the tail of a wide P(Z)) as a ratio over the Gaussian
                        ! ones at its <Z>, sigma and T (Dmode 1): predictions from this solve then follow the drift
                        ! of <Z>, sigma and T, as those of a narrow WDB06rt P(Z) do
#if NGSD > 0
                        call compute_Coulomb_focusing_ions(ii, Tk, rr%Zmean, rr%Zsigma, maxval(ISRF_DCHARGE), dgau, &
                                                           a_cm=dinfo%gsd_astar(ii))
#else
                        call compute_Coulomb_focusing_ions(ii, Tk, rr%Zmean, rr%Zsigma, maxval(ISRF_DCHARGE), dgau)
#endif
                        do jd = 1, size(ISRF_DCHARGE)
                            st%Dratio(jd) = st%Dratio(jd)/max(dgau(ISRF_DCHARGE(jd)), tiny(1d0))
                        end do
                        st%Dabs = .false.
                    end if
                    if (Coulomb_precompute) then
                        co%D(:, ii) = st%Dratio
                        co%Dmode(ii) = 1      ! a ratio (a solve's absolute factors are turned into one)
                    end if
#if NGSD > 0
                    ! the disruption law's charge cap at a*, right after the solve (cap_d: the changes it makes)
                    capped = .false.
                    if (cap_now .and. .not. rtg_dT_calls) call cap_bin(rr%Lambda_auto, rr%Lambda + rr%Lambda_auto)
                    ! the growth law's P(Z) at a* (RAMSES process 3b), right after the solve (the explosion samples
                    ! move the bin's cell later); none (wider than GSD_NPZ charges, sigma above about 69): the precool
                    ! takes the Gaussian at <Z>, sigma (counted in gsd_focus_nwide; the mirror has the same cap,
                    ! pyCALIMA gsd.charging.NPZ_CAP). A capped P(Z): the capped one (rtgroups_gsd_cap's, the exact
                    ! P(Z) truncated, as the mirror's capped exact_distribution and model_distribution)
                    if (gsd_growth .and. .not. rtg_dT_calls) then
                        if (capped) then
                            pzok = cn > 0 .and. cn <= GSD_NPZ
                            if (pzok) then
                                dinfo%gsd_pz_lo(ii) = clo
                                dinfo%gsd_pz_n(ii) = cn
                                dinfo%gsd_pz(1:cn, ii) = cpz(1:cn)
                            end if
                        else
                            call rtgroups_gsd_pz(ii, gsd_growth_focus == 'model', GSD_NPZ, dinfo%gsd_pz_lo(ii), &
                                                 dinfo%gsd_pz_n(ii), dinfo%gsd_pz(:, ii), pzok)
                        end if
                        dinfo%gsd_pz_kind(ii) = 0
                        if (pzok) then
                            dinfo%gsd_pz_kind(ii) = 1
                            dinfo%gsd_pz_T(ii) = Tk
                        else
                            gsd_focus_nwide = gsd_focus_nwide + 1
                        end if
                    end if
#endif
                end if
                rtg_last(ii)%valid = .true.
                rtg_last(ii)%T = Tk
                rtg_last(ii)%ne = ne
                rtg_last(ii)%n_Hp = n_Hp
                rtg_last(ii)%n_Hep = n_Hep
                rtg_last(ii)%n_Hepp = n_Hepp
                rtg_last(ii)%G0 = dinfo%G0_background
                rtg_last(ii)%c_red = dinfo%local_c
                rtg_last(ii)%Np = Np
                rtg_last(ii)%egy = dinfo%group_eV
                rtg_last(ii)%r = rr
#if NGSD > 0
                rtg_last(ii)%a = dinfo%gsd_astar(ii)
#endif
                rr%Lambda = rr%Lambda + rr%Lambda_auto
                rtg_Zguess(ii) = rr%Zstar
            end if
            paths(ii) = path
            if (dust_debug) call rtg_debug_check(ii, path, rr)
            if (cap_now) then
                if (cap_on(ii)) then
                    rr%Zmean = rr%Zmean + cap_d(1, ii)
                    rr%Zsigma = max(rr%Zsigma + cap_d(2, ii), 0d0)
                    rr%Gamma = rr%Gamma + cap_d(3, ii)
                    rr%Lambda = rr%Lambda + cap_d(4, ii)
                end if
            end if
            dinfo%Z_dust(ii) = rr%Zmean
            dinfo%Z_sigma(ii) = rr%Zsigma
            co%Pinj(ii) = rr%Gamma
            co%Prec(ii) = rr%Lambda
        end do
        ! grain-assisted recombination (pyCALIMA solve_cell): the fit only for the wide bins
        ! solved here that carry more than RTG_RECOMB_IMPORTANT of the cell's rate of some ion
        ! (the predicted bins count in that rate)
        if (dust_ion_recombination .and. any(paths == 0)) then
            rate = 0d0
            do ii = 1, dinfo%ndust
                if (paths(ii) == 0 .or. paths(ii) == 4) &
                    rate(:, ii) = (dinfo%rho_dust(ii)/dustbins_props(ii)%mgrain)*rtg_last(ii)%r%alpha
#if NGSD > 0
                ! a GSD bin's grains: w alpha at its area node (the mirror's _refine_important)
                if (paths(ii) == 0) rate(:, ii) = dinfo%gsd_w(ii)*rtg_last(ii)%r%alpha
#endif
            end do
            tot = sum(rate, dim=2)
            do ii = 1, dinfo%ndust
                if (paths(ii) /= 0) cycle
                if (rtg_last(ii)%r%discrete) cycle
                if (maxval(rate(:, ii)/merge(tot, 1d0, tot > 0d0), mask=tot > 0d0) <= RTG_RECOMB_IMPORTANT) cycle
                st => rtg_warm(ic, ii)
                call rtgroups_refine_alpha(ii, Np, dinfo%group_eV, dinfo%local_c, Tk, ne, n_Hp, n_Hep, n_Hepp, &
                                           dinfo%G0_background, rtg_last(ii)%r)
                if (st%anchored) st%ar%alpha = rtg_last(ii)%r%alpha      ! predictions scale the fitted alpha
            end do
        end if
        if (co%want_alpha) then
            ! alpha of the last full solve of each bin: this cell's (with the flag on there is no uniform path)
            do ii = 1, dinfo%ndust
#if NGSD > 0
                if (paths(ii) == 1) cycle         ! the no-photon table's (its lookup set it)
#endif
                if (paths(ii) >= 0 .and. rtg_last(ii)%valid) co%alpha(:, ii) = rtg_last(ii)%r%alpha
                if (cap_now .and. paths(ii) >= 0) then
                    if (cap_on(ii)) co%alpha(:, ii) = cap_ac(:, ii) + cap_keep(ii)*(co%alpha(:, ii) - cap_ae(:, ii))
                end if
            end do
        end if
    contains
#if NGSD > 0
        subroutine cap_bin(auto, lam_tot)
            ! bin ii's charge rr capped at the law's top at its area node (rtgroups_gsd_cap, after the solve or
            ! rtgroups_gsd_pz_set), into cap_on, cap_d, cap_keep, cap_ac, cap_ae, and the capped P(Z) (clo, cn, cpz;
            ! capped). auto: the solve's autoionisation, lam_tot its Lambda + auto (the table's Lambda)
            real(dp), intent(in) :: auto, lam_tot
            integer :: jc, zt, ch
            real(dp) :: nat
            cap_on(ii) = .false.
            cap_d(:, ii) = 0d0
            capped = .false.
            do jc = 1, gsd_nchain
                if (ii >= chain_d1(jc) .and. ii < chain_d1(jc) + chains(jc)%nb) exit
            end do
            if (jc > gsd_nchain) return
            nat = gsd_law_atoms(chain_law(jc), dinfo%gsd_astar(ii), chains(jc)%rho)
            call gsd_law_top(chain_law(jc), dinfo%gsd_astar(ii), nat, zt, ch)
            cz = (/rr%Zmean, rr%Zsigma, rr%Gamma, lam_tot - auto/)
            call rtgroups_gsd_cap(ii, zt, auto, cz(1), cz(2), cz(3), cz(4), capped, ckeep, cac, cae, clo, cn, cpz)
            if (.not. capped) return
            cap_on(ii) = .true.
            cap_d(:, ii) = (/cz(1) - rr%Zmean, cz(2) - rr%Zsigma, cz(3) - rr%Gamma, cz(4) - lam_tot/)
            cap_keep(ii) = ckeep
            cap_ac(:, ii) = cac
            cap_ae(:, ii) = cae
        end subroutine cap_bin
#endif
        subroutine rtg_debug_check(ib, path, rr)
            ! dust_debug: count the path, and check a served or predicted result against a full solve of
            ! the same inputs, from a cold state (st and rtg_last are left as they are)
            use amr_commons, only: myid
            integer, intent(in) :: ib, path
            type(RTGResult), intent(in) :: rr
            type(RTGState) :: st0
            type(RTGResult) :: r0
            integer :: k
            rtg_dbg_n(path) = rtg_dbg_n(path) + 1
            if ((path == 2 .or. path == 4) .and. mod(rtg_dbg_n(path), int(RTG_DBG_EVERY, 8)) == 0) then
                k = merge(1, 2, path == 2)
                call rtgroups_solve_bin(ib, Np, dinfo%group_eV, dinfo%local_c, Tk, ne, n_Hp, n_Hep, n_Hepp, &
                                        dinfo%G0_background, -huge(1d0), st0, 0d0, RTG_ALPHA_NONE, r0)
                rtg_dbg_max(1, k) = max(rtg_dbg_max(1, k), abs(rr%Zmean - r0%Zmean))
                if (r0%Gamma /= 0d0) rtg_dbg_max(2, k) = max(rtg_dbg_max(2, k), abs(rr%Gamma/r0%Gamma - 1d0))
                if (r0%Lambda + r0%Lambda_auto /= 0d0) rtg_dbg_max(3, k) = max(rtg_dbg_max(3, k), &
                    abs(rr%Lambda/(r0%Lambda + r0%Lambda_auto) - 1d0))
            end if
            if (myid == 1 .and. mod(sum(rtg_dbg_n), int(RTG_DBG_REPORT, 8)) == 0) &
                write(*,'(A,4I12,A,3ES9.2,A,3ES9.2)') ' WDB06rt paths (full, table, served, predicted):', &
                    rtg_dbg_n(0), rtg_dbg_n(1), rtg_dbg_n(2), rtg_dbg_n(4), '; vs full solve, served dZ dG dL', &
                    rtg_dbg_max(:, 1), ', predicted', rtg_dbg_max(:, 2)
        end subroutine rtg_debug_check

        logical function rtg_served(ib)
            ! same inputs as the last full solve of bin ib but T, within RTG_SERVE in ln T: in the
            ! sub-step's T(1 +- 1e-5) calls by construction, else checked
            integer, intent(in) :: ib
            real(dp) :: x
            rtg_served = .false.
            if (.not. rtg_last(ib)%valid) return
            x = Tk/rtg_last(ib)%T
            if (x > RTG_SERVE_HI .or. x < RTG_SERVE_LO) return
            if (rtg_dT_calls) then
                rtg_served = .true.
                return
            end if
            if (ne /= rtg_last(ib)%ne .or. n_Hp /= rtg_last(ib)%n_Hp .or. n_Hep /= rtg_last(ib)%n_Hep .or. &
                n_Hepp /= rtg_last(ib)%n_Hepp .or. dinfo%G0_background /= rtg_last(ib)%G0 .or. &
                dinfo%local_c /= rtg_last(ib)%c_red) return
            if (any(Np /= rtg_last(ib)%Np) .or. any(dinfo%group_eV /= rtg_last(ib)%egy)) return
#if NGSD > 0
            if (dinfo%gsd_astar(ib) /= rtg_last(ib)%a) return
#endif
            rtg_served = .true.
        end function rtg_served
#if NGSD > 0
        subroutine keep_root()
            ! a GSD bin's full solve from the cold state stc: its root, the next substep's guess
            st%valid = .true.
            st%discrete = rr%discrete
            st%Zstar = rr%Zstar
            st%Zsigma = rr%Zsigma
            st%anchored = .false.
        end subroutine keep_root
#endif
        subroutine rtg_allocate()
            integer :: ib
            allocate(rtg_warm(1:nvector + 1, 1:dinfo%ndust), rtg_last(1:dinfo%ndust), rtg_Zguess(1:dinfo%ndust))
            rtg_Zguess = -huge(1d0)
            allocate(cap_on(1:dinfo%ndust), cap_d(4, 1:dinfo%ndust), cap_keep(1:dinfo%ndust), &
                     cap_ac(RTG_NRI, 1:dinfo%ndust), cap_ae(RTG_NRI, 1:dinfo%ndust))
            cap_on = .false.; cap_d = 0d0; cap_keep = 1d0; cap_ac = 0d0; cap_ae = 0d0
            do ib = 1, dinfo%ndust
                allocate(rtg_last(ib)%Np(dinfo%nGroups), rtg_last(ib)%egy(dinfo%nGroups))
            end do
        end subroutine rtg_allocate
    end subroutine charge_rtgroups

    subroutine charge_isrf(dinfo, G0_total, Tk, ne, nElement, xelem_ions, Np, co)
        ! charging_model = 'WDB06isrf': the uniform-ISRF tables at the local G0: the charge, the PE heating
        ! and recombination cooling, the Coulomb factors of the low impactor charges over the exact P(Z)
        ! (Dmode 2), and the grain-assisted recombination (dust_ion_recombination). Np is not used.
        ! NGSD=1: each GSD bin at its area node, from the compact table (dust_gsd_isrf) with the effective ion
        use dust_charging, only: isrf_lookup
#if NGSD > 0
        use dust_gsd_isrf, only: gsd_isrf_lookup, gsd_isrf_mat
#ifdef RTZ
        use dust_charging, only: rtgroups_gsd_neff
#endif
#endif
        implicit none
        class(DustChemistryInfo), intent(inout) :: dinfo
        real(dp), intent(in) :: G0_total, Tk, ne
        real(dp), intent(in) :: nElement(:), xelem_ions(:,:)
        real(dp), intent(in) :: Np(:)
        type(ChargeOut), intent(inout) :: co
        integer :: ii
#if NGSD > 0
        real(dp) :: n_eff
#endif
        co%has_pe = .true.
        co%has_alpha = .true.
#if NGSD > 0
#ifdef RTZ
        n_eff = rtgroups_gsd_neff(nElement, xelem_ions)
#else
        n_eff = nElement(1)*xelem_ions(1,2)
#endif
        do ii = 1, dinfo%ndust
            call gsd_isrf_lookup(gsd_isrf_mat(ii), dinfo%gsd_astar(ii), G0_total, Tk, ne, n_eff, dinfo%Z_dust(ii), &
                                 dinfo%Z_sigma(ii), co%Pinj(ii), co%Prec(ii), co%D(:, ii), co%alpha(:, ii))
            co%Dmode(ii) = 2
        end do
        return
#endif
        do ii = 1, dinfo%ndust
            if (co%want_alpha) then
                call isrf_lookup(ii, G0_total, Tk, ne, dinfo%Z_dust(ii), dinfo%Z_sigma(ii), co%Pinj(ii), co%Prec(ii), &
                                 co%D(:, ii), co%alpha(:, ii))
            else
                call isrf_lookup(ii, G0_total, Tk, ne, dinfo%Z_dust(ii), dinfo%Z_sigma(ii), co%Pinj(ii), co%Prec(ii), &
                                 co%D(:, ii))
            end if
            co%Dmode(ii) = 2
        end do
    end subroutine charge_isrf

    subroutine charge_fits(dinfo, G0_total, Tk, ne, nElement, xelem_ions, Np, co)
        ! WDB06rt in a call without the cell's RT photons: the mean charge and its width of the uniform-ISRF
        ! tables at G0_total, one lookup per bin; the PE heating then comes from interpolate_dust_peh_rate
        ! (has_pe stays false). Np is not used.
        use dust_charging, only: isrf_lookup
        implicit none
        class(DustChemistryInfo), intent(inout) :: dinfo
        real(dp), intent(in) :: G0_total, Tk, ne
        real(dp), intent(in) :: nElement(:), xelem_ions(:,:)
        real(dp), intent(in) :: Np(:)
        type(ChargeOut), intent(inout) :: co
        integer :: ii
        real(dp) :: gam, lam, Dj(ISRF_ND)
        do ii = 1, dinfo%ndust
            call isrf_lookup(ii, G0_total, Tk, ne, dinfo%Z_dust(ii), dinfo%Z_sigma(ii), gam, lam, Dj)
        end do
    end subroutine charge_fits

    subroutine compute_dust_coolrates(dinfo, G0_total, Tk, ne,&
                                    &nElement, xelem_ions, nH2, nCO, &
                                    &total_rec_power, total_inj_power, total_col_power,&
                                    &H2_formation_rate,Np)
        ! Computes the dust and PAH cooling and heating rates for the given local conditions,
        ! using the pre-computed rates from compute_dust_precool if available to save computational time.
        ! dinfo --> the DustChemistryInfo instance to update with the computed rates
        ! G0_total --> local radiation field strength in units of the Habing field
        ! Tk --> local gas temperature (K)
        ! ne --> local electron density (cm^-3)
        ! nElement --> array of number densities for each element (cm^-3)
        ! xelem_ions --> array of ionization fractions for each element and ionization state
        ! nH2 --> local molecular hydrogen density (cm^-3)
        ! nCO --> local carbon monoxide density (cm^-3)
        ! total_rec_power --> output total recombination cooling power from dust and PAHs (erg/s/cm^3)
        ! total_inj_power --> output total photoelectric heating power from dust and PAHs (erg/s/cm^3)
        ! total_col_power --> output total collisional cooling power from dust (erg/s/cm^3)
        ! H2_formation_rate --> output H2 formation rate on dust grains (cm^3/s)
        ! Np --> the radiation energy density (#/cm^3) for each radiation group
        implicit none
        ! ---- Inputs ----
        class(DustChemistryInfo), intent(inout) :: dinfo
        real(dp), intent(in) :: G0_total, Tk, ne
        real(dp), intent(in) :: nElement(:), xelem_ions(:,:)
        real(dp), intent(in) :: nH2, nCO
        real(dp), intent(out) :: total_rec_power, total_inj_power, total_col_power
        real(dp), intent(out) :: H2_formation_rate
        real(dp), dimension(1:dinfo%nGroups), intent(in), optional :: Np

        ! If precomputed rates are not already in dinfo (i.e. compute_dust_precool was not
        ! called before us this step), delegate to it now.  This eliminates ~148 lines
        ! of duplicated physics that previously lived in the non-precomp branch here.
        if (.not. dinfo%use_precomp) then
            call compute_dust_precool(dinfo, G0_total, Tk, ne, nElement, xelem_ions, nH2, nCO, Np=Np, rates_only=.true.)
        end if

        ! Read the precomputed rates from dinfo (populated either just above or by an
        ! external compute_dust_precool call earlier in the RTZ step).
        total_rec_power = 0d0
        total_inj_power = 0d0
        total_col_power = 0d0
        H2_formation_rate = -1d0
        if (dinfo%ndust > 0) then
            total_rec_power = sum(dinfo%Prec_dust)
            total_inj_power = sum(dinfo%Pinj_dust)
            total_col_power = sum(dinfo%Pcoll_dust)
            if (H2ondust) then
                H2_formation_rate = dinfo%H2_formation_rate
            end if
        end if
        if (dinfo%npah > 0) then
            total_rec_power = total_rec_power + sum(dinfo%Prec_pah)
            total_inj_power = total_inj_power + sum(dinfo%Pinj_pah)
        end if
        dinfo%use_precomp = .false.
    end subroutine compute_dust_coolrates

    subroutine compute_dust_update(dinfo,nElement,xelem_ions,dt,Np,step_ok, dUU)
        ! The dust and PAH update over one RTZ substep (rtz_cool_step).
        ! NGSD=0: the dust ODE (dust_ode_update).
        ! NGSD=1 (gsd_dust_update): the ODE of the processes still in it, each bin's number following its
        ! mass at a fixed in-bin state, then the GSD's cell operator (calima/dust_gsd_update.f90, per chain:
        ! coagulation and shattering, the Coulomb explosion, thermal sputtering by the remap, and with
        ! gsd_growth accretion and sublimation).
        ! dinfo      <--> the cell's dust state (rho_dust, rho_pah; gsd_nt with NGSD=1) and the precool's rates
        ! nElement   <--> element number densities [cm-3]; xelem_ions <--> their ion fractions
        ! dt         --> the substep [s]; Np --> the photon densities (RT)
        ! step_ok    <--  false: the substep is rejected (RTZ halves it); dUU <-- the largest fractional change
        implicit none
        class(DustChemistryInfo), intent(inout) :: dinfo
        real(dp), intent(in) :: dt
        real(dp), intent(inout) :: nElement(:), xelem_ions(:,:)
        real(dp), intent(in), optional :: Np(:)
        logical, intent(out) :: step_ok
        real(dp), intent(out) :: dUU
#if NGSD > 0
        call gsd_dust_update(dinfo,nElement,xelem_ions,dt,Np,step_ok,dUU)
#else
        call dust_ode_update(dinfo,nElement,xelem_ions,dt,Np,step_ok,dUU)
#endif
    end subroutine compute_dust_update

#if NGSD > 0
    subroutine gsd_dust_update(dinfo,nElement,xelem_ions,dt,Np,step_ok,dUU)
        ! compute_dust_update with NGSD=1 (same arguments).
        ! 1. The dust ODE of the processes still in it (dust_ode_update). Each bin's Ntilde is scaled by its
        !    mass change (a frozen in-bin state; a bin that was empty starts at its reference mass), per substep,
        !    except a dust bin's gain: PAH freezing, the only ODE term that adds to a dust bin at NGSD=1, adds mass to
        !    the grains and keeps their number, so Ntilde stays and the mean mass rises, up to the bin's top edge (the
        !    top deposit's rule: Ntilde raised to M/r_hi, the number labelled, counted in gsd_freeze_ncap). Interim
        !    (review P2) until process 6 moves PAH freezing into the cell operator (the pair rule's stick channel).
        ! 2. The GSD's cell operator (gsd_cell_update), per chain: coagulation and shattering (the two-moment
        !    collisions in the cell's gas: T, n_H, sigma and dx as the turbulence, local_rho, local_mu, n_e/n_H;
        !    with dust_eq_test sigma(n_H) and L(n_H) as compute_rate_caches), then thermal sputtering at the
        !    substep's gas temperature; the mass the grains lose goes back to the gas, every element in its
        !    fraction. If a chain's collisions do not reach dt, the substep is rejected (step_ok false).
        !    With growth (gsd_growth, process 3b), last per chain the exchange (accretion and sublimation), with the
        !    precool's record (T_d, f_bare, a*, P(Z): the Coulomb factors of the stages present now, gsd_charge_focus)
        !    and the stage fractions x0 at the operator's start; a partner element taken below zero rejects the
        !    substep. The stages of every element an exchange took up are rewritten from n0 x0 + dS (the uptake by
        !    the flux shares, every return in the fractions x0); the others keep xelem_ions untouched.
        ! dUU is the larger of the ODE's and the operator's, each against its own start: the operator's from
        ! the elements and the chains' total masses with the ODE's trace floors (gsd_chain_duu: not bin by bin;
        ! neither counts the jump of a closure spike that leaves the chain: gsd_jump_m, gsd_jump_el).
        ! A NaN/Inf from the operator is a bug (the operator is exact at any dt): it stops.
        ! In the RTZ single-cell replay (rtz_single_cell_test) every call prints the operator's inputs and
        ! outputs (lines 'GSD3 in' and 'GSD3 out'), which tests/gsd_p3_onecell replays through the mirror; with
        ! growth, per chain 'GSD3b in' and 'GSD3b out' (gsd_exchange_chain) and per rewritten element 'GSD3b ions'.
        use dust_gsd_update, only: gsd_cell_update, gsd_chain_duu, gsd_nchain, chains, chain_d1, gsd_jump_el, gsd_jump_m
        use dust_gsd_collisions, only: gsd_gas_t
        use dust_gsd_exchange, only: gsd_grow_t, gsd_exchange_formula, GSD_NFORM, GSD_ZMAX
        use dust_gsd_charging, only: gsd_charge_focus
        use dust_gsd, only: gsd_rhi
#ifdef RTZ
        use rtz_module, only: elements
        use rt_parameters, only: rtz_single_cell_test
#endif
        implicit none
        class(DustChemistryInfo), intent(inout) :: dinfo
        real(dp), intent(in) :: dt
        real(dp), intent(inout) :: nElement(:), xelem_ions(:,:)
        real(dp), intent(in), optional :: Np(:)
        logical, intent(out) :: step_ok
        real(dp), intent(out) :: dUU
        real(dp), dimension(1:ndust+npah) :: m0, m1, m2, m_bin
        real(dp), dimension(1:n_elements) :: n1, m_el, mass_g
        real(dp), dimension(1:n_elements,1) :: yg
        integer :: k, ii
        type(gsd_gas_t) :: gas
        type(gsd_grow_t) :: gr
        logical :: trace, cok

        ! 1. the ODE, and the numbers at a fixed in-bin state
        call bin_masses(dinfo, m0)
        call dust_ode_update(dinfo,nElement,xelem_ions,dt,Np,step_ok,dUU)
        if (.not. step_ok) return
        call bin_masses(dinfo, m1)
        do k = 1, ndust+npah
            if (m1(k) == m0(k)) cycle
            if (m0(k) > 0d0 .and. dinfo%gsd_nt(k) > 0d0) then
                if (k > npah .and. m1(k) > m0(k)) then
                    ! a dust bin's gain (PAH freezing; interim, review P2): the number kept, the top edge at most
                    if (m1(k) > gsd_rhi(k) * dinfo%gsd_nt(k)) then
                        dinfo%gsd_nt(k) = m1(k) / gsd_rhi(k)
                        gsd_freeze_ncap = gsd_freeze_ncap + 1
                    end if
                else
                    dinfo%gsd_nt(k) = dinfo%gsd_nt(k) * (max(m1(k), 0d0) / m0(k))
                end if
            else
                dinfo%gsd_nt(k) = max(m1(k), 0d0)
            end if
        end do
        if (.not. (gsd_sputtering .or. gsd_collisions .or. gsd_growth .or. gsd_coulomb_explosion)) return

        ! 2. the cell operator
        n1 = nElement(1:n_elements)
#ifdef RTZ
        if (gsd_growth) call growth_inputs()
#endif
        gas%T = dinfo%local_Tk
        gas%n_H = dinfo%local_nH
        if (dust_eq_test) then
            gas%v_turb = 5.67d5 * (dinfo%local_nH/1d2)**(-0.25d0)
            gas%L = 10d0 * pc2cm * (dinfo%local_nH/1d2)**(-1d0/3d0)
        else
            gas%v_turb = dinfo%local_sigma
            gas%L = dinfo%local_dx
        end if
        gas%rho_gas = dinfo%local_rho
        gas%mu = dinfo%local_mu
        gas%x_ion = min(max(dinfo%local_ne / dinfo%local_nH, 0d0), 1d0)
        trace = .false.
#ifdef RTZ
        trace = rtz_single_cell_test
        if (trace .and. gsd_collisions) write(*,'(A,*(ES25.16E3))') 'GSD4 cell', gas%n_H, gas%v_turb, gas%L, &
            & gas%rho_gas, gas%mu, gas%x_ion
        if (rtz_single_cell_test) write(*,'(A,*(ES25.16E3))') 'GSD3 in  ', dinfo%local_Tk, dt, nElement(1:n_elements), &
            dinfo%rho_dust(1:ndust), dinfo%gsd_nt(npah+1:npah+ndust)
#endif
        call gsd_cell_update(dinfo%rho_dust, dinfo%gsd_nt(npah+1:npah+ndust), nElement, dinfo%local_Tk, dt, gas, cok, &
            & trace, dinfo%gsd_xn, dinfo%gsd_xa, dinfo%gsd_xk, dinfo%gsd_astar, dinfo%gsd_zm, dinfo%gsd_zs, gr, &
            & dinfo%gsd_xc, dinfo%gsd_xf, dinfo%gsd_xs, dinfo%gsd_xo, dinfo%gsd_xl)
        if (.not. cok) then
            step_ok = .false.
            return
        end if
#ifdef RTZ
        if (gsd_growth) call growth_stages()
#endif
#ifdef RTZ
        if (rtz_single_cell_test) write(*,'(A,*(ES25.16E3))') 'GSD3 out ', nElement(1:n_elements), &
            dinfo%rho_dust(1:ndust), dinfo%gsd_nt(npah+1:npah+ndust)
        ! the chains' spike jumps, which dUU leaves out (gsd_jump_m: erosion and exchange; merged audit CODE B1)
        if (rtz_single_cell_test) write(*,'(A,*(ES25.16E3))') 'GSD3 jump ', gsd_jump_m(1:gsd_nchain)
#endif
        if (.not. (all(finite_dp(dinfo%rho_dust)) .and. all(finite_dp(dinfo%gsd_nt)) .and. &
                   all(finite_dp(nElement(1:n_elements))))) then
            write(*,'(A)') ' CALIMA GSD ERROR: NaN/Inf from the cell operator (gsd_cell_update)'
            write(*,'(A,3ES12.4)') '   T [K], nH [cm-3], dt [s] = ', dinfo%local_Tk, dinfo%local_nH, dt
            write(*,'(A,*(ES12.4))') '   M before (PAH first) = ', m1
            flush(6)
            call clean_stop
        end if
#ifdef RTZ
        do ii = 1, n_elements
            mass_g(ii) = elements(ii)%atomic_mass_g
        end do
        do ii = 1, n_elements
            if (elements(ii)%atomic_number > 0) &
                dUU = max(dUU, abs(nElement(ii) - gsd_jump_el(ii) - n1(ii)) * mass_g(ii) &
                    & / (n1(ii) * mass_g(ii) + y_min))
        end do
        yg(:,1) = n1 * mass_g
        call trace_reference_masses(npah, yg, m1, m_el, m_bin)
        call bin_masses(dinfo, m2)
        dUU = max(dUU, gsd_chain_duu(m1(npah+1:npah+ndust), m2(npah+1:npah+ndust), x_trace * m_bin(npah+1:npah+ndust)))
#endif
#ifdef RTZ
    contains
        subroutine growth_inputs()
            ! gr from the precool's record and the gas at the operator's start: x0(e, z) = xelem_ions(e, z+1)
            ! normalised over the element's ion stages; per chain the highest stage present in its formula's gas
            ! (the mirror's z_max) and the Coulomb factors of the stages up to it
            integer :: ic, nf, e, z, zt, d1, nb
            integer, dimension(1:GSD_NFORM) :: iel
            real(dp), dimension(1:GSD_NFORM) :: pg
            real(dp) :: sx
            gr%n_H = dinfo%local_nH
            gr%Td(1:ndust) = dinfo%T_dust(1:ndust)
            gr%fb(1:ndust) = dinfo%gsd_fbare(1:ndust)
            gr%astar(1:ndust) = dinfo%gsd_astar(1:ndust)
            gr%x0 = 0d0
            gr%dS = 0d0
            gr%upt = .false.
            do e = 1, n_elements
                if (elements(e)%atomic_number < 3) cycle
                sx = sum(xelem_ions(e, 1:elements(e)%n_ions))
                if (sx > 0d0) gr%x0(e, 0:elements(e)%n_ions - 1) = xelem_ions(e, 1:elements(e)%n_ions) / sx
            end do
            do ic = 1, gsd_nchain
                call gsd_exchange_formula(ic, nf, iel, pg)
                zt = 0
                do k = 1, nf
                    do z = GSD_ZMAX, 1, -1
                        if (gr%x0(iel(k), z) > 0d0) exit
                    end do
                    zt = max(zt, z)
                end do
                d1 = chain_d1(ic)
                nb = chains(ic)%nb
                gr%zt(ic) = zt
                call gsd_charge_focus(d1, nb, nf, iel(1:nf), gr%x0, zt, dinfo%gsd_pz_kind, dinfo%gsd_pz_lo, &
                    & dinfo%gsd_pz_n, dinfo%gsd_pz, dinfo%gsd_pz_T, dinfo%gsd_pz_zm, dinfo%gsd_pz_zs, dinfo%gsd_astar, &
                    & gr%D(d1:d1 + nb - 1, 0:zt), gr%charged(ic))
            end do
        end subroutine growth_inputs
        subroutine growth_stages()
            ! the stages of every element an exchange took up: s_z = n0 x0_z + dS_z (>= 0 to round-off), normalised
            integer :: e, ni
            real(dp), dimension(0:GSD_ZMAX) :: sz
            real(dp) :: ss
            do e = 1, n_elements
                if (.not. gr%upt(e)) cycle
                ni = elements(e)%n_ions
                sz(0:ni - 1) = max(n1(e) * gr%x0(e, 0:ni - 1) + gr%dS(e, 0:ni - 1), 0d0)
                ss = sum(sz(0:ni - 1))
                if (ss > 0d0) xelem_ions(e, 1:ni) = sz(0:ni - 1) / ss
                if (rtz_single_cell_test) write(*,'(A,2I4,*(ES25.16E3))') 'GSD3b ions ', e, ni, xelem_ions(e, 1:ni)
            end do
        end subroutine growth_stages
#endif
    end subroutine gsd_dust_update

    subroutine bin_masses(dinfo, m)
        ! m <-- every bin's mass density [g cm-3], PAH bins first (the GSD's and the ODE's order)
        class(DustChemistryInfo), intent(in) :: dinfo
        real(dp), dimension(:), intent(out) :: m
        if (npah > 0) m(1:npah) = dinfo%rho_pah(1:npah)
        if (ndust > 0) m(npah+1:npah+ndust) = dinfo%rho_dust(1:ndust)
    end subroutine bin_masses
#endif

    subroutine dust_ode_update(dinfo,nElement,xelem_ions,dt,Np,step_ok, dUU)
        ! The dust ODE over one RTZ substep (compute_dust_update)

        use ode_driver_mod, only: integrate_dust_ode
        use ode_interface_mod, only: dust_solver_step
        use dust_rhs_mod, only: dust_rhs
        use dust_rates, only: compute_rate_caches
        use dust_radiative_torques, only: total_radiative_torque,IR_damping_factor
#ifdef RTZ
        use rtz_module, only:elements
#endif

        implicit none

        ! ---- Inputs ----
        class(DustChemistryInfo), intent(inout) :: dinfo
        real(dp), intent(in) :: dt
        real(dp), intent(inout) :: nElement(:), xelem_ions(:,:)
        real(dp), intent(in), optional :: Np(:)
        logical, intent(out) :: step_ok

        ! --- Local variables ----
        integer :: ii, jj, ndust_total
        real(dp) :: sum_check
        real(dp), pointer :: y_gas(:,:), y_gas_out(:,:)
        real(dp), pointer :: y_dust(:), y_dust_out(:)
        real(dp) :: mass_g(n_elements)   ! element atomic masses — populated once via #ifdef, used throughout
        real(dp) :: h_init_val           ! substep hint for integrate_dust_ode
        real(dp) :: m_el(n_elements), m_bin(ndust+npah)  ! reference masses of the trace floors [g cm-3]

        real(dp), intent(out) :: dUU

        dUU = 0.0_dp ! should I keep previous values?

        ! Populate mass_g once so the pack/unpack loops below are #ifdef-free.
#ifdef RTZ
        do ii = 1, n_elements
            mass_g(ii) = elements(ii)%atomic_mass_g
        end do
#else
        mass_g(:) = el_atomic_masses_g(1:n_elements)
#endif

        ! If no dust or PAH process is active, just return
        if (ndust_processes.eq.0 .and. npah_processes.eq.0) then
            step_ok = .true.
            return
        end if

        ! Precompute/cache rate factors for this cell-update step
        call compute_rate_caches(dinfo, nElement)

        ! 1. Compute the local RAT-D quantities if we run with dust_ratd
        if (dust_ratd) then
            if (present(Np)) then
                ! the energy densities of this call's Np (with the dust IR emission added since the precool)
                dinfo%Erad = Np * dinfo%group_eV * eV2erg
                do ii = 1, dinfo%ndust
                    dinfo%rat_torque(ii) = total_radiative_torque(dinfo%local_rad_ani,dinfo%Erad,&
                                                            dinfo%group_eV,dinfo%nGroups,&
                                                            dinfo%local_c,dinfo%csrat_dust(:,ii))
                end do
            end if
            dinfo%IR_damp_factor = IR_damping_factor(dinfo%local_G0*1.13d0,nElement(1),dinfo%local_Tk,dinfo%T_dust)
            do ii = 1, dinfo%ndust
                dinfo%rat_torque(ii) = dinfo%rat_torque(ii) + dustbins_props(ii)%RAT_torque_0 * dinfo%G0_background
            end do
        end if

        ! 2. Now setup the arrays for gas and dust quantities to send to the ODE solver
        ndust_total = 0
        if (dinfo%ndust > 0) ndust_total = ndust_total + dinfo%ndust
        if (dinfo%npah > 0) ndust_total = ndust_total + dinfo%npah

        if (carry_gas_ions) then
            call ensure_update_cache(n_elements, n_elements + 1, ndust_total)
        else
            call ensure_update_cache(n_elements, 1, ndust_total)
        end if
        y_gas => y_gas_cache; y_gas_out => y_gas_out_cache
        y_dust => y_dust_cache; y_dust_out => y_dust_out_cache

        if (carry_gas_ions) then
            do ii = 1, n_elements
                y_gas(ii,1) = nElement(ii) * mass_g(ii)
                y_gas(ii,2:n_elements+1) = nElement(ii) * xelem_ions(ii,:) * mass_g(ii)
            end do
        else
            do ii = 1, n_elements
                y_gas(ii,1) = nElement(ii) * mass_g(ii)
            end do
        end if
        ! Pack y_dust: PAH bins first [1:npah], then grain bins [npah+1:npah+ndust].
        ! This convention is mirrored in the unpack block below and in integrate_dust_ode.
        if (dinfo%ndust > 0 .and. dinfo%npah > 0) then
            y_dust(1:dinfo%npah) = dinfo%rho_pah(1:dinfo%npah)
            y_dust(dinfo%npah+1:dinfo%npah+dinfo%ndust) = dinfo%rho_dust(1:dinfo%ndust)
        else if (dinfo%ndust > 0) then
            y_dust(1:dinfo%ndust) = dinfo%rho_dust(1:dinfo%ndust)
        else if (dinfo%npah > 0) then
            y_dust(1:dinfo%npah) = dinfo%rho_pah(1:dinfo%npah)
        end if

        ! 3. Now we are ready to call the ODE solver to integrate the dust evolution.
        ! Guard against an uninitialised procedure pointer (set by init_dust_solver based
        ! on dust_solver_type); a null dereference here would be a silent SIGSEGV.
        if (.not. associated(dust_solver_step)) then
            print *, "FATAL ERROR: dust_solver_step is not associated. Check dust_solver_type in namelist."
            call clean_stop
        end if
        step_ok = .true.
        h_init_val = dt
        if (last_h_ode > 0.0_dp) h_init_val = last_h_ode
        call integrate_dust_ode(dinfo,dt,y_gas,y_dust,dust_rhs,dust_solver_step,&
                                y_gas_out,y_dust_out,h_init_val,0d0,dt,&
                                debug_flag=dust_debug,step_ok=step_ok,h_last=last_h_ode)

        ! 3b. A NaN/Inf result is never a valid state, and it passes every later check of the caller
        ! (comparisons with NaN are false): the RTZ step then rejected each retry on the ions, halved
        ! ddt to zero and froze the cell. Reject it here, before it reaches nElement and the dust,
        ! and stop if the rates are already non-finite at the starting state (a bug in a rate).
        if (.not. (all(finite_dp(y_dust_out(1:ndust_total))) .and. all(finite_dp(y_gas_out)))) then
            call check_dust_rates_finite(dinfo, dt, y_gas, y_dust(1:ndust_total))
            step_ok = .false.
            return
        end if

        ! 4. Update the dinfo with the new values after the ODE step
        if (carry_gas_ions) then
            do ii = 1, n_elements
                nElement(ii) = y_gas_out(ii,1) / mass_g(ii)
                if (nElement(ii) > 1d-30) then
                    xelem_ions(ii,:) = y_gas_out(ii,2:n_elements+1) / nElement(ii) / mass_g(ii)
                    ! Make sure that xelem_ions add up to 1 for each element
                    sum_check = sum(xelem_ions(ii,:))
                    if (sum_check > 1d-30) then
                        xelem_ions(ii,:) = xelem_ions(ii,:) / sum_check
                    end if
                end if
            end do
        else
            do ii = 1, n_elements
                nElement(ii) = y_gas_out(ii,1) / mass_g(ii)
            end do
        end if

        ! Unpack y_dust_out: PAH bins first [1:npah], grain bins [npah+1:npah+ndust].
        if (dinfo%ndust > 0 .and. dinfo%npah > 0) then
            dinfo%rho_pah(1:dinfo%npah) = y_dust_out(1:dinfo%npah)
            dinfo%rho_dust(1:dinfo%ndust) = y_dust_out(dinfo%npah+1:dinfo%npah+dinfo%ndust)
        else if (dinfo%ndust > 0) then
            dinfo%rho_dust(1:dinfo%ndust) = y_dust_out(1:dinfo%ndust)
        else if (dinfo%npah > 0) then
            dinfo%rho_pah(1:dinfo%npah) = y_dust_out(1:dinfo%npah)
        end if

#ifdef RTZ
        ! Compute dUU: the maximum fractional change in any gas or dust species over this step.
        ! dUU is returned *unscaled* (pure fractional change, dimensionless).
        ! The caller (rtz_cool_step in rtz_cooling_module.f90) multiplies by one_over_x_FRAC
        ! before comparing against the RTZ convergence criterion.

        ! check for gas
        do ii = 1, n_elements
            if (elements(ii)%atomic_number > 0) then
                dUU = max(dUU, abs(y_gas_out(ii,1)-y_gas(ii,1))/(y_gas(ii,1)+y_min))

                ! if not, ion part is zero
                if (carry_gas_ions) then
                    do jj=1,elements(ii)%n_ions
                        dUU = max(dUU, abs(y_gas_out(ii,1+jj)-y_gas(ii,1+jj))/(y_gas(ii,1+jj)+y_min))
                    end do
                end if

            end if
        end do

        ! check for dust. Trace bins are floored as RTZ floors the ion fractions (x + x_fm): each change
        ! is measured against y + x_trace * m, with m the mass the bin's scarcest element could make.
        ! Not the gas, above: it is updated explicitly (what the bins do not take), so a depleted
        ! element needs the relative limit to stay positive; the bins (Anninos) are positive and stable.
        call trace_reference_masses(dinfo%npah, y_gas, y_dust(1:ndust_total), m_el, m_bin(1:ndust_total))
        do ii = 1, ndust_total
            dUU = max(dUU, abs(y_dust_out(ii)-y_dust(ii))/(y_dust(ii)+x_trace*m_bin(ii)+y_min))
        end do
#endif

    end subroutine dust_ode_update

    subroutine check_dust_rates_finite(dinfo, dt, y_gas, y_dust)
        ! Called when a dust update came out NaN/Inf. Finite rates at the starting state mean the step
        ! blew up: return, and the caller retries with a smaller dt. Non-finite rates there are a bug in
        ! a rate (a smaller dt cannot help): print the cell and stop. With dust_debug, also name the
        ! process(es) that produced it.
        use dust_rhs_mod, only: dust_rhs
        implicit none
        class(DustChemistryInfo), intent(in) :: dinfo
        real(dp), intent(in) :: dt, y_gas(:,:), y_dust(:)
        real(dp), allocatable :: dydt_gas(:,:), dydt_dust(:,:)
        integer :: i

        allocate(dydt_gas(size(y_gas,1), size(y_gas,2)), dydt_dust(size(y_dust), 2))
        call dust_rhs(dinfo, y_gas, y_dust, dydt_gas, dydt_dust, write_cache=.false.)
        if (all(finite_dp(dydt_gas)) .and. all(finite_dp(dydt_dust))) then
            if (dust_debug) write(*,'(A,ES10.3,A)') ' CALIMA: dust update NaN/Inf over dt = ', dt, &
                                                   ' s with finite rates at its start; step rejected'
            return
        end if

        write(*,'(A)') ' CALIMA ERROR: NaN/Inf dust rates at the start of a dust update'
        write(*,'(A,4ES12.4)') '   T [K], nH, ne [cm-3], rho [g cm-3] = ', dinfo%local_Tk, dinfo%local_nH, &
                                dinfo%local_ne, dinfo%local_rho
        write(*,'(A,3ES12.4)') '   mu, sigma [cm s-1], dx [cm]       = ', dinfo%local_mu, dinfo%local_sigma, dinfo%local_dx
        if (dust_eq_test) write(*,'(A)') '   (dust_eq_test: the grain-grain rates use sigma and L set from nH, not these)'
        write(*,'(A,*(ES12.4))') '   rho bins (PAH first) [g cm-3]     = ', y_dust
        write(*,'(A,*(ES12.4))') '   d/dt, production                  = ', dydt_dust(:,1)
        write(*,'(A,*(ES12.4))') '   d/dt, destruction                 = ', dydt_dust(:,2)
        if (dust_debug) then
            ! each process on its own (the running sum would carry one process's NaN into the rest)
            do i = 1, ndust_processes
                dydt_gas = 0d0; dydt_dust = 0d0
                call dust_processes_list(i)%comp_rate(dinfo, y_gas, y_dust, dydt_gas, dydt_dust)
                if (.not. (all(finite_dp(dydt_gas)) .and. all(finite_dp(dydt_dust)))) &
                    write(*,'(A,A)') '   NaN/Inf from dust process: ', trim(dust_processes_list(i)%name)
            end do
            do i = 1, npah_processes
                dydt_gas = 0d0; dydt_dust = 0d0
                call pah_processes_list(i)%comp_rate(dinfo, y_gas, y_dust, dydt_gas, dydt_dust)
                if (.not. (all(finite_dp(dydt_gas)) .and. all(finite_dp(dydt_dust)))) &
                    write(*,'(A,A)') '   NaN/Inf from PAH process: ', trim(pah_processes_list(i)%name)
            end do
        else
            write(*,'(A)') '   rerun with dust_debug=.true. to see which process'
        end if
        flush(6)   ! clean_stop aborts MPI, which can drop unflushed output
        call clean_stop
    end subroutine check_dust_rates_finite

    subroutine ensure_update_cache(n1, n2, ndust_total)
        integer, intent(in) :: n1, n2, ndust_total
        logical :: need_realloc

        need_realloc = .false.
        if (.not. allocated(y_gas_cache)) then
            need_realloc = .true.
        else if (size(y_gas_cache,1) /= n1 .or. size(y_gas_cache,2) /= n2) then
            need_realloc = .true.
        end if

        if (need_realloc) then
            if (allocated(y_gas_cache)) then
                deallocate(y_gas_cache)
                deallocate(y_gas_out_cache)
            end if
            allocate(y_gas_cache(n1, n2))
            allocate(y_gas_out_cache(n1, n2))
        end if

        need_realloc = .false.
        if (.not. allocated(y_dust_cache)) then
            need_realloc = .true.
        else if (size(y_dust_cache) /= ndust_total) then
            need_realloc = .true.
        end if

        if (need_realloc) then
            if (allocated(y_dust_cache)) then
                deallocate(y_dust_cache)
                deallocate(y_dust_out_cache)
            end if
            allocate(y_dust_cache(ndust_total))
            allocate(y_dust_out_cache(ndust_total))
        end if
    end subroutine ensure_update_cache

end module dust_interface
