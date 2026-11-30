module dust_rates
    use amr_parameters, only: dp
    use constants
    use dust_commons
    use dust_utils
#ifdef RTZ
    use rtz_module, only: elements
#endif

    implicit none

    public :: compute_rate_caches

    ! Cached collision speeds of every pair [cm/s], over its Gaussian relative velocity (rms from
    ! grain_relative_velocity, shifted by the TVA drift difference; gaussian_collision_speeds):
    !   v_rel   the rms relative speed (shattering impact energy)
    !   v_mean  the mean over all collisions (shattering collision rate)
    !   v_stick the mean over the collisions below the sticking threshold (coagulation, PAH freezing)
    real(dp), allocatable, save :: cached_v_rel_dust_dust(:,:)
    real(dp), allocatable, save :: cached_v_mean_dust_dust(:,:)
    real(dp), allocatable, save :: cached_v_stick_dust_dust(:,:)
    real(dp), allocatable, save :: cached_v_stick_pah_dust(:,:)
    real(dp), allocatable, save :: cached_chi_frag_dust(:,:,:)
    real(dp), allocatable, save :: cached_chi_frag_pah(:,:,:)
    real(dp), allocatable, save :: cached_chi_frag_dest(:,:)
    ! dust_shat_phi_min (physics option): whether the pair (target, impactor) shatters (phi >= dust_shat_phi_min)
    logical, allocatable, save :: cached_shat_on(:,:)
    ! log10 of the gas temperature and of the FUV field of the dust update (compute_rate_caches), for the rates
    real(dp), save :: rc_lT = 0d0, rc_lG0 = 0d0
    ! log10(0) = -Inf (init_rate_constants), for rc_lG0 where G0 = 0: the value log10 gives, without its
    ! divide-by-zero exception (which aborts builds with -ffpe-trap=zero)
    real(dp), save :: rc_log10_zero = 0d0
    ! Constants of the bins and pairs, set once at init (init_rate_constants), each the expression the rates
    ! evaluated in every call: the accretion limiter denominators el_mfractions(k) sqrt(el_atomic_masses_g(k)),
    ! the coagulation mass fractions m_i/(m_i+m_k), m_k/(m_i+m_k), the geometric cross sections pi (a_1+a_2)^2 of
    ! the dust-dust and PAH-dust pairs, 0.5 m_1 m_2/(m_1+m_2) and m Q* (shattering), nint of the PAH charge states
    real(dp), allocatable, save :: rc_acc_den(:,:), rc_coag_fi(:,:), rc_coag_fk(:,:)
    real(dp), allocatable, save :: rc_xs_dd(:,:), rc_xs_pd(:,:), rc_mred_half(:,:), rc_mq(:)
    integer, allocatable, save :: rc_pah_iz(:,:)

    contains

    subroutine init_rate_constants()
        ! The constants above, from the bin properties (dust_init, after they are set)
        use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_negative_inf
        integer :: ii, kk, pp, jj, ii1, ii2, kk_loc, nmax
        real(dp) :: mi, mk, msum
        rc_log10_zero = ieee_value(1d0, ieee_negative_inf)
        nmax = 1
        do ii = 1, ndust
            nmax = max(nmax, dustbins_props(ii)%nelements)
        end do
        if (allocated(rc_acc_den)) deallocate(rc_acc_den, rc_coag_fi, rc_coag_fk, rc_xs_dd, rc_xs_pd, &
                                               rc_mred_half, rc_mq, rc_pah_iz)
        allocate(rc_acc_den(nmax, max(ndust,1)), rc_coag_fi(max(ndust,1), max(ndust,1)), &
                 rc_coag_fk(max(ndust,1), max(ndust,1)), rc_xs_dd(max(ndust,1), max(ndust,1)), &
                 rc_xs_pd(max(npah,1), max(ndust,1)), rc_mred_half(max(ndust,1), max(ndust,1)), rc_mq(max(ndust,1)))
        rc_acc_den = 1d0; rc_coag_fi = 0d0; rc_coag_fk = 0d0; rc_xs_dd = 0d0; rc_xs_pd = 0d0
        rc_mred_half = 0d0; rc_mq = 1d0
        do ii = 1, ndust
            do kk = 1, dustbins_props(ii)%nelements
                rc_acc_den(kk, ii) = dustbins_props(ii)%el_mfractions(kk) * sqrt(dustbins_props(ii)%el_atomic_masses_g(kk))
            end do
            rc_mq(ii) = dustbins_props(ii)%mgrain*dustbins_props(ii)%catastrophic_spec_energy
            do kk = 1, ndust
                rc_xs_dd(ii, kk) = pi * (dustbins_props(ii)%asize_cm + dustbins_props(kk)%asize_cm)**2d0
                rc_mred_half(ii, kk) = 5d-1 * (dustbins_props(ii)%mgrain*dustbins_props(kk)%mgrain) / &
                                       (dustbins_props(ii)%mgrain+dustbins_props(kk)%mgrain)
            end do
        end do
        do jj = 1, ndchemtype
            ii1 = istart_chemtype(jj)
            ii2 = ii1 + dustbins_per_chemtype(jj) - 1
            do ii = ii1, ii2 - 1
                do kk = ii, ii2
                    mi = dustbins_props(ii)%mgrain
                    mk = dustbins_props(kk)%mgrain
                    msum = mi + mk
                    rc_coag_fi(ii, kk) = mi / msum
                    rc_coag_fk(ii, kk) = mk / msum
                end do
            end do
        end do
        nmax = 1
        do pp = 1, npah
            nmax = max(nmax, pahbins_props(pp)%ncharge_states)
        end do
        allocate(rc_pah_iz(nmax, max(npah,1)))
        rc_pah_iz = 0
        do pp = 1, npah
            do kk = 1, ndust
                rc_xs_pd(pp, kk) = pi * (pahbins_props(pp)%apah_cm + dustbins_props(kk)%asize_cm)**2d0
            end do
            do ii = 1, pahbins_props(pp)%ncharge_states
                rc_pah_iz(ii, pp) = nint(pahbins_props(pp)%charge_states(ii))
            end do
        end do
    end subroutine init_rate_constants

    pure real(dp) function pair_drift(dust_info, is1, is2)
        ! |w_1 - w_2|: the systematic relative velocity of TVA species is1 and is2 (PAH bins, then
        ! dust bins) in this cell [cm/s]; 0 without the TVA drift
        class(DustChemistryInfo), intent(in) :: dust_info
        integer, intent(in) :: is1, is2
        pair_drift = 0d0
        if (dust_info%has_drift) pair_drift = sqrt(sum((dust_info%w_drift(is1,:) - dust_info%w_drift(is2,:))**2))
    end function pair_drift

    subroutine ensure_rate_caches(dust_info)
        ! Ensure that the rate cache arrays are allocated with the correct dimensions.
        ! dust_info --> DustChemistryInfo type with the current number of dust and PAH bins.
        class(DustChemistryInfo), intent(in) :: dust_info
        integer :: ndust, npah
        ndust = dust_info%ndust
        npah = dust_info%npah
        
        if (.not. allocated(cached_v_rel_dust_dust)) then
            allocate(cached_v_rel_dust_dust(ndust, ndust))
            allocate(cached_v_mean_dust_dust(ndust, ndust))
            allocate(cached_v_stick_dust_dust(ndust, ndust))
            allocate(cached_chi_frag_dust(ndust, ndust, ndust))
            allocate(cached_chi_frag_pah(ndust, ndust, npah))
            allocate(cached_chi_frag_dest(ndust, ndust))
        else if (size(cached_v_rel_dust_dust,1) /= ndust) then
            deallocate(cached_v_rel_dust_dust, cached_v_mean_dust_dust, cached_v_stick_dust_dust, &
                       cached_chi_frag_dust, cached_chi_frag_pah, cached_chi_frag_dest)
            allocate(cached_v_rel_dust_dust(ndust, ndust))
            allocate(cached_v_mean_dust_dust(ndust, ndust))
            allocate(cached_v_stick_dust_dust(ndust, ndust))
            allocate(cached_chi_frag_dust(ndust, ndust, ndust))
            allocate(cached_chi_frag_pah(ndust, ndust, npah))
            allocate(cached_chi_frag_dest(ndust, ndust))
        end if
        
        if (allocated(cached_shat_on)) then
            if (size(cached_shat_on,1) /= ndust) deallocate(cached_shat_on)
        end if
        if (.not. allocated(cached_shat_on)) allocate(cached_shat_on(ndust, ndust))

        if (.not. allocated(cached_v_stick_pah_dust)) then
            allocate(cached_v_stick_pah_dust(npah, ndust))
        else if (size(cached_v_stick_pah_dust,1) /= npah .or. size(cached_v_stick_pah_dust,2) /= ndust) then
            deallocate(cached_v_stick_pah_dust)
            allocate(cached_v_stick_pah_dust(npah, ndust))
        end if
    end subroutine ensure_rate_caches

    subroutine compute_rate_caches(dust_info, nElement)
        ! Compute and cache relative velocities, sticking probabilities, and shattered
        ! fragment distributions for all grain pairs to avoid redundant computations inside
        ! the ODE solver RHS evaluations.
        ! dust_info --> DustChemistryInfo type with the current cell's physical properties.
        use dust_dynamics, only: grain_relative_velocity, gaussian_collision_speeds
        class(DustChemistryInfo), intent(in) :: dust_info
        real(dp), intent(in) :: nElement(:)
        integer :: ii, kk, jj, pp, C_index, ii1, ii2, kk_loc, dust_start, dust_end
        real(dp) :: temp_sigma, temp_L
        real(dp) :: v_rel, v_coag, mu, v_stick, v_mean, v_rms
        real(dp) :: reduced_mass, v_stick_thresh
        logical :: interact_pah_flag
        
        real(dp) :: nO, vth, N_mono, f_ice_ii, enhan_factor_pair, f_ice_cold
        real(dp), dimension(1:max(1, ndust)) :: enhan_factor   ! fixed size: no allocation per call
        
        rc_lT = log10(dust_info%local_Tk)    ! the rates' log10 T and log10 G0 (once per dust update)
        if (dust_info%local_G0 == 0d0) then
            rc_lG0 = rc_log10_zero
        else
            rc_lG0 = log10(dust_info%local_G0)
        end if
        call ensure_rate_caches(dust_info)
        
        if (dust_eq_test) then
            temp_sigma = 5.67d5 * (dust_info%local_nH/1d2)**(-0.25d0)
            temp_L = 10d0 * pc2cm * (dust_info%local_nH/1d2)**(-1d0/3d0)
        else
            temp_sigma = dust_info%local_sigma
            temp_L = dust_info%local_dx
        end if

#if NGSD == 0
        ! (NGSD=1: coagulation and shattering are the GSD's collision operator, which needs neither the
        ! dust-dust speeds, parts 1 and 3, nor the ice factor; PAH freezing keeps part 2)
        if (poppe_ice_enhancement) then
            if (size(nElement) >= 8) then
                nO = nElement(8)
            else
                nO = 0d0
            end if
            vth = 3624.65d0 * sqrt(dust_info%local_Tk)
            N_mono = 2d0 * nO * vth / (max(dust_info%local_G0, 1d-5) * 3d5)
            ! the same for every bin below 100 K, and 1 exactly for N_mono >= 50 (exp(-50) < 2^-54)
            if (N_mono >= 50d0) then
                f_ice_cold = 1d0
            else
                f_ice_cold = 1d0 - exp(-N_mono)
            end if
            do ii = 1, dust_info%ndust
                if (dust_info%T_dust(ii) >= 100d0) then
                    f_ice_ii = 0d0
                else
                    f_ice_ii = f_ice_cold
                end if
                enhan_factor(ii) = 1d0 + 3d0 * f_ice_ii
            end do
        end if

        ! 1. Cache dust-dust collision speeds
        do jj = 1, ndchemtype
            ii1 = istart_chemtype(jj)
            ii2 = ii1 + dustbins_per_chemtype(jj) - 1

            do ii = ii1, ii2
                do kk = ii, ii2
                    kk_loc = kk - ii1 + 1
                    v_rel = grain_relative_velocity(dust_info%local_Tk,&
                                                    dust_info%local_rho,dust_info%local_nH,&
                                                    dust_info%local_ne,temp_sigma,dust_info%local_mu,temp_L,&
                                                    dustbins_props(ii)%asize_cm,&
                                                    dustbins_props(kk)%asize_cm,&
                                                    dustbins_props(ii)%sgrain,&
                                                    dustbins_props(kk)%sgrain,&
                                                    dustbins_props(ii)%mgrain,&
                                                    dustbins_props(kk)%mgrain)
                    ! Coagulation threshold (Chokshi et al. 1993): only the collisions below it stick
                    v_coag = 0d0
                    if (allocated(dustbins_props(ii)%vthresh_coag)) then
                        if (kk_loc <= size(dustbins_props(ii)%vthresh_coag)) then
                            v_coag = dustbins_props(ii)%vthresh_coag(kk_loc)
                            if (poppe_ice_enhancement) then
                                enhan_factor_pair = 0.5d0 * (enhan_factor(ii) + enhan_factor(kk))
                                v_coag = enhan_factor_pair * v_coag
                            end if
                        end if
                    end if
                    mu = pair_drift(dust_info, dust_info%npah+ii, dust_info%npah+kk)
                    call gaussian_collision_speeds(v_rel, mu, v_coag, v_stick, v_mean, v_rms)
                    cached_v_rel_dust_dust(ii,kk) = v_rms
                    cached_v_rel_dust_dust(kk,ii) = v_rms
                    cached_v_mean_dust_dust(ii,kk) = v_mean
                    cached_v_mean_dust_dust(kk,ii) = v_mean
                    cached_v_stick_dust_dust(ii,kk) = v_stick
                    cached_v_stick_dust_dust(kk,ii) = v_stick
                end do
            end do
        end do
#endif

        ! 2. Cache PAH-dust sticking speeds
#if NPAH > 0
        do pp = 1, dust_info%npah
            dust_start = pahbins_props(pp)%dust_index_interact
            if (dust_start <= 0) cycle
            dust_end = min(dust_info%ndust, dust_start + pahbins_props(pp)%nd_bins - 1)
            
            do kk = dust_start, dust_end
                if (.not. dustbins_props(kk)%interact_pah) cycle
                v_rel = grain_relative_velocity(dust_info%local_Tk,dust_info%local_rho,&
                                               dust_info%local_nH,dust_info%local_ne,temp_sigma,dust_info%local_mu,temp_L,&
                                               dustbins_props(kk)%asize_cm,pahbins_props(pp)%apah_cm,&
                                               dustbins_props(kk)%sgrain,pahbins_props(pp)%spah,&
                                               dustbins_props(kk)%mgrain,pahbins_props(pp)%mpah)
                ! the PAH sticks below the speed of a collision energy of 1 eV
                reduced_mass = (pahbins_props(pp)%mpah * dustbins_props(kk)%mgrain) / &
                               (pahbins_props(pp)%mpah + dustbins_props(kk)%mgrain)
                v_stick_thresh = sqrt(2d0 * eV2erg / max(reduced_mass, 1d-99))
                mu = pair_drift(dust_info, pp, dust_info%npah+kk)
                call gaussian_collision_speeds(v_rel, mu, v_stick_thresh, v_stick, v_mean, v_rms)
                cached_v_stick_pah_dust(pp,kk) = v_stick
            end do
        end do
#endif

        ! 3. Cache shattering fragments
#if NGSD == 0
        do jj = 1, ndchemtype
            ii1 = istart_chemtype(jj)
            ii2 = ii1 + dustbins_per_chemtype(jj) - 1
            interact_pah_flag = dustbins_props(ii1)%interact_pah .and. dust_info%npah > 0
            
            do ii = ii1, ii2
                do kk = ii1, ii2
                    call compute_shattered_fragments_direct(dust_info,ii,kk,temp_sigma,temp_L,&
                                                         cached_chi_frag_dest(ii,kk),&
                                                         cached_chi_frag_dust(ii,kk,ii1:ii2),&
                                                         cached_chi_frag_pah(ii,kk,1:dust_info%npah),&
                                                         interact_pah_flag)
                end do
            end do
        end do
#endif
    end subroutine compute_rate_caches

    subroutine compute_shattered_fragments_direct(dust_info,id1,id2,local_sigma,local_L,chi_frag_dest_out,chi_frag_out,chi_frag_pah_out,interact_pah)
        ! Compute the fragmented mass distribution resulting from the shattering collision
        ! between target grain id1 and impactor grain id2.
        ! dust_info          --> DustChemistryInfo type with target/impactor properties.
        ! id1                --> Target grain bin index.
        ! id2                --> Impactor grain bin index.
        ! local_sigma        --> Local velocity dispersion [cm s-1].
        ! local_L            --> Local spatial scale [cm].
        ! chi_frag_dest_out  <-- Fraction of shattered mass destroyed (sputtered) to gas phase.
        ! chi_frag_out       <-- Mass distribution of shattered fragments in dust bins.
        ! chi_frag_pah_out   <-- Mass distribution of shattered fragments in PAH bins.
        ! interact_pah       --> Logical flag indicating whether PAH-dust interaction is active.
        implicit none

        class(DustChemistryInfo), intent(in) :: dust_info
        integer, intent(in) :: id1, id2
        real(dp), intent(in) :: local_sigma, local_L
        logical, intent(in) :: interact_pah
        real(dp), intent(out) :: chi_frag_dest_out
        real(dp), dimension(:), intent(out) :: chi_frag_out
        real(dp), dimension(:), intent(out) :: chi_frag_pah_out

        integer :: pp_local, ll_local, ii1, ii2, nearest_idx
        integer :: global_ii1, global_ii2, ll_global
        real(dp) :: E_imp, phi, m_ej, m_remnant, m_max, m_min
        real(dp) :: prefactor, m_tot, denom, logdist, min_logdist
        logical :: remnant_assigned
        real(dp) :: m_max_pow, m_min_pow
        real(dp) :: v_rel_out
        logical :: all_dest

        ii1 = lbound(chi_frag_out, 1)
        ii2 = ubound(chi_frag_out, 1)

        global_ii1 = istart_chemtype(dustbins_props(id1)%interact_group)
        global_ii2 = global_ii1 + dustbins_per_chemtype(dustbins_props(id1)%interact_group) - 1

        v_rel_out = cached_v_rel_dust_dust(id1, id2)

        E_imp = rc_mred_half(id1, id2) * v_rel_out**2d0
        phi = E_imp / rc_mq(id1)
        m_ej = phi / (1d0 + phi) * dustbins_props(id1)%mgrain

        m_remnant = dustbins_props(id1)%mgrain - m_ej
        m_max = 2d-2*m_ej
        m_min = 1d-6*m_max

        ! dust_shat_phi_min (physics option, default 0): a pair below it does not shatter
        cached_shat_on(id1, id2) = .not. (phi < dust_shat_phi_min)
        if (.not. cached_shat_on(id1, id2)) then
            chi_frag_dest_out = 0d0
            chi_frag_out(:) = 0d0
            chi_frag_pah_out(:) = 0d0
            return
        end if

        ! every fragment below every destination bin (frag_edge): the destroyed fraction is m_ej, no pow
        all_dest = m_max < frag_edge(id1)
        if (all_dest) then
            m_max_pow = 0d0
            m_min_pow = 0d0
            prefactor = 0d0
        else
        if (m_ej > tiny(m_ej)) then
            m_max_pow = m_max**slope_frag_func
            m_min_pow = m_max_pow * frag_min_pow_fac     ! (1e-6 m_max)**s
            denom = m_max_pow - m_min_pow
            if (abs(denom) > tiny(denom)) then
                prefactor = m_ej / denom
            else
                prefactor = 0d0
            end if
        else
            m_max_pow = 0d0
            m_min_pow = 0d0
            prefactor = 0d0
        end if
        end if

        chi_frag_dest_out = 0d0
        chi_frag_out(:) = 0d0
        chi_frag_pah_out(:) = 0d0
        if (all_dest .and. m_ej > tiny(m_ej)) chi_frag_dest_out = m_ej
        if (prefactor > 0d0) then
#if NPAH > 0
            if (interact_pah) then
                if (m_min < pahbins_props(1)%mpah_min) then
                    chi_frag_dest_out = prefactor * (pow_min_mmax(pahbins_props(1)%mpah_min,pahbins_props(1)%mpah_min_pow) - m_min_pow)
                end if
            else
                if (m_min < dustbins_props(global_ii1)%mgrain_min) then
                    chi_frag_dest_out = prefactor * (pow_min_mmax(dustbins_props(global_ii1)%mgrain_min,dustbins_props(global_ii1)%mgrain_min_pow) &
                                                     - m_min_pow)
                end if
            end if
#else
            if (m_min < dustbins_props(global_ii1)%mgrain_min) then
                chi_frag_dest_out = prefactor * (pow_min_mmax(dustbins_props(global_ii1)%mgrain_min,dustbins_props(global_ii1)%mgrain_min_pow) &
                                                 - m_min_pow)
            end if
#endif
        end if

#if NPAH > 0
        if (interact_pah .and. prefactor > 0d0) then
            do pp_local = 1, dust_info%npah
                if ((m_min.ge.pahbins_props(pp_local)%mpah_max).or.(m_max<pahbins_props(pp_local)%mpah_min)) then
                    chi_frag_pah_out(pp_local) = 0d0
                else
                    chi_frag_pah_out(pp_local) = prefactor * (pow_min_mmax(pahbins_props(pp_local)%mpah_max,pahbins_props(pp_local)%mpah_max_pow) - &
                                                    pow_max_mmin(pahbins_props(pp_local)%mpah_min,pahbins_props(pp_local)%mpah_min_pow))
                end if
            end do
        end if
#endif

        if (prefactor > 0d0) then
            do ll_local = ii1, ii2
                ll_global = ll_local + global_ii1 - ii1
                if ((m_min.ge.dustbins_props(ll_global)%mgrain_max).or.(m_max<dustbins_props(ll_global)%mgrain_min)) then
                    chi_frag_out(ll_local) = 0d0
                else
                    chi_frag_out(ll_local) = prefactor * (pow_min_mmax(dustbins_props(ll_global)%mgrain_max,dustbins_props(ll_global)%mgrain_max_pow) - &
                                                pow_max_mmin(dustbins_props(ll_global)%mgrain_min,dustbins_props(ll_global)%mgrain_min_pow))
                end if
            end do
        end if

        remnant_assigned = .false.
        if (m_remnant > 0d0) then
            if (interact_pah) then
                do pp_local = 1, dust_info%npah
                    if ((pahbins_props(pp_local)%mpah_min.le.m_remnant).and.(m_remnant<pahbins_props(pp_local)%mpah_max)) then
                        chi_frag_pah_out(pp_local) = chi_frag_pah_out(pp_local) + m_remnant
                        remnant_assigned = .true.
                        exit
                    end if
                end do
            end if

            if (.not. remnant_assigned) then
                if ((global_ii1 <= id1) .and. (id1 <= global_ii2)) then
                    if ((dustbins_props(id1)%mgrain_min <= m_remnant) .and. (m_remnant <= dustbins_props(id1)%mgrain_max)) then
                        chi_frag_out(id1 - global_ii1 + ii1) = chi_frag_out(id1 - global_ii1 + ii1) + m_remnant
                        remnant_assigned = .true.
                    end if
                end if
            end if

            if (.not. remnant_assigned) then
                do ll_local = ii1, ii2
                    ll_global = ll_local + global_ii1 - ii1
                    if ((dustbins_props(ll_global)%mgrain_min.le.m_remnant).and.(m_remnant<dustbins_props(ll_global)%mgrain_max)) then
                        chi_frag_out(ll_local) = chi_frag_out(ll_local) + m_remnant
                        remnant_assigned = .true.
                        exit
                    end if
                end do
            end if

            if (.not. remnant_assigned) then
                nearest_idx = ii1
                min_logdist = abs(log(max(m_remnant,tiny(m_remnant)) / dustbins_props(global_ii1)%mgrain))
                do ll_local = ii1 + 1, ii2
                    ll_global = ll_local + global_ii1 - ii1
                    logdist = abs(log(max(m_remnant,tiny(m_remnant)) / dustbins_props(ll_global)%mgrain))
                    if (logdist < min_logdist) then
                        min_logdist = logdist
                        nearest_idx = ll_local
                    end if
                end do
                chi_frag_out(nearest_idx) = chi_frag_out(nearest_idx) + m_remnant
                remnant_assigned = .true.
            end if

            if (.not. remnant_assigned) then
                chi_frag_dest_out = chi_frag_dest_out + m_remnant
            end if
        end if

        m_tot = chi_frag_dest_out + sum(chi_frag_out(:)) + sum(chi_frag_pah_out(:))
        if (m_tot > tiny(m_tot)) then
            chi_frag_dest_out = chi_frag_dest_out / m_tot
            chi_frag_out(:) = chi_frag_out(:) / m_tot
            chi_frag_pah_out(:) = chi_frag_pah_out(:) / m_tot
        end if

    contains

        real(dp) function pow_min_mmax(a, a_pow)
            ! min(a, m_max)**slope_frag_func, from a_pow = a**slope_frag_func (bin property) and m_max_pow
            real(dp), intent(in) :: a, a_pow
            if (a < m_max) then
                pow_min_mmax = a_pow
            else
                pow_min_mmax = m_max_pow
            end if
        end function pow_min_mmax

        real(dp) function pow_max_mmin(a, a_pow)
            ! max(a, m_min)**slope_frag_func, from a_pow = a**slope_frag_func and m_min_pow
            real(dp), intent(in) :: a, a_pow
            if (a > m_min) then
                pow_max_mmin = a_pow
            else
                pow_max_mmin = m_min_pow
            end if
        end function pow_max_mmin

    end subroutine compute_shattered_fragments_direct

    subroutine LeBourlot2012_accretion_rate(dust_info,y_gas,y_dust,dydt_gas,dydt_dust,kmax)
        ! Compute the accretion rate of dust grains in the unrestricted case, following Le Bourlot et al. (2012).
        ! dust_info --> DustChemistryInfo type with all the necessary information to compute the accretion rate.
        ! y_gas     --> 2D array with the gas phase abundances [g cm-3]
        ! y_dust    --> 1D array with the dust phase abundances [g cm-3]
        ! dydt_gas  <--> 2D array with the time derivative of the gas phase abundances [g cm-3 s-1]
        ! dydt_dust <--> 1D array with the time derivative of the dust phase abundances [g cm-3 s-1]
        ! kmax      --> Maximum allowed rate for the process (optional output)
        use dust_surface_chemistry, only: ice_sticking_coefficient
        implicit none
        ! ---- Input/Output variables ----
        class(DustChemistryInfo), intent(in) :: dust_info
        real(dp), intent(in) :: y_gas(:,:), y_dust(:)
        real(dp), intent(inout) :: dydt_gas(:,:), dydt_dust(:,:)
        real(dp), intent(inout), optional :: kmax

        ! ---- Local variables ----
        integer :: jj, ii, ii1, ii2, kk, e_index
        integer :: n_el
        real(dp) :: pseudo_rate, rate, prefactor, Tk_loc, limit_rate
        real(dp) :: total_rate_type, sticking_ice,nO, sticking_cold

        Tk_loc = dust_info%local_Tk
        prefactor = sqrt(Tk_loc) / (1d0 + 1d-4*Tk_loc**1.5d0)
#ifdef RTZ
        nO = y_gas(8,1) / elements(8)%atomic_mass_g
#else
        nO = y_gas(8,1) / el_atomic_masses_g(8)
#endif
        ! the ice sticking coefficient depends on the bin only through T_dust >= 100 K (then 1): the cold value once
        sticking_cold = ice_sticking_coefficient(dust_info%local_G0,nO,dust_info%local_Tk,0d0)

        speciesloop: do jj = 1, ndchemtype
            ! 1. Loop over the dust chemical species.
            ii1 = istart_chemtype(jj) 
            ii2 = ii1 + dustbins_per_chemtype(jj) - 1

            associate(bin => dustbins_props(ii1))
                n_el = bin%nelements

                if (n_el == 1) then
                    ! 2. A single-element chemistry type has a limiter.
                    e_index = bin%el_index(1)
                    limit_rate = y_gas(e_index,1) / rc_acc_den(1, ii1)
                else
                    ! 3. Find the limiting element in a single pass, without a temporary array.
                    e_index = bin%el_index(1)
                    limit_rate = y_gas(e_index,1) / rc_acc_den(1, ii1)
                    do kk = 2, n_el
                        e_index = bin%el_index(kk)
                        pseudo_rate = y_gas(e_index,1) / rc_acc_den(kk, ii1)
                        if (pseudo_rate < limit_rate) then
                            limit_rate = pseudo_rate
                        end if
                    end do
                end if

                ! 4. Apply the same limiting rate to every dust bin in the chemical type.
                total_rate_type = 0d0
                do ii = ii1, ii2
                    if (dust_info%T_dust(ii) >= 100d0) then
                        sticking_ice = 1d0
                    else
                        sticking_ice = sticking_cold
                    end if
                    rate = limit_rate * dustbins_props(ii)%k0_acc * prefactor * sticking_ice ! [s-1]
                    rate = min(rate, max_accretion_rate)
                    ! 5. Get the maximum rate computed here, if requested.
                    if (present(kmax)) then
                        kmax = max(kmax, abs(rate))
                    end if
                    rate = rate * y_dust(ii+dust_info%npah) ! [g cm-3 s-1]

                    if (rate > 0.0) then
                        dydt_dust(ii+dust_info%npah, 1) = dydt_dust(ii+dust_info%npah, 1) + rate  ! [g cm-3 s-1]
                    else
                        dydt_dust(ii+dust_info%npah, 2) = dydt_dust(ii+dust_info%npah, 2) - rate  ! [g cm-3 s-1]
                    end if

                    total_rate_type = total_rate_type + rate
                end do
            ! 6. Update gas phase once per chemical type
            do kk = 1, n_el
                e_index = bin%el_index(kk)
                dydt_gas(e_index,1) = dydt_gas(e_index,1) - total_rate_type * bin%el_mfractions(kk) ! [g cm-3 s-1]
            end do
            end associate
        end do speciesloop
    end subroutine LeBourlot2012_accretion_rate

    subroutine coulomb_accretion_rate(dust_info,y_gas,y_dust,dydt_gas,dydt_dust,kmax)
        ! Compute the accretion rate of dust grains in the unrestricted case, incorporating the effect of 
        ! grain charge interaction with ions. We use the sticking coefficient from Le Bourlot et al. (2012)
        ! dust_info --> DustChemistryInfo type with all the necessary information to compute the accretion rate.
        ! y_gas     --> 2D array with the gas phase abundances [g cm-3]
        ! y_dust    --> 1D array with the dust phase abundances [g cm-3]
        ! dydt_gas  <--> 2D array with the time derivative of the gas phase abundances [g cm-3 s-1]
        ! dydt_dust <--> 1D array with the time derivative of the dust phase abundances [g cm-3 s-1]
        ! kmax      --> Maximum allowed rate for the process (optional output)
        use dust_surface_chemistry, only: ice_sticking_coefficient
        implicit none
        ! ---- Input/Output variables ----
        class(DustChemistryInfo), intent(in) :: dust_info
        real(dp), intent(in) :: y_gas(:,:), y_dust(:)
        real(dp), intent(inout) :: dydt_gas(:,:), dydt_dust(:,:)
        real(dp), intent(inout), optional :: kmax

        ! ---- Local variables ----
        integer :: jj, ii, ii1, ii2, kk, e_index, iion, izion, nions_loc
        integer :: n_el
        real(dp) :: pseudo_rate, rate, prefactor, Tk_loc, bin_prefactor
        real(dp) :: sticking_ice, nO, min_growth_rate, element_growth_rate
        real(dp),dimension(:),allocatable :: element_pot_rate
        real(dp),dimension(:,:),allocatable :: ion_pot_contribution
        real(dp) :: min_abundance_density,depletion,ion_flux
        real(dp) :: element_pot_rate_1

        Tk_loc = dust_info%local_Tk
        min_abundance_density = 1.d-10 * dust_info%local_rho
        prefactor = sqrt(Tk_loc) / (1d0 + 1d-4*Tk_loc**1.5d0)
#ifdef RTZ
        nO = y_gas(8,1) / elements(8)%atomic_mass_g
#else
        nO = y_gas(8,1) / el_atomic_masses_g(8)
#endif

        speciesloop: do jj = 1, ndchemtype
            ! 1. Loop over the dust chemical species.
            ii1 = istart_chemtype(jj) 
            ii2 = ii1 + dustbins_per_chemtype(jj) - 1

            ! 2. Loop over all bins in a given chemical species
            do ii = ii1, ii2
                associate(bin => dustbins_props(ii))
                    n_el = bin%nelements
                    sticking_ice = ice_sticking_coefficient(dust_info%local_G0,nO,dust_info%local_Tk,dust_info%T_dust(ii))
                    bin_prefactor = bin%k0_acc * prefactor * sticking_ice
                    if (n_el == 1) then
                        e_index = bin%el_index(1)
                        element_pot_rate_1 = 0d0
                        nions_loc = n_elements
#ifdef RTZ
                        nions_loc = max(1, elements(e_index)%n_ions)
#endif
                        do iion = 1, nions_loc
                            izion = iion - 1
                            if (y_gas(e_index, iion+1) <= min_abundance_density) cycle
                            
                            ! Raw kinetic arrival rate for this specific ion stage
                            ion_flux = y_gas(e_index, iion+1) * dust_info%Coulomb_factor(ii,izion)
                            element_pot_rate_1 = element_pot_rate_1 + ion_flux
                        end do
                        
                        ! Normalize by stoichiometry and mass fraction to find the element's growth limit
                        min_growth_rate = element_pot_rate_1 * bin_prefactor / (bin%el_mfractions(1) * sqrt(bin%el_atomic_masses_g(1)))
                        
                        ! Final mass growth rate for this dust bin [g cm-3 s-1]. max_accretion_rate
                        ! caps the specific rate [s-1], as in LeBourlot2012_accretion_rate, so it
                        ! applies before multiplying by the dust density.
                        min_growth_rate = min(min_growth_rate, max_accretion_rate)
                        rate = min_growth_rate * y_dust(ii+dust_info%npah)

                        if (rate > 0.0) then
                            dydt_dust(ii+dust_info%npah, 1) = dydt_dust(ii+dust_info%npah, 1) + rate
                        else
                            dydt_dust(ii+dust_info%npah, 2) = dydt_dust(ii+dust_info%npah, 2) - rate
                        end if

                        if (present(kmax)) then
                            kmax = max(kmax, abs(min_growth_rate))
                        end if

                        if (element_pot_rate_1 > 0d0) then
                            do iion = 1, nions_loc
                                izion = iion - 1
                                if (y_gas(e_index, iion+1) <= min_abundance_density) cycle
                                ! the ion's share of element_pot_rate_1, which has no bin_prefactor
                                ion_flux = y_gas(e_index, iion+1) * dust_info%Coulomb_factor(ii,izion)
                                depletion = rate * bin%el_mfractions(1) * (ion_flux / element_pot_rate_1)
                                dydt_gas(e_index, iion+1) = dydt_gas(e_index, iion+1) - depletion
                                dydt_gas(e_index, 1)      = dydt_gas(e_index, 1)      - depletion
                            end do
                        end if
                    else
                        allocate(element_pot_rate(1:n_el))
                        allocate(ion_pot_contribution(1:n_el,1:n_elements))
                        min_growth_rate = huge(1d0)
                        bin_prefactor = bin%k0_acc * prefactor * sticking_ice

                        ! --- STEP 1: Compute total potential arrival rate for each required element ---
                        do kk = 1, n_el
                            e_index = bin%el_index(kk)
                            element_pot_rate(kk) = 0d0
                            ion_pot_contribution(kk,:) = 0d0
                            nions_loc = n_elements
#ifdef RTZ
                            nions_loc = max(1, elements(e_index)%n_ions)
#endif
                            do iion = 1, nions_loc
                                izion = iion - 1
                                if (y_gas(e_index, iion+1) <= min_abundance_density) cycle
                                
                                ! Raw kinetic arrival rate for this specific ion stage
                                ion_flux = y_gas(e_index, iion+1) * dust_info%Coulomb_factor(ii,izion)
                                
                                ! Store this ion's individual potential contribution for Step 3
                                ion_pot_contribution(kk, iion) = ion_flux
                                element_pot_rate(kk) = element_pot_rate(kk) + ion_flux
                            end do
                            
                            ! Normalize by stoichiometry and mass fraction to find the element's growth limit
                            element_growth_rate = element_pot_rate(kk) * bin_prefactor / (bin%el_mfractions(kk) * sqrt(bin%el_atomic_masses_g(kk)))
                            
                            ! Find the absolute limiting element for this mineral composition
                            if (element_growth_rate < min_growth_rate) then
                                min_growth_rate = element_growth_rate
                            end if
                        end do
                        
                        ! --- STEP 2: Scale actual growth and deplete the gas phase ---
                        ! Final mass growth rate for this dust bin [g cm-3 s-1]. max_accretion_rate
                        ! caps the specific rate [s-1], as in LeBourlot2012_accretion_rate, so it
                        ! applies before multiplying by the dust density.
                        min_growth_rate = min(min_growth_rate, max_accretion_rate)
                        rate = min_growth_rate * y_dust(ii+dust_info%npah)

                        if (rate > 0.0) then
                            dydt_dust(ii+dust_info%npah, 1) = dydt_dust(ii+dust_info%npah, 1) + rate
                        else
                            dydt_dust(ii+dust_info%npah, 2) = dydt_dust(ii+dust_info%npah, 2) - rate
                        end if

                        if (present(kmax)) then
                            kmax = max(kmax, abs(min_growth_rate))
                        end if

                        do kk = 1, n_el
                            e_index = bin%el_index(kk)
                            
                            if (element_pot_rate(kk) > 0d0) then
                                nions_loc = n_elements
#ifdef RTZ
                                nions_loc = max(1, elements(e_index)%n_ions)
#endif
                                do iion = 1, nions_loc
                                    ! Actual depletion of this specific ion stage
                                    depletion = rate * bin%el_mfractions(kk) * (ion_pot_contribution(kk, iion) / element_pot_rate(kk))
                                    dydt_gas(e_index, iion+1) = dydt_gas(e_index, iion+1) - depletion
                                    dydt_gas(e_index, 1)      = dydt_gas(e_index, 1)      - depletion
                                end do
                            end if
                        end do
                        deallocate(element_pot_rate)
                        deallocate(ion_pot_contribution)
                    end if
                end associate
            end do
        end do speciesloop
    end subroutine coulomb_accretion_rate

    subroutine Aoyama2017_coagulation_rate(dust_info,y_gas,y_dust,dydt_gas,dydt_dust,kmax)
        ! Compute the coagulation rate of dust grains following Aoyama et al. (2017).
        ! dust_info --> DustChemistryInfo type with the current cell's physical properties.
        ! y_gas     --> 2D array with the gas phase abundances [g cm-3]
        ! y_dust    --> 1D array with the dust phase abundances [g cm-3]
        ! dydt_gas  <--> 2D array with the time derivative of the gas phase abundances [g cm-3 s-1]
        ! dydt_dust <--> 1D array with the time derivative of the dust phase abundances [g cm-3 s-1]
        ! kmax      --> Maximum allowed rate for the process [s-1] (optional output)

        implicit none

        ! ---- Input/Output variables ----
        class(DustChemistryInfo), intent(in) :: dust_info
        real(dp), intent(in) :: y_gas(:,:), y_dust(:)
        real(dp), intent(inout) :: dydt_gas(:,:), dydt_dust(:,:)
        real(dp), intent(inout), optional :: kmax

        ! ---- Local variables ----
        integer :: jj, ii, ii1, ii2, index
        real(dp) :: rate1, rate2, inv_nH

        inv_nH = 1.0_dp / max(dust_info%local_nH, tiny(1.0_dp))

        speciesloop: do jj = 1, ndchemtype
            ! 1. Loop over the dust chemical species.
            ii1 = istart_chemtype(jj) 
            ii2 = ii1 + dustbins_per_chemtype(jj) - 1

            do ii = ii1, ii2-1
                index = ii+dust_info%npah
                if ((dust_info%local_Tk .gt.1d4) .or. &
                    (dust_info%local_nH .lt. dustbins_props(ii)%nH_coa) .or. &
                    (dust_info%local_Jeans .gt. 4d0*dust_info%local_dx)) then
                    cycle
                end if
                rate1 = dustbins_props(ii)%k0_coa(1) * y_dust(index) * inv_nH ! [s-1]
                if (present(kmax)) then
                    kmax = max(kmax, rate1)
                end if
                rate2 = rate1 * y_dust(index) ! [g cm-3 s-1]
                dydt_dust(index, 2) = dydt_dust(index, 2) + rate2 ! [g cm-3 s-1]
                dydt_dust(index+1, 1) = dydt_dust(index+1, 1) + rate2 ! [g cm-3 s-1]
            end do
        end do speciesloop
    end subroutine Aoyama2017_coagulation_rate

    subroutine turbulent_coagulation_rate(dust_info,y_gas,y_dust,dydt_gas,dydt_dust,kmax)
        ! Compute the turbulent coagulation rate of dust grains.
        ! dust_info --> DustChemistryInfo type with the current cell's physical properties.
        ! y_gas     --> 2D array with the gas phase abundances [g cm-3]
        ! y_dust    --> 1D array with the dust phase abundances [g cm-3]
        ! dydt_gas  <--> 2D array with the time derivative of the gas phase abundances [g cm-3 s-1]
        ! dydt_dust <--> 1D array with the time derivative of the dust phase abundances [g cm-3 s-1]
        ! kmax      --> Maximum allowed rate for the process [s-1] (optional output)

        implicit none

        ! ---- Input/Output variables ----
        class(DustChemistryInfo), intent(in) :: dust_info
        real(dp), intent(in) :: y_gas(:,:), y_dust(:)
        real(dp), intent(inout) :: dydt_gas(:,:), dydt_dust(:,:)
        real(dp), intent(inout), optional :: kmax

        ! ---- Local variables ----
        integer :: jj, ii, ii1, ii2, index
        real(dp) :: rate1, rate2
        real(dp) :: v_stick

        speciesloop: do jj = 1, ndchemtype
            ! 1. Loop over the dust chemical species.
            ii1 = istart_chemtype(jj) 
            ii2 = ii1 + dustbins_per_chemtype(jj) - 1

            do ii = ii1, ii2-1
                index = ii+dust_info%npah
                
                v_stick = cached_v_stick_dust_dust(ii, ii)
                if (v_stick <= 0d0) cycle

                ! 4. Collision rate calculation: v_stick is the mean relative speed of the collisions
                ! below the coagulation threshold, over the Gaussian relative velocity, shifted by the TVA
                ! drift difference when there is one (Guillet et al. 2020, Eqs. 18-19; Marchand et al. 2021)
                rate1 = dustbins_props(ii)%k0_coa(1) * v_stick * y_dust(index)
                if (present(kmax)) then
                    kmax = max(kmax, rate1)
                end if
                rate2 = 0.5d0 * rate1 * y_dust(index) ! [g cm-3 s-1]; factor 1/2 for identical-grain self-collisions
                dydt_dust(index, 2) = dydt_dust(index, 2) + rate2 ! [g cm-3 s-1]
                dydt_dust(index+1, 1) = dydt_dust(index+1, 1) + rate2 ! [g cm-3 s-1]
            end do
        end do speciesloop

    end subroutine turbulent_coagulation_rate

    subroutine turbulent_all_coagulation_rate(dust_info,y_gas,y_dust,dydt_gas,dydt_dust,kmax)
        ! Compute the turbulent coagulation rate for all grain size bin pairs.
        ! dust_info --> DustChemistryInfo type with the current cell's physical properties.
        ! y_gas     --> 2D array with the gas phase abundances [g cm-3]
        ! y_dust    --> 1D array with the dust phase abundances [g cm-3]
        ! dydt_gas  <--> 2D array with the time derivative of the gas phase abundances [g cm-3 s-1]
        ! dydt_dust <--> 1D array with the time derivative of the dust phase abundances [g cm-3 s-1]
        ! kmax      --> Maximum allowed rate for the process [s-1] (optional output)

        implicit none

        ! ---- Input/Output variables ----
        class(DustChemistryInfo), intent(in) :: dust_info
        real(dp), intent(in) :: y_gas(:,:), y_dust(:)
        real(dp), intent(inout) :: dydt_gas(:,:), dydt_dust(:,:)
        real(dp), intent(inout), optional :: kmax

        ! ---- Local variables ----
        integer :: jj, ii, ii1, ii2, index, kk, kk1, kk2, kk_loc, idest
        real(dp) :: rate1, rate2
        real(dp) :: v_stick
        real(dp) :: mi, mk, msum, loss_ii, loss_kk

        speciesloop: do jj = 1, ndchemtype
            ! 1. Loop over the dust chemical species.
            ii1 = istart_chemtype(jj) 
            ii2 = ii1 + dustbins_per_chemtype(jj) - 1

            do ii = ii1, ii2-1
                index = ii+dust_info%npah
                kk1 = ii
                kk2 = ii2
                do kk = kk1, kk2
                    kk_loc = kk - ii1 + 1
                    
                    v_stick = cached_v_stick_dust_dust(ii,kk)
                    if (v_stick <= 0d0) cycle

                    ! 4. Collision rate calculation: v_stick is the mean relative speed of the collisions
                    ! below the coagulation threshold, over the Gaussian relative velocity, shifted by the TVA
                    ! drift difference when there is one (Guillet et al. 2020, Eqs. 18-19; Marchand et al. 2021)
                    rate1 = dustbins_props(ii)%k0_coa(kk_loc) * v_stick * y_dust(index)

                    if (present(kmax)) then
                        kmax = max(kmax, rate1)
                    end if
                    rate2 = rate1 * y_dust(kk+dust_info%npah) ! [g cm-3 s-1]
                    if (ii == kk) then
                        ! Identical-grain collisions must be halved to avoid double counting.
                        rate2 = 0.5d0 * rate2
                    end if

                    idest = dustbins_props(ii)%idend_coag(kk_loc)
                    loss_ii = rate2 * rc_coag_fi(ii, kk)
                    loss_kk = rate2 * rc_coag_fk(ii, kk)

                    ! Three-term update for each pair: two sinks (ii, kk) and one gain (idest).
                    dydt_dust(index, 2) = dydt_dust(index, 2) + loss_ii
                    dydt_dust(kk+dust_info%npah, 2) = dydt_dust(kk+dust_info%npah, 2) + loss_kk
                    dydt_dust(idest+dust_info%npah, 1) = dydt_dust(idest+dust_info%npah, 1) + (loss_ii + loss_kk)
                end do
            end do
        end do speciesloop

    end subroutine turbulent_all_coagulation_rate

    subroutine sputtering_rate(dust_info,y_gas,y_dust,dydt_gas,dydt_dust,kmax)
        ! Compute the sputtering erosion rate of neutral dust grains.
        ! dust_info --> DustChemistryInfo type with the current cell's physical properties.
        ! y_gas     --> 2D array with the gas phase abundances [g cm-3]
        ! y_dust    --> 1D array with the dust phase abundances [g cm-3]
        ! dydt_gas  <--> 2D array with the time derivative of the gas phase abundances [g cm-3 s-1]
        ! dydt_dust <--> 1D array with the time derivative of the dust phase abundances [g cm-3 s-1]
        ! kmax      --> Maximum allowed rate for the process [s-1] (optional output)

        implicit none

        ! ---- Input/Output variables ----
        class(DustChemistryInfo), intent(in) :: dust_info
        real(dp), intent(in) :: y_gas(:,:), y_dust(:)
        real(dp), intent(inout) :: dydt_gas(:,:), dydt_dust(:,:)
        real(dp), intent(inout), optional :: kmax

        ! ---- Local variables ----
        integer :: ii, index, iel
        real(dp) :: rate1, rate_total, mass_loss, lT
        real(dp), dimension(1:n_elements) :: lr    ! log10 of the sputtering tables at this T

        if (dust_info%local_Tk < dust_sput_T_min) return   ! physics option (default 0: never)
        lT = rc_lT    ! log10(local_Tk), compute_rate_caches

        ! 1. Loop over the dust bins
        binloop: do ii = 1, dust_info%ndust
            rate_total = 0d0
            index = ii + dust_info%npah

            ! 2. Loop over elements in the gas phase: the bin's tables at this T, all on one axis (sput_tabs)
            if (dustbins_props(ii)%sput_tabs%n > 0) then
                if (lT <= dustbins_props(ii)%sput_tabs%x(1)) then
                    ! below the T axis: the first-node rates, exp(lr * ln10) computed at init (sput_lo)
                    do iel = 1, n_elements
                        if (y_gas(iel,1) < 1d-40) cycle
                        if (.not. dustbins_props(ii)%sputtering_tab(iel)%initialised) cycle
                        rate_total = rate_total + dustbins_props(ii)%sput_lo(iel) * y_gas(iel,1) * dust_info%inv_atomic_mass(iel) ! [micron / yr]
                    end do
                else
                    call dustbins_props(ii)%sput_tabs%eval(lT, lr)
                    do iel = 1, n_elements
                        if (y_gas(iel,1) < 1d-40) cycle
                        if (.not. dustbins_props(ii)%sputtering_tab(iel)%initialised) cycle
                        rate_total = rate_total + exp(lr(iel) * ln10) * y_gas(iel,1) * dust_info%inv_atomic_mass(iel) ! [micron / yr]
                    end do
                end if
            end if

            ! 3. Convert to the real erosion rate in [s-1]
            rate1 = 3d0 * rate_total / dustbins_props(ii)%asize / yr2sec ! [s-1]
            if (present(kmax)) then
                kmax = max(kmax, abs(rate1))
            end if

            ! 4. Now compute the mass rates [g cm-3 s-1]
            mass_loss = rate1 * y_dust(index)
            dydt_dust(index, 2) = dydt_dust(index, 2) + mass_loss ! [g cm-3 s-1]
            do iel = 1, dustbins_props(ii)%nelements
                dydt_gas(dustbins_props(ii)%el_index(iel),1) = dydt_gas(dustbins_props(ii)%el_index(iel),1) + &
                    mass_loss * dustbins_props(ii)%el_mfractions(iel) ! [g cm-3 s-1]
            end do
        end do binloop
    end subroutine sputtering_rate

    subroutine sublimation_rate(dust_info,y_gas,y_dust,dydt_gas,dydt_dust,kmax)
        ! Compute the thermal sublimation erosion of dust grains using the
        ! pre-computed sublimation rate tables (epsilon = |da/dt|/a in [s-1]),
        ! interpolated at the local dust temperature stored in dust_info%T_dust.
        ! The eroded dust mass is returned to the gas phase following the dust
        ! bin elemental mass fractions, analogous to thermal sputtering.
        ! dust_info --> DustChemistryInfo type with the current cell's physical properties.
        ! y_gas     --> 2D array with the gas phase abundances [g cm-3]
        ! y_dust    --> 1D array with the dust phase abundances [g cm-3]
        ! dydt_gas  <--> 2D array with the time derivative of the gas phase abundances [g cm-3 s-1]
        ! dydt_dust <--> 1D array with the time derivative of the dust phase abundances [g cm-3 s-1]
        ! kmax      --> Maximum allowed rate for the process [s-1] (optional output)

        implicit none

        ! ---- Input/Output variables ----
        class(DustChemistryInfo), intent(in) :: dust_info
        real(dp), intent(in) :: y_gas(:,:), y_dust(:)
        real(dp), intent(inout) :: dydt_gas(:,:), dydt_dust(:,:)
        real(dp), intent(inout), optional :: kmax

        ! ---- Local variables ----
        integer :: ii, index, iel, nT_loc
        real(dp) :: rate1, lTd, irate, Td_loc, mass_loss

        ! 1. Loop over the dust bins
        binloop: do ii = 1, dust_info%ndust
            index = ii + dust_info%npah
            if (.not. dustbins_props(ii)%sublimation_tab%initialised) cycle

            ! 2. Interpolate the fractional erosion rate (in log10) at the local dust temperature.
            !    The table axis is stored as log10(T_d), so we interpolate against log10(T_d).
            !    Tables only cover temperatures hot enough for sublimation to matter
            !    (timescale < 10 x age of the universe), so below the first tabulated
            !    temperature the rate is taken to be zero (skip the bin).
            Td_loc = dust_info%T_dust(ii)
            if (Td_loc <= dustbins_props(ii)%T_sublimation_min) cycle
            lTd = log10(Td_loc)
            nT_loc = dustbins_props(ii)%sublimation_tab%npts(1)
            call dustbins_props(ii)%sublimation_tab%interpolate(lTd, irate)

            ! 3. Convert the size erosion rate (|da/dt|/a) into the mass loss rate.
            !    Since m ~ a^3, the fractional mass loss rate is 3 * (|da/dt|/a) [s-1].
            rate1 = 3d0 * exp(irate * ln10) ! [s-1]
            if (present(kmax)) then
                kmax = max(kmax, abs(rate1))
            end if

            ! 4. Now compute the mass rates [g cm-3 s-1]
            mass_loss = rate1 * y_dust(index)
            dydt_dust(index,2) = dydt_dust(index,2) + mass_loss ! [g cm-3 s-1]
            do iel = 1, dustbins_props(ii)%nelements
                dydt_gas(dustbins_props(ii)%el_index(iel),1) = dydt_gas(dustbins_props(ii)%el_index(iel),1) + &
                    mass_loss * dustbins_props(ii)%el_mfractions(iel) ! [g cm-3 s-1]
            end do
        end do binloop
    end subroutine sublimation_rate

    subroutine charged_sputtering_rate(dust_info,y_gas,y_dust,dydt_gas,dydt_dust,kmax)
        ! Compute the sputtering erosion rate of charged dust grains, accounting for Coulomb effects.
        ! dust_info --> DustChemistryInfo type with the current cell's physical properties.
        ! y_gas     --> 2D array with the gas phase abundances [g cm-3]
        ! y_dust    --> 1D array with the dust phase abundances [g cm-3]
        ! dydt_gas  <--> 2D array with the time derivative of the gas phase abundances [g cm-3 s-1]
        ! dydt_dust <--> 1D array with the time derivative of the dust phase abundances [g cm-3 s-1]
        ! kmax      --> Maximum allowed rate for the process [s-1] (optional output)

        implicit none

        ! ---- Input/Output variables ----
        class(DustChemistryInfo), intent(in) :: dust_info
        real(dp), intent(in) :: y_gas(:,:), y_dust(:)
        real(dp), intent(inout) :: dydt_gas(:,:), dydt_dust(:,:)
        real(dp), intent(inout), optional :: kmax

        ! ---- Local variables ----
        integer :: ii, index, iel, nT_loc, nphi_loc, iion, izion, idx_T, nions_loc
        real(dp) :: rate1, rate2, lT, rate_total, irate, rate_element, phi_charge, mass_loss
        real(dp) :: min_abundance_density

        lT = rc_lT    ! log10(local_Tk), compute_rate_caches
        idx_T = -1
        min_abundance_density = 1d-10 * dust_info%local_rho

        ! 1. Loop over the dust bins
        binloop: do ii = 1, dust_info%ndust
            rate_total = 0d0
            index = ii + dust_info%npah

            ! 2. Loop over elements in the gas phase
            do iel = 1, n_elements
                rate_element = 0d0
                if (y_gas(iel,1) < min_abundance_density) cycle
                if (.not. dustbins_props(ii)%sputtering_tab(iel)%initialised) cycle

                nions_loc = n_elements
#ifdef RTZ
                nions_loc = max(1, elements(iel)%n_ions)
#endif

                nT_loc = dustbins_props(ii)%sputtering_tab(iel)%npts(1)
                nphi_loc = dustbins_props(ii)%sputtering_tab(iel)%npts(2)
                ! 3. Loop over the ions of the element
                do iion = 1, nions_loc
                    if (y_gas(iel,iion+1) < min_abundance_density) cycle
                    izion = iion - 1
                    phi_charge = dust_info%Z_dust(ii) * dustbins_props(ii)%phi_prefact(izion)
                    call dustbins_props(ii)%sputtering_tab(iel)%interpolate(lT, phi_charge, irate, idx_x=idx_T)
                    if (irate < -30d0) cycle
                    rate_element = rate_element + exp(irate * ln10) * y_gas(iel,iion+1) ! [micron / yr]
                end do
                rate_total = rate_total + rate_element * dust_info%inv_atomic_mass(iel) ! [micron / yr]
            end do
            ! 3. Convert to the real erosion rate in [s-1]
            rate1 = 3d0 * rate_total / dustbins_props(ii)%asize / yr2sec ! [s-1]
            if (present(kmax)) then
                kmax = max(kmax, abs(rate1))
            end if

            ! 4. Now compute the mass rates [g cm-3 s-1]
            mass_loss = rate1 * y_dust(index) ! [g cm-3 s-1]
            dydt_dust(index, 2) = dydt_dust(index, 2) + mass_loss ! [g cm-3 s-1]
            do iel = 1, dustbins_props(ii)%nelements
                dydt_gas(dustbins_props(ii)%el_index(iel),1) = dydt_gas(dustbins_props(ii)%el_index(iel),1) + &
                    mass_loss * dustbins_props(ii)%el_mfractions(iel) ! [g cm-3 s-1]
            end do
        end do binloop
    end subroutine charged_sputtering_rate

    subroutine turbulent_shattering_rate(dust_info,y_gas,y_dust,dydt_gas,dydt_dust,kmax)
        ! Compute the turbulent shattering rate of dust grains.
        ! dust_info --> DustChemistryInfo type with the current cell's physical properties.
        ! y_gas     --> 2D array with the gas phase abundances [g cm-3]
        ! y_dust    --> 1D array with the dust phase abundances [g cm-3]
        ! dydt_gas  <--> 2D array with the time derivative of the gas phase abundances [g cm-3 s-1]
        ! dydt_dust <--> 1D array with the time derivative of the dust phase abundances [g cm-3 s-1]
        ! kmax      --> Maximum allowed rate for the process [s-1] (optional output)

        implicit none

        ! ---- Input/Output variables ----
        class(DustChemistryInfo), intent(in) :: dust_info
        real(dp), intent(in) :: y_gas(:,:), y_dust(:)
        real(dp), intent(inout) :: dydt_gas(:,:), dydt_dust(:,:)
        real(dp), intent(inout), optional :: kmax

        ! ---- Local variables ----
        integer :: jj, ii, ii1, ii2, index, pp, ll, iel
        real(dp) :: rate1, rate_dest
        real(dp) :: coll_factor
        real(dp) :: chi_frag_dest
        ! fixed-size (bins known at compile time): no allocation per call
        real(dp), dimension(1:max(ndust,1)) :: chi_frag
        real(dp), dimension(1:max(npah,1)) :: chi_frag_pah
        logical :: interact_pah_flag

        speciesloop: do ii = 1, ndchemtype
            ! 1. Loop over the dust chemical species.
            ii1 = istart_chemtype(ii)
            ii2 = ii1 + dustbins_per_chemtype(ii) - 1


            ! Cache PAH interaction flag outside grain loop for efficiency
            interact_pah_flag = dustbins_props(ii1)%interact_pah .and. dust_info%npah > 0

            do jj = ii2, ii1, -1
                index = jj + dust_info%npah

                chi_frag_dest = cached_chi_frag_dest(jj, jj)
                chi_frag(ii1:ii2) = cached_chi_frag_dust(jj, jj, ii1:ii2)
                if (interact_pah_flag) then
                    chi_frag_pah(1:dust_info%npah) = cached_chi_frag_pah(jj, jj, 1:dust_info%npah)
                end if

                ! 3. Compute the collision rate factor, with the mean relative speed over the Gaussian
                ! relative velocity (sqrt(8/(3 pi)) times its rms without a TVA drift; Guillet et al.
                ! 2020, Marchand et al. 2021)
                coll_factor = 4d0 * pi * (dustbins_props(jj)%asize_cm)**2d0 * cached_v_mean_dust_dust(jj, jj)

                ! 4. Compute the mass loss rate from shattering collisions [g cm-3 s-1]
                rate1 = coll_factor * y_dust(index) / dustbins_props(jj)%mgrain
                                
                if (present(kmax)) then
                    kmax = max(kmax, abs(rate1))
                end if

                ! Factor of 1/2 for identical-grain self-collisions (avoids double-counting).
                ! kmax is kept un-halved above for conservative step-size control.
                rate1 = 0.5d0 * rate1

                ! 5. Update the dust derivatives for all fragments
                dydt_dust(index, 2) = dydt_dust(index, 2) + rate1 * y_dust(index) ! [g cm-3 s-1]

                ! 5a. Combined update for fragment dust bins and PAH bins
                ! Loop over all destination bins in a single pass for better cache efficiency
                do ll = ii1, ii2
                    dydt_dust(ll + dust_info%npah, 1) = dydt_dust(ll + dust_info%npah, 1) + rate1 * chi_frag(ll) * y_dust(index)
                end do

                if (interact_pah_flag) then
                    do pp = 1, dust_info%npah
                        dydt_dust(pp, 1) = dydt_dust(pp, 1) + rate1 * chi_frag_pah(pp) * y_dust(index)
                    end do
                end if

                ! 5c. Return destroyed material to the gas phase
                ! Return destroyed material to the gas phase based on the elemental composition of the dust grain
                if (chi_frag_dest > 1d-10) then
                    rate_dest = rate1 * chi_frag_dest * y_dust(index)
                    do iel = 1, dustbins_props(jj)%nelements
                        dydt_gas(dustbins_props(jj)%el_index(iel),1) = dydt_gas(dustbins_props(jj)%el_index(iel),1) + &
                            rate_dest * dustbins_props(jj)%el_mfractions(iel) ! [g cm-3 s-1]
                    end do
                end if
            end do

        end do speciesloop

    end subroutine turbulent_shattering_rate

    subroutine turbulent_all_shattering_rate(dust_info,y_gas,y_dust,dydt_gas,dydt_dust,kmax)
        ! Compute the turbulent shattering rate for all grain size bin pairs.
        ! dust_info --> DustChemistryInfo type with the current cell's physical properties.
        ! y_gas     --> 2D array with the gas phase abundances [g cm-3]
        ! y_dust    --> 1D array with the dust phase abundances [g cm-3]
        ! dydt_gas  <--> 2D array with the time derivative of the gas phase abundances [g cm-3 s-1]
        ! dydt_dust <--> 1D array with the time derivative of the dust phase abundances [g cm-3 s-1]
        ! kmax      --> Maximum allowed rate for the process [s-1] (optional output)

        implicit none

        ! ---- Input/Output variables ----
        class(DustChemistryInfo), intent(in) :: dust_info
        real(dp), intent(in) :: y_gas(:,:), y_dust(:)
        real(dp), intent(inout) :: dydt_gas(:,:), dydt_dust(:,:)
        real(dp), intent(inout), optional :: kmax

        ! ---- Local variables ----
        integer :: ichem, ii, jj, ii1, ii2, index_i, index_j, pp, ll, iel
        real(dp) :: rate_dest, mass_rate
        real(dp) :: coll_factor
        real(dp) :: chi_frag_dest
        ! fixed-size (bins known at compile time): no allocation per call
        real(dp), dimension(1:max(ndust,1)) :: chi_frag
        real(dp), dimension(1:max(npah,1)) :: chi_frag_pah
        logical :: interact_pah_flag

        speciesloop: do ichem = 1, ndchemtype
            ! 1. Loop over the dust chemical species.
            ii1 = istart_chemtype(ichem)
            ii2 = ii1 + dustbins_per_chemtype(ichem) - 1

            
            ! Cache PAH interaction flag outside grain loop for efficiency
            interact_pah_flag = dustbins_props(ii1)%interact_pah .and. dust_info%npah > 0

            do ii = ii1, ii2
                index_i = ii + dust_info%npah
                if (y_dust(index_i) < 1d-40) cycle

                ! Use jj >= ii so each pair is processed once (no ii-jj / jj-ii double counting).
                do jj = ii, ii2
                    index_j = jj + dust_info%npah
                    if (y_dust(index_j) < 1d-40) cycle
                    ! dust_shat_phi_min (physics option): neither grain of the pair shatters
                    if (.not. (cached_shat_on(ii, jj) .or. cached_shat_on(jj, ii))) cycle

                    ! 2. Compute shattered fragments for target ii impacted by jj.
                    chi_frag_dest = cached_chi_frag_dest(ii, jj)
                    chi_frag(ii1:ii2) = cached_chi_frag_dust(ii, jj, ii1:ii2)
                    if (interact_pah_flag) then
                        chi_frag_pah(1:dust_info%npah) = cached_chi_frag_pah(ii, jj, 1:dust_info%npah)
                    end if

                    ! 3. Compute the collision rate factor for pair (ii,jj), with the mean relative speed
                    ! over the Gaussian relative velocity (Guillet et al. 2020, Marchand et al. 2021)
                    coll_factor = rc_xs_dd(ii, jj) * cached_v_mean_dust_dust(ii, jj)

                    ! 4. Collision event rate (events cm^-3 s^-1) × target mass:
                    !    mass_rate_ii = R * m_ii  = coll_factor * n_jj * rho_ii
                    !                             = coll_factor * (rho_jj/m_jj) * rho_ii
                    !    For ii==jj apply 0.5 to count each identical-grain collision once,
                    !    matching the convention in turbulent_all_coagulation_rate.
                    if (ii == jj) then
                        mass_rate = 0.5d0 * coll_factor * y_dust(index_j) / dustbins_props(jj)%mgrain * y_dust(index_i)
                    else
                        mass_rate = coll_factor * y_dust(index_j) / dustbins_props(jj)%mgrain * y_dust(index_i)
                    end if

                    if (present(kmax)) then
                        kmax = max(kmax, abs(mass_rate / max(y_dust(index_i), 1d-99)))
                    end if

                    ! 5a. Apply destruction and fragmentation for target ii.
                    if (cached_shat_on(ii, jj)) then
                    dydt_dust(index_i, 2) = dydt_dust(index_i, 2) + mass_rate ! [g cm-3 s-1]

                    do ll = ii1, ii2
                        dydt_dust(ll + dust_info%npah, 1) = dydt_dust(ll + dust_info%npah, 1) + mass_rate * chi_frag(ll)
                    end do

                    if (interact_pah_flag) then
                        do pp = 1, dust_info%npah
                            dydt_dust(pp, 1) = dydt_dust(pp, 1) + mass_rate * chi_frag_pah(pp)
                        end do
                    end if

                    if (chi_frag_dest > 1d-10) then
                        rate_dest = mass_rate * chi_frag_dest
                        do iel = 1, dustbins_props(ii)%nelements
                            dydt_gas(dustbins_props(ii)%el_index(iel),1) = dydt_gas(dustbins_props(ii)%el_index(iel),1) + &
                                rate_dest * dustbins_props(ii)%el_mfractions(iel) ! [g cm-3 s-1]
                        end do
                    end if

                    end if

                    ! 5b. Apply destruction and fragmentation for target jj (same collision event).
                    if (cached_shat_on(jj, ii)) then
                    !    mass_rate_jj = R * m_jj = coll_factor * (rho_ii/m_ii) * rho_jj
                    !    For ii/=jj: chi_frag is recomputed for target jj hit by ii.
                    !    For ii==jj: chi_frag is identical by symmetry; reuse directly.
                    if (ii /= jj) then
                        chi_frag_dest = cached_chi_frag_dest(jj, ii)
                        chi_frag(ii1:ii2) = cached_chi_frag_dust(jj, ii, ii1:ii2)
                        if (interact_pah_flag) then
                            chi_frag_pah(1:dust_info%npah) = cached_chi_frag_pah(jj, ii, 1:dust_info%npah)
                        end if
                        mass_rate = coll_factor * y_dust(index_i) / dustbins_props(ii)%mgrain * y_dust(index_j)
                    else
                        ! ii==jj: chi_frag unchanged; m_ii==m_jj so formula is symmetric.
                        mass_rate = 0.5d0 * coll_factor * y_dust(index_i) / dustbins_props(ii)%mgrain * y_dust(index_j)
                    end if

                    dydt_dust(index_j, 2) = dydt_dust(index_j, 2) + mass_rate ! [g cm-3 s-1]

                    do ll = ii1, ii2
                        dydt_dust(ll + dust_info%npah, 1) = dydt_dust(ll + dust_info%npah, 1) + mass_rate * chi_frag(ll)
                    end do

                    if (interact_pah_flag) then
                        do pp = 1, dust_info%npah
                            dydt_dust(pp, 1) = dydt_dust(pp, 1) + mass_rate * chi_frag_pah(pp)
                        end do
                    end if

                    if (chi_frag_dest > 1d-10) then
                        rate_dest = mass_rate * chi_frag_dest
                        do iel = 1, dustbins_props(jj)%nelements
                            dydt_gas(dustbins_props(jj)%el_index(iel),1) = dydt_gas(dustbins_props(jj)%el_index(iel),1) + &
                                rate_dest * dustbins_props(jj)%el_mfractions(iel) ! [g cm-3 s-1]
                        end do
                    end if
                    end if
                end do
            end do

        end do speciesloop

    end subroutine turbulent_all_shattering_rate

    subroutine compute_shattered_fragments(dust_info,id1,id2,local_sigma,local_L,v_rel_out,chi_frag_dest_out,chi_frag_out,chi_frag_pah_out,interact_pah)
        ! Compute the fragmented mass distribution resulting from the shattering collision
        ! between target grain id1 and impactor grain id2.
        ! dust_info          --> DustChemistryInfo type with target/impactor properties.
        ! id1                --> Target grain bin index.
        ! id2                --> Impactor grain bin index.
        ! local_sigma        --> Local velocity dispersion [cm s-1].
        ! local_L            --> Local spatial scale [cm].
        ! v_rel_out          <-- Computed relative velocity of the colliding grains [cm s-1].
        ! chi_frag_dest_out  <-- Fraction of shattered mass destroyed (sputtered) to gas phase.
        ! chi_frag_out       <-- Mass distribution of shattered fragments in dust bins.
        ! chi_frag_pah_out   <-- Mass distribution of shattered fragments in PAH bins.
        ! interact_pah       --> Logical flag indicating whether PAH-dust interaction is active.
        use dust_dynamics, only: grain_relative_velocity
        implicit none

        class(DustChemistryInfo), intent(in) :: dust_info
        integer, intent(in) :: id1, id2
        real(dp), intent(in) :: local_sigma, local_L
        logical, intent(in) :: interact_pah
        real(dp), intent(out) :: v_rel_out, chi_frag_dest_out
        real(dp), dimension(:), intent(out) :: chi_frag_out
        real(dp), dimension(:), intent(out) :: chi_frag_pah_out

        integer :: pp_local, ll_local, ii1, ii2, nearest_idx
        integer :: global_ii1, global_ii2, ll_global
        real(dp) :: E_imp, phi, m_ej, m_remnant, m_max, m_min
        real(dp) :: prefactor, m_tot, denom, logdist, min_logdist
        logical :: remnant_assigned
        real(dp) :: m_max_pow, m_min_pow  ! OPTIMIZATION: Precomputed powers

        ! Infer ii1 and ii2 from the bounds of the output arrays
        ii1 = lbound(chi_frag_out, 1)
        ii2 = ubound(chi_frag_out, 1)

        global_ii1 = istart_chemtype(dustbins_props(id1)%interact_group)
        global_ii2 = global_ii1 + dustbins_per_chemtype(dustbins_props(id1)%interact_group) - 1

        ! 1. Compute the relative velocity of two grains
        v_rel_out = grain_relative_velocity(dust_info%local_Tk,dust_info%local_rho,&
                                        dust_info%local_nH,dust_info%local_ne,local_sigma,dust_info%local_mu,local_L,&
                                        dustbins_props(id1)%asize_cm,dustbins_props(id2)%asize_cm,&
                                        dustbins_props(id1)%sgrain,dustbins_props(id2)%sgrain,&
                                        dustbins_props(id1)%mgrain,dustbins_props(id2)%mgrain)

        ! 2. Disrupted mass computation (Eqs. 20-22 of Hirashita & Aoyama 2019)
        E_imp = 5d-1 * (dustbins_props(id1)%mgrain*dustbins_props(id2)%mgrain) / &
                (dustbins_props(id1)%mgrain+dustbins_props(id2)%mgrain) * v_rel_out**2d0
        phi = E_imp / (dustbins_props(id1)%mgrain*dustbins_props(id1)%catastrophic_spec_energy)
        m_ej = phi / (1d0 + phi) * dustbins_props(id1)%mgrain

        ! 3. Compute the maximum and minimum masses of the fragment distribution
        m_remnant = dustbins_props(id1)%mgrain - m_ej
        m_max = 2d-2*m_ej
        m_min = 1d-6*m_max

        ! 4. Compute the distribution prefactor for ejecta fragments only
        if (m_ej > tiny(m_ej)) then
            ! OPTIMIZATION: Precompute powers of slope_frag_func to avoid repeated expensive pow() calls
            m_max_pow = m_max**slope_frag_func
            m_min_pow = m_min**slope_frag_func
            denom = m_max_pow - m_min_pow
            if (abs(denom) > tiny(denom)) then
                prefactor = m_ej / denom
            else
                prefactor = 0d0
            end if
        else
            m_max_pow = 0d0
            m_min_pow = 0d0
            prefactor = 0d0
        end if

        ! 5. Ejecta contribution below the minimum tracked size goes to gas
        chi_frag_dest_out = 0d0
        chi_frag_out(:) = 0d0
        chi_frag_pah_out(:) = 0d0
        if (prefactor > 0d0) then
#if NPAH > 0
            if (interact_pah) then
                if (m_min < pahbins_props(1)%mpah_min) then
                    chi_frag_dest_out = prefactor * (min(pahbins_props(1)%mpah_min,m_max)**slope_frag_func - m_min_pow)
                end if
            else
                if (m_min < dustbins_props(global_ii1)%mgrain_min) then
                    chi_frag_dest_out = prefactor * (min(dustbins_props(global_ii1)%mgrain_min,m_max)**slope_frag_func - m_min_pow)
                end if
            end if
#else
            if (m_min < dustbins_props(global_ii1)%mgrain_min) then
                chi_frag_dest_out = prefactor * (min(dustbins_props(global_ii1)%mgrain_min,m_max)**slope_frag_func - m_min_pow)
            end if
#endif
        end if

        ! 6. Ejecta contribution in PAH bins
#if NPAH > 0
        if (interact_pah .and. prefactor > 0d0) then
            do pp_local = 1, dust_info%npah
                if ((m_min.ge.pahbins_props(pp_local)%mpah_max).or.(m_max<pahbins_props(pp_local)%mpah_min)) then
                    chi_frag_pah_out(pp_local) = 0d0
                else
                    chi_frag_pah_out(pp_local) = prefactor * (min(pahbins_props(pp_local)%mpah_max,m_max)**slope_frag_func - &
                                                    max(pahbins_props(pp_local)%mpah_min,m_min)**slope_frag_func)
                end if
            end do
        end if
#endif

        ! 7. Ejecta contribution in dust bins of the chemical type (can include id1/id2 bins)
        if (prefactor > 0d0) then
            do ll_local = ii1, ii2
                ll_global = ll_local + global_ii1 - ii1
                if ((m_min.ge.dustbins_props(ll_global)%mgrain_max).or.(m_max<dustbins_props(ll_global)%mgrain_min)) then
                    chi_frag_out(ll_local) = 0d0
                else
                    chi_frag_out(ll_local) = prefactor * (min(dustbins_props(ll_global)%mgrain_max,m_max)**slope_frag_func - &
                                                max(dustbins_props(ll_global)%mgrain_min,m_min)**slope_frag_func)
                end if
            end do
        end if

        ! 8. Add remnant as a point-mass contribution to whichever tracked bin contains it.
        !    This makes source-bin deposition explicit (e.g. remnant in id1/id2 bin).
        remnant_assigned = .false.
        if (m_remnant > 0d0) then
            if (interact_pah) then
                do pp_local = 1, dust_info%npah
                    if ((pahbins_props(pp_local)%mpah_min.le.m_remnant).and.(m_remnant<pahbins_props(pp_local)%mpah_max)) then
                        chi_frag_pah_out(pp_local) = chi_frag_pah_out(pp_local) + m_remnant
                        remnant_assigned = .true.
                        exit
                    end if
                end do
            end if

            if (.not. remnant_assigned) then
                if ((global_ii1 <= id1) .and. (id1 <= global_ii2)) then
                    if ((dustbins_props(id1)%mgrain_min <= m_remnant) .and. (m_remnant <= dustbins_props(id1)%mgrain_max)) then
                        chi_frag_out(id1 - global_ii1 + ii1) = chi_frag_out(id1 - global_ii1 + ii1) + m_remnant
                        remnant_assigned = .true.
                    end if
                end if
            end if

            if (.not. remnant_assigned) then
                do ll_local = ii1, ii2
                    ll_global = ll_local + global_ii1 - ii1
                    if ((dustbins_props(ll_global)%mgrain_min.le.m_remnant).and.(m_remnant<dustbins_props(ll_global)%mgrain_max)) then
                        chi_frag_out(ll_local) = chi_frag_out(ll_local) + m_remnant
                        remnant_assigned = .true.
                        exit
                    end if
                end do
            end if

            if (.not. remnant_assigned) then
                nearest_idx = ii1
                min_logdist = abs(log(max(m_remnant,tiny(m_remnant)) / dustbins_props(global_ii1)%mgrain))
                do ll_local = ii1 + 1, ii2
                    ll_global = ll_local + global_ii1 - ii1
                    logdist = abs(log(max(m_remnant,tiny(m_remnant)) / dustbins_props(ll_global)%mgrain))
                    if (logdist < min_logdist) then
                        min_logdist = logdist
                        nearest_idx = ll_local
                    end if
                end do
                chi_frag_out(nearest_idx) = chi_frag_out(nearest_idx) + m_remnant
                remnant_assigned = .true.
            end if

            if (.not. remnant_assigned) then
                chi_frag_dest_out = chi_frag_dest_out + m_remnant
            end if
        end if

        ! 9. Normalise the fragmentation mass fractions
        m_tot = chi_frag_dest_out + sum(chi_frag_out(:)) + sum(chi_frag_pah_out(:))
        if (m_tot > tiny(m_tot)) then
            chi_frag_dest_out = chi_frag_dest_out / m_tot
            chi_frag_out(:) = chi_frag_out(:) / m_tot
            chi_frag_pah_out(:) = chi_frag_pah_out(:) / m_tot
        end if
    end subroutine compute_shattered_fragments

    subroutine pah_sputtering_rate(dust_info,y_gas,y_dust,dydt_gas,dydt_dust,kmax)
        ! Compute the sputtering erosion rate of PAH molecules.
        ! dust_info --> DustChemistryInfo type with the current cell's physical properties.
        ! y_gas     --> 2D array with the gas phase abundances [g cm-3]
        ! y_dust    --> 1D array with the dust phase abundances [g cm-3]
        ! dydt_gas  <--> 2D array with the time derivative of the gas phase abundances [g cm-3 s-1]
        ! dydt_dust <--> 1D array with the time derivative of the dust phase abundances [g cm-3 s-1]
        ! kmax      --> Maximum allowed rate for the process [s-1] (optional output)
        
        implicit none

        ! ---- Input/Output variables ----
        class(DustChemistryInfo), intent(in) :: dust_info
        real(dp), intent(in) :: y_gas(:,:), y_dust(:)
        real(dp), intent(inout) :: dydt_gas(:,:), dydt_dust(:,:)
        real(dp), intent(inout), optional :: kmax

        ! ---- Local variables ----
        integer :: pp, iel
        real(dp) :: R_total, rate1, rate2, lT
        real(dp), dimension(0:n_elements) :: lr    ! log10 of the sputtering tables at this T

        if (dust_info%local_Tk < dust_sput_T_min) return   ! physics option (default 0: never)
        lT = rc_lT    ! log10(local_Tk), compute_rate_caches

        ! 1. Loop over PAHs
        pahloop: do pp = 1, dust_info%npah
            R_total = 0d0
            if (pahbins_props(pp)%sput_tabs%n == 0) cycle

            if (lT <= pahbins_props(pp)%sput_tabs%x(1)) then
                ! below the T axis: the first-node rates, exp(lr * ln10) computed at init (sput_lo)
                if (pahbins_props(pp)%sputtering_tab(0)%initialised) then
                    R_total = R_total + dust_info%local_ne * pahbins_props(pp)%sput_lo(0)
                end if
                do iel = 1, n_elements
                    if (.not. pahbins_props(pp)%sputtering_tab(iel)%initialised) cycle
                    if (y_gas(iel, 1) < 1d-40) cycle
                    R_total = R_total + y_gas(iel, 1) / dust_info%el_atomic_mass_g(iel) * pahbins_props(pp)%sput_lo(iel)
                end do
            else
            ! 2. The bin's tables at this T, all on one axis (sput_tabs)
            call pahbins_props(pp)%sput_tabs%eval(lT, lr)

            ! 3. Electron contribution to sputtering rate
            if (pahbins_props(pp)%sputtering_tab(0)%initialised) then
                R_total = R_total + dust_info%local_ne * exp(lr(0) * ln10)
            end if

            ! 4. Ion contributions to sputtering rate
            do iel = 1, n_elements
                if (.not. pahbins_props(pp)%sputtering_tab(iel)%initialised) cycle
                if (y_gas(iel, 1) < 1d-40) cycle
                R_total = R_total + y_gas(iel, 1) / dust_info%el_atomic_mass_g(iel) * exp(lr(iel) * ln10)
            end do
            end if

            ! 5. Convert rate to mass loss [atoms/s-1] and compute mass loss rate [g cm-3 s-1]
            if (R_total > 0d0) then
                rate1 = R_total ! [s-1]
                if (present(kmax)) then
                    kmax = max(kmax, abs(rate1))
                end if
                rate2 = rate1 * y_dust(pp) / pahbins_props(pp)%mpah * dust_info%el_atomic_mass_g(pahbins_props(pp)%C_index) ! [g cm-3 s-1]
                dydt_dust(pp, 2) = dydt_dust(pp, 2) + rate2 ! [g cm-3 s-1]

                ! 6. Return sputtered material (carbon) to the gas phase
                dydt_gas(pahbins_props(pp)%C_index, 1) = dydt_gas(pahbins_props(pp)%C_index, 1) + rate2 ! [g cm-3 s-1]
            end if
        end do pahloop

    end subroutine pah_sputtering_rate

    subroutine pah_photolysis_rate(dust_info,y_gas,y_dust,dydt_gas,dydt_dust,kmax)
        ! Compute the photolysis (dissociation) rate of PAH molecules.
        ! dust_info --> DustChemistryInfo type with the current cell's physical properties.
        ! y_gas     --> 2D array with the gas phase abundances [g cm-3]
        ! y_dust    --> 1D array with the dust phase abundances [g cm-3]
        ! dydt_gas  <--> 2D array with the time derivative of the gas phase abundances [g cm-3 s-1]
        ! dydt_dust <--> 1D array with the time derivative of the dust phase abundances [g cm-3 s-1]
        ! kmax      --> Maximum allowed rate for the process [s-1] (optional output)
        
        implicit none

        ! ---- Input/Output variables ----
        class(DustChemistryInfo), intent(in) :: dust_info
        real(dp), intent(in) :: y_gas(:,:), y_dust(:)
        real(dp), intent(inout) :: dydt_gas(:,:), dydt_dust(:,:)
        real(dp), intent(inout), optional :: kmax

        ! ---- Local variables ----
        integer :: pp, idx_G0, idx_nH
        real(dp):: log_nH, log_G0
        real(dp):: rate1, rate2

        if (dust_info%local_G0 < pah_photo_G0_min) return   ! physics option (default 0: never)
        log_nH = log10(dust_info%local_nH)
        log_G0 = rc_lG0    ! log10(local_G0), compute_rate_caches

        idx_G0 = -1
        idx_nH = -1

        ! 1. Loop over PAH sizes
        pahloop: do pp = 1, dust_info%npah
            if (pahbins_props(pp)%is_cluster) cycle ! TODO: Photolysis only implemented for non-cluster PAHs for now
            if (.not. pahbins_props(pp)%dissociation_tab%initialised) cycle

            call pahbins_props(pp)%dissociation_tab%interpolate(log_G0, log_nH, rate1, idx_G0, idx_nH)

            rate1 = exp(rate1 * ln10) ! [s-1]

            if (rate1 > 0d0) then
                if (present(kmax)) then
                    kmax = max(kmax, abs(rate1))
                end if
                rate2 = rate1 * y_dust(pp) / pahbins_props(pp)%mpah * (2d0*dust_info%el_atomic_mass_g(pahbins_props(pp)%C_index)) ! [g cm-3 s-1]
                dydt_dust(pp, 2) = dydt_dust(pp, 2) + rate2 ! [g cm-3 s-1]

                ! 2. Return photolysed material (carbon) to the gas phase
                dydt_gas(pahbins_props(pp)%C_index, 1) = dydt_gas(pahbins_props(pp)%C_index, 1) + rate2 ! [g cm-3 s-1]
            end if
        end do pahloop

    end subroutine pah_photolysis_rate

    subroutine pah_cluster_evaporation_rate(dust_info,y_gas,y_dust,dydt_gas,dydt_dust,kmax)
        ! Compute the evaporation rate of PAH clusters.
        ! dust_info --> DustChemistryInfo type with the current cell's physical properties.
        ! y_gas     --> 2D array with the gas phase abundances [g cm-3]
        ! y_dust    --> 1D array with the dust phase abundances [g cm-3]
        ! dydt_gas  <--> 2D array with the time derivative of the gas phase abundances [g cm-3 s-1]
        ! dydt_dust <--> 1D array with the time derivative of the dust phase abundances [g cm-3 s-1]
        ! kmax      --> Maximum allowed rate for the process [s-1] (optional output)
        
        implicit none

        ! ---- Input/Output variables ----
        class(DustChemistryInfo), intent(in) :: dust_info
        real(dp), intent(in) :: y_gas(:,:), y_dust(:)
        real(dp), intent(inout) :: dydt_gas(:,:), dydt_dust(:,:)
        real(dp), intent(inout), optional :: kmax

        ! ---- Local variables ----
        integer :: pp
        real(dp):: log_T, log_nH
        real(dp):: rate1, rate2
        real(dp):: k_single, k_multi

        if (dust_info%local_G0 < pah_photo_G0_min) return   ! physics option (default 0: never)
        log_T = log10(dust_info%local_Tk)
        log_nH = log10(dust_info%local_nH)

        ! 1. Loop over PAH sizes; start at 2 because the product bin is pp-1
        pahloop: do pp = 2, dust_info%npah
            if (.not. pahbins_props(pp)%is_cluster) cycle ! Cluster evaporation is only for PAH clusters
            k_single = dust_info%local_G0 / 0.19306d0
            k_multi = 1d0 / exp((-3.1692061d0 * rc_lG0 + 13.5642486d0) * ln10)
            rate1 = min(k_single, k_multi) / yr2sec ! [s-1]

            if (rate1 > 0d0) then
                if (present(kmax)) then
                    kmax = max(kmax, abs(rate1))
                end if
                rate2 = rate1 * y_dust(pp) / pahbins_props(pp)%mpah * pahbins_props(pp-1)%mpah ! [g cm-3 s-1]
                dydt_dust(pp, 2) = dydt_dust(pp, 2) + rate2 ! [g cm-3 s-1]

                ! 2. Return evaporated molecule to the PAH bin below (pp-1)
                dydt_dust(pp-1, 1) = dydt_dust(pp-1, 1) + rate2 ! [g cm-3 s-1]
            end if
        end do pahloop
    end subroutine pah_cluster_evaporation_rate

    subroutine Totton2012_pah_coalescence_rate(dust_info,y_gas,y_dust,dydt_gas,dydt_dust,kmax)
        ! Compute the coalescence rate of PAH molecules following Totton et al. (2012).
        ! dust_info --> DustChemistryInfo type with the current cell's physical properties.
        ! y_gas     --> 2D array with the gas phase abundances [g cm-3]
        ! y_dust    --> 1D array with the dust phase abundances [g cm-3]
        ! dydt_gas  <--> 2D array with the time derivative of the gas phase abundances [g cm-3 s-1]
        ! dydt_dust <--> 1D array with the time derivative of the dust phase abundances [g cm-3 s-1]
        ! kmax      --> Maximum allowed rate for the process [s-1] (optional output)
        
        implicit none

        ! ---- Input/Output variables ----
        class(DustChemistryInfo), intent(in) :: dust_info
        real(dp), intent(in) :: y_gas(:,:), y_dust(:)
        real(dp), intent(inout) :: dydt_gas(:,:), dydt_dust(:,:)
        real(dp), intent(inout), optional :: kmax

        ! ---- Local variables ----
        integer :: pp
        real(dp) :: reduced_mass, dV_thermal, C_eff, coll_section
        real(dp) :: rate1, rate2

        ! Following compute_t_pah_coalescence (Totton2012):
        ! t_coal = mpah / (4*pi*a^2 * dV_thermal * C_eff * rho)
        ! so k_coal = 1/t_coal.
        pahloop: do pp = 1, dust_info%npah - 1
            if (pahbins_props(pp)%is_cluster) cycle

            reduced_mass = 5d-1 * pahbins_props(pp)%mpah
            C_eff = 1d0 / (1d0 + 9.92807181d-7 * (rc_lT)**1.37933821d1)
            dV_thermal = sqrt(8d0 * kB * dust_info%local_Tk / (pi * reduced_mass))
            coll_section = 4d0 * pi * (pahbins_props(pp)%apah_cm)**2d0
            rate1 = coll_section * dV_thermal * C_eff * y_dust(pp) / pahbins_props(pp)%mpah

            if (rate1 > 0d0) then
                if (present(kmax)) then
                    kmax = max(kmax, abs(rate1))
                end if
                rate2 = rate1 * y_dust(pp)
                dydt_dust(pp, 2) = dydt_dust(pp, 2) + rate2
                dydt_dust(pp+1, 1) = dydt_dust(pp+1, 1) + rate2
            end if
        end do pahloop
    end subroutine Totton2012_pah_coalescence_rate

    subroutine Tielens2021_pah_coalescence_rate(dust_info,y_gas,y_dust,dydt_gas,dydt_dust,kmax)
        ! Compute the coalescence rate of PAH molecules following Tielens (2021).
        ! dust_info --> DustChemistryInfo type with the current cell's physical properties.
        ! y_gas     --> 2D array with the gas phase abundances [g cm-3]
        ! y_dust    --> 1D array with the dust phase abundances [g cm-3]
        ! dydt_gas  <--> 2D array with the time derivative of the gas phase abundances [g cm-3 s-1]
        ! dydt_dust <--> 1D array with the time derivative of the dust phase abundances [g cm-3 s-1]
        ! kmax      --> Maximum allowed rate for the process [s-1] (optional output)

        implicit none

        ! ---- Input/Output variables ----
        class(DustChemistryInfo), intent(in) :: dust_info
        real(dp), intent(in) :: y_gas(:,:), y_dust(:)
        real(dp), intent(inout) :: dydt_gas(:,:), dydt_dust(:,:)
        real(dp), intent(inout), optional :: kmax

        ! ---- Local variables ----
        integer :: pp, nstates, cation_start
        real(dp) :: reduced_mass, pah_ion_fraction
        real(dp) :: R1, R2
        real(dp) :: rate1, rate2

        if (dust_info%local_Tk <= 0d0) return
        if (dust_info%local_rho <= 0d0) return
        if (.not. allocated(dust_info%fcharge_pah)) return

        ! Following compute_t_pah_coalescence (Tielens2021):
        ! k_coal = ((R1*(1-fion) + R2*fion) * rho) / mpah.
        pahloop: do pp = 1, dust_info%npah - 1
            if (pahbins_props(pp)%is_cluster) cycle

            nstates = pahbins_props(pp)%ncharge_states
            cation_start = pahbins_props(pp)%cation_start_idx
            pah_ion_fraction = 0d0
            if (cation_start <= nstates) then
                pah_ion_fraction = sum(dust_info%fcharge_pah(cation_start:nstates, pp))
            end if
            pah_ion_fraction = max(0d0, min(1d0, pah_ion_fraction))

            R1 = 4d-11 * sqrt(dust_info%local_Tk / 10d0) * sqrt(pahbins_props(pp)%nc / 50d0)
            reduced_mass = 5d-1 * pahbins_props(pp)%mpah
            R2 = 6d-9 * sqrt(pahbins_props(pp)%nc / 50d0) * sqrt((12d0 * amu2g) / reduced_mass)
            rate1 = (R1 * (1d0 - pah_ion_fraction) + R2 * pah_ion_fraction) * y_dust(pp) / pahbins_props(pp)%mpah

            if (rate1 > 0d0) then
                if (present(kmax)) then
                    kmax = max(kmax, abs(rate1))
                end if
                rate2 = rate1 * y_dust(pp)
                dydt_dust(pp, 2) = dydt_dust(pp, 2) + rate2
                dydt_dust(pp+1, 1) = dydt_dust(pp+1, 1) + rate2
            end if
        end do pahloop
    end subroutine Tielens2021_pah_coalescence_rate

    subroutine pah_freezing_rate(dust_info,y_gas,y_dust,dydt_gas,dydt_dust,kmax)
        ! Compute the freezing rate of PAH molecules onto larger dust grains.
        ! dust_info --> DustChemistryInfo type with the current cell's physical properties.
        ! y_gas     --> 2D array with the gas phase abundances [g cm-3]
        ! y_dust    --> 1D array with the dust phase abundances [g cm-3]
        ! dydt_gas  <--> 2D array with the time derivative of the gas phase abundances [g cm-3 s-1]
        ! dydt_dust <--> 1D array with the time derivative of the dust phase abundances [g cm-3 s-1]
        ! kmax      --> Maximum allowed rate for the process [s-1] (optional output)

        implicit none

        ! ---- Input/Output variables ----
        class(DustChemistryInfo), intent(in) :: dust_info
        real(dp), intent(in) :: y_gas(:,:), y_dust(:)
        real(dp), intent(inout) :: dydt_gas(:,:), dydt_dust(:,:)
        real(dp), intent(inout), optional :: kmax

        ! ---- Local variables ----
        integer :: pp, kk, ii, izion
        integer :: dust_start, dust_end, index_dust
        real(dp) :: v_stick, D_av, Z_single
        real(dp) :: coll_factor, rate1, rate2, weight

#if NPAH > 0
        pahloop: do pp = 1, dust_info%npah
            dust_start = pahbins_props(pp)%dust_index_interact
            if (dust_start <= 0) cycle
            dust_end = min(dust_info%ndust, dust_start + pahbins_props(pp)%nd_bins - 1)

            do kk = dust_start, dust_end
                if (.not. dustbins_props(kk)%interact_pah) cycle
                index_dust = kk + dust_info%npah
                if (y_dust(index_dust) < 1d-40) cycle

                ! 1. Mean relative speed of the PAH pp - dust bin kk collisions below the sticking
                !    threshold (a collision energy of 1 eV), over their Gaussian relative velocity
                v_stick = cached_v_stick_pah_dust(pp, kk)
                if (v_stick <= 0d0) cycle

                ! 2. Coulomb focusing averaged over PAH charge distribution,
                !    using precomputed dust_info%Coulomb_factor for this grain.
                D_av = 0d0
                do ii = 1, pahbins_props(pp)%ncharge_states
                    izion = rc_pah_iz(ii, pp)
                    izion = max(lbound(dust_info%Coulomb_factor,2), min(ubound(dust_info%Coulomb_factor,2), izion))

                    weight = 0d0
                    if (allocated(dust_info%fcharge_pah)) then
                        if (size(dust_info%fcharge_pah,1) >= ii .and. size(dust_info%fcharge_pah,2) >= pp) then
                            weight = dust_info%fcharge_pah(ii,pp)
                        end if
                    else if (ii == 1) then
                        weight = 1d0
                    end if
                    D_av = D_av + weight * dust_info%Coulomb_factor(kk,izion)
                end do
                D_av = max(D_av,1d-10)

                ! 3. Pair collision factor.
                coll_factor = rc_xs_pd(pp, kk) * v_stick * D_av

                ! 4. Collision rate from PAH-dust encounters, analogous to all-bin coagulation.
                rate1 = coll_factor * y_dust(index_dust) / dustbins_props(kk)%mgrain
                if (rate1 <= 0d0) cycle

                if (present(kmax)) then
                    kmax = max(kmax, abs(rate1))
                end if

                ! 6. Transfer PAH mass to the interacting carbonaceous dust bin.
                rate2 = rate1 * y_dust(pp)
                dydt_dust(pp, 2) = dydt_dust(pp, 2) + rate2
                dydt_dust(index_dust, 1) = dydt_dust(index_dust, 1) + rate2
            end do
        end do pahloop
#endif

    end subroutine pah_freezing_rate
    
end module dust_rates