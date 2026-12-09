!################################################################
! dust_gsd_optics: the GSD bins' RT optics and dust temperature (NGSD=1; RAMSES process 5).
!
! Each dust bin's RT optics are those of its 5 PL2M pseudo-bins, the optical bins (i - 1) * 5 + k + 1 of dust_commons
! (ndust_opt): pseudo-bin k is the bin's PL2M profile at in-bin state s_k = (1 - cos(pi k / 4)) / 2, k = 0 .. 4
! (pyCALIMA gsd.optics.pseudo_states). Their group cross sections, IR means and band cross sections are dust_optics'
! (SED-polled per pseudo-bin, as an ordinary dust bin's; the 11-18 decision, labelled against the mirror's blackbody
! in-group shapes). Per cell, a bin at in-bin state s = (M / (N m_L) - 1) / (eta - 1) (clipped to [0, 1]; an empty bin
! 0.5) takes (1 - t) of its pseudo-bin k and t of k + 1, s_k <= s <= s_k+1 (gsd.optics.state_s, pseudo_blend): the
! blend of the per-gram values, which per grain of the bin's reference mass is the same blend.
!
! The dust temperature, per gram (gsd.optics.PseudoBinOptics.dust_temperature): 4 sigma T^4 kappa_P(T) = the absorbed
! power, kappa_P the blend of the pseudo-bins' Planck means on the mirror's 48 nodes (5 - 3000 K; gsd_tdust_Chain_NN.dat
! in gsd_tables_dir, pyCALIMA gsd.export_ramses), the emission log-linear in T between the nodes. With the grains'
! energy terms (heating per gram: the collisional heating and Lambda - Gamma of the area-node charge) the root of
! P_emit(T) - heating(T) = power, bracketed on the nodes, then Illinois in ln T to 1e-13 (gsd.optics._balance_temperature);
! clamped to the nodes as the radiative inversion. The background's absorbed power is the mirror's, G0 P_bg per gram
! (the Mathis shape at G0 = 1 Habing in 6-13.6 eV; staging's P_abs,isrf G0 / 1.13 differs by 2.7 %, labelled).
! The CMB's absorbed power per gram (review P1, 2026-12-09; gsd.optics.cmb_power): by Kirchhoff, the blend's emission
! at T_cmb = 2.725/aexp (DustChemistryInfo%T_cmb, set by RTZ), log-linear between the nodes as the emission is; below
! the 5 K node (z < 0.83) the lowest segment's power law T^(4+beta) extended, so the term is continuous in z (at z = 0
! it is below 1e-4 of the G0 = 1 background's power: the T_d of a dark cell moves by a few 1e-3 at most). It joins
! the absorbed power, so T_d >= T_cmb where nothing else heats or cools the grains (staging floors T_d at T_cmb).
! The IR group's source is then the net emission, Pe(T_d) - Pe(T_cmb) (floored at 0): the CMB is no RT group, and
! the emission that balances its absorption is part of it.
!################################################################
module dust_gsd_optics
#if NGSD > 0
    use amr_parameters, only: dp
    use hydro_parameters, only: ndust, ndust_opt
    use dust_gsd_pieces, only: gsd_np_interp
    implicit none
    private

    integer, parameter, public :: GSD_NPSEUDO = 5
    real(dp), dimension(1:GSD_NPSEUDO), public :: gsd_s_k = 0d0      ! the pseudo-bins' in-bin states
    integer, parameter :: TD_MAXIT = 100                             ! the balance's Illinois steps (the mirror's)
    real(dp), parameter :: SIGMA_SB = 5.670374419d-5                 ! as pyCALIMA gsd.optics

    ! the dust-temperature tables of every dust bin: ln T of the nodes, 4 sigma T^4 there, kappa_P per gram and
    ! pseudo-bin [cm^2 g^-1], and the background's absorbed power and 6.8-13.6 eV photons per gram at G0 = 1
    integer :: ntd = 0
    real(dp), allocatable :: td_lt(:), td_t4(:), td_kp(:,:,:), td_bgp(:,:), td_bgu(:,:)   ! (ntd), (ntd), (ntd, 5, ndust), (5, ndust)
    real(dp) :: test_heat = 0d0          ! operation 30's constant heating per gram (test_const_heat)

    public :: gsd_optics_init, gsd_optics_state, gsd_optics_blend, gsd_tdust, gsd_bg_power, gsd_blend_inplace, &
        & gsd_optics_test_op

contains

    !------------------------------------------------------------
    ! The pseudo-bins' states and every chain's dust-temperature table (dust init, after gsd_update_init). Stops on a
    ! missing table or one that does not fit its chain.
    !------------------------------------------------------------
    subroutine gsd_optics_init(myid)
        use dust_commons, only: gsd_tables_dir
        use dust_gsd_update, only: gsd_nchain, gsd_chain_of
        use dust_gsd_pieces, only: gsd_chain_t
        integer, intent(in) :: myid
        integer :: k, ic, d1, nb, n, nt, i, iu, ios
        type(gsd_chain_t) :: ch
        character(len=512) :: fname, line
        real(dp), allocatable :: tn(:)
        real(dp) :: pi
        logical :: ex

        pi = acos(-1d0)
        do k = 0, GSD_NPSEUDO - 1
            gsd_s_k(k + 1) = (1d0 - cos(pi * dble(k) / dble(GSD_NPSEUDO - 1))) / 2d0
        end do
        do ic = 1, gsd_nchain
            call gsd_chain_of(ic, ch, d1)
            write(fname, '(A,A,I2.2,A)') trim(gsd_tables_dir), 'gsd_tdust_Chain_', ic, '.dat'
            inquire(file=trim(fname), exist=ex)
            if (.not. ex) call stop_on(' CALIMA GSD: no dust-temperature table '//trim(fname))
            open(newunit=iu, file=trim(fname), status='old', action='read')
            do
                read(iu, '(A)') line
                if (line(1:1) /= '#') exit
            end do
            read(line, *) nb, n, nt
            if (nb /= ch%nb .or. n /= GSD_NPSEUDO) call stop_on(' CALIMA GSD: '//trim(fname)// &
                & ' does not fit its chain (bins, pseudo-bins)')
            allocate(tn(nt))
            read(iu, *) tn
            if (ntd == 0) then
                ntd = nt
                allocate(td_lt(ntd), td_t4(ntd), td_kp(ntd, GSD_NPSEUDO, ndust), td_bgp(GSD_NPSEUDO, ndust), &
                    & td_bgu(GSD_NPSEUDO, ndust))
                td_lt = log(tn)
                td_t4 = 4d0 * SIGMA_SB * tn**4
                td_kp = 0d0
            else if (nt /= ntd .or. any(abs(log(tn) - td_lt) > 1d-13)) then
                call stop_on(' CALIMA GSD: the dust-temperature tables of the chains differ in their T nodes')
            end if
            do i = 1, nb
                do k = 1, GSD_NPSEUDO
                    read(iu, *, iostat=ios) td_kp(:, k, d1 + i - 1)
                    if (ios /= 0) call stop_on(' CALIMA GSD: cannot read '//trim(fname))
                    read(iu, *, iostat=ios) td_bgp(k, d1 + i - 1), td_bgu(k, d1 + i - 1)
                    if (ios /= 0) call stop_on(' CALIMA GSD: cannot read '//trim(fname))
                end do
            end do
            close(iu)
            deallocate(tn)
            if (myid == 1) write(*,'(A,I3,A,I3,A,I3,A)') ' CALIMA GSD: chain', ic, ' dust temperature per gram on', &
                & ntd, ' Planck nodes,', GSD_NPSEUDO, ' pseudo-bins per bin'
        end do
    contains
        subroutine stop_on(msg)
            character(len=*), intent(in) :: msg
            if (myid == 1) write(*,*) trim(msg)
            call clean_stop()
        end subroutine stop_on
    end subroutine gsd_optics_init

    !------------------------------------------------------------
    ! Every dust bin's pseudo-bin blend from its state: Ntilde nt(i) = N m_ref, M rho(i) [g cm^-3], the bounds
    ! rlo = m_min / m_ref, rhi = m_max / m_ref (dust_gsd's gsd_rlo, gsd_rhi of the dust bins): ko(i), the optical
    ! bin of the lower pseudo-bin, and to(i), the weight of the upper one; s(i) the in-bin state
    !------------------------------------------------------------
    subroutine gsd_optics_state(nt, rho, rlo, rhi, ko, to, s)
        real(dp), dimension(1:ndust), intent(in) :: nt, rho, rlo, rhi
        integer, dimension(1:ndust), intent(out) :: ko
        real(dp), dimension(1:ndust), intent(out) :: to, s
        integer :: i, k
        real(dp) :: eta, r
        do i = 1, ndust
            eta = rhi(i) / rlo(i)
            if (nt(i) > 0d0) then
                r = rho(i) / nt(i) / rlo(i)          ! M / (N m_L)
            else
                r = 0.5d0 * (1d0 + eta)
            end if
            s(i) = min(max((r - 1d0) / (eta - 1d0), 0d0), 1d0)
            ! numpy clip(searchsorted(s_k, s, 'right') - 1, 0, n - 2)
            k = 0
            do while (k < GSD_NPSEUDO - 2)
                if (gsd_s_k(k + 2) > s(i)) exit
                k = k + 1
            end do
            ko(i) = (i - 1) * GSD_NPSEUDO + k + 1
            to(i) = (s(i) - gsd_s_k(k + 1)) / (gsd_s_k(k + 2) - gsd_s_k(k + 1))
        end do
    end subroutine gsd_optics_state

    !------------------------------------------------------------
    ! dst(i, :) = (1 - to(i)) src(ko(i), :) + to(i) src(ko(i) + 1, :): a per-optical-bin array (ndust_opt rows) at the
    ! dust bins' states
    !------------------------------------------------------------
    subroutine gsd_optics_blend(ko, to, src, dst)
        integer, dimension(1:ndust), intent(in) :: ko
        real(dp), dimension(1:ndust), intent(in) :: to
        real(dp), dimension(:,:), intent(in) :: src
        real(dp), dimension(:,:), intent(out) :: dst
        integer :: i
        do i = 1, ndust
            dst(i,:) = (1d0 - to(i)) * src(ko(i),:) + to(i) * src(ko(i) + 1,:)
        end do
    end subroutine gsd_optics_blend

    !------------------------------------------------------------
    ! v(1:ndust) <- the blend of a per-optical-bin vector v(1:ndust_opt) at the dust bins' states (Ntilde nt, M rho
    ! [g cm^-3]): the IR means of a cell outside rtz_cool_step (cooling_fine's IR trapping). In place: dust bin i's
    ! pseudo-bins are at i or above
    !------------------------------------------------------------
    subroutine gsd_blend_inplace(nt, rho, v)
        use dust_gsd, only: gsd_rlo, gsd_rhi
        use hydro_parameters, only: npah
        real(dp), dimension(1:ndust), intent(in) :: nt, rho
        real(dp), dimension(:), intent(inout) :: v
        integer, dimension(1:ndust) :: ko
        real(dp), dimension(1:ndust) :: to, s
        integer :: i
        call gsd_optics_state(nt, rho, gsd_rlo(npah+1:npah+ndust), gsd_rhi(npah+1:npah+ndust), ko, to, s)
        do i = 1, ndust
            v(i) = (1d0 - to(i)) * v(ko(i)) + to(i) * v(ko(i) + 1)
        end do
    end subroutine gsd_blend_inplace

    !------------------------------------------------------------
    ! Dust bin i's background power per gram at G0 = 1 Habing (and its 6.8-13.6 eV photons) at its blend (k0 the
    ! lower pseudo-bin's optical index, t the weight)
    !------------------------------------------------------------
    subroutine gsd_bg_power(i, k0, t, pbg, ubg)
        integer, intent(in) :: i, k0
        real(dp), intent(in) :: t
        real(dp), intent(out) :: pbg, ubg
        integer :: k
        k = k0 - (i - 1) * GSD_NPSEUDO
        pbg = (1d0 - t) * td_bgp(k, i) + t * td_bgp(k + 1, i)
        ubg = (1d0 - t) * td_bgu(k, i) + t * td_bgu(k + 1, i)
    end subroutine gsd_bg_power

    !------------------------------------------------------------
    ! Dust bin i's temperature T [K] per gram at its blend (k0, t) for the absorbed power `power` [erg s^-1 g^-1] plus
    ! the CMB's at T_cmb [K] (Pc [erg s^-1 g^-1], the blend's emission at T_cmb: module header), and its emission Pe
    ! [erg s^-1 g^-1] there. Without heating (radiative): the inverse of the log-linear emission, clamped to the nodes.
    ! With heating(T) [erg s^-1 g^-1] (the grains' other energy terms, `heat`): the balance (module header). heat is
    ! called as heat(T).
    !------------------------------------------------------------
    subroutine gsd_tdust(i, k0, tw, power, T_cmb, Td, Pe, Pc, heat)
        integer, intent(in) :: i, k0
        real(dp), intent(in) :: tw, power, T_cmb
        real(dp), intent(out) :: Td, Pe, Pc
        interface
            real(dp) function heat_i(Td)
                import :: dp
                real(dp), intent(in) :: Td
            end function heat_i
        end interface
        procedure(heat_i), optional :: heat
        real(dp), dimension(1:ntd) :: lg
        real(dp) :: u, a, b, fa, fb, fu, flo, fhi, fk, pw, uc
        integer :: k, j, side, it
        k = k0 - (i - 1) * GSD_NPSEUDO
        ! the blended Planck mean's emission per gram, ln(4 sigma T^4 max(kappa_P, 1e-300)) (the mirror's lg)
        do j = 1, ntd
            lg(j) = log(td_t4(j) * max((1d0 - tw) * td_kp(j, k, i) + tw * td_kp(j, k + 1, i), 1d-300))
        end do
        ! the CMB's absorbed power (gsd.optics.cmb_power): the lowest segment's power law below the lowest node
        uc = log(T_cmb)
        if (uc < td_lt(1)) then
            Pc = exp(lg(1) + (lg(2) - lg(1)) / (td_lt(2) - td_lt(1)) * (uc - td_lt(1)))
        else
            Pc = exp(gsd_np_interp(uc, td_lt, lg, ntd))
        end if
        pw = power + Pc
        if (.not. present(heat)) then
            u = gsd_np_interp(log(max(pw, 1d-300)), lg, td_lt, ntd)
            Td = exp(u)
            Pe = exp(gsd_np_interp(u, td_lt, lg, ntd))
            return
        end if
        flo = f(td_lt(1))
        fhi = f(td_lt(ntd))
        if (flo >= 0d0) then
            u = td_lt(1)
        else if (fhi <= 0d0) then
            u = td_lt(ntd)
        else
            j = 1
            do k = 2, ntd
                fk = f(td_lt(k))
                if (fk >= 0d0) then
                    j = k
                    exit
                end if
                flo = fk
            end do
            a = td_lt(j - 1); b = td_lt(j); fa = flo; fb = fk
            side = 0
            do it = 1, TD_MAXIT
                u = (a * fb - b * fa) / (fb - fa)
                fu = f(u)
                if (fu == 0d0 .or. abs(b - a) <= 1d-13) exit
                if (fu < 0d0) then
                    a = u; fa = fu
                    if (side == -1) fb = 0.5d0 * fb
                    side = -1
                else
                    b = u; fb = fu
                    if (side == 1) fa = 0.5d0 * fa
                    side = 1
                end if
            end do
        end if
        Td = exp(u)
        Pe = exp(gsd_np_interp(u, td_lt, lg, ntd))
    contains
        real(dp) function f(x)
            real(dp), intent(in) :: x
            f = exp(gsd_np_interp(x, td_lt, lg, ntd)) - heat(exp(x)) - pw
        end function f
    end subroutine gsd_tdust

    !------------------------------------------------------------
    ! gsd_update_test's operation 30 (through dust_init's gsd_test_ops), the dust temperature at the CMB of a redshift
    ! (review P1): '30 nset', then nset lines 'i k t power heat T_cmb' (dust bin i, its lower pseudo-bin k = 1..4 and
    ! weight t, the absorbed power and a constant heating per gram [erg s^-1 g^-1], heat 0: the radiative inversion,
    ! T_cmb [K]) -> per line T_d, Pe, Pc (gsd_tdust). Reads the run's dust-temperature tables if RT has not yet.
    !------------------------------------------------------------
    subroutine gsd_optics_test_op(u_in, u_out)
        use amr_commons, only: myid
        integer, intent(in) :: u_in, u_out
        integer :: op, nset, iset, i, k
        real(dp) :: t, power, tc, Td, Pe, Pc
        if (ntd == 0) call gsd_optics_init(myid)
        read(u_in,*) op, nset
        write(u_out,'(A,I3)') 'op', op
        do iset = 1, nset
            read(u_in,*) i, k, t, power, test_heat, tc
            if (test_heat == 0d0) then
                call gsd_tdust(i, (i - 1) * GSD_NPSEUDO + k, t, power, tc, Td, Pe, Pc)
            else
                call gsd_tdust(i, (i - 1) * GSD_NPSEUDO + k, t, power, tc, Td, Pe, Pc, heat=test_const_heat)
            end if
            write(u_out,'(*(ES26.17E3))') Td, Pe, Pc
        end do
    end subroutine gsd_optics_test_op

    real(dp) function test_const_heat(T)
        ! operation 30's heating: test_heat at any T
        real(dp), intent(in) :: T
        test_const_heat = test_heat
    end function test_const_heat

#endif
end module dust_gsd_optics
