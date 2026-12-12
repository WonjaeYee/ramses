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
    use dust_gsd_pieces, only: gsd_np_interp, GSD_NBMAX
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

    ! a table's contract lines (gsd_optics_init's doc; merged audit CODE B2)
    integer, parameter :: CONTRACT_NAMAX = GSD_NBMAX + 1             ! the most edges a contract line may give
    real(dp), parameter :: CONTRACT_EDGE_TOL = 1d-7                  ! as dust_gsd_charging's GSD_EDGE_TOL
    type contract_t
        logical, dimension(7) :: have = .false.      ! gsd_contract, material, rho, a_edges, npseudo, pseudo, s_k
        logical :: nae_bad = .false.
        integer :: version = 0, npseudo = 0, k = -1
        character(len=32) :: material = ''
        real(dp) :: rho = 0d0, s_k = 0d0
        real(dp), dimension(CONTRACT_NAMAX) :: a_e = 0d0
    end type contract_t

    public :: gsd_optics_init, gsd_optics_state, gsd_optics_blend, gsd_tdust, gsd_bg_power, gsd_blend_inplace, &
        & gsd_optics_test_op

contains

    !------------------------------------------------------------
    ! The pseudo-bins' states and every chain's dust-temperature table (dust init, after gsd_update_init), and the
    ! contract of the T_d and pseudo-bin optics tables (merged audit CODE B2): each carries '#@ key values' lines
    ! (pyCALIMA gsd.export_ramses; comment lines to every other reader, staging's optics reader included):
    !   gsd_tdust_Chain_NN.dat           '#@ gsd_contract 1', '#@ material', '#@ rho', '#@ a_edges' (the chain's nb + 1
    !                                    radius edges [cm]), '#@ npseudo'
    !   gsd_optics_DustBin_MM_Pk.txt     the same 'gsd_contract', 'material', 'rho', '#@ a_edges' (the bin's two edges),
    !                                    '#@ pseudo k n' and '#@ s_k' (its in-bin state)
    ! against the run: the chain's material (graphite where its bins are carbon alone, else silicate: dust_gsd_isrf's
    ! rule), its density (1e-6 relative, as the sputtering and exchange readers), its edges (CONTRACT_EDGE_TOL, the
    ! charge tables' tolerance), GSD_NPSEUDO and the states gsd_s_k (1e-12). Stops on a missing table, a missing
    ! contract line (a table written before the contract: re-export it) or any mismatch.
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
        type(contract_t) :: ct

        pi = acos(-1d0)
        do k = 0, GSD_NPSEUDO - 1
            gsd_s_k(k + 1) = (1d0 - cos(pi * dble(k) / dble(GSD_NPSEUDO - 1))) / 2d0
        end do
        do ic = 1, gsd_nchain
            call gsd_chain_of(ic, ch, d1)
            write(fname, '(A,A,I2.2,A)') trim(gsd_tables_dir), 'gsd_tdust_Chain_', ic, '.dat'
            inquire(file=trim(fname), exist=ex)
            if (.not. ex) call stop_on(' CALIMA GSD: no dust-temperature table '//trim(fname))
            open(newunit=iu, file=trim(fname), status='old', action='read', iostat=ios)
            if (ios /= 0) call stop_on(' CALIMA GSD: cannot open '//trim(fname))
            call read_contract(iu, ch%nb + 1, ct, line, ios)
            if (ios /= 0) call stop_on(' CALIMA GSD: cannot read '//trim(fname))
            call check_contract(myid, fname, ct, chain_material(d1), ch%rho, ch%a_e(0:ch%nb), -1)
            read(line, *, iostat=ios) nb, n, nt
            if (ios /= 0) call stop_on(' CALIMA GSD: cannot read '//trim(fname))
            if (nb /= ch%nb .or. n /= GSD_NPSEUDO) call stop_on(' CALIMA GSD: '//trim(fname)// &
                & ' does not fit its chain (bins, pseudo-bins)')
            allocate(tn(nt))
            read(iu, *, iostat=ios) tn
            if (ios /= 0) call stop_on(' CALIMA GSD: cannot read '//trim(fname))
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
            ! the chain's pseudo-bin optics (read by dust_photophysics as ordinary optical bins): their contract
            do i = 1, ch%nb
                do k = 0, GSD_NPSEUDO - 1
                    write(fname, '(A,A,I2.2,A,I1,A)') trim(gsd_tables_dir), 'gsd_optics_DustBin_', d1 + i - 1, '_P', &
                        & k, '.txt'
                    open(newunit=iu, file=trim(fname), status='old', action='read', iostat=ios)
                    if (ios /= 0) call stop_on(' CALIMA GSD: cannot open '//trim(fname))
                    call read_contract(iu, 2, ct, line, ios)
                    close(iu)
                    if (ios /= 0) call stop_on(' CALIMA GSD: cannot read '//trim(fname))
                    call check_contract(myid, fname, ct, chain_material(d1), ch%rho, ch%a_e(i - 1:i), k)
                end do
            end do
            if (myid == 1) write(*,'(A,I3,A,I3,A,I3,A)') ' CALIMA GSD: chain', ic, ' dust temperature per gram on', &
                & ntd, ' Planck nodes,', GSD_NPSEUDO, ' pseudo-bins per bin; its T_d and optics tables fit its '// &
                & 'material, density and edges'
        end do
    contains
        subroutine stop_on(msg)
            character(len=*), intent(in) :: msg
            if (myid == 1) write(*,*) trim(msg)
            call clean_stop()
        end subroutine stop_on
    end subroutine gsd_optics_init

    !------------------------------------------------------------
    ! The contract lines '#@ key values' of a table's header (gsd_optics_init's doc), na the number of edges the
    ! table should give: reads up to the first data line (returned in line, the unit left after it). A key given twice
    ! keeps its last value; ct%have marks each key read; ct%nae_bad flags an edge line with another count than na.
    !------------------------------------------------------------
    subroutine read_contract(iu, na, ct, line, ios)
        integer, intent(in) :: iu, na
        type(contract_t), intent(out) :: ct
        character(len=*), intent(out) :: line
        integer, intent(out) :: ios
        character(len=32) :: key
        real(dp) :: extra(CONTRACT_NAMAX + 1)
        integer :: ios2
        ct%have = .false.
        ct%nae_bad = .false.
        do
            read(iu, '(A)', iostat=ios) line
            if (ios /= 0) return
            if (len_trim(line) == 0) cycle
            if (line(1:1) /= '#') exit
            if (line(1:2) /= '#@') cycle
            read(line(3:), *, iostat=ios2) key
            if (ios2 /= 0) cycle
            select case (trim(key))
            case ('gsd_contract')
                read(line(3:), *, iostat=ios2) key, ct%version
                ct%have(1) = ios2 == 0
            case ('material')
                read(line(3:), *, iostat=ios2) key, ct%material
                ct%have(2) = ios2 == 0
            case ('rho')
                read(line(3:), *, iostat=ios2) key, ct%rho
                ct%have(3) = ios2 == 0
            case ('a_edges')
                ct%nae_bad = .true.
                ct%have(4) = .false.
                if (na > CONTRACT_NAMAX) cycle
                read(line(3:), *, iostat=ios2) key, ct%a_e(1:na)
                if (ios2 /= 0) cycle                            ! fewer edges than the run's
                read(line(3:), *, iostat=ios2) key, extra(1:na + 1)
                ct%nae_bad = ios2 == 0                          ! more edges than the run's
                ct%have(4) = .not. ct%nae_bad
            case ('npseudo')
                read(line(3:), *, iostat=ios2) key, ct%npseudo
                ct%have(5) = ios2 == 0
            case ('pseudo')
                read(line(3:), *, iostat=ios2) key, ct%k, ct%npseudo
                ct%have(6) = ios2 == 0
            case ('s_k')
                read(line(3:), *, iostat=ios2) key, ct%s_k
                ct%have(7) = ios2 == 0
            end select
        end do
        ios = 0
    end subroutine read_contract

    !------------------------------------------------------------
    ! A table's contract ct (fname) against the run: material mat, density rho, edges a_e(:), and for a pseudo-bin
    ! optics table (k >= 0) its index and in-bin state. Stops on a missing line or a mismatch (gsd_optics_init's doc).
    !------------------------------------------------------------
    subroutine check_contract(myid, fname, ct, mat, rho, a_e, k)
        integer, intent(in) :: myid, k
        character(len=*), intent(in) :: fname, mat
        type(contract_t), intent(in) :: ct
        real(dp), intent(in) :: rho, a_e(:)
        character(len=12), dimension(7), parameter :: KEYS = [character(len=12) :: 'gsd_contract', 'material', &
            & 'rho', 'a_edges', 'npseudo', 'pseudo', 's_k']
        integer :: j
        character(len=24) :: v1, v2
        do j = 1, 7
            if (k >= 0 .and. j == 5) cycle                  ! a pseudo-bin table gives npseudo on its 'pseudo' line
            if (k < 0 .and. j >= 6) cycle
            if (ct%have(j)) cycle
            if (j == 4 .and. ct%nae_bad) call refuse('a_edges', 'another number of edges', '')
            if (myid == 1) write(*,*) ' CALIMA GSD: ', trim(fname), ' has no contract line #@ ', trim(KEYS(j)), &
                & ' (a table written before the contract lines, merged audit CODE B2: re-export it with ', &
                & 'pyCALIMA gsd.export_ramses)'
            call clean_stop()
        end do
        if (ct%version /= 1) then
            write(v1, '(I0)') ct%version
            call refuse('gsd_contract', v1, '1')
        end if
        if (trim(ct%material) /= trim(mat)) call refuse('material', ct%material, mat)
        if (abs(ct%rho / rho - 1d0) > 1d-6) then
            write(v1, '(ES22.14)') ct%rho
            write(v2, '(ES22.14)') rho
            call refuse('rho', v1, v2)
        end if
        do j = 1, size(a_e)
            if (abs(ct%a_e(j) / a_e(j) - 1d0) > CONTRACT_EDGE_TOL) then
                write(v1, '(ES22.14)') ct%a_e(j)
                write(v2, '(ES22.14)') a_e(j)
                call refuse('a_edges', v1, v2)
            end if
        end do
        if (ct%npseudo /= GSD_NPSEUDO) then
            write(v1, '(I0)') ct%npseudo
            write(v2, '(I0)') GSD_NPSEUDO
            call refuse('npseudo', v1, v2)
        end if
        if (k >= 0) then
            if (ct%k /= k) then
                write(v1, '(I0)') ct%k
                write(v2, '(I0)') k
                call refuse('pseudo', v1, v2)
            end if
            if (abs(ct%s_k - gsd_s_k(k + 1)) > 1d-12) then
                write(v1, '(ES22.14)') ct%s_k
                write(v2, '(ES22.14)') gsd_s_k(k + 1)
                call refuse('s_k', v1, v2)
            end if
        end if
    contains
        subroutine refuse(key, vt, vr)
            character(len=*), intent(in) :: key, vt, vr
            if (myid == 1) write(*,*) ' CALIMA GSD: ', trim(fname), ' is for another layout: ', trim(key), &
                & ' (table ', trim(adjustl(vt)), ', run ', trim(adjustl(vr)), ')'
            call clean_stop()
        end subroutine refuse
    end subroutine check_contract

    !------------------------------------------------------------
    ! The material name of the chain whose first dust bin is d1: graphite where its bins are carbon alone, else
    ! silicate (dust_gsd_isrf's gsd_isrf_init_bins, the tables' two materials)
    !------------------------------------------------------------
    function chain_material(d1) result(mat)
        use dust_commons, only: dustbins_props
        integer, intent(in) :: d1
        character(len=16) :: mat
        mat = 'silicate'
        if (dustbins_props(d1)%nelements == 1) then
            if (dustbins_props(d1)%el_index(1) == 6) mat = 'graphite'
        end if
    end function chain_material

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
