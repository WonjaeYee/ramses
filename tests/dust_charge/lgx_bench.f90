! lgx_bench: the WDB06rt grain-charge solves (rtgroups_solve_bin, mode 0) or LG5's (rtgroups_solve_lg, mode 1) of
! every dust bin on the cell states of a dump, as RAMSES builds them: the charge, rates, Coulomb factors and
! grain-assisted recombination, and the time of each solve (tests/dust_charge/README.md).
!   lgx_bench <bins file> <tables dir> <dump.bin> <out.bin> [ncell = 3000] [mode = 0] [nrep = 1] [wants = 1]
! Cells: the dump's full-solve (kind 0) records of bin 1, at most ncell of them, evenly spread over the file. Every
! bin is solved cold (the guess: the previous bin of the same material's Z* scaled by the size ratio), with alpha
! (RTG_ALPHA_GAUSS: dust_ion_recombination) and the Coulomb factors (Coulomb_precompute) wanted; wants = 0: neither
! (RTG_ALPHA_NONE, no cratio / with_D: their cost only).
! D_j as dust_interface takes them: WDB06rt, the Gaussian factors x cratio, or cratio itself (dabs); LG5, its factors,
! or the Gaussian ones (dgauss). alpha_fit: rtgroups_refine_alpha for a wide P(Z) (what the gate of dust_interface
! applies to the important bins). Time: the solve only, min over nrep, ns.
! Output (stream): per cell and bin, 32 doubles: Zmean Zsigma discrete Gamma Lambda(+auto) D(-1) D(1) D(2) D(3)
! alpha(1:10) alpha_fit(1:10) Zstar flags(1: D itself, 2: alpha from the tail) time.
! mode 2 (LG5) / 3 (WDB06rt): the prediction test. Each bin solved with sens (anchored), then predicted
! (rtgroups_predict, tol 0.2) at the inputs moved by d ln S = 0.1 (photons), d ln N = 0.05 (n_e, ions), d ln T = 0.05
! and solved there cold: cols 1-5 the prediction (Zmean Zsigma Gamma Lambda+auto alpha_H), 6-10 the fresh solve,
! 11 ok, 12 discrete (anchor).
! mode 4: the replay of the records themselves (dust_debug's charge_check_<rank>.bin, or any file in the layout):
! each record of kind 0 (rtgroups_solve_bin) or 1 (rtgroups_solve_lg), at most ncell, solved at its own bin, guess
! and warm state, with its own d ln T, sens, alpha mode and Coulomb factors wanted (wants is not used); output: the
! 32 doubles above per record. Each replay's result (record slots 40-64, rtgroups_record_result) is compared with the
! record's: the largest relative difference of each record that differs, and a summary.
program lgx_bench
    use amr_commons, only: dp, myid
    use dust_commons, only: ndust, dust_tables_dir, charging_table_label, dustbins_props, coulomb_jmax
    use dust_charging, only: init_dust_charging_rtgroups, rtgroups_solve_bin, rtgroups_refine_alpha, RTGState, &
                             RTGResult, RTG_ALPHA_GAUSS, RTG_ALPHA_NONE, RTG_NRI, ISRF_ND, ISRF_DCHARGE, &
                             compute_Coulomb_focusing_ions, rtgroups_solve_lg, rtgroups_predict, &
                             rtgroups_record_result, CHK_NR
    implicit none
    integer, parameter :: NR = CHK_NR, NOUT = 32
    real(dp), parameter :: L0(8) = (/0.1d0, 1.0d0, 5.6d0, 11.2d0, 13.6d0, 15.2d0, 24.59d0, 54.42d0/)
    real(dp), parameter :: L1(8) = (/1.0d0, 5.6d0, 11.2d0, 13.6d0, 15.2d0, 24.59d0, 54.42d0, 500.0d0/)
    character(len=512) :: fbins, tdir, fdump, fout, arg
    character(len=40) :: lab
    integer :: ii, mat(ndust), u, ncell, k, m, rep, n, iprev, mode, nrep, irep, wants, am
    integer(kind=8) :: nbytes, t0, t1, tb
    real(dp) :: a(ndust), z0, z1, dr(ISRF_ND), zg, Dcl(ISRF_ND), rx(NR), dmax, worst
    integer :: nsame, kworst
    logical :: da, dgs, wD, sens
    real(dp), allocatable :: R(:,:), C(:,:), O(:,:,:), O4(:,:)
    type(RTGState) :: st
    type(RTGResult) :: rr, rp
    logical :: okp
    real(dp) :: Cp(NR)
    myid = 1
    call get_command_argument(1, fbins)
    call get_command_argument(2, tdir)
    call get_command_argument(3, fdump)
    call get_command_argument(4, fout)
    ncell = 3000
    mode = 0
    nrep = 1
    call get_command_argument(5, arg)
    if (len_trim(arg) > 0) read(arg, *) ncell
    call get_command_argument(6, arg)
    if (len_trim(arg) > 0) read(arg, *) mode
    call get_command_argument(7, arg)
    if (len_trim(arg) > 0) read(arg, *) nrep
    wants = 1
    call get_command_argument(8, arg)
    if (len_trim(arg) > 0) read(arg, *) wants
    am = RTG_ALPHA_GAUSS
    if (wants == 0) am = RTG_ALPHA_NONE
    open(newunit=u, file=trim(fbins), status='old')
    do ii = 1, ndust
        read(u, *) lab, mat(ii), a(ii), z0, z1
        charging_table_label(ii) = lab
        dustbins_props(ii)%asize_cm = a(ii)
    end do
    close(u)
    dust_tables_dir = trim(tdir)//'/'
    coulomb_jmax = 3
    call init_dust_charging_rtgroups(L0, L1, 8)
    open(newunit=u, file=trim(fdump), access='stream', form='unformatted', status='old', action='read')
    inquire(unit=u, size=nbytes)
    n = int(nbytes / (8_8 * NR))
    allocate(R(NR, n))
    read(u) R
    close(u)

    if (mode == 4) then
        ! the records of kind 0 or 1, in order, each at its own bin, guess, warm state and wants
        m = 0
        do k = 1, n
            if (nint(R(1, k)) /= 0 .and. nint(R(1, k)) /= 1) cycle
            if (m >= ncell) exit
            m = m + 1
            R(:, m) = R(:, k)
        end do
        allocate(O4(NOUT, m))
        O4 = 0d0
        nsame = 0
        worst = 0d0
        kworst = 0
        do irep = 1, nrep
            do k = 1, m
                ii = nint(R(2, k))
                st = RTGState()
                st%valid = R(29, k) > 0.5d0
                st%discrete = R(30, k) > 0.5d0
                st%Zstar = R(31, k)
                st%wlo = R(32, k)
                st%whi = R(33, k)
                st%Zsigma = R(34, k)
                sens = R(35, k) > 0.5d0
                wD = R(36, k) > 0.5d0
                dr = 1d0
                da = .false.
                Dcl = 1d0
                dgs = .false.
                call system_clock(t0)
                if (nint(R(1, k)) == 0) then
                    if (wD) then
                        call rtgroups_solve_bin(ii, R(13:20, k), R(21:28, k), R(10, k), R(5, k), R(6, k), R(7, k), &
                                                R(8, k), R(9, k), R(11, k), R(12, k), st, R(3, k), nint(R(37, k)), rr, &
                                                sens=sens, cratio=dr, dabs=da)
                    else
                        call rtgroups_solve_bin(ii, R(13:20, k), R(21:28, k), R(10, k), R(5, k), R(6, k), R(7, k), &
                                                R(8, k), R(9, k), R(11, k), R(12, k), st, R(3, k), nint(R(37, k)), rr, &
                                                sens=sens)
                    end if
                else
                    call rtgroups_solve_lg(ii, R(13:20, k), R(21:28, k), R(10, k), R(5, k), R(6, k), R(7, k), &
                                           R(8, k), R(9, k), R(11, k), R(12, k), R(3, k), nint(R(37, k)), rr, Dcl, &
                                           dgs, with_D=wD, st=st, sens=sens)
                end if
                call system_clock(t1)
                if (irep == 1) then
                    tb = t1 - t0
                else
                    tb = min(int(O4(32, k), 8), t1 - t0)
                end if
                O4(32, k) = dble(tb)
                if (irep > 1) cycle
                call store_solve(ii, R(:, k), nint(R(1, k)) == 0, rr, dr, da, Dcl, dgs, st%atail, O4(1:31, k))
                ! the replay's result in the record's slots, against the record's
                rx = R(:, k)
                if (nint(R(1, k)) == 0) then
                    call rtgroups_record_result(rx, rr, dr, da, merge(st%wlo, 0d0, rr%discrete), &
                                                merge(st%whi, 0d0, rr%discrete))
                else
                    call rtgroups_record_result(rx, rr, Dcl, wD .and. .not. dgs, 0d0, 0d0)
                end if
                dmax = maxval(reldiff(rx(40:64), R(40:64, k)))
                if (kworst == 0 .or. dmax > worst) then
                    worst = dmax
                    kworst = k
                end if
                if (dmax == 0d0) then
                    nsame = nsame + 1
                else
                    write(*, '(A,I8,A,I2,A,I3,A,ES10.3)') ' record ', k, ' (kind ', nint(R(1, k)), ', bin ', ii, &
                        '): replay differs from the record by ', dmax
                end if
            end do
        end do
        open(newunit=u, file=trim(fout), access='stream', form='unformatted', status='replace', action='write')
        write(u) O4
        close(u)
        write(*, '(A,I8,A,I8,A)') ' lgx_bench: ', m, ' records replayed (mode 4), ', nsame, ' reproduced exactly'
        if (m > 0) write(*, '(A,ES10.3,A,I8)') ' lgx_bench: the largest relative difference from a record, ', worst, &
                                               ', is record ', kworst
        stop
    end if

    ! the cell states: bin 1's full-solve records, evenly spread
    m = 0
    do k = 1, n
        if (R(1, k) == 0d0 .and. nint(R(2, k)) == 1) m = m + 1
    end do
    ncell = min(ncell, m)
    allocate(C(NR, ncell))
    iprev = 0
    rep = 0
    do k = 1, n
        if (R(1, k) == 0d0 .and. nint(R(2, k)) == 1) then
            rep = rep + 1
            if ((int(rep - 1, 8) * ncell) / m >= iprev .and. iprev < ncell) then
                iprev = iprev + 1
                C(:, iprev) = R(:, k)
            end if
        end if
    end do
    ncell = iprev
    deallocate(R)
    allocate(O(NOUT, ndust, ncell))
    O = 0d0
    do irep = 1, nrep
        do k = 1, ncell
            do ii = 1, ndust
                iprev = 0
                if (ii > 1) then
                    if (mat(ii - 1) == mat(ii)) iprev = ii - 1
                end if
                zg = 0d0
                if (iprev > 0) zg = O(30, iprev, k)*a(ii)/a(iprev)
                st = RTGState()
                if (mode >= 2) then
                    ! the prediction test: anchored, predicted at the moved inputs, solved there afresh
                    if (mode == 2) then
                        call rtgroups_solve_lg(ii, C(13:20, k), C(21:28, k), C(10, k), C(5, k), C(6, k), C(7, k), &
                                               C(8, k), C(9, k), C(11, k), zg, 1d-5, am, rr, Dcl, dgs, &
                                               with_D=wants /= 0, st=st, sens=.true.)
                    else
                        call rtgroups_solve_bin(ii, C(13:20, k), C(21:28, k), C(10, k), C(5, k), C(6, k), C(7, k), &
                                                C(8, k), C(9, k), C(11, k), zg, st, 1d-5, am, rr, sens=.true.)
                    end if
                    O(30, ii, k) = rr%Zstar
                    O(12, ii, k) = merge(1d0, 0d0, rr%discrete)
                    Cp = C(:, k)
                    Cp(13:20) = Cp(13:20)*exp(0.1d0)
                    Cp(6:9) = Cp(6:9)*exp(0.05d0)
                    Cp(5) = Cp(5)*exp(0.05d0)
                    call rtgroups_predict(ii, st, Cp(13:20), Cp(10), Cp(5), Cp(6), Cp(7), Cp(8), Cp(9), Cp(11), &
                                          0.2d0, 0.3d0, rp, okp)
                    O(1:5, ii, k) = (/rp%Zmean, rp%Zsigma, rp%Gamma, rp%Lambda, rp%alpha(1)/)
                    O(11, ii, k) = merge(1d0, 0d0, okp)
                    st = RTGState()
                    if (mode == 2) then
                        call rtgroups_solve_lg(ii, Cp(13:20), Cp(21:28), Cp(10), Cp(5), Cp(6), Cp(7), Cp(8), Cp(9), &
                                               Cp(11), zg, 1d-5, am, rr, Dcl, dgs, with_D=wants /= 0)
                    else
                        call rtgroups_solve_bin(ii, Cp(13:20), Cp(21:28), Cp(10), Cp(5), Cp(6), Cp(7), Cp(8), Cp(9), &
                                                Cp(11), zg, st, 1d-5, am, rr)
                    end if
                    O(6:10, ii, k) = (/rr%Zmean, rr%Zsigma, rr%Gamma, rr%Lambda + rr%Lambda_auto, rr%alpha(1)/)
                    cycle
                end if
                dr = 1d0
                da = .false.
                Dcl = 1d0
                dgs = .false.
                call system_clock(t0)
                if (mode == 0) then
                    if (wants == 0) then
                        call rtgroups_solve_bin(ii, C(13:20, k), C(21:28, k), C(10, k), C(5, k), C(6, k), C(7, k), &
                                                C(8, k), C(9, k), C(11, k), zg, st, 1d-5, am, rr, sens=.true.)
                    else
                        call rtgroups_solve_bin(ii, C(13:20, k), C(21:28, k), C(10, k), C(5, k), C(6, k), C(7, k), &
                                                C(8, k), C(9, k), C(11, k), zg, st, 1d-5, am, rr, sens=.true., &
                                                cratio=dr, dabs=da)
                    end if
                else
                    call rtgroups_solve_lg(ii, C(13:20, k), C(21:28, k), C(10, k), C(5, k), C(6, k), C(7, k), &
                                           C(8, k), C(9, k), C(11, k), zg, 1d-5, am, rr, Dcl, dgs, &
                                           with_D=wants /= 0)
                end if
                call system_clock(t1)
                if (irep == 1) then
                    tb = t1 - t0
                else
                    tb = min(int(O(32, ii, k), 8), t1 - t0)
                end if
                O(32, ii, k) = dble(tb)
                if (irep > 1) cycle
                call store_solve(ii, C(:, k), mode == 0, rr, dr, da, Dcl, dgs, st%atail, O(1:31, ii, k))
            end do
        end do
    end do
    open(newunit=u, file=trim(fout), access='stream', form='unformatted', status='replace', action='write')
    write(u) O
    close(u)
    write(*, '(A,I6,A,I3,A,I2)') ' lgx_bench: ', ncell, ' cells x ', ndust, ' bins, mode ', mode
contains
    elemental real(dp) function reldiff(x, y)
        ! |x - y| / max(|x|, |y|): 0 if equal (two NaN included), huge if only one is NaN or either is infinite
        real(dp), intent(in) :: x, y
        if (x == y .or. (x /= x .and. y /= y)) then
            reldiff = 0d0
        else if (.not. (abs(x) <= huge(x) .and. abs(y) <= huge(y))) then
            reldiff = huge(1d0)
        else
            reldiff = abs(x - y)/max(abs(x), abs(y))
        end if
    end function reldiff
    subroutine store_solve(ib, Cv, wdb, rs, dratio, dabs, Dlg, dgauss, atail, o)
        ! outputs 1-31 of a solve (rs) of bin ib at the state Cv: the Coulomb factors as dust_interface takes them
        ! (WDB06rt, wdb: dratio, absolute if dabs, else a ratio over the Gaussian factors; LG5: Dlg, or the Gaussian
        ! factors if dgauss), alpha_fit and the flags
        integer, intent(in) :: ib
        real(dp), intent(in) :: Cv(NR), dratio(ISRF_ND), Dlg(ISRF_ND)
        logical, intent(in) :: wdb, dabs, dgauss, atail
        type(RTGResult), intent(in) :: rs
        real(dp), intent(out) :: o(31)
        real(dp) :: dg(-1:3), fl
        type(RTGResult) :: rf
        integer :: j
        dg = 1d0
        call compute_Coulomb_focusing_ions(ib, Cv(5), rs%Zmean, rs%Zsigma, 3, dg)
        o(1) = rs%Zmean
        o(2) = rs%Zsigma
        o(3) = merge(1d0, 0d0, rs%discrete)
        o(4) = rs%Gamma
        o(5) = rs%Lambda + rs%Lambda_auto
        do j = 1, ISRF_ND
            if (wdb) then
                if (dabs) then
                    o(5 + j) = dratio(j)
                else
                    o(5 + j) = max(dg(ISRF_DCHARGE(j))*dratio(j), 1d-10)
                end if
            else
                if (dgauss) then
                    o(5 + j) = max(dg(ISRF_DCHARGE(j)), 1d-10)
                else
                    o(5 + j) = Dlg(j)
                end if
            end if
        end do
        fl = 0d0
        if (wdb .and. dabs) fl = fl + 1d0
        if (.not. wdb .and. .not. dgauss) fl = fl + 1d0
        if (wdb .and. atail) fl = fl + 2d0
        o(10:19) = rs%alpha(1:RTG_NRI)
        rf = rs
        if (.not. rs%discrete) call rtgroups_refine_alpha(ib, Cv(13:20), Cv(21:28), Cv(10), Cv(5), Cv(6), Cv(7), &
                                                          Cv(8), Cv(9), Cv(11), rf)
        o(20:29) = rf%alpha(1:RTG_NRI)
        o(30) = rs%Zstar
        o(31) = fl
    end subroutine store_solve
end program lgx_bench
