! lgx_scan: the continuity of the WDB06rt / LG5 charge closures along paths in T and in the radiation, on the cell
! states of a dump (as lgx_bench; tests/dust_charge/README.md). For nsc cells of the dump and each bin that is wide
! (not discrete) at the cell's state: NPT cold solves with T x exp(x), then with every group's photon density x
! exp(x), x in [-XMAX, XMAX]. Per scan, the largest jump of each output along the path:
! max_i |d_i - (d_{i-1} + d_{i+1})/2| with d_i = f_{i+1} - f_i (~0 for a smooth f sampled finely); <Z> in charges,
! the others in ln (Gamma, Lambda+auto, D(-1), D(+1), alpha(H+)).
!   lgx_scan <bins file> <tables dir> <dump.bin> <out.txt> [nsc = 40] [mode = 0: WDB06rt, 1: LG5]
! out: one line per scan: cell bin var(1 T, 2 radiation) Zmean0 sigma0 jumpZ jumpG jumpL jumpDm1 jumpDp1 jumpA
program lgx_scan
    use amr_commons, only: dp, myid
    use dust_commons, only: ndust, dust_tables_dir, charging_table_label, dustbins_props, coulomb_jmax
    use dust_charging, only: init_dust_charging_rtgroups, rtgroups_solve_bin, RTGState, RTGResult, &
                             RTG_ALPHA_GAUSS, ISRF_ND, ISRF_DCHARGE, compute_Coulomb_focusing_ions, rtgroups_solve_lg
    implicit none
    integer, parameter :: NR = 68, NPT = 501, NQ = 6
    real(dp), parameter :: XMAX = 0.25d0
    real(dp), parameter :: L0(8) = (/0.1d0, 1.0d0, 5.6d0, 11.2d0, 13.6d0, 15.2d0, 24.59d0, 54.42d0/)
    real(dp), parameter :: L1(8) = (/1.0d0, 5.6d0, 11.2d0, 13.6d0, 15.2d0, 24.59d0, 54.42d0, 500.0d0/)
    character(len=512) :: fbins, tdir, fdump, fout, arg
    character(len=40) :: lab
    integer :: ii, mat(ndust), u, uo, nsc, k, m, n, mode, i, iv, kk, j, cnt
    integer(kind=8) :: nbytes
    real(dp) :: a(ndust), z0, z1, x, f(NQ, NPT), jmp(NQ), d0, d1, dm, Cs(NR), zg
    real(dp), allocatable :: R(:,:), C(:,:)
    type(RTGResult) :: rr
    real(dp) :: dcl_s(ISRF_ND)       ! the last solve's Coulomb factors (ratio or absolute) and which
    logical :: abs_s
    myid = 1
    call get_command_argument(1, fbins); call get_command_argument(2, tdir)
    call get_command_argument(3, fdump); call get_command_argument(4, fout)
    nsc = 40; mode = 0
    call get_command_argument(5, arg); if (len_trim(arg) > 0) read(arg, *) nsc
    call get_command_argument(6, arg); if (len_trim(arg) > 0) read(arg, *) mode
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
    m = count(R(1, :) == 0d0 .and. nint(R(2, :)) == 1)
    nsc = min(nsc, m)
    allocate(C(NR, nsc))
    cnt = 0; kk = 0
    do k = 1, n
        if (R(1, k) == 0d0 .and. nint(R(2, k)) == 1) then
            cnt = cnt + 1
            if ((int(cnt - 1, 8) * nsc) / m >= kk .and. kk < nsc) then
                kk = kk + 1
                C(:, kk) = R(:, k)
            end if
        end if
    end do
    nsc = kk
    open(newunit=uo, file=trim(fout), status='replace')
    do k = 1, nsc
        do ii = 1, ndust
            call solve(C(:, k), 0d0, rr)
            if (rr%discrete) cycle
            z0 = rr%Zmean; z1 = rr%Zsigma
            do iv = 1, 2
                zg = 0d0
                do i = 1, NPT
                    x = -XMAX + 2d0*XMAX*dble(i - 1)/dble(NPT - 1)
                    Cs = C(:, k)
                    if (iv == 1) then
                        Cs(5) = C(5, k)*exp(x)
                    else
                        Cs(13:20) = C(13:20, k)*exp(x)
                    end if
                    call solve(Cs, zg, rr)
                    zg = rr%Zstar
                    f(1, i) = rr%Zmean
                    f(2, i) = log(max(rr%Gamma, 1d-300))
                    f(3, i) = log(max(rr%Lambda + rr%Lambda_auto, 1d-300))
                    f(4:5, i) = log(max(dcoul(Cs, rr), 1d-300))
                    f(6, i) = log(max(rr%alpha(1), 1d-300))
                end do
                jmp = 0d0
                do j = 1, NQ
                    do i = 2, NPT - 2
                        d0 = f(j, i) - f(j, i - 1); d1 = f(j, i + 1) - f(j, i); dm = f(j, i + 2) - f(j, i + 1)
                        jmp(j) = max(jmp(j), abs(d1 - 0.5d0*(d0 + dm)))
                    end do
                end do
                write(uo, '(3I5, 8ES12.4)') k, ii, iv, z0, z1, jmp
            end do
        end do
    end do
    close(uo)
contains
    subroutine solve(Cv, zguess, r)
        real(dp), intent(in) :: Cv(NR), zguess
        type(RTGResult), intent(out) :: r
        type(RTGState) :: st
        real(dp) :: dr(ISRF_ND), Dcl(ISRF_ND)
        logical :: da, dgs
        st = RTGState()
        if (mode == 0) then
            call rtgroups_solve_bin(ii, Cv(13:20), Cv(21:28), Cv(10), Cv(5), Cv(6), Cv(7), Cv(8), Cv(9), Cv(11), &
                                    zguess, st, 1d-5, RTG_ALPHA_GAUSS, r, cratio=dr, dabs=da)
            dcl_s = dr; abs_s = da
        else
            call rtgroups_solve_lg(ii, Cv(13:20), Cv(21:28), Cv(10), Cv(5), Cv(6), Cv(7), Cv(8), Cv(9), Cv(11), &
                                   zguess, 1d-5, RTG_ALPHA_GAUSS, r, Dcl, dgs, with_D=.true.)
            dcl_s = Dcl; abs_s = .not. dgs
            if (dgs) dcl_s = 1d0
        end if
    end subroutine solve
    function dcoul(Cv, r) result(dd)
        ! D(-1), D(+1) as dust_interface builds them: the Gaussian factors x the ratio, or the absolute factors
        real(dp), intent(in) :: Cv(NR)
        type(RTGResult), intent(in) :: r
        real(dp) :: dd(2), dg(-1:3)
        call compute_Coulomb_focusing_ions(ii, Cv(5), r%Zmean, r%Zsigma, 3, dg)
        if (abs_s) then
            dd(1) = dcl_s(1); dd(2) = dcl_s(2)
        else
            dd(1) = dg(ISRF_DCHARGE(1))*dcl_s(1); dd(2) = dg(ISRF_DCHARGE(2))*dcl_s(2)
        end if
    end function dcoul
end program lgx_scan
