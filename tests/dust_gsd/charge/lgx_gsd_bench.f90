! lgx_gsd_bench: the NGSD=1 area-node charge (RAMSES process 5): tests/dust_charge/lgx_bench's solves of every dust
! bin on the cell states of a dump, each bin a GSD bin charged at a given area node a* on blended radius tables
! (dust_charging's GSD section), or (staging = 1) an ordinary bin on one radius table. The L2 parity of the blended
! charge with the mirror (pyCALIMA rt_group_charging.GroupChargingTable(gsd.charging.blend_table(lo, hi, a*))) and
! the cost probe of DESIGN.md section 6 (CALIMA_GSD_dev studies/ramses_p5_20261130).
!   lgx_gsd_bench <bins file> <tables dir> <dump.bin> <out.bin> [ncell = 3000] [mode = 0] [nrep = 1] [wants = 1]
!                 [staging = 0] [gh3 = 1]
! bins file: one line per dust bin: a label, the material (bins of one material in a row share the cold-start guess),
!   a* [cm], the number of radius tables n, then their n file names in the tables dir, in increasing radius. With
!   staging = 1, the bin is an ordinary bin on its first table (rtgroups_gsd_as_bin), solved at that table's radius.
! Modes 0 (WDB06rt, rtgroups_solve_bin) and 1 (LG5, rtgroups_solve_lg) as lgx_bench's: every bin cold, the guess the
! previous bin of the same material's Z* scaled by the size ratio, alpha and the Coulomb factors wanted (wants = 1);
! the Gaussian Coulomb factors at a* (the bin's asize set to it). A GSD bin's node set-up (rtgroups_gsd_node) is part
! of each timed solve. gh3 = 1: a wide P(Z)'s Gamma, Lambda by the 3-point Gauss-Hermite average (gsd_charge_gh3, the
! NGSD=1 default; GSD bins only), 0: at <Z>. Output: lgx_bench's 32 doubles per cell and bin.
! Build: as lgx_bench (tests/dust_charge/README.md), against an NGSD=1 build with NDUST = the number of bins.
program lgx_gsd_bench
    use amr_commons, only: dp, myid
    use dust_commons, only: ndust, dustbins_props, coulomb_jmax, gsd_charge_gh3
    use dust_charging, only: rtgroups_solve_bin, rtgroups_refine_alpha, RTGState, RTGResult, RTG_ALPHA_GAUSS, &
                             RTG_ALPHA_NONE, RTG_NRI, ISRF_ND, ISRF_DCHARGE, compute_Coulomb_focusing_ions, &
                             rtgroups_solve_lg, CHK_NR, rtgroups_gsd_read, rtgroups_gsd_bins, rtgroups_gsd_node, &
                             rtgroups_gsd_as_bin, rtgroups_gsd_radius, rtgroups_lg_fits
    implicit none
    integer, parameter :: NR = CHK_NR, NOUT = 32, NFMAX = 64
    real(dp), parameter :: L0(8) = (/0.1d0, 1.0d0, 5.6d0, 11.2d0, 13.6d0, 15.2d0, 24.59d0, 54.42d0/)
    real(dp), parameter :: L1(8) = (/1.0d0, 5.6d0, 11.2d0, 13.6d0, 15.2d0, 24.59d0, 54.42d0, 500.0d0/)
    character(len=512) :: fbins, tdir, fdump, fout, arg
    character(len=512), allocatable :: files(:)
    character(len=512) :: fl(NFMAX)
    character(len=40) :: lab
    integer :: ii, mat(ndust), u, ncell, k, m, rep, n, iprev, mode, nrep, irep, wants, am, staging, nf, j, ntot, gh3
    integer :: r1(ndust), nrt(ndust), ib(ndust)
    integer(kind=8) :: nbytes, t0, t1, tb
    real(dp) :: a(ndust), dr(ISRF_ND), zg, Dcl(ISRF_ND)
    logical :: da, dgs
    real(dp), allocatable :: R(:,:), C(:,:), O(:,:,:)
    type(RTGState) :: st
    type(RTGResult) :: rr
    myid = 1
    call get_command_argument(1, fbins)
    call get_command_argument(2, tdir)
    call get_command_argument(3, fdump)
    call get_command_argument(4, fout)
    ncell = 3000
    mode = 0
    nrep = 1
    wants = 1
    staging = 0
    call get_command_argument(5, arg)
    if (len_trim(arg) > 0) read(arg, *) ncell
    call get_command_argument(6, arg)
    if (len_trim(arg) > 0) read(arg, *) mode
    call get_command_argument(7, arg)
    if (len_trim(arg) > 0) read(arg, *) nrep
    call get_command_argument(8, arg)
    if (len_trim(arg) > 0) read(arg, *) wants
    call get_command_argument(9, arg)
    if (len_trim(arg) > 0) read(arg, *) staging
    gh3 = 1
    call get_command_argument(10, arg)
    if (len_trim(arg) > 0) read(arg, *) gh3
    gsd_charge_gh3 = gh3 == 1
    am = RTG_ALPHA_GAUSS
    if (wants == 0) am = RTG_ALPHA_NONE
    ! the bins and their radius tables
    allocate(files(NFMAX*ndust))
    ntot = 0
    open(newunit=u, file=trim(fbins), status='old')
    do ii = 1, ndust
        read(u, *) lab, mat(ii), a(ii), nf, fl(1:nf)
        r1(ii) = ntot + 1
        nrt(ii) = nf
        do j = 1, nf
            files(ntot + j) = trim(tdir)//'/'//trim(fl(j))
        end do
        ntot = ntot + nf
        ib(ii) = ii
    end do
    close(u)
    coulomb_jmax = 3
    call rtgroups_gsd_read(ntot, files(1:ntot), L0, L1, 8)
    if (staging == 1) then
        do ii = 1, ndust
            call rtgroups_gsd_as_bin(ii, r1(ii))
            a(ii) = rtgroups_gsd_radius(r1(ii))
        end do
    else
        call rtgroups_gsd_bins(ndust, ib, r1, nrt)
    end if
    do ii = 1, ndust
        dustbins_props(ii)%asize_cm = a(ii)     ! the Gaussian Coulomb factors at a*
    end do
    open(newunit=u, file=trim(fdump), access='stream', form='unformatted', status='old', action='read')
    inquire(unit=u, size=nbytes)
    n = int(nbytes / (8_8 * NR))
    allocate(R(NR, n))
    read(u) R
    close(u)
    ! the cell states: bin 1's full-solve records, evenly spread (lgx_bench)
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
                dr = 1d0
                da = .false.
                Dcl = 1d0
                dgs = .false.
                call system_clock(t0)
                if (staging == 0) call rtgroups_gsd_node(ii, a(ii))
                if (mode == 0 .or. .not. rtgroups_lg_fits(ii)) then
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
                call store_solve(ii, C(:, k), mode == 0 .or. .not. rtgroups_lg_fits(ii), rr, dr, da, Dcl, dgs, &
                                 st%atail, O(1:31, ii, k))
            end do
        end do
    end do
    open(newunit=u, file=trim(fout), access='stream', form='unformatted', status='replace', action='write')
    write(u) O
    close(u)
    write(*, '(A,I6,A,I3,A,I2,A,I2)') ' lgx_gsd_bench: ', ncell, ' cells x ', ndust, ' bins, mode ', mode, &
        ', staging ', staging
contains
    subroutine store_solve(ibin, Cv, wdb, rs, dratio, dabs, Dlg, dgauss, atail, o)
        ! lgx_bench's store_solve: outputs 1-31 of a solve (rs) of bin ibin at the state Cv
        integer, intent(in) :: ibin
        real(dp), intent(in) :: Cv(NR), dratio(ISRF_ND), Dlg(ISRF_ND)
        logical, intent(in) :: wdb, dabs, dgauss, atail
        type(RTGResult), intent(in) :: rs
        real(dp), intent(out) :: o(31)
        real(dp) :: dg(-1:3), fl
        type(RTGResult) :: rf
        integer :: jj
        dg = 1d0
        call compute_Coulomb_focusing_ions(ibin, Cv(5), rs%Zmean, rs%Zsigma, 3, dg)
        o(1) = rs%Zmean
        o(2) = rs%Zsigma
        o(3) = merge(1d0, 0d0, rs%discrete)
        o(4) = rs%Gamma
        o(5) = rs%Lambda + rs%Lambda_auto
        do jj = 1, ISRF_ND
            if (wdb) then
                if (dabs) then
                    o(5 + jj) = dratio(jj)
                else
                    o(5 + jj) = max(dg(ISRF_DCHARGE(jj))*dratio(jj), 1d-10)
                end if
            else
                if (dgauss) then
                    o(5 + jj) = max(dg(ISRF_DCHARGE(jj)), 1d-10)
                else
                    o(5 + jj) = Dlg(jj)
                end if
            end if
        end do
        fl = 0d0
        if (wdb .and. dabs) fl = fl + 1d0
        if (.not. wdb .and. .not. dgauss) fl = fl + 1d0
        if (wdb .and. atail) fl = fl + 2d0
        o(10:19) = rs%alpha(1:RTG_NRI)
        rf = rs
        if (.not. rs%discrete) call rtgroups_refine_alpha(ibin, Cv(13:20), Cv(21:28), Cv(10), Cv(5), Cv(6), Cv(7), &
                                                          Cv(8), Cv(9), Cv(11), rf)
        o(20:29) = rf%alpha(1:RTG_NRI)
        o(30) = rs%Zstar
        o(31) = fl
    end subroutine store_solve
end program lgx_gsd_bench
