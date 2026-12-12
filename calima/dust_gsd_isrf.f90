!################################################################
! dust_gsd_isrf: the area-node charge of the GSD bins in cells without local RT photons (NGSD=1; RAMSES process 5).
!
! Such a cell sees only the UV background, the Mathis ISRF scaled to G0 Habing, so the charge at a bin's area node
! a* is read from one compact table per material instead of solved (the user's choice of 2026-12-01; CALIMA_GSD_dev
! studies/charging_nort_20261130, follow-up 2). gsd_isrf_<material>.dat in gsd_tables_dir (pyCALIMA gsd.isrf_table,
! format 1), independent of the bin layout:
!  - radii 4 per decade from 1 nm to 1 um; (log10 T, log10 x) equally spaced, x = n_e/G0;
!  - WDB06isrf's planes on the exact P(Z): <Z>, sigma, ln Gamma_1, lambda_1 (with the autoionisation), ln D_j of the
!    impactor charges -1, 1, 2, 3, and (18 planes) ln alpha_i of the RI_ATOMIC ions;
!  - the ions as one effective H+ of density y n_e (dust_charging's rtgroups_gsd_neff: exact for singly charged
!    ions), at y = 1 everywhere, and at the further y nodes (1/10^0.5, 1/10) in the block log10 T <= 4,
!    log10 x >= -2 (iT T nodes from the first, x nodes from jX + 1).
! A lookup (pyCALIMA gsd.isrf_table.AreaNodeISRF.lookup, the same operations in the same order):
!  1. at each (T, x) corner of the two radii bracketing a*: the y = 1 planes, or in the block those linear in
!     log10 y between the y nodes (y clamped to their range), lambda_1 by its ln where both nodes are positive;
!  2. bilinear in (log10 T, log10 x), clamped to the grid;
!  3. between the radii, linear in ln a: <Z>/a, sigma/a^1/2, lambda_1/a^2 and the ln planes (a* beyond 1 nm-1 um
!     keeps the end radius's values in those forms: labelled);
!  then Gamma = G0 exp(ln Gamma_1), Lambda = n_e T^1/2 lambda_1, D = exp(ln D), alpha = exp(ln alpha).
! The planes are node-shared (shared_tables): (plane, x, T, radius), 8 planes, or 18 with dust_ion_recombination.
! Used by dust_interface's charge_rtgroups for the GSD bins of a cell without local photons (no_local). Empty at
! NGSD=0. gsd_update_test's operation 23 (gsd_isrf_test_op) checks the lookup against the mirror.
!################################################################
module dust_gsd_isrf
#if NGSD > 0
    use amr_parameters, only: dp
    use hydro_parameters, only: ndust
    implicit none
    private

    integer, parameter :: NMAT = 2                     ! 1 graphite, 2 silicate (the radius tables' codes)
    integer, parameter :: NQ_CHARGE = 8, NQ_ALL = 18    ! the planes without and with alpha (dust_charging's ISRF_*)

    type isrf_mat_t
        logical :: loaded = .false.
        integer :: nR = 0, nT = 0, nX = 0, nY = 0, nQ = 0, iT = 0, jX = 0
        real(dp) :: lT0 = 0d0, dlT = 1d0, lT1 = 0d0, lX0 = 0d0, dlX = 1d0, lX1 = 0d0
        real(dp), allocatable :: radii(:), ly(:)
        real(dp), pointer, contiguous :: q(:,:,:,:) => null()    ! (nQ, nX, nT, nR): the y = 1 planes
        real(dp), pointer, contiguous :: qb(:,:,:,:) => null()   ! (nQ, nX - jX, iT, (nY - 1) nR): the block's
    end type isrf_mat_t
    type(isrf_mat_t), dimension(NMAT), target :: tm
    integer, dimension(1:max(ndust,1)) :: bin_mat = 0   ! each dust bin's table (0: none)

    public :: gsd_isrf_init, gsd_isrf_init_bins, gsd_isrf_lookup, gsd_isrf_have, gsd_isrf_mat, gsd_isrf_test_op

contains

    !------------------------------------------------------------
    ! Each dust bin's material mats(ii) (1 graphite, 2 silicate, 0 none) and the tables of those used; nq_want planes
    ! (NQ_CHARGE, or NQ_ALL for the grain-assisted recombination). Stops on a missing file or one with fewer planes.
    !------------------------------------------------------------
    subroutine gsd_isrf_init(myid, mats, nq_want)
        use dust_commons, only: gsd_tables_dir
        use node_shared, only: node_reader, node_bcast_i, node_bcast_r8, node_alloc_r8_4, node_publish
        integer, intent(in) :: myid, nq_want
        integer, dimension(:), intent(in) :: mats
        logical :: used(NMAT)
        character(len=*), parameter :: names(NMAT) = (/'graphite', 'silicate'/)
        character(len=512) :: fname, line
        integer :: m, k, p, i, mm, ib(9), istat, ver, mat, nQf
        integer, parameter :: u = 33
        real(dp), allocatable :: v(:), lT(:), lX(:), y(:)

        bin_mat(1:size(mats)) = mats
        do m = 1, NMAT
            used(m) = any(mats == m)
        end do
        do m = 1, NMAT
            if (.not. used(m) .or. tm(m)%loaded) cycle
            fname = trim(gsd_tables_dir)//'gsd_isrf_'//trim(names(m))//'.dat'
            ib = 0
            if (node_reader()) then
                open(u, file=trim(fname), status='old', action='read', iostat=istat)
                if (istat /= 0) then
                    if (myid == 1) write(*,*) 'CALIMA GSD: cannot open ', trim(fname), ' (the charge without local ', &
                        'photons; pyCALIMA python -m pycalima.gsd.isrf_table)'
                    call clean_stop
                end if
                do
                    read(u, '(A)', err=91, end=91) line
                    if (line(1:1) /= '#') exit
                end do
                read(line, *, err=91, end=91) ib
            end if
            call node_bcast_i(ib, 9)
            ver = ib(1); mat = ib(2); nQf = ib(7)
            if (ver /= 1 .or. mat /= m .or. nQf < nq_want .or. ib(6) /= 3) then
                ! (the lookup's y interpolation takes exactly three y nodes: merged audit CODE B9 b)
                if (myid == 1) write(*,'(A,A,A,4I4,A,I3,A)') ' CALIMA GSD: ', trim(fname), ' has format, material, ', &
                    'planes, y nodes ', ver, mat, nQf, ib(6), '; expected 1, the material, ', nq_want, &
                    ' planes, 3 y nodes (re-export it)'
                call clean_stop
            end if
            associate (tb => tm(m))
            tb%nR = ib(3); tb%nT = ib(4); tb%nX = ib(5); tb%nY = ib(6); tb%nQ = nq_want; tb%iT = ib(8); tb%jX = ib(9)
            allocate(tb%radii(tb%nR), tb%ly(tb%nY), lT(tb%nT), lX(tb%nX), y(tb%nY))
            if (node_reader()) read(u, *, err=91, end=91) tb%radii
            if (node_reader()) read(u, *, err=91, end=91) lT
            if (node_reader()) read(u, *, err=91, end=91) lX
            if (node_reader()) read(u, *, err=91, end=91) y
            call node_bcast_r8(tb%radii, tb%nR)
            call node_bcast_r8(lT, tb%nT)
            call node_bcast_r8(lX, tb%nX)
            call node_bcast_r8(y, tb%nY)
            tb%lT0 = lT(1); tb%lT1 = lT(tb%nT); tb%dlT = lT(2) - lT(1)
            tb%lX0 = lX(1); tb%lX1 = lX(tb%nX); tb%dlX = lX(2) - lX(1)
            tb%ly = log10(y)
            call node_alloc_r8_4(tb%q, tb%nQ, tb%nX, tb%nT, tb%nR)
            call node_alloc_r8_4(tb%qb, tb%nQ, tb%nX - tb%jX, tb%iT, max((tb%nY - 1)*tb%nR, 1))
            if (node_reader()) then
                allocate(v(tb%nX))
                do k = 1, tb%nR
                    do p = 1, nQf
                        do i = 1, tb%nT
                            read(u, *, err=91, end=91) v
                            if (p <= tb%nQ) tb%q(p, :, i, k) = v
                        end do
                    end do
                    do mm = 1, tb%nY - 1
                        do p = 1, nQf
                            do i = 1, tb%iT
                                read(u, *, err=91, end=91) v(1:tb%nX - tb%jX)
                                if (p <= tb%nQ) tb%qb(p, :, i, (k - 1)*(tb%nY - 1) + mm) = v(1:tb%nX - tb%jX)
                            end do
                        end do
                    end do
                end do
                deallocate(v)
                close(u)
            end if
            tb%loaded = .true.
            if (myid == 1) write(*,'(A,A,A,I3,A,I4,A,I4,A,I2,A,I3,A)') ' CALIMA GSD: the charge without local photons: ', &
                trim(names(m)), ',', tb%nR, ' radii,', tb%nT, ' x', tb%nX, ' (T, x),', tb%nY, ' y nodes,', tb%nQ, ' planes'
            end associate
            deallocate(lT, lX, y)
        end do
        call node_publish()
        return
91      write(*,*) 'CALIMA GSD: cannot read ', trim(fname), ' (truncated or malformed: merged audit CODE B9 c)'
        call clean_stop
    end subroutine gsd_isrf_init

    !------------------------------------------------------------
    ! charging_model = 'WDB06isrf' (no radius tables): each bin's material from its composition, graphite for the
    ! carbon-only bins and silicate for the others (the mirror's charging.charging_material: labelled), then
    ! gsd_isrf_init
    !------------------------------------------------------------
    subroutine gsd_isrf_init_bins(myid, nq_want)
        use dust_commons, only: dustbins_props
        integer, intent(in) :: myid, nq_want
        integer, dimension(1:max(ndust,1)) :: mats
        integer :: ii
        mats = 0
        do ii = 1, ndust
            mats(ii) = 2
            if (dustbins_props(ii)%nelements == 1) then
                if (dustbins_props(ii)%el_index(1) == 6) mats(ii) = 1
            end if
        end do
        call gsd_isrf_init(myid, mats(1:max(ndust,1)), nq_want)
    end subroutine gsd_isrf_init_bins

    integer function gsd_isrf_mat(ii)
        integer, intent(in) :: ii
        gsd_isrf_mat = bin_mat(ii)
    end function gsd_isrf_mat

    logical function gsd_isrf_have(mat)
        integer, intent(in) :: mat
        gsd_isrf_have = .false.
        if (mat >= 1 .and. mat <= NMAT) gsd_isrf_have = tm(mat)%loaded
    end function gsd_isrf_have

    !------------------------------------------------------------
    ! The lookup (module doc) for material mat at radius a [cm], background G0 [Habing], T [K], n_e and the effective
    ! ion density n_eff [cm^-3]: <Z>, sigma, Gamma, Lambda [erg/s per grain], the Coulomb factors D(-1, 1, 2, 3) and,
    ! if present (the tables read with alpha), alpha(1:10) [cm^3/s per grain].
    !------------------------------------------------------------
    subroutine gsd_isrf_lookup(mat, a, G0, T, ne, n_eff, Zmean, Zsigma, Gamma, Lambda, D, alpha)
        integer, intent(in) :: mat
        real(dp), intent(in) :: a, G0, T, ne, n_eff
        real(dp), intent(out) :: Zmean, Zsigma, Gamma, Lambda, D(4)
        real(dp), intent(out), optional :: alpha(NQ_ALL - NQ_CHARGE)
        real(dp) :: lt, lx, ly, fi, fj, u, v, w, q0(NQ_ALL), q1(NQ_ALL), c(NQ_ALL)
        integer :: i, j, k, n
        associate (tb => tm(mat))
        n = tb%nQ
        lt = min(max(log10(T), tb%lT0), tb%lT1)
        lx = min(max(log10(max(ne, 1d-300) / max(G0, 1d-300)), tb%lX0), tb%lX1)
        ly = log10(max(n_eff, 1d-300) / max(ne, 1d-300))
        fi = (lt - tb%lT0) / tb%dlT
        fj = (lx - tb%lX0) / tb%dlX
        i = min(int(fi), tb%nT - 2)
        j = min(int(fj), tb%nX - 2)
        u = fi - dble(i)
        v = fj - dble(j)
        i = i + 1
        j = j + 1
        k = max(1, min(count(tb%radii <= a), tb%nR - 1))
        w = min(max(log(a / tb%radii(k)) / log(tb%radii(k + 1) / tb%radii(k)), 0d0), 1d0)
        call planes(k, q0)
        call planes(k + 1, q1)
        c(1:n) = (1d0 - w)*q0(1:n) + w*q1(1:n)
        c(1) = ((1d0 - w)*q0(1)/tb%radii(k) + w*q1(1)/tb%radii(k + 1))*a
        c(2) = ((1d0 - w)*q0(2)/tb%radii(k)**0.5d0 + w*q1(2)/tb%radii(k + 1)**0.5d0)*a**0.5d0
        c(4) = ((1d0 - w)*q0(4)/tb%radii(k)**2 + w*q1(4)/tb%radii(k + 1)**2)*a**2
        Zmean = c(1)
        Zsigma = c(2)
        Gamma = G0 * exp(c(3))
        Lambda = ne * sqrt(T) * c(4)
        D = exp(c(5:8))
        if (present(alpha)) then
            alpha = 0d0
            if (n == NQ_ALL) alpha = exp(c(NQ_CHARGE + 1:NQ_ALL))
        end if
        end associate
    contains
        subroutine planes(kr, out)
            ! steps 1-2 on radius kr
            integer, intent(in) :: kr
            real(dp), intent(out) :: out(NQ_ALL)
            real(dp), dimension(NQ_ALL) :: c00, c10, c01, c11
            call corner(kr, i, j, c00)
            call corner(kr, i + 1, j, c10)
            call corner(kr, i, j + 1, c01)
            call corner(kr, i + 1, j + 1, c11)
            out(1:n) = (1d0 - u)*(1d0 - v)*c00(1:n) + u*(1d0 - v)*c10(1:n) + (1d0 - u)*v*c01(1:n) + u*v*c11(1:n)
        end subroutine planes
        subroutine corner(kr, ic, jc, out)
            ! step 1: radius kr at node (ic, jc)
            integer, intent(in) :: kr, ic, jc
            real(dp), intent(out) :: out(NQ_ALL)
            real(dp) :: yl, wy, lo(NQ_ALL), hi(NQ_ALL)
            integer :: mm
            associate (tb => tm(mat))
            out(1:n) = tb%q(1:n, jc, ic, kr)
            if (ic > tb%iT .or. jc <= tb%jX) return
            yl = min(max(ly, tb%ly(tb%nY)), tb%ly(1))
            mm = merge(1, 2, yl >= tb%ly(2))
            if (mm == 1) then
                lo(1:n) = out(1:n)
            else
                lo(1:n) = tb%qb(1:n, jc - tb%jX, ic, (kr - 1)*(tb%nY - 1) + 1)
            end if
            hi(1:n) = tb%qb(1:n, jc - tb%jX, ic, (kr - 1)*(tb%nY - 1) + mm)
            wy = (yl - tb%ly(mm)) / (tb%ly(mm + 1) - tb%ly(mm))
            out(1:n) = (1d0 - wy)*lo(1:n) + wy*hi(1:n)
            if (lo(4) > 0d0 .and. hi(4) > 0d0) out(4) = exp((1d0 - wy)*log(lo(4)) + wy*log(hi(4)))
            end associate
        end subroutine corner
    end subroutine gsd_isrf_lookup

    !------------------------------------------------------------
    ! gsd_update_test's operation 23: a line '23 nset', then nset lines 'material a G0 T n_e n_eff' -> per line <Z>,
    ! sigma, Gamma, Lambda, D(1:4), alpha(1:10) (0 without the alpha planes); then the lookups' cost, every state
    ! looked up NREP times with and without alpha, to stdout ('GSD isrf cost', ns per lookup)
    !------------------------------------------------------------
    subroutine gsd_isrf_test_op(uin, uout)
        integer, intent(in) :: uin, uout
        integer, parameter :: NREP = 50
        integer :: nset, s, mat(1:100000), op, rep
        integer(kind=8) :: c0, c1, c2, rate
        real(dp), dimension(1:100000) :: a, G0, T, ne, n_eff
        real(dp) :: Zm, Zs, G, L, D(4), al(NQ_ALL - NQ_CHARGE), acc
        read(uin, *) op, nset
        nset = min(nset, 100000)
        do s = 1, nset
            read(uin, *) mat(s), a(s), G0(s), T(s), ne(s), n_eff(s)
            call gsd_isrf_lookup(mat(s), a(s), G0(s), T(s), ne(s), n_eff(s), Zm, Zs, G, L, D, al)
            write(uout, '(*(ES25.16E3))') Zm, Zs, G, L, D, al
        end do
        acc = 0d0
        call system_clock(c0, rate)
        do rep = 1, NREP
            do s = 1, nset
                call gsd_isrf_lookup(mat(s), a(s), G0(s), T(s), ne(s), n_eff(s), Zm, Zs, G, L, D)
                acc = acc + Zm
            end do
        end do
        call system_clock(c1)
        do rep = 1, NREP
            do s = 1, nset
                call gsd_isrf_lookup(mat(s), a(s), G0(s), T(s), ne(s), n_eff(s), Zm, Zs, G, L, D, al)
                acc = acc + al(1)
            end do
        end do
        call system_clock(c2)
        write(*,'(A,I8,A,2F10.2,A,ES10.2)') ' GSD isrf cost: ', nset, ' states, ns per lookup (charge, with alpha)', &
            1d9*dble(c1 - c0)/dble(rate)/dble(NREP*nset), 1d9*dble(c2 - c1)/dble(rate)/dble(NREP*nset), ' sum', acc
    end subroutine gsd_isrf_test_op
#endif
end module dust_gsd_isrf
