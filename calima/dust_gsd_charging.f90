!################################################################
! dust_gsd_charging: the GSD chains' grain charge at the area nodes (NGSD=1; RAMSES process 5).
!
! Each grain bin of a chain is charged once per RTZ substep, at its area node a* = int a^3 dN / int a^2 dN, the
! closure's pieces' radius moments; a rate per grain that scales with the grain's area, summed over the bin, is then
! w times its value at a*, w = int a^2 dN / a*^2 (exact for rates proportional to a^2 and to a^3; the one-point Gauss
! rule of the measure a^2 dN). The charge at a* is dust_charging's WDB06rt solve (or LG5) on the chain's radius
! tables blended at a* (dust_charging's GSD section).
!
! The radius tables (gsd_tables_dir; pyCALIMA gsd.export_ramses): gsd_charging_Chain_NN_Rjj.dat, j = 00, 01, ...,
! for chain NN in the run's order (dust_gsd_update), WDB06rt tables of the chain's radii in increasing order, the
! bins' edges among them (neighbouring bins share theirs). gsd_charge_init reads every chain's and checks them: the
! first and last radius the chain's edges, each bin edge a radius (1e-7: the bins' masses carry constants.f90's
! 8-digit pi, the tables pyCALIMA's), at least two radii per bin; the
! chain's material (the tables' code, 1 graphite or 2 silicate) one for all its radii.
!
! Mirror: pyCALIMA gsd.closures.area_node (a*, w), gsd.charging.AreaNodeCharging (the tables, the blend at a*).
! Empty at NGSD=0. gsd_update_test's operations 15-23 (gsd_charge_test_op, through dust_gsd_update's gsd_test_op):
!   15                                 -> per bin: a*, w, the area pi w a*^2
!   16 nfile; nfile lines, one radius table each; the radii per bin (nb)   -> per bin: dust_charging's node set-up at
!                                         a* (rtgroups_gsd_info: the bracket, w_ln, cl, ch, W, Zmin, Zmax, the
!                                         sticking, Zth, the edges); the tables' first bin is the case's first bin
!   17 nset; per set a line T n_e n(H+) n(He+) n(He++) c_red G0_bg, a line N_g(1:8), a line egy(1:8)
!                                      -> per set and bin (after an op 16 of the case's chain), the charge at a*,
!                                         cold (no guess), d ln T 0, no alpha, the Coulomb factors: LG5 (its own,
!                                         or the full solve on bins of fewer than 5 charges) and the full WDB06rt
!                                         solve: <Z>, sigma, Gamma, Lambda + auto, Z*, discrete, D(-1, 1, 2, 3)
!                                         as the solve gives them (LG5's or cratio), the D flag (1: absolute)
!   19 nset; op 17's cell sets              -> per set and bin, the Coulomb-explosion rate at a* (S_max 1e10, its own
!                                         solve): k, Z*, sigma, Z_c, the window's lowest charge, ln P(Z_c - 1), Up, 1;
!                                         then per bin, after its full solve at a*, at each of its radius tables: the
!                                         radius, then as above
!   22 nset; per set op 17's lines and a line 'zt nrep' -> per set and bin (after an op 16), the precool's solve at a*
!                                         (LG5, or the full solve where it does not fit; no alpha): for 'exact' and
!                                         'model' (dust_charging's rtgroups_gsd_pz) a line 'lo n D_1 .. D_zt us' (us:
!                                         microseconds of the P(Z) and the D_z, nrep repeats), a line P(1:n), and a
!                                         line 'k D_1 .. D_zt' as the run takes them: k 1, the P(Z) within GSD_NPZ
!                                         charges; k 2, wider, staging's Gaussian at the solve's <Z>, sigma
!   23 nset; per line 'material a G0 T n_e n_eff'  -> the charge without local photons (dust_gsd_isrf_test_op)
!
! The growth law's Coulomb factors (gsd_charge_focus, RAMSES process 3b): D_z,b = sum_Z P(Z) J~(Z, z; a*_b, T) over
! the precool's record of P(Z) at bin b's area node (dust_charging's rtgroups_gsd_pz, the solve's T), for the stages
! z = 1 .. zt; a stage z >= 2 is dropped (D = 0) where, for every formula element, x_z J~(Z_lo, z) <= 1e-13 (x_0 +
! x_1 D_1), Z_lo the lowest charge of P(Z) (J~ is largest there): the omitted part of coul_e is below 1e-13. A bin
! without a P(Z) takes staging's Gaussian WD99 factors at a* at the solve's <Z>, sigma (labelled, counted in
! dust_commons' gsd_focus_ngauss, printed by print_dust_log): the compact no-photon table (WDB06isrf), or a P(Z) wider
! than dustbin_types' GSD_NPZ = 1024 charges (sigma above about 69; also counted in gsd_focus_nwide). The mirror's
! cell operator applies the same cap (pyCALIMA gsd.charging.NPZ_CAP); op 22's third line per option gives D_z as the
! run takes them.
!################################################################
module dust_gsd_charging
#if NGSD > 0
    use amr_parameters, only: dp
    use hydro_parameters, only: ndust
    use dust_gsd_pieces, only: gsd_chain_t, gsd_pieces_t, GSD_KP, GSD_NBMAX, gsd_pieces, gsd_ip, gsd_cbrt, &
        & gsd_area_nodes
    implicit none
    private

    integer, parameter :: GSD_NRMAX = 4096              ! radius tables of all the chains
    real(dp), parameter :: GSD_EDGE_TOL = 1d-7          ! a bin edge against its radius table

    ! every chain's radius tables in dust_charging's rtr: chain ic's are rtr(tab1(ic) .. tab1(ic) + ntab(ic) - 1)
    integer, dimension(1:max(ndust,1)) :: tab1 = 0, ntab = 0

    public :: gsd_charge_init, gsd_area_nodes, gsd_charge_test_op, gsd_charge_focus

contains

    !------------------------------------------------------------
    ! The radius tables of every chain (rt_init, in place of init_dust_charging_rtgroups with NGSD=1): read into
    ! dust_charging, and the chains' dust bins made GSD bins over the radii inside them. Stops on a missing table or
    ! one that does not fit its chain.
    !------------------------------------------------------------
    subroutine gsd_charge_init(myid, groupL0, groupL1, nGroups)
        use dust_commons, only: gsd_tables_dir, dust_ion_recombination
        use dust_gsd_update, only: gsd_nchain, gsd_chain_of
        use dust_charging, only: rtgroups_gsd_read, rtgroups_gsd_bins, rtgroups_gsd_radius, rtgroups_gsd_material
        use dust_gsd_isrf, only: gsd_isrf_init
        integer, intent(in) :: myid, nGroups
        real(dp), intent(in) :: groupL0(nGroups), groupL1(nGroups)
        character(len=512), allocatable :: files(:)
        character(len=512) :: fname
        integer :: ic, j, n, i, d1, nb, k, ir
        integer, dimension(1:max(ndust,1)) :: ib, r1, nr
        type(gsd_chain_t) :: ch
        real(dp) :: a
        logical :: ex
        real(dp), allocatable :: rad(:)
        integer, dimension(1:max(ndust,1)) :: mats

        allocate(files(GSD_NRMAX))
        n = 0
        do ic = 1, gsd_nchain
            tab1(ic) = n + 1
            ntab(ic) = 0
            do j = 0, 99
                write(fname, '(A,A,I2.2,A,I2.2,A)') trim(gsd_tables_dir), 'gsd_charging_Chain_', ic, '_R', j, '.dat'
                inquire(file=trim(fname), exist=ex)
                if (.not. ex) exit
                if (n >= GSD_NRMAX) then
                    if (myid == 1) write(*,*) 'CALIMA GSD: more than ', GSD_NRMAX, ' radius tables'
                    call clean_stop()
                end if
                n = n + 1
                files(n) = fname
                ntab(ic) = ntab(ic) + 1
            end do
            if (ntab(ic) < 2) then
                if (myid == 1) write(*,'(A,I3,A,A)') ' CALIMA GSD: chain', ic, ' has fewer than 2 radius tables '// &
                    & 'gsd_charging_Chain_NN_Rjj.dat in ', trim(gsd_tables_dir)
                call clean_stop()
            end if
        end do
        call rtgroups_gsd_read(n, files(1:n), groupL0, groupL1, nGroups)
        ! each bin: the radii from its lower edge to its upper one
        k = 0
        do ic = 1, gsd_nchain
            call gsd_chain_of(ic, ch, d1)
            nb = ch%nb
            allocate(rad(ntab(ic)))
            do j = 1, ntab(ic)
                rad(j) = rtgroups_gsd_radius(tab1(ic) + j - 1)
            end do
            ir = 1
            do i = 1, nb
                if (abs(rad(ir)/ch%a_e(i-1) - 1d0) > GSD_EDGE_TOL) call misfit(ic, i, ch%a_e(i-1))
                n = 1
                do while (ir + n <= ntab(ic))
                    if (rad(ir + n) > ch%a_e(i)*(1d0 + GSD_EDGE_TOL)) exit
                    n = n + 1
                end do
                a = rad(ir + n - 1)
                if (n < 2 .or. abs(a/ch%a_e(i) - 1d0) > GSD_EDGE_TOL) call misfit(ic, i, ch%a_e(i))
                k = k + 1
                ib(k) = d1 + i - 1
                r1(k) = tab1(ic) + ir - 1
                nr(k) = n
                ir = ir + n - 1                 ! the upper edge is the next bin's lower one
            end do
            if (ir /= ntab(ic)) call misfit(ic, nb, ch%a_e(nb))
            deallocate(rad)
        end do
        call rtgroups_gsd_bins(k, ib(1:k), r1(1:k), nr(1:k))
        ! the charge without local photons (dust_gsd_isrf): the tables of the chains' materials, with the alpha planes
        ! for the grain-assisted recombination
        mats = 0
        do i = 1, k
            mats(ib(i)) = rtgroups_gsd_material(ib(i))
        end do
        call gsd_isrf_init(myid, mats, merge(18, 8, dust_ion_recombination))
        if (myid == 1) then
            write(*,'(A,I3,A)') ' CALIMA GSD: area-node charging (WDB06rt on blended radius tables) of', k, ' bins'
            j = 0
            do ic = 1, gsd_nchain
                call gsd_chain_of(ic, ch, d1)
                write(*,'(A,I3,A,I4,A,*(I3))') '   chain', ic, ':', ntab(ic), ' radius tables; radii per bin', &
                    & nr(j + 1:j + ch%nb)
                j = j + ch%nb
            end do
        end if
    contains
        subroutine misfit(jc, ibin, edge)
            integer, intent(in) :: jc, ibin
            real(dp), intent(in) :: edge
            if (myid == 1) write(*,'(A,I3,A,I3,A,ES22.14,A)') ' CALIMA GSD: the radius tables of chain', jc, &
                & ' do not fit bin', ibin, ' (edge', edge, ' cm): each bin edge must be a radius, >= 2 per bin'
            call clean_stop()
        end subroutine misfit
    end subroutine gsd_charge_init


    !------------------------------------------------------------
    ! The Coulomb factors D(1:nb, 0:zt) (D(:,0) = 1) of the chain whose first dust bin is d1 (module doc), from the
    ! precool's record of its bins (kind, lo, npz, pz, Tpz, zm, zs, astar: dustbin_types' gsd_pz_*, gsd_astar) and the
    ! stage fractions x(1:n_elements, 0:) of its formula elements iel(1:nf). charged false: a bin has no charge yet
    ! (D None: neutral grains).
    !------------------------------------------------------------
    subroutine gsd_charge_focus(d1, nb, nf, iel, x, zt, kind, lo, npz, pz, Tpz, zm, zs, astar, D, charged)
        use dust_commons, only: gsd_focus_ngauss
        use dust_charging, only: rtgroups_gsd_dz, rtgroups_gsd_jtilde, compute_Coulomb_focusing_ions
        integer, intent(in) :: d1, nb, nf, zt
        integer, dimension(:), intent(in) :: iel, kind, lo, npz
        real(dp), dimension(:,0:), intent(in) :: x
        real(dp), dimension(:,:), intent(in) :: pz
        real(dp), dimension(:), intent(in) :: Tpz, zm, zs, astar
        real(dp), dimension(:,0:), intent(out) :: D
        logical, intent(out) :: charged
        real(dp), dimension(-1:zt) :: Dg
        real(dp) :: jmax
        integer :: b, ii, z, k
        logical :: keep
        D(1:nb,0:zt) = 1d0
        charged = zt >= 1
        do b = 1, nb
            if (kind(d1 + b - 1) == 0) charged = .false.
        end do
        if (.not. charged) return
        do b = 1, nb
            ii = d1 + b - 1
            if (kind(ii) == 2) then
                Dg = 1d0
                call compute_Coulomb_focusing_ions(ii, Tpz(ii), zm(ii), zs(ii), zt, Dg, a_cm=astar(ii))
                D(b,1:zt) = Dg(1:zt)
                gsd_focus_ngauss = gsd_focus_ngauss + 1
                cycle
            end if
            D(b,1) = rtgroups_gsd_dz(astar(ii), Tpz(ii), 1d0, lo(ii), npz(ii), pz(:,ii))
            do z = 2, zt
                jmax = rtgroups_gsd_jtilde(astar(ii), Tpz(ii), dble(lo(ii)), dble(z))
                keep = .false.
                do k = 1, nf
                    if (x(iel(k),z) * jmax > 1d-13 * (x(iel(k),0) + x(iel(k),1) * D(b,1))) keep = .true.
                end do
                D(b,z) = 0d0
                if (keep) D(b,z) = rtgroups_gsd_dz(astar(ii), Tpz(ii), dble(z), lo(ii), npz(ii), pz(:,ii))
            end do
        end do
    end subroutine gsd_charge_focus

    !------------------------------------------------------------
    ! gsd_update_test's operations 15-17, 19, 22 and 23 (module header) on the case's chain ch and state (N, M)
    !------------------------------------------------------------
    subroutine gsd_charge_test_op(op, u_in, u_out, ch, N, M)
        use dust_commons, only: gsd_tables_dir
        use dust_gsd_isrf, only: gsd_isrf_init, gsd_isrf_test_op
        use dust_charging, only: rtgroups_gsd_read, rtgroups_gsd_bins, rtgroups_gsd_node, rtgroups_gsd_info, &
            & rtgroups_solve_lg, rtgroups_solve_bin, rtgroups_lg_fits, RTGState, RTGResult, RTG_ALPHA_NONE, ISRF_ND, &
            & rtgroups_gsd_explosion, rtgroups_gsd_bin_radii, rtgroups_gsd_pz, rtgroups_gsd_dz, &
            & compute_Coulomb_focusing_ions
        use dustbin_types, only: GSD_NPZ
        use amr_commons, only: myid
        integer, intent(in) :: op, u_in, u_out
        type(gsd_chain_t), intent(in) :: ch
        real(dp), dimension(:), intent(inout) :: N, M
        type(gsd_pieces_t) :: P
        real(dp), dimension(1:GSD_NBMAX) :: astar, w
        real(dp) :: q(128), pi
        integer :: nfile, i, j, nq, nb, nset, iset
        integer, dimension(1:GSD_NBMAX) :: nrad, ib, r1
        character(len=512), allocatable :: files(:)
        real(dp) :: cin(7), Ng(8), egy(8), Dcl(ISRF_ND), fl, zs, sg, kx, dx(5), rad19(64)
        integer :: nrr
        type(RTGState) :: st
        type(RTGResult) :: rr
        logical :: dgs, da, pzok
        integer, parameter :: NPZT = 4096
        real(dp) :: pzt(NPZT), dz(64), dg(-1:64)
        integer :: zt, nrep, rep, lo, npz, iopt, z
        integer(kind=8) :: c0, c1, crate
        nb = ch%nb
        pi = acos(-1d0)
        call gsd_pieces(ch, N(1:nb), M(1:nb), P)
        call gsd_area_nodes(ch, N(1:nb), P, astar, w)
        select case (op)
        case (15)
            read(u_in,*)
            write(u_out,'(A,I3)') 'op', op
            write(u_out,'(*(ES26.17E3))') astar(1:nb), w(1:nb), (pi * w(i) * astar(i)**2, i = 1, nb)
        case (16)
            read(u_in,*) i, nfile
            allocate(files(nfile))
            do j = 1, nfile
                read(u_in,'(A)') files(j)
                files(j) = trim(gsd_tables_dir)//adjustl(files(j))
            end do
            read(u_in,*) nrad(1:nb)
            call rtgroups_gsd_read(nfile, files, (/0.1d0, 1.0d0, 5.6d0, 11.2d0, 13.6d0, 15.2d0, 24.59d0, 54.42d0/), &
                & (/1.0d0, 5.6d0, 11.2d0, 13.6d0, 15.2d0, 24.59d0, 54.42d0, 500.0d0/), 8)
            j = 1
            do i = 1, nb
                ib(i) = i
                r1(i) = j
                j = j + nrad(i) - 1
            end do
            call rtgroups_gsd_bins(nb, ib(1:nb), r1(1:nb), nrad(1:nb))
            write(u_out,'(A,I3)') 'op', op
            do i = 1, nb
                call rtgroups_gsd_node(i, astar(i))
                call rtgroups_gsd_info(i, nq, q)
                write(u_out,'(*(ES26.17E3))') astar(i), q(1:nq)
            end do
            deallocate(files)
        case (17)
            read(u_in,*) i, nset
            write(u_out,'(A,I3)') 'op', op
            do iset = 1, nset
                read(u_in,*) cin(1:7)
                read(u_in,*) Ng(1:8)
                read(u_in,*) egy(1:8)
                do i = 1, nb
                    call rtgroups_gsd_node(i, astar(i))
                    ! LG5 (the full solve where it does not fit), then the full solve
                    st = RTGState()
                    if (rtgroups_lg_fits(i)) then
                        call rtgroups_solve_lg(i, Ng, egy, cin(6), cin(1), cin(2), cin(3), cin(4), cin(5), cin(7), &
                            & -huge(1d0), 0d0, RTG_ALPHA_NONE, rr, Dcl, dgs, with_D=.true.)
                        fl = merge(0d0, 1d0, dgs)
                    else
                        call rtgroups_solve_bin(i, Ng, egy, cin(6), cin(1), cin(2), cin(3), cin(4), cin(5), cin(7), &
                            & -huge(1d0), st, 0d0, RTG_ALPHA_NONE, rr, cratio=Dcl, dabs=da)
                        fl = merge(1d0, 0d0, da)
                    end if
                    write(u_out,'(*(ES26.17E3))') rr%Zmean, rr%Zsigma, rr%Gamma, rr%Lambda + rr%Lambda_auto, &
                        & rr%Zstar, merge(1d0, 0d0, rr%discrete), Dcl, fl
                    st = RTGState()
                    call rtgroups_solve_bin(i, Ng, egy, cin(6), cin(1), cin(2), cin(3), cin(4), cin(5), cin(7), &
                        & -huge(1d0), st, 0d0, RTG_ALPHA_NONE, rr, cratio=Dcl, dabs=da)
                    write(u_out,'(*(ES26.17E3))') rr%Zmean, rr%Zsigma, rr%Gamma, rr%Lambda + rr%Lambda_auto, &
                        & rr%Zstar, merge(1d0, 0d0, rr%discrete), Dcl, merge(1d0, 0d0, da)
                end do
            end do
        case (19)
            ! the Coulomb-explosion rate at a* (rtgroups_gsd_explosion, its own solve; S_max 1e10), on the cell sets
            ! of op 17's format, after an op 16 of the case's chain
            read(u_in,*) i, nset
            write(u_out,'(A,I3)') 'op', op
            do iset = 1, nset
                read(u_in,*) cin
                read(u_in,*) Ng
                read(u_in,*) egy
                do i = 1, nb
                    call rtgroups_gsd_explosion(i, astar(i), Ng, egy, cin(6), cin(1), cin(2), cin(3), cin(4), cin(5), &
                        & cin(7), 1d10, .true., zs, sg, kx, dx)
                    write(u_out,'(*(ES26.17E3))') kx, zs, sg, dx
                end do
                ! then at every radius table of each bin, after the bin's solve at a* (the precool's order)
                do i = 1, nb
                    st = RTGState()
                    call rtgroups_gsd_node(i, astar(i))
                    call rtgroups_solve_bin(i, Ng, egy, cin(6), cin(1), cin(2), cin(3), cin(4), cin(5), cin(7), &
                        & -huge(1d0), st, 0d0, RTG_ALPHA_NONE, rr)
                    call rtgroups_gsd_bin_radii(i, nrr, rad19)
                    do j = 1, nrr
                        call rtgroups_gsd_explosion(i, rad19(j), Ng, egy, cin(6), cin(1), cin(2), cin(3), cin(4), &
                            & cin(5), cin(7), 1d10, .true., zs, sg, kx, dx)
                        write(u_out,'(*(ES26.17E3))') rad19(j), kx, zs, sg, dx
                    end do
                end do
            end do
        case (22)
            ! the growth law's P(Z) and Coulomb factors D_z at a*, options exact and model, on op 17's cell sets
            read(u_in,*) i, nset
            write(u_out,'(A,I3)') 'op', op
            do iset = 1, nset
                read(u_in,*) cin(1:7)
                read(u_in,*) Ng(1:8)
                read(u_in,*) egy(1:8)
                read(u_in,*) zt, nrep
                do i = 1, nb
                    call rtgroups_gsd_node(i, astar(i))
                    st = RTGState()
                    if (rtgroups_lg_fits(i)) then
                        call rtgroups_solve_lg(i, Ng, egy, cin(6), cin(1), cin(2), cin(3), cin(4), cin(5), cin(7), &
                            & -huge(1d0), 0d0, RTG_ALPHA_NONE, rr, Dcl, dgs, with_D=.true.)
                    else
                        call rtgroups_solve_bin(i, Ng, egy, cin(6), cin(1), cin(2), cin(3), cin(4), cin(5), cin(7), &
                            & -huge(1d0), st, 0d0, RTG_ALPHA_NONE, rr)
                    end if
                    do iopt = 1, 2
                        call system_clock(c0, crate)
                        do rep = 1, max(nrep, 1)
                            call rtgroups_gsd_pz(i, iopt == 2, NPZT, lo, npz, pzt, pzok)
                            do z = 1, zt
                                dz(z) = rtgroups_gsd_dz(astar(i), cin(1), dble(z), lo, npz, pzt)
                            end do
                        end do
                        call system_clock(c1)
                        write(u_out,'(2I8,*(ES26.17E3))') lo, npz, dz(1:zt), &
                            & 1d6 * dble(c1 - c0) / dble(crate) / dble(max(nrep, 1))
                        write(u_out,'(*(ES26.17E3))') pzt(1:npz)
                        ! as the run takes them (dust_interface, gsd_charge_focus): the P(Z) within GSD_NPZ charges,
                        ! else the Gaussian
                        call rtgroups_gsd_pz(i, iopt == 2, GSD_NPZ, lo, npz, pzt, pzok)
                        if (pzok) then
                            do z = 1, zt
                                dz(z) = rtgroups_gsd_dz(astar(i), cin(1), dble(z), lo, npz, pzt)
                            end do
                        else
                            dg = 1d0
                            call compute_Coulomb_focusing_ions(i, cin(1), rr%Zmean, rr%Zsigma, zt, dg(-1:zt), &
                                & a_cm=astar(i))
                            dz(1:zt) = dg(1:zt)
                        end if
                        write(u_out,'(I8,*(ES26.17E3))') merge(1, 2, pzok), dz(1:zt)
                    end do
                end do
            end do
        case (23)
            ! the charge without local photons (dust_gsd_isrf): both materials' tables in gsd_tables_dir, with alpha
            call gsd_isrf_init(myid, (/1, 2/), 18)
            write(u_out,'(A,I3)') 'op', op
            call gsd_isrf_test_op(u_in, u_out)
        case default
            if (myid == 1) write(*,*) 'gsd_update_test: unknown operation ', op
            call clean_stop()
        end select
    end subroutine gsd_charge_test_op

#endif
end module dust_gsd_charging
