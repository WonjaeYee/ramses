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
! 8-digit pi, the tables pyCALIMA's), at least two radii per bin and at most GSD_XMAX - 2 (the explosion samples'
! buffers, dustbin_types; review B3), the names _R00 to _R98; the chain's material (the tables' code, 1 graphite or
! 2 silicate) one for all its radii.
!
! Mirror: pyCALIMA gsd.closures.area_node (a*, w), gsd.charging.AreaNodeCharging (the tables, the blend at a*).
! Empty at NGSD=0. gsd_update_test's operations 15-23 and 37 (gsd_charge_test_op, through dust_gsd_update's
! gsd_test_op):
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
!   37                                 -> after an op 16 of the case's chain: F22's photo-threshold [eV] and each
!                                         bin's (rtgroups_gsd_photo), a line; the photo-active groups (1/0), a line
! The disruption law (a law line as dust_gsd_update's operations 31-33), after an op 16 of the case's chain:
!   34 nset; a law line; op 17's cell sets      -> per set the precool's samples (gsd_disruption_samples) from the
!                                         nodes' solves (LG5 where it fits and rtg_lattice, else the full solve; cold):
!                                         a line 'ns nl', per sample a line 'a k zt ch nf cnt', a line of the nl ln k_n
!   35 nset dlo dhi; a law line; op 17's cell sets  -> per set and bin, at a* (its own full solve, cold) and then at
!                                         each of its radius tables: a line 'a zt ch k Z* sigma lo lnP Up flag nf nk',
!                                         a line k_n (nk values) for n = zt + 1 + dlo .. zt + 1 + dhi
!                                         (rtgroups_gsd_disruption)
!   36 nset dz; op 17's cell sets               -> per set and bin, the full solve at a* (cold, the Gaussian alpha) and
!                                         its P(Z) capped at floor(Z*) + dz (rtgroups_gsd_cap): a line 'capped keep',
!                                         a line of the solve's <Z>, sigma, Gamma, Lambda, auto, then the capped <Z>,
!                                         sigma, Gamma, Lambda + auto, a line ac(RTG_NRI), ae(RTG_NRI), a line 'lo n'
!                                         and P(1:n)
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

    public :: gsd_charge_init, gsd_area_nodes, gsd_charge_test_op, gsd_charge_focus, gsd_disruption_samples

    ! the disruption samples' step rates of the last chain (gsd_disruption_samples: ln max(k_n, 1e-300)), and a
    ! sample's work buffer
    real(dp), allocatable, public :: gsd_smp_l(:)
    real(dp), allocatable :: smp_kn(:)

contains

    !------------------------------------------------------------
    ! The radius tables of every chain (rt_init, in place of init_dust_charging_rtgroups with NGSD=1): read into
    ! dust_charging, and the chains' dust bins made GSD bins over the radii inside them. Stops on a missing table or
    ! one that does not fit its chain.
    !------------------------------------------------------------
    subroutine gsd_charge_init(myid, groupL0, groupL1, nGroups)
        use dust_commons, only: gsd_tables_dir, dust_ion_recombination
        use dust_gsd_update, only: gsd_nchain, gsd_chain_of, gsd_law_set
        use dust_charging, only: rtgroups_gsd_read, rtgroups_gsd_bins, rtgroups_gsd_radius, rtgroups_gsd_material, &
            & rtgroups_gsd_photo, gsd_photo_e, gsd_photo_active
        use dust_gsd_isrf, only: gsd_isrf_init
        use dustbin_types, only: GSD_XMAX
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
                if (j == 99) then
                    ! (review B3) the names stop at _R99: more tables could not be named, and would be ignored
                    if (myid == 1) write(*,'(A,I3,A,A)') ' CALIMA GSD: chain', ic, ' has a radius table _R99 in ', &
                        & trim(gsd_tables_dir)//': the names allow _R00 to _R98 at most (widen the index together '// &
                        & 'with the mirror''s writer)'
                    call clean_stop()
                end if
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
                ! (review B3) the explosion samples take every radius of a refined bin: at most GSD_XMAX - 2 per bin
                ! (dustbin_types), and 64 (their radius buffer)
                if (n > min(64, GSD_XMAX - 2)) then
                    if (myid == 1) write(*,'(A,I3,A,I3,A,I4,A,I3,A)') ' CALIMA GSD: bin', i, ' of chain', ic, ' has', &
                        & n, ' radius tables; the explosion samples hold at most', min(64, GSD_XMAX - 2), &
                        & ' per bin (GSD_XMAX in dustbin_types.f90)'
                    call clean_stop()
                end if
                ir = ir + n - 1                 ! the upper edge is the next bin's lower one
            end do
            if (ir /= ntab(ic)) call misfit(ic, nb, ch%a_e(nb))
            ! every node, the lower edge and every radius of every bin: the chain's sample buffer (review B3)
            if (nb + 1 + sum(nr(k - nb + 1:k)) > GSD_XMAX * max(ndust, 1)) then
                if (myid == 1) write(*,'(A,I3,A,I6,A,I6,A)') ' CALIMA GSD: chain', ic, ' would take', &
                    & nb + 1 + sum(nr(k - nb + 1:k)), ' explosion samples; the buffer holds', GSD_XMAX * max(ndust, 1), &
                    & ' (GSD_XMAX in dustbin_types.f90)'
                call clean_stop()
            end if
            deallocate(rad)
        end do
        call rtgroups_gsd_bins(k, ib(1:k), r1(1:k), nr(1:k))
        ! F22's photo-active groups (rtgroups_gsd_photo: the UV groups, the user's choice of 2026-12-11)
        call rtgroups_gsd_photo(k, ib(1:k))
        ! the charge without local photons (dust_gsd_isrf): the tables of the chains' materials, with the alpha planes
        ! for the grain-assisted recombination
        mats = 0
        do i = 1, k
            mats(ib(i)) = rtgroups_gsd_material(ib(i))
        end do
        ! each chain's disruption law, from its material (dust_gsd_update)
        do ic = 1, gsd_nchain
            call gsd_chain_of(ic, ch, d1)
            call gsd_law_set(myid, ic, mats(d1))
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
            write(*,'(A,F10.6,A,*(L2))') '   F22 photo-threshold', gsd_photo_e, ' eV; photo-active groups', &
                & gsd_photo_active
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
    ! The disruption law's samples of one chain ch_ of law law (gsd_precool, with gsd_disruption_law 'seam'; the mirror:
    ! pyCALIMA gsd.cell._disruption_samples with explosion_refine): its GSD bins d1 .. d1 + nb - 1 (filled: N > 0) with area
    ! nodes astar and this cell's Z*, sigma there (zst, sgs: the node solve's, or without local photons the table's).
    !  1. the law's rate at every area node (empty bins included);
    !  2. refined: the filled bins whose node has a rate (k > K_EXPLODE_MIN, either channel) and the bin above any such
    !     node, filled or not, if filled (the refinement fix: the threshold can lie between two nodes); the lowest bin
    !     when filled, not refined, and its lower edge (its first radius table, one solve) has a rate;
    !  3. the samples: the nodes, that edge, the radius tables of the refined filled bins (a solve at each: cold, from
    !     the bin's node Z* at the same potential, Z* a / a*), sorted by radius, the first of equal radii kept;
    !  4. per sample its top and channel, the rate k into zt + 1, and its steps (rtgroups_gsd_disruption): the k_n of
    !     the charges n from its left neighbour's top + 1 to its right neighbour's top + 1 (the chain's edges' tops at
    !     the ends: min(a_e(0), first sample), max(a_e(nb), last sample)).
    ! Out: ns samples xa (increasing), xk, xz, xc, xf, xs, xo (dustbin_types' gsd_x*), and nl ln max(k_n, 1e-300) in
    ! gsd_smp_l(1:nl). Every bin is left at its area node.
    !------------------------------------------------------------
    subroutine gsd_disruption_samples(ch_, law, d1, filled, astar, zst, sgs, Np, egy, c_red, T, ne, n_Hp, n_Hepp, &
            & G0_bg, ns, xa, xk, xz, xc, xf, xs, xo, nl)
        use dust_gsd_sinks, only: gsd_law_t, gsd_law_top, gsd_law_atoms
        use dust_charging, only: rtgroups_gsd_disruption, rtgroups_gsd_bin_radii, rtgroups_gsd_node
        use dustbin_types, only: GSD_XMAX
        type(gsd_chain_t), intent(in) :: ch_
        type(gsd_law_t), intent(in) :: law
        integer, intent(in) :: d1
        logical, dimension(:), intent(in) :: filled
        real(dp), dimension(:), intent(in) :: astar, zst, sgs, Np, egy
        real(dp), intent(in) :: c_red, T, ne, n_Hp, n_Hepp, G0_bg
        integer, intent(out) :: ns, nl
        real(dp), dimension(:), intent(out) :: xa, xk
        integer, dimension(:), intent(out) :: xz, xc, xf, xs, xo
        real(dp), parameter :: K_EXPLODE_MIN = 1d-20
        real(dp), dimension(1:GSD_XMAX*GSD_NBMAX) :: ca, cz, cs, cg
        integer, dimension(1:GSD_XMAX*GSD_NBMAX) :: cb, idx
        logical, dimension(1:GSD_XMAX*GSD_NBMAX) :: csolve
        real(dp), dimension(1:GSD_NBMAX) :: kstar
        logical, dimension(1:GSD_NBMAX) :: lit, refine
        real(dp) :: rr(64), zs, sg, rho, k, aend
        integer :: nc, i, ii, q, nr, j, jb, tc, zt, ch, nf, nk, zl, zr, chx, left, right, nb
        nb = ch_%nb
        rho = ch_%rho
        nc = 0
        ! 1. the nodes
        do i = 1, nb
            ii = d1 + i - 1
            zs = zst(i); sg = sgs(i)
            call rtgroups_gsd_disruption(ii, astar(i), law, rho, Np, egy, c_red, T, ne, n_Hp, 0d0, n_Hepp, &
                & G0_bg, .false., zs, sg, zt, ch, kstar(i), 0, -1, nf, nk, smp_kn)
            call add(astar(i), ii, zst(i), sgs(i), .false., 0d0)
        end do
        ! 2. the refinement
        lit(1:nb) = kstar(1:nb) > K_EXPLODE_MIN
        refine(1:nb) = lit(1:nb) .and. filled(1:nb)
        if (nb > 1) refine(2:nb) = refine(2:nb) .or. lit(1:nb - 1)
        if (filled(1) .and. .not. refine(1)) then
            call rtgroups_gsd_bin_radii(d1, nr, rr)
            zs = zst(1); sg = sgs(1)
            call rtgroups_gsd_disruption(d1, rr(1), law, rho, Np, egy, c_red, T, ne, n_Hp, 0d0, n_Hepp, &
                & G0_bg, .true., zs, sg, zt, ch, k, 0, -1, nf, nk, smp_kn, Z_guess=zst(1)*rr(1)/astar(1))
            call add(rr(1), d1, zs, sg, .false., 0d0)
            refine(1) = k > K_EXPLODE_MIN
        end if
        do i = 1, nb
            if (.not. (refine(i) .and. filled(i))) cycle
            ii = d1 + i - 1
            call rtgroups_gsd_bin_radii(ii, nr, rr)
            do q = 1, nr
                call add(rr(q), ii, 0d0, 0d0, .true., zst(i)*rr(q)/astar(i))
            end do
        end do
        ! 3. sorted (stable insertion sort of the indices), the first of equal radii kept
        do j = 1, nc
            idx(j) = j
        end do
        do j = 2, nc
            tc = idx(j)
            jb = j - 1
            do while (jb >= 1)
                if (ca(idx(jb)) <= ca(tc)) exit
                idx(jb + 1) = idx(jb)
                jb = jb - 1
            end do
            idx(jb + 1) = tc
        end do
        ns = 0
        do j = 1, nc
            if (ns > 0) then
                if (ca(idx(j)) == xa(ns)) cycle
            end if
            ns = ns + 1
            xa(ns) = ca(idx(j))
            xo(ns) = idx(j)               ! (the candidate, until step 4)
        end do
        ! 4. the tops, then each sample's rate and steps
        do j = 1, ns
            call gsd_law_top(law, xa(j), gsd_law_atoms(law, xa(j), rho), xz(j), xc(j))
        end do
        aend = min(ch_%a_e(0), xa(1))
        call gsd_law_top(law, aend, gsd_law_atoms(law, aend, rho), zl, chx)
        aend = max(ch_%a_e(nb), xa(ns))
        call gsd_law_top(law, aend, gsd_law_atoms(law, aend, rho), zr, chx)
        nl = 0
        do j = 1, ns
            tc = xo(j)
            left = zl + 1
            if (j > 1) left = xz(j - 1) + 1
            right = zr + 1
            if (j < ns) right = xz(j + 1) + 1
            zs = cz(tc); sg = cs(tc)
            if (csolve(tc)) then
                call rtgroups_gsd_disruption(cb(tc), xa(j), law, rho, Np, egy, c_red, T, ne, n_Hp, 0d0, &
                    & n_Hepp, G0_bg, .true., zs, sg, zt, ch, xk(j), left, right, nf, nk, smp_kn, Z_guess=cg(tc))
            else
                call rtgroups_gsd_disruption(cb(tc), xa(j), law, rho, Np, egy, c_red, T, ne, n_Hp, 0d0, &
                    & n_Hepp, G0_bg, .false., zs, sg, zt, ch, xk(j), left, right, nf, nk, smp_kn)
            end if
            xf(j) = nf
            xs(j) = nk
            xo(j) = nl
            if (nk > 0) then
                if (.not. allocated(gsd_smp_l)) allocate(gsd_smp_l(4096))
                if (size(gsd_smp_l) < nl + nk) call grow(nl + nk)
                gsd_smp_l(nl + 1:nl + nk) = log(max(smp_kn(1:nk), 1d-300))
                nl = nl + nk
            end if
        end do
        do i = 1, nb
            call rtgroups_gsd_node(d1 + i - 1, astar(i))
        end do
    contains
        subroutine add(a, bin, z0, s0, solve, zguess)
            real(dp), intent(in) :: a, z0, s0, zguess
            integer, intent(in) :: bin
            logical, intent(in) :: solve
            if (nc >= min(size(ca), size(xa))) then
                write(*,'(A,I6,A)') ' CALIMA GSD: more than ', min(size(ca), size(xa)), ' disruption samples in a chain'
                call clean_stop()
            end if
            nc = nc + 1
            ca(nc) = a; cb(nc) = bin; cz(nc) = z0; cs(nc) = s0; csolve(nc) = solve; cg(nc) = zguess
        end subroutine add
        subroutine grow(need)
            integer, intent(in) :: need
            real(dp), allocatable :: tmp(:)
            allocate(tmp(max(2*need, 2*size(gsd_smp_l))))
            tmp(1:nl) = gsd_smp_l(1:nl)
            call move_alloc(tmp, gsd_smp_l)
        end subroutine grow
    end subroutine gsd_disruption_samples

    !------------------------------------------------------------
    ! gsd_update_test's operations 15-17, 19, 22, 23 and 37 (module header) on the case's chain ch and state (N, M)
    !------------------------------------------------------------
    subroutine gsd_charge_test_op(op, u_in, u_out, ch, N, M)
        use dust_commons, only: gsd_tables_dir
        use dust_gsd_isrf, only: gsd_isrf_init, gsd_isrf_test_op
        use dust_charging, only: rtgroups_gsd_read, rtgroups_gsd_bins, rtgroups_gsd_node, rtgroups_gsd_info, &
            & rtgroups_solve_lg, rtgroups_solve_bin, rtgroups_lg_fits, RTGState, RTGResult, RTG_ALPHA_NONE, ISRF_ND, &
            & rtgroups_gsd_explosion, rtgroups_gsd_bin_radii, rtgroups_gsd_pz, rtgroups_gsd_dz, &
            & compute_Coulomb_focusing_ions, rtgroups_gsd_disruption, rtgroups_gsd_cap, RTG_ALPHA_GAUSS, RTG_NRI, &
            & rtgroups_gsd_photo, gsd_photo_e, gsd_photo_active
        use dust_commons, only: rtg_lattice
        use dust_gsd_sinks, only: gsd_law_t
        use dustbin_types, only: GSD_NPZ, GSD_XMAX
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
        ! operations 34-36 (the disruption law)
        real(dp) :: lv(11), zsn(GSD_NBMAX), sgn(GSD_NBMAX), c4(4), ckeep, cac(RTG_NRI), cae(RTG_NRI)
        real(dp) :: sxa(GSD_XMAX*GSD_NBMAX), sxk(GSD_XMAX*GSD_NBMAX)
        integer :: sxz(GSD_XMAX*GSD_NBMAX), sxc(GSD_XMAX*GSD_NBMAX), sxf(GSD_XMAX*GSD_NBMAX), sxs(GSD_XMAX*GSD_NBMAX), &
            & sxo(GSD_XMAX*GSD_NBMAX)
        logical :: fil(GSD_NBMAX)
        integer :: nsmp, nl, dlo, dhi, dz36
        type(gsd_law_t) :: tlaw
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
        case (34)
            read(u_in,*) i, nset
            read(u_in,*) lv
            call law_from(lv, tlaw)
            write(u_out,'(A,I3)') 'op', op
            do iset = 1, nset
                read(u_in,*) cin
                read(u_in,*) Ng
                read(u_in,*) egy
                do i = 1, nb
                    call rtgroups_gsd_node(i, astar(i))
                    st = RTGState()
                    if (rtg_lattice .and. rtgroups_lg_fits(i)) then
                        call rtgroups_solve_lg(i, Ng, egy, cin(6), cin(1), cin(2), cin(3), cin(4), cin(5), cin(7), &
                            & -huge(1d0), 0d0, RTG_ALPHA_NONE, rr, Dcl, dgs)
                    else
                        call rtgroups_solve_bin(i, Ng, egy, cin(6), cin(1), cin(2), cin(3), cin(4), cin(5), cin(7), &
                            & -huge(1d0), st, 0d0, RTG_ALPHA_NONE, rr)
                    end if
                    zsn(i) = rr%Zstar
                    sgn(i) = rr%Zsigma
                    fil(i) = N(i) > 0d0
                end do
                call gsd_disruption_samples(ch, tlaw, 1, fil, astar, zsn, sgn, Ng, egy, cin(6), cin(1), cin(2), &
                    & cin(3), cin(5), cin(7), nsmp, sxa, sxk, sxz, sxc, sxf, sxs, sxo, nl)
                write(u_out,'(2I8)') nsmp, nl
                do j = 1, nsmp
                    write(u_out,'(2ES26.17E3,4I12)') sxa(j), sxk(j), sxz(j), sxc(j), sxf(j), sxs(j)
                end do
                write(u_out,'(*(ES26.17E3))') gsd_smp_l(1:nl)
            end do
        case (35)
            read(u_in,*) i, nset, dlo, dhi
            read(u_in,*) lv
            call law_from(lv, tlaw)
            write(u_out,'(A,I3)') 'op', op
            do iset = 1, nset
                read(u_in,*) cin
                read(u_in,*) Ng
                read(u_in,*) egy
                do i = 1, nb
                    call one35(i, astar(i))
                end do
                do i = 1, nb
                    call rtgroups_gsd_bin_radii(i, nrr, rad19)
                    do j = 1, nrr
                        call one35(i, rad19(j))
                    end do
                end do
            end do
        case (36)
            read(u_in,*) i, nset, dz36
            write(u_out,'(A,I3)') 'op', op
            do iset = 1, nset
                read(u_in,*) cin
                read(u_in,*) Ng
                read(u_in,*) egy
                do i = 1, nb
                    call rtgroups_gsd_node(i, astar(i))
                    st = RTGState()
                    call rtgroups_solve_bin(i, Ng, egy, cin(6), cin(1), cin(2), cin(3), cin(4), cin(5), cin(7), &
                        & -huge(1d0), st, 0d0, RTG_ALPHA_GAUSS, rr)
                    c4 = (/rr%Zmean, rr%Zsigma, rr%Gamma, rr%Lambda/)
                    call rtgroups_gsd_cap(i, floor(rr%Zstar) + dz36, rr%Lambda_auto, c4(1), c4(2), c4(3), c4(4), &
                        & pzok, ckeep, cac, cae, lo, npz, pzt)
                    write(u_out,'(I3,ES26.17E3)') merge(1, 0, pzok), ckeep
                    write(u_out,'(*(ES26.17E3))') rr%Zmean, rr%Zsigma, rr%Gamma, rr%Lambda, rr%Lambda_auto, c4
                    write(u_out,'(*(ES26.17E3))') cac, cae
                    write(u_out,'(2I8)') lo, npz
                    write(u_out,'(*(ES26.17E3))') pzt(1:npz)
                end do
            end do
        case (37)
            ! F22's photo-threshold and photo-active groups of the case's chain (rtgroups_gsd_photo), after an op 16
            read(u_in,*)
            write(u_out,'(A,I3)') 'op', op
            call rtgroups_gsd_photo(nb, (/(i, i = 1, nb)/), q(1:nb))
            write(u_out,'(*(ES26.17E3))') gsd_photo_e, q(1:nb)
            write(u_out,'(*(I2))') merge(1, 0, gsd_photo_active)
        case (23)
            ! the charge without local photons (dust_gsd_isrf): both materials' tables in gsd_tables_dir, with alpha
            call gsd_isrf_init(myid, (/1, 2/), 18)
            write(u_out,'(A,I3)') 'op', op
            call gsd_isrf_test_op(u_in, u_out)
        case default
            if (myid == 1) write(*,*) 'gsd_update_test: unknown operation ', op
            call clean_stop()
        end select
    contains
        subroutine law_from(v, lw)
            real(dp), intent(in) :: v(11)
            type(gsd_law_t), intent(out) :: lw
            lw%rule = nint(v(1))
            lw%S_inf = v(2); lw%S_id = v(3); lw%a_S = v(4); lw%p_S = v(5); lw%E_inf = v(6); lw%c_em = v(7)
            lw%q_th = v(8); lw%nu_em = v(9); lw%rho_em = v(10); lw%m_atom = v(11)
        end subroutine law_from
        subroutine one35(ib, a)
            integer, intent(in) :: ib
            real(dp), intent(in) :: a
            real(dp) :: z35, s35, k35, d35(4)
            integer :: zt35, ch35, nf35, nk35
            real(dp), allocatable, save :: kn35(:)
            ! the top first (rtgroups_gsd_disruption's own), for the step range
            call rtgroups_gsd_disruption(ib, a, tlaw, ch%rho, Ng, egy, cin(6), cin(1), cin(2), cin(3), cin(4), cin(5), &
                & cin(7), .true., z35, s35, zt35, ch35, k35, 0, -1, nf35, nk35, kn35, d35)
            call rtgroups_gsd_disruption(ib, a, tlaw, ch%rho, Ng, egy, cin(6), cin(1), cin(2), cin(3), cin(4), cin(5), &
                & cin(7), .false., z35, s35, zt35, ch35, k35, zt35 + 1 + dlo, zt35 + 1 + dhi, nf35, nk35, kn35, d35)
            write(u_out,'(ES26.17E3,2I12,7ES26.17E3,2I12)') a, zt35, ch35, k35, z35, s35, d35, nf35, nk35
            write(u_out,'(*(ES26.17E3))') kn35(1:nk35)
        end subroutine one35
    end subroutine gsd_charge_test_op

#endif
end module dust_gsd_charging
