!################################################################
! dust_gsd_update: the GSD's cell operator in the dust update (NGSD=1), per RTZ substep.
!
! A chain is a maximal run of consecutive dust bins of one chemtype and one density whose mass edges touch
! (dust_gsd_pieces): a chemtype's bins on one grid make one chain. Per chain, in the mirror's
! order (pyCALIMA gsd.cell.update: collide, explode, sputter, exchange):
! 1. the Coulomb explosion (gsd_explode): a sink per moment at the rate given at sample radii, the
!    exploded mass laid down as dN/da ~ a^-GSD_ALPHA_FRAG fragments from the chain's lowest edge up to
!    the radius of half the exploded grains' mean mass, what falls below the chain to the gas. The rate
!    comes from the area-node charging (RAMSES process 5); until then only gsd_update_test drives it.
! 2. thermal sputtering (gsd_sputter): the bins carried along da/dt(a) < 0 by the remap
!    (dust_gsd_remap), grains eroded below the chain lost; all the mass the grains lose goes back to the
!    gas, every element of the chain's unit in its mass fraction (the mirror returns its key element
!    only).
! Growth (accretion) and sublimation stay in the dust ODE for now (process 3 after review): the remap
! takes its velocity law as an argument, so a growth law joins without restructuring.
!
! The sputtering law: da/dt(a) = -sum_el n_el y_el(a, T), with y_el from gsd_sputtering_Chain_NN.dat
! (gsd_tables_dir; pyCALIMA gsd.sputtering.erosion_rate per element at unit density, on the mirror's 33
! radii and a log T grid), interpolated linearly in log10 y against log10 T at each radius, and linearly
! in ln a between the radii (constant beyond), as the mirror's erosion_rate callable. In a T cell where
! either end of an element's entry is the floor (y = 0: the projectile's onset), linearly in y instead:
! log10 y from the floor would put the cell's whole interior at ~0.
!
! Every routine works on a chain descriptor and its (N [cm^-3], M [g cm^-3]); gsd_update_test (namelist)
! builds chains of any length from gsd_update_test.in and checks the operators against the mirror
! (CALIMA_GSD_dev studies/ramses_p3_20261128).
!################################################################
module dust_gsd_update
    use amr_parameters, only: dp
    use hydro_parameters, only: ndust, npah, ndchemtype, n_elements
    use dust_gsd_pieces, only: gsd_chain_t, gsd_pieces_t, GSD_KP, GSD_NBMAX, gsd_chain_set, gsd_pieces, &
        & gsd_pieces_select, gsd_closure_id, GSD_CLOSURE_EA, gsd_np_interp
    use dust_gsd_remap, only: gsd_vtable_t, gsd_vtable_init, gsd_vtable_new_law, gsd_advance, gsd_remap, &
        & gsd_realisable
    use dust_gsd_sinks, only: GSD_NNODE, gsd_survival, gsd_sink_samples, gsd_deposit_power_law
    implicit none
    private

    real(dp), parameter, public :: GSD_ALPHA_FRAG = 3.3d0      ! fragments' dN/da ~ a^-alpha (decided 2026-11-23)
    integer, parameter :: GSD_NCHAIN_MAX = max(ndust, 1)
    integer, parameter :: GSD_NLAW_MAX = 64                     ! radii of a sputtering law

    ! The run's chains: the descriptor, its first dust bin, its velocity table, and the sputtering table
    ! (rates(radius, T, element): log10 y, node-shared with shared_tables), with the table elements' RTZ
    ! indices (0: not in the run)
    integer, public :: gsd_nchain = 0
    type(gsd_chain_t), dimension(1:GSD_NCHAIN_MAX) :: chains
    integer, dimension(1:GSD_NCHAIN_MAX) :: chain_d1 = 0
    type(gsd_vtable_t), dimension(1:GSD_NCHAIN_MAX) :: vtabs
    type sput_table_t
        integer :: nel = 0, nT = 0, na = 0
        real(dp), allocatable :: lT(:), la(:)
        integer, allocatable :: Z(:), iel(:)
        real(dp), pointer, contiguous :: v(:,:,:) => null()
    end type sput_table_t
    type(sput_table_t), dimension(1:GSD_NCHAIN_MAX) :: stabs

    ! the current sputtering law (sput_law): rates law_v [cm s^-1] at ln radii law_la
    integer :: law_n = 0
    real(dp), dimension(1:GSD_NLAW_MAX) :: law_la = 0d0, law_v = 0d0

    public :: gsd_update_init, gsd_cell_update, gsd_explode, gsd_sputter, gsd_run_update_test, gsd_chain_duu

contains

    !------------------------------------------------------------
    ! The chains from the dust bins, the closure, and (thermal sputtering on) the sputtering tables
    ! (init_CALIMA_dust, after gsd_init). Stops on an unknown closure or on a table that does not match
    ! its chain.
    !------------------------------------------------------------
    subroutine gsd_update_init(myid)
        use dust_commons, only: dustbins_props, istart_chemtype, dustbins_per_chemtype, gsd_closure, &
            & gsd_sputtering, gsd_tables_dir
        integer, intent(in) :: myid
        integer :: jj, ii1, nbc, i, k, d1
        real(dp), dimension(0:GSD_NBMAX) :: m_e
        real(dp) :: rho
        logical :: ok

        call gsd_pieces_select(gsd_closure, ok)
        if (.not. ok) then
            if (myid == 1) write(*,*) 'ERROR: gsd_closure must be ea or pl2m, not ', trim(gsd_closure)
            call clean_stop()
        end if
        gsd_nchain = 0
        do jj = 1, ndchemtype
            ii1 = istart_chemtype(jj)
            nbc = dustbins_per_chemtype(jj)
            i = 0                                   ! bins in the open chain
            do k = ii1, ii1 + nbc - 1
                if (i > 0) then
                    ! the next bin continues the chain if its lower edge is the chain's top and its density the same
                    if (dustbins_props(k)%sgrain == rho .and. i < GSD_NBMAX .and. &
                        & abs(dustbins_props(k)%mgrain_min / m_e(i) - 1d0) <= 1d-12) then
                        i = i + 1
                        m_e(i) = dustbins_props(k)%mgrain_max
                        cycle
                    end if
                    call close_chain(d1, i, m_e, rho)
                end if
                d1 = k
                rho = dustbins_props(k)%sgrain
                m_e(0) = dustbins_props(k)%mgrain_min
                m_e(1) = dustbins_props(k)%mgrain_max
                i = 1
            end do
            if (i > 0) call close_chain(d1, i, m_e, rho)
        end do
        if (gsd_sputtering) call read_sputtering_tables(myid, gsd_tables_dir)
        if (myid == 1) then
            write(*,'(A,A,A,I3,A)') ' CALIMA GSD: cell operator closure ', trim(gsd_closure), ', ', gsd_nchain, ' chain(s)'
            do jj = 1, gsd_nchain
                write(*,'(A,I3,A,2I4,A,ES12.5,A)') ' CALIMA GSD chain', jj, ': dust bins', chain_d1(jj), &
                    & chain_d1(jj) + chains(jj)%nb - 1, ', rho', chains(jj)%rho, ' g/cm3, mass edges [g]'
                write(*,'(4X,*(ES24.16E3))') chains(jj)%m_e(0:chains(jj)%nb)
            end do
            if (gsd_sputtering) then
                write(*,'(A,A)') ' CALIMA GSD: thermal sputtering by the remap (not in the dust ODE), tables in ', &
                    & trim(gsd_tables_dir)
            end if
        end if
    contains
        subroutine close_chain(first, nb, edges, dens)
            integer, intent(in) :: first, nb
            real(dp), dimension(0:GSD_NBMAX), intent(in) :: edges
            real(dp), intent(in) :: dens
            gsd_nchain = gsd_nchain + 1
            chain_d1(gsd_nchain) = first
            call gsd_chain_set(chains(gsd_nchain), nb, edges(0:nb), dens)
            call gsd_vtable_init(vtabs(gsd_nchain), chains(gsd_nchain))
        end subroutine close_chain
    end subroutine gsd_update_init

    !------------------------------------------------------------
    ! gsd_sputtering_Chain_NN.dat of every chain: header lines (#), then nel nT na, rho, the elements'
    ! atomic numbers, log10 T (nT), the radii (na) [cm], and log10 y for each element and T (na values).
    ! Every RTZ element of the run must be in the table.
    !------------------------------------------------------------
    subroutine read_sputtering_tables(myid, dir)
        use node_shared, only: node_reader, node_bcast_i, node_bcast_r8, node_alloc_r8_3, node_publish
#ifdef RTZ
        use rtz_module, only: elements
#endif
        integer, intent(in) :: myid
        character(len=*), intent(in) :: dir
        character(len=256) :: fname
        character(len=512) :: line
        integer :: ic, u, istat, nbuf(3), ie, it, i, z
        real(dp), dimension(1) :: rho_t
        real(dp), allocatable :: zr(:), ar(:)
        logical :: found

        do ic = 1, gsd_nchain
            write(fname,'(A,A,I2.2,A)') trim(dir), 'gsd_sputtering_Chain_', ic, '.dat'
            if (node_reader()) then
                open(newunit=u, file=trim(fname), status='old', action='read', iostat=istat)
                if (istat /= 0) then
                    write(*,*) 'ERROR: cannot open the GSD sputtering table ', trim(fname), ' (gsd_tables_dir)'
                    call clean_stop()
                end if
                do
                    read(u,'(A)') line
                    if (line(1:1) /= '#') exit
                end do
                read(line,*) nbuf(1:3)
            end if
            call node_bcast_i(nbuf, 3)
            stabs(ic)%nel = nbuf(1); stabs(ic)%nT = nbuf(2); stabs(ic)%na = nbuf(3)
            if (stabs(ic)%na > GSD_NLAW_MAX) then
                if (myid == 1) write(*,*) 'ERROR: more radii in ', trim(fname), ' than ', GSD_NLAW_MAX
                call clean_stop()
            end if
            allocate(stabs(ic)%lT(stabs(ic)%nT), stabs(ic)%la(stabs(ic)%na), stabs(ic)%Z(stabs(ic)%nel), &
                & stabs(ic)%iel(stabs(ic)%nel), zr(stabs(ic)%nel), ar(stabs(ic)%na))
            call node_alloc_r8_3(stabs(ic)%v, stabs(ic)%na, stabs(ic)%nT, stabs(ic)%nel)
            if (node_reader()) then
                read(u,*) rho_t(1)
                read(u,*) zr
                read(u,*) stabs(ic)%lT
                read(u,*) ar
                do ie = 1, stabs(ic)%nel
                    do it = 1, stabs(ic)%nT
                        read(u,*) stabs(ic)%v(:, it, ie)
                    end do
                end do
                close(u)
            end if
            call node_bcast_r8(rho_t, 1)
            call node_bcast_r8(zr, stabs(ic)%nel)
            call node_bcast_r8(stabs(ic)%lT, stabs(ic)%nT)
            call node_bcast_r8(ar, stabs(ic)%na)
            if (abs(rho_t(1) / chains(ic)%rho - 1d0) > 1d-6) then
                if (myid == 1) write(*,'(A,A,A,2ES12.5)') ' ERROR: ', trim(fname), &
                    & ' is for another density (table, chain sgrain) ', rho_t(1), chains(ic)%rho
                call clean_stop()
            end if
            stabs(ic)%Z = nint(zr)
            stabs(ic)%la = log(ar)
            ! the table's elements in the run's element list
            stabs(ic)%iel = 0
            do ie = 1, stabs(ic)%nel
                do i = 1, n_elements
#ifdef RTZ
                    z = elements(i)%atomic_number
#else
                    z = i
#endif
                    if (z == stabs(ic)%Z(ie)) stabs(ic)%iel(ie) = i
                end do
            end do
#ifdef RTZ
            do i = 1, n_elements
                if (elements(i)%atomic_number <= 0) cycle
                found = any(stabs(ic)%Z == elements(i)%atomic_number)
                if (.not. found) then
                    if (myid == 1) write(*,'(A,I3,A,A)') ' ERROR: element Z = ', elements(i)%atomic_number, &
                        & ' of the run has no GSD sputtering rate in ', trim(fname)
                    call clean_stop()
                end if
            end do
#endif
            deallocate(zr, ar)
        end do
        call node_publish()
    end subroutine read_sputtering_tables

    !------------------------------------------------------------
    ! The sputtering law of chain ic at temperature T [K] and element densities nel(1:n_elements)
    ! [cm^-3] -> law_la, law_v (da/dt at the table's radii [cm s^-1])
    !------------------------------------------------------------
    subroutine set_sputtering_law(ic, T, nel)
        integer, intent(in) :: ic
        real(dp), intent(in) :: T
        real(dp), dimension(:), intent(in) :: nel
        integer :: it, lo, hi, mid, ie, j, nT
        real(dp) :: lT, w, t0, t1, n, y
        associate(st => stabs(ic))
            nT = st%nT
            lT = min(max(log10(T), st%lT(1)), st%lT(nT))
            if (lT >= st%lT(nT)) then
                it = nT - 1
            else
                lo = 1; hi = nT
                do while (hi - lo > 1)
                    mid = (lo + hi) / 2
                    if (st%lT(mid) <= lT) then
                        lo = mid
                    else
                        hi = mid
                    end if
                end do
                it = lo
            end if
            w = (lT - st%lT(it)) / (st%lT(it+1) - st%lT(it))
            law_n = st%na
            law_la(1:law_n) = st%la
            law_v(1:law_n) = 0d0
            do ie = 1, st%nel
                if (st%iel(ie) == 0) cycle
                n = nel(st%iel(ie))
                if (.not. n > 0d0) cycle
                do j = 1, law_n
                    t0 = st%v(j, it, ie); t1 = st%v(j, it+1, ie)
                    if (t0 < -290d0 .and. t1 < -290d0) cycle
                    if (t0 < -290d0 .or. t1 < -290d0) then
                        ! next to the floor: linear in y (the floored end is y = 0)
                        y = 0d0
                        if (t0 >= -290d0) y = y + (1d0 - w) * 10d0**t0
                        if (t1 >= -290d0) y = y + w * 10d0**t1
                    else
                        y = 10d0**((1d0 - w) * t0 + w * t1)
                    end if
                    law_v(j) = law_v(j) - n * y
                end do
            end do
        end associate
    end subroutine set_sputtering_law

    ! the current sputtering law at radius a (ln a = lna): linear in ln a between its radii, constant beyond
    real(dp) function sput_law(a, lna)
        real(dp), intent(in) :: a, lna
        sput_law = gsd_np_interp(lna, law_la(1:law_n), law_v(1:law_n), law_n)
    end function sput_law

    !------------------------------------------------------------
    ! One cell, one substep dt [s] (compute_dust_update, NGSD=1): thermal sputtering of every chain at
    ! the gas temperature T [K], every chain's law from the gas at the operator's start (the result does
    ! not depend on the chains' order). rho_dust(1:ndust) [g cm^-3], nt_dust(1:ndust) (the dust bins'
    ! Ntilde [g cm^-3]) and nElement(1:n_elements) [cm^-3] are updated; a chain the substep leaves
    ! unchanged is not written.
    !------------------------------------------------------------
    subroutine gsd_cell_update(rho_dust, nt_dust, nElement, T, dt)
        use dust_commons, only: dustbins_props, gsd_sputtering
        real(dp), dimension(:), intent(inout) :: rho_dust, nt_dust, nElement
        real(dp), intent(in) :: T, dt
        real(dp), dimension(1:GSD_NBMAX) :: N, M
        real(dp), dimension(1:n_elements) :: n0
        real(dp) :: dM
        integer :: ic, i, d, k, e
        logical :: changed
        if (.not. gsd_sputtering) return
        n0 = nElement(1:n_elements)
        do ic = 1, gsd_nchain
            do i = 1, chains(ic)%nb
                d = chain_d1(ic) + i - 1
                N(i) = nt_dust(d) / dustbins_props(d)%mgrain
                M(i) = rho_dust(d)
            end do
            call set_sputtering_law(ic, T, n0)
            call gsd_sputter(chains(ic), vtabs(ic), N, M, dt, dM, changed)
            if (.not. changed) cycle
            do i = 1, chains(ic)%nb
                d = chain_d1(ic) + i - 1
                rho_dust(d) = M(i)
                nt_dust(d) = N(i) * dustbins_props(d)%mgrain
            end do
            ! the lost mass back to the gas, every element of the unit in its mass fraction
            associate(bin => dustbins_props(chain_d1(ic)))
                do k = 1, bin%nelements
                    e = bin%el_index(k)
                    nElement(e) = nElement(e) + dM * bin%el_mfractions(k) / bin%el_atomic_masses_g(k)
                end do
            end associate
        end do
    end subroutine gsd_cell_update

    !------------------------------------------------------------
    ! The operator's share of RTZ's dUU: the largest relative change of a chain's total mass between the
    ! dust bins' masses rho0 and rho1 (1:ndust) [g cm^-3], against that total plus the trace floor
    ! floor(1:ndust) of its bins (the ODE's x_trace times the mass the chain's scarcest element could
    ! make). Not the bins one by one: the operator is exact at any dt for coefficients held over the
    ! substep, and a bin (or a nearly empty chain) whose grains sit at its lower edge empties at any dt,
    ! an O(1) change no shorter substep reduces; its coupling to the rest of the cell is the mass it
    ! returns, which the chains' totals and the elements measure.
    !------------------------------------------------------------
    real(dp) function gsd_chain_duu(rho0, rho1, floor)
        real(dp), dimension(:), intent(in) :: rho0, rho1, floor
        integer :: ic, d1, d2
        gsd_chain_duu = 0d0
        do ic = 1, gsd_nchain
            d1 = chain_d1(ic); d2 = d1 + chains(ic)%nb - 1
            gsd_chain_duu = max(gsd_chain_duu, abs(sum(rho1(d1:d2)) - sum(rho0(d1:d2))) &
                & / (sum(rho0(d1:d2)) + floor(d1) + 1d-60))
        end do
    end function gsd_chain_duu

    !------------------------------------------------------------
    ! Thermal sputtering of one chain over dt [s] along the current law (set_sputtering_law, or the
    ! test's): N, M updated, dMgas the mass the grains lost [g cm^-3], changed false if the law moves no
    ! grain by more than 1e-14 of the chain's lowest edge (then N, M are left as they are; the mirror's
    ! remap returns them to round-off)
    !------------------------------------------------------------
    subroutine gsd_sputter(ch, vt, N, M, dt, dMgas, changed)
        type(gsd_chain_t), intent(in) :: ch
        type(gsd_vtable_t), intent(inout) :: vt
        real(dp), dimension(:), intent(inout) :: N, M
        real(dp), intent(in) :: dt
        real(dp), intent(out) :: dMgas
        logical, intent(out) :: changed
        type(gsd_pieces_t) :: P
        real(dp), dimension(1:GSD_NBMAX) :: N1, M1
        real(dp) :: lost, oN, oM, tiny
        integer :: nb
        nb = ch%nb
        dMgas = 0d0
        changed = .false.
        if (law_n == 0) return
        if (maxval(abs(law_v(1:law_n))) * dt <= 1d-14 * ch%a_e(0)) return
        if (.not. any(N(1:nb) > 0d0)) return
        tiny = 1d-30 * max(sum(N(1:nb)), 1d-300)
        call gsd_pieces(ch, N(1:nb), M(1:nb), P)
        call gsd_vtable_new_law(vt)
        call gsd_remap(ch, P, vt, sput_law, dt, N1, M1, lost, oN, oM)
        call gsd_realisable(ch, N1, M1, tiny)
        dMgas = sum(M(1:nb)) - sum(M1(1:nb))
        N(1:nb) = N1(1:nb)
        M(1:nb) = M1(1:nb)
        changed = .true.
    end subroutine gsd_sputter

    !------------------------------------------------------------
    ! The Coulomb explosion of one chain over dt [s] at the rate k_s [s^-1] given at ns radii a_s [cm]
    ! (increasing): the per-moment sink, then the exploded mass of each bin as a^-alpha fragments from the
    ! chain's lowest edge to the radius of half the exploded grains' mean mass. N, M updated; to_gas the
    ! mass [g cm^-3] that falls below the chain (the mirror's gsd.cell._explode, route 'fragments')
    !------------------------------------------------------------
    subroutine gsd_explode(ch, N, M, ns, a_s, k_s, dt, alpha, to_gas)
        type(gsd_chain_t), intent(in) :: ch
        real(dp), dimension(:), intent(inout) :: N, M
        integer, intent(in) :: ns
        real(dp), dimension(:), intent(in) :: a_s, k_s
        real(dp), intent(in) :: dt, alpha
        real(dp), intent(out) :: to_gas
        type(gsd_pieces_t) :: P
        real(dp), dimension(0:GSD_NNODE,1:GSD_NBMAX) :: k
        real(dp), dimension(1:GSD_NBMAX) :: fN, fM, dN, dM, fragN, fragM
        real(dp) :: m_bar, a_hi, a_lo, below, above, pi
        integer :: i, nb
        nb = ch%nb
        to_gas = 0d0
        if (.not. any(k_s(1:ns) > 0d0)) return
        pi = acos(-1d0)
        call gsd_pieces(ch, N(1:nb), M(1:nb), P)
        call gsd_sink_samples(ch, ns, a_s, k_s, k)
        call gsd_survival(ch, P, N(1:nb), k, dt, fN, fM)
        do i = 1, nb
            dN(i) = N(i) - N(i) * fN(i)
            dM(i) = M(i) - M(i) * fM(i)
            N(i) = N(i) * fN(i)
            M(i) = M(i) * fM(i)
            ! at k dt ~ 1e-16 the number can round to all surviving while the mass does not: it stays
            if (dM(i) > 0d0 .and. dN(i) <= 0d0) then
                M(i) = M(i) + dM(i)
                dM(i) = 0d0
            end if
        end do
        a_lo = ch%a_e(0)
        do i = 1, nb
            if (.not. dM(i) > 0d0) cycle
            m_bar = min(max(dM(i) / dN(i), ch%m_e(i-1)), ch%m_e(i))
            a_hi = (3d0 * (0.5d0 * m_bar) / (4d0 * pi * ch%rho))**(1d0/3d0)
            if (a_hi <= a_lo) then
                to_gas = to_gas + dM(i)
                cycle
            end if
            call gsd_deposit_power_law(ch, dM(i), a_lo, a_hi, alpha, fragN, fragM, below, above)
            N(1:nb) = N(1:nb) + fragN(1:nb)
            M(1:nb) = M(1:nb) + fragM(1:nb)
            to_gas = to_gas + below + above
        end do
    end subroutine gsd_explode

    !------------------------------------------------------------
    ! The parity test with the mirror (namelist gsd_update_test): reads cases from gsd_update_test.in,
    ! writes gsd_update_test.out, and stops. A case: closure (1 ea, 2 pl2m), nb, rho; the mass edges
    ! m_e(0:nb); N(1:nb); M(1:nb); the number of operations; then per operation a line with its code and
    ! arguments, and its arrays:
    !   1          the pieces                       -> per bin and piece: i k n A lam u1 u2 sp
    !   2 nq na dt law ln a(na), da/dt(na); radii(nq)  -> their images
    !   3 na dt    law ln a(na), da/dt(na)            -> sputtering: N, M, the mass to the gas, changed
    !   4 ns dt alpha  a_s(ns), k_s(ns)              -> explosion: N, M, the mass to the gas
    !   5 mass a_lo a_hi alpha                       -> the deposit: dN, dM, below, above
    !   6 ns dt    a_s(ns), k_s(ns)                  -> the survival fractions fN, fM
    !   7 ic T nz  Z(nz), n(nz)                      -> the run's chain ic's sputtering law at T (da/dt at its radii)
    !   8 nrep na dt  law                            -> sputtering repeated nrep times on copies: microseconds per call
    ! Operations 3 and 4 advance the case's state (a time series); the others leave it.
    !------------------------------------------------------------
    subroutine gsd_run_update_test()
        integer :: u_in, u_out, ncase, ic, icl, nb, nop, iop, op, nq, na, ns, i, k, nz, j, rep, nrep
        integer(kind=8) :: c0, c1, crate
        real(dp), dimension(0:GSD_NBMAX) :: m_e
        real(dp), dimension(1:GSD_NBMAX) :: N, M, a1, a2, a3, a4, Nc, Mc
        real(dp), allocatable :: x(:), y(:), zz(:), nn(:)
        real(dp) :: rho, dt, alpha, out1, mass, a_lo, a_hi, below, above, T
        real(dp), dimension(0:GSD_NNODE,1:GSD_NBMAX) :: kk
        real(dp), dimension(1:n_elements) :: nel
        type(gsd_chain_t) :: ch
        type(gsd_vtable_t) :: vt
        type(gsd_pieces_t) :: P
        logical :: changed
        integer :: closure_save

        closure_save = gsd_closure_id
        open(newunit=u_in, file='gsd_update_test.in', status='old', action='read')
        open(newunit=u_out, file='gsd_update_test.out', status='replace', action='write')
        read(u_in,*) ncase
        do ic = 1, ncase
            read(u_in,*) icl, nb, rho
            read(u_in,*) m_e(0:nb)
            read(u_in,*) N(1:nb)
            read(u_in,*) M(1:nb)
            gsd_closure_id = icl
            call gsd_chain_set(ch, nb, m_e(0:nb), rho)
            call gsd_vtable_init(vt, ch)
            read(u_in,*) nop
            write(u_out,'(A,2I6)') 'case', ic, nop
            do iop = 1, nop
                read(u_in,*) op
                backspace(u_in)
                select case (op)
                case (1)
                    read(u_in,*) op
                    call gsd_pieces(ch, N(1:nb), M(1:nb), P)
                    write(u_out,'(A,I3)') 'op', op
                    do i = 1, nb
                        do k = 1, GSD_KP
                            write(u_out,'(2I4,5ES26.17E3,I3)') i, k, P%n(k,i), P%A(k,i), P%lam(k,i), P%u1(k,i), &
                                & P%u2(k,i), merge(1, 0, P%sp(k,i))
                        end do
                    end do
                case (2)
                    read(u_in,*) op, nq, na, dt
                    allocate(x(nq))
                    call read_law(u_in, na)
                    read(u_in,*) x
                    call gsd_vtable_new_law(vt)
                    write(u_out,'(A,I3)') 'op', op
                    write(u_out,'(*(ES26.17E3))') (gsd_advance(vt, sput_law, x(i), dt), i = 1, nq)
                    deallocate(x)
                case (3)
                    read(u_in,*) op, na, dt
                    call read_law(u_in, na)
                    call gsd_sputter(ch, vt, N, M, dt, out1, changed)
                    write(u_out,'(A,I3)') 'op', op
                    write(u_out,'(*(ES26.17E3))') N(1:nb), M(1:nb), out1, merge(1d0, 0d0, changed)
                case (4)
                    read(u_in,*) op, ns, dt, alpha
                    allocate(x(ns), y(ns))
                    read(u_in,*) x
                    read(u_in,*) y
                    call gsd_explode(ch, N, M, ns, x, y, dt, alpha, out1)
                    write(u_out,'(A,I3)') 'op', op
                    write(u_out,'(*(ES26.17E3))') N(1:nb), M(1:nb), out1
                    deallocate(x, y)
                case (5)
                    read(u_in,*) op, mass, a_lo, a_hi, alpha
                    call gsd_deposit_power_law(ch, mass, a_lo, a_hi, alpha, a1, a2, below, above)
                    write(u_out,'(A,I3)') 'op', op
                    write(u_out,'(*(ES26.17E3))') a1(1:nb), a2(1:nb), below, above
                case (6)
                    read(u_in,*) op, ns, dt
                    allocate(x(ns), y(ns))
                    read(u_in,*) x
                    read(u_in,*) y
                    call gsd_pieces(ch, N(1:nb), M(1:nb), P)
                    call gsd_sink_samples(ch, ns, x, y, kk)
                    call gsd_survival(ch, P, N(1:nb), kk, dt, a3, a4)
                    write(u_out,'(A,I3)') 'op', op
                    write(u_out,'(*(ES26.17E3))') a3(1:nb), a4(1:nb)
                    deallocate(x, y)
                case (7)
                    read(u_in,*) op, j, T, nz
                    allocate(zz(nz), nn(nz))
                    read(u_in,*) zz
                    read(u_in,*) nn
                    nel = 0d0
                    do i = 1, nz
                        do k = 1, stabs(j)%nel
                            if (stabs(j)%Z(k) == nint(zz(i)) .and. stabs(j)%iel(k) > 0) nel(stabs(j)%iel(k)) = nn(i)
                        end do
                    end do
                    call set_sputtering_law(j, T, nel)
                    write(u_out,'(A,I3)') 'op', op
                    write(u_out,'(*(ES26.17E3))') law_v(1:law_n)
                    deallocate(zz, nn)
                case (8)
                    read(u_in,*) op, nrep, na, dt
                    call read_law(u_in, na)
                    call system_clock(c0, crate)
                    do rep = 1, nrep
                        Nc(1:nb) = N(1:nb); Mc(1:nb) = M(1:nb)
                        call gsd_sputter(ch, vt, Nc, Mc, dt, out1, changed)
                    end do
                    call system_clock(c1)
                    write(u_out,'(A,I3)') 'op', op
                    write(u_out,'(*(ES26.17E3))') 1d6 * dble(c1 - c0) / dble(crate) / dble(nrep), Mc(1:nb)
                case default
                    write(*,*) 'gsd_update_test: unknown operation ', op
                    call clean_stop()
                end select
            end do
        end do
        close(u_in); close(u_out)
        gsd_closure_id = closure_save
        write(*,'(A,I6,A)') ' CALIMA GSD: update test written for', ncase, ' cases (gsd_update_test.out)'
        call clean_stop()
    contains
        subroutine read_law(u, n)
            integer, intent(in) :: u, n
            law_n = n
            read(u,*) law_la(1:n)
            read(u,*) law_v(1:n)
        end subroutine read_law
    end subroutine gsd_run_update_test

end module dust_gsd_update
