!################################################################
! dust_gsd_update: the GSD's cell operator in the dust update (NGSD=1), per RTZ substep.
!
! A chain is a maximal run of consecutive dust bins of one chemtype and one density whose mass edges touch
! (dust_gsd_pieces): a chemtype's bins on one grid make one chain. Per chain, in the mirror's
! order (pyCALIMA gsd.cell.update: collide, explode, sputter, exchange):
! 1. the Coulomb explosion (gsd_explode): a sink per moment at the rate given at sample radii, the
!    exploded mass laid down as dN/da ~ a^-GSD_ALPHA_FRAG fragments from the chain's lowest edge up to
!    the radius of half the exploded grains' mean mass, what falls below the chain to the gas. The rate
!    samples come from the precool's area-node charge (dust_interface's gsd_precool; RAMSES process 5).
!    With the disruption law (gsd_disruption_law 'seam', dust_gsd_sinks) the rate is k_{Z_top(a)+1}(a) from the
!    samples' steps where the channel at a is catastrophic ('th', 'f'), zero on 'em'. With gsd_explosion_cascade
!    (review P4) the fragments that land in bins where they explode (k dt > 1) are sunk again within the substep,
!    until they carry < CASCADE_TOL of the exploded mass.
! 2. thermal sputtering (gsd_sputter): the bins carried along da/dt(a) < 0 by the remap
!    (dust_gsd_remap), grains eroded below the chain lost; all the mass the grains lose goes back to the
!    gas, every element of the chain's unit in its mass fraction (as the mirror's cell._to_gas). With the law's
!    ion field emission (gsd_field_emission; the 'em' channel) the erosion -nu_em m_atom R(a) / (4 pi a^2 rho) joins
!    sputtering's in the same remap, on a table of GSD_NTAB_EM radii (gsd_erode).
! 3. (process 3b, gsd_growth) accretion and sublimation, last, as the mirror's exchange (dust_gsd_exchange): the
!    key element's backward-Euler root through the prepared remap, the partners and the ion stages, what grows
!    past the chain's top into its top bin (gsd_top_deposit). Before it, what 0-2 returned goes to the gas (the
!    mirror's progressive gas; the same arithmetic as the chain-end return when growth is off).
! 0. (process 4) coagulation and shattering, first, as the mirror's collide (dust_gsd_collide, with the
!    model of dust_gsd_collisions; with the area-node charge the grains' charges, process 5: gsd_coll_charges):
!    the two-moment pair transfers in MPRK22, the fragments below the chain
!    to the gas (until the PAH bins join the carbon chain, process 7). What grows past the chain's top
!    (no overflow bin before process 8) goes into the top bin, its number raised only as far as its mean
!    mass needs to stay <= the top edge (gsd_top_deposit): the mass exact, the number labelled, counted,
!    with a warning when a cell's deposit exceeds 1 % of its chain. No drift (for now).
!    The material of each chain: gsd_collisions_Chain_NN.dat; the flux quantiles: gsd_flux_quantile.dat.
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
        & gsd_pieces_select, gsd_closure_id, GSD_CLOSURE_EA, gsd_np_interp, gsd_nodes
    use dust_gsd_remap, only: gsd_vtable_t, gsd_vtable_init, gsd_vtable_new_law, gsd_advance, gsd_remap, &
        & gsd_realisable, GSD_NTAB_EM
    use dust_gsd_sinks, only: GSD_NNODE, gsd_survival, gsd_sink_samples, gsd_deposit_power_law, gsd_law_t, &
        & gsd_law_nodes, gsd_law_rate, gsd_law_speed, gsd_law_top, gsd_law_atoms, GSD_LAW_SEAM, GSD_LAW_CONTINUUM, &
        & GSD_CH_NONE, GSD_CH_TH, GSD_CH_F, GSD_CH_EM, GSD_M_C, GSD_M_SIL, GSD_RHO_PAH
    use dust_gsd_collisions, only: gsd_material_t, gsd_gas_t, GSD_NSPEED, GSD_NCH, gsd_quantile_set, &
        & gsd_coll_set, gsd_coll_nodes, gsd_coll_rates, gsd_coll_products, gsd_coll_fields, gsd_coll_ystar, &
        & gsd_coll_charges
    use dust_gsd_collide, only: gsd_collide, gsd_coll_terms, gsd_model_nodes, gsd_model_rates, &
        & gsd_model_products, GSD_COLL_ERRMAX, GSD_COLL_ATOL, gsd_coll_gate, gsd_coll_nskip
    use dust_gsd_exchange, only: gsd_exchange_init, gsd_exchange_chain, gsd_exchange_test_op, gsd_grow_t, &
        & gsd_exchange_read_test, gsd_exchange_read_state, gsd_exchange_formula, gsd_xl_key, gsd_xl_nev, &
        & GSD_XF => GSD_NFORM, GSD_XZ => GSD_ZMAX
    implicit none
    private

    real(dp), parameter, public :: GSD_ALPHA_FRAG = 3.3d0      ! fragments' dN/da ~ a^-alpha (decided 2026-11-23)
    integer, parameter :: GSD_NCHAIN_MAX = max(ndust, 1)
    integer, parameter :: GSD_NLAW_MAX = 64                     ! radii of a sputtering law

    ! The run's chains: the descriptor, its first dust bin, its velocity table, and the sputtering table
    ! (rates(radius, T, element): log10 y, node-shared with shared_tables), with the table elements' RTZ
    ! indices (0: not in the run)
    integer, public :: gsd_nchain = 0
    type(gsd_chain_t), dimension(1:GSD_NCHAIN_MAX), public :: chains
    integer, dimension(1:GSD_NCHAIN_MAX), public :: chain_d1 = 0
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

    ! the chains' materials for the collisions (gsd_collisions_Chain_NN.dat)
    type(gsd_material_t), dimension(1:GSD_NCHAIN_MAX) :: cmats

    ! The disruption law (gsd_disruption_law; dust_gsd_sinks): on ('seam') or the rule before it ('continuum'), each
    ! chain's law (gsd_law_set, from its radius tables' material) and its velocity table for the field emission
    logical, public :: gsd_law_on = .false.
    type(gsd_law_t), dimension(1:GSD_NCHAIN_MAX), public :: chain_law
    type(gsd_vtable_t), dimension(1:GSD_NCHAIN_MAX) :: vtabs_em
    ! the explosion cascade (review P4; the mirror's cell.CASCADE_TOL, CASCADE_MAX)
    real(dp), parameter :: CASCADE_TOL = 1d-8
    integer, parameter :: CASCADE_MAX = 100
    ! the channels the explosion's sink and the field emission take (gsd_law_rate's chans, GSD_CH_* = 0:3)
    logical, dimension(0:3), parameter :: CH_CATASTROPHIC = (/.false., .true., .true., .false./)
    logical, dimension(0:3), parameter :: CH_EMISSION = (/.false., .false., .false., .true./)
    ! the erosion's law (em_law): the chain's law and samples, and whether sputtering's law joins it
    type(gsd_law_t) :: em_lw
    real(dp) :: em_rho = 0d0, em_amin = 0d0
    integer :: em_ns = 0
    logical :: em_sput = .false.
    real(dp), allocatable :: em_a(:), em_la(:), em_lnk(:)
    integer, allocatable :: em_nf(:), em_cnt(:), em_off(:)

    ! Collision diagnostics (per rank): operator calls, MPRK22 steps, forced steps, calls that hit the step
    ! limit (the substep is rejected), top-bin deposits, the largest deposit as a share of its chain
    integer(kind=8), public :: gsd_coll_ncall = 0, gsd_coll_nstep = 0, gsd_coll_nforced = 0, gsd_coll_nfail = 0
    integer(kind=8), public :: gsd_top_ndep = 0
    real(dp), public :: gsd_top_share_max = 0d0
    integer :: top_nwarn = 0
    integer, parameter :: TOP_NWARN_MAX = 10
    ! The last gsd_cell_update's jumps (gsd_chain_duu, and the elements' share of dUU in dust_interface): per chain
    ! the mass [g cm^-3] of the closure's spikes the erosion carried below the chain, per element the number
    ! density [cm^-3] that mass returned to the gas
    real(dp), dimension(1:GSD_NCHAIN_MAX), public :: gsd_jump_m = 0d0
    real(dp), allocatable, dimension(:), public :: gsd_jump_el
    real(dp), parameter :: TOP_WARN = 0.01d0

    ! McKinnon+18's test kernels (gsd_update_test only): the nodes, and the kernels' constants
    integer :: tk_np = 0
    real(dp), dimension(1:2*GSD_NBMAX) :: tk_a, tk_m
    real(dp) :: tk_v = 0d0, tk_athr = 0d0, tk_alo = 0d0, tk_ahi = 0d0, tk_v0 = 0d0, tk_vc = 0d0, tk_rho = 0d0, &
        & tk_aref = 0d0

    public :: gsd_update_init, gsd_cell_update, gsd_explode, gsd_sputter, gsd_run_update_test, gsd_chain_duu, &
        & gsd_top_deposit, gsd_chain_of, gsd_law_set, gsd_explode_k, gsd_erode

    ! gsd_update_test's operations from 15 on (process 5's: the charge, dust_gsd_charging, which comes after this
    ! module in the build): set by dust_init before the test runs
    abstract interface
        subroutine gsd_test_op_i(op, u_in, u_out, ch, N, M)
            import :: gsd_chain_t, dp
            integer, intent(in) :: op, u_in, u_out
            type(gsd_chain_t), intent(in) :: ch
            real(dp), dimension(:), intent(inout) :: N, M
        end subroutine gsd_test_op_i
    end interface
    procedure(gsd_test_op_i), pointer, public :: gsd_test_op => null()

contains

    !------------------------------------------------------------
    ! The chains from the dust bins, the closure, and (thermal sputtering on) the sputtering tables
    ! (init_CALIMA_dust, after gsd_init). Stops on an unknown closure or on a table that does not match
    ! its chain.
    !------------------------------------------------------------
    subroutine gsd_update_init(myid)
        use dust_commons, only: dustbins_props, istart_chemtype, dustbins_per_chemtype, gsd_closure, &
            & gsd_sputtering, gsd_tables_dir, gsd_collisions, dust_coagulation, dust_shattering, coagulation_model, &
            & shattering_model, dust_drift_collisions, gsd_growth, gsd_disruption_law, gsd_charge_cap, gsd_field_emission
        integer, intent(in) :: myid
        integer :: jj, ii1, nbc, i, k, d1, nch_ct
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
        ! the disruption law: its rule and charge cap (each chain's law: gsd_law_set, once its material is known)
        select case (trim(gsd_disruption_law))
        case ('seam')
            gsd_law_on = .true.
        case ('continuum')
            gsd_law_on = .false.
        case default
            if (myid == 1) write(*,*) 'ERROR: gsd_disruption_law must be seam or continuum, not ', &
                & trim(gsd_disruption_law)
            call clean_stop()
        end select
        if (trim(gsd_charge_cap) /= 'law' .and. trim(gsd_charge_cap) /= 'none') then
            if (myid == 1) write(*,*) 'ERROR: gsd_charge_cap must be law or none, not ', trim(gsd_charge_cap)
            call clean_stop()
        end if
        if (gsd_law_on .and. gsd_field_emission) then
            do jj = 1, gsd_nchain
                call gsd_vtable_init(vtabs_em(jj), chains(jj), GSD_NTAB_EM)
            end do
        end if
        if (gsd_collisions) then
            ! a chemtype whose bins make several chains would not collide, nor pass products, across the gap
            do jj = 1, ndchemtype
                ii1 = istart_chemtype(jj)
                nch_ct = 0
                do i = 1, gsd_nchain
                    if (chain_d1(i) >= ii1 .and. chain_d1(i) <= ii1 + dustbins_per_chemtype(jj) - 1) nch_ct = nch_ct + 1
                end do
                if (nch_ct > 1) then
                    if (myid == 1) write(*,'(A,I3,A,I3,A)') ' ERROR: NGSD=1 coagulation/shattering: chemtype', jj, &
                        & ' has', nch_ct, ' chains (its bins do not touch in mass); collisions would not cross the gap'
                    call clean_stop()
                end if
            end do
            call read_collision_tables(myid, gsd_tables_dir)
            gsd_model_nodes => gsd_coll_nodes
            gsd_model_rates => gsd_coll_rates
            gsd_model_products => gsd_coll_products
        end if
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
            if (gsd_collisions) then
                write(*,'(A,L2,A,L2,A)') ' CALIMA GSD: grain-grain collisions by the two-moment operator (not in the '// &
                    & 'dust ODE): coagulation', dust_coagulation, ', shattering', dust_shattering, &
                    & '; MPRK22, errmax 1e-3, 2 median nodes per bin'
                write(*,'(A,I2,A)') '   Ormel & Cuzzi (2007) turbulence (exact y*) + Brownian rms, ', GSD_NSPEED, &
                    & ' shattering speeds, KT10 ejecta, a^-3.3 fragments, Chokshi threshold (F_stick 10)'
                write(*,'(A)') '   neutral grains (charges with process 5), no drift term; fragments below a chain '// &
                    & 'go to the gas; growth past the top into the top bin (no overflow bin before process 8)'
                write(*,'(A)') ' CALIMA GSD: unused with NGSD=1 coagulation/shattering: coagulation_model = '// &
                    & trim(coagulation_model)//', shattering_model = '//trim(shattering_model)// &
                    & ' (the operator is the all-pairs kernel); Youngs_modulus, Poisson_ratio, surf_energy (the chains'' '// &
                    & 'HY09 records below); slope_frag_func (the fragments are a^-3.3)'
                write(*,'(A,L2,A)') '   dust_drift_collisions =', dust_drift_collisions, &
                    & ' acts on the PAH freezing only (no drift term in the grain-grain collisions yet)'
                do jj = 1, gsd_nchain
                    write(*,'(A,I3,A,A,A,9ES11.3)') '   chain', jj, ': ', trim(cmats(jj)%name), &
                        & ' (rho c0 s v_shat P1 P_v gamma E nu) =', cmats(jj)%rho, cmats(jj)%c0, cmats(jj)%s, &
                        & cmats(jj)%v_shat, cmats(jj)%P1, cmats(jj)%P_v, cmats(jj)%gamma, cmats(jj)%E_young, cmats(jj)%nu
                end do
            end if
        end if
        ! the growth law's constants per chain (dust_gsd_exchange, process 3b)
        if (gsd_growth) call gsd_exchange_init(myid, gsd_nchain, chains, chain_d1)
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
    ! chain ic's descriptor and its first dust bin
    !------------------------------------------------------------
    subroutine gsd_chain_of(ic, ch, d1)
        integer, intent(in) :: ic
        type(gsd_chain_t), intent(out) :: ch
        integer, intent(out) :: d1
        ch = chains(ic)
        d1 = chain_d1(ic)
    end subroutine gsd_chain_of

    !------------------------------------------------------------
    ! Chain ic's disruption law for its material mat (its radius tables' code: 1 graphite, the carbon law; 2 silicate)
    ! from the namelist (dust_commons' gsd_s_inf ...; the mirror's disruption.for_material with the same changes):
    ! carbon with the PAHs' radius convention for the field term (rho_em 2.24) and q_th, silicate with its own radius
    ! and no thermodynamic limit. 'continuum': S_inf = gsd_tensile_strength, E_inf = 3e8 V/cm (the mirror's
    ! disruption.continuum). Stops on parameters the mirror's DisruptionLaw refuses.
    !------------------------------------------------------------
    subroutine gsd_law_set(myid, ic, mat)
        use dust_commons, only: gsd_s_inf, gsd_s_id, gsd_a_s, gsd_c_em, gsd_p_s, gsd_e_inf, gsd_q_th, gsd_nu_em, &
            & gsd_tensile_strength
        integer, intent(in) :: myid, ic, mat
        type(gsd_law_t) :: lw
        integer :: k
        k = min(max(mat, 1), 2)
        if (.not. gsd_law_on) then
            lw%rule = GSD_LAW_CONTINUUM
            lw%S_inf = gsd_tensile_strength
            lw%S_id = gsd_tensile_strength
            lw%a_S = 0d0
            lw%E_inf = 3d8
            lw%c_em = 0d0
            lw%q_th = 0d0
            lw%rho_em = -1d0
            chain_law(ic) = lw
            return
        end if
        lw%rule = GSD_LAW_SEAM
        lw%S_inf = gsd_s_inf(k)
        lw%S_id = gsd_s_id(k)
        lw%a_S = gsd_a_s(k)
        lw%p_S = gsd_p_s
        lw%E_inf = gsd_e_inf
        lw%c_em = gsd_c_em(k)
        lw%nu_em = gsd_nu_em
        if (k == 1) then
            lw%q_th = gsd_q_th
            lw%rho_em = GSD_RHO_PAH
            lw%m_atom = GSD_M_C
        else
            lw%q_th = 0d0
            lw%rho_em = -1d0
            lw%m_atom = GSD_M_SIL
        end if
        if (.not. lw%S_inf > 0d0 .or. lw%S_id < lw%S_inf .or. lw%a_S < 0d0 .or. .not. lw%p_S > 0d0 .or. &
            & lw%p_S > 4d0 .or. lw%E_inf < 0d0 .or. lw%c_em < 0d0 .or. lw%q_th < 0d0 .or. .not. lw%nu_em > 0d0 .or. &
            & (lw%E_inf == 0d0 .and. lw%c_em == 0d0)) then
            if (myid == 1) write(*,'(A,I3,A)') ' ERROR: the disruption law of chain', ic, ' needs 0 < S_inf <= S_id, '// &
                & 'a_S >= 0, 0 < p_S <= 4, E_inf, c_em, q_th >= 0, nu_em > 0 and an emission term (gsd_s_inf ...)'
            call clean_stop()
        end if
        chain_law(ic) = lw
        if (myid == 1) write(*,'(A,I3,A,A,A,8ES11.3)') ' CALIMA GSD chain', ic, ': disruption law (', &
            & trim(merge('carbon  ', 'silicate', k == 1)), ') S_inf S_id a_S p_S E_inf c_em q_th nu_em =', lw%S_inf, &
            & lw%S_id, lw%a_S, lw%p_S, lw%E_inf, lw%c_em, lw%q_th, lw%nu_em
    end subroutine gsd_law_set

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
                    read(u, '(A)', err=91, end=91) line
                    if (line(1:1) /= '#') exit
                end do
                read(line, *, err=91, end=91) nbuf(1:3)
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
                read(u, *, err=91, end=91) rho_t(1)
                read(u, *, err=91, end=91) zr
                read(u, *, err=91, end=91) stabs(ic)%lT
                read(u, *, err=91, end=91) ar
                do ie = 1, stabs(ic)%nel
                    do it = 1, stabs(ic)%nT
                        read(u, *, err=91, end=91) stabs(ic)%v(:, it, ie)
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
        return
91      write(*,*) 'ERROR: cannot read the GSD table ', trim(fname), &
            & ' (truncated or malformed: merged audit CODE B9 c)'
        call clean_stop()
    end subroutine read_sputtering_tables

    !------------------------------------------------------------
    ! gsd_collisions_Chain_NN.dat of every chain (header lines #, then the material name, then rho c0 s v_shat
    ! P1 P_v gamma E_young nu, cgs: pyCALIMA's HY09 Table 2 record at the chain's density) and
    ! gsd_flux_quantile.dat (header lines #, then n_z, then z_min z_max y_max, then u(1:n_z): the mirror's
    ! velocities._QuantileTable at zero drift). Stops on a missing file or a density other than the chain's.
    !------------------------------------------------------------
    subroutine read_collision_tables(myid, dir)
        use node_shared, only: node_reader, node_bcast_r8
        integer, intent(in) :: myid
        character(len=*), intent(in) :: dir
        character(len=256) :: fname
        character(len=512) :: line
        integer :: ic, u, istat
        real(dp), dimension(9) :: c
        character(len=32) :: nm
        do ic = 1, gsd_nchain
            write(fname,'(A,A,I2.2,A)') trim(dir), 'gsd_collisions_Chain_', ic, '.dat'
            if (node_reader()) then
                open(newunit=u, file=trim(fname), status='old', action='read', iostat=istat)
                if (istat /= 0) then
                    write(*,*) 'ERROR: cannot open the GSD collision table ', trim(fname), ' (gsd_tables_dir)'
                    call clean_stop()
                end if
                do
                    read(u, '(A)', err=91, end=91) line
                    if (line(1:1) /= '#') exit
                end do
                nm = adjustl(line)
                read(u, *, err=91, end=91) c
                close(u)
            end if
            call node_bcast_r8(c, 9)
            cmats(ic)%rho = c(1); cmats(ic)%c0 = c(2); cmats(ic)%s = c(3); cmats(ic)%v_shat = c(4)
            cmats(ic)%P1 = c(5); cmats(ic)%P_v = c(6); cmats(ic)%gamma = c(7); cmats(ic)%E_young = c(8)
            cmats(ic)%nu = c(9)
            if (node_reader()) cmats(ic)%name = nm
            if (abs(cmats(ic)%rho / chains(ic)%rho - 1d0) > 1d-6) then
                if (myid == 1) write(*,'(A,A,A,2ES12.5)') ' ERROR: ', trim(fname), &
                    & ' is for another density (table, chain sgrain) ', cmats(ic)%rho, chains(ic)%rho
                call clean_stop()
            end if
        end do
        call read_quantile_row(dir)
        return
91      write(*,*) 'ERROR: cannot read the GSD table ', trim(fname), &
            & ' (truncated or malformed: merged audit CODE B9 c)'
        call clean_stop()
    end subroutine read_collision_tables

    ! gsd_flux_quantile.dat in dir (read_collision_tables; gsd_update_test)
    subroutine read_quantile_row(dir)
        use node_shared, only: node_reader, node_bcast_i, node_bcast_r8
        character(len=*), intent(in) :: dir
        character(len=256) :: fname
        character(len=512) :: line
        integer :: u, istat, nbuf(1)
        real(dp), dimension(3) :: zr
        real(dp), allocatable :: uq(:)
        write(fname,'(A,A)') trim(dir), 'gsd_flux_quantile.dat'
        if (node_reader()) then
            open(newunit=u, file=trim(fname), status='old', action='read', iostat=istat)
            if (istat /= 0) then
                write(*,*) 'ERROR: cannot open ', trim(fname), ' (gsd_tables_dir)'
                call clean_stop()
            end if
            do
                read(u, '(A)', err=91, end=91) line
                if (line(1:1) /= '#') exit
            end do
            read(line, *, err=91, end=91) nbuf(1)
        end if
        call node_bcast_i(nbuf, 1)
        allocate(uq(nbuf(1)))
        if (node_reader()) then
            read(u, *, err=91, end=91) zr
            read(u, *, err=91, end=91) uq
            close(u)
        end if
        call node_bcast_r8(zr, 3)
        call node_bcast_r8(uq, nbuf(1))
        call gsd_quantile_set(nbuf(1), zr(1), zr(2), zr(3), uq)
        deallocate(uq)
        return
91      write(*,*) 'ERROR: cannot read the GSD table ', trim(fname), &
            & ' (truncated or malformed: merged audit CODE B9 c)'
        call clean_stop()
    end subroutine read_quantile_row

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
    ! One cell, one substep dt [s] (compute_dust_update, NGSD=1), per chain: coagulation and shattering
    ! (gsd_collisions; the cell's gas g), the top-bin deposit of what grew past the chain, the Coulomb explosion,
    ! thermal sputtering at the gas temperature T [K] (every chain's law from the gas at the operator's start),
    ! the return of what they took to the gas, then (gr: gsd_growth) the exchange on the gas as it stands (chains
    ! that share an element take it in chain order, as the mirror) and the top-bin deposit of what it grew past
    ! the chain. rho_dust(1:ndust) [g cm^-3], nt_dust(1:ndust) (the dust bins' Ntilde [g cm^-3]) and
    ! nElement(1:n_elements) [cm^-3] are updated; a chain the substep leaves unchanged is not written. ok <- false
    ! if a chain's collisions did not reach dt in GSD_COLL_MAXSTEPS steps, or its exchange would take a partner
    ! element below zero (RTZ then halves its substep and redoes it from the cell's state). With trace (the
    ! single-cell replay), a line per chain's collisions, explosion and exchange.
    !------------------------------------------------------------
    subroutine gsd_cell_update(rho_dust, nt_dust, nElement, T, dt, g, ok, trace, xn, xa, xk, za, zm, zs, gr, &
            & xc, xf, xs, xo, xl)
        ! xn, xa, xk: the Coulomb-explosion samples of the precool (gsd_coulomb_explosion: per chain ic, xn(ic)
        ! radii xa(:, ic) [cm], increasing, and rates xk(:, ic) [s^-1]); za, zm, zs: every dust bin's area node [cm]
        ! and its <Z> and sigma there (gsd_charged_collisions); gr: the growth's inputs, and its stage changes out
        ! (dust_gsd_exchange's gsd_grow_t: every return adds n x0(e, :), an exchange its own). With the disruption law
        ! (gsd_law_on) xc, xf, xs, xo, xl: the samples' channels and steps (dustbin_types' gsd_xc ...): the explosion's
        ! sink from them on the catastrophic channels, and with gsd_field_emission the 'em' channel's erosion with
        ! sputtering's where a sample of that channel has a rate (the mirror's DisruptionSamples.has)
        use dust_commons, only: dustbins_props, gsd_sputtering, gsd_collisions, dust_coagulation, dust_shattering, &
            & gsd_coulomb_explosion, gsd_charged_collisions, gsd_growth, gsd_explosion_cascade, gsd_field_emission
        real(dp), dimension(:), intent(inout) :: rho_dust, nt_dust, nElement
        real(dp), intent(in) :: T, dt
        type(gsd_gas_t), intent(in) :: g
        logical, intent(out) :: ok
        logical, intent(in) :: trace
        integer, dimension(:), intent(in), optional :: xn
        real(dp), dimension(:,:), intent(in), optional :: xa, xk
        real(dp), dimension(:), intent(in), optional :: za, zm, zs
        type(gsd_grow_t), intent(inout), optional :: gr
        integer, dimension(:,:), intent(in), optional :: xc, xf, xs, xo
        real(dp), dimension(:,:), intent(in), optional :: xl
        real(dp), dimension(1:GSD_NBMAX) :: N, M, N0c, M0c
        real(dp), dimension(1:n_elements) :: n0
        real(dp), dimension(0:GSD_NNODE,1:GSD_NBMAX) :: knode
        real(dp) :: dM, oN, oM, sinkM, worst, share, dn, jm
        integer :: ic, i, d, k, e, nb, nsteps, nforced, d1, zt, ns
        logical :: changed, cok, expl, grow, xch, lawx, emit
        ok = .true.
        expl = gsd_coulomb_explosion .and. present(xn)
        lawx = expl .and. gsd_law_on .and. present(xl)
        grow = gsd_growth .and. present(gr)
        if (.not. allocated(gsd_jump_el)) allocate(gsd_jump_el(1:n_elements))
        gsd_jump_m = 0d0
        gsd_jump_el = 0d0
        if (.not. (gsd_sputtering .or. gsd_collisions .or. expl .or. grow)) return
        n0 = nElement(1:n_elements)
        do ic = 1, gsd_nchain
            nb = chains(ic)%nb
            do i = 1, nb
                d = chain_d1(ic) + i - 1
                N(i) = nt_dust(d) / dustbins_props(d)%mgrain
                M(i) = rho_dust(d)
            end do
            changed = .false.
            dM = 0d0
            if (gsd_collisions .and. any(N(1:nb) > 0d0)) then
                N0c(1:nb) = N(1:nb); M0c(1:nb) = M(1:nb)
                call gsd_coll_set(cmats(ic), dust_shattering, dust_coagulation, chains(ic)%a_e(0), g)
                if (gsd_charged_collisions .and. present(zm)) then
                    d = chain_d1(ic)
                    call gsd_coll_charges(nb, za(d:d + nb - 1), zm(d:d + nb - 1), zs(d:d + nb - 1))
                end if
                call gsd_collide(chains(ic), N(1:nb), M(1:nb), dt, .false., GSD_ALPHA_FRAG, GSD_COLL_ERRMAX, &
                    & GSD_COLL_ATOL, oN, oM, sinkM, nsteps, nforced, worst, cok)
                gsd_coll_ncall = gsd_coll_ncall + 1
                gsd_coll_nstep = gsd_coll_nstep + nsteps
                gsd_coll_nforced = gsd_coll_nforced + nforced
                if (.not. cok) then
                    gsd_coll_nfail = gsd_coll_nfail + 1
                    ok = .false.
                    return
                end if
                call gsd_top_deposit(chains(ic), N(1:nb), M(1:nb), oN, oM, share)
                if (trace) write(*,'(A,I3,2I8,*(ES25.16E3))') 'GSD4 coll ', ic, nsteps, nforced, worst, oN, oM, sinkM
                dM = sinkM
                changed = any(N(1:nb) /= N0c(1:nb)) .or. any(M(1:nb) /= M0c(1:nb))
            end if
            emit = .false.
            if (expl) then
                ns = xn(ic)
                if (ns > 0 .and. lawx) then
                    ! the law: the rate at the sink's nodes from the samples' steps, the catastrophic channels only
                    ! (skipped as below where max(k) dt <= 1e-20)
                    call gsd_law_nodes(chains(ic), chain_law(ic), ns, xa(1:ns, ic), xf(1:ns, ic), xs(1:ns, ic), &
                        & xo(1:ns, ic), xl(:, ic), CH_CATASTROPHIC, knode)
                    if (maxval(knode(:, 1:nb)) * dt > 1d-20) then
                        call gsd_explode_k(chains(ic), N, M, knode, dt, GSD_ALPHA_FRAG, gsd_explosion_cascade, sinkM)
                        if (trace) write(*,'(A,I3,*(ES25.16E3))') 'GSD5 expl out ', ic, sinkM, N(1:nb), M(1:nb)
                        dM = dM + sinkM
                        changed = .true.
                    end if
                    if (gsd_field_emission) then
                        do k = 1, ns
                            if (xc(k, ic) /= GSD_CH_EM) cycle
                            if (xk(k, ic) > 0d0) emit = .true.
                            if (xs(k, ic) > 0) then
                                if (maxval(xl(xo(k, ic) + 1:xo(k, ic) + xs(k, ic), ic)) > log(1d-300)) emit = .true.
                            end if
                        end do
                    end if
                else if (ns > 0) then
                    ! (the mirror explodes wherever a rate is > 0; at max(k) dt <= 1e-20 the sink and its fragments
                    ! change N and M by less than 1e-20 of themselves, below their round-off: skipped)
                    if (maxval(xk(1:ns, ic)) * dt > 1d-20) then
                        call gsd_explode(chains(ic), N, M, ns, xa(1:ns, ic), xk(1:ns, ic), dt, &
                            & GSD_ALPHA_FRAG, sinkM, gsd_explosion_cascade)
                        if (trace) write(*,'(A,I3,*(ES25.16E3))') 'GSD5 expl out ', ic, sinkM, N(1:nb), M(1:nb)
                        dM = dM + sinkM
                        changed = .true.
                    end if
                end if
            end if
            if (emit) then
                ! the field emission's erosion, with thermal sputtering's in the same remap (the mirror's one remap)
                if (gsd_sputtering) call set_sputtering_law(ic, T, n0)
                call gsd_erode(chains(ic), vtabs_em(ic), chain_law(ic), N, M, dt, xn(ic), xa(1:xn(ic), ic), &
                    & xf(1:xn(ic), ic), xs(1:xn(ic), ic), xo(1:xn(ic), ic), xl(:, ic), gsd_sputtering, sinkM, cok, jm)
                if (trace) write(*,'(A,I3,*(ES25.16E3))') 'GSD5 emit out ', ic, sinkM, N(1:nb), M(1:nb)
                if (cok) then
                    dM = dM + sinkM
                    changed = .true.
                    gsd_jump_m(ic) = jm
                end if
            else if (gsd_sputtering) then
                call set_sputtering_law(ic, T, n0)
                call gsd_sputter(chains(ic), vtabs(ic), N, M, dt, sinkM, cok, jm)
                if (cok) then
                    dM = dM + sinkM
                    changed = .true.
                    gsd_jump_m(ic) = jm
                end if
            end if
            ! the lost mass back to the gas, every element of the unit in its mass fraction (and, with growth, into
            ! its ion stages in their fractions at the operator's start)
            if (changed) then
                associate(bin => dustbins_props(chain_d1(ic)))
                    do k = 1, bin%nelements
                        e = bin%el_index(k)
                        dn = dM * bin%el_mfractions(k) / bin%el_atomic_masses_g(k)
                        nElement(e) = nElement(e) + dn
                        if (grow) gr%dS(e,:) = gr%dS(e,:) + dn * gr%x0(e,:)
                        gsd_jump_el(e) = gsd_jump_el(e) + gsd_jump_m(ic) * bin%el_mfractions(k) &
                            & / bin%el_atomic_masses_g(k)
                    end do
                end associate
            end if
            if (grow) then
                d1 = chain_d1(ic)
                zt = gr%zt(ic)
                call gsd_exchange_chain(ic, chains(ic), vtabs(ic), N(1:nb), M(1:nb), nElement, gr%x0, T, gr%n_H, dt, &
                    & gr%Td(d1:d1 + nb - 1), gr%fb(d1:d1 + nb - 1), gr%astar(d1:d1 + nb - 1), &
                    & gr%D(d1:d1 + nb - 1, 0:zt), zt, gr%charged(ic), gr%dS, gr%upt, oN, oM, xch, cok, trace, jm)
                if (.not. cok) then
                    ok = .false.
                    return
                end if
                if (xch) then
                    call gsd_top_deposit(chains(ic), N(1:nb), M(1:nb), oN, oM, share)
                    changed = .true.
                    ! a spike that sublimated below the chain: its jump, as the erosion's (merged audit CODE B1; the
                    ! exchange returned its mass to the gas by the formula, as the bin's mass fractions give)
                    if (jm > 0d0) then
                        gsd_jump_m(ic) = gsd_jump_m(ic) + jm
                        associate(bin => dustbins_props(chain_d1(ic)))
                            do k = 1, bin%nelements
                                e = bin%el_index(k)
                                gsd_jump_el(e) = gsd_jump_el(e) + jm * bin%el_mfractions(k) / bin%el_atomic_masses_g(k)
                            end do
                        end associate
                    end if
                end if
            end if
            if (.not. changed) cycle
            do i = 1, chains(ic)%nb
                d = chain_d1(ic) + i - 1
                rho_dust(d) = M(i)
                nt_dust(d) = N(i) * dustbins_props(d)%mgrain
            end do
        end do
    end subroutine gsd_cell_update

    !------------------------------------------------------------
    ! What grew past the chain's top (coagulation, accretion; oN [cm^-3], oM [g cm^-3]) into the top bin, until the
    ! overflow bin (process 8): N_top, M_top += oN, oM, then N_top raised to M_top/m_max if its mean mass would
    ! exceed the top edge. The mass is exact; the number is labelled (the true grains are heavier). Counted, and a
    ! warning (the first TOP_NWARN_MAX per rank) when the deposit exceeds TOP_WARN of the chain's mass.
    ! share <- oM / the chain's mass after the deposit.
    !------------------------------------------------------------
    subroutine gsd_top_deposit(ch, N, M, oN, oM, share)
        type(gsd_chain_t), intent(in) :: ch
        real(dp), dimension(:), intent(inout) :: N, M
        real(dp), intent(in) :: oN, oM
        real(dp), intent(out) :: share
        integer :: nb
        nb = ch%nb
        share = 0d0
        if (.not. oM > 0d0) return
        N(nb) = N(nb) + oN
        M(nb) = M(nb) + oM
        N(nb) = max(N(nb), M(nb) / ch%m_e(nb))
        share = oM / sum(M(1:nb))
        gsd_top_ndep = gsd_top_ndep + 1
        gsd_top_share_max = max(gsd_top_share_max, share)
        if (share > TOP_WARN .and. top_nwarn < TOP_NWARN_MAX) then
            top_nwarn = top_nwarn + 1
            write(*,'(A,ES10.3,A,ES10.3,A)') ' CALIMA GSD WARNING: growth past the chain top: ', share, &
                & ' of the chain''s mass deposited in its top bin (number labelled; overflow bin: process 8). '// &
                & 'Largest so far ', gsd_top_share_max, ' (only the first 10 warnings per rank are printed)'
        end if
    end subroutine gsd_top_deposit

    !------------------------------------------------------------
    ! The operator's share of RTZ's dUU: the largest relative change of a chain's total mass between the
    ! dust bins' masses rho0 and rho1 (1:ndust) [g cm^-3], against that total plus the trace floor
    ! floor(1:ndust) of its bins (the ODE's x_trace times the mass the chain's scarcest element could
    ! make). Not the bins one by one: the operator is exact at any dt for coefficients held over the
    ! substep, and a bin (or a nearly empty chain) whose grains sit at its lower edge empties at any dt,
    ! an O(1) change no shorter substep reduces; its coupling to the rest of the cell is the mass it
    ! returns, which the chains' totals and the elements measure.
    ! Without the last gsd_cell_update's jumps (gsd_jump_m): a spike of the closure (a bin's grains at one
    ! radius) that the erosion carries below the chain leaves whole at the moment it reaches the edge, a jump
    ! of the chain's mass in whichever substep holds that moment. Counted, a shorter substep that stops
    ! short of the edge is accepted and the next is rejected again, without end (the field emission's
    ! erosion fronts at 1e7 K: substeps of 1e-4 s until loopcnt_limit). The elements it returns are left out
    ! likewise (dust_interface).
    !------------------------------------------------------------
    real(dp) function gsd_chain_duu(rho0, rho1, floor)
        real(dp), dimension(:), intent(in) :: rho0, rho1, floor
        integer :: ic, d1, d2
        gsd_chain_duu = 0d0
        do ic = 1, gsd_nchain
            d1 = chain_d1(ic); d2 = d1 + chains(ic)%nb - 1
            gsd_chain_duu = max(gsd_chain_duu, abs(sum(rho1(d1:d2)) - sum(rho0(d1:d2)) + gsd_jump_m(ic)) &
                & / (sum(rho0(d1:d2)) + floor(d1) + 1d-60))
        end do
    end function gsd_chain_duu

    !------------------------------------------------------------
    ! Thermal sputtering of one chain over dt [s] along the current law (set_sputtering_law, or the
    ! test's): N, M updated, dMgas the mass the grains lost [g cm^-3], changed false if the law moves no
    ! grain by more than 1e-14 of the chain's lowest edge (then N, M are left as they are; the mirror's
    ! remap returns them to round-off)
    !------------------------------------------------------------
    subroutine gsd_sputter(ch, vt, N, M, dt, dMgas, changed, jumpM)
        type(gsd_chain_t), intent(in) :: ch
        type(gsd_vtable_t), intent(inout) :: vt
        real(dp), dimension(:), intent(inout) :: N, M
        real(dp), intent(in) :: dt
        real(dp), intent(out) :: dMgas
        logical, intent(out) :: changed
        real(dp), intent(out), optional :: jumpM
        type(gsd_pieces_t) :: P
        real(dp), dimension(1:GSD_NBMAX) :: N1, M1
        real(dp) :: lost, oN, oM, tiny, jm
        integer :: nb
        nb = ch%nb
        dMgas = 0d0
        changed = .false.
        if (present(jumpM)) jumpM = 0d0
        if (law_n == 0) return
        if (maxval(abs(law_v(1:law_n))) * dt <= 1d-14 * ch%a_e(0)) return
        if (.not. any(N(1:nb) > 0d0)) return
        tiny = 1d-30 * max(sum(N(1:nb)), 1d-300)
        call gsd_pieces(ch, N(1:nb), M(1:nb), P)
        call gsd_vtable_new_law(vt)
        call gsd_remap(ch, P, vt, sput_law, dt, N1, M1, lost, oN, oM, jm)
        call gsd_realisable(ch, N1, M1, tiny)
        dMgas = sum(M(1:nb)) - sum(M1(1:nb))
        N(1:nb) = N1(1:nb)
        M(1:nb) = M1(1:nb)
        changed = .true.
        if (present(jumpM)) jumpM = jm
    end subroutine gsd_sputter

    !------------------------------------------------------------
    ! The Coulomb explosion of one chain over dt [s] at the rate k_s [s^-1] given at ns radii a_s [cm]
    ! (increasing; log-linear between them, constant beyond: gsd_sink_samples): gsd_explode_k. N, M updated; to_gas
    ! the mass [g cm^-3] that falls below the chain (the mirror's gsd.cell._explode, route 'fragments');
    ! cascade (default false): the explosion cascade
    !------------------------------------------------------------
    subroutine gsd_explode(ch, N, M, ns, a_s, k_s, dt, alpha, to_gas, cascade)
        type(gsd_chain_t), intent(in) :: ch
        real(dp), dimension(:), intent(inout) :: N, M
        integer, intent(in) :: ns
        real(dp), dimension(:), intent(in) :: a_s, k_s
        real(dp), intent(in) :: dt, alpha
        real(dp), intent(out) :: to_gas
        logical, intent(in), optional :: cascade
        real(dp), dimension(0:GSD_NNODE,1:GSD_NBMAX) :: k
        logical :: casc
        to_gas = 0d0
        if (.not. any(k_s(1:ns) > 0d0)) return
        casc = .false.
        if (present(cascade)) casc = cascade
        call gsd_sink_samples(ch, ns, a_s, k_s, k)
        call gsd_explode_k(ch, N, M, k, dt, alpha, casc, to_gas)
    end subroutine gsd_explode

    !------------------------------------------------------------
    ! The Coulomb explosion of one chain over dt [s] at the rate k(0:GSD_NNODE, i) [s^-1] at bin i's sink nodes
    ! (gsd_survival): the per-moment sink, then the exploded mass of each bin as a^-alpha fragments from the chain's
    ! lowest edge to the radius of half the exploded grains' mean mass. N, M updated; to_gas the mass [g cm^-3] that
    ! falls below the chain (or above it). With cascade (review P4; the mirror's Options.explosion_cascade) the
    ! fragments that land in bins where they explode (their own surviving mass below e^-1, k dt > 1) are sunk again
    ! at the same rates over the same dt, and their fragments in turn, until those carry at most CASCADE_TOL of the
    ! exploded mass (or CASCADE_MAX generations); the fragments of the other bins and the survivors stay. Where no
    ! fragment lands on an exploding grain the result is the single pass's, bit for bit.
    !------------------------------------------------------------
    subroutine gsd_explode_k(ch, N, M, k, dt, alpha, cascade, to_gas)
        type(gsd_chain_t), intent(in) :: ch
        real(dp), dimension(:), intent(inout) :: N, M
        real(dp), dimension(0:,:), intent(in) :: k
        real(dp), intent(in) :: dt, alpha
        logical, intent(in) :: cascade
        real(dp), intent(out) :: to_gas
        type(gsd_pieces_t) :: P
        real(dp), dimension(1:GSD_NBMAX) :: fN, fM, dN, dM, sN, sM, xN, xM, gN, gM
        real(dp), dimension(1:GSD_NBMAX,1:GSD_NBMAX) :: partN, partM
        logical, dimension(1:GSD_NBMAX) :: hot
        real(dp) :: total, gas
        integer :: i, j, nb, np, it
        nb = ch%nb
        to_gas = 0d0
        call gsd_pieces(ch, N(1:nb), M(1:nb), P)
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
        call fragments(dN, dM, np, gas)
        to_gas = to_gas + gas
        if (cascade) then
            total = sum(dM(1:nb))
            do it = 1, CASCADE_MAX
                if (np == 0) exit
                gN(1:nb) = 0d0; gM(1:nb) = 0d0
                do j = 1, np
                    gN(1:nb) = gN(1:nb) + partN(1:nb, j)
                    gM(1:nb) = gM(1:nb) + partM(1:nb, j)
                end do
                call gsd_pieces(ch, gN(1:nb), gM(1:nb), P)
                call gsd_survival(ch, P, gN(1:nb), k, dt, fN, fM)
                sN(1:nb) = gN(1:nb) * fN(1:nb)
                sM(1:nb) = gM(1:nb) * fM(1:nb)
                xN(1:nb) = gN(1:nb) - sN(1:nb)
                xM(1:nb) = gM(1:nb) - sM(1:nb)
                hot(1:nb) = gM(1:nb) > 0d0 .and. sM(1:nb) < exp(-1d0) * gM(1:nb)
                if (sum(gM(1:nb), mask=hot(1:nb)) <= CASCADE_TOL * total) exit
                ! the fragments of the other bins and the survivors of the hot ones stay; the rest explode again
                do i = 1, nb
                    if (hot(i)) then
                        N(i) = N(i) + sN(i)
                        M(i) = M(i) + sM(i)
                        if (xM(i) > 0d0 .and. xN(i) <= 0d0) then
                            M(i) = M(i) + xM(i)
                            xM(i) = 0d0
                        end if
                    else
                        N(i) = N(i) + gN(i)
                        M(i) = M(i) + gM(i)
                        xN(i) = 0d0
                        xM(i) = 0d0
                    end if
                end do
                call fragments(xN, xM, np, gas)
                to_gas = to_gas + gas
            end do
        end if
        do j = 1, np
            N(1:nb) = N(1:nb) + partN(1:nb, j)
            M(1:nb) = M(1:nb) + partM(1:nb, j)
        end do
    contains
        ! the fragments of the grains exploded in each bin (eN, eM) into partN/partM(:, 1:npart), the mass below and
        ! above the chain in gas_out (the mirror's cell._fragments)
        subroutine fragments(eN, eM, npart, gas_out)
            real(dp), dimension(:), intent(in) :: eN, eM
            integer, intent(out) :: npart
            real(dp), intent(out) :: gas_out
            real(dp) :: m_bar, a_hi, a_lo, below, above
            integer :: ib
            npart = 0
            gas_out = 0d0
            a_lo = ch%a_e(0)
            do ib = 1, nb
                if (.not. eM(ib) > 0d0) cycle
                m_bar = min(max(eM(ib) / eN(ib), ch%m_e(ib-1)), ch%m_e(ib))
                a_hi = (3d0 * (0.5d0 * m_bar) / (4d0 * acos(-1d0) * ch%rho))**(1d0/3d0)
                if (a_hi <= a_lo) then
                    gas_out = gas_out + eM(ib)
                    cycle
                end if
                npart = npart + 1
                call gsd_deposit_power_law(ch, eM(ib), a_lo, a_hi, alpha, partN(:, npart), partM(:, npart), below, &
                    & above)
                gas_out = gas_out + below + above
            end do
        end subroutine fragments
    end subroutine gsd_explode_k

    !------------------------------------------------------------
    ! The ion field emission's erosion of one chain over dt [s], with thermal sputtering's (sput: the current law,
    ! set_sputtering_law) in one remap (the mirror's cell.update: sputter with adot = erosion + _emission_speed, on
    ! EMISSION_TABLE_POINTS radii): da/dt = v_sput(a) + gsd_law_speed(law, a, R(a), rho), R(a) the law's rate on the
    ! 'em' channel from the ns samples (a_s, nf, cnt, off, lnk: gsd_law_rate). vt: the chain's table of GSD_NTAB_EM
    ! radii. N, M updated, dMgas the mass the grains lost [g cm^-3], changed false if nothing moved (no grains).
    !------------------------------------------------------------
    subroutine gsd_erode(ch, vt, law, N, M, dt, ns, a_s, nf, cnt, off, lnk, sput, dMgas, changed, jumpM)
        type(gsd_chain_t), intent(in) :: ch
        type(gsd_vtable_t), intent(inout) :: vt
        type(gsd_law_t), intent(in) :: law
        real(dp), dimension(:), intent(inout) :: N, M
        real(dp), intent(in) :: dt
        integer, intent(in) :: ns
        real(dp), dimension(:), intent(in) :: a_s, lnk
        integer, dimension(:), intent(in) :: nf, cnt, off
        logical, intent(in) :: sput
        real(dp), intent(out) :: dMgas
        logical, intent(out) :: changed
        real(dp), intent(out), optional :: jumpM
        type(gsd_pieces_t) :: P
        real(dp), dimension(1:GSD_NBMAX) :: N1, M1
        real(dp) :: lost, oN, oM, tiny, jm
        integer :: nb, nl
        nb = ch%nb
        dMgas = 0d0
        changed = .false.
        if (present(jumpM)) jumpM = 0d0
        if (.not. any(N(1:nb) > 0d0)) return
        ! the erosion's law (em_law) from this chain's samples
        if (.not. allocated(em_a)) allocate(em_a(1), em_la(1), em_nf(1), em_cnt(1), em_off(1), em_lnk(1))
        if (size(em_a) < ns) then
            deallocate(em_a, em_la, em_nf, em_cnt, em_off)
            allocate(em_a(ns), em_la(ns), em_nf(ns), em_cnt(ns), em_off(ns))
        end if
        nl = 0
        if (ns > 0) nl = maxval(off(1:ns) + cnt(1:ns))
        if (size(em_lnk) < max(nl, 1)) then
            deallocate(em_lnk)
            allocate(em_lnk(max(nl, 1)))
        end if
        em_lw = law
        em_rho = ch%rho
        em_amin = ch%a_e(0)
        em_ns = ns
        em_a(1:ns) = a_s(1:ns)
        em_la(1:ns) = log(a_s(1:ns))
        em_nf(1:ns) = nf(1:ns)
        em_cnt(1:ns) = cnt(1:ns)
        em_off(1:ns) = off(1:ns)
        if (nl > 0) em_lnk(1:nl) = lnk(1:nl)
        em_sput = sput .and. law_n > 0
        tiny = 1d-30 * max(sum(N(1:nb)), 1d-300)
        call gsd_pieces(ch, N(1:nb), M(1:nb), P)
        call gsd_vtable_new_law(vt)
        call gsd_remap(ch, P, vt, em_law, dt, N1, M1, lost, oN, oM, jm)
        call gsd_realisable(ch, N1, M1, tiny)
        dMgas = sum(M(1:nb)) - sum(M1(1:nb))
        N(1:nb) = N1(1:nb)
        M(1:nb) = M1(1:nb)
        changed = .true.
        if (present(jumpM)) jumpM = jm
    end subroutine gsd_erode

    ! the erosion's velocity at radius a (gsd_erode): sputtering's (em_sput) plus the field emission's
    real(dp) function em_law(a, lna)
        real(dp), intent(in) :: a, lna
        real(dp) :: r
        em_law = 0d0
        if (em_sput) em_law = sput_law(a, lna)
        r = gsd_law_rate(em_lw, em_rho, em_amin, em_ns, em_a, em_la, em_nf, em_cnt, em_off, em_lnk, CH_EMISSION, a)
        em_law = em_law + gsd_law_speed(em_lw, a, r, em_rho)
    end function em_law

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
    ! The collisions (process 4); each is followed by a model block (read_coll_model): a line with the model
    ! (1: dust_gsd_collisions, then a line T n_H v_turb L rho_gas mu x_ion shat coag and a line rho c0 s v_shat
    ! P1 P_v gamma E_young nu; 2: McKinnon+18's Fig. 15 shattering, then v a_thr a_lo a_hi; 3: their Fig. 16
    ! coagulation, then v0 v_coag rho a_ref; 4: model 1 with the grains' charges, then lines n, a*(1:n), <Z>(1:n),
    ! sigma(1:n), as gsd_coll_charges):
    !   9                                            -> the nodes: per bin m(1:2) w(1:2) wid(1:2)
    !  10 nst  model  St(nst)                        -> y*(St); then per node pair p <= q: dV v_mean K_shat v_imp(4) v_coag K_stick
    !  11      model                                 -> per pair p <= q and channel: K rem(2) frag(2) ahi(2) alo(2)
    !  12 gate h model                               -> the terms for a step h (the gate's): F (rows 0:nb+1, per donor), L, H
    !  13 dt errmax atol top gate model              -> collide (top: the top deposit): N, M, oN, oM, sink, nsteps,
    !                                                   nforced, worst, ok
    !  14 nrep dt model                              -> collide repeated nrep times on copies: microseconds per call
    ! From 15 on, process 5's (dust_gsd_charging) and process 3b's: 24-26 and 29 (dust_gsd_exchange), and
    !  27 nsteps  law block, the cell lines (dust_gsd_exchange: gsd_exchange_read_state, with dt); per step a line
    !             'nx na', then (nx > 0) explosion samples a_s(nx), k_s(nx), (na > 0) a sputtering law (as 3)
    !                                                -> per step, gsd_cell_update's order on the case's chain with the
    !             test's exchange constants: explode, sputter, their mass to the gas (every formula element, its
    !             stages in the fractions x), the exchange, the top deposit, the stages of the elements taken up
    !             rewritten (n0 x + dS, normalised): a line 'ok changed key nev'; N; M; the gas (nf); x (nf lines)
    !  30 nset; nset lines 'i k t power heat T_cmb'  -> the dust temperature at the CMB of a redshift (dust_gsd_optics'
    !             gsd_optics_test_op, through dust_init's gsd_test_ops): per line T_d, Pe, Pc
    ! The disruption law (dust_gsd_sinks; a law line: rule S_inf S_id a_S p_S E_inf c_em q_th nu_em rho_em m_atom, rule
    ! 1 'seam' or 2 'continuum', rho_em <= 0 the particle's own radius):
    !  31 npt; npt lines 'law line, a, N'          -> per line Z_top, the channel (GSD_CH_*: 0 none, 1 th, 2 f, 3 em)
    !  32 ns dt alpha nrep  a_s(ns), k_s(ns)       -> the explosion (gsd_explode) without and with the cascade over dt,
    !             then with the cascade and without it over nrep steps dt/nrep: per run a line N, M, the mass to the gas
    !             (the state is left as it was)
    !  33 dt alpha; a law line; 'ns nl'; a_s(ns); nf(ns); cnt(ns); lnk(nl) (the steps, offsets cumulative); 'na', a
    !     sputtering law (as 3; na = 0: none); 'nq', radii(nq)
    !                                              -> the law's rate at the sink nodes of every bin (catastrophic
    !             channels; a line per bin), the 'em' rate and the field emission's da/dt at the radii (two lines),
    !             the explosion with the cascade (N, M, to gas), then from its result the erosion (gsd_erode, the
    !             sputtering law joined where na > 0): N, M, the mass to the gas (the state is left as it was)
    ! Operations 3, 4, 13, 25 and 27 advance the case's state (a time series); the others leave it.
    !------------------------------------------------------------
    subroutine gsd_run_update_test()
        use dust_commons, only: gsd_tables_dir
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
        real(dp), dimension(1:2,1:GSD_NBMAX) :: mn, wn, wd
        real(dp), dimension(0:GSD_NBMAX+1,0:GSD_NBMAX-1) :: F
        real(dp), dimension(0:GSD_NBMAX,0:GSD_NBMAX-1) :: H
        real(dp), dimension(0:GSD_NBMAX-1) :: L
        real(dp), dimension(1:2*GSD_NBMAX) :: an, mf
        real(dp), dimension(1:GSD_NSPEED) :: vimp
        real(dp), dimension(1:GSD_NCH) :: Kch
        real(dp), dimension(2) :: rem, frag, ahi, alo
        real(dp) :: errmax, atol, alpha_f, oN, oM, sinkM, worst, share, dV, vmean, Ksh, vc, Kst
        integer :: np, q, nch, c, ip, nsteps, nforced, igate, itop, nst
        logical :: keep, cok, qex
        ! operation 27 (process 3b's time series)
        real(dp), dimension(1:n_elements,0:GSD_XZ) :: gx, gdS
        real(dp), dimension(1:GSD_NBMAX,0:GSD_XZ) :: gD
        real(dp), dimension(1:GSD_NBMAX) :: gTd, gfb, gan
        real(dp), dimension(1:n_elements) :: gn0
        real(dp), dimension(1:GSD_XF) :: gpg
        real(dp), dimension(1:GSD_XZ+1) :: gs
        integer, dimension(1:GSD_XF) :: giel, gnion
        logical, dimension(1:n_elements) :: gupt
        real(dp) :: gnh, gdM, gdn
        integer :: gnf, gzt, gnx, gstep, ge
        logical :: gch, gok
        ! operations 31-33 (the disruption law)
        real(dp) :: lv(11)
        type(gsd_law_t) :: tlaw
        type(gsd_vtable_t) :: vtem
        integer, allocatable :: tnf(:), tcnt(:), toff(:)
        real(dp), allocatable :: tl(:)

        closure_save = gsd_closure_id
        inquire(file=trim(gsd_tables_dir)//'gsd_flux_quantile.dat', exist=qex)
        if (qex) call read_quantile_row(gsd_tables_dir)
        open(newunit=u_in, file='gsd_update_test.in', status='old', action='read')
        open(newunit=u_out, file='gsd_update_test.out', status='replace', action='write')
        read(u_in,*) ncase
        do ic = 1, ncase
            read(u_in,*) icl, nb, rho
            if (nb < 1 .or. nb > GSD_NBMAX) then
                write(*,'(A,I6,A,I4,A)') ' gsd_update_test: case with ', nb, ' bins (1 to GSD_NBMAX = ', GSD_NBMAX, ')'
                call clean_stop()
            end if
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
                case (9)
                    read(u_in,*) op
                    call gsd_pieces(ch, N(1:nb), M(1:nb), P)
                    call gsd_nodes(ch, N(1:nb), M(1:nb), P, mn, wn, wd)
                    write(u_out,'(A,I3)') 'op', op
                    do i = 1, nb
                        write(u_out,'(*(ES26.17E3))') mn(1:2,i), wn(1:2,i), wd(1:2,i)
                    end do
                case (10)
                    read(u_in,*) op, nst
                    call read_coll_model(u_in, ch, keep, alpha_f)
                    allocate(x(nst))
                    read(u_in,*) x
                    write(u_out,'(A,I3)') 'op', op
                    write(u_out,'(*(ES26.17E3))') (gsd_coll_ystar(x(i)), i = 1, nst)
                    deallocate(x)
                    call test_nodes(ch, N, M, np, an, mf)
                    do i = 1, np
                        do q = i, np
                            call gsd_coll_fields(i, q, dV, vmean, Ksh, vimp, vc, Kst)
                            write(u_out,'(*(ES26.17E3))') dV, vmean, Ksh, vimp, vc, Kst
                        end do
                    end do
                case (11)
                    read(u_in,*) op
                    call read_coll_model(u_in, ch, keep, alpha_f)
                    call test_nodes(ch, N, M, np, an, mf)
                    write(u_out,'(A,I3)') 'op', op
                    ip = 0
                    do i = 1, np
                        do q = i, np
                            ip = ip + 1
                            call gsd_model_rates(i, q, ip, nch, Kch)
                            do c = 1, nch
                                call gsd_model_products(i, q, ip, c, rem, frag, ahi, alo)
                                write(u_out,'(*(ES26.17E3))') Kch(c), rem, frag, ahi, alo
                            end do
                        end do
                    end do
                case (12)
                    read(u_in,*) op, igate, dt
                    call read_coll_model(u_in, ch, keep, alpha_f)
                    gsd_coll_gate = igate == 1
                    call gsd_coll_terms(ch, N(1:nb), M(1:nb), keep, alpha_f, dt, F, L, H)
                    gsd_coll_gate = .true.
                    write(u_out,'(A,I3)') 'op', op
                    do k = 0, nb - 1
                        write(u_out,'(*(ES26.17E3))') F(0:nb+1,k)
                    end do
                    write(u_out,'(*(ES26.17E3))') L(0:nb-1)
                    do k = 0, nb - 1
                        write(u_out,'(*(ES26.17E3))') H(0:nb,k)
                    end do
                case (13)
                    read(u_in,*) op, dt, errmax, atol, itop, igate
                    call read_coll_model(u_in, ch, keep, alpha_f)
                    gsd_coll_gate = igate == 1
                    call gsd_collide(ch, N(1:nb), M(1:nb), dt, keep, alpha_f, errmax, atol, oN, oM, sinkM, nsteps, &
                        & nforced, worst, cok)
                    gsd_coll_gate = .true.
                    if (itop == 1 .and. cok) call gsd_top_deposit(ch, N(1:nb), M(1:nb), oN, oM, share)
                    write(u_out,'(A,I3)') 'op', op
                    write(u_out,'(*(ES26.17E3))') N(1:nb), M(1:nb), oN, oM, sinkM, dble(nsteps), dble(nforced), worst, &
                        & merge(1d0, 0d0, cok)
                case (14)
                    read(u_in,*) op, nrep, dt
                    call read_coll_model(u_in, ch, keep, alpha_f)
                    call system_clock(c0, crate)
                    do rep = 1, nrep
                        Nc(1:nb) = N(1:nb); Mc(1:nb) = M(1:nb)
                        call gsd_collide(ch, Nc(1:nb), Mc(1:nb), dt, keep, alpha_f, GSD_COLL_ERRMAX, GSD_COLL_ATOL, &
                            & oN, oM, sinkM, nsteps, nforced, worst, cok)
                    end do
                    call system_clock(c1)
                    write(u_out,'(A,I3)') 'op', op
                    write(u_out,'(*(ES26.17E3))') 1d6 * dble(c1 - c0) / dble(crate) / dble(nrep), dble(nsteps), &
                        & dble(gsd_coll_nskip)
                case (31)
                    read(u_in,*) op, np
                    write(u_out,'(A,I3)') 'op', op
                    do i = 1, np
                        read(u_in,*) lv(1:11), out1, mass
                        call law_from(lv, tlaw)
                        call gsd_law_top(tlaw, out1, mass, k, j)
                        write(u_out,'(2I12)') k, j
                    end do
                case (32)
                    read(u_in,*) op, ns, dt, alpha, nrep
                    allocate(x(ns), y(ns))
                    read(u_in,*) x
                    read(u_in,*) y
                    write(u_out,'(A,I3)') 'op', op
                    do k = 1, 4
                        Nc(1:nb) = N(1:nb); Mc(1:nb) = M(1:nb)
                        if (k <= 2) then
                            call gsd_explode(ch, Nc, Mc, ns, x, y, dt, alpha, out1, k == 2)
                        else
                            out1 = 0d0
                            do rep = 1, nrep
                                call gsd_explode(ch, Nc, Mc, ns, x, y, dt / dble(nrep), alpha, sinkM, k == 3)
                                out1 = out1 + sinkM
                            end do
                        end if
                        write(u_out,'(*(ES26.17E3))') Nc(1:nb), Mc(1:nb), out1
                    end do
                    deallocate(x, y)
                case (33)
                    read(u_in,*) op, dt, alpha
                    read(u_in,*) lv(1:11)
                    call law_from(lv, tlaw)
                    read(u_in,*) ns, np
                    allocate(x(ns), tnf(ns), tcnt(ns), toff(ns), tl(max(np, 1)))
                    read(u_in,*) x
                    read(u_in,*) tnf
                    read(u_in,*) tcnt
                    if (np > 0) read(u_in,*) tl(1:np)
                    toff(1) = 0
                    do i = 2, ns
                        toff(i) = toff(i - 1) + tcnt(i - 1)
                    end do
                    read(u_in,*) na
                    law_n = 0
                    if (na > 0) call read_law(u_in, na)
                    read(u_in,*) nq
                    allocate(y(nq))
                    read(u_in,*) y
                    write(u_out,'(A,I3)') 'op', op
                    call gsd_law_nodes(ch, tlaw, ns, x, tnf, tcnt, toff, tl, CH_CATASTROPHIC, kk)
                    do i = 1, nb
                        write(u_out,'(*(ES26.17E3))') kk(:, i)
                    end do
                    allocate(zz(ns))
                    zz = log(x)
                    write(u_out,'(*(ES26.17E3))') (gsd_law_rate(tlaw, ch%rho, ch%a_e(0), ns, x, zz, tnf, tcnt, toff, tl, &
                        & CH_EMISSION, y(i)), i = 1, nq)
                    write(u_out,'(*(ES26.17E3))') (gsd_law_speed(tlaw, y(i), gsd_law_rate(tlaw, ch%rho, ch%a_e(0), ns, &
                        & x, zz, tnf, tcnt, toff, tl, CH_EMISSION, y(i)), ch%rho), i = 1, nq)
                    Nc(1:nb) = N(1:nb); Mc(1:nb) = M(1:nb)
                    call gsd_explode_k(ch, Nc, Mc, kk, dt, alpha, .true., out1)
                    write(u_out,'(*(ES26.17E3))') Nc(1:nb), Mc(1:nb), out1
                    call gsd_vtable_init(vtem, ch, GSD_NTAB_EM)
                    call gsd_erode(ch, vtem, tlaw, Nc, Mc, dt, ns, x, tnf, tcnt, toff, tl, na > 0, out1, changed)
                    write(u_out,'(*(ES26.17E3))') Nc(1:nb), Mc(1:nb), out1
                    deallocate(x, y, zz, tnf, tcnt, toff, tl)
                case (24, 25, 26, 29)
                    ! process 3b's: the growth law, the exchange, settle, the cost (dust_gsd_exchange)
                    call gsd_exchange_test_op(op, u_in, u_out, ch, N(1:nb), M(1:nb), vt)
                case (27)
                    read(u_in,*) op, nsteps
                    write(u_out,'(A,I3)') 'op', op
                    call gsd_exchange_read_test(u_in, ch%rho, gnion)
                    call gsd_exchange_read_state(u_in, nb, .true., T, gnh, dt, gTd, gfb, gan, gch, gzt, gx, gD, nel)
                    call gsd_exchange_formula(0, gnf, giel, gpg)
                    do gstep = 1, nsteps
                        read(u_in,*) gnx, na
                        allocate(x(max(gnx, 1)), y(max(gnx, 1)))
                        if (gnx > 0) then
                            read(u_in,*) x(1:gnx)
                            read(u_in,*) y(1:gnx)
                        end if
                        if (na > 0) call read_law(u_in, na)
                        gn0 = nel
                        gdS = 0d0
                        gupt = .false.
                        gdM = 0d0
                        if (gnx > 0) then
                            call gsd_explode(ch, N, M, gnx, x(1:gnx), y(1:gnx), dt, GSD_ALPHA_FRAG, sinkM)
                            gdM = gdM + sinkM
                        end if
                        deallocate(x, y)
                        if (na > 0) then
                            call gsd_sputter(ch, vt, N, M, dt, sinkM, cok)
                            if (cok) gdM = gdM + sinkM
                        end if
                        do k = 1, gnf
                            ge = giel(k)
                            gdn = gdM * gpg(k)
                            nel(ge) = nel(ge) + gdn
                            gdS(ge,0:gzt) = gdS(ge,0:gzt) + gdn * gx(ge,0:gzt)
                        end do
                        call gsd_exchange_chain(0, ch, vt, N(1:nb), M(1:nb), nel, gx, T, gnh, dt, gTd, gfb, gan, &
                            & gD(1:nb,0:gzt), gzt, gch, gdS, gupt, oN, oM, changed, gok, .false.)
                        if (gok .and. changed) call gsd_top_deposit(ch, N(1:nb), M(1:nb), oN, oM, share)
                        do k = 1, gnf
                            ge = giel(k)
                            if (.not. gupt(ge)) cycle
                            gs(1:gzt + 1) = max(gn0(ge) * gx(ge,0:gzt) + gdS(ge,0:gzt), 0d0)
                            if (sum(gs(1:gzt + 1)) > 0d0) gx(ge,0:gzt) = gs(1:gzt + 1) / sum(gs(1:gzt + 1))
                        end do
                        write(u_out,'(2I3,2I6)') merge(1, 0, gok), merge(1, 0, changed), gsd_xl_key, gsd_xl_nev
                        write(u_out,'(*(ES26.17E3))') N(1:nb)
                        write(u_out,'(*(ES26.17E3))') M(1:nb)
                        write(u_out,'(*(ES26.17E3))') (nel(giel(k)), k = 1, gnf)
                        do k = 1, gnf
                            write(u_out,'(*(ES26.17E3))') gx(giel(k),0:gzt)
                        end do
                    end do
                case default
                    if (op < 15 .or. .not. associated(gsd_test_op)) then
                        write(*,*) 'gsd_update_test: unknown operation ', op
                        call clean_stop()
                    end if
                    call gsd_test_op(op, u_in, u_out, ch, N(1:nb), M(1:nb))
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

        ! a test's law line (module doc, operations 31-33)
        subroutine law_from(v, lw)
            real(dp), intent(in) :: v(11)
            type(gsd_law_t), intent(out) :: lw
            lw%rule = nint(v(1))
            lw%S_inf = v(2); lw%S_id = v(3); lw%a_S = v(4); lw%p_S = v(5); lw%E_inf = v(6); lw%c_em = v(7)
            lw%q_th = v(8); lw%nu_em = v(9); lw%rho_em = v(10); lw%m_atom = v(11)
        end subroutine law_from

        ! the current state's collision nodes, handed to the model (as gsd_coll_terms does)
        subroutine test_nodes(chn, Nn, Mn, npn, a, mm)
            type(gsd_chain_t), intent(in) :: chn
            real(dp), dimension(:), intent(in) :: Nn, Mn
            integer, intent(out) :: npn
            real(dp), dimension(:), intent(out) :: a, mm
            type(gsd_pieces_t) :: Pn
            real(dp), dimension(1:2,1:GSD_NBMAX) :: m2, w2, d2
            integer :: ii, jj
            real(dp) :: pi
            pi = acos(-1d0)
            call gsd_pieces(chn, Nn(1:chn%nb), Mn(1:chn%nb), Pn)
            call gsd_nodes(chn, Nn(1:chn%nb), Mn(1:chn%nb), Pn, m2, w2, d2)
            npn = 2 * chn%nb
            do ii = 1, chn%nb
                do jj = 1, 2
                    mm(2*(ii-1)+jj) = m2(jj,ii)
                    a(2*(ii-1)+jj) = (3d0 * m2(jj,ii) / (4d0 * pi * chn%rho))**(1d0 / 3d0)
                end do
            end do
            call gsd_model_nodes(npn, a, mm)
        end subroutine test_nodes
    end subroutine gsd_run_update_test

    !------------------------------------------------------------
    ! gsd_update_test: a collision model block (see gsd_run_update_test) for chain chn; sets the model
    ! pointers, keep (the collector: grains kept at the lowest edge) and alpha_f
    !------------------------------------------------------------
    subroutine read_coll_model(u, chn, keep, alpha_f)
        integer, intent(in) :: u
        type(gsd_chain_t), intent(in) :: chn
        logical, intent(out) :: keep
        real(dp), intent(out) :: alpha_f
        integer :: model, nzc
        real(dp), dimension(9) :: gl, ml
        real(dp), dimension(1:GSD_NBMAX) :: za, zm, zs
        type(gsd_gas_t) :: g
        type(gsd_material_t) :: mt
        read(u,*) model
        alpha_f = GSD_ALPHA_FRAG
        select case (model)
        case (1, 4)
            read(u,*) gl
            read(u,*) ml
            g%T = gl(1); g%n_H = gl(2); g%v_turb = gl(3); g%L = gl(4); g%rho_gas = gl(5); g%mu = gl(6)
            g%x_ion = gl(7)
            mt%name = 'test'
            mt%rho = ml(1); mt%c0 = ml(2); mt%s = ml(3); mt%v_shat = ml(4); mt%P1 = ml(5); mt%P_v = ml(6)
            mt%gamma = ml(7); mt%E_young = ml(8); mt%nu = ml(9)
            call gsd_coll_set(mt, gl(8) > 0.5d0, gl(9) > 0.5d0, chn%a_e(0), g)
            if (model == 4) then
                ! model 1 with the grains' charges (process 5): n, then the area nodes a(1:n), <Z>(1:n), sigma(1:n)
                read(u,*) nzc
                read(u,*) za(1:nzc)
                read(u,*) zm(1:nzc)
                read(u,*) zs(1:nzc)
                call gsd_coll_charges(nzc, za, zm, zs)
            end if
            gsd_model_nodes => gsd_coll_nodes
            gsd_model_rates => gsd_coll_rates
            gsd_model_products => gsd_coll_products
            keep = .false.
        case (2)
            read(u,*) tk_v, tk_athr, tk_alo, tk_ahi
            gsd_model_nodes => tk_nodes
            gsd_model_rates => tk_shat_rates
            gsd_model_products => tk_shat_products
            keep = .true.
        case (3)
            read(u,*) tk_v0, tk_vc, tk_rho, tk_aref
            gsd_model_nodes => tk_nodes
            gsd_model_rates => tk_coag_rates
            gsd_model_products => tk_coag_products
            keep = .true.
        case default
            write(*,*) 'gsd_update_test: unknown collision model ', model
            call clean_stop()
        end select
    end subroutine read_coll_model

    ! McKinnon et al. (2018)'s test kernels (pyCALIMA diagnostics/gsd/check_mckinnon18_tests.py): the nodes
    subroutine tk_nodes(np, a, m)
        integer, intent(in) :: np
        real(dp), dimension(:), intent(in) :: a, m
        tk_np = np
        tk_a(1:np) = a(1:np); tk_m(1:np) = m(1:np)
    end subroutine tk_nodes

    ! Fig. 15 (FullShattering): v_rel = tk_v only if both grains exceed tk_athr; both shatter entirely into
    ! a^-3.3 fragments over [tk_alo, tk_ahi]
    subroutine tk_shat_rates(p, q, ip, nch, K)
        integer, intent(in) :: p, q, ip
        integer, intent(out) :: nch
        real(dp), dimension(:), intent(out) :: K
        nch = 1
        K(1) = 0d0
        if (tk_a(p) > tk_athr .and. tk_a(q) > tk_athr) K(1) = acos(-1d0) * (tk_a(p) + tk_a(q))**2 * tk_v * 1d0
    end subroutine tk_shat_rates

    subroutine tk_shat_products(p, q, ip, c, rem, frag, ahi, alo)
        integer, intent(in) :: p, q, ip, c
        real(dp), dimension(2), intent(out) :: rem, frag, ahi, alo
        rem = 0d0
        frag(1) = tk_m(p); frag(2) = tk_m(q)
        ahi = tk_ahi; alo = tk_alo
    end subroutine tk_shat_products

    ! Fig. 16 (coag_kernel): v_rel = v0 ((a1/a_ref)^1/2 + (a2/a_ref)^1/2) head-on, sticking below tk_vc
    subroutine tk_coag_rates(p, q, ip, nch, K)
        integer, intent(in) :: p, q, ip
        integer, intent(out) :: nch
        real(dp), dimension(:), intent(out) :: K
        real(dp) :: pi, a1, a2, vrel
        pi = acos(-1d0)
        nch = 1
        a1 = (3d0 * tk_m(p) / (4d0 * pi * tk_rho))**(1d0 / 3d0)
        a2 = (3d0 * tk_m(q) / (4d0 * pi * tk_rho))**(1d0 / 3d0)
        vrel = tk_v0 * (sqrt(a1 / tk_aref) + sqrt(a2 / tk_aref))
        K(1) = 0d0
        if (vrel < tk_vc) K(1) = pi * (a1 + a2)**2 * vrel * 1d0
    end subroutine tk_coag_rates

    subroutine tk_coag_products(p, q, ip, c, rem, frag, ahi, alo)
        integer, intent(in) :: p, q, ip, c
        real(dp), dimension(2), intent(out) :: rem, frag, ahi, alo
        rem(1) = tk_m(p) + tk_m(q); rem(2) = 0d0
        frag = 0d0; ahi = 1d0; alo = 1d0
    end subroutine tk_coag_products

end module dust_gsd_update
