!################################################################
! dust_gsd_exchange: growth (accretion) and sublimation of the GSD's chains in the cell operator (NGSD=1; RAMSES
! process 3b, CALIMA_GSD_dev studies/ramses_p3b_20261208 DESIGN.md). Mirror: pyCALIMA gsd.exchange (CellLaw,
! chain_exchange, _implicit_step, _settle, sticking, ice_factor, bare_fraction_h09, available_gas) and gsd.cell
! (_exchange, the order of update).
!
! The law, per chain and substep: a grain of radius a moves as da/dt = n_k G_k(a) - E(a) ('lebourlot12':
! min(n_k G_k, cap a/3) - E), n_k the gas density of the chain's key element k.
! - Per bin b and formula element e (at the bin's T_d): the sticking alpha_e,b (the low-T_d sticking, times the
!   chemtype's gsd_growth_scale capped at 1, up to the file's T_lo; the vapour's flux-weighted evaporation
!   coefficient from T_hi; log-linear in T_d between), the ice factor s_b (of the precool's bare fraction), the
!   Coulomb factor coul_e,b = sum_z x_e,z D_z,b over the ion stages present (D_z,b from the precool's area-node P(Z),
!   dust_gsd_charging's gsd_charge_focus; neutral grains: D = 1) and the node rate
!   G_e,b = (V_F / nu_e) alpha_e,b s_b vbar_e coul_e,b / 4 at the bin's area node a*_b. 'lebourlot12': S(T) on every
!   element, no focusing.
! - G_k(a): log-log between the nodes, constant beyond them, 0 below 1e-280. E(a) = V_F J(T_d(a))
!   exp(min(theta_F N_F^-1/3 / T_d, 700)) with the file's vapour (J the channels' Hertz-Knudsen flux), T_d linear in
!   ln a through the bins' centres; 0 when every T_d is below the file's gate. The sublimation is per formula unit
!   (the user's decision of 2026-12-10, review P5; the mirror's CellLaw.E): each unit the flux J carries away takes
!   one formula unit V_F of the grain, N_F = max(4/3 pi a^3 / V_F, 1), theta_F = theta (V_F / V_u)^(2/3) (theta per
!   vapour unit V_u: the Kelvin term 2 V_F sigma / (k a)). Growth and sublimation then balance at the vapour's
!   saturation for every material whose vapour unit carries one key atom (before, per vapour unit V_u, silicate
!   balanced at V_u / V_F = 0.82 of it).
! - The key: 'reactants' argmin_e n_e sum_b area_b G_e,b (area_b = int a^2 dN of the current pieces), else (and when
!   nothing sticks) RAMSES's limit_rate argmin_e n_e / (nu_e sqrt(m_e)).
! The exchange (gsd_exchange_chain): backward Euler in n_k. With total = n_k + per_gram_k M, the root of
! R(n) = n + per_gram_k M(n) - total in -tol <= R <= 0 (tol = 1e-10 total), M(n) the chain's mass after the remap at
! n (dust_gsd_remap's prepared remap: gsd_remap_mass): from the current gas, a fixed-point step (dR/dn >= 1 brackets
! the root between the two), then the mirror's Illinois loop; R(0) >= 0 gives n = 0. The binned remap at the root
! (gsd_remap_bins, gsd_realisable); the key gas max(total - per_gram_k M, 0); every other element
! n_e - dM per_gram_e (below -1e-13 of its scale the substep is rejected: ok false; above, clamped at 0). An uptake
! comes out of the ion stages by their flux shares x_z F_z / sum x F (F_z = sum_b area alpha s D_z), a stage asked
! for more than it holds giving the excess to the others (settle); a release goes in the existing fractions.
! What grows past the chain's top is returned (oN, oM) for the caller's top deposit.
!
! The constants per chain: gsd_exchange_Chain_NN.dat in gsd_tables_dir (pyCALIMA gsd.export_exchange: rho, the
! formula, the ramp, Esmerian+26's fits, the vapour, the gate), checked against the chain (rho to 1e-12, the formula
! against dust_composition); the run's masses are RTZ's (the file's are checked to 1e-4). The procedure pointers
! (set_options): the law set-up, the low-T_d sticking, the ice factor, the available gas.
!
! gsd_update_test's operations 24-26 and 29 (gsd_exchange_test_op, through dust_gsd_update):
!   each reads its line 'op ...' (below; the outputs follow a line 'op <op>'); 24, 25 and 29 then read the law
!   block: the file (one line), 'law sticking ice co' (ice '-': the law's own), 'alpha sice0 co_density cap scale'
!   (cap < 0: none), the formula's masses [amu] and ion stages (two lines of nf values)
!   24 law block; T n_H; Td(nb); f_bare(nb); a_node(nb); charged zt; x(nf lines, 0:zt); D(nb lines, 0:zt);
!      gas(nf); n_O G0; npts; radii(npts)
!      -> the bare fraction at (n_O, T, G0, Td); s; vbar; alpha, coul, G (nb lines); the key, gated, T_gate;
!         area; shares (nf lines); G(radii), E(radii); per bin cond_alpha(max(Td,1)) and J(Td); per bin
!         gsd_growth_stick of each formula element (nb lines); the bare fraction of an F22 cell (dark: no
!         photodesorption) at (n_O, T, G0, Td)
!   25 law block; T n_H dt; Td; f_bare; a_node; charged zt; x; D; gas(nf)
!      -> key nroot R tol nev skip ok rejected; N1, M1 (before the top deposit); oN oM dM; gas after (nf);
!         the stage changes (nf lines, 0:zt). The case's state advances (top deposit) if ok
!   26 n; take(n); have(n); n0; x0(n); dS(n)       -> settle(take, have); the stage rewrite of (n0, x0, dS)
!   29 nrep; then as 25                               -> microseconds per chain call (nrep calls on copies)
!################################################################
module dust_gsd_exchange
    use amr_parameters, only: dp
    use hydro_parameters, only: ndust, n_elements
    use dust_gsd_pieces, only: gsd_chain_t, gsd_pieces_t, GSD_KP, GSD_NBMAX, gsd_pieces, gsd_ip, gsd_np_interp, &
        & gsd_area_nodes, gsd_cbrt
    use dust_gsd_remap, only: gsd_vtable_t, gsd_prep_t, gsd_vtable_new_growth, gsd_vtable_set_n, gsd_remap_prepare, &
        & gsd_remap_mass, gsd_remap_bins, gsd_realisable
    implicit none
    private

    integer, parameter, public :: GSD_NVAP = 3                ! vapour channels of a chain's sublimation
    integer, parameter, public :: GSD_NFORM = 8               ! elements of a chain's formula
    integer, parameter, public :: GSD_ZMAX = n_elements       ! the highest ion stage (z <= the atomic number)
    integer, parameter :: NCH = max(ndust, 1)
    real(dp), parameter :: PI = 3.141592653589793d0
    real(dp), parameter :: KB_V = 1.380649d-16, AMU_V = 1.66053906660d-24   ! the vapour model's (sublimation_kinetics)
    real(dp), parameter :: H09_V_O = 3624.65d0, H09_F0_Y = 3d5, H09_LAYERS = 2d0, H09_T_ICE = 100d0
    real(dp), parameter :: RTOL = 1d-10                       ! the root's band, relative to the key total
    real(dp), parameter :: REJ = 1d-13                        ! a partner below -REJ of its scale: rejected
    real(dp), parameter :: SKIP_DA = 1d-14                    ! a law moving no grain by SKIP_DA a_min: no change
    integer, parameter :: LAW_ID_RX = 1, LAW_ID_LB12 = 2
    integer, parameter :: XB = 16 + 8*GSD_NFORM + 6*GSD_NVAP  ! the file's broadcast buffer

    ! One chain's constants (gsd_exchange_Chain_NN.dat): the formula (element indices iel into nElement, atomic
    ! numbers Z, nu, masses [amu] and [g], atoms per gram pg), the formula unit's volume V_F [cm^3], the ramp [K],
    ! Esmerian+26's fits (T range, b0..b4 per element), the chemtype's sticking scale, the vapour (unit [amu], theta
    ! [K], V_u [cm^3], per channel A10, B10 [K], mass [amu], units, alpha0, alpha_T [K]), theta_F [K] (theta per formula
    ! unit, theta (V_F / V_u)^(2/3)) and the gate [K]. Slot 0: gsd_update_test's chain
    type xconst_t
        logical :: have = .false.
        integer :: nf = 0, nvap = 0
        integer, dimension(GSD_NFORM) :: iel = 0, Z = 0
        real(dp), dimension(GSD_NFORM) :: nu = 0d0, m_amu = 0d0, m_g = 0d0, pg = 0d0
        real(dp) :: rho = 0d0, V_F = 0d0, T_lo = 0d0, T_hi = 0d0, esm_lo = 3d0, esm_hi = 1d4, scale = 1d0
        real(dp), dimension(0:4,GSD_NFORM) :: esm = 0d0
        real(dp) :: m_unit = 0d0, theta = 0d0, V_u = 0d0, T_gate = 0d0, theta_F = 0d0
        real(dp), dimension(GSD_NVAP) :: A10 = 0d0, B10 = 0d0, mch = 0d0, units = 0d0, a0 = 0d0, aT = 0d0
    end type xconst_t
    type(xconst_t), dimension(0:NCH) :: xc

    ! One cell's growth inputs and its stage bookkeeping (dust_interface's gsd_dust_update -> dust_gsd_update's
    ! gsd_cell_update -> gsd_exchange_chain). In: n_H [cm^-3]; per dust bin the precool's T_d [K], bare fraction and
    ! area node a* [cm]; the stage fractions x0(e, z) of the gas at the operator's start (RTZ's xelem_ions(e, z+1));
    ! per chain its highest stage zt and charged (false: neutral grains, D = 1); per dust bin the Coulomb factors
    ! D(b, 0:zt) (dust_gsd_charging's gsd_charge_focus). Out (zeroed by the caller): the stage changes dS(e, z)
    ! [cm^-3] and the elements an exchange took up (upt), whose stages the caller rewrites
    type, public :: gsd_grow_t
        real(dp) :: n_H
        real(dp), dimension(1:NCH) :: Td, fb, astar
        real(dp), dimension(1:n_elements,0:GSD_ZMAX) :: x0, dS
        integer, dimension(1:NCH) :: zt
        logical, dimension(1:NCH) :: charged
        real(dp), dimension(1:NCH,0:GSD_ZMAX) :: D
        logical, dimension(1:n_elements) :: upt
    end type gsd_grow_t

    ! The options in force (set_options): the law, 'constant''s alpha, 'bare''s s_ice,0, the Dubois cut [cm^-3], the
    ! cap [s^-1] ('lebourlot12'; < 0: none)
    integer :: opt_law = LAW_ID_RX
    real(dp) :: opt_alpha = 0.3d0, opt_sice0 = 0d0, opt_co_density = 1d3, opt_cap = -1d0

    abstract interface
        ! the law set-up of chain ic (law_reactants, law_lebourlot12): the cl_ state below from its inputs
        subroutine law_setup_i(ic)
            integer, intent(in) :: ic
        end subroutine law_setup_i
        ! the low-T_d sticking of formula element k of chain ic at gas temperature T [K]
        real(dp) function low_stick_i(ic, k, T)
            import :: dp
            integer, intent(in) :: ic, k
            real(dp), intent(in) :: T
        end function low_stick_i
        ! the ice factor of the bare fraction f
        real(dp) function ice_i(f)
            import :: dp
            real(dp), intent(in) :: f
        end function ice_i
        ! the gas of chain ic's formula elements available to growth, avail(1:nf) [cm^-3], from nEl at n_H [cm^-3]
        subroutine avail_i(ic, nEl, n_H, avail)
            import :: dp
            integer, intent(in) :: ic
            real(dp), dimension(:), intent(in) :: nEl
            real(dp), intent(in) :: n_H
            real(dp), dimension(:), intent(out) :: avail
        end subroutine avail_i
    end interface
    procedure(law_setup_i), pointer :: law_setup => null()
    procedure(low_stick_i), pointer :: low_stick => null()
    procedure(ice_i), pointer :: ice_fac => null()
    procedure(avail_i), pointer :: avail_gas => null()

    ! The current law (law_setup, for law_ge and the exchange): its inputs (chain, bins, formula elements, the stages
    ! z = 0 .. cl_zt, T, T_d, the bare fractions, area, area nodes, D, charged, stage fractions, the gas n_e) and its
    ! per-bin values (alpha, s, coul, the node rates G), vbar, the key, ln a*, ln G_key, the gate, ln a_centres, the
    ! stage shares
    integer :: cl_ic = 0, cl_nb = 0, cl_nf = 0, cl_zt = 0, cl_key = 0
    real(dp) :: cl_T = 0d0
    logical :: cl_gated = .true., cl_charged = .false.
    real(dp), dimension(1:GSD_NBMAX) :: cl_Td = 0d0, cl_fb = 1d0, cl_area = 0d0, cl_an = 0d0, cl_s = 1d0, &
        & cl_lan = 0d0, cl_lG = 0d0, cl_lac = 0d0
    real(dp), dimension(1:GSD_NBMAX,0:GSD_ZMAX) :: cl_D = 1d0
    real(dp), dimension(1:GSD_NBMAX,1:GSD_NFORM) :: cl_alpha = 0d0, cl_coul = 1d0, cl_G = 0d0
    real(dp), dimension(1:GSD_NFORM) :: cl_v = 0d0, cl_n = 0d0
    real(dp), dimension(1:GSD_NFORM,0:GSD_ZMAX) :: cl_x = 0d0, cl_share = 0d0

    ! The prepared remap of the current chain (module storage: ~100 kB)
    type(gsd_prep_t), save :: prep

    ! Diagnostics (per rank): exchange calls, calls skipped by the gate (no grains, no key, or no motion), residual
    ! evaluations, rejected substeps per element; the last call's key (element index), root n [cm^-3], R(n), tol,
    ! evaluations, the rejected element (index; 0: none), skip flag
    integer(kind=8), public :: gsd_grow_ncall = 0, gsd_grow_nskip = 0, gsd_grow_nev = 0
    integer(kind=8), dimension(1:n_elements), public :: gsd_grow_nrej = 0
    integer, public :: gsd_xl_key = 0, gsd_xl_nev = 0, gsd_xl_rej = 0
    real(dp), public :: gsd_xl_n = 0d0, gsd_xl_R = 0d0, gsd_xl_tol = 0d0
    logical, public :: gsd_xl_skip = .false.

    public :: gsd_exchange_init, gsd_exchange_chain, gsd_exchange_test_op, gsd_bare_fraction, gsd_settle, &
        & gsd_exchange_formula, gsd_exchange_read_test, gsd_exchange_read_state, gsd_growth_stick, gsd_growth_vbar

contains

    !------------------------------------------------------------
    ! The options (dust_commons' gsd_growth_*) and every chain's constants (gsd_update_init, with gsd_growth): its
    ! gsd_exchange_Chain_NN.dat (the run's chain order) checked against the chain. Stops on a missing file, a density
    ! or formula other than the chain's, more than GSD_NVAP vapour channels or GSD_NFORM elements.
    !------------------------------------------------------------
    subroutine gsd_exchange_init(myid, nchain, chains, chain_d1)
        use dust_commons, only: dustbins_props, istart_chemtype, dustbins_per_chemtype, gsd_tables_dir, &
            & gsd_growth_law, gsd_growth_sticking, gsd_growth_alpha, gsd_growth_scale, gsd_growth_ice, &
            & gsd_growth_sice0, gsd_growth_co, gsd_growth_co_density, gsd_growth_focus, max_accretion_rate, &
            & dust_accretion, dust_sublimation
        use hydro_parameters, only: ndchemtype
        use node_shared, only: node_reader, node_bcast_r8
#ifdef RTZ
        use rtz_module, only: elements
#endif
        use constants, only: amu2g
        integer, intent(in) :: myid, nchain
        type(gsd_chain_t), dimension(:), intent(in) :: chains
        integer, dimension(:), intent(in) :: chain_d1
        character(len=256) :: fname, code, mat
        character(len=16) :: co
        real(dp), dimension(XB) :: buf
        integer :: ic, k, j, jj, d1, nf, zf
        real(dp) :: mF, dm, rho
        logical :: found, say

        say = myid == 1
        co = gsd_growth_co
        if (trim(co) == 'auto') then
#ifdef CO
            co = 'cell'
#else
            co = 'dubois'
#endif
        end if
        call set_options(gsd_growth_law, gsd_growth_sticking, gsd_growth_ice, co, gsd_growth_alpha, gsd_growth_sice0, &
            & gsd_growth_co_density, max_accretion_rate)
        do ic = 1, nchain
            write(fname,'(A,A,I2.2,A)') trim(gsd_tables_dir), 'gsd_exchange_Chain_', ic, '.dat'
            buf = 0d0
            code = ''; mat = ''
            if (node_reader()) call read_xfile(fname, buf, code, mat)
            call node_bcast_r8(buf, XB)
            if (buf(12) /= 1d0) then
                if (say) write(*,*) 'ERROR: cannot read the GSD exchange constants ', trim(fname), ' (gsd_tables_dir): ', &
                    & 'missing, truncated or malformed, or more than', GSD_NFORM, ' elements or', GSD_NVAP, &
                    & ' vapour channels'
                call clean_stop()
            end if
            call unpack_xconst(buf, xc(ic))
            rho = chains(ic)%rho
            if (abs(xc(ic)%rho / rho - 1d0) > 1d-12) then
                if (say) write(*,'(A,A,A,2ES23.15)') ' ERROR: ', trim(fname), ' is for another density (file, chain sgrain) ', &
                    & xc(ic)%rho, rho
                call clean_stop()
            end if
            ! the formula against the chain's dust_composition: the same elements and nu; the run's masses (RTZ's)
            d1 = chain_d1(ic)
            nf = xc(ic)%nf
            associate(bin => dustbins_props(d1))
                if (bin%nelements /= nf) then
                    if (say) write(*,'(A,A,A,2I3)') ' ERROR: ', trim(fname), ' has another formula than the chain''s '// &
                        & 'dust_composition (elements: file, chain) ', nf, bin%nelements
                    call clean_stop()
                end if
                mF = 0d0
                do k = 1, nf
                    found = .false.
                    do j = 1, bin%nelements
                        zf = symbol_z(bin%el_names(j))
                        if (zf /= xc(ic)%Z(k)) cycle
                        found = abs(bin%stoichiometry(j) - xc(ic)%nu(k)) <= 1d-12 * xc(ic)%nu(k)
                        xc(ic)%iel(k) = bin%el_index(j)
                        xc(ic)%m_g(k) = bin%el_atomic_masses_g(j)
                        xc(ic)%pg(k) = bin%el_mfractions(j) / bin%el_atomic_masses_g(j)
                        exit
                    end do
                    if (.not. found) then
                        if (say) write(*,'(A,A,A,I3,A)') ' ERROR: ', trim(fname), ' formula element Z =', xc(ic)%Z(k), &
                            & ' is not in the chain''s dust_composition with the same stoichiometry'
                        call clean_stop()
                    end if
#ifdef RTZ
                    dm = elements(xc(ic)%iel(k))%atomic_mass
#else
                    dm = xc(ic)%m_g(k) / amu2g
#endif
                    if (say .and. abs(xc(ic)%m_amu(k) / dm - 1d0) > 1d-4) write(*,'(A,A,A,I3,A,2ES14.6)') &
                        & ' CALIMA GSD NOTE: ', trim(fname), ' element Z =', xc(ic)%Z(k), &
                        & ' mass differs from RTZ''s by more than 1e-4 (file, RTZ) [amu]', xc(ic)%m_amu(k), dm
                    xc(ic)%m_amu(k) = dm
                    mF = mF + xc(ic)%nu(k) * dm
                end do
            end associate
            xc(ic)%V_F = mF * amu2g / rho
            xc(ic)%V_u = xc(ic)%m_unit * AMU_V / rho
            xc(ic)%theta_F = xc(ic)%theta * (xc(ic)%V_F / xc(ic)%V_u)**(2d0/3d0)
            xc(ic)%scale = 1d0
            do jj = 1, ndchemtype
                if (d1 >= istart_chemtype(jj) .and. d1 <= istart_chemtype(jj) + dustbins_per_chemtype(jj) - 1) &
                    & xc(ic)%scale = gsd_growth_scale(jj)
            end do
            xc(ic)%have = .true.
            if (say) then
                write(*,'(A,I3,A,A,A,A)') ' CALIMA GSD growth chain', ic, ': ', trim(mat), ', ', trim(code)
                write(*,'(A,ES13.6,A,ES13.6,A,2F9.1,A,F9.2,A,I2,A,F10.3)') '   rho', rho, ' V_F', xc(ic)%V_F, &
                    & ' ramp', xc(ic)%T_lo, xc(ic)%T_hi, ' theta', xc(ic)%theta, ' channels', xc(ic)%nvap, &
                    & ' gate [K]', xc(ic)%T_gate
                write(*,'(A,8(I3,F5.1))') '   formula (Z nu):', (xc(ic)%Z(k), xc(ic)%nu(k), k = 1, nf)
                write(*,'(A,F8.4)') '   low-T_d sticking scale', xc(ic)%scale
            end if
        end do
        if (say) then
            write(*,'(A)') ' CALIMA GSD: accretion and sublimation by the remap (not in the dust ODE): law '// &
                & trim(gsd_growth_law)//', sticking '//trim(gsd_growth_sticking)//', ice '//trim(ice_name(gsd_growth_ice))// &
                & ', CO '//trim(co)//', D_z '//trim(gsd_growth_focus)
            write(*,'(A,ES10.3,A,ES10.3,A,ES10.3,A,ES10.3)') '   alpha (constant)', gsd_growth_alpha, ', s_ice,0', &
                & gsd_growth_sice0, ', Dubois n_H [cm^-3]', gsd_growth_co_density, ', cap [s^-1] (lebourlot12)', opt_cap
            write(*,'(A)') '   unused with NGSD=1: accretion_model, ice_model, Sconstant, nhmax_acc, T_sublimation_min '// &
                & '(the growth law and its vapour: gsd_exchange_Chain_NN.dat); the per-bin sublimation tables'
            if (dust_accretion .neqv. dust_sublimation) write(*,'(A)') '   NOTE: dust_accretion and dust_sublimation '// &
                & 'differ: the growth law is one (sublimation is on with accretion, detailed balance through the ramp)'
        end if
    contains
        character(len=16) function ice_name(s)
            character(len=*), intent(in) :: s
            ice_name = s
            if (len_trim(s) == 0) ice_name = '(the law''s)'
        end function ice_name
    end subroutine gsd_exchange_init

    !------------------------------------------------------------
    ! The options in force and the procedure pointers: law ('reactants', 'lebourlot12'), sticking ('esmerian26',
    ! 'unity', 'constant', 'lebourlot12'), ice ('' or '-': the law's own; 'bare', 'lebourlot12', 'none'), co ('cell',
    ! 'none': all the free gas; 'dubois'), alpha, s_ice,0, the Dubois cut, cap ('lebourlot12'; < 0 none)
    !------------------------------------------------------------
    subroutine set_options(law, sticking, ice, co, alpha, sice0, co_density, cap)
        character(len=*), intent(in) :: law, sticking, ice, co
        real(dp), intent(in) :: alpha, sice0, co_density, cap
        character(len=16) :: icem
        if (trim(law) == 'lebourlot12') then
            opt_law = LAW_ID_LB12
            law_setup => law_lebourlot12
        else
            opt_law = LAW_ID_RX
            law_setup => law_reactants
        end if
        select case (trim(sticking))
        case ('unity')
            low_stick => low_unity
        case ('constant')
            low_stick => low_constant
        case ('lebourlot12')
            low_stick => low_lebourlot12
        case default
            low_stick => low_esmerian26
        end select
        icem = ice
        if (len_trim(icem) == 0 .or. trim(icem) == '-') then
            icem = 'bare'
            if (opt_law == LAW_ID_LB12) icem = 'lebourlot12'
        end if
        select case (trim(icem))
        case ('lebourlot12')
            ice_fac => ice_lebourlot12
        case ('none')
            ice_fac => ice_none
        case default
            ice_fac => ice_bare
        end select
        if (trim(co) == 'dubois') then
            avail_gas => avail_dubois
        else
            avail_gas => avail_all
        end if
        opt_alpha = alpha
        opt_sice0 = sice0
        opt_co_density = co_density
        opt_cap = -1d0
        if (opt_law == LAW_ID_LB12) opt_cap = cap
    end subroutine set_options

    !------------------------------------------------------------
    ! gsd_exchange_Chain_NN.dat into buf (node reader): keyword lines, '#' comments ('# Code:' and '# material' kept
    ! for the start-up print). buf(12) = 1 if read and within the static sizes
    !------------------------------------------------------------
    subroutine read_xfile(fname, buf, code, mat)
        character(len=*), intent(in) :: fname
        real(dp), dimension(XB), intent(out) :: buf
        character(len=*), intent(out) :: code, mat
        character(len=512) :: line
        character(len=32) :: key, sym, vname
        integer :: u, istat, n, k, j, c
        real(dp) :: v1, v2, v3, b(0:4)
        logical :: bad
        buf = 0d0
        code = ''; mat = ''
        bad = .false.
        open(newunit=u, file=trim(fname), status='old', action='read', iostat=istat)
        if (istat /= 0) return
        do
            read(u,'(A)', iostat=istat) line
            if (istat /= 0) exit
            line = adjustl(line)
            if (len_trim(line) == 0) cycle
            if (line(1:1) == '#') then
                if (index(line, '# Code:') == 1) code = trim(line(3:))
                if (index(line, '# material') == 1) mat = trim(line(12:))
                cycle
            end if
            read(line, *, err=91, end=91) key
            select case (trim(key))
            case ('rho')
                read(line, *, err=91, end=91) key, buf(1)
            case ('formula')
                read(line, *, err=91, end=91) key, n
                if (n > GSD_NFORM .or. n < 1) then
                    bad = .true.
                    exit
                end if
                buf(2) = dble(n)
                do k = 1, n
                    read(u, '(A)', err=91, end=91) line
                    read(line, *, err=91, end=91) sym, v1, v2
                    buf(16 + 8*(k-1) + 1) = dble(symbol_z(sym))
                    buf(16 + 8*(k-1) + 2) = v1
                    buf(16 + 8*(k-1) + 3) = v2
                end do
            case ('m_F')
                read(line, *, err=91, end=91) key, buf(3)
            case ('ramp')
                read(line, *, err=91, end=91) key, buf(4), buf(5)
            case ('esm26')
                read(line, *, err=91, end=91) key, buf(6), buf(7)
                do k = 1, nint(buf(2))
                    read(u, '(A)', err=91, end=91) line
                    read(line, *, err=91, end=91) sym, b
                    do j = 1, nint(buf(2))
                        if (nint(buf(16 + 8*(j-1) + 1)) == symbol_z(sym)) buf(16 + 8*(j-1) + 4:16 + 8*(j-1) + 8) = b
                    end do
                end do
            case ('vapour')
                read(line, *, err=91, end=91) key, vname, buf(8), buf(9), n
                if (n > GSD_NVAP .or. n < 1) then
                    bad = .true.
                    exit
                end if
                buf(10) = dble(n)
                do c = 1, n
                    read(u, '(A)', err=91, end=91) line
                    read(line, *, err=91, end=91) buf(16 + 8*GSD_NFORM + 6*(c-1) + 1:16 + 8*GSD_NFORM + 6*(c-1) + 6)
                end do
            case ('gate')
                read(line, *, err=91, end=91) key, buf(11)
            case default
                ! gd89 (the mirror's parity law): read, unused
                v3 = 0d0
            end select
        end do
        close(u)
        if (.not. bad .and. buf(1) > 0d0 .and. buf(2) >= 1d0 .and. buf(10) >= 1d0) buf(12) = 1d0
        return
91      close(u)                    ! a read error: an incomplete file, buf(12) stays 0 (merged audit CODE B9 c)
    end subroutine read_xfile

    subroutine unpack_xconst(buf, c)
        real(dp), dimension(XB), intent(in) :: buf
        type(xconst_t), intent(inout) :: c
        integer :: k, j, o
        c%rho = buf(1)
        c%nf = nint(buf(2))
        c%T_lo = buf(4); c%T_hi = buf(5)
        c%esm_lo = buf(6); c%esm_hi = buf(7)
        c%m_unit = buf(8); c%theta = buf(9)
        c%nvap = nint(buf(10))
        c%T_gate = buf(11)
        do k = 1, c%nf
            o = 16 + 8*(k-1)
            c%Z(k) = nint(buf(o + 1))
            c%iel(k) = c%Z(k)
            c%nu(k) = buf(o + 2)
            c%m_amu(k) = buf(o + 3)
            c%esm(0:4,k) = buf(o + 4:o + 8)
        end do
        do j = 1, c%nvap
            o = 16 + 8*GSD_NFORM + 6*(j-1)
            c%A10(j) = buf(o + 1); c%B10(j) = buf(o + 2); c%mch(j) = buf(o + 3)
            c%units(j) = buf(o + 4); c%a0(j) = buf(o + 5); c%aT(j) = buf(o + 6)
        end do
    end subroutine unpack_xconst

    ! the atomic number of an element symbol (0 if unknown)
    integer function symbol_z(sym)
        character(len=*), intent(in) :: sym
        character(len=2), dimension(27), parameter :: S = (/'H ','He','Li','Be','B ','C ','N ','O ','F ','Ne','Na', &
            & 'Mg','Al','Si','P ','S ','Cl','Ar','K ','Ca','Sc','Ti','V ','Cr','Mn','Fe','Co'/)
        integer :: i
        symbol_z = 0
        do i = 1, 27
            if (trim(adjustl(sym)) == trim(S(i))) symbol_z = i
        end do
    end function symbol_z

    !------------------------------------------------------------
    ! The vapour of chain ic at T [K]: the bulk flux J [cm^-2 s^-1] (Hertz-Knudsen, per channel units alpha P /
    ! (2 pi m k T)^1/2, alpha = min(1, alpha0 exp(-alpha_T/T)), P = 10^(A10 - B10/T)), and the flux-weighted
    ! evaporation coefficient (sublimation_kinetics.flux, condensation_alpha)
    !------------------------------------------------------------
    real(dp) function vap_flux(ic, T)
        integer, intent(in) :: ic
        real(dp), intent(in) :: T
        integer :: c
        real(dp) :: m
        vap_flux = 0d0
        do c = 1, xc(ic)%nvap
            m = xc(ic)%mch(c) * AMU_V
            vap_flux = vap_flux + xc(ic)%units(c) * min(1d0, xc(ic)%a0(c) * exp(-xc(ic)%aT(c) / T)) * &
                & 10d0**(xc(ic)%A10(c) - xc(ic)%B10(c) / T) / sqrt(2d0 * PI * m * KB_V * T)
        end do
    end function vap_flux

    real(dp) function cond_alpha(ic, T)
        integer, intent(in) :: ic
        real(dp), intent(in) :: T
        real(dp), dimension(GSD_NVAP) :: lw, w
        integer :: c, n
        n = xc(ic)%nvap
        do c = 1, n
            lw(c) = log(xc(ic)%units(c)) + log(10d0) * (xc(ic)%A10(c) - xc(ic)%B10(c) / T) - 0.5d0 * log(xc(ic)%mch(c))
        end do
        w(1:n) = exp(lw(1:n) - maxval(lw(1:n)))
        cond_alpha = 0d0
        do c = 1, n
            cond_alpha = cond_alpha + min(1d0, xc(ic)%a0(c) * exp(-xc(ic)%aT(c) / T)) * w(c)
        end do
        cond_alpha = cond_alpha / sum(w(1:n))
    end function cond_alpha

    !------------------------------------------------------------
    ! The low-T_d sticking (low_stick): Esmerian+26's Bernstein fit at T clipped to the fit's range, 1, alpha,
    ! Le Bourlot+12's S(T) = 1 / (1 + 1e-4 T^1.5)
    !------------------------------------------------------------
    real(dp) function low_esmerian26(ic, k, T)
        integer, intent(in) :: ic, k
        real(dp), intent(in) :: T
        real(dp), dimension(0:4), parameter :: CB = (/1d0, 4d0, 6d0, 4d0, 1d0/)
        real(dp) :: Tc, x
        integer :: j
        Tc = min(max(T, xc(ic)%esm_lo), xc(ic)%esm_hi)
        x = log10(Tc / xc(ic)%esm_lo) / log10(xc(ic)%esm_hi / xc(ic)%esm_lo)
        low_esmerian26 = 0d0
        do j = 0, 4
            low_esmerian26 = low_esmerian26 + xc(ic)%esm(j,k) * CB(j) * x**j * (1d0 - x)**(4 - j)
        end do
    end function low_esmerian26

    real(dp) function low_unity(ic, k, T)
        integer, intent(in) :: ic, k
        real(dp), intent(in) :: T
        low_unity = 1d0
    end function low_unity

    real(dp) function low_constant(ic, k, T)
        integer, intent(in) :: ic, k
        real(dp), intent(in) :: T
        low_constant = opt_alpha
    end function low_constant

    real(dp) function low_lebourlot12(ic, k, T)
        integer, intent(in) :: ic, k
        real(dp), intent(in) :: T
        low_lebourlot12 = lb12(T)
    end function low_lebourlot12

    real(dp) function lb12(T)
        real(dp), intent(in) :: T
        lb12 = 1d0 / (1d0 + 1d-4 * T**1.5d0)
    end function lb12

    ! the ice factor (ice_fac): 'bare' s_ice,0 + (1 - s_ice,0) f, 'lebourlot12' 0.1 + 0.9 f in [0.1, 1], 'none' 1
    real(dp) function ice_bare(f)
        real(dp), intent(in) :: f
        if (opt_sice0 == 0d0) then
            ice_bare = f
        else
            ice_bare = opt_sice0 + (1d0 - opt_sice0) * f
        end if
    end function ice_bare

    real(dp) function ice_lebourlot12(f)
        real(dp), intent(in) :: f
        ice_lebourlot12 = min(max(0.1d0 + 0.9d0 * f, 0.1d0), 1d0)
    end function ice_lebourlot12

    real(dp) function ice_none(f)
        real(dp), intent(in) :: f
        ice_none = 1d0
    end function ice_none

    ! the available gas (avail_gas): all of RTZ's free gas ('cell' with -DCO, 'none'), or none of its carbon above
    ! the Dubois cut ('dubois')
    subroutine avail_all(ic, nEl, n_H, avail)
        integer, intent(in) :: ic
        real(dp), dimension(:), intent(in) :: nEl
        real(dp), intent(in) :: n_H
        real(dp), dimension(:), intent(out) :: avail
        integer :: k
        do k = 1, xc(ic)%nf
            avail(k) = nEl(xc(ic)%iel(k))
        end do
    end subroutine avail_all

    subroutine avail_dubois(ic, nEl, n_H, avail)
        integer, intent(in) :: ic
        real(dp), dimension(:), intent(in) :: nEl
        real(dp), intent(in) :: n_H
        real(dp), dimension(:), intent(out) :: avail
        integer :: k
        do k = 1, xc(ic)%nf
            avail(k) = nEl(xc(ic)%iel(k))
            if (xc(ic)%Z(k) == 6 .and. n_H > opt_co_density) avail(k) = 0d0
        end do
    end subroutine avail_dubois

    !------------------------------------------------------------
    ! The ice-free fraction of a grain's surface (the mirror's bare_fraction_h09: Hollenbach+09's coverage as RAMSES's
    ! Hollenbach2009_icemodel without its 0.1 floor): exp(-2 n_O v_O T^1/2 / (max(G0, 1e-5) F0 Y)), 1 at T_d >= 100 K.
    ! n_O [cm^-3] the gas O not in CO, T [K] the gas temperature, G0 [Habing] the local field.
    ! dark (F22, the user's decision of 2026-12-10: a cell without RT photons and without a UV background): no
    ! photodesorption, so no ice-free surface below 100 K where there is O to freeze out (0; the G0 floor 1e-5 is not
    ! applied; without O, 1 as without dark). H09 is an equilibrium coverage: without photodesorption it puts a full
    ! mantle even where the freeze-out would take longer than a Hubble time (low-density gas before reionisation), a
    ! known limit of the ice default kept until process 9 (the effective ice model). Staging's Hollenbach2009_icemodel
    ! and its floor are unchanged.
    !------------------------------------------------------------
    real(dp) function gsd_bare_fraction(n_O, T, G0, Td, dark)
        real(dp), intent(in) :: n_O, T, G0, Td
        logical, intent(in), optional :: dark
        if (Td >= H09_T_ICE) then
            gsd_bare_fraction = 1d0
        else
            gsd_bare_fraction = 0d0
            if (present(dark)) then
                if (dark .and. n_O > 0d0) return
            end if
            gsd_bare_fraction = exp(-(H09_LAYERS * n_O * (H09_V_O * sqrt(T)) / (max(G0, 1d-5) * H09_F0_Y)))
        end if
    end function gsd_bare_fraction

    !------------------------------------------------------------
    ! The law set-up (law_setup) of chain ic from cl_nb, cl_nf, cl_zt, cl_T, cl_Td, cl_fb, cl_area, cl_an, cl_D,
    ! cl_charged, cl_x, cl_n: alpha, s, coul, then law_finish (vbar, G, the key, the nodes, the gate, the shares)
    !------------------------------------------------------------
    subroutine law_reactants(ic)
        integer, intent(in) :: ic
        integer :: b, k, z
        real(dp) :: lo
        logical :: ramp
        do b = 1, cl_nb
            cl_s(b) = ice_fac(cl_fb(b))
        end do
        do k = 1, cl_nf
            lo = low_alpha(ic, k, cl_T)
            ramp = .false.
            do b = 1, cl_nb
                if ((cl_Td(b) - xc(ic)%T_lo) / (xc(ic)%T_hi - xc(ic)%T_lo) > 0d0) ramp = .true.
            end do
            do b = 1, cl_nb
                cl_alpha(b,k) = lo
                if (.not. ramp) cycle
                cl_alpha(b,k) = ramp_alpha(ic, lo, cl_Td(b))
            end do
            do b = 1, cl_nb
                cl_coul(b,k) = 0d0
                do z = 0, cl_zt
                    if (cl_x(k,z) > 0d0) cl_coul(b,k) = cl_coul(b,k) + cl_x(k,z) * cl_D(b,z)
                end do
            end do
        end do
        call law_finish(ic)
    end subroutine law_reactants

    ! 'reactants''s sticking of chain ic's formula element k: the low-T_d sticking at the gas T [K] times the chemtype's
    ! scale, capped at 1 (low_alpha); from it at the grain's T_d [K], lo up to T_lo, the vapour's evaporation coefficient
    ! from T_hi, log-linear in T_d between (ramp_alpha)
    real(dp) function low_alpha(ic, k, T)
        integer, intent(in) :: ic, k
        real(dp), intent(in) :: T
        low_alpha = low_stick(ic, k, T)
        if (xc(ic)%scale /= 1d0) low_alpha = min(1d0, xc(ic)%scale * low_alpha)
    end function low_alpha

    real(dp) function ramp_alpha(ic, lo, Td)
        integer, intent(in) :: ic
        real(dp), intent(in) :: lo, Td
        real(dp) :: f, hi
        ramp_alpha = lo
        f = min(max((Td - xc(ic)%T_lo) / (xc(ic)%T_hi - xc(ic)%T_lo), 0d0), 1d0)
        if (f >= 1d0) then
            ramp_alpha = cond_alpha(ic, max(Td, 1d0))
        else if (f > 0d0) then
            hi = cond_alpha(ic, max(Td, 1d0))
            ramp_alpha = exp(log(lo) + f * (log(hi) - log(lo)))
        end if
    end function ramp_alpha

    !------------------------------------------------------------
    ! The probability that an ion of atomic number iz hitting a grain of chain ic sticks: the law's alpha s of that
    ! formula element (law_reactants', law_lebourlot12's) at the gas T [K], the grain's T_d [K] and bare fraction fb;
    ! 0 if the chain's formula has no such element. Sticking and grain-assisted recombination are exclusive outcomes of
    ! one collision (review P3): the grain recombination of such an ion is scaled by 1 - alpha s, and RTZ's WD01 fit
    ! loses the growth's ion uptake (dust_interface's gsd_precool). For the key element this is the growth's own
    ! sticking; the partners, taken stoichiometrically, stick less often than their alpha s (an upper bound: labelled).
    ! gsd_growth_vbar: the element's mean thermal speed sqrt(8 kT / (pi m)) [cm s^-1] (law_finish's), 0 if absent.
    !------------------------------------------------------------
    real(dp) function gsd_growth_stick(ic, iz, T, Td, fb)
        integer, intent(in) :: ic, iz
        real(dp), intent(in) :: T, Td, fb
        integer :: k
        gsd_growth_stick = 0d0
        do k = 1, xc(ic)%nf
            if (xc(ic)%Z(k) /= iz) cycle
            if (opt_law == LAW_ID_LB12) then
                gsd_growth_stick = lb12(T) * ice_fac(fb)
            else
                gsd_growth_stick = ramp_alpha(ic, low_alpha(ic, k, T), Td) * ice_fac(fb)
            end if
            return
        end do
    end function gsd_growth_stick

    real(dp) function gsd_growth_vbar(ic, iz, T)
        integer, intent(in) :: ic, iz
        real(dp), intent(in) :: T
        integer :: k
        gsd_growth_vbar = 0d0
        do k = 1, xc(ic)%nf
            if (xc(ic)%Z(k) == iz) gsd_growth_vbar = sqrt(8d0 * KB_V * T / (PI * xc(ic)%m_g(k)))
        end do
    end function gsd_growth_vbar

    subroutine law_lebourlot12(ic)
        integer, intent(in) :: ic
        integer :: b, k
        real(dp) :: s_lb
        do b = 1, cl_nb
            cl_s(b) = ice_fac(cl_fb(b))
        end do
        s_lb = lb12(cl_T)
        do k = 1, cl_nf
            do b = 1, cl_nb
                cl_alpha(b,k) = s_lb
                cl_coul(b,k) = 1d0
            end do
        end do
        call law_finish(ic)
    end subroutine law_lebourlot12

    subroutine law_finish(ic)
        integer, intent(in) :: ic
        integer :: b, k, z
        real(dp), dimension(1:GSD_NFORM) :: r
        real(dp), dimension(0:GSD_ZMAX) :: F
        real(dp) :: tot
        logical :: anyarea, anyr, alln
        do k = 1, cl_nf
            cl_v(k) = sqrt(8d0 * KB_V * cl_T / (PI * xc(ic)%m_g(k)))
            do b = 1, cl_nb
                cl_G(b,k) = xc(ic)%V_F / xc(ic)%nu(k) * cl_alpha(b,k) * cl_s(b) * cl_v(k) * cl_coul(b,k) / 4d0
            end do
        end do
        ! the key
        anyarea = any(cl_area(1:cl_nb) > 0d0)
        anyr = .false.
        if (opt_law == LAW_ID_RX .and. anyarea) then
            do k = 1, cl_nf
                r(k) = cl_n(k) * sum(cl_area(1:cl_nb) * cl_G(1:cl_nb,k))
            end do
            anyr = any(r(1:cl_nf) > 0d0)
            alln = all(cl_n(1:cl_nf) > 0d0)
            if (.not. anyr .and. .not. alln) anyr = .true.     ! (the mirror keeps r when some n_e = 0)
        end if
        if (.not. anyr) then
            do k = 1, cl_nf
                r(k) = cl_n(k) / (xc(ic)%nu(k) * sqrt(xc(ic)%m_amu(k)))
            end do
        end if
        cl_key = 1
        do k = 2, cl_nf
            if (r(k) < r(cl_key)) cl_key = k
        end do
        ! the nodes of G_key, the gate of E
        do b = 1, cl_nb
            cl_lan(b) = log(cl_an(b))
            cl_lG(b) = log(max(cl_G(b,cl_key), 1d-300))
        end do
        cl_gated = maxval(cl_Td(1:cl_nb)) < xc(ic)%T_gate
        ! the stage shares of an uptake
        do k = 1, cl_nf
            cl_share(k,0:cl_zt) = cl_x(k,0:cl_zt)
            if (opt_law == LAW_ID_LB12 .or. .not. cl_charged .or. .not. anyarea) cycle
            tot = 0d0
            do z = 0, cl_zt
                F(z) = 0d0
                if (cl_x(k,z) > 0d0) F(z) = sum(cl_area(1:cl_nb) * cl_alpha(1:cl_nb,k) * cl_s(1:cl_nb) * cl_D(1:cl_nb,z))
                tot = tot + cl_x(k,z) * F(z)
            end do
            if (tot > 0d0) then
                do z = 0, cl_zt
                    cl_share(k,z) = cl_x(k,z) * F(z) / tot
                end do
            end if
        end do
    end subroutine law_finish

    !------------------------------------------------------------
    ! G [cm s^-1 per cm^-3 of the key] and E [cm s^-1] of the current law at radius a [cm] (ln a = lna): the
    ! remap's gsd_ge_iface (CellLaw.G, CellLaw.E)
    !------------------------------------------------------------
    subroutine law_ge(a, lna, G, E)
        real(dp), intent(in) :: a, lna
        real(dp), intent(out) :: G, E
        real(dp) :: Tl, am, NF
        G = exp(gsd_np_interp(lna, cl_lan(1:cl_nb), cl_lG(1:cl_nb), cl_nb))
        if (.not. G > 1d-280) G = 0d0
        E = 0d0
        if (cl_gated) return
        Tl = gsd_np_interp(lna, cl_lac(1:cl_nb), cl_Td(1:cl_nb), cl_nb)
        am = max(a, 1d-30)
        ! per formula unit (the header)
        NF = max((4d0 / 3d0) * PI * am**3 / xc(cl_ic)%V_F, 1d0)
        E = xc(cl_ic)%V_F * vap_flux(cl_ic, Tl) * exp(min(xc(cl_ic)%theta_F * NF**(-1d0/3d0) / Tl, 700d0))
    end subroutine law_ge

    !------------------------------------------------------------
    ! The mirror's _settle (poptrans GrowthSystem.settle): a stage asked for more than it holds gives the excess to
    ! the others in proportion to what they take (to their room if they take nothing); every take ends in [0, have]
    !------------------------------------------------------------
    subroutine gsd_settle(n, take, have)
        integer, intent(in) :: n
        real(dp), dimension(:), intent(inout) :: take
        real(dp), dimension(:), intent(in) :: have
        real(dp), dimension(1:n) :: room, wgt
        logical, dimension(1:n) :: over
        real(dp) :: excess, ws
        integer :: it
        do it = 1, n + 1
            over = take(1:n) > have(1:n)
            if (.not. any(over)) exit
            excess = sum(take(1:n) - have(1:n), mask=over)
            where (over) take(1:n) = have(1:n)
            where (over)
                room = 0d0
            elsewhere
                room = have(1:n) - take(1:n)
            end where
            where (over .or. room <= 0d0)
                wgt = 0d0
            elsewhere
                wgt = take(1:n)
            end where
            ws = sum(wgt)
            if (.not. ws > 0d0) then
                wgt = room
                ws = sum(wgt)
            end if
            if (.not. ws > 0d0) exit
            take(1:n) = take(1:n) + excess * wgt / ws
        end do
        take(1:n) = min(take(1:n), have(1:n))
    end subroutine gsd_settle

    !------------------------------------------------------------
    ! Chain ic's formula: nf elements, their indices into nElement and atoms per gram (for the sinks' returns)
    !------------------------------------------------------------
    subroutine gsd_exchange_formula(ic, nf, iel, pg)
        integer, intent(in) :: ic
        integer, intent(out) :: nf
        integer, dimension(:), intent(out) :: iel
        real(dp), dimension(:), intent(out) :: pg
        nf = xc(ic)%nf
        iel(1:nf) = xc(ic)%iel(1:nf)
        pg(1:nf) = xc(ic)%pg(1:nf)
    end subroutine gsd_exchange_formula

    !------------------------------------------------------------
    ! One chain's exchange over dt [s] (module doc). In: chain ic (its descriptor ch, velocity table vt), its bins'
    ! (N [cm^-3], M [g cm^-3]) after the substep's sinks, the gas nEl(1:n_elements) [cm^-3] as it stands (the earlier
    ! chains' exchanges and this chain's returns in it), the stage fractions x(1:n_elements, 0:GSD_ZMAX) at the
    ! operator's start (normalised), the gas temperature T [K] and n_H [cm^-3], and per bin the precool's T_d [K],
    ! bare fraction and area node astar [cm], the Coulomb factors D(1:nb, 0:zt) (D(:,0) = 1) of the stages present
    ! up to zt, charged (false: neutral grains, the area nodes of the current pieces). Out: N, M (before the top
    ! deposit), nEl (the mirror's (gas - avail) + new), the stage changes dS += (uptakes by settle, releases in x),
    ! upt(e) true for an element with an uptake, oN, oM what grew past the top, changed (false: N, M, nEl as they were),
    ! ok (false: a partner went below zero; nothing written, the element counted). trace: lines 'GSD3b in', 'GSD3b out'.
    !------------------------------------------------------------
    subroutine gsd_exchange_chain(ic, ch, vt, N, M, nEl, x, T, n_H, dt, Td, fbare, astar, D, zt, charged, dS, upt, &
                                  & oN, oM, changed, ok, trace, jumpM)
        integer, intent(in) :: ic, zt
        type(gsd_chain_t), intent(in) :: ch
        type(gsd_vtable_t), intent(inout) :: vt
        real(dp), dimension(:), intent(inout) :: N, M, nEl
        real(dp), dimension(:,0:), intent(in) :: x, D
        real(dp), intent(in) :: T, n_H, dt
        real(dp), dimension(:), intent(in) :: Td, fbare, astar
        logical, intent(in) :: charged, trace
        real(dp), dimension(:,0:), intent(inout) :: dS
        logical, dimension(:), intent(inout) :: upt
        real(dp), intent(out) :: oN, oM
        logical, intent(out) :: changed, ok
        real(dp), intent(out), optional :: jumpM     ! the start mass of the spikes lost below the chain (CODE B1)
        type(gsd_pieces_t) :: P
        real(dp), dimension(1:GSD_NBMAX) :: N1, M1, w, an
        real(dp), dimension(1:GSD_NFORM) :: avail, new
        real(dp), dimension(0:GSD_ZMAX) :: take, have
        real(dp) :: M0, total, tol, cap, x0, x1, r0, r1, a, b, ra, rb, mm, rm, nroot, rroot, lost, tiny, dM, dg, sc, jm
        integer :: nb, nf, k, e, z, it, side, kk, nev, rej
        logical :: done

        nb = ch%nb
        nf = xc(ic)%nf
        oN = 0d0; oM = 0d0
        changed = .false.
        ok = .true.
        if (present(jumpM)) jumpM = 0d0
        gsd_grow_ncall = gsd_grow_ncall + 1
        gsd_xl_skip = .true.
        gsd_xl_nev = 0
        gsd_xl_key = 0
        gsd_xl_rej = 0
        gsd_xl_n = 0d0; gsd_xl_R = 0d0; gsd_xl_tol = 0d0
        call avail_gas(ic, nEl, n_H, avail)
        if (trace) call trace_in()
        ! no bin with both number and mass: nothing to grow on (merged audit CODE B4)
        if (.not. any(N(1:nb) > 0d0 .and. M(1:nb) > 0d0)) then
            gsd_grow_nskip = gsd_grow_nskip + 1
            if (trace) call trace_out()
            return
        end if
        ! the pieces of the current state: area, and the area nodes of neutral grains
        call gsd_pieces(ch, N(1:nb), M(1:nb), P)
        call gsd_area_nodes(ch, N(1:nb), P, an, w)
        cl_ic = ic; cl_nb = nb; cl_nf = nf; cl_zt = zt; cl_T = T; cl_charged = charged
        do k = 1, nb
            cl_Td(k) = Td(k)
            cl_fb(k) = fbare(k)
            cl_area(k) = w(k) * an(k)**2
            cl_an(k) = an(k)
            if (charged) cl_an(k) = astar(k)
            cl_lac(k) = log(gsd_cbrt(sqrt(ch%m_e(k-1) * ch%m_e(k)) / ch%mfac))
            cl_D(k,0) = 1d0
            do z = 1, zt
                cl_D(k,z) = 1d0
                if (charged) cl_D(k,z) = D(k,z)
            end do
        end do
        do k = 1, nf
            cl_n(k) = avail(k)
            cl_x(k,0:zt) = x(xc(ic)%iel(k),0:zt)
        end do
        call law_setup(ic)
        kk = cl_key
        gsd_xl_key = xc(ic)%iel(kk)
        M0 = sum(M(1:nb))
        total = avail(kk) + xc(ic)%pg(kk) * M0
        ! the gates (exact to round-off): no key; no motion of any grain by SKIP_DA a_min at the largest n
        if (.not. total > 0d0) then
            gsd_grow_nskip = gsd_grow_nskip + 1
            if (trace) call trace_out()
            return
        end if
        if (cl_gated .and. maxval(cl_G(1:nb,kk)) * total * dt <= SKIP_DA * ch%a_e(0)) then
            gsd_grow_nskip = gsd_grow_nskip + 1
            if (trace) call trace_out()
            return
        end if
        gsd_xl_skip = .false.
        cap = -1d0
        if (opt_law == LAW_ID_LB12) cap = opt_cap
        call gsd_vtable_new_growth(vt)
        call gsd_remap_prepare(ch, P, vt, prep)
        ! the root
        tol = RTOL * total
        nev = 0
        done = .false.
        x0 = min(max(avail(kk), 0d0), total)
        r0 = resid(x0)
        if (r0 <= 0d0 .and. r0 >= -tol) then
            nroot = x0; rroot = r0; done = .true.
        end if
        if (.not. done) then
            x1 = min(max(x0 - r0, 0d0), total)
            r1 = resid(x1)
            if (x1 == 0d0 .and. r1 >= 0d0) then
                nroot = 0d0; rroot = r1; done = .true.
            else if (r1 <= 0d0 .and. r1 >= -tol) then
                nroot = x1; rroot = r1; done = .true.
            end if
        end if
        if (.not. done) then
            if (r0 > 0d0) then
                b = x0; rb = r0
                if (r1 <= 0d0) then
                    a = x1; ra = r1
                else
                    ra = resid(0d0)
                    a = 0d0
                    if (ra >= 0d0) then
                        nroot = 0d0; rroot = ra; done = .true.
                    end if
                end if
            else
                a = x0; ra = r0
                if (r1 > 0d0) then
                    b = x1; rb = r1
                else
                    b = total; rb = resid(total)
                    if (.not. rb > 0d0) then
                        nroot = total; rroot = rb; done = .true.
                    end if
                end if
            end if
        end if
        if (.not. done) then
            ! the mirror's Illinois loop in [a, b], keeping the R <= 0 side
            side = 0
            do it = 1, 200
                mm = min(max((a * rb - b * ra) / (rb - ra), a), b)
                rm = resid(mm)
                if (rm <= 0d0) then
                    a = mm; ra = rm
                    if (rm >= -tol) exit
                    if (side == -1) rb = rb * 0.5d0
                    side = -1
                else
                    b = mm; rb = rm
                    if (side == 1) ra = ra * 0.5d0
                    side = 1
                end if
                if (b - a <= 1d-15 * b) exit
            end do
            nroot = a; rroot = ra
        end if
        gsd_xl_n = nroot; gsd_xl_R = rroot; gsd_xl_tol = tol; gsd_xl_nev = nev
        gsd_grow_nev = gsd_grow_nev + nev
        ! the binned remap at the root, the key gas and the partners
        call gsd_remap_bins(ch, prep, vt, law_ge, nroot, dt, N1, M1, lost, oN, oM, jm)
        tiny = 1d-30 * max(sum(N(1:nb)), 1d-300)
        call gsd_realisable(ch, N1, M1, tiny)
        sc = sum(M1(1:nb)) + oM
        dM = sc - M0
        new(kk) = max(total - sc * xc(ic)%pg(kk), 0d0)
        rej = 0
        do k = 1, nf
            if (k == kk) cycle
            new(k) = avail(k) - dM * xc(ic)%pg(k)
            if (new(k) < 0d0) then
                if (new(k) < -REJ * (avail(k) + (M0 + max(dM, 0d0)) * xc(ic)%pg(k))) then
                    rej = k
                    exit
                end if
                new(k) = 0d0
            end if
        end do
        if (rej > 0) then
            ok = .false.
            gsd_xl_rej = xc(ic)%iel(rej)
            gsd_grow_nrej(xc(ic)%iel(rej)) = gsd_grow_nrej(xc(ic)%iel(rej)) + 1
            if (trace) call trace_out()
            return
        end if
        ! write: the bins, the gas, the stages
        N(1:nb) = N1(1:nb)
        M(1:nb) = M1(1:nb)
        if (present(jumpM)) jumpM = jm
        do k = 1, nf
            e = xc(ic)%iel(k)
            dg = new(k) - avail(k)
            nEl(e) = (nEl(e) - avail(k)) + new(k)
            if (dg < 0d0) then
                do z = 0, zt
                    take(z) = -dg * cl_share(k,z)
                    have(z) = avail(k) * cl_x(k,z)
                end do
                call gsd_settle(zt + 1, take(0:zt), have(0:zt))
                dS(e,0:zt) = dS(e,0:zt) - take(0:zt)
                upt(e) = .true.
            else
                dS(e,0:zt) = dS(e,0:zt) + dg * cl_x(k,0:zt)
            end if
        end do
        changed = .true.
        if (trace) call trace_out()
    contains
        ! R(n) = n + per_gram_k M(n) - total (the mirror's residual)
        real(dp) function resid(n)
            real(dp), intent(in) :: n
            call gsd_vtable_set_n(vt, n, cap)
            resid = n + gsd_remap_mass(ch, prep, vt, law_ge, n, dt) * xc(ic)%pg(kk) - total
            nev = nev + 1
        end function resid
        subroutine trace_in()
            write(*,'(A,5I4,*(ES25.16E3))') 'GSD3b in  ', ic, nb, nf, zt, merge(1, 0, charged), T, n_H, dt, Td(1:nb), &
                & fbare(1:nb), astar(1:nb), (nEl(xc(ic)%iel(k)), k = 1, nf), (avail(k), k = 1, nf), &
                & ((x(xc(ic)%iel(k),z), z = 0, zt), k = 1, nf), ((D(k,z), z = 0, zt), k = 1, nb), N(1:nb), M(1:nb)
        end subroutine trace_in
        subroutine trace_out()
            write(*,'(A,I4,L2,3I4,L2,*(ES25.16E3))') 'GSD3b out ', ic, ok, gsd_xl_key, gsd_xl_nev, gsd_xl_rej, gsd_xl_skip, &
                & gsd_xl_n, gsd_xl_R, gsd_xl_tol, N(1:nb), M(1:nb), oN, oM, (nEl(xc(ic)%iel(k)), k = 1, nf)
        end subroutine trace_out
    end subroutine gsd_exchange_chain

    !------------------------------------------------------------
    ! gsd_update_test (slot 0): the law block of an operation (module doc) -> the test chain's constants (rho must be
    ! the case's) and the options; nion(1:nf) the formula's ion stages. Element indices are atomic numbers.
    !------------------------------------------------------------
    subroutine gsd_exchange_read_test(u, rho, nion)
        use constants, only: amu2g
        integer, intent(in) :: u
        real(dp), intent(in) :: rho
        integer, dimension(:), intent(out) :: nion
        character(len=256) :: fname, code, mat
        character(len=32) :: law, sticking, ice, co
        real(dp), dimension(XB) :: buf
        real(dp) :: alpha, sice0, cod, cap, sc, mF
        real(dp), dimension(GSD_NFORM) :: mm
        integer :: k
        read(u,*) fname
        read(u,*) law, sticking, ice, co
        read(u,*) alpha, sice0, cod, cap, sc
        call read_xfile(fname, buf, code, mat)
        if (buf(12) /= 1d0) then
            write(*,*) 'gsd_update_test: cannot read the exchange constants ', trim(fname)
            call clean_stop()
        end if
        call unpack_xconst(buf, xc(0))
        read(u,*) mm(1:xc(0)%nf)
        read(u,*) nion(1:xc(0)%nf)
        if (abs(xc(0)%rho / rho - 1d0) > 1d-12) then
            write(*,*) 'gsd_update_test: the exchange file is for another density ', xc(0)%rho, rho
            call clean_stop()
        end if
        mF = 0d0
        do k = 1, xc(0)%nf
            xc(0)%m_amu(k) = mm(k)
            xc(0)%m_g(k) = mm(k) * amu2g
            mF = mF + xc(0)%nu(k) * mm(k)
        end do
        do k = 1, xc(0)%nf
            xc(0)%pg(k) = xc(0)%nu(k) / (mF * amu2g)
        end do
        xc(0)%V_F = mF * amu2g / rho
        xc(0)%V_u = xc(0)%m_unit * AMU_V / rho
        xc(0)%theta_F = xc(0)%theta * (xc(0)%V_F / xc(0)%V_u)**(2d0/3d0)
        xc(0)%scale = sc
        xc(0)%have = .true.
        call set_options(law, sticking, ice, co, alpha, sice0, cod, cap)
    end subroutine gsd_exchange_read_test

    !------------------------------------------------------------
    ! gsd_update_test: the cell lines of operations 24, 25, 27 and 29 after the law block (module doc), for nb bins:
    ! 'T n_H' ('T n_H dt' if with_dt); T_d, f_bare, a_node (a line of nb each); 'charged zt'; the stage fractions
    ! x(e, 0:zt) of the formula's elements (nf lines); D(b, 0:zt) (nb lines); the gas of the formula (one line)
    !------------------------------------------------------------
    subroutine gsd_exchange_read_state(u, nb, with_dt, T, n_H, dt, Td, fb, an, charged, zt, x, D, nEl)
        integer, intent(in) :: u, nb
        logical, intent(in) :: with_dt
        real(dp), intent(out) :: T, n_H
        real(dp), intent(inout) :: dt
        real(dp), dimension(:), intent(out) :: Td, fb, an, nEl
        logical, intent(out) :: charged
        integer, intent(out) :: zt
        real(dp), dimension(:,0:), intent(out) :: x, D
        integer :: k, i, ich
        if (with_dt) then
            read(u,*) T, n_H, dt
        else
            read(u,*) T, n_H
        end if
        read(u,*) Td(1:nb)
        read(u,*) fb(1:nb)
        read(u,*) an(1:nb)
        read(u,*) ich, zt
        charged = ich /= 0
        x = 0d0
        do k = 1, xc(0)%nf
            read(u,*) x(xc(0)%iel(k),0:zt)
        end do
        D = 1d0
        do i = 1, nb
            read(u,*) D(i,0:zt)
        end do
        nEl = 0d0
        read(u,*) (nEl(xc(0)%iel(k)), k = 1, xc(0)%nf)
    end subroutine gsd_exchange_read_state

    !------------------------------------------------------------
    ! gsd_update_test's operations 24-26 and 29 (module doc) on the case's chain ch and state (N, M)
    !------------------------------------------------------------
    subroutine gsd_exchange_test_op(op, u_in, u_out, ch, N, M, vt)
        integer, intent(in) :: op, u_in, u_out
        type(gsd_chain_t), intent(in) :: ch
        real(dp), dimension(:), intent(inout) :: N, M
        type(gsd_vtable_t), intent(inout) :: vt
        real(dp), dimension(1:GSD_NBMAX) :: Td, fb, an, Nc, Mc, w, aa
        real(dp), dimension(1:GSD_NBMAX,0:GSD_ZMAX) :: D
        real(dp), dimension(1:n_elements,0:GSD_ZMAX) :: x, dS
        real(dp), dimension(1:n_elements) :: nEl, nEl0
        logical, dimension(1:n_elements) :: upt
        integer, dimension(1:GSD_NFORM) :: nion
        real(dp), allocatable :: radii(:), t1(:), t2(:)
        real(dp) :: T, n_H, dt, nO, G0, oN, oM, Gp, Ep, n0, share, dM
        integer :: nb, nf, zt, k, i, np, nrep, rep, nv
        integer(kind=8) :: c0, c1, crate
        type(gsd_pieces_t) :: P
        logical :: charged, changed, ok

        nb = ch%nb
        select case (op)
        case (24, 25, 29)
            nrep = 1
            if (op == 29) then
                read(u_in,*) i, nrep
            else
                read(u_in,*)
            end if
            write(u_out,'(A,I3)') 'op', op
            call gsd_exchange_read_test(u_in, ch%rho, nion)
            nf = xc(0)%nf
            dt = 0d0
            call gsd_exchange_read_state(u_in, nb, op /= 24, T, n_H, dt, Td, fb, an, charged, zt, x, D, nEl)
            if (op == 24) then
                read(u_in,*) nO, G0
                read(u_in,*) np
                allocate(radii(np))
                read(u_in,*) radii
                write(u_out,'(*(ES25.16E3))') (gsd_bare_fraction(nO, T, G0, Td(i)), i = 1, nb)
                ! the law alone (as the exchange sets it up)
                call gsd_pieces(ch, N(1:nb), M(1:nb), P)
                call gsd_area_nodes(ch, N(1:nb), P, aa, w)
                cl_ic = 0; cl_nb = nb; cl_nf = nf; cl_zt = zt; cl_T = T; cl_charged = charged
                do i = 1, nb
                    cl_Td(i) = Td(i); cl_fb(i) = fb(i)
                    cl_area(i) = w(i) * aa(i)**2
                    cl_an(i) = aa(i)
                    if (charged) cl_an(i) = an(i)
                    cl_lac(i) = log(gsd_cbrt(sqrt(ch%m_e(i-1) * ch%m_e(i)) / ch%mfac))
                    cl_D(i,0:zt) = 1d0
                    if (charged) cl_D(i,0:zt) = D(i,0:zt)
                    cl_D(i,0) = 1d0
                end do
                call avail_gas(0, nEl, n_H, cl_n)
                do k = 1, nf
                    cl_x(k,0:zt) = x(xc(0)%iel(k),0:zt)
                end do
                call law_setup(0)
                write(u_out,'(*(ES25.16E3))') cl_s(1:nb)
                write(u_out,'(*(ES25.16E3))') cl_v(1:nf)
                do i = 1, nb
                    write(u_out,'(*(ES25.16E3))') cl_alpha(i,1:nf), cl_coul(i,1:nf), cl_G(i,1:nf)
                end do
                write(u_out,'(2I4,ES25.16E3)') cl_key, merge(1, 0, cl_gated), xc(0)%T_gate
                write(u_out,'(*(ES25.16E3))') cl_area(1:nb)
                do k = 1, nf
                    write(u_out,'(*(ES25.16E3))') cl_share(k,0:zt)
                end do
                allocate(t1(np), t2(np))
                do i = 1, np
                    call law_ge(radii(i), log(radii(i)), Gp, Ep)
                    t1(i) = Gp; t2(i) = Ep
                end do
                write(u_out,'(*(ES25.16E3))') t1
                write(u_out,'(*(ES25.16E3))') t2
                write(u_out,'(*(ES25.16E3))') (cond_alpha(0, max(Td(i), 1d0)), i = 1, nb)
                write(u_out,'(*(ES25.16E3))') (vap_flux(0, Td(i)), i = 1, nb)
                do i = 1, nb
                    write(u_out,'(*(ES25.16E3))') (gsd_growth_stick(0, xc(0)%Z(k), T, Td(i), fb(i)), k = 1, nf)
                end do
                ! F22: the bare fraction of a cell without photons (no photodesorption)
                write(u_out,'(*(ES25.16E3))') (gsd_bare_fraction(nO, T, G0, Td(i), dark=.true.), i = 1, nb)
                deallocate(radii, t1, t2)
                return
            end if
            ! 25, 29: the exchange
            nEl0 = nEl
            if (op == 29) then
                call system_clock(c0, crate)
                do rep = 1, nrep
                    Nc(1:nb) = N(1:nb); Mc(1:nb) = M(1:nb); nEl = nEl0
                    dS = 0d0; upt = .false.
                    call gsd_exchange_chain(0, ch, vt, Nc, Mc, nEl, x, T, n_H, dt, Td, fb, an, D, zt, charged, dS, upt, &
                        & oN, oM, changed, ok, .false.)
                end do
                call system_clock(c1)
                write(u_out,'(ES25.16E3,2I8)') 1d6 * dble(c1 - c0) / dble(crate) / dble(nrep), gsd_xl_nev, &
                    & merge(1, 0, gsd_xl_skip)
                return
            end if
            dS = 0d0; upt = .false.
            Nc(1:nb) = N(1:nb); Mc(1:nb) = M(1:nb)
            call gsd_exchange_chain(0, ch, vt, Nc, Mc, nEl, x, T, n_H, dt, Td, fb, an, D, zt, charged, dS, upt, &
                & oN, oM, changed, ok, .false.)
            k = 0
            do i = 1, nf
                if (xc(0)%iel(i) == gsd_xl_key) k = i
            end do
            dM = sum(Mc(1:nb)) + oM - sum(M(1:nb))
            if (.not. changed) dM = 0d0
            write(u_out,'(5I6,L3,*(ES25.16E3))') k, gsd_xl_nev, merge(1, 0, gsd_xl_skip), merge(1, 0, ok), &
                & gsd_xl_rej, changed, gsd_xl_n, gsd_xl_R, gsd_xl_tol
            write(u_out,'(*(ES25.16E3))') Nc(1:nb)
            write(u_out,'(*(ES25.16E3))') Mc(1:nb)
            write(u_out,'(*(ES25.16E3))') oN, oM, dM
            write(u_out,'(*(ES25.16E3))') (nEl(xc(0)%iel(k)), k = 1, nf)
            do k = 1, nf
                write(u_out,'(*(ES25.16E3))') dS(xc(0)%iel(k),0:zt)
            end do
            if (ok .and. changed) then
                ! the state advances, what grew past the top into the top bin (gsd_top_deposit's arithmetic)
                N(1:nb) = Nc(1:nb); M(1:nb) = Mc(1:nb)
                if (oM > 0d0) then
                    N(nb) = N(nb) + oN
                    M(nb) = M(nb) + oM
                    N(nb) = max(N(nb), M(nb) / ch%m_e(nb))
                end if
            end if
        case (26)
            read(u_in,*) i, nv
            write(u_out,'(A,I3)') 'op', op
            allocate(t1(nv), t2(nv), radii(nv))
            read(u_in,*) t1
            read(u_in,*) t2
            call gsd_settle(nv, t1, t2)
            write(u_out,'(*(ES25.16E3))') t1
            read(u_in,*) n0
            read(u_in,*) t1          ! x0
            read(u_in,*) t2          ! dS
            radii = max(n0 * t1 + t2, 0d0)
            share = sum(radii)
            if (share > 0d0) radii = radii / share
            write(u_out,'(*(ES25.16E3))') radii, share
            deallocate(t1, t2, radii)
        end select
    end subroutine gsd_exchange_test_op

end module dust_gsd_exchange
