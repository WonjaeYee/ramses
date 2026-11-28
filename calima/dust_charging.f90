module dust_charging

    use dust_commons
    use dust_utils
    use iso_c_binding, only: c_double

    implicit none
    

    ! charging_model = 'WDB06isrf': WDB06 charging under a uniform ISRF, per dust bin, from
    ! pyCALIMA export_dust_charging_isrf (dust_charging_isrf_DustBin_XX.dat in dust_tables_dir).
    ! Planes: <Z>, sigma_Z, ln Gamma_1, lambda_1, ln D_j (ISRF_ND), then ln alpha_i (ISRF_NA) of the
    ! grain-assisted recombination of the ions RI_ATOMIC (WDB06rt part below; pyCALIMA
    ! RECOMB_IONS), read only for dust_ion_recombination with WDB06isrf
    integer, parameter :: ISRF_ND = 4, ISRF_NA = 10, ISRF_NQ_CHARGE = 4 + ISRF_ND, ISRF_NQ = ISRF_NQ_CHARGE + ISRF_NA
    integer, parameter, dimension(ISRF_ND) :: ISRF_DCHARGE = (/-1, 1, 2, 3/)  ! impactor charges of the D planes
    integer :: isrf_nT = 0, isrf_nX = 0, isrf_nqload = 0
    real(dp) :: isrf_lT0 = 0d0, isrf_lT1 = 0d0, isrf_dlT = 1d0, isrf_lX0 = 0d0, isrf_lX1 = 0d0, isrf_dlX = 1d0
    real(dp), pointer, contiguous :: isrf_q(:,:,:,:) => null()   ! (isrf_nqload, nT, nX, ndust): ISRF_NQ_CHARGE or ISRF_NQ planes; node-shared with shared_tables

    ! ======================================================== charging_model = 'WDB06rt'
    ! Grain charging, photoelectric heating, recombination cooling and grain-assisted
    ! ion recombination from the local RT photon groups (charging_model = 'WDB06rt').
    !
    ! Tables: pyCALIMA  pycalima.models.dust_charge.export_dust_charging_rtgroups
    ! writes one file per dust bin, dust_charging_rtgroups_DustBin_XX.dat, with
    ! the photoemission and heating rates per unit photon flux of every group,
    ! K_g(U) [cm^2] and H_g(U) [cm^2 eV], tabulated in grain potential U and in the
    ! group mean energy (blackbody within-group shapes), and hot-gas tables in
    ! (T, U) for gas-electron secondaries and electron pass-through.
    !
    ! Per cell and bin, with Up(Z) = sum_g c_red N_g K_g(U) + ion capture +
    ! gas-electron secondaries and Down(Z) = electron capture, the charge is found
    ! from detailed balance, g(Z) = ln Up(Z) - ln Down(Z+1):
    !  - root Z* of g and sigma^2 = -1/g'(Z*); if sigma < 3, P(Z) exactly on the
    !    integers around Z* (window trimmed to P > DISCRETE_TAIL = 1e-5 of its maximum), else
    !    a Gaussian of mean Z*+1/2, whose heating and cooling are those at Z*+1/2;
    !  - d/d ln T of <Z>, sigma, Gamma, Lambda (dlnT > 0), which serve the cooling
    !    solver's T(1 +- 1e-5) calls: analytic on a discrete window, from the pair
    !    g(Z* +- 1/2) re-evaluated at T(1 + dlnT) for a Gaussian;
    !  - grain-assisted recombination alpha_i of the RTG_NRI singly charged ions
    !    (case A thresholds): the exact sum on a discrete window; for a Gaussian, the
    !    segmented Chebyshev reconstruction of ln P (recomb_fit), for the bins dust_interface
    !    finds important; else the Gaussian estimate (recomb_gauss), or, where the tail of P(Z)
    !    toward Z = 0 carries alpha, its sum over a model of g exact at the kink (tail_sums);
    !  - <Z> and sigma of a Gaussian from a model of g over its width (wide_moments: g at m -+ 1.5 sigma, PCHIP,
    !    Gauss-Hermite), Gamma and Lambda at that <Z>; Z* and the derivatives the Gaussian's;
    !  - Coulomb factors of a Gaussian (dust_interface Dmode 1): the Gaussian ones (ratio 1), or
    !    where the tail carries them the tail_sums factors (dabs; dust_interface keeps them as a ratio
    !    over the Gaussian ones at the solve's <Z>, sigma and T, so that predictions follow the drift).
    ! tail_sums (charge_lg5_20261118) is not in pyCALIMA yet: there a wide P(Z)'s alpha estimate and
    ! Coulomb factors stay Gaussian, and differ from these where the tail is used.
    ! rtg_lattice: the lattice closure LG5 (rtgroups_solve_lg) in place of the root, width and window: the
    ! full rates at the 5 (7) integer charges around the mode of P(Z) only, with the same rates and wide
    ! closure; at 22 bins 1.5-4.4x cheaper (2.2-2.9x with alpha and the Coulomb factors), within the
    ! documented charging uncertainties of the exact P(Z) (charge_lg5_20261118, reduced_charge_model_20261117).
    ! Warm start (RTGState, kept per cell and bin by dust_interface): a discrete
    ! window is regrown in the new cell with no root search; a Gaussian's root costs
    ! g at Z*_prev +- 1/2.
    !
    ! This is a transcription of pycalima.models.dust_charge.rt_group_charging.
    ! GroupChargingTable.solve with kernels='pchip': same file, constants,
    ! interpolation and iteration, so the two agree to round-off. Change them
    ! together. Implementation differences that do not change the results beyond
    ! round-off: P on a window by running products of Up/Down (Python: exp of the
    ! cumulative sum of g), the U index of every integer charge cached per bin, and
    ! rates, heating and cooling of each integer of a window evaluated once.
    !
    ! Ion capture includes H+, He+ and He++ only. The UV background
    ! (rtz_UV_background_G0, in Habing units) adds G0_bg * K_bg(U) to the
    ! photoemission (Mathis ISRF kernels in the table). Cells with no local RT
    ! photons use a (log T, log ne) table of the full solve at the run's G0 (ions:
    ! H+ with n = ne), built once at first use and again only if G0 changes.
    ! recombination of a wide P(Z) in rtgroups_solve_bin: none, the Gaussian estimate, the (reused) fit
    integer, parameter :: RTG_ALPHA_NONE = 0, RTG_ALPHA_GAUSS = 1
    ! dust_interface fits only the wide bins with more than this share of an ion's grain recombination
    real(dp), parameter :: RTG_RECOMB_IMPORTANT = 0.1d0
    ! rtgroups_predict guards: identical to pyCALIMA rt_group_charging PREDICT_WIDE_ZERO, _WIDE_DZ
    real(dp), parameter :: PREDICT_WIDE_ZERO = 0.5d0, PREDICT_WIDE_DZ = 1d0
    ! ... and a wide P(Z) is linearised (else corrected) within PREDICT_LIN_TOL, _DZ and _ZERO
    real(dp), parameter :: PREDICT_LIN_TOL = 0.1d0, PREDICT_LIN_DZ = 0.25d0, PREDICT_LIN_ZERO = 1d0

    ! constants: identical to pyCALIMA shared_physics / rt_group_charging
    real(dp), parameter :: RTG_KB = 1.380649d-16, RTG_ME = 9.1093837015d-28
    real(dp), parameter :: RTG_ESTATC = 4.8032047d-10, RTG_EV2ERG = 1.602176634d-12
    real(dp), parameter :: RTG_PI = 3.14159265358979323846d0, RTG_TINY = 1d-300
    real(dp), parameter :: RTG_E2EVCM = RTG_ESTATC**2 / RTG_EV2ERG
    real(dp), parameter :: RTG_MU = 1.66053906660d-24
    real(dp), parameter :: GRAPHITE_WF = 4.4d0, SILICATE_WF = 8.0d0, SILICATE_GAP = 5.0d0
    real(dp), parameter :: U_SCALE = 0.5d0, SIGMA_DISCRETE = 3d0, DISCRETE_TAIL = 1d-5
    ! CH1 (calima_cost_phase2): a cold solve walks at most LAT_NWALK charges on the lattice from its guess
    integer, parameter :: LAT_NWALK = 4
    integer, parameter :: SIGMA_CHORD_ITER = 3       ! at most this many chords for the width of a wide P(Z)
    integer, parameter :: MAX_DISCRETE_STATES = 121, NBUF = 3*MAX_DISCRETE_STATES + 4
    real(dp), parameter :: M_HION = 1.67262192d-24, M_HEION = 6.6446573d-24
    ! uniform-G0 table grid: identical to pyCALIMA rt_group_charging UNIF_LT / UNIF_LNE
    integer, parameter :: NUNI_T = 81, NUNI_NE = 97
    real(dp), parameter :: UNI_LT0 = 1d0, UNI_LT1 = 9d0, UNI_LNE0 = -8d0, UNI_LNE1 = 8d0
    ! grain-assisted recombination: pyCALIMA RECOMB_IONS and RECOMB_* (rt_group_charging)
    integer, parameter :: RTG_NRI = 10
    real(dp), parameter :: RI_MASS(RTG_NRI) = (/1.00794d0, 4.002602d0, 12.0107d0, 14.0067d0, 15.9994d0, &
                                                20.1797d0, 24.305d0, 28.0855d0, 32.065d0, 55.845d0/)
    real(dp), parameter :: RI_IP(RTG_NRI) = (/13.598d0, 24.587d0, 11.260d0, 14.534d0, 13.618d0, &
                                              21.565d0, 7.646d0, 8.152d0, 10.360d0, 7.902d0/)
    integer, parameter :: RECOMB_FIT_N = 5, RECOMB_FIT_NA = 5, RECOMB_KINK = 2
    real(dp), parameter :: RECOMB_PER_NODE = 5d0, RECOMB_DOWN = 8d0, RECOMB_UP = 5d0, RECOMB_REACH = 8d0
    real(dp), parameter :: RECOMB_CUT = 25d0, RECOMB_EPS = 0.08d0
    real(dp), parameter :: RECOMB_FLOOR = log(1d-8)
    real(dp), parameter :: MATHIS_BREAKS(4) = (/5.04d0, 9.26d0, 11.2d0, 13.6d0/)
    real(dp), parameter :: NONE = -huge(1d0)
    integer, parameter :: MAXP = 4096       ! fit pieces
    integer, parameter :: MAXB = 64         ! break charges

    type RTGroupTable
        integer :: material = 0, nG = 0, nU = 0, nTs = 0, nTh = 0, nZ = 0
        real(dp) :: a = 0d0, W = 0d0, Zmin = 0d0, Zmax = 0d0, x0 = 0d0, dx = 0d0
        real(dp), allocatable :: L0(:), L1(:), U(:), lTs(:), egy(:,:)        ! egy(nTs,nG)
        ! the kernels and hot-electron tables: node-shared with shared_tables (read-only after init)
        real(dp), pointer, contiguous :: K(:,:,:) => null(), H(:,:,:) => null()  ! (nU,nTs,nG)
        real(dp), allocatable :: lTh(:)
        real(dp), pointer, contiguous :: delta(:,:) => null(), Ptr(:,:) => null(), &
                                         fcool(:,:) => null(), Ebar(:,:) => null()  ! (nU,nTh)
        real(dp), allocatable :: KgT(:,:), HgT(:,:), mKT(:,:), mHT(:,:)      ! (nG,nU) kernels, PCHIP slopes
        real(dp), allocatable :: egy_used(:)
        real(dp), allocatable :: Kbg(:), Hbg(:), mKb(:), mHb(:)              ! (nU) Mathis ISRF, G0 = 1
        real(dp) :: G0_uni = -1d0
        real(dp), allocatable :: uni(:,:,:)                                  ! (4,NUNI_T,NUNI_NE)
        real(dp) :: stick_pos = 0d0, stick_neg = 0d0                         ! WD01 sticking, Z > 0 / Z <= 0
        real(dp) :: Zth(RTG_NRI) = 0d0                                       ! case-A recombination thresholds
        real(dp), allocatable :: edge0(:), edge1(:)                          ! (nG) charges where IP(a,Z) crosses L0, L1
        real(dp) :: edgebg(4) = NONE                                         ! ... and the Mathis breaks
        integer, allocatable :: iuz(:)                                       ! (nZ) U index of each integer charge
        ! CH3: the kernels at each integer charge (nG, nZ), the background's (nZ), and theta(nu) of DS87 for
        ! nu = |Z| and |Z|/2 (0:nZ)
        real(dp), allocatable :: KZ(:,:), HZ(:,:), KbZ(:), HbZ(:), thZ(:), thZ2(:)
        integer :: iZmin = 0                                                 ! CH4: nint(Zmin)
        real(dp), allocatable :: wuz(:)
        integer :: jpos = 1                                                  ! first U node > 0
    end type RTGroupTable

    type RTGResult
        real(dp) :: Zmean = 0d0, Zsigma = 0d0, Gamma = 0d0, Lambda = 0d0, Lambda_auto = 0d0, Zstar = 0d0
        real(dp) :: dZmean = 0d0, dZsigma = 0d0, dGamma = 0d0, dLambda = 0d0   ! d/d ln T (dLambda: of Lambda + auto)
        real(dp) :: alpha(RTG_NRI) = 0d0                                         ! cm^3 s^-1 per grain
        logical :: discrete = .false.
        ! sens of rtgroups_solve_bin: d/d ln S (every photon density scaled) and d/d ln N (n_e and the
        ! ion densities scaled), for rtgroups_predict (dLambda: of Lambda + auto)
        real(dp) :: dZmean_S = 0d0, dZsigma_S = 0d0, dGamma_S = 0d0, dLambda_S = 0d0
        real(dp) :: dZmean_N = 0d0, dZsigma_N = 0d0, dGamma_N = 0d0, dLambda_N = 0d0
        logical :: predicted = .false.                                           ! rtgroups_predict, not solved
    end type RTGResult

    ! warm state of one bin in one cell (dust_interface keeps one per cell and bin)
    type RTGState
        logical :: valid = .false., discrete = .false.
        real(dp) :: Zstar = 0d0, wlo = 0d0, whi = 0d0        ! last root; discrete window ends
        real(dp) :: Zsigma = 0d0                             ! last width (start of the chord of a wide P(Z))
        ! rtgroups_predict anchor: the last solve of this bin in this cell with sens (inputs, the
        ! per-group photoemission kernel at its Z*, its result with the sensitivities)
        logical :: anchored = .false.
        real(dp) :: aT = 0d0, ane = 0d0, anion(3) = 0d0, acred = 0d0, aG0 = 0d0, akbg = 0d0
#ifdef RT
        real(dp) :: aNp(NGROUPS) = 0d0, akstar(NGROUPS) = 0d0   ! the run's groups (the tables have them)
#else
        real(dp) :: aNp(1) = 0d0, akstar(1) = 0d0
#endif
        real(dp) :: adla(RTG_NRI, 3) = 0d0   ! discrete P(Z): d ln alpha_i / d ln S, N, T
        real(dp) :: alg(RTG_NRI) = 0d0       ! wide P(Z): its Gaussian estimate of ln alpha_i
        type(RTGResult) :: ar
        real(dp) :: Dratio(4) = 1d0          ! rtgroups_coulomb_ratio at the last full solve (impactor charges -1, 1, 2, 3)
        logical :: Dabs = .false.            ! Dratio holds the factors themselves (a wide P(Z)'s tail, tail_sums)
        logical :: atail = .false.           ! the last solve's alpha came from tail_sums (no prediction of it)
    end type RTGState

    integer, parameter :: RI_ATOMIC(RTG_NRI) = (/1, 2, 6, 7, 8, 10, 12, 14, 16, 26/)   ! atomic numbers of the RI_* ions

    type(RTGroupTable), allocatable, save :: rtg(:)
    real(dp), save :: exp_m745 = -1d0                 ! exp(-745d0) (run time, first use), the clamp of the repulsive Coulomb terms (P8)
    real(dp), save :: ri_hlnm(RTG_NRI) = 0d0          ! 0.5 ln(RI_MASS), set at init

    ! The state of one bin in one cell (set_cell; set_cell_T for another temperature), passed to every
    ! function of the rates, so that each depends on its arguments only. Ions 1 (H+) and 2 (He+) both
    ! have z = 1, hence the same tau and the same J~(Z, 1, tau)
    type CellState
        integer :: bin = 0                        ! the dust bin (rtg)
        real(dp) :: T = 0d0, ne = 0d0, G0 = 0d0   ! gas temperature [K], n_e [cm^-3], UV background [Habing]
#ifdef RT
        real(dp) :: cN(NGROUPS) = 0d0             ! c_red N_g of the groups [cm^-2 s^-1]
#else
        real(dp) :: cN(1) = 0d0
#endif
        real(dp), dimension(3) :: nion = 0d0, zion = (/1d0, 1d0, 2d0/)   ! H+, He+, He++: n [cm^-3], z
        ! at T: thermal speeds, DS87 tau, arrival rates per unit J~ (pi a^2 n v) of the electrons and ions
        real(dp) :: ve = 0d0, tau_e = 0d0, arr_e = 0d0
        real(dp), dimension(3) :: vion = 0d0, tau_ion = 0d0, arr_ion = 0d0
        real(dp) :: geoA = 0d0                    ! pi a^2 (8kT / pi m_u)^1/2 (ion capture per J~ at z = 1)
        integer :: kh = 1                         ! the hot-gas tables at log T: index, weight, d/d ln T step
        real(dp) :: vh = 0d0, dhot = 0d0
    end type CellState
    ! T-independent part of g of the last GM_N charges of the cell (gfun; set_cell empties it):
    ! U index and weight of Z and Z + 1, photoemission at Z. GM_N covers the pair and up to
    ! SIGMA_CHORD_ITER chords of a wide P(Z), re-evaluated at T(1 + dlnT)
    integer, parameter :: GM_N = 2 + 2*SIGMA_CHORD_ITER
    real(dp) :: gm_Z(GM_N), gm_w(GM_N), gm_w1(GM_N), gm_photo(GM_N)
    integer :: gm_i(GM_N), gm_i1(GM_N), gm_used = 0, gm_next = 1

    ! discrete window: per-integer quantities, indexed by charge - b_base
    integer :: b_base
    real(dp), dimension(NBUF) :: b_up, b_dn, b_gam, b_lam, b_lamd, b_dup, b_ddn, b_dlam, b_A, b_P, b_ph, b_dA
    ! CH4: ln max(Up, tiny), ln max(Down, tiny) of each buffered charge, once computed (gwin)
    real(dp), dimension(NBUF) :: b_lu, b_ld
    logical, dimension(NBUF) :: b_oku = .false., b_okd = .false.
    ! rtgroups_solve_lg: the buffered charges it has evaluated in this solve
    logical, dimension(NBUF), save :: lg_ev = .false.
    ! recombination fit work
    real(dp), allocatable, save :: f_Zn(:), f_lnP(:), f_lnA(:), f_v(:), f_ps(:), f_row(:)
    integer :: np_
    real(dp) :: pc_p(MAXP), pc_q(MAXP), pc_vals(5,MAXP), pc_c(5,MAXP), pc_ci(6,MAXP), pc_cd(5,MAXP), pc_cA(5,MAXP)
    integer :: pc_kind(MAXP), pc_nc(MAXP), pc_ncA(MAXP), pc_order(MAXP)

    interface
        real(c_double) function expm1(x) bind(c, name='expm1')
            import :: c_double
            real(c_double), value :: x
        end function expm1
        real(c_double) function log1p(x) bind(c, name='log1p')
            import :: c_double
            real(c_double), value :: x
        end function log1p
    end interface

    private
    public :: compute_Coulomb_focusing_ions, &
              init_dust_charging_isrf, isrf_lookup, ISRF_ND, ISRF_DCHARGE, isrf_have
    public :: init_dust_charging_rtgroups, rtgroups_set_group_energies, rtgroups_solve_bin, &
              rtgroups_refine_alpha, rtgroups_uniform_lookup, rtgroups_predict, rtgroups_solve_lg, &
              rtgroups_coulomb_ratio, rtgroups_lg_fits
    public :: dust_charge_moments, coul_term, rtgroups_table_bytes
    public :: RTGState, RTGResult, RTG_NRI, RTG_ALPHA_NONE, RTG_ALPHA_GAUSS, RI_ATOMIC, &
              RTG_RECOMB_IMPORTANT

    contains

    subroutine init_dust_charging_isrf
        ! Reads the uniform-ISRF WDB06 charging tables of every dust bin (pyCALIMA
        ! export_dust_charging_isrf): <Z>, sigma_Z, ln Gamma_1, lambda_1 and ln D_j on equally
        ! spaced (log10 T, log10 n_e/G0), the same grid for every bin, each for the grain radius
        ! of its bin; see isrf_lookup. The ln alpha_i planes only for dust_ion_recombination with
        ! WDB06isrf (WDB06rt computes its own)
        use amr_commons, only: myid
        use node_shared, only: node_reader, node_tables, node_bcast_i, node_bcast_r8, node_alloc_r8_4, node_publish
        implicit none
        integer :: ii, k, i, nver, nT, nX, nQ, istat
        integer :: nbuf(2)
        real(dp) :: a_tab
        integer, parameter :: u = 31
        character(len=40) :: dustlabel
        character(len=512) :: fname, line
        real(dp), allocatable :: lT(:), lX(:)

        do ii = 1, ndust
            write(dustlabel, '(A,I2.2)') 'DustBin_', ii
            if (len_trim(charging_table_label(ii)) > 0) dustlabel = charging_table_label(ii)
            fname = trim(dust_tables_dir)//'dust_charging_isrf_'//trim(dustlabel)//'.dat'
            ! With shared_tables, node rank 0 reads the file and the node shares isrf_q
            nT = 0 ; nX = 0
            if (node_reader()) then
            open(u, file=trim(fname), status='old', action='read', iostat=istat)
            if (istat /= 0) then
                if (myid == 1) write(*,*) 'ERROR: cannot open ', trim(fname), ' (pyCALIMA export_dust_charging_isrf: ', &
                    'charging_model=''WDB06isrf'', and the PE heating of models other than WDB06rt)'
                call clean_stop
            end if
            do                                                  ! the header
                read(u, '(A)') line
                if (line(1:1) /= '#') exit
            end do
            read(line, *) nver, nT, nX, nQ, a_tab
            if (nver /= 2 .or. nQ /= ISRF_NQ) then
                if (myid == 1) write(*,*) 'ERROR: ', trim(fname), ' has format ', nver, ' with ', nQ, &
                    ' quantities; expected format 2 with ', ISRF_NQ, ' (re-export the tables)'
                call clean_stop
            end if
            if (abs(a_tab - dustbins_props(ii)%asize_cm) > 1d-6*a_tab) then
                if (myid == 1) write(*,*) 'ERROR: ', trim(fname), ' is for a = ', a_tab, &
                    ' cm, bin ', ii, ' has asize = ', dustbins_props(ii)%asize_cm, ' cm'
                call clean_stop
            end if
            end if
            nbuf = (/nT, nX/)
            call node_bcast_i(nbuf, 2)
            nT = nbuf(1) ; nX = nbuf(2)
            allocate(lT(nT), lX(nX))
            if (node_reader()) then
            read(u, *) lT
            read(u, *) lX
            end if
            call node_bcast_r8(lT, nT)
            call node_bcast_r8(lX, nX)
            if (ii == 1) then
                isrf_nT = nT
                isrf_nX = nX
                isrf_lT0 = lT(1)
                isrf_lT1 = lT(nT)
                isrf_dlT = lT(2) - lT(1)
                isrf_lX0 = lX(1)
                isrf_lX1 = lX(nX)
                isrf_dlX = lX(2) - lX(1)
                isrf_nqload = merge(ISRF_NQ, ISRF_NQ_CHARGE, dust_ion_recombination .and. trim(charging_model) == 'WDB06isrf')
                if (associated(isrf_q) .and. .not. node_tables()) deallocate(isrf_q)
                call node_alloc_r8_4(isrf_q, isrf_nqload, nT, nX, ndust)
            else if (nT /= isrf_nT .or. nX /= isrf_nX .or. lT(1) /= isrf_lT0 .or. lX(1) /= isrf_lX0 &
                     .or. lT(nT) /= isrf_lT1 .or. lX(nX) /= isrf_lX1) then
                if (myid == 1) write(*,*) 'ERROR: ', trim(fname), ' is not on the grid of DustBin_01'
                call clean_stop
            end if
            if (node_reader()) then
            do k = 1, isrf_nqload
                do i = 1, nT
                    read(u, *) isrf_q(k, i, :, ii)
                end do
            end do
            close(u)
            end if
            deallocate(lT, lX)
        end do
        call node_publish()   ! the node's shared table is filled
        if (myid == 1) write(*,'(A,I4,A,I4,A)') ' CALIMA: uniform-ISRF charging tables read (', isrf_nT, ' x ', &
            isrf_nX, ' nodes per bin)'
    end subroutine init_dust_charging_isrf

    logical function isrf_have()
        ! CH1: the uniform-ISRF tables are loaded
        isrf_have = associated(isrf_q)
    end function isrf_have

    subroutine isrf_lookup(ii, G0, T, ne, Zmean, Zsigma, Gamma, Lambda, D, alpha)
        ! <Z>, sigma_Z, PE heating Gamma and net recombination cooling Lambda [erg/s per grain],
        ! the Coulomb focusing factors D(ISRF_DCHARGE) over the exact P(Z) and, if asked (the planes
        ! are read for dust_ion_recombination with WDB06isrf), the grain-assisted recombination
        ! coefficients alpha of the RI_ATOMIC ions [cm^3/s per grain], of dust bin ii in a uniform
        ! ISRF of G0 Habing at T [K] and n_e [cm^-3]: bilinear in (log10 T, log10 n_e/G0), clamped.
        ! Every rate is linear in G0 or n_e, so the tables at G0 = 1 give any G0 (pyCALIMA
        ! charging_isrf_tables.isrf_lookup)
        implicit none
        integer, intent(in) :: ii
        real(dp), intent(in) :: G0, T, ne
        real(dp), intent(out) :: Zmean, Zsigma, Gamma, Lambda
        real(dp), dimension(ISRF_ND), intent(out) :: D
        real(dp), dimension(ISRF_NA), intent(out), optional :: alpha
        real(dp) :: fi, fj, u, v
        real(dp), dimension(ISRF_NQ) :: c
        integer :: i, j, n

        fi = (min(max(log10(T), isrf_lT0), isrf_lT1) - isrf_lT0) / isrf_dlT
        fj = (min(max(log10(max(ne, 1d-300) / max(G0, 1d-300)), isrf_lX0), isrf_lX1) - isrf_lX0) / isrf_dlX
        i = min(int(fi), isrf_nT - 2)
        j = min(int(fj), isrf_nX - 2)
        u = fi - dble(i)
        v = fj - dble(j)
        i = i + 1
        j = j + 1
        n = ISRF_NQ_CHARGE
        if (present(alpha)) n = isrf_nqload
        c(1:n) = bilinear(isrf_q(1:n, i, j, ii), isrf_q(1:n, i + 1, j, ii), isrf_q(1:n, i, j + 1, ii), &
                          isrf_q(1:n, i + 1, j + 1, ii), u, v)
        Zmean = c(1)
        Zsigma = c(2)
        Gamma = G0 * exp(c(3))
        Lambda = ne * sqrt(T) * c(4)
        D = exp(c(5:4 + ISRF_ND))
        if (present(alpha)) then
            alpha = 0d0
            if (n == ISRF_NQ) alpha = exp(c(ISRF_NQ_CHARGE + 1:ISRF_NQ))
        end if
    end subroutine isrf_lookup

    subroutine compute_Coulomb_focusing_ions(i_dust,Tgas,Zmean,Zsigma,jmax,D_coulomb)
        ! Coulomb focusing factors (Weingartner & Draine 1999, eqs. 6-7) of bin i_dust for the
        ! impactor charges -1..jmax, over a Gaussian charge distribution of mean Zmean and width
        ! Zsigma on the integer charges. For Zsigma < COUL_SIG_HI, the sum over every charge
        ! within COUL_KWIN max(Zsigma, 1/2) of the mean, the last unit of that width tapered to
        ! zero weight; for Zsigma > COUL_SIG_LO, the integral over the continuous Gaussian (the
        ! neutral charge: the bin [-1/2, 1/2]; the repulsive exponential at bin centres); blended
        ! in between. Continuous in Zmean, Zsigma and Tgas. Floored at COUL_FLOOR; once the
        ! repulsive part has fallen so far that every higher charge is at the floor, the rest are
        ! set to it.
        use constants, only: pi,e2instatC,kB
        implicit none
        integer, intent(in) :: i_dust, jmax
        real(dp), intent(in) :: Tgas,Zmean,Zsigma
        real(dp), dimension(-1:jmax), intent(inout) :: D_coulomb

        real(dp), parameter :: COUL_SIG_LO = 3.5d0, COUL_SIG_HI = 4.5d0, COUL_KWIN = 6d0, COUL_FLOOR = 1d-10
        real(dp), parameter :: SQRT2 = 1.4142135623730951d0, SQRT2PI = 2.5066282746310002d0
        real(dp), parameter :: PI_D = 3.141592653589793d0
        integer, parameter :: NW = 2*ceiling(COUL_KWIN*COUL_SIG_HI) + 3
        real(dp), dimension(1:NW) :: p
        real(dp) :: sig, sw, C1, w, x, s, q, q1, qj, c, B0, b1, att, neu, rep, bound, m, r, rho, arg
        real(dp) :: A0n, A1n, A0p, A1p, p0
        real(dp), dimension(2) :: tA, tR, PA, M1A, PN        ! 1: positive impactors, 2: negative (mirror)
        integer :: zlo, n, k, k0, j, kn, kp, z, im

        sig = max(Zsigma, 1d-3)
        C1 = e2instatC / (kB * Tgas * dustbins_props(i_dust)%asize_cm)
        x = min(max((sig - COUL_SIG_LO) / (COUL_SIG_HI - COUL_SIG_LO), 0d0), 1d0)
        w = x * x * (3d0 - 2d0 * x)

        ! 1. The discrete Gaussian and its sums over the negative, neutral and positive charges
        A0n = 0d0; A1n = 0d0; A0p = 0d0; A1p = 0d0; p0 = 0d0
        kn = 0
        kp = 1
        n = 0
        zlo = 0
        if (w < 1d0) then
            sw = max(sig, 0.5d0)
            zlo = floor(Zmean - COUL_KWIN * sw)
            n = ceiling(Zmean + COUL_KWIN * sw) - zlo + 1
            ! from the charge nearest the mean (weight 1) outward, p(Z+1) = p(Z) r with r(Z+1) =
            ! r(Z) exp(-1/sig^2): three exponentials instead of one per charge
            k0 = nint(Zmean) - zlo + 1
            rho = exp(-1d0 / (sig * sig))
            p(k0) = 1d0
            r = exp(-(2d0 * (dble(zlo + k0 - 1) - Zmean) + 1d0) / (2d0 * sig * sig))
            do k = k0 + 1, n
                p(k) = p(k-1) * r
                r = r * rho
            end do
            r = exp((2d0 * (dble(zlo + k0 - 1) - Zmean) - 1d0) / (2d0 * sig * sig))
            do k = k0 - 1, 1, -1
                p(k) = p(k+1) * r
                r = r * rho
            end do
            ! the taper and the zeros: only the ends of the window, where x = |Z - <Z>|/sw > KWIN - 1 (a prefix
            ! and a suffix: x falls to <= 1 at the charge nearest <Z>, then rises)
            do k = 1, n
                x = abs(dble(zlo + k - 1) - Zmean) / sw
                if (x <= COUL_KWIN - 1d0) exit
                if (x >= COUL_KWIN) then
                    p(k) = 0d0
                else
                    p(k) = p(k) * cos(0.5d0 * PI_D * (x - COUL_KWIN + 1d0))**2
                end if
            end do
            do k = n, 1, -1
                x = abs(dble(zlo + k - 1) - Zmean) / sw
                if (x <= COUL_KWIN - 1d0) exit
                if (x >= COUL_KWIN) then
                    p(k) = 0d0
                else
                    p(k) = p(k) * cos(0.5d0 * PI_D * (x - COUL_KWIN + 1d0))**2
                end if
            end do
            p(1:n) = p(1:n) / sum(p(1:n))
            kp = n + 1
            do k = 1, n
                z = zlo + k - 1
                if (z < 0) then
                    A0n = A0n + p(k)
                    A1n = A1n + dble(z) * p(k)
                    kn = k
                else if (z == 0) then
                    p0 = p(k)
                else
                    A0p = A0p + p(k)
                    A1p = A1p + dble(z) * p(k)
                    kp = min(kp, k)
                end if
            end do
        end if

        ! 2. The continuous Gaussian: its mass and first moment below -1/2, and the neutral bin
        if (w > 0d0) then
            do im = 1, 2
                m = Zmean
                if (im == 2) m = -Zmean
                tA(im) = (-0.5d0 - m) / sig
                tR(im) = (0.5d0 - m) / sig
                ! beyond 8.5 sigma the normal integrals are 0 or 1 to double precision
                if (tA(im) < -8.5d0) then
                    PA(im) = 0d0
                    M1A(im) = 0d0
                else if (tA(im) > 8.5d0) then
                    PA(im) = 1d0
                    M1A(im) = m
                else
                    PA(im) = 0.5d0 * erfc(-tA(im) / SQRT2)
                    M1A(im) = m * PA(im) - sig * exp(-0.5d0 * tA(im)**2) / SQRT2PI
                end if
                if (tR(im) < -8.5d0) then
                    PN(im) = -PA(im)
                else if (tR(im) > 8.5d0) then
                    PN(im) = 1d0 - PA(im)
                else
                    PN(im) = 0.5d0 * erfc(-tR(im) / SQRT2) - PA(im)
                end if
                PN(im) = max(PN(im), 0d0)
            end do
        end if

        ! 3. Each impactor charge. The attractive and neutral parts grow with the charge: their value
        ! at jmax bounds them all, for the early exit
        b1 = sqrt(pi * C1 / 2d0)              ! B0 = 1 + |j| b1, the neutral grain
        q1 = exp(-C1)                         ! exp(-c) = q1**|j|
        c = dble(jmax) * C1
        B0 = 1d0 + dble(jmax) * b1
        bound = 0d0
        if (w < 1d0) bound = (1d0 - w) * (A0n - c * A1n + p0 * B0)
        if (w > 0d0) bound = bound + w * (PA(1) - c * M1A(1) + PN(1) * B0)
        D_coulomb(0) = 1d0
        qj = 1d0
        do j = -1, jmax
            if (j == 0) cycle
            im = 1
            if (j < 0) im = 2
            c = dble(abs(j)) * C1
            B0 = 1d0 + dble(abs(j)) * b1
            if (abs(j) == 1) then
                qj = q1
            else
                qj = qj * q1
            end if
            D_coulomb(j) = 0d0
            rep = 0d0
            if (w < 1d0) then
                q = qj
                s = 0d0
                if (j > 0) then
                    att = A0n - c * A1n
                    if (kp <= n .and. A0p >= 1d-17 * (att + p0 * B0)) then
                        do k = n, kp, -1
                            s = s * q + p(k)
                        end do
                        s = exp(max(-c * dble(zlo + kp - 1), -745d0)) * s
                    end if
                else
                    att = A0p + c * A1p
                    if (kn >= 1 .and. A0n >= 1d-17 * (att + p0 * B0)) then
                        do k = 1, kn
                            s = s * q + p(k)
                        end do
                        s = exp(max(c * dble(zlo + kn - 1), -745d0)) * s
                    end if
                end if
                D_coulomb(j) = (1d0 - w) * (att + p0 * B0 + s)
                rep = (1d0 - w) * s
            end if
            if (w > 0d0) then
                m = Zmean
                if (im == 2) m = -Zmean
                att = PA(im) - c * M1A(im)
                neu = PN(im) * B0
                x = tR(im) + c * sig
                if (x > 0d0) then
                    arg = -0.5d0 * c - 0.5d0 * tR(im)**2
                else
                    arg = -c * m + 0.5d0 * (c * sig)**2
                end if
                s = 0d0
                q = 1d0
                ! the repulsive part is at most exp(arg): left out below 1e-17 of the rest
                if (arg > -708d0 .and. .not. (att + neu >= 1d-3 .and. arg < -46d0)) then
                    if (x > 0d0) then
                        s = 0.5d0 * exp(arg) * erfc_scaled(x / SQRT2)
                    else if (x > -8.5d0) then
                        s = exp(arg) * 0.5d0 * erfc(x / SQRT2)
                    else
                        s = exp(arg)                        ! erfc = 2 to double precision
                    end if
                    ! (c/2)/sinh(c/2) = c exp(-c/2)/(1 - exp(-c))
                    if (c < 1d-3) then
                        q = 1d0 - c * c / 24d0
                    else
                        q = c * sqrt(qj) / (1d0 - qj)
                    end if
                end if
                D_coulomb(j) = D_coulomb(j) + w * (att + neu + q * s)
                rep = rep + w * q * s
            end if
            D_coulomb(j) = max(D_coulomb(j), COUL_FLOOR)
            if (j > 0 .and. bound + rep <= COUL_FLOOR) then
                D_coulomb(j:jmax) = COUL_FLOOR
                exit
            end if
        end do
    end subroutine compute_Coulomb_focusing_ions

    ! ======================================================== charging_model = 'WDB06rt'

    ! ------------------------------------------------------------------ init
    subroutine init_dust_charging_rtgroups(groupL0, groupL1, nGroups)
        ! Read the tables of every dust bin and check them against the run's
        ! photon groups and grain sizes. Called from rt_init once groups exist.
        use amr_commons, only: myid
        use node_shared, only: node_reader, node_bcast_i, node_bcast_r8, node_alloc_r8_2, node_alloc_r8_3, node_publish
        implicit none
        type(CellState) :: cell
        integer, intent(in) :: nGroups
        real(dp), intent(in) :: groupL0(nGroups), groupL1(nGroups)
        integer :: ii, g, it, istat, ver, iu, k, nzmax
        integer :: ibuf(6)
        real(dp) :: rbuf(4)
        character(len=40) :: dustlabel
        character(len=256) :: fname
        character(len=512) :: line
        type(RTGroupTable) :: t

        if (allocated(rtg)) deallocate(rtg)
        allocate(rtg(1:ndust))
        nzmax = 0
        do ii = 1, ndust
            write(dustlabel, '(A,I2.2)') 'DustBin_', ii
            if (len_trim(charging_table_label(ii)) > 0) dustlabel = charging_table_label(ii)
            fname = trim(dust_tables_dir)//'dust_charging_rtgroups_'//trim(dustlabel)//'.dat'
            iu = 27
            ! With shared_tables, node rank 0 reads the file: the node shares K, H and the hot-electron
            ! tables; the axes and the small arrays are broadcast
            if (node_reader()) then
            open(iu, file=trim(fname), status='old', action='read', iostat=istat)
            if (istat /= 0) then
                if (myid == 1) write(*,*) 'WDB06rt: cannot open ', trim(fname), &
                    ' (pyCALIMA export_dust_charging_rtgroups)'
                call clean_stop
            end if
            do
                read(iu, '(A)') line
                if (line(1:1) /= '#') exit
            end do
            read(line, *) ver, t%material, t%a, t%W, t%Zmin, t%Zmax
            read(iu, *) t%nG, t%nU, t%nTs, t%nTh
            end if
            ibuf = (/ver, t%material, t%nG, t%nU, t%nTs, t%nTh/)
            rbuf = (/t%a, t%W, t%Zmin, t%Zmax/)
            call node_bcast_i(ibuf, 6)
            call node_bcast_r8(rbuf, 4)
            ver = ibuf(1) ; t%material = ibuf(2) ; t%nG = ibuf(3) ; t%nU = ibuf(4) ; t%nTs = ibuf(5) ; t%nTh = ibuf(6)
            t%a = rbuf(1) ; t%W = rbuf(2) ; t%Zmin = rbuf(3) ; t%Zmax = rbuf(4)
            if (t%nG /= nGroups) then
                if (myid == 1) write(*,*) 'WDB06rt: ', trim(fname), ' has ', t%nG, &
                    ' groups, the run has ', nGroups
                call clean_stop
            end if
            allocate(t%L0(t%nG), t%L1(t%nG), t%U(t%nU), t%lTs(t%nTs), t%egy(t%nTs,t%nG))
            call node_alloc_r8_3(t%K, t%nU, t%nTs, t%nG)
            call node_alloc_r8_3(t%H, t%nU, t%nTs, t%nG)
            allocate(t%lTh(t%nTh))
            call node_alloc_r8_2(t%delta, t%nU, t%nTh)
            call node_alloc_r8_2(t%Ptr, t%nU, t%nTh)
            call node_alloc_r8_2(t%fcool, t%nU, t%nTh)
            call node_alloc_r8_2(t%Ebar, t%nU, t%nTh)
            allocate(t%KgT(t%nG,t%nU), t%HgT(t%nG,t%nU), t%mKT(t%nG,t%nU), t%mHT(t%nG,t%nU), t%egy_used(t%nG))
            allocate(t%Kbg(t%nU), t%Hbg(t%nU), t%mKb(t%nU), t%mHb(t%nU), t%edge0(t%nG), t%edge1(t%nG))
            if (node_reader()) then
            read(iu, *) t%L0
            read(iu, *) t%L1
            read(iu, *) t%U
            read(iu, *) t%lTs
            do g = 1, t%nG
                read(iu, *) t%egy(:,g)
            end do
            do g = 1, t%nG
                do it = 1, t%nTs
                    read(iu, *) t%K(:,it,g)
                end do
            end do
            do g = 1, t%nG
                do it = 1, t%nTs
                    read(iu, *) t%H(:,it,g)
                end do
            end do
            read(iu, *) t%lTh
            do it = 1, t%nTh
                read(iu, *) t%delta(:,it)
            end do
            do it = 1, t%nTh
                read(iu, *) t%Ptr(:,it)
            end do
            do it = 1, t%nTh
                read(iu, *) t%fcool(:,it)
            end do
            do it = 1, t%nTh
                read(iu, *) t%Ebar(:,it)
            end do
            if (ver >= 2) then
                read(iu, *) t%Kbg
                read(iu, *) t%Hbg
            else
                t%Kbg = 0d0
                t%Hbg = 0d0
                if (myid == 1) write(*,*) 'WDB06rt: ', trim(fname), ' predates the UV-background kernels'
            end if
            if (ver >= 3) read(iu, *) t%Zth
            close(iu)
            end if
            call node_bcast_r8(t%L0, t%nG)
            call node_bcast_r8(t%L1, t%nG)
            call node_bcast_r8(t%U, t%nU)
            call node_bcast_r8(t%lTs, t%nTs)
            call node_bcast_r8(t%egy, t%nTs*t%nG)
            call node_bcast_r8(t%lTh, t%nTh)
            call node_bcast_r8(t%Kbg, t%nU)
            call node_bcast_r8(t%Hbg, t%nU)
            call node_bcast_r8(t%Zth, RTG_NRI)

            ! consistency with the run
            do g = 1, nGroups
                if (abs(t%L0(g) - groupL0(g)) > 1d-6*max(1d0,groupL0(g)) .or. &
                    abs(t%L1(g) - groupL1(g)) > 1d-6*max(1d0,groupL1(g))) then
                    if (myid == 1) write(*,*) 'WDB06rt: group ', g, ' edges in ', trim(fname), &
                        ' (', t%L0(g), t%L1(g), ') differ from groupL0/L1 (', groupL0(g), groupL1(g), ')'
                    call clean_stop
                end if
            end do
            if (abs(t%a - dustbins_props(ii)%asize_cm) > 1d-6*t%a) then
                if (myid == 1) write(*,*) 'WDB06rt: ', trim(fname), ' is for a = ', t%a, &
                    ' cm, bin ', ii, ' has asize = ', dustbins_props(ii)%asize_cm, ' cm'
                call clean_stop
            end if
            t%x0 = asinh(t%U(1)/U_SCALE)
            t%dx = (asinh(t%U(t%nU)/U_SCALE) - t%x0) / dble(t%nU - 1)
            t%egy_used = -1d0
            t%stick_pos = 0.5d0*(1d0 - exp(-t%a/1d-7))
            t%stick_neg = t%stick_pos / (1d0 + exp(20d0 - 468d0*(t%a/1d-7)**3))
            call pchip_slopes(t%Kbg, t%mKb, t%nU)
            call pchip_slopes(t%Hbg, t%mHb, t%nU)
            t%nZ = nint(t%Zmax - t%Zmin) + 1
            nzmax = max(nzmax, t%nZ)
            rtg(ii) = t
            ! the tables behind the pointers now belong to rtg(ii)
            nullify(t%K, t%H, t%delta, t%Ptr, t%fcool, t%Ebar)
            deallocate(t%L0, t%L1, t%U, t%lTs, t%egy, t%lTh, &
                       t%KgT, t%HgT, t%mKT, t%mHT, t%egy_used, t%Kbg, t%Hbg, t%mKb, t%mHb, &
                       t%edge0, t%edge1)

            ! charges where IP(a, Z) crosses the group edges / Mathis breaks (kinks of g), the
            ! recombination thresholds (when the table predates them), and the U index of each
            ! integer charge
            cell%bin = ii
            do g = 1, rtg(ii)%nG
                rtg(ii)%edge0(g) = ip_edge(ii, rtg(ii)%L0(g))
                rtg(ii)%edge1(g) = ip_edge(ii, rtg(ii)%L1(g))
            end do
            do k = 1, 4
                rtg(ii)%edgebg(k) = ip_edge(ii, MATHIS_BREAKS(k))
            end do
            if (ver < 3) call recomb_thresholds(ii)
            allocate(rtg(ii)%iuz(rtg(ii)%nZ), rtg(ii)%wuz(rtg(ii)%nZ))
            rtg(ii)%jpos = rtg(ii)%nU + 1
            do k = rtg(ii)%nU, 1, -1
                if (rtg(ii)%U(k) > 0d0) rtg(ii)%jpos = k
            end do
            do k = 1, rtg(ii)%nZ
                call u_index(cell, (rtg(ii)%Zmin + dble(k - 1))*RTG_E2EVCM/rtg(ii)%a, rtg(ii)%iuz(k), rtg(ii)%wuz(k))
            end do
            if (myid == 1) write(*,'(A,A,A,ES12.5,A,F9.1,A,F9.1,A,I2)') ' WDB06rt: read ', trim(dustlabel), &
                ', a = ', rtg(ii)%a, ' cm, Zmin = ', rtg(ii)%Zmin, ', Zmax = ', rtg(ii)%Zmax, ', format ', ver
        end do
        ri_hlnm = 0.5d0*log(RI_MASS)
        allocate(f_Zn(nzmax + 2), f_lnP(nzmax + 2), f_lnA(nzmax + 2), f_v(nzmax + 2), f_ps(0:nzmax + 2))
        allocate(f_row(maxval(rtg(:)%nU)))
        call node_publish()   ! the node's shared tables are filled
    end subroutine init_dust_charging_rtgroups

    subroutine pchip_slopes(y, m, n)
        ! Fritsch-Carlson monotone slopes on a unit-spaced grid (pyCALIMA _pchip_slopes)
        implicit none
        integer, intent(in) :: n
        real(dp), intent(in) :: y(n)
        real(dp), intent(out) :: m(n)
        real(dp) :: d0, d1
        integer :: j
        m(1) = y(2) - y(1)
        m(n) = y(n) - y(n-1)
        do j = 2, n - 1
            d0 = y(j) - y(j-1)
            d1 = y(j+1) - y(j)
            if (d0*d1 > 0d0) then
                m(j) = 2d0*d0*d1/(d0 + d1)
            else
                m(j) = 0d0
            end if
        end do
    end subroutine pchip_slopes

    real(dp) function grain_ip(ii, Z)
        ! IP(a, Z) [eV]: valence IP for Z >= 0, electron affinity of charge Z + 1 below
        implicit none
        integer, intent(in) :: ii
        real(dp), intent(in) :: Z
        real(dp) :: a
        a = rtg(ii)%a
        if (Z >= 0d0) then
            grain_ip = rtg(ii)%W + RTG_ESTATC**2/a*((Z + 0.5d0) + (Z + 2d0)*(0.3d-8/a))/RTG_EV2ERG
        else if (rtg(ii)%material == 1) then
            grain_ip = GRAPHITE_WF + RTG_ESTATC**2/a*(((Z + 1d0) - 0.5d0) - (4d-8/(a + 7d-8)))/RTG_EV2ERG
        else
            grain_ip = SILICATE_WF - SILICATE_GAP + RTG_ESTATC**2/a*((Z + 1d0) - 0.5d0)/RTG_EV2ERG
        end if
    end function grain_ip

    real(dp) function electron_affinity(ii, Z)
        implicit none
        integer, intent(in) :: ii
        real(dp), intent(in) :: Z
        real(dp) :: a
        a = rtg(ii)%a
        if (rtg(ii)%material == 1) then
            electron_affinity = GRAPHITE_WF + RTG_ESTATC**2/a*((Z - 0.5d0) - (4d-8/(a + 7d-8)))/RTG_EV2ERG
        else
            electron_affinity = SILICATE_WF - SILICATE_GAP + RTG_ESTATC**2/a*(Z - 0.5d0)/RTG_EV2ERG
        end if
    end function electron_affinity

    real(dp) function ip_edge(ii, E)
        ! largest charge with IP(a, Z) <= E, if strictly inside (Zmin, Zmax); else NONE
        implicit none
        integer, intent(in) :: ii
        real(dp), intent(in) :: E
        integer :: k, kl
        kl = -1
        do k = 0, rtg(ii)%nZ - 1
            if (grain_ip(ii, rtg(ii)%Zmin + dble(k)) <= E) kl = k
        end do
        ip_edge = NONE
        if (kl > 0 .and. kl < rtg(ii)%nZ - 1) ip_edge = rtg(ii)%Zmin + dble(kl)
    end function ip_edge

    subroutine recomb_thresholds(ii)
        ! largest Z with IP(a, Z) <= IP(X) (case A), Zmin - 1 where none (pyCALIMA recombination_thresholds)
        implicit none
        integer, intent(in) :: ii
        integer :: k, j
        do j = 1, RTG_NRI
            rtg(ii)%Zth(j) = rtg(ii)%Zmin - 1d0
            do k = 0, rtg(ii)%nZ - 1
                if (grain_ip(ii, rtg(ii)%Zmin + dble(k)) <= RI_IP(j)) rtg(ii)%Zth(j) = rtg(ii)%Zmin + dble(k)
            end do
        end do
    end subroutine recomb_thresholds

    subroutine rtgroups_set_group_energies(ii, egy)
        ! Per-group K_g(U), H_g(U) at the run's mean group energies: linear in
        ! the table's group mean energy between the two bracketing shapes; and
        ! their PCHIP slopes in the U-node index.
        implicit none
        integer, intent(in) :: ii
        real(dp), intent(in) :: egy(:)
        integer :: g, k, j, n
        real(dp) :: eg, w
        real(dp), allocatable :: col(:), m(:)

        n = rtg(ii)%nTs
        allocate(col(rtg(ii)%nU), m(rtg(ii)%nU))
        do g = 1, rtg(ii)%nG
            eg = min(max(egy(g), rtg(ii)%egy(1,g)), rtg(ii)%egy(n,g))
            k = n + 1
            do j = 1, n
                if (rtg(ii)%egy(j,g) >= eg) then
                    k = j
                    exit
                end if
            end do
            j = max(1, min(n - 1, k - 1))
            if (rtg(ii)%egy(j+1,g) == rtg(ii)%egy(j,g)) then
                w = 0d0
            else
                w = (eg - rtg(ii)%egy(j,g)) / (rtg(ii)%egy(j+1,g) - rtg(ii)%egy(j,g))
            end if
            col = (1d0 - w)*rtg(ii)%K(:,j,g) + w*rtg(ii)%K(:,j+1,g)
            call pchip_slopes(col, m, rtg(ii)%nU)
            rtg(ii)%KgT(g,:) = col
            rtg(ii)%mKT(g,:) = m
            col = (1d0 - w)*rtg(ii)%H(:,j,g) + w*rtg(ii)%H(:,j+1,g)
            call pchip_slopes(col, m, rtg(ii)%nU)
            rtg(ii)%HgT(g,:) = col
            rtg(ii)%mHT(g,:) = m
        end do
        rtg(ii)%egy_used = egy(1:rtg(ii)%nG)
        deallocate(col, m)
        call integer_kernels(ii)
    end subroutine rtgroups_set_group_energies

    subroutine integer_kernels(ii)
        ! CH3: the PCHIP kernels of every group and the background at each integer charge of bin ii (their U index
        ! and weight iuz, wuz), the same expression as kernels; and DS87 theta(nu) at nu = n and n/2
        implicit none
        integer, intent(in) :: ii
        integer :: k, g, i
        real(dp) :: h(4), nup
        if (.not. allocated(rtg(ii)%iuz)) return
        rtg(ii)%iZmin = nint(rtg(ii)%Zmin)
        if (.not. allocated(rtg(ii)%KZ)) allocate(rtg(ii)%KZ(rtg(ii)%nG, rtg(ii)%nZ), rtg(ii)%HZ(rtg(ii)%nG, rtg(ii)%nZ), &
                                                  rtg(ii)%KbZ(rtg(ii)%nZ), rtg(ii)%HbZ(rtg(ii)%nZ), &
                                                  rtg(ii)%thZ(0:rtg(ii)%nZ), rtg(ii)%thZ2(0:rtg(ii)%nZ))
        do k = 1, rtg(ii)%nZ
            i = rtg(ii)%iuz(k)
            call hermite4(rtg(ii)%wuz(k), h)
            do g = 1, rtg(ii)%nG
                rtg(ii)%KZ(g, k) = pchip(h, rtg(ii)%KgT(g,i), rtg(ii)%mKT(g,i), rtg(ii)%KgT(g,i+1), rtg(ii)%mKT(g,i+1))
                rtg(ii)%HZ(g, k) = pchip(h, rtg(ii)%HgT(g,i), rtg(ii)%mHT(g,i), rtg(ii)%HgT(g,i+1), rtg(ii)%mHT(g,i+1))
            end do
            rtg(ii)%KbZ(k) = pchip(h, rtg(ii)%Kbg(i), rtg(ii)%mKb(i), rtg(ii)%Kbg(i+1), rtg(ii)%mKb(i+1))
            rtg(ii)%HbZ(k) = pchip(h, rtg(ii)%Hbg(i), rtg(ii)%mHb(i), rtg(ii)%Hbg(i+1), rtg(ii)%mHb(i+1))
        end do
        do k = 0, rtg(ii)%nZ
            nup = max(dble(k), RTG_TINY)
            rtg(ii)%thZ(k) = nup / (1d0 + 1d0/sqrt(nup))
            nup = max(dble(k) / 2d0, RTG_TINY)
            rtg(ii)%thZ2(k) = nup / (1d0 + 1d0/sqrt(nup))
        end do
    end subroutine integer_kernels

    ! ------------------------------------------------------------ interpolation
    subroutine u_index(cell, U, i, w)
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(in) :: U
        integer, intent(out) :: i
        real(dp), intent(out) :: w
        real(dp) :: f
        f = (asinh(U/U_SCALE) - rtg(cell%bin)%x0) / rtg(cell%bin)%dx
        f = min(max(f, 0d0), dble(rtg(cell%bin)%nU - 1))
        i = min(int(f), rtg(cell%bin)%nU - 2)
        w = f - dble(i)
        i = i + 1        ! 1-based
    end subroutine u_index

    subroutine anchor_kernels(cell, Z, st)
        ! the per-group photoemission kernels at charge Z (and the background's), unweighted: the
        ! photoemission rate at the anchor's Z* for any photon densities (rtgroups_predict)
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(in) :: Z
        type(RTGState), intent(inout) :: st
        real(dp) :: w, h(4)
        integer :: i, g
        call u_of(cell, Z, i, w)
        call hermite4(w, h)
        st%akstar = 0d0
        do g = 1, rtg(cell%bin)%nG
            st%akstar(g) = pchip(h, rtg(cell%bin)%KgT(g,i), rtg(cell%bin)%mKT(g,i), rtg(cell%bin)%KgT(g,i+1), rtg(cell%bin)%mKT(g,i+1))
        end do
        st%akbg = pchip(h, rtg(cell%bin)%Kbg(i), rtg(cell%bin)%mKb(i), rtg(cell%bin)%Kbg(i+1), rtg(cell%bin)%mKb(i+1))
    end subroutine anchor_kernels

    subroutine rtgroups_predict(ii, st, Np, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg, tol, tol_shape, r, ok)
        ! First-order prediction of bin ii in this cell from its anchor st (the last
        ! rtgroups_solve_bin with sens), or ok = .false. where it must be solved again
        ! (pyCALIMA rt_group_charging.predict). Changes since the anchor: d ln S of the
        ! photoemission rate at the anchor's Z* (all groups and the background, with its kernels),
        ! d ln N of n_e, d ln T; refused beyond tol (also for the change of an ion density beyond
        ! d ln N), if a group's photon density changed by more than tol_shape beyond d ln S, if
        ! sigma is on the other side of SIGMA_DISCRETE than the anchor's, or, for a wide P(Z), if
        ! Z* + 1/2 (of the anchor or of the prediction) is within PREDICT_WIDE_ZERO + 1/2 of zero
        ! charge or on either side of it, or moves by more than max(1, PREDICT_WIDE_DZ sigma).
        ! A discrete P(Z) is the linearisation, alpha too (in ln); so is a wide one for a small
        ! change, else it is corrected at the new inputs (a Newton step of g, Gamma and Lambda at
        ! Z* + 1/2, plus the anchor's shift <Z> - Z* - 1/2 of wide_moments); its alpha is scaled by
        ! the change of its Gaussian estimate. An alpha from the tail of P(Z) (tail_sums) is not
        ! predicted. r: Lambda includes the autoionisation; d/d ln T is the anchor's.
        implicit none
        type(CellState) :: cell
        integer, intent(in) :: ii
        type(RTGState), intent(in) :: st
        real(dp), intent(in) :: Np(:), c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg, tol, tol_shape
        type(RTGResult), intent(out) :: r
        logical, intent(out) :: ok
        real(dp) :: P0, P1, rS, rN, rT, dS, dN, dT, nion(3), m, z0, z1, y, zs, lg(RTG_NRI)
        logical :: linear
        real(dp), save :: tol_c = -1d0, tsh_c = -1d0, et = 1d0, es = 1d0     ! exp(tol), exp(tol_shape)
        integer :: g, j, nG
        ! the tests |ln(x/y) - d| <= tol as bounds on ratios: no logarithm per group or ion
        ok = .false.
        if (.not. st%anchored .or. ne <= 0d0) return
        nG = rtg(ii)%nG
        if (tol /= tol_c .or. tol_shape /= tsh_c) then
            tol_c = tol
            tsh_c = tol_shape
            et = exp(tol)
            es = exp(tol_shape)
        end if
        P0 = st%acred*sum(st%aNp(1:nG)*st%akstar(1:nG)) + st%aG0*st%akbg
        P1 = c_red*sum(Np(1:nG)*st%akstar(1:nG)) + G0_bg*st%akbg
        if (P0 > 0d0 .and. P1 > 0d0) then
            rS = P1/P0
        else if (P0 <= 0d0 .and. P1 <= 0d0) then
            rS = 1d0
        else
            return
        end if
        rN = ne/st%ane
        rT = T/st%aT
        if (rS > et .or. rS*et < 1d0 .or. rN > et .or. rN*et < 1d0 .or. rT > et .or. rT*et < 1d0) return
        nion = (/n_Hp, n_Hep, n_Hepp/)
        do j = 1, 3
            if (max(nion(j), st%anion(j)) > 1d-6*ne) then
                if (nion(j) <= 0d0 .or. st%anion(j) <= 0d0) return
                y = st%anion(j)*rN
                if (nion(j) > y*et .or. nion(j)*et < y) return
            end if
        end do
        m = 0d0
        do g = 1, nG
            m = max(m, Np(g), st%aNp(g))
        end do
        m = 1d-30*max(m, 1d-300)
        do g = 1, nG
            if (max(Np(g), st%aNp(g)) > m) then
                if (Np(g) <= 0d0 .or. st%aNp(g) <= 0d0) return
                y = st%aNp(g)*rS
                if (Np(g) > y*es .or. Np(g)*es < y) return
            end if
        end do
        dS = log(rS)
        dN = log(rN)
        dT = log(rT)
        associate (a => st%ar)
            r%Zmean = a%Zmean + a%dZmean_S*dS + a%dZmean_N*dN + a%dZmean*dT
            r%Zsigma = a%Zsigma + a%dZsigma_S*dS + a%dZsigma_N*dN + a%dZsigma*dT
            r%Gamma = a%Gamma + a%dGamma_S*dS + a%dGamma_N*dN + a%dGamma*dT
            r%Lambda = (a%Lambda + a%Lambda_auto) + a%dLambda_S*dS + a%dLambda_N*dN + a%dLambda*dT
            r%Lambda_auto = 0d0
            r%Zstar = a%Zstar + (r%Zmean - a%Zmean)
            r%discrete = a%discrete
            r%dZmean = a%dZmean
            r%dZsigma = a%dZsigma
            r%dGamma = a%dGamma
            r%dLambda = a%dLambda
            r%alpha = a%alpha
            r%predicted = .true.
            ! alpha from the tail (tail_sums): solved again, narrow or wide (its sensitivities are not those of the
            ! closure's P(Z))
            if (st%atail .and. any(a%alpha > 0d0)) return
            if ((r%Zsigma < SIGMA_DISCRETE) .neqv. a%discrete) return
            if (.not. a%discrete) then
                z0 = a%Zstar + 0.5d0
                z1 = r%Zstar + 0.5d0
                linear = max(abs(dS), abs(dN), abs(dT)) <= PREDICT_LIN_TOL .and. z0*z1 > 0d0 .and. &
                         min(abs(z0), abs(z1)) >= PREDICT_LIN_ZERO + 0.5d0 .and. &
                         abs(z1 - z0) <= max(1d0, PREDICT_LIN_DZ*a%Zsigma)
                if (.not. linear .or. any(a%alpha > 0d0)) call set_cell(cell, ii, Np, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg)
                if (.not. linear) then
                    ! corrected at the new inputs: a Newton step of g from the linear Z* (g' = -1/sigma^2,
                    ! sigma linear), then Gamma and Lambda at Z* + 1/2 (the wide closure of the solve)
                    zs = min(max(r%Zstar + r%Zsigma*r%Zsigma*gfun(cell, r%Zstar), rtg(ii)%Zmin), rtg(ii)%Zmax - 1d0)
                    z1 = zs + 0.5d0
                    if (z0*z1 <= 0d0 .or. min(abs(z0), abs(z1)) < PREDICT_WIDE_ZERO + 0.5d0) return
                    if (abs(z1 - z0) > max(1d0, PREDICT_WIDE_DZ*a%Zsigma)) return
                    if (rtg_wide_moments) z1 = z1 + (a%Zmean - a%Zstar - 0.5d0)   ! the anchor's shift of <Z> (wide_moments)
                    call heating_cooling(cell, z1, r%Gamma, r%Lambda)
                    r%Zstar = zs
                    r%Zmean = z1
                end if
                ! alpha (fitted or not) times the change of its Gaussian estimate
                if (any(a%alpha > 0d0)) then
                    call recomb_gauss(cell, r%Zstar, r%Zsigma, lg)
                    do j = 1, RTG_NRI
                        if (a%alpha(j) > 0d0) r%alpha(j) = a%alpha(j)*exp(lg(j) - st%alg(j))
                    end do
                end if
            else
                do j = 1, RTG_NRI
                    if (a%alpha(j) > 0d0) r%alpha(j) = a%alpha(j)*exp(st%adla(j, 1)*dS + st%adla(j, 2)*dN &
                                                                      + st%adla(j, 3)*dT)
                end do
            end if
        end associate
        ok = .true.
    end subroutine rtgroups_predict

    subroutine u_of(cell, Z, i, w)
        ! U index of charge Z: cached for the integers
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(in) :: Z
        integer, intent(out) :: i
        real(dp), intent(out) :: w
        integer :: k
        if (Z == aint(Z) .and. Z >= rtg(cell%bin)%Zmin .and. Z <= rtg(cell%bin)%Zmax) then
            k = nint(Z - rtg(cell%bin)%Zmin) + 1
            i = rtg(cell%bin)%iuz(k)
            w = rtg(cell%bin)%wuz(k)
        else
            call u_index(cell, Z*RTG_E2EVCM/rtg(cell%bin)%a, i, w)
        end if
    end subroutine u_of

    subroutine hot_index(cell, T)
        ! log T index and weight of the hot-gas tables, and d/d ln T factor, once per cell
        implicit none
        type(CellState), intent(inout) :: cell
        real(dp), intent(in) :: T
        real(dp) :: y, dl, fT, lT
        integer :: n
        n = rtg(cell%bin)%nTh
        lT = log10(T)
        y = min(max(lT, rtg(cell%bin)%lTh(1)), rtg(cell%bin)%lTh(n))
        dl = (rtg(cell%bin)%lTh(n) - rtg(cell%bin)%lTh(1)) / dble(n - 1)
        fT = (y - rtg(cell%bin)%lTh(1)) / dl
        cell%kh = min(int(fT), n - 2)
        cell%vh = fT - dble(cell%kh)
        cell%kh = cell%kh + 1
        cell%dhot = 0d0
        if (rtg(cell%bin)%lTh(1) < lT .and. lT < rtg(cell%bin)%lTh(n)) cell%dhot = dl
    end subroutine hot_index

    real(dp) function hot(cell, tab, i, w, dv)
        ! a hot-gas table (U, log T) at U index i, weight w and the cell's log T; dv: its d/d ln T (the
        ! slope in log10 T, zero where log T is clamped), from the same pair of U interpolations
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(in) :: tab(:,:)
        integer, intent(in) :: i
        real(dp), intent(in) :: w
        real(dp), intent(out), optional :: dv
        real(dp) :: a0, a1
        a0 = (1d0 - w)*tab(i,cell%kh) + w*tab(i+1,cell%kh)
        a1 = (1d0 - w)*tab(i,cell%kh+1) + w*tab(i+1,cell%kh+1)
        hot = (1d0 - cell%vh)*a0 + cell%vh*a1
        if (present(dv)) then
            dv = 0d0
            if (cell%dhot > 0d0) dv = (a1 - a0) / cell%dhot / log(10d0)
        end if
    end function hot

    pure subroutine hermite4(w, h)
        ! the cubic Hermite basis h00, h10, h01, h11 at w in [0, 1] (PCHIP between two nodes)
        implicit none
        real(dp), intent(in) :: w
        real(dp), intent(out) :: h(4)
        real(dp) :: w2, w3
        w2 = w*w
        w3 = w*w*w
        h(1) = 2d0*w3 - 3d0*w2 + 1d0
        h(2) = w3 - 2d0*w2 + w
        h(3) = 3d0*w2 - 2d0*w3
        h(4) = w3 - w2
    end subroutine hermite4

    pure real(dp) function pchip(h, y0, m0, y1, m1)
        ! the PCHIP interpolant on the basis h of hermite4: values y0, y1 and slopes m0, m1 of the nodes
        implicit none
        real(dp), intent(in) :: h(4), y0, m0, y1, m1
        pchip = h(1)*y0 + h(2)*m0 + h(3)*y1 + h(4)*m1
    end function pchip

    pure elemental real(dp) function bilinear(q00, q10, q01, q11, u, v)
        ! bilinear interpolation between the corner values q_ij at the weights u (first index), v (second)
        implicit none
        real(dp), intent(in) :: q00, q10, q01, q11, u, v
        bilinear = (1d0 - u)*(1d0 - v)*q00 + u*(1d0 - v)*q10 + (1d0 - u)*v*q01 + u*v*q11
    end function bilinear

    subroutine kernels(cell, i, w, photo, heat, want_heat)
        ! PCHIP photoemission (and heating) kernels summed over the groups and the background
        implicit none
        type(CellState), intent(in) :: cell
        integer, intent(in) :: i
        real(dp), intent(in) :: w
        real(dp), intent(out) :: photo, heat
        logical, intent(in) :: want_heat
        real(dp) :: h(4), s
        integer :: g
        call hermite4(w, h)
        s = 0d0
        do g = 1, rtg(cell%bin)%nG
            s = s + cell%cN(g)*pchip(h, rtg(cell%bin)%KgT(g,i), rtg(cell%bin)%mKT(g,i), rtg(cell%bin)%KgT(g,i+1), rtg(cell%bin)%mKT(g,i+1))
        end do
        photo = max(s + cell%G0*pchip(h, rtg(cell%bin)%Kbg(i), rtg(cell%bin)%mKb(i), rtg(cell%bin)%Kbg(i+1), rtg(cell%bin)%mKb(i+1)), 0d0)
        heat = 0d0
        if (.not. want_heat) return
        s = 0d0
        do g = 1, rtg(cell%bin)%nG
            s = s + cell%cN(g)*pchip(h, rtg(cell%bin)%HgT(g,i), rtg(cell%bin)%mHT(g,i), rtg(cell%bin)%HgT(g,i+1), rtg(cell%bin)%mHT(g,i+1))
        end do
        heat = max(s + cell%G0*pchip(h, rtg(cell%bin)%Hbg(i), rtg(cell%bin)%mHb(i), rtg(cell%bin)%Hbg(i+1), rtg(cell%bin)%mHb(i+1)), 0d0)
    end subroutine kernels

    subroutine kernels_int(cell, kz, photo, heat, want_heat)
        ! CH3: kernels at the integer charge of index kz (Zmin + kz - 1) from the tables of integer_kernels: the
        ! same sums as kernels
        implicit none
        type(CellState), intent(in) :: cell
        integer, intent(in) :: kz
        real(dp), intent(out) :: photo, heat
        logical, intent(in) :: want_heat
        real(dp) :: s
        integer :: g
        s = 0d0
        do g = 1, rtg(cell%bin)%nG
            s = s + cell%cN(g)*rtg(cell%bin)%KZ(g, kz)
        end do
        photo = max(s + cell%G0*rtg(cell%bin)%KbZ(kz), 0d0)
        heat = 0d0
        if (.not. want_heat) return
        s = 0d0
        do g = 1, rtg(cell%bin)%nG
            s = s + cell%cN(g)*rtg(cell%bin)%HZ(g, kz)
        end do
        heat = max(s + cell%G0*rtg(cell%bin)%HbZ(kz), 0d0)
    end subroutine kernels_int

    real(dp) function ds87_J_int(cell, Z, n, q, tau, dlnJ)
        ! CH3: ds87_J at an integer charge Z (q = -1, 1, 2), theta from the bin's table: the same operations
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(in) :: Z, q, tau
        integer, intent(in) :: n                  ! CH4: |Z|
        real(dp), intent(out), optional :: dlnJ
        real(dp) :: nu, r, A, d, s, th, nup
        nu = Z / q
        if (nu == 0d0) then
            r = sqrt(RTG_PI/(2d0*tau))
            ds87_J_int = 1d0 + r
            if (present(dlnJ)) dlnJ = -0.5d0*r/(1d0 + r)
        else if (nu < 0d0) then
            A = 1d0 - nu/tau
            d = max(tau - 2d0*nu, RTG_TINY)
            s = sqrt(2d0/d)
            ds87_J_int = A*(1d0 + s)
            if (present(dlnJ)) dlnJ = (nu/tau)/A - 0.5d0*s*tau/d/(1d0 + s)
        else
            nup = max(nu, RTG_TINY)
            if (q == 2d0) then
                th = rtg(cell%bin)%thZ2(n)
            else
                th = rtg(cell%bin)%thZ(n)
            end if
            s = 1d0/sqrt(4d0*tau + 3d0*nup)
            ds87_J_int = (1d0 + s)**2 * exp(-th/tau)
            if (present(dlnJ)) dlnJ = -4d0*tau*s**3/(1d0 + s) + th/tau
        end if
    end function ds87_J_int

    subroutine ds87_JL_e_int(cell, Z, n, tau, je, lt, dje, dld)
        ! CH3: ds87_J(Z, -1, tau) and ds87_L(Z, tau) of the electrons at an integer charge Z, sharing theta (the
        ! bin's table) and exp(-theta/tau) on a negative grain: the same operations as the two functions
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(in) :: Z, tau
        integer, intent(in) :: n                  ! CH4: |Z|
        real(dp), intent(out) :: je, lt
        real(dp), intent(out), optional :: dje, dld
        real(dp) :: nu, r, A, d, s, th, nup, e
        nu = -Z
        if (nu == 0d0) then
            r = sqrt(RTG_PI/(2d0*tau))
            je = 1d0 + r
            if (present(dje)) dje = -0.5d0*r/(1d0 + r)
            lt = 2d0 + 1.5d0*r
            if (present(dld)) dld = -0.75d0*r/lt
        else if (nu < 0d0) then
            A = 1d0 - nu/tau
            d = max(tau - 2d0*nu, RTG_TINY)
            s = sqrt(2d0/d)
            je = A*(1d0 + s)
            if (present(dje)) dje = (nu/tau)/A - 0.5d0*s*tau/d/(1d0 + s)
            A = 2d0 - nu/tau
            s = 1d0/sqrt(max(tau - nu, RTG_TINY))
            lt = A*(1d0 + s)
            if (present(dld)) dld = (nu/tau)/A - 0.5d0*tau*s**3/(1d0 + s)
        else
            nup = max(nu, RTG_TINY)
            th = rtg(cell%bin)%thZ(n)
            e = exp(-th/tau)
            s = 1d0/sqrt(4d0*tau + 3d0*nup)
            je = (1d0 + s)**2 * e
            if (present(dje)) dje = -4d0*tau*s**3/(1d0 + s) + th/tau
            A = 2d0 + nup/tau
            s = 1d0/sqrt(1.5d0/tau + 3d0*nup)
            lt = A*(1d0 + s)*e
            if (present(dld)) dld = (-nup/tau)/A + 0.75d0*s**3/tau/(1d0 + s) + th/tau
        end if
    end subroutine ds87_JL_e_int

    ! -------------------------------------------------------------- physics
    real(dp) function ds87_tau(cell, q)
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(in) :: q
        ds87_tau = max(rtg(cell%bin)%a*RTG_KB*cell%T / max(q*q*RTG_ESTATC*RTG_ESTATC, RTG_TINY), RTG_TINY)
    end function ds87_tau

    real(dp) function ds87_J(Z, q, tau, dlnJ)
        ! Draine & Sutin (1987) J-tilde of grain charge Z for an impactor of charge q, theta_nu =
        ! nu/(1+nu^-1/2) (their eq. 3.6); tau = ds87_tau(q) of the cell; dlnJ: d ln J / d ln tau
        ! (pyCALIMA _ds87_J_dlnT)
        implicit none
        real(dp), intent(in) :: Z, q, tau
        real(dp), intent(out), optional :: dlnJ
        real(dp) :: nu, r, A, d, s, th, nup
        nu = Z / q
        if (nu == 0d0) then
            r = sqrt(RTG_PI/(2d0*tau))
            ds87_J = 1d0 + r
            if (present(dlnJ)) dlnJ = -0.5d0*r/(1d0 + r)
        else if (nu < 0d0) then
            A = 1d0 - nu/tau
            d = max(tau - 2d0*nu, RTG_TINY)
            s = sqrt(2d0/d)
            ds87_J = A*(1d0 + s)
            if (present(dlnJ)) dlnJ = (nu/tau)/A - 0.5d0*s*tau/d/(1d0 + s)
        else
            nup = max(nu, RTG_TINY)
            th = nup / (1d0 + 1d0/sqrt(nup))
            s = 1d0/sqrt(4d0*tau + 3d0*nup)
            ds87_J = (1d0 + s)**2 * exp(-th/tau)
            if (present(dlnJ)) dlnJ = -4d0*tau*s**3/(1d0 + s) + th/tau
        end if
    end function ds87_J

    real(dp) function ds87_lnJ(Z, q, tau)
        ! ln of ds87_J, in log form (no underflow of exp(-theta/tau) at large positive nu)
        implicit none
        real(dp), intent(in) :: Z, q, tau
        real(dp) :: nu
        nu = Z / q
        if (nu > 0d0) then
            ds87_lnJ = 2d0*log(1d0 + 1d0/sqrt(4d0*tau + 3d0*nu)) - nu/(1d0 + 1d0/sqrt(nu))/tau
        else if (nu < 0d0) then
            ds87_lnJ = log((1d0 - nu/tau)*(1d0 + sqrt(2d0/(tau - 2d0*nu))))
        else
            ds87_lnJ = log(1d0 + sqrt(RTG_PI/(2d0*tau)))
        end if
    end function ds87_lnJ

    real(dp) function ds87_L(Z, tau, dlnL)
        ! Draine & Sutin (1987) Lambda-tilde of grain charge Z for electrons (q = -1), tau = ds87_tau(-1)
        ! of the cell; dlnL: d ln L / d ln tau (pyCALIMA _ds87_lambda_dlnT)
        implicit none
        real(dp), intent(in) :: Z, tau
        real(dp), intent(out), optional :: dlnL
        real(dp) :: nu, r, A, s, th, nup
        nu = -Z
        if (nu == 0d0) then
            r = sqrt(RTG_PI/(2d0*tau))
            ds87_L = 2d0 + 1.5d0*r
            if (present(dlnL)) dlnL = -0.75d0*r/ds87_L
        else if (nu < 0d0) then
            A = 2d0 - nu/tau
            s = 1d0/sqrt(max(tau - nu, RTG_TINY))
            ds87_L = A*(1d0 + s)
            if (present(dlnL)) dlnL = (nu/tau)/A - 0.5d0*tau*s**3/(1d0 + s)
        else
            nup = max(nu, RTG_TINY)
            th = nup / (1d0 + 1d0/sqrt(nup))
            A = 2d0 + nup/tau
            s = 1d0/sqrt(1.5d0/tau + 3d0*nup)
            ds87_L = A*(1d0 + s)*exp(-th/tau)
            if (present(dlnL)) dlnL = (-nup/tau)/A + 0.75d0*s**3/tau/(1d0 + s) + th/tau
        end if
    end function ds87_L

    real(dp) function sticking(cell, Z)
        ! WD01 eqs. 27-30 with the continuous extension used by the solver
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(in) :: Z
        if (Z <= rtg(cell%bin)%Zmin) then
            sticking = 0d0
        else if (Z > 0d0) then
            sticking = rtg(cell%bin)%stick_pos
        else
            sticking = rtg(cell%bin)%stick_neg
        end if
    end function sticking

    real(dp) function ion_capture(cell, Z)
        ! H+, He+ (one J~ for z = 1) and He++ captured at charge Z [s^-1]
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(in) :: Z
        real(dp) :: j1, j3
        j1 = 0d0
        j3 = 0d0
        if (cell%nion(1) > 0d0 .or. cell%nion(2) > 0d0) j1 = ds87_J(Z, 1d0, cell%tau_ion(1))
        if (cell%nion(3) > 0d0) j3 = ds87_J(Z, cell%zion(3), cell%tau_ion(3))
        ion_capture = ion_sum(cell, j1, j3)
    end function ion_capture

    real(dp) function ion_sum(cell, j1, j3)
        ! the ion capture rate from the J~ of z = 1 (H+, He+) and of He++, summed in that order; an ion
        ! with no density is skipped
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(in) :: j1, j3
        ion_sum = 0d0
        if (cell%nion(1) > 0d0) ion_sum = ion_sum + cell%arr_ion(1)*j1
        if (cell%nion(2) > 0d0) ion_sum = ion_sum + cell%arr_ion(2)*j1
        if (cell%nion(3) > 0d0) ion_sum = ion_sum + cell%arr_ion(3)*j3
    end function ion_sum

    real(dp) function rate_up(cell, photo, ion, je, dlt)
        ! Up(Z): photoemission + ion capture + gas-electron secondaries (J~ of the electrons je, the
        ! secondary yield dlt of the hot-gas table)
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(in) :: photo, ion, je, dlt
        rate_up = photo + ion + cell%arr_e*je*dlt
    end function rate_up

    real(dp) function rate_down(cell, je, st, ptr)
        ! Down(Z): electron capture (J~ je, sticking st, minus the pass-through fraction ptr)
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(in) :: je, st, ptr
        rate_down = cell%arr_e*je*st*(1d0 - ptr)
    end function rate_down

    real(dp) function rate_lam(cell, st, lt, fc, je, dlt, eb)
        ! the recombination cooling [erg/s per grain]: captured electrons (sticking st, Lambda~ lt,
        ! hot-gas factor fc) minus the energy of the secondaries (je, dlt, their mean energy eb)
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(in) :: st, lt, fc, je, dlt, eb
        real(dp) :: kT
        kT = RTG_KB*cell%T
        rate_lam = cell%arr_e*st*lt*kT*fc - cell%arr_e*je*dlt*eb*RTG_EV2ERG
    end function rate_lam

    real(dp) function gfun(cell, Z)
        ! ln Up(Z) - ln Down(Z+1): Up = photoemission + ion capture + gas-electron secondaries at Z,
        ! Down = electron capture at Z + 1. The U indices of Z and Z + 1 and the photoemission at
        ! Z do not depend on T; those of the last GM_N charges of the cell are kept, so g at the
        ! same charges at T(1 + dlnT) (the d/d ln T of a wide P(Z)) costs only its T-dependent part
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(in) :: Z
        real(dp) :: w, w1, photo, heat, up, down
        integer :: i, i1, m
        do m = 1, gm_used
            if (gm_Z(m) == Z) exit
        end do
        if (m <= gm_used) then
            i = gm_i(m)
            w = gm_w(m)
            i1 = gm_i1(m)
            w1 = gm_w1(m)
            photo = gm_photo(m)
        else
            call u_of(cell, Z, i, w)
            call kernels(cell, i, w, photo, heat, .false.)
            call u_of(cell, Z + 1d0, i1, w1)
            m = gm_next
            gm_Z(m) = Z
            gm_i(m) = i
            gm_w(m) = w
            gm_i1(m) = i1
            gm_w1(m) = w1
            gm_photo(m) = photo
            gm_next = mod(m, GM_N) + 1
            gm_used = max(gm_used, m)
        end if
        up = rate_up(cell, photo, ion_capture(cell, Z), ds87_J(Z, -1d0, cell%tau_e), hot(cell, rtg(cell%bin)%delta, i, w))
        down = rate_down(cell, ds87_J(Z + 1d0, -1d0, cell%tau_e), sticking(cell, Z + 1d0), hot(cell, rtg(cell%bin)%Ptr, i1, w1))
        gfun = log(max(up, RTG_TINY)) - log(max(down, RTG_TINY))
    end function gfun

    subroutine heating_cooling(cell, Z, gam, lam)
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(in) :: Z
        real(dp), intent(out) :: gam, lam
        real(dp) :: w, photo, heat
        integer :: i, mc
        ! CH4: the U index of a charge gfun has just evaluated, from its cache
        do mc = 1, gm_used
            if (gm_Z(mc) == Z) exit
        end do
        if (mc <= gm_used) then
            i = gm_i(mc)
            w = gm_w(mc)
        else
            call u_of(cell, Z, i, w)
        end if
        call kernels(cell, i, w, photo, heat, .true.)
        gam = RTG_EV2ERG*heat
        lam = rate_lam(cell, sticking(cell, Z), ds87_L(Z, cell%tau_e), hot(cell, rtg(cell%bin)%fcool, i, w), ds87_J(Z, -1d0, cell%tau_e), &
                       hot(cell, rtg(cell%bin)%delta, i, w), hot(cell, rtg(cell%bin)%Ebar, i, w))
    end subroutine heating_cooling

    real(dp) function ln_capture_z1(cell, Z)
        ! ln of pi a^2 (8kT / pi m_u)^1/2 J~(Z, z=1), log form (no underflow)
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(in) :: Z
        ln_capture_z1 = log(cell%geoA) + ds87_lnJ(Z, 1d0, cell%tau_ion(1))
    end function ln_capture_z1

    ! ------------------------------------------------------------- cell state
    subroutine set_cell(cell, ii, Np, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg)
        implicit none
        type(CellState), intent(out) :: cell
        integer, intent(in) :: ii
        real(dp), intent(in) :: Np(:), c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg
        cell%bin = ii
        cell%cN(1:rtg(ii)%nG) = c_red*Np(1:rtg(ii)%nG)
        gm_used = 0
        gm_next = 1
        cell%ne = ne
        cell%G0 = G0_bg
        cell%nion = (/ n_Hp, n_Hep, n_Hepp /)
        cell%zion = (/ 1d0, 1d0, 2d0 /)
        call set_cell_T(cell, T)
    end subroutine set_cell

    subroutine set_cell_T(cell, T)
        ! the temperature-dependent part of the cell state
        implicit none
        type(CellState), intent(inout) :: cell
        real(dp), intent(in) :: T
        integer :: k
        cell%T = T
        cell%ve = sqrt(8d0*RTG_KB*T/(RTG_PI*RTG_ME))
        cell%vion(1) = sqrt(8d0*RTG_KB*T/(RTG_PI*M_HION))
        cell%vion(2) = sqrt(8d0*RTG_KB*T/(RTG_PI*M_HEION))
        cell%vion(3) = cell%vion(2)
        cell%tau_e = ds87_tau(cell, -1d0)
        do k = 1, 3
            cell%tau_ion(k) = ds87_tau(cell, cell%zion(k))
        end do
        cell%arr_e = RTG_PI*rtg(cell%bin)%a*rtg(cell%bin)%a*cell%ne*cell%ve
        do k = 1, 3
            cell%arr_ion(k) = RTG_PI*rtg(cell%bin)%a*rtg(cell%bin)%a*cell%nion(k)*cell%vion(k)
        end do
        cell%geoA = RTG_PI*rtg(cell%bin)%a**2*sqrt(8d0*RTG_KB*cell%T/(RTG_PI*RTG_MU))
        call hot_index(cell, T)
    end subroutine set_cell_T

    ! ---------------------------------------------------------------- root
    real(dp) function illinois(cell, a0, b0, fa0, fb0)
        ! root of gfun in [a0, b0], gfun(a0) > 0 > gfun(b0)
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(in) :: a0, b0, fa0, fb0
        real(dp) :: a_, b_, fa, fb, fz, Zs
        integer :: side, it
        a_ = a0; b_ = b0; fa = fa0; fb = fb0; side = 0
        Zs = b_
        do it = 1, 200
            Zs = (a_*fb - b_*fa)/(fb - fa)
            if (abs(b_ - a_) < 1d-7*max(1d0, abs(Zs))) exit
            fz = gfun(cell, Zs)
            if (fz == 0d0) exit
            if (fz*fb > 0d0) then
                b_ = Zs; fb = fz
                if (side == -1) fa = 0.5d0*fa
                side = -1
            else
                a_ = Zs; fa = fz
                if (side == 1) fb = 0.5d0*fb
                side = 1
            end if
        end do
        illinois = Zs
    end function illinois

    real(dp) function root_from_guess(cell, Zg, Zlo, Zhi)
        ! bracket the root by steps 1, 2, 4, ... from Zg, then Illinois
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(in) :: Zg, Zlo, Zhi
        real(dp) :: a_, b_, fa, fb, fg, step
        fg = gfun(cell, Zg)
        root_from_guess = Zg
        if (fg == 0d0) return
        step = 1d0
        if (fg > 0d0) then              ! root above Zg
            a_ = Zg; fa = fg
            do
                b_ = min(a_ + step, Zhi)
                fb = gfun(cell, b_)
                if (fb == 0d0) then
                    root_from_guess = b_
                    return
                end if
                if (fb < 0d0) then
                    root_from_guess = illinois(cell, a_, b_, fa, fb)
                    return
                end if
                if (b_ == Zhi) then
                    root_from_guess = Zhi
                    return
                end if
                a_ = b_; fa = fb
                step = 2d0*step
            end do
        end if
        b_ = Zg; fb = fg                ! root below Zg
        do
            a_ = max(b_ - step, Zlo)
            fa = gfun(cell, a_)
            if (fa == 0d0) then
                root_from_guess = a_
                return
            end if
            if (fa > 0d0) then
                root_from_guess = illinois(cell, a_, b_, fa, fb)
                return
            end if
            if (a_ == Zlo) then
                root_from_guess = Zlo
                return
            end if
            b_ = a_; fb = fa
            step = 2d0*step
        end do
    end function root_from_guess

    subroutine slope_at(cell, Zs, sigma, pair)
        ! sigma from g' by central difference at Z* +- 1/2, and that pair (z-, z+, g-, g+)
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(in) :: Zs
        real(dp), intent(out) :: sigma, pair(4)
        real(dp) :: sl
        pair(1) = max(Zs - 0.5d0, rtg(cell%bin)%Zmin)
        pair(2) = min(Zs + 0.5d0, rtg(cell%bin)%Zmax - 1d0)
        pair(3) = gfun(cell, pair(1))
        pair(4) = gfun(cell, pair(2))
        sl = (pair(4) - pair(3)) / (pair(2) - pair(1))
        sigma = 0d0
        if (sl < 0d0) sigma = sqrt(-1d0/sl)
    end subroutine slope_at

    subroutine chord_sigma(cell, Zs, sigma, chord, have)
        ! pyCALIMA GroupChargingTable._chord: sigma from the chord of g over the integers
        ! floor(Z*) - k + 1 .. floor(Z*) + k, k = nint(sigma), re-centred until k is stable
        ! (sigma in: the starting width); the secant at Z* +- 1/2 is off by up to ~3x next
        ! to a kink of g. have: a chord with g decreasing was found (chord = lo, hi, g(lo), g(hi))
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(in) :: Zs
        real(dp), intent(inout) :: sigma
        real(dp), intent(out) :: chord(4)
        logical, intent(out) :: have
        real(dp) :: Zlo, Zhi, lo, hi, glo, ghi, sl
        integer :: it, k, kn
        Zlo = rtg(cell%bin)%Zmin
        Zhi = rtg(cell%bin)%Zmax - 1d0
        have = .false.
        chord = 0d0
        k = -1
        do it = 1, SIGMA_CHORD_ITER
            kn = max(1, nint(sigma))
            if (kn == k) exit
            k = kn
            lo = max(dble(floor(Zs)) - dble(k) + 1d0, Zlo)
            hi = min(dble(floor(Zs)) + dble(k), Zhi)
            if (hi <= lo) exit
            glo = gfun(cell, lo)
            ghi = gfun(cell, hi)
            sl = (ghi - glo)/(hi - lo)
            if (sl >= 0d0) exit
            sigma = sqrt(-1d0/sl)
            chord = (/ lo, hi, glo, ghi /)
            have = .true.
        end do
    end subroutine chord_sigma

    subroutine find_root(cell, Z_guess, st, Zs, sigma, pair)
        ! pyCALIMA GroupChargingTable._root
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(in) :: Z_guess
        type(RTGState), intent(in) :: st
        real(dp), intent(out) :: Zs, sigma, pair(4)
        real(dp) :: Zlo, Zhi, zm, zp, gm, gpl, sl, gs, zg, glo, ghi
        Zlo = rtg(cell%bin)%Zmin
        Zhi = rtg(cell%bin)%Zmax - 1d0
        zg = Z_guess
        if (st%valid) then
            zm = max(st%Zstar - 0.5d0, Zlo)
            zp = min(st%Zstar + 0.5d0, Zhi)
            gm = gfun(cell, zm)
            gpl = gfun(cell, zp)
            sl = (gpl - gm) / (zp - zm)
            if (sl < 0d0) then
                Zs = zm - gm/sl
                if (zm <= Zs .and. Zs <= zp) then
                    if (.not. st%discrete) then          ! wide: g is smooth on the scale of the pair
                        sigma = sqrt(-1d0/sl)
                        pair = (/ zm, zp, gm, gpl /)
                        return
                    end if
                    gs = gfun(cell, Zs)
                    if (abs(gs/sl) > 1d-3 .and. gm > 0d0 .and. 0d0 > gpl) Zs = illinois(cell, zm, zp, gm, gpl)
                    if (abs(Zs - st%Zstar) <= 0.01d0) then
                        sigma = sqrt(-1d0/sl)
                        pair = (/ zm, zp, gm, gpl /)
                    else
                        call slope_at(cell, Zs, sigma, pair)
                    end if
                    return
                end if
                zg = min(max(Zs, Zlo + 1d0), Zhi - 1d0)
            end if
        end if
        if (zg > Zlo .and. zg < Zhi) then
            Zs = root_from_guess(cell, zg, Zlo, Zhi)
        else
            glo = gfun(cell, Zlo)
            ghi = gfun(cell, Zhi)
            if (glo <= 0d0) then
                Zs = Zlo
            else if (ghi >= 0d0) then
                Zs = Zhi
            else
                Zs = illinois(cell, Zlo, Zhi, glo, ghi)
            end if
        end if
        call slope_at(cell, Zs, sigma, pair)
    end subroutine find_root

    ! --------------------------------------------------------- discrete P(Z)
    subroutine eval_int(cell, Z, want_d, rates_only)
        ! CH4: eval_int_k at the integer Z
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(in) :: Z
        logical, intent(in) :: want_d
        logical, intent(in), optional :: rates_only
        call eval_int_k(cell, nint(Z), want_d, rates_only)
    end subroutine eval_int

    subroutine eval_int_k(cell, kq, want_d, rates_only)
        ! rates, heating, cooling (and their d/d ln T) of integer charge Z into the window buffers.
        ! Each J~ / Lambda~ and hot-gas row is evaluated once, with its d/d ln T when want_d: the
        ! electrons, z = 1 (H+, He+ and b_A share it) and He++ (only if present); the sums keep the
        ! order of the separate evaluations, so the buffers are the same to the bit. rates_only:
        ! only Up, Down, the photoemission and b_A (and their d/d ln T), for the charges below the
        ! window in the recombination
        implicit none
        type(CellState), intent(in) :: cell
        integer, intent(in) :: kq                 ! CH4: the integer charge
        logical, intent(in) :: want_d
        logical, intent(in), optional :: rates_only
        real(dp) :: w, photo, heat, je, dlt, ptr, fc, eb, st, lt, kT, dje, dld, j1, dj1, j3, dj3, ion, dion
        real(dp) :: dde, dpt, dfc, deb, Z
        integer :: i, k, kz, na
        logical :: full
        full = .true.
        if (present(rates_only)) full = .not. rates_only
        Z = dble(kq)
        na = abs(kq)
        k = kq - b_base
        b_oku(k) = .false.
        b_okd(k) = .false.
        kz = kq - rtg(cell%bin)%iZmin + 1
        i = rtg(cell%bin)%iuz(kz)
        w = rtg(cell%bin)%wuz(kz)
        call kernels_int(cell, kz, photo, heat, full)
        j3 = 0d0
        dj3 = 0d0
        if (want_d) then
            if (full) then
                call ds87_JL_e_int(cell, Z, na, cell%tau_e, je, lt, dje, dld)
            else
                je = ds87_J_int(cell, Z, na, -1d0, cell%tau_e, dje)
            end if
            j1 = ds87_J_int(cell, Z, na, 1d0, cell%tau_ion(1), dj1)
            if (cell%arr_ion(3) /= 0d0 .or. cell%nion(3) > 0d0) j3 = ds87_J_int(cell, Z, na, cell%zion(3), cell%tau_ion(3), dj3)
            dlt = hot(cell, rtg(cell%bin)%delta, i, w, dde)
            ptr = hot(cell, rtg(cell%bin)%Ptr, i, w, dpt)
            if (full) then
                fc = hot(cell, rtg(cell%bin)%fcool, i, w, dfc)
                eb = hot(cell, rtg(cell%bin)%Ebar, i, w, deb)
            end if
        else
            if (full) then
                call ds87_JL_e_int(cell, Z, na, cell%tau_e, je, lt)
            else
                je = ds87_J_int(cell, Z, na, -1d0, cell%tau_e)
            end if
            j1 = ds87_J_int(cell, Z, na, 1d0, cell%tau_ion(1))
            if (cell%nion(3) > 0d0) j3 = ds87_J_int(cell, Z, na, cell%zion(3), cell%tau_ion(3))
            dlt = hot(cell, rtg(cell%bin)%delta, i, w)
            ptr = hot(cell, rtg(cell%bin)%Ptr, i, w)
            if (full) then
                fc = hot(cell, rtg(cell%bin)%fcool, i, w)
                eb = hot(cell, rtg(cell%bin)%Ebar, i, w)
            end if
        end if
        ion = ion_sum(cell, j1, j3)
        st = sticking(cell, Z)
        kT = RTG_KB*cell%T
        b_up(k) = rate_up(cell, photo, ion, je, dlt)
        b_ph(k) = photo                             ! the photoemission part (rtgroups_solve_bin sens)
        b_dn(k) = rate_down(cell, je, st, ptr)
        if (full) then
            b_gam(k) = RTG_EV2ERG*heat
            b_lam(k) = rate_lam(cell, st, lt, fc, je, dlt, eb)
        end if
        b_A(k) = cell%geoA*j1
        if (.not. want_d) return
        ! an ion with no density adds an exact zero: skipped
        dion = 0d0
        if (cell%arr_ion(1) /= 0d0) dion = dion + cell%arr_ion(1)*j1*(0.5d0 + dj1)
        if (cell%arr_ion(2) /= 0d0) dion = dion + cell%arr_ion(2)*j1*(0.5d0 + dj1)
        if (cell%arr_ion(3) /= 0d0) dion = dion + cell%arr_ion(3)*j3*(0.5d0 + dj3)
        b_dup(k) = dion + cell%arr_e*je*(dlt*(0.5d0 + dje) + dde)
        b_ddn(k) = cell%arr_e*je*st*((1d0 - ptr)*(0.5d0 + dje) - dpt)
        if (full) then
            b_lamd(k) = cell%arr_e*(st*lt*kT*fc - je*dlt*eb*RTG_EV2ERG)
            b_dlam(k) = cell%arr_e*(st*lt*kT*(fc*(1.5d0 + dld) + dfc) &
                        - je*RTG_EV2ERG*(dlt*eb*(0.5d0 + dje) + dde*eb + dlt*deb))
        end if
        b_dA(k) = 0.5d0 + dj1                       ! d ln b_A / d ln T (rtgroups_solve_bin sens)
    end subroutine eval_int_k

    subroutine window_P(lo, hi, pmax)
        ! P on lo..hi by running products of Up(Z)/Down(Z+1), relative to its maximum pmax
        implicit none
        integer, intent(in) :: lo, hi
        real(dp), intent(out) :: pmax
        integer :: k
        real(dp) :: q
        logical :: big
        b_P(lo - b_base) = 1d0
        do k = lo - b_base, hi - b_base - 1
            q = max(b_up(k), RTG_TINY)/max(b_dn(k+1), RTG_TINY)
            ! b_P(k) <= 1d250 (the rescale below), so only q > huge/1d250 ~ 1.8d58 can overflow; huge/q only then
            ! (for q < 1 it would overflow itself, and Fortran's .and. need not short-circuit)
            big = .false.
            if (q > 1d58) big = b_P(k) >= huge(1d0)/q
            if (big) then
                ! the step would overflow: at small tau = akT/e^2, Down(Z < 0) ~ exp(-theta/tau) is ~0 (RTG_TINY),
                ! so one Up(Z)/Down(Z+1) can reach ~1/RTG_TINY, beyond the 1e58 the rescale below leaves room for.
                ! The charges so far relative to the new one (P(k)/P(k+1) = 1/q; those far below underflow to 0,
                ! as exp of the cumulative g, pyCALIMA _window)
                b_P(lo - b_base:k) = (b_P(lo - b_base:k)/b_P(k))/q
                b_P(k+1) = 1d0
            else
                b_P(k+1) = b_P(k)*q
            end if
            if (b_P(k+1) > 1d250) b_P(lo - b_base:k+1) = b_P(lo - b_base:k+1)*1d-250
        end do
        pmax = maxval(b_P(lo - b_base:hi - b_base))
    end subroutine window_P

    subroutine window(cell, z0, z1, want_d, lo, hi, capped, elo, ehi)
        ! pyCALIMA _window: exact P(Z) on z0..z1, grown or trimmed at each end to one charge
        ! past where P < DISCRETE_TAIL of its maximum; P normalised in b_P(lo..hi).
        ! capped: the growth stopped at MAX_DISCRETE_STATES with P still above the tail at an end
        ! that could grow, so lo..hi need not hold the peak (a warm window far from the new root)
        ! elo, ehi (CH1): the charges elo..ehi are in the buffers already (same want_d), b_base is kept
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(in) :: z0, z1
        logical, intent(in) :: want_d
        integer, intent(out) :: lo, hi
        logical, intent(out), optional :: capped
        integer, intent(in), optional :: elo, ehi
        integer :: k, k0, k1, zl, zh, el, eh
        real(dp) :: pmax
        logical :: room, glo, ghi
        if (present(capped)) capped = .false.
        lo = nint(z0)
        hi = nint(z1)
        zl = nint(rtg(cell%bin)%Zmin)
        zh = nint(rtg(cell%bin)%Zmax)
        if (present(elo)) then
            el = elo
            eh = ehi
        else
            b_base = lo - MAX_DISCRETE_STATES - 2
            el = 1
            eh = 0
        end if
        do k = lo, hi
            if (k < el .or. k > eh) call eval_int_k(cell, k, want_d)
        end do
        do
            call window_P(lo, hi, pmax)
            room = hi - lo + 1 < MAX_DISCRETE_STATES
            glo = room .and. b_P(lo - b_base) > DISCRETE_TAIL*pmax .and. lo > zl
            ghi = room .and. b_P(hi - b_base) > DISCRETE_TAIL*pmax .and. hi < zh
            if (.not. (glo .or. ghi)) then
                if (present(capped)) capped = .not. room .and. &
                    ((b_P(lo - b_base) > DISCRETE_TAIL*pmax .and. lo > zl) .or. &
                     (b_P(hi - b_base) > DISCRETE_TAIL*pmax .and. hi < zh))
                exit
            end if
            if (glo) then
                lo = lo - 1
                if (lo < el .or. lo > eh) call eval_int_k(cell, lo, want_d)
            end if
            if (ghi) then
                hi = hi + 1
                if (hi < el .or. hi > eh) call eval_int_k(cell, hi, want_d)
            end if
        end do
        k0 = hi
        k1 = lo
        do k = lo, hi
            if (b_P(k - b_base) > DISCRETE_TAIL*pmax) then
                k0 = min(k0, k)
                k1 = max(k1, k)
            end if
        end do
        lo = max(k0 - 1, lo)
        hi = min(k1 + 1, hi)
        b_P(lo - b_base:hi - b_base) = b_P(lo - b_base:hi - b_base) / pmax
        b_P(lo - b_base:hi - b_base) = b_P(lo - b_base:hi - b_base) / sum(b_P(lo - b_base:hi - b_base))
    end subroutine window

    subroutine window_moments(lo, hi, zmean, zsig)
        implicit none
        integer, intent(in) :: lo, hi
        real(dp), intent(out) :: zmean, zsig
        real(dp) :: s2
        integer :: k
        zmean = 0d0
        s2 = 0d0
        do k = lo, hi
            zmean = zmean + b_P(k - b_base)*dble(k)
            s2 = s2 + b_P(k - b_base)*dble(k)**2
        end do
        zsig = sqrt(max(s2 - zmean**2, 0d0))
    end subroutine window_moments

    ! --------------------------------------------- recombination of a wide P(Z)
    real(dp) function chebval(x, c, n)
        ! numpy.polynomial.chebyshev.chebval (Clenshaw)
        implicit none
        integer, intent(in) :: n
        real(dp), intent(in) :: x, c(n)
        real(dp) :: c0, c1, tmp, x2
        integer :: i
        if (n == 1) then
            c0 = c(1)
            c1 = 0d0
        else if (n == 2) then
            c0 = c(1)
            c1 = c(2)
        else
            x2 = 2d0*x
            c0 = c(n-1)
            c1 = c(n)
            do i = 3, n
                tmp = c0
                c0 = c(n - i + 1) - c1
                c1 = tmp + c1*x2
            end do
        end if
        chebval = c0 + c1*x
    end function chebval

    subroutine cheb_coef(cell, fkind, a, b, n, c)
        ! Chebyshev coefficients of the degree n-1 interpolant on [a, b] of g (fkind 1) or ln A (2)
        implicit none
        type(CellState), intent(in) :: cell
        integer, intent(in) :: fkind, n
        real(dp), intent(in) :: a, b
        real(dp), intent(out) :: c(n)
        real(dp) :: y(n), x
        integer :: j, k
        do k = 0, n - 1
            x = cos(RTG_PI*(dble(k) + 0.5d0)/dble(n))
            if (fkind == 1) then
                y(k+1) = gfun(cell, 0.5d0*(a + b) + 0.5d0*(b - a)*x)
            else
                y(k+1) = ln_capture_z1(cell, 0.5d0*(a + b) + 0.5d0*(b - a)*x)
            end if
        end do
        do j = 0, n - 1
            c(j+1) = 0d0
            do k = 0, n - 1
                c(j+1) = c(j+1) + y(k+1)*cos(RTG_PI*dble(j)*(dble(k) + 0.5d0)/dble(n))
            end do
            c(j+1) = 2d0/dble(n)*c(j+1)
        end do
        c(1) = c(1)*0.5d0
    end subroutine cheb_coef

    subroutine add_piece(cell, p, q)
        ! a piece of g on the integers [p, q]: exact, or Chebyshev fits of g and ln A
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(in) :: p, q
        real(dp) :: ints, cw(6), tmp(7), cd(5)
        integer :: nseg, nA, j, n1, k
        np_ = np_ + 1
        if (np_ > MAXP) then
            write(*,*) 'WDB06rt recombination fit: more than MAXP = ', MAXP, ' pieces (bin ', cell%bin, ')'
            call clean_stop
        end if
        pc_p(np_) = p
        pc_q(np_) = q
        ints = q - p + 1d0
        nseg = int(min(dble(RECOMB_FIT_N), max(3d0, dble(ceiling(ints/RECOMB_PER_NODE)))))
        if ((-dble(RECOMB_KINK) <= p .and. q <= dble(RECOMB_KINK)) .or. ints <= dble(nseg)) then
            pc_kind(np_) = 1
            do k = 0, nint(ints) - 1
                pc_vals(k+1, np_) = gfun(cell, p + dble(k))
            end do
            return
        end if
        pc_kind(np_) = 2
        pc_nc(np_) = nseg
        call cheb_coef(cell, 1, p, q, nseg, pc_c(1:nseg, np_))
        nA = min(RECOMB_FIT_NA, nseg)
        pc_ncA(np_) = nA
        call cheb_coef(cell, 2, p, q, nA, pc_cA(1:nA, np_))
        ! chebint (lbnd 0, k 0)
        cw(1:nseg) = pc_c(1:nseg, np_)
        tmp(1) = cw(1)*0d0
        tmp(2) = cw(1)
        if (nseg > 1) tmp(3) = cw(2)/4d0
        do j = 2, nseg - 1
            tmp(j+2) = cw(j+1)/dble(2*(j + 1))
            tmp(j) = tmp(j) - cw(j+1)/dble(2*(j - 1))
        end do
        tmp(1) = tmp(1) + (0d0 - chebval(0d0, tmp(1:nseg+1), nseg + 1))
        pc_ci(1:nseg+1, np_) = tmp(1:nseg+1)
        ! chebder
        cw(1:nseg) = pc_c(1:nseg, np_)
        n1 = nseg - 1
        do j = n1, 3, -1
            cd(j) = dble(2*j)*cw(j+1)
            cw(j-1) = cw(j-1) + (dble(j)*cw(j+1))/dble(j - 2)
        end do
        if (n1 > 1) cd(2) = 4d0*cw(3)
        cd(1) = cw(2)
        pc_cd(1:n1, np_) = cd(1:n1)
    end subroutine add_piece

    real(dp) function piece_t(k, z)
        implicit none
        integer, intent(in) :: k
        real(dp), intent(in) :: z
        piece_t = (2d0*z - pc_p(k) - pc_q(k)) / (pc_q(k) - pc_p(k))
    end function piece_t

    real(dp) function piece_dg(k, z)
        implicit none
        integer, intent(in) :: k
        real(dp), intent(in) :: z
        piece_dg = 2d0/(pc_q(k) - pc_p(k))*chebval(piece_t(k, z), pc_cd(1:pc_nc(k)-1, k), pc_nc(k) - 1)
    end function piece_dg

    real(dp) function piece_lnA(k, z)
        implicit none
        integer, intent(in) :: k
        real(dp), intent(in) :: z
        piece_lnA = chebval(piece_t(k, z), pc_cA(1:pc_ncA(k), k), pc_ncA(k))
    end function piece_lnA

    real(dp) function piece_gsum(k, m)
        ! sum_{j=p}^{m-1} g(j), p <= m <= q + 1 (Euler-Maclaurin for fits)
        implicit none
        integer, intent(in) :: k
        real(dp), intent(in) :: m
        real(dp) :: a, b, Ga, Gb
        integer :: j
        if (pc_kind(k) == 1) then
            piece_gsum = 0d0
            do j = 1, nint(m - pc_p(k))
                piece_gsum = piece_gsum + pc_vals(j, k)
            end do
            return
        end if
        if (m == pc_p(k)) then
            piece_gsum = 0d0
            return
        end if
        a = pc_p(k) - 0.5d0
        b = m - 0.5d0
        Ga = 0.5d0*(pc_q(k) - pc_p(k))*chebval(piece_t(k, a), pc_ci(1:pc_nc(k)+1, k), pc_nc(k) + 1)
        Gb = 0.5d0*(pc_q(k) - pc_p(k))*chebval(piece_t(k, b), pc_ci(1:pc_nc(k)+1, k), pc_nc(k) + 1)
        piece_gsum = Gb - Ga - (piece_dg(k, b) - piece_dg(k, a))/24d0
    end function piece_gsum

    subroutine cover(cell, a, b, brk, nbrk)
        ! pieces for the integers [a, b): cuts at the break charges and at -K, K+1
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(in) :: a, b, brk(:)
        integer, intent(in) :: nbrk
        real(dp) :: cuts(MAXB + 4)
        integer :: nc, j
        nc = 0
        call add_cut(a)
        call add_cut(b)
        do j = 1, nbrk
            if (a < brk(j) .and. brk(j) < b) call add_cut(brk(j))
        end do
        if (a < -dble(RECOMB_KINK) .and. -dble(RECOMB_KINK) < b) call add_cut(-dble(RECOMB_KINK))
        if (a < dble(RECOMB_KINK + 1) .and. dble(RECOMB_KINK + 1) < b) call add_cut(dble(RECOMB_KINK + 1))
        do j = 1, nc - 1
            call add_piece(cell, cuts(j), cuts(j+1) - 1d0)
        end do
    contains
        subroutine add_cut(z)
            ! sorted, without duplicates
            real(dp), intent(in) :: z
            integer :: i, l
            do i = 1, nc
                if (cuts(i) == z) return
            end do
            l = nc + 1
            do i = 1, nc
                if (cuts(i) > z) then
                    l = i
                    exit
                end if
            end do
            cuts(l+1:nc+1) = cuts(l:nc)
            cuts(l) = z
            nc = nc + 1
        end subroutine add_cut
    end subroutine cover

    subroutine break_charges(cell, brk, nbrk)
        ! pyCALIMA _break_charges: kinks of g in this cell, sorted, without duplicates
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(out) :: brk(MAXB)
        integer, intent(out) :: nbrk
        integer :: g, k, j, key, nU, j0
        real(dp) :: rmax, zc, frac, x
        nbrk = 0
        do g = 1, rtg(cell%bin)%nG
            if (cell%cN(g) > 0d0) then
                if (rtg(cell%bin)%edge0(g) /= NONE) call add_brk(rtg(cell%bin)%edge0(g))
                if (rtg(cell%bin)%edge1(g) /= NONE) call add_brk(rtg(cell%bin)%edge1(g))
            end if
        end do
        if (cell%G0 > 0d0) then
            do k = 1, 4
                if (rtg(cell%bin)%edgebg(k) /= NONE) call add_brk(rtg(cell%bin)%edgebg(k))
            end do
        end if
        nU = rtg(cell%bin)%nU
        j0 = rtg(cell%bin)%jpos
        do key = 1, 2
            if (key == 1) then
                f_row(j0:nU) = (1d0 - cell%vh)*rtg(cell%bin)%delta(j0:nU,cell%kh) + cell%vh*rtg(cell%bin)%delta(j0:nU,cell%kh+1)
            else
                f_row(j0:nU) = (1d0 - cell%vh)*rtg(cell%bin)%Ptr(j0:nU,cell%kh) + cell%vh*rtg(cell%bin)%Ptr(j0:nU,cell%kh+1)
            end if
            if (j0 > nU) cycle
            rmax = maxval(f_row(j0:nU))
            if (rmax <= 0d0) cycle
            do k = 1, 2
                frac = merge(1d-4, 0.5d0, k == 1)
                do j = j0, nU
                    if (f_row(j) > frac*rmax) then
                        x = rtg(cell%bin)%U(j)*rtg(cell%bin)%a/RTG_E2EVCM
                        zc = anint(x)
                        if (abs(x - aint(x)) == 0.5d0) zc = 2d0*anint(0.5d0*x)    ! numpy round: half to even
                        if (rtg(cell%bin)%Zmin < zc .and. zc < rtg(cell%bin)%Zmax) call add_brk(zc)
                        exit
                    end if
                end do
            end do
        end do
    contains
        subroutine add_brk(z)
            real(dp), intent(in) :: z
            integer :: i, l
            do i = 1, nbrk
                if (brk(i) == z) return
            end do
            l = nbrk + 1
            do i = 1, nbrk
                if (brk(i) > z) then
                    l = i
                    exit
                end if
            end do
            brk(l+1:nbrk+1) = brk(l:nbrk)
            brk(l) = z
            nbrk = nbrk + 1
        end subroutine add_brk
    end subroutine break_charges

    real(dp) function geometric_sum(n, Zn, lnf, zmax)
        ! sum over the integers Zn(1) .. min(zmax, Zn(n)) of exp(lnf), ln f linear between nodes
        implicit none
        integer, intent(in) :: n
        real(dp), intent(in) :: Zn(n), lnf(n), zmax
        real(dp) :: z0, z1, d, m, lr
        integer :: k
        geometric_sum = 0d0
        do k = 1, n - 1
            z0 = Zn(k)
            z1 = Zn(k+1)
            if (z0 > zmax) exit
            d = z1 - z0
            m = min(d, zmax - z0 + 1d0)
            lr = (lnf(k+1) - lnf(k)) / d
            if (abs(lr) < 1d-12) then
                geometric_sum = geometric_sum + m*exp(lnf(k))
            else if (lr < 0d0) then
                geometric_sum = geometric_sum + exp(lnf(k))*expm1(lr*m)/expm1(lr)
            else
                geometric_sum = geometric_sum + exp(lnf(k) + lr*(m - 1d0))*expm1(-lr*m)/expm1(-lr)
            end if
        end do
        if (Zn(n) <= zmax) geometric_sum = geometric_sum + exp(lnf(n))
    end function geometric_sum

    subroutine geometric_sums(n, Zn, lnf, zth, nz, out)
        ! geometric_sum for each zmax in zth(1:nz) in one pass: the full segments are summed once,
        ! in the order the single sum adds them, so each result is bitwise the single sum
        implicit none
        integer, intent(in) :: n, nz
        real(dp), intent(in) :: Zn(n), lnf(n), zth(nz)
        real(dp), intent(out) :: out(nz)
        integer :: k, j, kj
        real(dp) :: d, m
        f_ps(0) = 0d0
        do k = 1, n - 1
            f_ps(k) = f_ps(k-1) + seg(k, Zn(k+1) - Zn(k))
        end do
        do j = 1, nz
            kj = 0
            do k = 1, n - 1
                if (Zn(k) > zth(j)) exit
                kj = k
            end do
            if (kj == 0) then
                out(j) = 0d0
            else
                d = Zn(kj+1) - Zn(kj)
                m = min(d, zth(j) - Zn(kj) + 1d0)
                if (m == d) then
                    out(j) = f_ps(kj)
                else
                    out(j) = f_ps(kj-1) + seg(kj, m)
                end if
            end if
            if (Zn(n) <= zth(j)) out(j) = out(j) + exp(lnf(n))
        end do
    contains
        real(dp) function seg(k, mm)
            integer, intent(in) :: k
            real(dp), intent(in) :: mm
            real(dp) :: lr
            lr = (lnf(k+1) - lnf(k)) / (Zn(k+1) - Zn(k))
            if (abs(lr) < 1d-12) then
                seg = mm*exp(lnf(k))
            else if (lr < 0d0) then
                seg = exp(lnf(k))*expm1(lr*mm)/expm1(lr)
            else
                seg = exp(lnf(k) + lr*(mm - 1d0))*expm1(-lr*mm)/expm1(-lr)
            end if
        end function seg
    end subroutine geometric_sums

    subroutine ud_int(cell, kq, up, dn)
        ! Up(kq) and Down(kq) at an integer charge without the window buffers (eval_int_k with rates_only, no
        ! d/d ln T, the same operations): the charges of tail_sums away from the window
        implicit none
        type(CellState), intent(in) :: cell
        integer, intent(in) :: kq
        real(dp), intent(out) :: up, dn
        real(dp) :: w, photo, heat, je, dlt, ptr, j1, j3, Z
        integer :: i, kz, na
        Z = dble(kq)
        na = abs(kq)
        kz = kq - rtg(cell%bin)%iZmin + 1
        i = rtg(cell%bin)%iuz(kz)
        w = rtg(cell%bin)%wuz(kz)
        call kernels_int(cell, kz, photo, heat, .false.)
        je = ds87_J_int(cell, Z, na, -1d0, cell%tau_e)
        j1 = ds87_J_int(cell, Z, na, 1d0, cell%tau_ion(1))
        j3 = 0d0
        if (cell%nion(3) > 0d0) j3 = ds87_J_int(cell, Z, na, cell%zion(3), cell%tau_ion(3))
        dlt = hot(cell, rtg(cell%bin)%delta, i, w)
        ptr = hot(cell, rtg(cell%bin)%Ptr, i, w)
        up = rate_up(cell, photo, ion_sum(cell, j1, j3), je, dlt)
        dn = rate_down(cell, je, sticking(cell, Z), ptr)
    end subroutine ud_int

    subroutine wide_moments(cell, m, gm1, g0, sl, zmean, zsig, used, kn, gn)
        ! <Z> and sigma of a wide P(Z) from a model of g (charge_lg5_20261118). The Gaussian of the central
        ! pair g(m-1), g(m) (both closures) puts <Z> ~0.4 charges low and is off in sigma by up to 4%: g bends over the
        ! width. g is also taken at m -+ h, h = round(1.5 sl) (ud_int), PCHIP through the four, linear beyond; ln P is
        ! its lattice sum, ln P(m + z) - ln P(m) ~ int_{-1/2}^{z-1/2} g (Euler-Maclaurin: exact to e^-2 pi^2 sl^2 for a
        ! smooth g); the moments by 8-point Gauss-Hermite quadrature around its peak (the root of g(z - 1/2)), with
        ! importance weights exp(L - the Gaussian of L's curvature there). used = .false. (h does not fit in the
        ! bin's charges, no peak, or the central pair not decreasing): the outputs untouched. kn, gn (used): the
        ! outer nodes m -+ h and g there, for tail_sums' model of the same P(Z).
        implicit none
        type(CellState), intent(in) :: cell
        integer, intent(in) :: m
        real(dp), intent(in) :: gm1, g0, sl
        real(dp), intent(inout) :: zmean, zsig
        logical, intent(out) :: used
        integer, intent(out), optional :: kn(2)
        real(dp), intent(out), optional :: gn(2)
        integer, parameter :: NGH = 8
        real(dp), parameter :: XGH(NGH) = (/-2.930637420257244d0, -1.981656756695843d0, -1.157193712446780d0, &
                                            -0.381186990207322d0, 0.381186990207322d0, 1.157193712446780d0, &
                                            1.981656756695843d0, 2.930637420257244d0/)
        real(dp), parameter :: WGH(NGH) = (/1.996040722113676d-4, 1.707798300741348d-2, 2.078023258148919d-1, &
                                            6.611470125582413d-1, 6.611470125582413d-1, 2.078023258148919d-1, &
                                            1.707798300741348d-2, 1.996040722113676d-4/)
        real(dp) :: xn(4), yn(4), dk(4), ci(4), u0, d0, u1, d1, s0, s1, w1, w2, z, gz, dgz, dz, swd, zi(NGH), lr(NGH)
        real(dp) :: rw(NGH), rs, mu, var, lmax, Lz
        integer :: h, klo, khi, i, it
        used = .false.
        if (.not. (sl > 0d0 .and. g0 < gm1)) return     ! the Gaussian's peak below (no division by zero)
        klo = rtg(cell%bin)%iZmin
        khi = nint(rtg(cell%bin)%Zmax)
        h = max(2, nint(1.5d0*sl))
        if (m - h < klo .or. m + h + 1 > khi) return
        call ud_int(cell, m - h, u0, d0)
        call ud_int(cell, m - h + 1, u1, d1)
        xn(1) = dble(-h)
        yn(1) = log(max(u0, RTG_TINY)) - log(max(d1, RTG_TINY))
        xn(2) = -1d0
        yn(2) = gm1
        xn(3) = 0d0
        yn(3) = g0
        call ud_int(cell, m + h, u0, d0)
        call ud_int(cell, m + h + 1, u1, d1)
        xn(4) = dble(h)
        yn(4) = log(max(u0, RTG_TINY)) - log(max(d1, RTG_TINY))
        ! the PCHIP slopes (Fritsch-Carlson)
        dk(1) = (yn(2) - yn(1))/(xn(2) - xn(1))
        dk(4) = (yn(4) - yn(3))/(xn(4) - xn(3))
        do i = 2, 3
            s0 = (yn(i) - yn(i-1))/(xn(i) - xn(i-1))
            s1 = (yn(i+1) - yn(i))/(xn(i+1) - xn(i))
            if (s0*s1 > 0d0) then
                w1 = 2d0*(xn(i+1) - xn(i)) + (xn(i) - xn(i-1))
                w2 = (xn(i+1) - xn(i)) + 2d0*(xn(i) - xn(i-1))
                dk(i) = (w1 + w2)/(w1/s0 + w2/s1)
            else
                dk(i) = 0d0
            end if
        end do
        ! the integrals of the pieces from their left node (ci(i): x_1 .. x_i)
        ci(1) = 0d0
        do i = 1, 3
            ci(i + 1) = ci(i) + pint(i, xn(i + 1) - xn(i))
        end do
        ! the peak: the root of g(z - 1/2), Newton from the Gaussian's, kept in the pieces
        z = 0.5d0 - g0/(g0 - gm1)
        do it = 1, 30
            call gval(z - 0.5d0, gz, dgz)
            if (.not. (dgz < 0d0)) exit
            dz = -gz/dgz
            dz = min(max(dz, -sl), sl)
            z = min(max(z + dz, xn(1) + 0.5d0), xn(4) + 0.5d0)
            if (abs(dz) < 1d-10) exit
        end do
        call gval(z - 0.5d0, gz, dgz)
        if (.not. (dgz < 0d0) .or. abs(gz) > 1d-6) return
        swd = sqrt(-1d0/dgz)
        Lz = Gint(z - 0.5d0)
        lmax = -huge(1d0)
        do i = 1, NGH
            zi(i) = z + sqrt(2d0)*swd*XGH(i)
            lr(i) = Gint(zi(i) - 0.5d0) - Lz + XGH(i)**2
            lmax = max(lmax, lr(i))
        end do
        rs = 0d0
        mu = 0d0
        var = 0d0
        do i = 1, NGH
            rw(i) = WGH(i)*exp(lr(i) - lmax)
            rs = rs + rw(i)
            mu = mu + rw(i)*zi(i)
        end do
        mu = mu/rs
        do i = 1, NGH
            var = var + rw(i)*(zi(i) - mu)**2
        end do
        var = var/rs
        zmean = dble(m) + mu
        zsig = sqrt(max(var, 0d0))
        if (present(kn)) kn = (/m - h, m + h/)
        if (present(gn)) gn = (/yn(1), yn(4)/)
        used = .true.
    contains
        real(dp) function pint(i, t)
            ! int_0^t of piece i's Hermite cubic (t from its left node)
            integer, intent(in) :: i
            real(dp), intent(in) :: t
            real(dp) :: hh, c2, c3
            hh = xn(i + 1) - xn(i)
            c2 = (-3d0*yn(i) - 2d0*hh*dk(i) + 3d0*yn(i + 1) - hh*dk(i + 1))/hh**2
            c3 = (2d0*yn(i) + hh*dk(i) - 2d0*yn(i + 1) + hh*dk(i + 1))/hh**3
            pint = yn(i)*t + dk(i)*t*t/2d0 + c2*t**3/3d0 + c3*t**4/4d0
        end function pint
        real(dp) function Gint(x)
            ! int_{x_1}^x of the model g (linear beyond the end nodes)
            real(dp), intent(in) :: x
            integer :: j
            if (x <= xn(1)) then
                Gint = yn(1)*(x - xn(1)) + 0.5d0*dk(1)*(x - xn(1))**2
            else if (x >= xn(4)) then
                Gint = ci(4) + yn(4)*(x - xn(4)) + 0.5d0*dk(4)*(x - xn(4))**2
            else
                j = 1
                if (x > xn(2)) j = 2
                if (x > xn(3)) j = 3
                Gint = ci(j) + pint(j, x - xn(j))
            end if
        end function Gint
        subroutine gval(x, gv, dgv)
            ! the model g and its slope at x
            real(dp), intent(in) :: x
            real(dp), intent(out) :: gv, dgv
            integer :: j
            real(dp) :: hh, t, c2, c3
            if (x <= xn(1)) then
                gv = yn(1) + dk(1)*(x - xn(1))
                dgv = dk(1)
            else if (x >= xn(4)) then
                gv = yn(4) + dk(4)*(x - xn(4))
                dgv = dk(4)
            else
                j = 1
                if (x > xn(2)) j = 2
                if (x > xn(3)) j = 3
                hh = xn(j + 1) - xn(j)
                t = x - xn(j)
                c2 = (-3d0*yn(j) - 2d0*hh*dk(j) + 3d0*yn(j + 1) - hh*dk(j + 1))/hh**2
                c3 = (2d0*yn(j) + hh*dk(j) - 2d0*yn(j + 1) + hh*dk(j + 1))/hh**3
                gv = yn(j) + dk(j)*t + c2*t*t + c3*t**3
                dgv = dk(j) + 2d0*c2*t + 3d0*c3*t*t
            end if
        end subroutine gval
    end subroutine wide_moments

    subroutine tail_sums(cell, m, sl, n, kw, gw, zmean, want_a, want_d, used, alpha, Dm, kx, gx)
        ! The grain-assisted recombination alpha_i and the Coulomb factors D_j of a positive grain's P(Z) whose tail
        ! toward Z = 0 carries them (charge_lg5_20261118). alpha and D(+j) come from P(Z) near and below Z = 0, where
        ! g = ln Up(Z) - ln Down(Z + 1) bends at the kink of the Coulomb factors, and a closure that continues g from
        ! the window (linearly, or as a Gaussian) puts far too much P there: D(+1) too large by up to e^6. (On a
        ! negative grain the Gaussian D(-1) is accurate, 5e-3: not modelled.)
        !   m: the mode of P(Z); sl: its central width; kw(1:n), gw: g on the window charges (consecutive);
        !   zmean: <Z> of the closure; kx, gx: two more nodes of g (wide_moments' m -+ h: its shape over the bulk).
        !   P(Z) is this model's, normalised over m -+ (8 sl + 5) (a closure's own P(m) would not match its shape).
        ! The tail is used if, with g continued linearly from the window's lower edge, the alpha or D(+1) integrand
        ! at Z = 1, 0, -2 comes within e^-TAIL_CUT of its value on the window (at its lowest charges and the mode).
        ! Then g is also taken at the kink charges -2 .. 1 and at two charges between them and the window (ud_int),
        ! PCHIP between the nodes, linear beyond them; ln P(lo) - ln P(m) is minus the sum of that g over lo .. m-1,
        ! in closed form on each piece (the sums of a cubic over the integers), and P(Z) = P(m) exp(...) is carried
        ! up from lo = -6 charge by charge only as far as the sums go: alpha_i (case-A thresholds) and D(+j) until
        ! their terms are past their peak (the integrands are log-concave) and below e^-TAIL_STOP of their sums;
        ! D(-1) = 1 + C1 <Z> plus its exact difference from that on Z <= 0. D floored at 1e-10. used = .false.:
        ! alpha and Dm untouched.
        implicit none
        type(CellState), intent(in) :: cell
        integer, intent(in) :: m, n
        integer, intent(in) :: kw(n)
        real(dp), intent(in) :: sl, gw(n), zmean
        logical, intent(in) :: want_a, want_d
        logical, intent(out) :: used
        real(dp), intent(inout) :: alpha(RTG_NRI), Dm(ISRF_ND)
        integer, intent(in), optional :: kx(2)
        real(dp), intent(in), optional :: gx(2)
        real(dp), parameter :: TAIL_CUT = 25d0, TAIL_STOP = 20d0
        integer, parameter :: NNODE = 2*MAX_DISCRETE_STATES + 8
        real(dp) :: C1, sq, lpw(0:n), peak, sl_e, lpt, xn(NNODE), yn(NNODE), dk(NNODE), x, p, gq, s0, s1
        real(dp) :: w1, w2, uc(-2:3), dc(-2:3), al(RTG_NRI), dd(ISRF_ND), q1, qk, A, ta, td, ef, lp, sa, cr, f
        real(dp) :: tap, tdp, lnPn, lps, mxl, sn
        logical :: hc(-2:3), adone
        integer :: klo, khi, i, j, q, k, nn, zt, dz, lo, hi, kq, iseg, a0, b0, ord(RTG_NRI), jp, nlo
        logical :: dup
        used = .false.
        if (.not. (want_a .or. want_d) .or. n < 2) return
        klo = rtg(cell%bin)%iZmin
        khi = nint(rtg(cell%bin)%Zmax)
        if (.not. (m >= 1 .and. kw(1) >= -1)) return
        C1 = RTG_ESTATC**2/(RTG_KB*cell%T*rtg(cell%bin)%a)
        sq = sqrt(RTG_PI*C1/2d0)
        lpw(0) = 0d0
        do i = 1, n
            lpw(i) = lpw(i-1) + gw(i)
        end do
        ! the integrand on the window: P rises to the mode while the weights fall, so its maximum is at the lowest
        ! charges or the mode
        peak = max(lpw(0) + lnw(kw(1)), lpw(1) + lnw(kw(1) + 1), lpw(m - kw(1)) + lnw(m))
        sl_e = gw(2) - gw(1)
        if (.not. (sl_e < 0d0)) sl_e = -1d0/max(sl*sl, 1d-12)
        do zt = 1, -2, -1
            if (zt == -1) cycle
            if (zt >= kw(1) .or. zt < klo) cycle
            dz = kw(1) - zt
            lpt = -(dble(dz)*gw(1) - sl_e*dble(dz)*dble(dz + 1)/2d0)
            if (lpt + lnw(zt) > peak - TAIL_CUT) then
                used = .true.
                exit
            end if
        end do
        if (.not. used) return
        ! the nodes of g: the window, the kink charges -2 .. 1, two between them and the window
        nn = 0
        do i = 1, n
            nn = nn + 1
            xn(nn) = dble(kw(i))
            yn(nn) = gw(i)
        end do
        hc = .false.
        do kq = -2, 1
            if (kq >= kw(1) .and. kq <= kw(n)) cycle
            if (kq < klo .or. kq + 1 > khi) cycle
            nn = nn + 1
            xn(nn) = dble(kq)
            yn(nn) = gk(kq)
        end do
        if (present(kx) .and. present(gx)) then
            do q = 1, 2
                if (kx(q) < klo .or. kx(q) + 1 > khi) cycle
                dup = .false.
                do i = 1, nn
                    if (nint(xn(i)) == kx(q)) dup = .true.
                end do
                if (dup) cycle
                nn = nn + 1
                xn(nn) = dble(kx(q))
                yn(nn) = gx(q)
            end do
        end if
        a0 = 1
        b0 = kw(1)
        do q = 1, 2
            kq = nint(dble(a0) + dble(b0 - a0)*dble(q)/3d0)
            if (kq <= a0 .or. kq >= b0) cycle
            dup = .false.
            do i = 1, nn
                if (nint(xn(i)) == kq) dup = .true.
            end do
            if (dup) cycle
            nn = nn + 1
            xn(nn) = dble(kq)
            yn(nn) = g_ud(kq)
        end do
        ! sort (insertion) and the PCHIP slopes (Fritsch-Carlson)
        do i = 2, nn
            x = xn(i)
            gq = yn(i)
            j = i - 1
            do while (j >= 1)
                if (xn(j) <= x) exit
                xn(j+1) = xn(j)
                yn(j+1) = yn(j)
                j = j - 1
            end do
            xn(j+1) = x
            yn(j+1) = gq
        end do
        dk(1) = (yn(2) - yn(1))/(xn(2) - xn(1))
        dk(nn) = (yn(nn) - yn(nn-1))/(xn(nn) - xn(nn-1))
        do i = 2, nn - 1
            s0 = (yn(i) - yn(i-1))/(xn(i) - xn(i-1))
            s1 = (yn(i+1) - yn(i))/(xn(i+1) - xn(i))
            if (s0*s1 > 0d0) then
                w1 = 2d0*(xn(i+1) - xn(i)) + (xn(i) - xn(i-1))
                w2 = (xn(i+1) - xn(i)) + 2d0*(xn(i) - xn(i-1))
                dk(i) = (w1 + w2)/(w1/s0 + w2/s1)
            else
                dk(i) = 0d0
            end if
        end do
        ! P(Z) carried up from lo; ln P(lo) - ln P(m) in closed form
        lo = min(max(klo, -6), kw(1))
        hi = max(min(khi, m + ceiling(8d0*sl + 5d0)), kw(n) + 1)
        lp = -gsum(lo, m - 1)
        ! the normalisation of this model of P(Z) over its bulk, m -+ (8 sl + 5) (log-sum-exp; below, < e^-32)
        iseg = 1
        nlo = max(lo, m - ceiling(8d0*sl + 5d0))
        lps = -gsum(nlo, m - 1)
        mxl = lps
        sn = 1d0
        do k = nlo + 1, hi
            lps = lps + gmod(k - 1)
            if (lps > mxl) then
                sn = 1d0 + sn*exp(max(mxl - lps, -745d0))
                mxl = lps
            else if (lps - mxl > -745d0) then
                sn = sn + exp(lps - mxl)
            end if
        end do
        lnPn = -(mxl + log(sn))
        ! the ions by their thresholds: alpha_i is the running sum when Z passes Zth_i
        do j = 1, RTG_NRI
            ord(j) = j
        end do
        do i = 2, RTG_NRI
            jp = ord(i)
            j = i - 1
            do while (j >= 1)
                if (rtg(cell%bin)%Zth(ord(j)) <= rtg(cell%bin)%Zth(jp)) exit
                ord(j+1) = ord(j)
                j = j - 1
            end do
            ord(j+1) = jp
        end do
        jp = 1
        adone = .not. want_a
        al = 0d0
        sa = 0d0
        dd = 0d0
        cr = 0d0
        tap = 0d0
        tdp = 0d0
        q1 = 0d0
        if (C1 < 745d0) q1 = exp(-C1)
        iseg = 1
        do k = lo, hi
            if (k > lo) lp = lp + gmod(k - 1)
            ef = lp + lnPn
            if (.not. adone) then
                do while (jp <= RTG_NRI)
                    if (dble(k) <= rtg(cell%bin)%Zth(ord(jp))) exit
                    al(ord(jp)) = sa
                    jp = jp + 1
                end do
                if (jp > RTG_NRI) adone = .true.
            end if
            if (ef < -745d0) cycle
            p = exp(ef)
            ta = 0d0
            if (.not. adone) then
                A = cell%geoA*ds87_J_int(cell, dble(k), abs(k), 1d0, cell%tau_ion(1))
                ta = p*A
                sa = sa + ta
            end if
            td = 0d0
            if (want_d) then
                if (k > 0) then
                    qk = q1**k
                    td = p*qk
                    dd(2) = dd(2) + td
                    dd(3) = dd(3) + td*qk
                    dd(4) = dd(4) + td*qk*qk
                else if (k == 0) then
                    dd(2) = dd(2) + p*(1d0 + sq)
                    dd(3) = dd(3) + p*(1d0 + 2d0*sq)
                    dd(4) = dd(4) + p*(1d0 + 3d0*sq)
                    cr = cr + p*sq                                    ! D(-1): 1 + sq against 1 + 0 C1
                else
                    dd(2) = dd(2) + p*(1d0 - dble(k)*C1)
                    dd(3) = dd(3) + p*(1d0 - 2d0*dble(k)*C1)
                    dd(4) = dd(4) + p*(1d0 - 3d0*dble(k)*C1)
                    f = 0d0
                    if (dble(k)*C1 > -745d0) f = exp(dble(k)*C1)        ! electrons repelled
                    cr = cr + p*(f - (1d0 + dble(k)*C1))
                end if
            end if
            ! past the peak and below e^-TAIL_STOP of the sums: the rest is negligible
            if (k > 0) then
                if ((adone .or. (ta < tap .and. ta <= exp(-TAIL_STOP)*sa)) .and. &
                    (.not. want_d .or. (td < tdp .and. td <= exp(-TAIL_STOP)*dd(2)))) exit
            end if
            tap = ta
            tdp = td
        end do
        if (want_a) then
            do while (jp <= RTG_NRI)
                al(ord(jp)) = sa
                jp = jp + 1
            end do
            alpha = al/sqrt(RI_MASS)
        end if
        if (want_d) then
            dd(1) = 1d0 + C1*zmean + cr
            Dm = max(dd, 1d-10)
        end if
    contains
        real(dp) function lnw(kz)
            ! the steepest wanted integrand weight at charge kz (ln): alpha's capture rate, D(+1)
            integer, intent(in) :: kz
            real(dp) :: zz
            zz = dble(kz)
            lnw = -huge(1d0)
            if (want_a) lnw = log(max(cell%geoA*ds87_J_int(cell, zz, abs(kz), 1d0, cell%tau_ion(1)), RTG_TINY))
            if (want_d) then
                if (kz > 0) then
                    lnw = max(lnw, -zz*C1)
                else if (kz == 0) then
                    lnw = max(lnw, log(1d0 + sq))
                else
                    lnw = max(lnw, log(1d0 - zz*C1))
                end if
            end if
        end function lnw
        real(dp) function gmod(kz)
            ! the model of g at charge kz: the node's value, PCHIP between nodes, linear beyond (iseg: walked from)
            integer, intent(in) :: kz
            real(dp) :: xx, hh, ww
            xx = dble(kz)
            if (xx <= xn(1)) then
                gmod = yn(1) + dk(1)*(xx - xn(1))
            else if (xx >= xn(nn)) then
                gmod = yn(nn) + dk(nn)*(xx - xn(nn))
            else
                iseg = min(max(iseg, 1), nn - 1)
                do while (xn(iseg + 1) < xx)
                    iseg = iseg + 1
                end do
                do while (xn(iseg) > xx)
                    iseg = iseg - 1
                end do
                hh = xn(iseg + 1) - xn(iseg)
                ww = (xx - xn(iseg))/hh
                gmod = (2d0*ww**3 - 3d0*ww**2 + 1d0)*yn(iseg) + (ww**3 - 2d0*ww**2 + ww)*hh*dk(iseg) &
                       + (-2d0*ww**3 + 3d0*ww**2)*yn(iseg + 1) + (ww**3 - ww**2)*hh*dk(iseg + 1)
            end if
        end function gmod
        real(dp) function gsum(ka, kb)
            ! sum of gmod over the integers ka .. kb, in closed form on each piece: the linear continuations beyond
            ! the end nodes (arithmetic series) and each PCHIP cubic (sums of t^p over its integers t = k - x_i)
            integer, intent(in) :: ka, kb
            integer :: i0, ta_, tb_, k1, k2
            real(dp) :: hh, c0, c1_, c2, c3
            gsum = 0d0
            if (kb < ka) return
            ! below the first node: g = yn(1) + dk(1) (k - xn(1)), k = ka .. min(kb, xn(1) - 1)
            k2 = min(kb, nint(xn(1)) - 1)
            if (k2 >= ka) gsum = gsum + dble(k2 - ka + 1)*(yn(1) + dk(1)*(0.5d0*dble(ka + k2) - xn(1)))
            ! above the last node: k = max(ka, xn(nn)) .. kb
            k1 = max(ka, nint(xn(nn)))
            if (kb >= k1) gsum = gsum + dble(kb - k1 + 1)*(yn(nn) + dk(nn)*(0.5d0*dble(k1 + kb) - xn(nn)))
            ! each piece [x_i, x_{i+1}): its integers in ka .. kb
            do i0 = 1, nn - 1
                k1 = max(ka, nint(xn(i0)))
                k2 = min(kb, nint(xn(i0 + 1)) - 1)
                if (k2 < k1) cycle
                hh = xn(i0 + 1) - xn(i0)
                ! the Hermite cubic in t = k - x_i: c0 + c1 t + c2 t^2 + c3 t^3
                c0 = yn(i0)
                c1_ = dk(i0)
                c2 = (-3d0*yn(i0) - 2d0*hh*dk(i0) + 3d0*yn(i0 + 1) - hh*dk(i0 + 1))/hh**2
                c3 = (2d0*yn(i0) + hh*dk(i0) - 2d0*yn(i0 + 1) + hh*dk(i0 + 1))/hh**3
                ta_ = k1 - nint(xn(i0))
                tb_ = k2 - nint(xn(i0))
                gsum = gsum + c0*(sp(0, tb_) - sp(0, ta_ - 1)) + c1_*(sp(1, tb_) - sp(1, ta_ - 1)) &
                       + c2*(sp(2, tb_) - sp(2, ta_ - 1)) + c3*(sp(3, tb_) - sp(3, ta_ - 1))
            end do
        end function gsum
        real(dp) function sp(pw, nt)
            ! sum_{t=0}^{nt} t^pw (0 for nt < 0)
            integer, intent(in) :: pw, nt
            real(dp) :: r
            r = dble(nt)
            if (nt < 0) then
                sp = 0d0
            else if (pw == 0) then
                sp = r + 1d0
            else if (pw == 1) then
                sp = 0.5d0*r*(r + 1d0)
            else if (pw == 2) then
                sp = r*(r + 1d0)*(2d0*r + 1d0)/6d0
            else
                sp = (0.5d0*r*(r + 1d0))**2
            end if
        end function sp
        real(dp) function gk(kz)
            ! g at a kink charge (-2 .. 1): Up and Down of -2 .. 2, each evaluated once
            integer, intent(in) :: kz
            if (.not. hc(kz)) then
                call ud_int(cell, kz, uc(kz), dc(kz))
                hc(kz) = .true.
            end if
            if (.not. hc(kz + 1)) then
                call ud_int(cell, kz + 1, uc(kz + 1), dc(kz + 1))
                hc(kz + 1) = .true.
            end if
            gk = log(max(uc(kz), RTG_TINY)) - log(max(dc(kz + 1), RTG_TINY))
        end function gk
        real(dp) function g_ud(kz)
            integer, intent(in) :: kz
            real(dp) :: u0, d0, u1, d1
            call ud_int(cell, kz, u0, d0)
            call ud_int(cell, kz + 1, u1, d1)
            g_ud = log(max(u0, RTG_TINY)) - log(max(d1, RTG_TINY))
        end function g_ud
    end subroutine tail_sums

    subroutine recomb_fit(cell, Zs, sigma, alpha)
        ! pyCALIMA GroupChargingTable._recombination_fit: grain-assisted recombination of a wide P(Z)
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(in) :: Zs, sigma
        real(dp), intent(out) :: alpha(RTG_NRI)
        real(dp) :: brk(MAXB), Zlo, Zhi, top, bot, newb, rmin, lnA_geo, lnA_lo, base, z, la, curv, hz, below, vm, norm
        real(dp) :: lz(3), lav(3), lmax
        integer :: nbrk, it, j, k, kk, nn, nloc, i
        logical :: done, any_m

        Zlo = rtg(cell%bin)%Zmin
        Zhi = rtg(cell%bin)%Zmax - 1d0
        top = min(Zhi, dble(floor(Zs + RECOMB_UP*sigma)))
        bot = max(Zlo, dble(ceiling(Zs - RECOMB_DOWN*sigma)))
        call break_charges(cell, brk, nbrk)
        np_ = 0
        call cover(cell, bot, top + 1d0, brk, nbrk)
        rmin = huge(1d0)
        do j = 1, RTG_NRI
            z = rtg(cell%bin)%Zth(j)
            if (z >= Zlo .and. z < bot .and. Zs - z < RECOMB_REACH*sigma) rmin = min(rmin, z)
        end do
        if (rmin < huge(1d0)) then
            newb = max(Zlo, dble(floor(rmin - 2d0*sigma)))
            call cover(cell, newb, bot, brk, nbrk)
            bot = newb
        end if
        lnA_geo = log(RTG_PI*rtg(cell%bin)%a**2*sqrt(8d0*RTG_KB*cell%T/(RTG_PI*RTG_MU)))
        lnA_lo = ln_capture_z1(cell, Zlo)
        nn = 0
        do it = 1, 40
            call sort_pieces()
            nn = 0
            base = 0d0
            do kk = 1, np_
                k = pc_order(kk)
                if (pc_kind(k) == 1) then
                    do j = 0, nint(pc_q(k) - pc_p(k))
                        z = pc_p(k) + dble(j)
                        nn = nn + 1
                        f_Zn(nn) = z
                        f_lnP(nn) = base + piece_gsum(k, z)
                        f_lnA(nn) = ln_capture_z1(cell, z)
                    end do
                else
                    z = pc_p(k)
                    nloc = 0
                    do
                        la = piece_lnA(k, z)
                        nn = nn + 1
                        f_Zn(nn) = z
                        f_lnP(nn) = base + piece_gsum(k, z)
                        f_lnA(nn) = la
                        if (nloc == 3) then
                            lz(1:2) = lz(2:3)
                            lav(1:2) = lav(2:3)
                        else
                            nloc = nloc + 1
                        end if
                        lz(nloc) = z
                        lav(nloc) = la
                        if (z >= pc_q(k)) exit
                        curv = abs(piece_dg(k, z))
                        if (nloc >= 3) then
                            curv = curv + abs(2d0*((lav(3) - lav(2))/(lz(3) - lz(2)) &
                                                   - (lav(2) - lav(1))/(lz(2) - lz(1)))/(lz(3) - lz(1)))
                        else
                            curv = curv + 1d0
                        end if
                        hz = max(1d0, min(dble(floor(sqrt(8d0*RECOMB_EPS/max(curv, 1d-12)))), &
                                          max(1d0, dble(floor(sigma)))))
                        z = min(z + hz, pc_q(k))
                    end do
                end if
                base = base + piece_gsum(k, pc_q(k) + 1d0)
            end do
            lmax = maxval(f_lnP(1:nn))
            f_lnP(1:nn) = f_lnP(1:nn) - lmax
            f_v(1:nn) = f_lnP(1:nn) + f_lnA(1:nn)
            if (bot > Zlo .and. bot > 0d0 .and. f_lnP(1) + max(f_lnA(1) - lnA_geo, 0d0) < RECOMB_FLOOR) exit
            done = bot <= Zlo .or. f_lnP(1) < -RECOMB_CUT
            below = f_lnP(1) + lnA_lo + log(bot - Zlo + 1d0)
            do j = 1, RTG_NRI
                any_m = .false.
                vm = -huge(1d0)
                do i = 1, nn
                    if (f_Zn(i) <= rtg(cell%bin)%Zth(j)) then
                        any_m = .true.
                        vm = max(vm, f_v(i))
                    end if
                end do
                if (done .and. any_m .and. f_v(1) > vm - RECOMB_CUT .and. max(vm, below) - lnA_geo > RECOMB_FLOOR) &
                    done = .false.
            end do
            if (done) exit
            newb = max(Zlo, dble(floor(bot - max(4d0*sigma, 20d0))))
            call cover(cell, newb, bot, brk, nbrk)
            bot = newb
        end do
        norm = geometric_sum(nn, f_Zn(1:nn), f_lnP(1:nn), huge(1d0))
        call geometric_sums(nn, f_Zn(1:nn), f_v(1:nn), rtg(cell%bin)%Zth, RTG_NRI, alpha)
        do j = 1, RTG_NRI
            alpha(j) = alpha(j) / norm / sqrt(RI_MASS(j))
        end do
    contains
        subroutine sort_pieces()
            ! pc_order: pieces by increasing p (stable)
            integer :: a1, b1, t
            do a1 = 1, np_
                pc_order(a1) = a1
            end do
            do a1 = 2, np_
                t = pc_order(a1)
                b1 = a1 - 1
                do while (b1 >= 1)
                    if (pc_p(pc_order(b1)) <= pc_p(t)) exit
                    pc_order(b1+1) = pc_order(b1)
                    b1 = b1 - 1
                end do
                pc_order(b1+1) = t
            end do
        end subroutine sort_pieces
    end subroutine recomb_fit

    real(dp) function log_ndtr(x)
        ! ln of the standard normal CDF (pyCALIMA _log_ndtr)
        implicit none
        real(dp), intent(in) :: x
        if (x < -5d0) then
            log_ndtr = log(0.5d0*erfc_scaled(-x/sqrt(2d0))) - 0.5d0*x*x
        else
            log_ndtr = log(0.5d0*erfc(-x/sqrt(2d0)))
        end if
    end function log_ndtr

    subroutine recomb_gauss(cell, Zs, sigma, lg)
        ! pyCALIMA _recombination_gauss: ln of a Gaussian estimate of alpha_i, for the reuse of a fit
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(in) :: Zs, sigma
        real(dp), intent(out) :: lg(RTG_NRI)
        real(dp) :: Zlo, Zhi, mu, zp, z0, sl, mup, base
        integer :: it, j
        Zlo = rtg(cell%bin)%Zmin
        Zhi = rtg(cell%bin)%Zmax - 1d0
        mu = Zs + 0.5d0
        zp = mu
        do it = 1, 2
            z0 = min(max(zp, Zlo + 1d0), Zhi - 1d0)
            sl = 0.5d0*(ln_capture_z1(cell, z0 + 1d0) - ln_capture_z1(cell, z0 - 1d0))
            zp = mu + sl*sigma**2
        end do
        zp = min(max(zp, Zlo), Zhi)
        mup = mu + sl*sigma**2
        base = ln_capture_z1(cell, zp) + sl*(mu - zp) + 0.5d0*sl*sl*sigma*sigma
        do j = 1, RTG_NRI
            lg(j) = base + log_ndtr((rtg(cell%bin)%Zth(j) + 0.5d0 - mup)/sigma) - ri_hlnm(j)
        end do
    end subroutine recomb_gauss


    ! ---------------------------------------------------------------- solver
    subroutine rtgroups_solve_bin(ii, Np, egy, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg, Z_guess, &
                                  st, dlnT, alpha_mode, r, sens, cratio, dabs)
        ! Equilibrium charge and rates [erg/s per grain] of bin ii for one cell
        ! (pyCALIMA GroupChargingTable.solve). Np: photon densities per group
        ! [cm^-3]; egy: group mean energies [eV]; c_red: RT speed of light [cm/s];
        ! G0_bg: UV background [Habing]; Z_guess: start of a cold root search,
        ! ignored outside (Zmin, Zmax-1) (-huge(1d0) for none); st: warm state of
        ! this bin in this cell (in: the previous solve, out: this one); dlnT > 0:
        ! also d/d ln T; alpha_mode: grain-assisted recombination of a wide P(Z), RTG_ALPHA_NONE or
        ! _GAUSS (the estimate, which rtgroups_refine_alpha refines where it matters); a discrete P(Z) gets
        ! the exact sum unless _NONE.
        implicit none
        type(CellState) :: cell, cell1   ! the cell, and the cell at T(1 + dlnT) for a wide P(Z)
        integer, intent(in) :: ii
        real(dp), intent(in) :: Np(:), egy(:), c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg, Z_guess, dlnT
        type(RTGState), intent(inout) :: st
        integer, intent(in) :: alpha_mode
        type(RTGResult), intent(out) :: r
        real(dp) :: Zs, sigma, pair(4), h, s0, s1, Zs1, sig1, chord(4), lnP, lnAlo
        real(dp) :: gm1, gp1, gam1, lam1, c(1 - MAX_DISCRETE_STATES:NBUF), cb, dvar, je, dje, EA, arrive2, zr, lg(RTG_NRI)
        integer :: lo, hi, k, j, half, Zc, lt
        logical :: disc, got, want_d, have_chord, capped
        logical, intent(in), optional :: sens    ! also d/d ln S, d/d ln N and the anchor of rtgroups_predict
        ! the exact-P(Z) Coulomb correction of rtgroups_coulomb_ratio, from this solve's window (1 for a wide P(Z))
        real(dp), dimension(ISRF_ND), intent(out), optional :: cratio
        ! cratio holds the Coulomb factors themselves, not the ratio: a wide P(Z) whose tail carries them
        ! (tail_sums; dust_interface turns them into a ratio). cratio is only set so with dabs present
        logical, intent(out), optional :: dabs
        real(dp) :: Dw(ISRF_ND)
        logical :: wtail, want_cr
        ! a wide P(Z): its window around the lattice mode mq (wide_window), wide_moments' outer nodes (tail_sums)
        integer :: mq, kw4(4)
        real(dp) :: gq(4), gn_w(2)
        integer :: kn_w(2)
        logical :: wm_used
        logical :: want_s
        ! c, cS, cN: indexed by charge - lo + 1, from the lowest charge below the window in the recombination
        real(dp) :: cS(1 - MAX_DISCRETE_STATES:NBUF), cN(1 - MAX_DISCRETE_STATES:NBUF)
        real(dp) :: dvS, dvN, sg(2), sgm(2), sgp(2), gl, ll, gh, lh, dZS, dZN, sw
        ! window_ratio (P4) and CH2: ln P, its maximum and C1 of the walk; the terms of each charge (gk: P relative to
        ! its maximum, fk: the Coulomb factors), the partial sums for the stop (ps, px), the bound's tolerances
        real(dp), parameter :: R_EPS = 1d-6, R_CLAMP = 0.5d-10      ! CH5: 1e-6 (CH2: 1e-17)
        real(dp) :: lp(1:NBUF), pm, C1, gk(1:NBUF), fk(ISRF_ND, 1:NBUF), ps, px(ISRF_ND), sq

        if (any(rtg(ii)%egy_used /= egy(1:rtg(ii)%nG))) call rtgroups_set_group_energies(ii, egy)
        call set_cell(cell, ii, Np, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg)
        want_d = dlnT > 0d0
        r%alpha = 0d0

        want_cr = present(cratio) .and. present(dabs)
        wtail = .false.
        ! 1. the charge distribution: a discrete window reused from the warm state, or root + width
        call distribution()
        r%discrete = disc
        r%Zstar = Zs

        r%Gamma = 0d0
        r%Lambda = 0d0
        r%Lambda_auto = 0d0
        if (disc) then
            ! 2. heating, cooling, autoionisation, recombination and d/d ln T of the discrete window
            call discrete_rates()
            call discrete_recomb()
            if (want_d) call discrete_dlnT()
            st%wlo = dble(lo)
            st%whi = dble(hi)
        else
            ! ... or of the wide P(Z)
            call wide_closure()
        end if
        st%valid = .true.
        st%discrete = disc
        st%Zstar = Zs
        st%Zsigma = r%Zsigma

        ! 3. sens: d/d ln S and d/d ln N (pyCALIMA GroupChargingTable._sensitivities), and the anchor
        !    of rtgroups_predict
        st%anchored = .false.
        want_s = .false.
        if (present(sens)) want_s = sens
        if (want_s) then
            if (disc) then
                call discrete_sens()
            else
                call wide_sens()
            end if
            call anchor_kernels(cell, Zs, st)
            st%anchored = .true.
            st%aT = T
            st%ane = ne
            st%anion = (/n_Hp, n_Hep, n_Hepp/)
            st%acred = c_red
            st%aG0 = G0_bg
            st%aNp = 0d0
            st%aNp(1:rtg(ii)%nG) = Np(1:rtg(ii)%nG)
            st%ar = r
        end if

        ! 4. the exact-P(Z) Coulomb correction of a narrow P(Z), from the window (last: it extends the buffers)
        st%atail = wtail .and. alpha_mode == RTG_ALPHA_GAUSS
        if (present(dabs)) dabs = .false.
        if (present(cratio)) then
            cratio = 1d0
            if (disc) then
                call window_ratio(cratio)
            else if (wtail .and. want_cr) then
                cratio = Dw
                dabs = .true.
            end if
        end if
    contains
        subroutine window_ratio(ratio)
            ! rtgroups_coulomb_ratio (its range, cut and sums) from this solve: the rates of the window lo..hi
            ! are in the buffers, and P is continued outward from it one charge at a time (rates only) until it
            ! falls below LN_CUT of its running maximum (P(Z) is unimodal: g decreases with Z), instead of over
            ! the whole range. Round-off differences only: ln P is accumulated from the window, not from the
            ! range's lowest charge. (calima_cost_20261113, P4)
            use constants, only: pi, e2instatC, kB
            real(dp), intent(out) :: ratio(ISRF_ND)
            real(dp), parameter :: LN_CUT = -690.7755278982137d0      ! ln 1e-300, as rtgroups_coulomb_ratio
            real(dp) :: b0, gg, ss, Dg(-1:3), Dx(ISRF_ND)       ! (lp, pm, C1: in rtgroups_solve_bin, CH2)
            integer :: rlo, rhi, k0, k1, kk, m, jj
            logical :: mono
            ratio = 1d0
            rlo = max(nint(rtg(ii)%Zmin), min(floor(r%Zstar - 8d0*max(r%Zsigma, 0.5d0) - 10d0), -3))
            rhi = min(nint(rtg(ii)%Zmax), max(ceiling(r%Zstar + 8d0*max(r%Zsigma, 0.5d0) + 10d0), 3))
            if (rhi - rlo + 3 > NBUF) return
            k0 = max(lo, rlo)
            k1 = min(hi, rhi)
            if (k0 > k1 .or. rlo - b_base < 1 .or. rhi - b_base > NBUF) then
                ! the range does not fit the window's buffers: evaluated on its own
                call rtgroups_coulomb_ratio(ii, Np, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg, r%Zstar, r%Zsigma, &
                                            r%Zmean, ratio)
                return
            end if
            lp(k0 - b_base) = 0d0
            do kk = k0, k1 - 1
                lp(kk + 1 - b_base) = lp(kk - b_base) + gwin(kk)
            end do
            pm = maxval(lp(k0 - b_base:k1 - b_base))
            C1 = e2instatC / (kB * T * dustbins_props(ii)%asize_cm)
            sq = sqrt(pi * C1 / 2d0)
            ps = 0d0
            px = 0d0
            mono = .true.
            do kk = k0, k1
                call ratio_term(kk)
            end do
            do while (k1 < rhi .and. lp(k1 - b_base) - pm > LN_CUT)
                if (mono .and. k1 > k0) then
                    if (ratio_tail_done(k1, gwin(k1 - 1), .false.)) exit
                end if
                call eval_int_k(cell, k1 + 1, .false., rates_only=.true.)
                lp(k1 + 1 - b_base) = lp(k1 - b_base) + gwin(k1)
                k1 = k1 + 1
                if (lp(k1 - b_base) > pm) mono = .false.
                pm = max(pm, lp(k1 - b_base))
                if (mono) call ratio_term(k1)
            end do
            do while (k0 > rlo .and. lp(k0 - b_base) - pm > LN_CUT)
                if (mono) then
                    if (ratio_tail_done(k0, -gwin(k0), .true.)) exit
                end if
                call eval_int_k(cell, k0 - 1, .false., rates_only=.true.)
                lp(k0 - 1 - b_base) = lp(k0 - b_base) - gwin(k0 - 1)
                k0 = k0 - 1
                if (lp(k0 - b_base) > pm) mono = .false.
                pm = max(pm, lp(k0 - b_base))
                if (mono) call ratio_term(k0)
            end do
            ss = 0d0
            Dx = 0d0
            if (mono) then
                ! the same sums over k0..k1 as below, from the terms kept
                do kk = k0, k1
                    if (lp(kk - b_base) - pm <= LN_CUT) cycle
                    ss = ss + gk(kk - b_base)
                    do m = 1, ISRF_ND
                        Dx(m) = Dx(m) + gk(kk - b_base) * fk(m, kk - b_base)
                    end do
                end do
            end if
            do kk = k0, k1
                if (mono) exit
                gg = lp(kk - b_base) - pm
                if (gg <= LN_CUT) cycle
                gg = exp(gg)
                ss = ss + gg
                do m = 1, ISRF_ND
                    jj = ISRF_DCHARGE(m)
                    if (kk == 0) then
                        b0 = 1d0 + dble(abs(jj)) * sqrt(pi * C1 / 2d0)
                        Dx(m) = Dx(m) + gg * b0
                    else if (kk * jj > 0) then
                        if (-dble(kk * jj) * C1 <= -745d0) then
                            ! at the clamp: exp(max(-k j C1, -745d0)) = exp(-745d0), the same run-time call once
                            if (exp_m745 < 0d0) exp_m745 = exp(max(-dble(kk * jj) * C1, -745d0))
                            Dx(m) = Dx(m) + gg * exp_m745
                        else
                            Dx(m) = Dx(m) + gg * exp(-dble(kk * jj) * C1)
                        end if
                    else
                        Dx(m) = Dx(m) + gg * (1d0 - dble(kk * jj) * C1)
                    end if
                end do
            end do
            Dg = 1d0
            call compute_Coulomb_focusing_ions(ii, T, r%Zmean, r%Zsigma, 3, Dg)
            do m = 1, ISRF_ND
                ratio(m) = (Dx(m) / ss) / Dg(ISRF_DCHARGE(m))
            end do
        end subroutine window_ratio
            subroutine ratio_term(kq)
                ! CH2: the terms of charge kq (as the sums of window_ratio make them) into gk, fk and the partial sums
                integer, intent(in) :: kq
                real(dp) :: g1, f
                integer :: mq, jq
                gk(kq - b_base) = 0d0
                fk(:, kq - b_base) = 0d0
                g1 = lp(kq - b_base) - pm
                if (g1 <= -690.7755278982137d0) return      ! LN_CUT of window_ratio
                g1 = exp(g1)
                gk(kq - b_base) = g1
                ps = ps + g1
                do mq = 1, ISRF_ND
                    jq = ISRF_DCHARGE(mq)
                    if (kq == 0) then
                        f = 1d0 + dble(abs(jq)) * sqrt(pi * C1 / 2d0)
                    else if (kq * jq > 0) then
                        if (-dble(kq * jq) * C1 <= -745d0) then
                            if (exp_m745 < 0d0) exp_m745 = exp(max(-dble(kq * jq) * C1, -745d0))
                            f = exp_m745
                        else
                            f = exp(-dble(kq * jq) * C1)
                        end if
                    else
                        f = 1d0 - dble(kq * jq) * C1
                    end if
                    fk(mq, kq - b_base) = f
                    px(mq) = px(mq) + g1 * f
                end do
            end subroutine ratio_term
            logical function ratio_tail_done(kq, lnr, down)
                ! CH2: everything beyond the last charge kq of a direction is negligible: P(kq +- n) <= P(kq) r^n
                ! (r = exp(lnr) < 1, log-concave P) and f(k, j) <= a + b n; down: also a sum certainly below the clamp
                integer, intent(in) :: kq
                real(dp), intent(in) :: lnr
                logical, intent(in) :: down
                real(dp) :: r, g1, g2, a, b, tm
                integer :: mq, jq
                ratio_tail_done = .false.
                if (.not. (lnr < 0d0)) return
                r = exp(lnr)
                g1 = r / (1d0 - r)
                g2 = g1 / (1d0 - r)
                if (gk(kq - b_base) * g1 > R_EPS * ps) return
                do mq = 1, ISRF_ND
                    jq = ISRF_DCHARGE(mq)
                    if (jq > coulomb_jmax) cycle
                    a = 1d0 + dble(abs(jq)) * sq + dble(abs(kq) * abs(jq)) * C1
                    b = dble(abs(jq)) * C1
                    tm = gk(kq - b_base) * (a * g1 + b * g2)
                    if (tm <= R_EPS * px(mq)) cycle
                    if (down .and. (px(mq) + tm) * (1d0 + 4d0 * R_EPS) < R_CLAMP * ps) cycle
                    return
                end do
                ratio_tail_done = .true.
            end function ratio_tail_done
        subroutine distribution()
            ! step 1: Z*, sigma (pair, chord); for a discrete P(Z), the window lo..hi and its moments in r.
            ! CH1 (calima_cost_phase2): one rule on the warm and the cold path. Discrete iff the root's width on the
            ! lattice is narrow (the integer slope of g at the root, g(k*+1) - g(k*), or else the integer chord
            ! from it, gives sigma < SIGMA_DISCRETE) and the converged window (not capped) has sigma <
            ! SIGMA_DISCRETE; Z* is then the root of g interpolated between the integers. A cold start walks the
            ! lattice from the guess with the window's own rates; only a wide P(Z) needs non-integer charges.
            integer :: ks, kg, elo, ehi
            real(dp) :: sig_l, sig_n, zg
            logical :: okl
            got = .false.
            okl = .false.
            if (st%valid .and. st%discrete) then
                call window(cell, st%wlo, st%whi, want_d, lo, hi, capped)
                call window_moments(lo, hi, r%Zmean, r%Zsigma)
                ! a capped window is a cut tail, narrow whatever the true width: solve from the root
                if (r%Zsigma < SIGMA_DISCRETE .and. .not. capped) then
                    ! Z*: root of g interpolated between the integers of the window
                    call root_on_window(sig_l, ks)
                    got = lattice_narrow(sig_l, sig_n)
                    if (got .and. ks >= lo) then
                        ! the window a cold solve grows (from k* and its width), from the rates in the buffers: the
                        ! same P(Z) to the bit whatever the start
                        elo = lo
                        ehi = hi
                        half = ceiling(3d0*max(sig_n, 0.5d0))
                        call window(cell, max(rtg(ii)%Zmin, dble(ks - half + 1)), min(rtg(ii)%Zmax, dble(ks + half)), &
                                    want_d, lo, hi, capped, elo, ehi)
                        call window_moments(lo, hi, r%Zmean, r%Zsigma)
                        call root_on_window(sig_l, ks)
                        got = r%Zsigma < SIGMA_DISCRETE .and. .not. capped
                    end if
                end if
            end if
            if (.not. got) then
                ! the lattice from the guess: the last root of this bin in this cell, else Z_guess, else (or if
                ! the root is more than LAT_NWALK charges away) the continuous search from the guess
                zg = Z_guess
                if (st%valid) zg = st%Zstar
                if (zg > rtg(ii)%Zmin .and. zg < rtg(ii)%Zmax - 1d0) then
                    kg = floor(zg)
                    call lattice(kg, ks, elo, ehi, okl)
                end if
                if (.not. okl) then
                    call find_root(cell, Z_guess, st, Zs, sigma, pair)
                    kg = floor(Zs)
                    if (dble(kg) > rtg(ii)%Zmin .and. dble(kg) < rtg(ii)%Zmax - 1d0) call lattice(kg, ks, elo, ehi, okl)
                end if
                if (okl) then
                    sig_l = huge(1d0)
                    if (gwin(ks + 1) < gwin(ks)) sig_l = sqrt(-1d0/(gwin(ks + 1) - gwin(ks)))
                    Zs = dble(ks) + gwin(ks)/(gwin(ks) - gwin(ks + 1))
                    if (lattice_narrow(sig_l, sig_n)) then
                        half = ceiling(3d0*max(sig_n, 0.5d0))
                        call window(cell, max(rtg(ii)%Zmin, dble(ks - half + 1)), min(rtg(ii)%Zmax, dble(ks + half)), &
                                    want_d, lo, hi, capped, elo, ehi)
                        call window_moments(lo, hi, r%Zmean, r%Zsigma)
                        if (r%Zsigma < SIGMA_DISCRETE .and. .not. capped) then
                            call root_on_window(sig_l, ks)
                            got = .true.
                        end if
                    end if
                end if
            end if
            if (got) then
                disc = .true.
            else if (okl) then
                ! wide by the rule: the continuous root within the lattice bracket, its pair and chord as before
                ! (the chord from the pair's width, not the last width); not re-classified
                Zs = illinois(cell, dble(ks), dble(ks + 1), gwin(ks), gwin(ks + 1))
                call slope_at(cell, Zs, sigma, pair)
                have_chord = .false.
                if (sigma >= SIGMA_DISCRETE) call chord_sigma(cell, Zs, sigma, chord, have_chord)
                disc = .false.
            else
                ! the root at an end of the charge range (Zmin, Zmax - 1): as before
                call find_root(cell, Z_guess, st, Zs, sigma, pair)
                have_chord = .false.
                if (sigma >= SIGMA_DISCRETE) then
                    ! warm and wide: start the chord from the last width, usually one chord
                    if (st%valid .and. .not. st%discrete) sigma = st%Zsigma
                    call chord_sigma(cell, Zs, sigma, chord, have_chord)
                end if
                disc = sigma < SIGMA_DISCRETE
                if (disc) then
                    half = ceiling(3d0*max(sigma, 0.5d0))
                    Zc = floor(Zs + 0.5d0)
                    call window(cell, max(rtg(ii)%Zmin, dble(Zc - half)), min(rtg(ii)%Zmax, dble(Zc + half)), want_d, lo, hi)
                    call window_moments(lo, hi, r%Zmean, r%Zsigma)
                end if
            end if
        end subroutine distribution
        logical function lattice_narrow(sig_l, sig_n)
            ! CH1: the root's width on the lattice is narrow: sig_l (its integer slope) < SIGMA_DISCRETE, or else the
            ! integer chord of chord_sigma from Zs and sig_l (sig_n: the width used, for the window's start)
            real(dp), intent(in) :: sig_l
            real(dp), intent(out) :: sig_n
            real(dp) :: ch(4)
            logical :: hv
            sig_n = sig_l
            if (sig_l < SIGMA_DISCRETE) then
                lattice_narrow = .true.
                return
            end if
            if (sig_l < huge(1d0)) call chord_sigma(cell, Zs, sig_n, ch, hv)
            lattice_narrow = sig_n < SIGMA_DISCRETE
        end function lattice_narrow
        subroutine root_on_window(sig_l, kb)
            ! Z*: the root of g interpolated between the integers of the window lo..hi; sig_l: the width of its
            ! integer slope g(k*+1) - g(k*), kb = k* (sig_l = 0, kb = lo - 1 at an end of the window: no bracket)
            real(dp), intent(out) :: sig_l
            integer, intent(out) :: kb
            Zs = dble(hi)
            sig_l = 0d0
            kb = lo - 1
            if (hi == lo) then
                Zs = dble(lo)
            else if (gwin(lo) <= 0d0) then
                Zs = dble(lo)
            end if
            do k = lo, hi - 2
                if (gwin(k) > 0d0 .and. gwin(k + 1) <= 0d0) then
                    Zs = dble(k) + gwin(k)/(gwin(k) - gwin(k + 1))
                    sig_l = sqrt(-1d0/(gwin(k + 1) - gwin(k)))
                    kb = k
                    exit
                end if
            end do
        end subroutine root_on_window
        subroutine lattice(kg, ks, elo, ehi, ok)
            ! CH1: the integer bracket ks of the root of g, g(ks) > 0 >= g(ks + 1), walking from kg one charge
            ! at a time (at most LAT_NWALK steps), with the window's rates (eval_int, want_d) of the charges
            ! elo..ehi; b_base is set for a window around kg. ok = .false.: not found (too far, or an end of
            ! the charge range)
            integer, intent(in) :: kg
            integer, intent(out) :: ks, elo, ehi
            logical, intent(out) :: ok
            integer :: zl, zh, n
            ok = .false.
            zl = nint(rtg(ii)%Zmin)
            zh = nint(rtg(ii)%Zmax)
            ks = kg
            elo = kg
            ehi = kg + 1
            if (kg < zl + 1 .or. kg + 2 > zh) return
            b_base = kg - MAX_DISCRETE_STATES - LAT_NWALK - 4
            call eval_int_k(cell, kg, want_d)
            call eval_int_k(cell, kg + 1, want_d)
            if (gwin(kg) > 0d0) then
                do n = 1, LAT_NWALK
                    if (ks + 2 > zh) return
                    if (ehi < ks + 2) then
                        ehi = ks + 2
                        call eval_int_k(cell, ehi, want_d)
                    end if
                    if (gwin(ks + 1) <= 0d0) then
                        ok = .true.
                        return
                    end if
                    ks = ks + 1
                end do
            else
                do n = 1, LAT_NWALK
                    if (ks - 1 < zl) return
                    elo = ks - 1
                    call eval_int_k(cell, elo, want_d)
                    ks = ks - 1
                    if (gwin(ks) > 0d0) then
                        ok = .true.
                        return
                    end if
                end do
            end if
        end subroutine lattice
        subroutine discrete_rates()
            ! Gamma, Lambda and the autoionisation of the discrete window
            do k = lo, hi
                r%Gamma = r%Gamma + b_P(k - b_base)*b_gam(k - b_base)
                r%Lambda = r%Lambda + b_P(k - b_base)*b_lam(k - b_base)
            end do
            if (dble(lo) == rtg(ii)%Zmin) then
                EA = electron_affinity(ii, rtg(ii)%Zmin)
                arrive2 = RTG_PI*rtg(ii)%a**2*cell%ne*cell%ve
                r%Lambda_auto = b_P(lo - b_base)*arrive2*ds87_J(rtg(ii)%Zmin, -1d0, cell%tau_e)*EA*RTG_EV2ERG
            end if
        end subroutine discrete_rates
        subroutine discrete_recomb()
            ! the grain-assisted recombination alpha of the window and of the charges below it, down to lt
            lt = lo
            if (alpha_mode /= RTG_ALPHA_NONE) then
                do j = 1, RTG_NRI
                    do k = lo, hi
                        if (dble(k) <= rtg(ii)%Zth(j)) r%alpha(j) = r%alpha(j) + b_P(k - b_base)*b_A(k - b_base)
                    end do
                end do
                ! and the charges below the window (pyCALIMA _recombination_discrete): on a positive grain
                ! A rises by up to exp(e^2/akT) per charge towards lower Z, so P A can peak far below the
                ! window. P continues by g one charge at a time (in b_P, for sens) down to lt, stopping at
                ! Zmin or once P(Z) A(Zmin) (Z - Zmin), a bound on all the remaining terms, is e^-RECOMB_CUT
                ! below each ion's sum (at least 1e-300). No floor on the geometric rate: below it a
                ! stopped sum misses the charges that set it, and jumps wherever the stop moves
                lnP = log(b_P(lo - b_base))
                lnAlo = log(cell%geoA*ds87_J(rtg(ii)%Zmin, 1d0, cell%tau_ion(1)))
                do k = lo - 1, max(lo - MAX_DISCRETE_STATES, nint(rtg(ii)%Zmin), b_base + 1), -1
                    call eval_int_k(cell, k, want_d, rates_only=.true.)
                    lnP = lnP - gwin(k)
                    b_P(k - b_base) = exp(lnP)
                    do j = 1, RTG_NRI
                        if (dble(k) <= rtg(ii)%Zth(j)) r%alpha(j) = r%alpha(j) + b_P(k - b_base)*b_A(k - b_base)
                    end do
                    lt = k
                    if (all(lnP + lnAlo + log(max(dble(k) - rtg(ii)%Zmin, 1d0)) < &
                            log(max(r%alpha, 1d-300)) - RECOMB_CUT)) exit
                end do
                r%alpha = r%alpha/sqrt(RI_MASS)
            end if
        end subroutine discrete_recomb
        subroutine discrete_dlnT()
            ! d/d ln T of <Z>, sigma, Gamma and Lambda of the window; c: d ln P / d ln T, kept for sens
            c(1) = 0d0
            do k = lo, hi - 1
                c(k - lo + 2) = c(k - lo + 1) + b_dup(k - b_base)/max(b_up(k - b_base), RTG_TINY) &
                                - b_ddn(k + 1 - b_base)/max(b_dn(k + 1 - b_base), RTG_TINY)
            end do
            call centre(c)
            r%dZmean = 0d0
            dvar = 0d0
            r%dGamma = 0d0
            r%dLambda = 0d0
            do k = lo, hi
                r%dZmean = r%dZmean + b_P(k - b_base)*(c(k - lo + 1)*dble(k))
                dvar = dvar + b_P(k - b_base)*(c(k - lo + 1)*dble(k)*dble(k))
                r%dGamma = r%dGamma + b_P(k - b_base)*(c(k - lo + 1)*b_gam(k - b_base))
            end do
            do k = lo, hi
                r%dLambda = r%dLambda + b_P(k - b_base)*(c(k - lo + 1)*b_lamd(k - b_base))
            end do
            zr = 0d0
            do k = lo, hi
                zr = zr + b_P(k - b_base)*b_dlam(k - b_base)
            end do
            r%dLambda = r%dLambda + zr
            if (dble(lo) == rtg(ii)%Zmin) then
                je = ds87_J(dble(lo), -1d0, cell%tau_e, dje)
                r%dLambda = r%dLambda + r%Lambda_auto*(c(1) + 0.5d0 + dje)
            end if
            dvar = dvar - 2d0*r%Zmean*r%dZmean
            r%dZsigma = 0d0
            if (r%Zsigma > 0d0) r%dZsigma = 0.5d0*dvar/r%Zsigma
        end subroutine discrete_dlnT
        subroutine wide_closure()
            ! a wide P(Z): its mean and width from a model of g over the width (wide_moments; the Gaussian of
            ! Z* + 1/2 and the chord's sigma where it cannot be made), the rates there, the Gaussian alpha; d/d ln T
            ! from the root at T(1 + dlnT), carried with the model's shift of <Z>
            real(dp) :: zm_w, zs_w, shift
            logical :: used_w
            r%Zmean = Zs + 0.5d0
            r%Zsigma = sigma
            if (rtg_wide_moments .or. alpha_mode == RTG_ALPHA_GAUSS .or. want_cr) call wide_window()
            shift = 0d0
            zm_w = r%Zmean
            zs_w = r%Zsigma
            used_w = .false.
            if (rtg_wide_moments) call wide_moments(cell, mq, gq(2), gq(3), sigma, zm_w, zs_w, used_w, kn_w, gn_w)
            wm_used = used_w
            if (used_w) then
                shift = zm_w - r%Zmean
                r%Zmean = zm_w
                r%Zsigma = zs_w
            end if
            call heating_cooling(cell, r%Zmean, r%Gamma, r%Lambda)
            ! alpha and D from the tail toward Z = 0 where it carries them (tail_sums), else the Gaussian estimate
            if (alpha_mode == RTG_ALPHA_GAUSS .or. want_cr) call wide_tail()
            if (alpha_mode == RTG_ALPHA_GAUSS) then
                if (wtail) then
                    lg = log(max(r%alpha, RTG_TINY))
                else
                    call recomb_gauss(cell, Zs, sigma, lg)
                    r%alpha = exp(lg)
                end if
            end if
            if (want_d) then
                cell1 = cell
                call set_cell_T(cell1, T*(1d0 + dlnT))
                gm1 = gfun(cell1, pair(1))
                gp1 = gfun(cell1, pair(2))
                s0 = (pair(4) - pair(3))/(pair(2) - pair(1))
                s1 = (gp1 - gm1)/(pair(2) - pair(1))
                Zs1 = Zs + (pair(1) - gm1/s1) - (pair(1) - pair(3)/s0)
                sig1 = sigma
                if (s1 < 0d0) sig1 = sqrt(-1d0/s1)
                if (have_chord) then
                    s1 = (gfun(cell1, chord(2)) - gfun(cell1, chord(1)))/(chord(2) - chord(1))
                    sig1 = sigma
                    if (s1 < 0d0) sig1 = sqrt(-1d0/s1)
                end if
                call heating_cooling(cell1, Zs1 + 0.5d0 + shift, gam1, lam1)
                h = log1p(dlnT)
                r%dZmean = (Zs1 - Zs)/h
                r%dZsigma = (sig1 - sigma)/h
                r%dGamma = (gam1 - r%Gamma)/h
                r%dLambda = (lam1 - r%Lambda)/h
            end if
        end subroutine wide_closure
        subroutine wide_window()
            ! g on m-2 .. m+1 around the lattice mode m = ceiling(Z*) of the wide P(Z) (ud_int)
            integer :: iq
            real(dp) :: uq(5), dq(5)
            mq = min(max(ceiling(Zs), nint(rtg(ii)%Zmin) + 2), nint(rtg(ii)%Zmax) - 3)
            do iq = 1, 5
                call ud_int(cell, mq - 3 + iq, uq(iq), dq(iq))
            end do
            do iq = 1, 4
                kw4(iq) = mq - 3 + iq
                gq(iq) = log(max(uq(iq), RTG_TINY)) - log(max(dq(iq + 1), RTG_TINY))
            end do
        end subroutine wide_window
        subroutine wide_tail()
            ! tail_sums on the window of wide_window; a positive grain only
            real(dp) :: aq(RTG_NRI)
            if (mq < 1) return
            aq = r%alpha
            Dw = 1d0
            if (wm_used) then
                call tail_sums(cell, mq, sigma, 4, kw4, gq, r%Zmean, alpha_mode == RTG_ALPHA_GAUSS, want_cr, &
                               wtail, aq, Dw, kn_w, gn_w)
            else
                call tail_sums(cell, mq, sigma, 4, kw4, gq, r%Zmean, alpha_mode == RTG_ALPHA_GAUSS, want_cr, &
                               wtail, aq, Dw)
            end if
            if (wtail .and. alpha_mode == RTG_ALPHA_GAUSS) r%alpha = aq
        end subroutine wide_tail
        subroutine discrete_sens()
            ! d ln P(Z): cumulative sums of d ln Up - d ln Down, as the d/d ln T; heating ~ S, cooling and autoionisation ~ N
            cS(1) = 0d0
            cN(1) = 0d0
            do k = lo, hi - 1
                cb = max(b_up(k - b_base), RTG_TINY)
                cS(k - lo + 2) = cS(k - lo + 1) + b_ph(k - b_base)/cb
                cN(k - lo + 2) = cN(k - lo + 1) + ((cb - b_ph(k - b_base))/cb - 1d0)
            end do
            call centre(cS)
            call centre(cN)
            r%dZmean_S = 0d0
            r%dZmean_N = 0d0
            dvS = 0d0
            dvN = 0d0
            r%dGamma_S = 0d0
            r%dGamma_N = 0d0
            r%dLambda_S = 0d0
            r%dLambda_N = 0d0
            do k = lo, hi
                r%dZmean_S = r%dZmean_S + b_P(k - b_base)*(cS(k - lo + 1)*dble(k))
                r%dZmean_N = r%dZmean_N + b_P(k - b_base)*(cN(k - lo + 1)*dble(k))
                dvS = dvS + b_P(k - b_base)*(cS(k - lo + 1)*dble(k)*dble(k))
                dvN = dvN + b_P(k - b_base)*(cN(k - lo + 1)*dble(k)*dble(k))
                r%dGamma_S = r%dGamma_S + b_P(k - b_base)*(cS(k - lo + 1)*b_gam(k - b_base))
                r%dGamma_N = r%dGamma_N + b_P(k - b_base)*(cN(k - lo + 1)*b_gam(k - b_base))
                r%dLambda_S = r%dLambda_S + b_P(k - b_base)*(cS(k - lo + 1)*b_lam(k - b_base))
                r%dLambda_N = r%dLambda_N + b_P(k - b_base)*(cN(k - lo + 1)*b_lam(k - b_base))
            end do
            r%dGamma_S = r%dGamma_S + r%Gamma
            r%dLambda_N = r%dLambda_N + r%Lambda
            if (r%Lambda_auto /= 0d0) then
                r%dLambda_S = r%dLambda_S + r%Lambda_auto*cS(1)
                r%dLambda_N = r%dLambda_N + r%Lambda_auto*(cN(1) + 1d0)
            end if
            dvS = dvS - 2d0*r%Zmean*r%dZmean_S
            dvN = dvN - 2d0*r%Zmean*r%dZmean_N
            r%dZsigma_S = 0d0
            r%dZsigma_N = 0d0
            if (r%Zsigma > 0d0) then
                r%dZsigma_S = 0.5d0*dvS/r%Zsigma
                r%dZsigma_N = 0.5d0*dvN/r%Zsigma
            end if
            ! d ln alpha_i: sum P A over the charges at or below Zth_i, P moving as above and
            ! A ~ T^1/2 J~(Z, 1) also with T
            st%adla = 0d0
            if (alpha_mode /= RTG_ALPHA_NONE .and. want_d) then
                ! the charges below the window down to lt (step 2): d ln P continued downwards from lo
                do k = lo - 1, lt, -1
                    c(k - lo + 1) = c(k - lo + 2) - (b_dup(k - b_base)/max(b_up(k - b_base), RTG_TINY) &
                                                     - b_ddn(k + 1 - b_base)/max(b_dn(k + 1 - b_base), RTG_TINY))
                    cb = max(b_up(k - b_base), RTG_TINY)
                    cS(k - lo + 1) = cS(k - lo + 2) - b_ph(k - b_base)/cb
                    cN(k - lo + 1) = cN(k - lo + 2) - ((cb - b_ph(k - b_base))/cb - 1d0)
                end do
                do j = 1, RTG_NRI
                    sw = 0d0
                    do k = lt, hi
                        if (dble(k) > rtg(ii)%Zth(j)) cycle
                        cb = b_P(k - b_base)*b_A(k - b_base)
                        sw = sw + cb
                        st%adla(j, 1) = st%adla(j, 1) + cb*cS(k - lo + 1)
                        st%adla(j, 2) = st%adla(j, 2) + cb*cN(k - lo + 1)
                        st%adla(j, 3) = st%adla(j, 3) + cb*(c(k - lo + 1) + b_dA(k - b_base))
                    end do
                    if (sw > 0d0) st%adla(j, :) = st%adla(j, :)/sw
                end do
            end if
        end subroutine discrete_sens
        subroutine wide_sens()
            ! a wide P(Z): the root moves by sigma^2 dg/dtheta; sigma with the slope across Z* -+ 1/2; Gamma and Lambda (at Z* + 1/2) along their slope over [Z*, Z* + 1]
            call dg_dtheta(Zs, sg)
            call dg_dtheta(Zs - 0.5d0, sgm)
            call dg_dtheta(Zs + 0.5d0, sgp)
            call heating_cooling(cell, Zs, gl, ll)
            call heating_cooling(cell, Zs + 1d0, gh, lh)
            dZS = sigma*sigma*sg(1)
            dZN = sigma*sigma*sg(2)
            r%dZmean_S = dZS
            r%dZmean_N = dZN
            r%dZsigma_S = 0.5d0*sigma**3*(sgp(1) - sgm(1))
            r%dZsigma_N = 0.5d0*sigma**3*(sgp(2) - sgm(2))
            r%dGamma_S = (gh - gl)*dZS + r%Gamma
            r%dGamma_N = (gh - gl)*dZN
            r%dLambda_S = (lh - ll)*dZS
            r%dLambda_N = (lh - ll)*dZN + r%Lambda
            ! the change of the Gaussian estimate scales the predicted alpha (fitted or not)
            ! (at the result's sigma, wide_moments' where used, as rtgroups_predict evaluates it)
            if (alpha_mode == RTG_ALPHA_GAUSS .and. r%Zsigma == sigma) then
                st%alg = lg
            else if (alpha_mode /= RTG_ALPHA_NONE) then
                call recomb_gauss(cell, Zs, r%Zsigma, st%alg)
            end if
        end subroutine wide_sens
        subroutine centre(cc)
            ! cc - <cc> over the window's P (a d ln P relative to its mean)
            real(dp), intent(inout) :: cc(1 - MAX_DISCRETE_STATES:NBUF)
            real(dp) :: m
            m = 0d0
            do k = lo, hi
                m = m + b_P(k - b_base)*cc(k - lo + 1)
            end do
            do k = lo, hi
                cc(k - lo + 1) = cc(k - lo + 1) - m
            end do
        end subroutine centre
        subroutine dg_dtheta(z, d)
            ! dg/d ln S and dg/d ln N at charge z (Up at z, Down at z + 1 ~ n_e)
            real(dp), intent(in) :: z
            real(dp), intent(out) :: d(2)
            real(dp) :: ww, ph, ht, upz
            integer :: iz, mc
            ! CH4: the U index and photoemission of a charge gfun has just evaluated, from its cache
            do mc = 1, gm_used
                if (gm_Z(mc) == z) exit
            end do
            if (mc <= gm_used) then
                iz = gm_i(mc)
                ww = gm_w(mc)
                ph = gm_photo(mc)
            else
                call u_of(cell, z, iz, ww)
                call kernels(cell, iz, ww, ph, ht, .false.)
            end if
            upz = max(rate_up(cell, ph, ion_capture(cell, z), ds87_J(z, -1d0, cell%tau_e), hot(cell, rtg(cell%bin)%delta, iz, ww)), RTG_TINY)
            d(1) = ph/upz
            d(2) = (upz - ph)/upz - 1d0
        end subroutine dg_dtheta
        real(dp) function gwin(k)
            ! g increment of the window from charge k to k + 1 (CH4: the logs of each charge kept once computed)
            integer, intent(in) :: k
            integer :: kb
            kb = k - b_base
            if (.not. b_oku(kb)) then
                b_lu(kb) = log(max(b_up(kb), RTG_TINY))
                b_oku(kb) = .true.
            end if
            if (.not. b_okd(kb + 1)) then
                b_ld(kb + 1) = log(max(b_dn(kb + 1), RTG_TINY))
                b_okd(kb + 1) = .true.
            end if
            gwin = b_lu(kb) - b_ld(kb + 1)
        end function gwin
    end subroutine rtgroups_solve_bin

    logical function rtgroups_lg_fits(ii)
        ! LG5 needs its 5-charge window inside bin ii's charges (small grains under a low top group edge have fewer:
        ! WDB06rt solves those)
        integer, intent(in) :: ii
        rtgroups_lg_fits = nint(rtg(ii)%Zmax) - nint(rtg(ii)%Zmin) + 1 >= 5
    end function rtgroups_lg_fits

    subroutine rtgroups_solve_lg(ii, Np, egy, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg, Z_guess, dlnT, alpha_mode, r, &
                                 Dcl, dgauss, with_D, st, sens)
        ! rtg_lattice (charge_lg5_20261118): the lattice closure LG5 of bin ii's charge distribution, in place of
        ! rtgroups_solve_bin's root, width and window. The full rates of eval_int_k (with d/d ln T if dlnT > 0) at
        ! the 5 integer charges around the mode m of P(Z), the smallest charge with g(m) <= 0 (g(m - 1) > 0), 7 when
        ! the central width sigma_l = (-1/(g(m) - g(m - 1)))^1/2 is in [0.6, SIGMA_DISCRETE); m bracketed from Z_guess
        ! by steps 1, 2, 4, ... and bisection on the integers (the sign of g from Up(k) > Down(k + 1); the secant
        ! jump of a far guess takes the logarithms of two increments).
        !  - sigma_l < SIGMA_DISCRETE: P(Z) exact on the window, its tails from g continued linearly from the two
        !    increments at each edge (down to LG_EPS of the peak); Gamma, Lambda: the window's rates, continued
        !    linearly in Z on the tails; Dcl: the Coulomb factors of ISRF_DCHARGE over that P(Z); alpha (alpha_mode
        !    /= RTG_ALPHA_NONE) over it; d/d ln T from the cumulative d g / d ln T, continued the same way;
        !  - else (wide): the lattice distribution of g linear through g(m - 1), g(m), i.e. a Gaussian of mean
        !    Z* + 1/2 (Z* = m - g(m)/s, s = g(m) - g(m - 1)) and sigma^2 = -1/s, its <Z> and sigma corrected by a
        !    model of g over the width (wide_moments); Gamma, Lambda linear between the integers around the mean
        !    (WDB06rt's wide closure: the rates at the mean); alpha: the Gaussian
        !    estimate (recomb_gauss); dgauss = .true.: the Coulomb factors are the Gaussian ones (ratio 1);
        !  - either width: where the tail of P(Z) toward Z = 0 carries alpha or the Coulomb factors (tail_sums),
        !    those from it (and dgauss = .false.).
        ! No Coulomb-ratio walk, no recombination fit (dust_interface may still fit an important wide bin). Only for
        ! the bins with >= 5 charges (rtgroups_lg_fits); the uniform-background table, dust_charge_moments and
        ! rtg_debug_check still use rtgroups_solve_bin.
        ! sens (with st): the d/d ln S, d/d ln N of rtgroups_predict, and st anchored, as rtgroups_solve_bin (narrow:
        ! d ln P from the cumulative photo/Up, continued on the tails as the d/d ln T; wide: the central pair's
        ! Gaussian); an alpha from the tail is not predicted (st%atail). Z_guess outside [Zmin, Zmax - 1]: from the
        ! continuous root (find_root).
        implicit none
        type(CellState) :: cell
        integer, intent(in) :: ii, alpha_mode
        real(dp), intent(in) :: Np(:), egy(:), c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg, Z_guess, dlnT
        type(RTGResult), intent(out) :: r
        real(dp), intent(out) :: Dcl(ISRF_ND)
        logical, intent(out) :: dgauss
        logical, intent(in), optional :: with_D     ! the Coulomb factors (default .true.)
        type(RTGState), intent(inout), optional :: st   ! the warm state: anchored with sens
        logical, intent(in), optional :: sens
        integer, parameter :: LGT = 96                 ! longest tail
        real(dp), parameter :: LG_EPS = 1d-11          ! tails down to this fraction of the peak
        logical :: want_d, found, okb
        integer :: ntouch, touched(NBUF)
        integer :: klo, khi, kg, lo, hi, kk, st_, mid, m, k0, nw, jt, tm, n, jlo, jhi, k, q, jq, att
        real(dp) :: zg, gg(0:2*MAX_DISCRETE_STATES), dg(0:2*MAX_DISCRETE_STATES), sc, sl, slo, shi, dslo, dshi
        real(dp) :: lp(-LGT:2*MAX_DISCRETE_STATES+LGT), cc(-LGT:2*MAX_DISCRETE_STATES+LGT), pr(-LGT:2*MAX_DISCRETE_STATES+LGT)
        real(dp) :: pm, s, mu, m2, var, zmu, fr, gv, lv, dlv, x, C1, sq, q1, f, EA, arrive2, je, dje, gb, dgb, dsc
        real(dp) :: dmu, dvar, gp, lpr, mz, g0, g1, zr, rr_, er
        real(dp) :: qj(ISRF_ND)
        type(RTGState), save :: st0
        logical :: wD, want_a, used_t
        integer :: hw, j
        real(dp) :: lga(RTG_NRI), qa, gn_t(2)
        integer :: kn_t(2)
        logical :: want_s, used_w
        real(dp) :: cS(-LGT:2*MAX_DISCRETE_STATES+LGT), dgs, dgs1, dsls, dvS, sw, cb, dlj
        real(dp) :: zm_w, zs_w
        integer :: kb
        real(dp) :: gva(-LGT:2*MAX_DISCRETE_STATES+LGT), lva(-LGT:2*MAX_DISCRETE_STATES+LGT), dla(-LGT:2*MAX_DISCRETE_STATES+LGT), qk
        real(dp) :: Zs, sigma, pair(4)

        if (any(rtg(ii)%egy_used /= egy(1:rtg(ii)%nG))) call rtgroups_set_group_energies(ii, egy)
        call set_cell(cell, ii, Np, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg)
        want_d = dlnT > 0d0
        want_s = .false.
        used_w = .false.
        if (present(sens) .and. present(st)) want_s = sens
        r%alpha = 0d0
        r%Lambda_auto = 0d0
        r%dZmean = 0d0; r%dZsigma = 0d0; r%dGamma = 0d0; r%dLambda = 0d0
        Dcl = 1d0
        dgauss = .false.
        wD = .true.
        if (present(with_D)) wD = with_D
        ntouch = 0
        klo = nint(rtg(ii)%Zmin)
        khi = nint(rtg(ii)%Zmax)
        want_a = alpha_mode /= RTG_ALPHA_NONE
        nw = 7                                       ! the bracket's margins: room for the widest window
        zg = Z_guess
        do att = 1, 2
            if (.not. (zg >= rtg(ii)%Zmin .and. zg <= rtg(ii)%Zmax - 1d0)) then
                st0%valid = .false.
                call find_root(cell, zg, st0, Zs, sigma, pair)
                zg = Zs
            end if
            kg = min(max(floor(zg), klo), khi - 1)
            call clear_ev()
            b_base = kg - NBUF/2
            okb = .true.
            m = kg
            ! the bracket at once (the usual case of a good guess), else a secant jump towards the root
            if (pos(kg)) then
                if (kg + 1 >= khi) then
                    m = khi                      ! g > 0 up to the last charge: the mode at Zmax
                    exit
                else if (.not. pos(kg + 1)) then
                    m = kg + 1
                    exit
                end if
            end if
            if (kg + 1 < khi) then
                g0 = log(max(b_up(kg - b_base), RTG_TINY)) - log(max(b_dn(kg + 1 - b_base), RTG_TINY))
                call need(kg + 1)
                call need(kg + 2)
                g1 = log(max(b_up(kg + 1 - b_base), RTG_TINY)) - log(max(b_dn(kg + 2 - b_base), RTG_TINY))
                if (g1 < g0) then
                    zr = dble(kg) - g0/(g1 - g0)
                    zr = min(max(zr, dble(kg - NBUF/2 + nw + 4)), dble(kg + NBUF/2 - nw - 4))
                    kg = min(max(floor(zr), klo), khi - 1)
                end if
            end if
            if (pos(kg)) then
                lo = kg
                hi = khi
                found = .false.
                st_ = 1
                do
                    kk = min(kg + st_, khi - 1)
                    if (kk + 1 - b_base > NBUF - nw - 1) then
                        okb = .false.
                        exit
                    end if
                    if (.not. pos(kk)) then
                        hi = kk
                        found = .true.
                        exit
                    end if
                    lo = kk
                    if (kk == khi - 1) exit
                    st_ = 2*st_
                end do
                if (.not. okb) then
                    zg = -huge(1d0)
                    if (att == 1) cycle
                    exit
                end if
                if (.not. found) then
                    m = khi
                else
                    do while (hi - lo > 1)
                        mid = (lo + hi)/2
                        if (pos(mid)) then
                            lo = mid
                        else
                            hi = mid
                        end if
                    end do
                    m = hi
                end if
            else
                hi = kg
                lo = klo
                found = .false.
                st_ = 1
                do
                    kk = max(kg - st_, klo)
                    if (kk - b_base < nw + 1) then
                        okb = .false.
                        exit
                    end if
                    if (pos(kk)) then
                        lo = kk
                        found = .true.
                        exit
                    end if
                    hi = kk
                    if (kk == klo) exit
                    st_ = 2*st_
                end do
                if (.not. okb) then
                    zg = -huge(1d0)
                    if (att == 1) cycle
                    exit
                end if
                if (.not. found) then
                    m = klo
                else
                    do while (hi - lo > 1)
                        mid = (lo + hi)/2
                        if (pos(mid)) then
                            lo = mid
                        else
                            hi = mid
                        end if
                    end do
                    m = hi
                end if
            end if
            exit
        end do
        ! the window k0 .. k0 + nw - 1 and its g increments (and d/d ln T): 5 charges, 7 when 0.6 <= sigma_l < 3
        hw = 2
        do
            nw = 2*hw + 1
            k0 = min(max(m - hw, klo), khi - nw + 1)
            do jt = 0, nw - 1
                call need(k0 + jt)
            end do
            do jt = 0, nw - 2
                k = k0 + jt - b_base
                gg(jt) = log(max(b_up(k), RTG_TINY)) - log(max(b_dn(k + 1), RTG_TINY))
                if (want_d) dg(jt) = b_dup(k)/max(b_up(k), RTG_TINY) - b_ddn(k + 1)/max(b_dn(k + 1), RTG_TINY)
            end do
            tm = min(max(m - k0, 1), nw - 2)
            sc = gg(tm) - gg(tm - 1)
            if (.not. (sc < 0d0)) sc = -1d-6
            sl = sqrt(-1d0/sc)
            if (hw == 2 .and. sl >= 0.6d0 .and. sl < SIGMA_DISCRETE .and. khi - klo + 1 >= 7) then
                hw = 3
                cycle
            end if
            exit
        end do
        r%discrete = sl < SIGMA_DISCRETE
        if (.not. r%discrete) then
            ! wide: the Gaussian of the central slope, the rates at its mean
            gb = gg(tm)
            mz = dble(k0 + tm)
            mu = 0.5d0 - gb/sc
            var = -1d0/sc
            r%Zmean = mz + mu
            r%Zsigma = sqrt(var)
            r%Zstar = r%Zmean - 0.5d0
            ! <Z> and sigma of a model of g over the width (wide_moments); Z* stays the Gaussian's
            zm_w = r%Zmean
            zs_w = r%Zsigma
            used_w = .false.
            if (rtg_wide_moments) call wide_moments(cell, k0 + tm, gg(tm - 1), gb, sl, zm_w, zs_w, used_w, kn_t, gn_t)
            if (used_w) then
                r%Zmean = zm_w
                r%Zsigma = zs_w
            end if
            ! within the bin's charges (the mode at Zmin or Zmax: the Gaussian's mean is not bounded)
            r%Zmean = min(max(r%Zmean, rtg(ii)%Zmin), rtg(ii)%Zmax)
            r%Zstar = min(max(r%Zstar, rtg(ii)%Zmin), rtg(ii)%Zmax - 1d0)
            jt = min(max(floor(r%Zmean) - k0, 0), nw - 2)
            fr = r%Zmean - dble(k0 + jt)
            k = k0 + jt - b_base
            r%Gamma = max((1d0 - fr)*b_gam(k) + fr*b_gam(k + 1), 0d0)
            r%Lambda = (1d0 - fr)*b_lam(k) + fr*b_lam(k + 1)
            if (want_d) then
                dgb = dg(tm)
                dsc = dg(tm) - dg(tm - 1)
                dmu = -dgb/sc + gb*dsc/(sc*sc)
                dvar = dsc/(sc*sc)
                r%dZmean = dmu
                r%dZsigma = 0.5d0*dvar/sqrt(var)
                r%dGamma = (b_gam(k + 1) - b_gam(k))*dmu
                r%dLambda = (b_lam(k + 1) - b_lam(k))*dmu + (1d0 - fr)*b_dlam(k) + fr*b_dlam(k + 1)
            end if
            if (want_s) then
                ! the mean -g(m)/s + 1/2 moves with dg/d ln S = photo/Up at m-1, m (Down ~ n_e: dg/d ln N = -that)
                kb = k0 + tm - b_base
                dgs = b_ph(kb)/max(b_up(kb), RTG_TINY)
                dgs1 = b_ph(kb - 1)/max(b_up(kb - 1), RTG_TINY)
                r%dZmean_S = -dgs/sc + gb*(dgs - dgs1)/(sc*sc)
                r%dZmean_N = -r%dZmean_S
                r%dZsigma_S = 0.5d0*((dgs - dgs1)/(sc*sc))/sqrt(var)
                r%dZsigma_N = -r%dZsigma_S
                r%dGamma_S = (b_gam(k + 1) - b_gam(k))*r%dZmean_S + r%Gamma
                r%dGamma_N = (b_gam(k + 1) - b_gam(k))*r%dZmean_N
                r%dLambda_S = (b_lam(k + 1) - b_lam(k))*r%dZmean_S
                r%dLambda_N = (b_lam(k + 1) - b_lam(k))*r%dZmean_N + r%Lambda
            end if
            dgauss = .true.
            call lg_tail()
            if (used_t .and. wD) dgauss = .false.
            if (want_a .and. .not. used_t) then
                call recomb_gauss(cell, r%Zstar, r%Zsigma, lga)
                r%alpha = exp(lga)
            end if
            if (want_s) then
                if (want_a .and. .not. used_t) st%alg = lga
                call lg_anchor()
            end if
            call clear_ev()
            return
        end if
        ! narrow: P exact on the window, tails from the edge increments
        slo = sc
        shi = sc
        if (nw >= 4) then
            slo = gg(1) - gg(0)
            shi = gg(nw - 2) - gg(nw - 3)
            if (.not. (slo < 0d0)) slo = sc
            if (.not. (shi < 0d0)) shi = sc
        end if
        dslo = 0d0
        dshi = 0d0
        if (want_d .and. nw >= 4) then
            dslo = dg(1) - dg(0)
            dshi = dg(nw - 2) - dg(nw - 3)
        else if (want_d) then
            dslo = dg(1) - dg(0)
            dshi = dslo
        end if
        ! P on the window from the g increments (relative to its maximum), then the tails by their
        ! geometric factors exp(g_edge + s_edge n); cc: the cumulative d g / d ln T
        lp(0) = 0d0
        cc(0) = 0d0
        do jt = 0, nw - 2
            lp(jt + 1) = lp(jt) + gg(jt)
            if (want_d) cc(jt + 1) = cc(jt) + dg(jt)
        end do
        pm = maxval(lp(0:nw - 1))
        do jt = 0, nw - 1
            pr(jt) = exp(lp(jt) - pm)
        end do
        pm = 1d0
        jhi = nw - 1
        if (k0 + jhi < khi) then
            rr_ = exp(gg(nw - 2) + shi)
            er = exp(shi)
            do n = 1, LGT
                if (k0 + jhi + 1 > khi) exit
                if (pr(jhi) < LG_EPS .and. rr_ < 1d0) exit
                pr(jhi + 1) = pr(jhi)*rr_
                if (want_d) cc(jhi + 1) = cc(jhi) + dg(nw - 2) + dshi*dble(n)
                jhi = jhi + 1
                pm = max(pm, pr(jhi))
                rr_ = rr_*er
            end do
        end if
        jlo = 0
        if (k0 > klo) then
            rr_ = exp(-gg(0) + slo)
            er = exp(slo)
            do n = 1, LGT
                if (k0 + jlo - 1 < klo) exit
                if (pr(jlo) < LG_EPS .and. rr_ < 1d0) exit
                pr(jlo - 1) = pr(jlo)*rr_
                if (want_d) cc(jlo - 1) = cc(jlo) - (dg(0) - dslo*dble(n))
                jlo = jlo - 1
                pm = max(pm, pr(jlo))
                rr_ = rr_*er
            end do
        end if
        s = sum(pr(jlo:jhi))
        pr(jlo:jhi) = pr(jlo:jhi)/s
        mu = 0d0
        m2 = 0d0
        r%Gamma = 0d0
        r%Lambda = 0d0
        do jt = jlo, jhi
            x = dble(k0 + jt)
            mu = mu + pr(jt)*x
            m2 = m2 + pr(jt)*x*x
            call rates_at(jt, gva(jt), lva(jt), dla(jt))
            r%Gamma = r%Gamma + pr(jt)*gva(jt)
            r%Lambda = r%Lambda + pr(jt)*lva(jt)
        end do
        r%Zmean = mu
        r%Zsigma = sqrt(max(m2 - mu*mu, 0d0))
        ! Z*: the root of g interpolated between the integers of the window (as root_on_window)
        r%Zstar = dble(k0 + tm) + gg(tm - 1)/(gg(tm - 1) - gg(tm)) - 1d0
        r%Zstar = min(max(r%Zstar, rtg(ii)%Zmin), rtg(ii)%Zmax - 1d0)     ! as WDB06rt's root
        if (k0 + jlo == klo) then
            EA = electron_affinity(ii, rtg(ii)%Zmin)
            arrive2 = RTG_PI*rtg(ii)%a**2*cell%ne*cell%ve
            je = ds87_J(rtg(ii)%Zmin, -1d0, cell%tau_e, dje)
            r%Lambda_auto = pr(jlo)*arrive2*je*EA*RTG_EV2ERG
        end if
        ! the Coulomb factors over this P(Z) (repulsive terms by powers of exp(-C1))
        C1 = RTG_ESTATC**2/(RTG_KB*T*rtg(ii)%a)
        sq = sqrt(RTG_PI*C1/2d0)
        if (wD) then
            ! impactor charges -1, 1, 2, 3 (ISRF_DCHARGE): attractive 1 + |k j| C1, neutral 1 + |j| sq, repulsive
            ! exp(-|k j| C1) = qk^|j| with qk = exp(-|k| C1) by running products away from k = 0
            q1 = 0d0
            if (C1 < 745d0) q1 = exp(-C1)
            Dcl = 0d0
            qk = 1d0
            do jt = max(jlo, -k0 + 1), jhi                ! k > 0
                k = k0 + jt
                if (jt == max(jlo, -k0 + 1)) then
                    qk = q1**k
                else
                    qk = qk*q1
                end if
                Dcl(1) = Dcl(1) + pr(jt)*(1d0 + dble(k)*C1)
                Dcl(2) = Dcl(2) + pr(jt)*qk
                Dcl(3) = Dcl(3) + pr(jt)*qk*qk
                Dcl(4) = Dcl(4) + pr(jt)*qk*qk*qk
            end do
            do jt = min(jhi, -k0 - 1), jlo, -1            ! k < 0
                k = k0 + jt
                if (jt == min(jhi, -k0 - 1)) then
                    qk = q1**(-k)
                else
                    qk = qk*q1
                end if
                Dcl(1) = Dcl(1) + pr(jt)*qk
                Dcl(2) = Dcl(2) + pr(jt)*(1d0 - dble(k)*C1)
                Dcl(3) = Dcl(3) + pr(jt)*(1d0 - 2d0*dble(k)*C1)
                Dcl(4) = Dcl(4) + pr(jt)*(1d0 - 3d0*dble(k)*C1)
            end do
            if (jlo <= -k0 .and. -k0 <= jhi) then          ! k = 0
                Dcl(1) = Dcl(1) + pr(-k0)*(1d0 + sq)
                Dcl(2) = Dcl(2) + pr(-k0)*(1d0 + sq)
                Dcl(3) = Dcl(3) + pr(-k0)*(1d0 + 2d0*sq)
                Dcl(4) = Dcl(4) + pr(-k0)*(1d0 + 3d0*sq)
            end if
        end if
        ! grain-assisted recombination over this P(Z) (case-A thresholds; b_A on the window)
        if (want_a) then
            do jt = jlo, jhi
                x = dble(k0 + jt)
                if (jt >= 0 .and. jt <= nw - 1) then
                    qa = b_A(k0 + jt - b_base)
                else
                    qa = cell%geoA*ds87_J_int(cell, x, abs(k0 + jt), 1d0, cell%tau_ion(1))
                end if
                do j = 1, RTG_NRI
                    if (x <= rtg(ii)%Zth(j)) r%alpha(j) = r%alpha(j) + pr(jt)*qa
                end do
            end do
            r%alpha = r%alpha/sqrt(RI_MASS)
        end if
        call lg_tail()
        if (want_d) then
            s = 0d0
            do jt = jlo, jhi
                s = s + pr(jt)*cc(jt)
            end do
            cc(jlo:jhi) = cc(jlo:jhi) - s
            dvar = 0d0
            do jt = jlo, jhi
                x = dble(k0 + jt)
                r%dZmean = r%dZmean + pr(jt)*cc(jt)*x
                dvar = dvar + pr(jt)*cc(jt)*x*x
                r%dGamma = r%dGamma + pr(jt)*cc(jt)*gva(jt)
                r%dLambda = r%dLambda + pr(jt)*(cc(jt)*lva(jt) + dla(jt))
            end do
            if (r%Lambda_auto /= 0d0) r%dLambda = r%dLambda + r%Lambda_auto*(cc(jlo) + 0.5d0 + dje)
            dvar = dvar - 2d0*r%Zmean*r%dZmean
            if (r%Zsigma > 0d0) r%dZsigma = 0.5d0*dvar/r%Zsigma
        end if
        if (want_s) then
            ! d ln P / d ln S: the cumulative dg/d ln S = photo/Up of the window, continued on the tails as the
            ! d/d ln T (d ln P / d ln N = minus that: Down ~ n_e)
            cS(0) = 0d0
            do jt = 0, nw - 2
                kb = k0 + jt - b_base
                cS(jt + 1) = cS(jt) + b_ph(kb)/max(b_up(kb), RTG_TINY)
            end do
            dgs = b_ph(k0 + nw - 2 - b_base)/max(b_up(k0 + nw - 2 - b_base), RTG_TINY)
            dgs1 = b_ph(k0 + nw - 3 - b_base)/max(b_up(k0 + nw - 3 - b_base), RTG_TINY)
            dsls = dgs - dgs1
            do jt = nw, jhi
                cS(jt) = cS(jt - 1) + dgs + dsls*dble(jt - nw + 1)
            end do
            dgs = b_ph(k0 - b_base)/max(b_up(k0 - b_base), RTG_TINY)
            dgs1 = b_ph(k0 + 1 - b_base)/max(b_up(k0 + 1 - b_base), RTG_TINY)
            dsls = dgs1 - dgs
            do jt = -1, jlo, -1
                cS(jt) = cS(jt + 1) - (dgs - dsls*dble(-jt))
            end do
            s = 0d0
            do jt = jlo, jhi
                s = s + pr(jt)*cS(jt)
            end do
            cS(jlo:jhi) = cS(jlo:jhi) - s
            r%dZmean_S = 0d0
            dvS = 0d0
            r%dGamma_S = 0d0
            r%dLambda_S = 0d0
            do jt = jlo, jhi
                x = dble(k0 + jt)
                r%dZmean_S = r%dZmean_S + pr(jt)*cS(jt)*x
                dvS = dvS + pr(jt)*cS(jt)*x*x
                r%dGamma_S = r%dGamma_S + pr(jt)*cS(jt)*gva(jt)
                r%dLambda_S = r%dLambda_S + pr(jt)*cS(jt)*lva(jt)
            end do
            dvS = dvS - 2d0*r%Zmean*r%dZmean_S
            r%dZmean_N = -r%dZmean_S
            r%dZsigma_S = 0d0
            if (r%Zsigma > 0d0) r%dZsigma_S = 0.5d0*dvS/r%Zsigma
            r%dZsigma_N = -r%dZsigma_S
            r%dGamma_N = -r%dGamma_S
            r%dGamma_S = r%dGamma_S + r%Gamma
            r%dLambda_N = -r%dLambda_S + r%Lambda
            if (r%Lambda_auto /= 0d0) then
                r%dLambda_S = r%dLambda_S + r%Lambda_auto*cS(jlo)
                r%dLambda_N = r%dLambda_N + r%Lambda_auto*(1d0 - cS(jlo))
            end if
            ! d ln alpha_i / d ln S, N, T over P(Z) A(Z) at or below Zth_i (A ~ T^1/2 J~(Z, 1))
            st%adla = 0d0
            if (want_a .and. want_d) then
                do j = 1, RTG_NRI
                    sw = 0d0
                    do jt = jlo, jhi
                        x = dble(k0 + jt)
                        if (x > rtg(ii)%Zth(j)) cycle
                        if (jt >= 0 .and. jt <= nw - 1) then
                            qa = b_A(k0 + jt - b_base)
                            dlj = b_dA(k0 + jt - b_base)
                        else
                            qa = cell%geoA*ds87_J_int(cell, x, abs(k0 + jt), 1d0, cell%tau_ion(1), dlj)
                            dlj = 0.5d0 + dlj
                        end if
                        cb = pr(jt)*qa
                        sw = sw + cb
                        st%adla(j, 1) = st%adla(j, 1) + cb*cS(jt)
                        st%adla(j, 2) = st%adla(j, 2) - cb*cS(jt)
                        st%adla(j, 3) = st%adla(j, 3) + cb*(cc(jt) + dlj)
                    end do
                    if (sw > 0d0) st%adla(j, :) = st%adla(j, :)/sw
                end do
            end if
            call lg_anchor()
        end if
        call clear_ev()
    contains
        subroutine lg_anchor()
            ! st anchored at this solve, as rtgroups_solve_bin (rtgroups_predict)
            call anchor_kernels(cell, r%Zstar, st)
            st%anchored = .true.
            st%aT = T
            st%ane = ne
            st%anion = (/n_Hp, n_Hep, n_Hepp/)
            st%acred = c_red
            st%aG0 = G0_bg
            st%aNp = 0d0
            st%aNp(1:rtg(ii)%nG) = Np(1:rtg(ii)%nG)
            st%ar = r
            st%atail = used_t .and. want_a
        end subroutine lg_anchor
        subroutine lg_tail()
            ! alpha and the Coulomb factors from the tail of P(Z) toward Z = 0 where it carries them (tail_sums)
            integer :: kwt(2*MAX_DISCRETE_STATES), q2
            real(dp) :: at(RTG_NRI), Dt(ISRF_ND)
            do q2 = 0, nw - 2
                kwt(q2 + 1) = k0 + q2
            end do
            at = r%alpha
            Dt = Dcl
            if (.not. r%discrete .and. used_w) then
                call tail_sums(cell, m, sl, nw - 1, kwt(1:nw - 1), gg(0:nw - 2), r%Zmean, want_a, wD, used_t, &
                               at, Dt, kn_t, gn_t)
            else
                call tail_sums(cell, m, sl, nw - 1, kwt(1:nw - 1), gg(0:nw - 2), r%Zmean, want_a, wD, used_t, &
                               at, Dt)
            end if
            if (used_t) then
                if (want_a) r%alpha = at
                if (wD) Dcl = Dt
            end if
        end subroutine lg_tail
        subroutine need(kq)
            integer, intent(in) :: kq
            if (.not. lg_ev(kq - b_base)) then
                call eval_int_k(cell, kq, want_d)
                lg_ev(kq - b_base) = .true.
                ntouch = ntouch + 1
                touched(ntouch) = kq - b_base
            end if
        end subroutine need
        subroutine clear_ev()
            integer :: iq
            do iq = 1, ntouch
                lg_ev(touched(iq)) = .false.
            end do
            ntouch = 0
        end subroutine clear_ev
        logical function pos(kq)
            ! g(kq) > 0, i.e. Up(kq) > Down(kq + 1) (both floored as in gwin)
            integer, intent(in) :: kq
            call need(kq)
            call need(kq + 1)
            pos = max(b_up(kq - b_base), RTG_TINY) > max(b_dn(kq + 1 - b_base), RTG_TINY)
        end function pos
        subroutine rates_at(tq, gq, lq, dlq)
            ! Gamma, Lambda (and d Lambda / d ln T) of window index tq, continued linearly beyond the window
            integer, intent(in) :: tq
            real(dp), intent(out) :: gq, lq, dlq
            integer :: kb
            real(dp) :: xx
            dlq = 0d0
            if (tq < 0) then
                kb = k0 - b_base
                xx = dble(tq)
                gq = max(b_gam(kb) + (b_gam(kb + 1) - b_gam(kb))*xx, 0d0)
                lq = b_lam(kb) + (b_lam(kb + 1) - b_lam(kb))*xx
                if (want_d) dlq = b_dlam(kb) + (b_dlam(kb + 1) - b_dlam(kb))*xx
            else if (tq > nw - 1) then
                kb = k0 + nw - 1 - b_base
                xx = dble(tq - (nw - 1))
                gq = max(b_gam(kb) + (b_gam(kb) - b_gam(kb - 1))*xx, 0d0)
                lq = b_lam(kb) + (b_lam(kb) - b_lam(kb - 1))*xx
                if (want_d) dlq = b_dlam(kb) + (b_dlam(kb) - b_dlam(kb - 1))*xx
            else
                kb = k0 + tq - b_base
                gq = b_gam(kb)
                lq = b_lam(kb)
                if (want_d) dlq = b_dlam(kb)
            end if
        end subroutine rates_at
    end subroutine rtgroups_solve_lg

    subroutine rtgroups_refine_alpha(ii, Np, egy, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg, r)
        ! The fitted recombination of a wide P(Z) (r from rtgroups_solve_bin of the same cell),
        ! for the bins dust_interface finds important (pyCALIMA refine_recombination)
        implicit none
        type(CellState) :: cell
        integer, intent(in) :: ii
        real(dp), intent(in) :: Np(:), egy(:), c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg
        type(RTGResult), intent(inout) :: r
        if (any(rtg(ii)%egy_used /= egy(1:rtg(ii)%nG))) call rtgroups_set_group_energies(ii, egy)
        call set_cell(cell, ii, Np, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg)
        call recomb_fit(cell, r%Zstar, r%Zsigma, r%alpha)
    end subroutine rtgroups_refine_alpha


    subroutine rtgroups_uniform_lookup(ii, G0, T, ne, Zmean, Zsigma, Gamma, Lambda)
        ! Cells without local RT photons: bilinear lookup in (log T, log ne) of
        ! the full solve at uniform background G0 (ions: H+ with n = ne); Lambda
        ! includes autoionisation. The table is (re)built when G0 changes.
        implicit none
        integer, intent(in) :: ii
        real(dp), intent(in) :: G0, T, ne
        real(dp), intent(out) :: Zmean, Zsigma, Gamma, Lambda
        real(dp), allocatable :: Np0(:), egy0(:)
        real(dp) :: x, y, fx, fy, u, v, ne_n, dlt, dlne, c(4)
        integer :: i, j
        type(RTGState) :: st0
        type(RTGResult) :: r0

        dlt = (UNI_LT1 - UNI_LT0) / dble(NUNI_T - 1)
        dlne = (UNI_LNE1 - UNI_LNE0) / dble(NUNI_NE - 1)
        if (rtg(ii)%G0_uni /= G0 .or. .not. allocated(rtg(ii)%uni)) then
            ! a rebuild costs NUNI_T x NUNI_NE full solves: dust_debug says when the background changes
            if (dust_debug .and. allocated(rtg(ii)%uni)) write(*,'(A,I2,A,ES10.3,A,ES10.3)') &
                ' WDB06rt: uniform-background table of bin ', ii, ' rebuilt, G0 ', rtg(ii)%G0_uni, ' -> ', G0
            if (.not. allocated(rtg(ii)%uni)) allocate(rtg(ii)%uni(4,NUNI_T,NUNI_NE))
            allocate(Np0(rtg(ii)%nG), egy0(rtg(ii)%nG))
            Np0 = 0d0
            egy0 = rtg(ii)%egy_used
            do i = 1, NUNI_T
                do j = 1, NUNI_NE
                    ne_n = 10d0**(UNI_LNE0 + dble(j - 1)*dlne)
                    st0%valid = .false.
                    call rtgroups_solve_bin(ii, Np0, egy0, 0d0, 10d0**(UNI_LT0 + dble(i - 1)*dlt), ne_n, &
                                            ne_n, 0d0, 0d0, G0, -huge(1d0), st0, 0d0, RTG_ALPHA_NONE, r0)
                    rtg(ii)%uni(:,i,j) = (/ r0%Zmean, r0%Zsigma, r0%Gamma, r0%Lambda + r0%Lambda_auto /)
                end do
            end do
            deallocate(Np0, egy0)
            rtg(ii)%G0_uni = G0
        end if
        x = min(max(log10(T), UNI_LT0), UNI_LT1)
        y = min(max(log10(max(ne, RTG_TINY)), UNI_LNE0), UNI_LNE1)
        fx = (x - UNI_LT0) / dlt
        fy = (y - UNI_LNE0) / dlne
        i = min(int(fx), NUNI_T - 2)
        j = min(int(fy), NUNI_NE - 2)
        u = fx - dble(i)
        v = fy - dble(j)
        i = i + 1
        j = j + 1
        c = bilinear(rtg(ii)%uni(:,i,j), rtg(ii)%uni(:,i+1,j), rtg(ii)%uni(:,i,j+1), rtg(ii)%uni(:,i+1,j+1), u, v)
        Zmean = c(1)
        Zsigma = c(2)
        Gamma = c(3)
        Lambda = c(4)
    end subroutine rtgroups_uniform_lookup

    subroutine rtgroups_coulomb_ratio(ii, Np, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg, Zstar, Zsigma, Zmean, ratio)
        ! The correction of the Gaussian Coulomb focusing factors of a narrow P(Z) of bin ii: D_j over
        ! this cell's exact P(Z), on every charge within 8 sigma + 10 of Zstar and from -3 to +3 (the
        ! tail at the opposite sign sets D_j of small grains in cold gas) down to 1e-300 of its
        ! maximum, over D_j of the Gaussian of Zmean and Zsigma (compute_Coulomb_focusing_ions), for
        ! the impactor charges ISRF_DCHARGE. 1 where that range does not fit in the window buffers.
        ! P(Z) is summed in ln (pyCALIMA charging_isrf_tables.full_distribution): across the tail of
        ! a small grain in cold gas one step of P can exceed the range of a real.
        use constants, only: pi, e2instatC, kB
        implicit none
        type(CellState) :: cell
        integer, intent(in) :: ii
        real(dp), intent(in) :: Np(:), c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg, Zstar, Zsigma, Zmean
        real(dp), dimension(ISRF_ND), intent(out) :: ratio
        real(dp), parameter :: LN_CUT = -690.7755278982137d0      ! ln 1e-300
        real(dp) :: pmax, C1, b0, g, s, Dg(-1:3), Dx(ISRF_ND)
        integer :: lo, hi, k, m, j

        ratio = 1d0
        lo = max(nint(rtg(ii)%Zmin), min(floor(Zstar - 8d0*max(Zsigma, 0.5d0) - 10d0), -3))
        hi = min(nint(rtg(ii)%Zmax), max(ceiling(Zstar + 8d0*max(Zsigma, 0.5d0) + 10d0), 3))
        if (hi - lo + 3 > NBUF) return
        call set_cell(cell, ii, Np, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg)
        b_base = lo - 2
        do k = lo, hi
            call eval_int_k(cell, k, .false., rates_only=.true.)   ! P(Z) needs Up and Down only
        end do
        b_P(lo - b_base) = 0d0
        do k = lo - b_base, hi - b_base - 1
            b_P(k+1) = b_P(k) + log(max(b_up(k), RTG_TINY)) - log(max(b_dn(k+1), RTG_TINY))
        end do
        pmax = maxval(b_P(lo - b_base:hi - b_base))
        C1 = e2instatC / (kB * T * dustbins_props(ii)%asize_cm)
        s = 0d0
        Dx = 0d0
        do k = lo, hi
            g = b_P(k - b_base) - pmax
            if (g <= LN_CUT) cycle
            g = exp(g)
            s = s + g
            do m = 1, ISRF_ND
                j = ISRF_DCHARGE(m)
                if (k == 0) then
                    b0 = 1d0 + dble(abs(j)) * sqrt(pi * C1 / 2d0)
                    Dx(m) = Dx(m) + g * b0
                else if (k * j > 0) then
                    if (-dble(k * j) * C1 <= -745d0) then
                        ! at the clamp: exp(max(-k j C1, -745d0)) = exp(-745d0), the same run-time call once
                        if (exp_m745 < 0d0) exp_m745 = exp(max(-dble(k * j) * C1, -745d0))
                        Dx(m) = Dx(m) + g * exp_m745
                    else
                        Dx(m) = Dx(m) + g * exp(-dble(k * j) * C1)
                    end if
                else
                    Dx(m) = Dx(m) + g * (1d0 - dble(k * j) * C1)
                end if
            end do
        end do
        Dg = 1d0
        call compute_Coulomb_focusing_ions(ii, T, Zmean, Zsigma, 3, Dg)
        do m = 1, ISRF_ND
            ratio(m) = (Dx(m) / s) / Dg(ISRF_DCHARGE(m))
        end do
    end subroutine rtgroups_coulomb_ratio

    ! ------------------------------------------------- charge outside the cooling step
    integer(kind=8) function rtgroups_table_bytes()
        ! bytes of this rank's WDB06rt and WDB06isrf tables and work arrays (the memory report);
        ! the uniform-background table of a bin is built on first use and counted as if it were
        use dust_utils, only: alloc_bytes
        use node_shared, only: node_reader
        implicit none
        integer :: ii
        integer(kind=8) :: b
        b = alloc_bytes(f_Zn) + alloc_bytes(f_lnP) + alloc_bytes(f_lnA) &
          + alloc_bytes(f_v) + alloc_bytes(f_ps) + alloc_bytes(f_row)
        ! isrf_q: in node-shared memory with shared_tables, counted on the rank that holds it
        if (associated(isrf_q) .and. node_reader()) b = b + size(isrf_q, kind=8) * 8
        if (allocated(rtg)) then
            do ii = 1, size(rtg)
                associate (t => rtg(ii))
                    ! K, H and the hot-electron tables: node-shared with shared_tables, counted on the rank that holds them
                    if (associated(t%K) .and. node_reader()) b = b + 8 * (size(t%K, kind=8) + size(t%H, kind=8) &
                          + size(t%delta, kind=8) + size(t%Ptr, kind=8) + size(t%fcool, kind=8) + size(t%Ebar, kind=8))
                    b = b + alloc_bytes(t%L0) + alloc_bytes(t%L1) + alloc_bytes(t%U) + alloc_bytes(t%lTs) &
                          + alloc_bytes(t%egy) + alloc_bytes(t%lTh) &
                          + alloc_bytes(t%KgT) + alloc_bytes(t%HgT) + alloc_bytes(t%mKT) + alloc_bytes(t%mHT) &
                          + alloc_bytes(t%egy_used) + alloc_bytes(t%Kbg) + alloc_bytes(t%Hbg) + alloc_bytes(t%mKb) &
                          + alloc_bytes(t%mHb) + alloc_bytes(t%edge0) + alloc_bytes(t%edge1) + alloc_bytes(t%iuz) &
                          + alloc_bytes(t%wuz)
                    if (t%nU > 0) b = b + 8_8 * 4 * NUNI_T * NUNI_NE   ! uni(4, NUNI_T, NUNI_NE)
                end associate
            end do
        end if
        rtgroups_table_bytes = b
    end function rtgroups_table_bytes

    subroutine dust_charge_moments(ii, Np, egy, c_red, G0_bg, G0, T, ne, n_Hp, n_Hep, n_Hepp, Zmean, Zsigma, &
                                   lnL1, coul)
        ! <Z> and sigma_Z of dust bin ii from charging_model, for callers outside the RTZ
        ! cooling step (the Coulomb drag): the same models as compute_dust_precool, but
        ! stateless. WDB06rt: a cold per-group solve (no recombination, no T derivatives), or
        ! the uniform-background table without local photons; otherwise the uniform-ISRF
        ! tables (or the analytic fit) of dust_charging. Np: photon densities
        ! per group [cm^-3]; egy [eV]; c_red [cm/s]; G0_bg: UV background [Habing]; G0:
        ! background plus the local 5.6-13.6 eV groups [Habing] (the dust_charging models only).
        ! With lnL1 = ln Lambda of Z = 1, also coul = <Z^2 ln+(Lambda_1/|Z|)> over P(Z), the
        ! Draine & Salpeter (1979) Coulomb term in units of phi(Z=1)^2: on the exact P(Z) for
        ! WDB06rt (the solve's window if discrete, else one evaluated around Z* while it fits
        ! MAX_DISCRETE_STATES), else on a Gaussian of the model's <Z> and sigma_Z. coul needs lnL1.
#ifdef RT
        use rt_parameters, only: smallNp
#endif
        implicit none
        type(CellState) :: cell
        integer, intent(in) :: ii
        real(dp), intent(in) :: Np(:), egy(:), c_red, G0_bg, G0, T, ne, n_Hp, n_Hep, n_Hepp
        real(dp), intent(out) :: Zmean
        real(dp), intent(out), optional :: Zsigma
        real(dp), intent(in), optional :: lnL1
        real(dp), intent(out), optional :: coul
        real(dp) :: Gamma, Lambda, Zsig, Dj(ISRF_ND)
        integer :: lo, hi, half, Zc
        logical :: exact
        type(RTGState) :: st
        type(RTGResult) :: r
#ifndef RT
        ! rt_parameters' floor; without RT, WDB06rt is rejected by check_params_dust
        real(dp), parameter :: smallNp = 1d-30
#endif
        exact = .false.
        if (trim(charging_model) == 'WDB06rt') then
            if (all(Np <= smallNp)) then
                call rtgroups_uniform_lookup(ii, G0_bg, T, ne, Zmean, Zsig, Gamma, Lambda)
            else
                call rtgroups_solve_bin(ii, Np, egy, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg, -huge(1d0), &
                                        st, 0d0, RTG_ALPHA_NONE, r)
                Zmean = r%Zmean
                Zsig = r%Zsigma
                if (present(coul)) then
                    if (r%discrete) then
                        lo = nint(st%wlo)
                        hi = nint(st%whi)
                        exact = .true.
                    else if (2*ceiling(5d0*r%Zsigma) + 1 <= MAX_DISCRETE_STATES) then
                        ! the solve's cell state, for the window around Z*
                        call set_cell(cell, ii, Np, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg)
                        half = ceiling(3d0*r%Zsigma)
                        Zc = floor(r%Zstar + 0.5d0)
                        call window(cell, max(rtg(ii)%Zmin, dble(Zc - half)), min(rtg(ii)%Zmax, dble(Zc + half)), &
                                    .false., lo, hi)
                        exact = hi - lo + 1 < MAX_DISCRETE_STATES     ! else truncated: the Gaussian
                    end if
                    if (exact) coul = coul_window(lo, hi, lnL1)
                end if
            end if
        else
            call isrf_lookup(ii, G0, T, ne, Zmean, Zsig, Gamma, Lambda, Dj)
        end if
        if (present(coul) .and. .not. exact) coul = coul_gauss(Zmean, Zsig, lnL1)
        if (present(Zsigma)) Zsigma = Zsig
    end subroutine dust_charge_moments

    real(dp) function coul_term(Z, lnL1)
        ! Z^2 ln+(Lambda_1/|Z|): the Draine & Salpeter (1979) Coulomb term of charge Z, in units of phi(Z=1)^2
        implicit none
        real(dp), intent(in) :: Z, lnL1
        coul_term = 0d0
        if (Z /= 0d0) coul_term = Z**2*max(lnL1 - log(abs(Z)), 0d0)
    end function coul_term

    real(dp) function coul_window(lo, hi, lnL1)
        ! coul_term over the exact P(Z) of the window lo..hi
        implicit none
        integer, intent(in) :: lo, hi
        real(dp), intent(in) :: lnL1
        integer :: k
        coul_window = 0d0
        do k = lo, hi
            coul_window = coul_window + b_P(k - b_base)*coul_term(dble(k), lnL1)
        end do
    end function coul_window

    real(dp) function coul_gauss(mu, sig, lnL1)
        ! coul_term over a Gaussian P(Z) of mean mu and width sig: 10-point Gauss-Hermite
        implicit none
        real(dp), intent(in) :: mu, sig, lnL1
        real(dp), parameter :: X(5) = (/0.3429013272237046d0, 1.0366108297895137d0, 1.7566836492998818d0, &
                                        2.5327316742327897d0, 3.4361591188377376d0/)
        real(dp), parameter :: W(5) = (/0.6108626337353258d0, 0.2401386110823147d0, 3.387439445548106d-2, &
                                        1.3436457467812327d-3, 7.640432855232621d-6/)
        integer :: k
        coul_gauss = 0d0
        do k = 1, 5
            coul_gauss = coul_gauss + W(k)*(coul_term(mu + sqrt(2d0)*sig*X(k), lnL1) &
                                          + coul_term(mu - sqrt(2d0)*sig*X(k), lnL1))
        end do
        coul_gauss = coul_gauss/sqrt(RTG_PI)
    end function coul_gauss

end module dust_charging