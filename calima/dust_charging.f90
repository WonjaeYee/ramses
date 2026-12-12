module dust_charging

    use dust_commons
    use dust_utils
    use iso_c_binding, only: c_double
#if NGSD > 0
    use dust_gsd_sinks, only: gsd_law_t, gsd_law_top, gsd_law_atoms, GSD_CH_NONE
#endif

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
#if NGSD > 0
        ! NGSD=1: a bin of a GSD chain, charged at its area node a* (rtgroups_gsd_node; the GSD section at the end of
        ! the module). a and the analytic parts (Zmin, Zmax, nZ, iZmin, the sticking, Zth, the edges) are a*'s; the
        ! kernels (KgT, HgT, Kbg, Hbg and their slopes) and the hot-gas tables (delta, Ptr, fcool, Ebar: the log T
        ! columns khb .. khb + 2 only) are the blend of the radius tables rtr(jr), rtr(jr + 1) bracketing a*, formed
        ! node by node on first use (gsd_fill); sv, ss, sh: the generation that formed each node's values, slopes, hot
        ! (svh, ssh: the heating kernels', formed only where a heating is asked, kernels); lit: the groups with photons
        ! and bglit the background in this generation (the others are not formed: their weight c_red N_g is 0); zth_ok,
        ! edges_ok: Zth (for alpha) and the edges (for the recombination fit's breaks) are a*'s
        logical :: gsd = .false., bglit = .false., zth_ok = .false., edges_ok = .false.
        integer :: r1 = 0, nr = 0, jr = 0, gen = 0, khb = 1
        real(dp) :: cl = 0d0, ch = 0d0, wl = 0d0
        integer, allocatable :: sv(:), ss(:), sh(:), svh(:), ssh(:)
        logical, allocatable :: lit(:)
        ! a radius table's hot-gas tables, (delta, Ptr, fcool, Ebar; log T; U), node-shared: a U node's columns adjacent
        real(dp), pointer, contiguous :: hT(:,:,:) => null()
#endif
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
#if NGSD > 0
    type(RTGroupTable), allocatable, save :: rtr(:)   ! NGSD=1: the radius tables of the GSD chains (rtgroups_gsd_read)
    integer, save :: gsd_gen = 0                      ! ... and the fills' generation counter (one per set_cell)
    ! F22 on the photo-active groups (rtgroups_gsd_photo): the photo-threshold [eV] and the groups above it (not
    ! allocated: every group); the photodesorption band's lower edge [eV] and the scan's radii per bin
    real(dp), save :: gsd_photo_e = 0d0
    logical, allocatable, save :: gsd_photo_active(:)
    real(dp), parameter :: GSD_PD_BAND_LO = 5.6d0
    integer, parameter :: GSD_PHOTO_SCAN = 256
    ! the explosion and disruption windows' ln f (rtgroups_gsd_explosion, rtgroups_gsd_disruption: at most
    ! GSD_WINDOW_MAX + 1 charges), allocated once (merged audit CODE B9 a; was allocated per call)
    integer, parameter :: GSD_WINDOW_MAX = 20000
    real(dp), allocatable, save :: gsd_lnf_w(:)
#endif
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
    ! wide_moments, tail_sums: a PCHIP model of g through its values at integer charges x(1:n) (pg_add, pg_build):
    ! Fritsch-Carlson monotone slopes, the cubic Hermite interpolant between the nodes, continued linearly with the end
    ! slopes beyond them. PG_MAXN: tail_sums' window (at most 8 charges), the kink charges -2 .. 1, 2 outer, 2 between
    integer, parameter :: PG_MAXN = 16
    type PchipG
        integer :: n                              ! nodes (increasing after pg_build)
        integer :: seg                            ! the piece pg_piece found last (its walk starts there)
        real(dp), dimension(PG_MAXN) :: x, y, d   ! the nodes, g there, the slopes
        real(dp), dimension(PG_MAXN) :: c2, c3    ! piece i: y(i) + d(i) t + c2(i) t^2 + c3(i) t^3, t = x - x(i)
    end type PchipG
    real(dp), parameter :: TAIL_D_FLOOR = 1d-10   ! tail_sums' floor of the Coulomb factors (as COUL_FLOOR)

    ! rtgroups_solve_lg (LG5): the buffer slots (charge - b_base) evaluated in this solve (lg_need; reset by lg_clear)
    logical, dimension(NBUF), save :: lg_ev = .false.
    ! ... and the state of one solve, passed to its steps (lg_*); the rates of its charges are in the window buffers
    integer, parameter :: LG_NWMAX = 7            ! the widest window
    integer, parameter :: LG_TAIL = 96            ! the longest tail of a narrow P(Z) beyond the window
    real(dp), parameter :: LG_SIG7 = 0.6d0        ! the window has 7 charges from this central width up
    real(dp), parameter :: LG_EPS = 1d-11         ! a narrow P(Z)'s tails down to this fraction of the window's peak
    type LGWindow
        logical :: want_dT, want_alpha, want_D, want_sens   ! d/d ln T, alpha, the Coulomb factors, sens (with st)
        integer :: klo, khi                                 ! the bin's charges
        integer :: m                                        ! the mode of P(Z): the smallest charge with g <= 0
        integer :: k0, nw, tm                               ! the window k0 .. k0 + nw - 1; tm: see sc
        real(dp), dimension(0:LG_NWMAX - 2) :: gg, dg       ! its increments g(k0 + j) and their d/d ln T
        real(dp) :: sc, sl                                  ! the central slope gg(tm) - gg(tm - 1) (< 0), (-1/sc)^1/2
        ! a narrow P(Z) on k0 + jlo .. k0 + jhi (the window and its tails), normalised; its d ln P / d ln T and
        ! d ln S, centred (lg_narrow_P, lg_narrow_sens); Gamma, Lambda, d Lambda / d ln T at each charge
        integer :: jlo, jhi
        real(dp), dimension(-LG_TAIL:LG_NWMAX - 1 + LG_TAIL) :: p, dlnp_T, dlnp_S, gam, lam, dlam
        integer :: nouter, kouter(2)                        ! a wide P(Z): wide_moments' outer nodes (2 where
        real(dp) :: gouter(2)                               ! used) and g there, for tail_sums
        logical :: tail_used                                ! alpha and the Coulomb factors from tail_sums
        integer :: nev, ev(NBUF)                            ! the slots lg_ev flags
    end type LGWindow
#if NGSD > 0
    ! NGSD=1, the growth law's P(Z) (rtgroups_gsd_pz, RAMSES process 3b): the last solve of a GSD bin (rtgroups_solve_bin,
    ! rtgroups_solve_lg) leaves its cell (at the solve's T; valid while the bin's generation is pz_gen), its kind
    ! (1: a full solve's discrete window pz_lo .. pz_hi, P in pz_win; 2: LG5, its window k0 .. k0 + nw - 2 and g there,
    ! the outer nodes of a wide P(Z); 3: a full solve's wide P(Z)), Z* and sigma
    type(CellState), save :: pz_cell
    integer, save :: pz_bin = 0, pz_gen = -1, pz_kind = 0, pz_lo = 0, pz_hi = -1, pz_k0 = 0, pz_nw = 0, pz_nouter = 0
    integer, save :: pz_kouter(2) = 0
    real(dp), save :: pz_win(NBUF) = 0d0, pz_gg(0:LG_NWMAX - 2) = 0d0, pz_gouter(2) = 0d0, pz_zs = 0d0, pz_sg = 0d0
#endif

    ! dust_debug: each charge solve's result checked (check_solve); a failing solve's record (lgx_bench's 68-double
    ! layout, tests/dust_charge/README.md) is appended to charge_check_<rank>.bin, at most CHK_MAX per rank
    integer, parameter :: CHK_NR = 68, CHK_MAX = 100
    integer, save :: chk_unit, chk_count = 0
    logical, save :: chk_writable = .false.       ! the record file is open and has not failed a write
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
              rtgroups_coulomb_ratio, rtgroups_lg_fits, rtgroups_record_result
    public :: dust_charge_moments, coul_term, rtgroups_table_bytes
#if NGSD > 0
    public :: rtgroups_gsd_read, rtgroups_gsd_bins, rtgroups_gsd_node, rtgroups_gsd_info, rtgroups_gsd_radius, &
              rtgroups_gsd_as_bin
    public :: rtgroups_gsd_material, rtgroups_gsd_bin_radii, rtgroups_gsd_explosion, rtgroups_gsd_disruption
    public :: rtgroups_gsd_cap, rtgroups_gsd_pz_set
    public :: rtgroups_gsd_photo, gsd_photo_e, gsd_photo_active, GSD_PD_BAND_LO, GSD_PHOTO_SCAN
    public :: rtgroups_gsd_pz, rtgroups_gsd_dz, rtgroups_gsd_jtilde
#ifdef RTZ
    public :: rtgroups_gsd_neff, rtgroups_gsd_ions
#endif
#endif
    public :: RTGState, RTGResult, RTG_NRI, RTG_ALPHA_NONE, RTG_ALPHA_GAUSS, RI_ATOMIC, &
              RTG_RECOMB_IMPORTANT, CHK_NR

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

    subroutine compute_Coulomb_focusing_ions(i_dust,Tgas,Zmean,Zsigma,jmax,D_coulomb &
#if NGSD > 0
                                             ,a_cm &
#endif
                                             )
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
#if NGSD > 0
        real(dp), intent(in), optional :: a_cm   ! NGSD=1: the grain radius [cm] (a GSD bin's area node), else asize
#endif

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
#if NGSD > 0
        if (present(a_cm)) C1 = e2instatC / (kB * Tgas * a_cm)
#endif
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

#if NGSD > 0
        if (rtg(ii)%gsd) then
            call gsd_collapse(ii, egy)
            return
        end if
#endif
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
#if NGSD > 0
        if (rtg(cell%bin)%gsd) call gsd_fill(cell%bin, i)
#endif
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

    subroutine anchor_state(cell, st, r, Np, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg)
        ! st anchored at the solve r of these inputs (rtgroups_solve_bin, rtgroups_solve_lg with sens), for
        ! rtgroups_predict: the photoemission kernels at its Z* (anchor_kernels), the inputs, r with its sensitivities
        implicit none
        type(CellState), intent(in) :: cell
        type(RTGState), intent(inout) :: st
        type(RTGResult), intent(in) :: r
        real(dp), intent(in) :: Np(:), c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg
        call anchor_kernels(cell, r%Zstar, st)
        st%anchored = .true.
        st%aT = T
        st%ane = ne
        st%anion = (/n_Hp, n_Hep, n_Hepp/)
        st%acred = c_red
        st%aG0 = G0_bg
        st%aNp = 0d0
        st%aNp(1:rtg(cell%bin)%nG) = Np(1:rtg(cell%bin)%nG)
        st%ar = r
    end subroutine anchor_state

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
                    z1 = z1 + (a%Zmean - a%Zstar - 0.5d0)     ! the anchor's shift of <Z> (wide_moments)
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
#if NGSD > 0
        if (rtg(cell%bin)%gsd) then
            call u_index(cell, Z*RTG_E2EVCM/rtg(cell%bin)%a, i, w)
            return
        end if
#endif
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
#if NGSD > 0
        if (rtg(cell%bin)%gsd) call gsd_hot_column(cell%bin, cell%kh)
#endif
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
#if NGSD > 0
        if (want_heat .and. rtg(cell%bin)%gsd) call gsd_fill_heat(cell%bin, i)
#endif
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
#if NGSD > 0
            if (rtg(cell%bin)%gsd) then
                th = nup / (1d0 + 1d0/sqrt(nup))
            else
#endif
            if (q == 2d0) then
                th = rtg(cell%bin)%thZ2(n)
            else
                th = rtg(cell%bin)%thZ(n)
            end if
#if NGSD > 0
            end if
#endif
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
#if NGSD > 0
            if (rtg(cell%bin)%gsd) then
                th = nup / (1d0 + 1d0/sqrt(nup))
            else
#endif
            th = rtg(cell%bin)%thZ(n)
#if NGSD > 0
            end if
#endif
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
#if NGSD > 0
        if (rtg(ii)%gsd) call gsd_generation(ii, T, c_red, Np, G0_bg)
#endif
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
#if NGSD > 0
        if (rtg(cell%bin)%gsd) then
            call u_of(cell, Z, i, w)
            call kernels(cell, i, w, photo, heat, full)
        else
#endif
        kz = kq - rtg(cell%bin)%iZmin + 1
        i = rtg(cell%bin)%iuz(kz)
        w = rtg(cell%bin)%wuz(kz)
        call kernels_int(cell, kz, photo, heat, full)
#if NGSD > 0
        end if
#endif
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
#if NGSD > 0
        if (rtg(cell%bin)%gsd .and. .not. rtg(cell%bin)%edges_ok) call gsd_edges(cell%bin)
#endif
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
#if NGSD > 0
        if (rtg(cell%bin)%gsd) call gsd_fill_hot(cell%bin, j0, nU)
#endif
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
#if NGSD > 0
        if (rtg(cell%bin)%gsd) then
            call u_of(cell, Z, i, w)
            call kernels(cell, i, w, photo, heat, .false.)
        else
#endif
        kz = kq - rtg(cell%bin)%iZmin + 1
        i = rtg(cell%bin)%iuz(kz)
        w = rtg(cell%bin)%wuz(kz)
        call kernels_int(cell, kz, photo, heat, .false.)
#if NGSD > 0
        end if
#endif
        je = ds87_J_int(cell, Z, na, -1d0, cell%tau_e)
        j1 = ds87_J_int(cell, Z, na, 1d0, cell%tau_ion(1))
        j3 = 0d0
        if (cell%nion(3) > 0d0) j3 = ds87_J_int(cell, Z, na, cell%zion(3), cell%tau_ion(3))
        dlt = hot(cell, rtg(cell%bin)%delta, i, w)
        ptr = hot(cell, rtg(cell%bin)%Ptr, i, w)
        up = rate_up(cell, photo, ion_sum(cell, j1, j3), je, dlt)
        dn = rate_down(cell, je, sticking(cell, Z), ptr)
    end subroutine ud_int

    real(dp) function g_ud(cell, kq)
        ! g(kq) = ln Up(kq) - ln Down(kq + 1) at an integer charge, without the window buffers (ud_int)
        implicit none
        type(CellState), intent(in) :: cell
        integer, intent(in) :: kq
        real(dp) :: up0, dn0, up1, dn1
        call ud_int(cell, kq, up0, dn0)
        call ud_int(cell, kq + 1, up1, dn1)
        g_ud = log(max(up0, RTG_TINY)) - log(max(dn1, RTG_TINY))
    end function g_ud

    ! ------------------------------------------------ a PCHIP model of g (PchipG; wide_moments, tail_sums)
    subroutine pg_add(pg, x, y)
        ! a node at x (not one of pg's yet: pg_has), g = y there
        implicit none
        type(PchipG), intent(inout) :: pg
        real(dp), intent(in) :: x, y
        if (pg%n >= PG_MAXN) error stop 'pg_add: a PchipG holds at most PG_MAXN nodes'
        pg%n = pg%n + 1
        pg%x(pg%n) = x
        pg%y(pg%n) = y
    end subroutine pg_add

    logical function pg_has(pg, x)
        implicit none
        type(PchipG), intent(in) :: pg
        real(dp), intent(in) :: x
        pg_has = any(pg%x(1:pg%n) == x)
    end function pg_has

    subroutine pg_build(pg)
        ! the model of the nodes added: sorted (insertion, stable), the Fritsch-Carlson slopes (one-sided at the ends),
        ! each piece's power form
        implicit none
        type(PchipG), intent(inout) :: pg
        real(dp) :: xi, yi, s0, s1, w1, w2, hh
        integer :: i, j, n
        n = pg%n
        do i = 2, n
            xi = pg%x(i)
            yi = pg%y(i)
            j = i - 1
            do while (j >= 1)
                if (pg%x(j) <= xi) exit
                pg%x(j + 1) = pg%x(j)
                pg%y(j + 1) = pg%y(j)
                j = j - 1
            end do
            pg%x(j + 1) = xi
            pg%y(j + 1) = yi
        end do
        pg%d(1) = (pg%y(2) - pg%y(1))/(pg%x(2) - pg%x(1))
        pg%d(n) = (pg%y(n) - pg%y(n - 1))/(pg%x(n) - pg%x(n - 1))
        do i = 2, n - 1
            s0 = (pg%y(i) - pg%y(i - 1))/(pg%x(i) - pg%x(i - 1))
            s1 = (pg%y(i + 1) - pg%y(i))/(pg%x(i + 1) - pg%x(i))
            if (s0*s1 > 0d0) then
                w1 = 2d0*(pg%x(i + 1) - pg%x(i)) + (pg%x(i) - pg%x(i - 1))
                w2 = (pg%x(i + 1) - pg%x(i)) + 2d0*(pg%x(i) - pg%x(i - 1))
                pg%d(i) = (w1 + w2)/(w1/s0 + w2/s1)
            else
                pg%d(i) = 0d0
            end if
        end do
        do i = 1, n - 1
            hh = pg%x(i + 1) - pg%x(i)
            pg%c2(i) = (-3d0*pg%y(i) - 2d0*hh*pg%d(i) + 3d0*pg%y(i + 1) - hh*pg%d(i + 1))/hh**2
            pg%c3(i) = (2d0*pg%y(i) + hh*pg%d(i) - 2d0*pg%y(i + 1) + hh*pg%d(i + 1))/hh**3
        end do
        pg%seg = 1
    end subroutine pg_build

    integer function pg_piece(pg, x)
        ! the first piece i with x(i) < x <= x(i + 1), for x(1) < x < x(n): walked from the last one found
        implicit none
        type(PchipG), intent(inout) :: pg
        real(dp), intent(in) :: x
        integer :: i
        i = min(max(pg%seg, 1), pg%n - 1)
        do while (i < pg%n - 1)
            if (pg%x(i + 1) >= x) exit
            i = i + 1
        end do
        do while (i > 1)
            if (pg%x(i) < x) exit
            i = i - 1
        end do
        pg%seg = i
        pg_piece = i
    end function pg_piece

    real(dp) function pg_value(pg, x)
        ! the model at x: the Hermite form of its piece (exact at the nodes), linear beyond the end nodes
        implicit none
        type(PchipG), intent(inout) :: pg
        real(dp), intent(in) :: x
        real(dp) :: hh, w
        integer :: i, n
        n = pg%n
        if (x <= pg%x(1)) then
            pg_value = pg%y(1) + pg%d(1)*(x - pg%x(1))
        else if (x >= pg%x(n)) then
            pg_value = pg%y(n) + pg%d(n)*(x - pg%x(n))
        else
            i = pg_piece(pg, x)
            hh = pg%x(i + 1) - pg%x(i)
            w = (x - pg%x(i))/hh
            pg_value = (2d0*w**3 - 3d0*w**2 + 1d0)*pg%y(i) + (w**3 - 2d0*w**2 + w)*hh*pg%d(i) &
                       + (-2d0*w**3 + 3d0*w**2)*pg%y(i + 1) + (w**3 - w**2)*hh*pg%d(i + 1)
        end if
    end function pg_value

    subroutine pg_value_slope(pg, x, v, dv)
        ! the model and its slope at x (the power form of its piece; linear beyond the end nodes)
        implicit none
        type(PchipG), intent(inout) :: pg
        real(dp), intent(in) :: x
        real(dp), intent(out) :: v, dv
        real(dp) :: t
        integer :: i, n
        n = pg%n
        if (x <= pg%x(1)) then
            v = pg%y(1) + pg%d(1)*(x - pg%x(1))
            dv = pg%d(1)
        else if (x >= pg%x(n)) then
            v = pg%y(n) + pg%d(n)*(x - pg%x(n))
            dv = pg%d(n)
        else
            i = pg_piece(pg, x)
            t = x - pg%x(i)
            v = pg%y(i) + pg%d(i)*t + pg%c2(i)*t*t + pg%c3(i)*t**3
            dv = pg%d(i) + 2d0*pg%c2(i)*t + 3d0*pg%c3(i)*t*t
        end if
    end subroutine pg_value_slope

    real(dp) function pg_integral(pg, x)
        ! int_{x(1)}^x of the model (linear beyond the end nodes): the whole pieces below x, then the part of x's
        implicit none
        type(PchipG), intent(in) :: pg
        real(dp), intent(in) :: x
        real(dp) :: s
        integer :: i, n
        n = pg%n
        if (x <= pg%x(1)) then
            pg_integral = pg%y(1)*(x - pg%x(1)) + 0.5d0*pg%d(1)*(x - pg%x(1))**2
            return
        end if
        s = 0d0
        do i = 1, n - 1
            if (x <= pg%x(i + 1)) then
                pg_integral = s + piece_int(i, x - pg%x(i))
                return
            end if
            s = s + piece_int(i, pg%x(i + 1) - pg%x(i))
        end do
        pg_integral = s + pg%y(n)*(x - pg%x(n)) + 0.5d0*pg%d(n)*(x - pg%x(n))**2
    contains
        real(dp) function piece_int(i, t)
            ! int_0^t of piece i (t from its left node)
            integer, intent(in) :: i
            real(dp), intent(in) :: t
            piece_int = pg%y(i)*t + pg%d(i)*t*t/2d0 + pg%c2(i)*t**3/3d0 + pg%c3(i)*t**4/4d0
        end function piece_int
    end function pg_integral

    real(dp) function pg_sum(pg, ka, kb)
        ! the sum of the model over the integers ka .. kb, in closed form on each piece: the linear continuations beyond
        ! the end nodes (arithmetic series) and each cubic (sums of t^p over its integers t = k - x(i))
        implicit none
        type(PchipG), intent(in) :: pg
        integer, intent(in) :: ka, kb
        integer :: i, n, k1, k2, t1, t2
        n = pg%n
        pg_sum = 0d0
        if (kb < ka) return
        ! below the first node: k = ka .. min(kb, x(1) - 1)
        k2 = min(kb, nint(pg%x(1)) - 1)
        if (k2 >= ka) pg_sum = pg_sum + dble(k2 - ka + 1)*(pg%y(1) + pg%d(1)*(0.5d0*dble(ka + k2) - pg%x(1)))
        ! from the last node: k = max(ka, x(n)) .. kb
        k1 = max(ka, nint(pg%x(n)))
        if (kb >= k1) pg_sum = pg_sum + dble(kb - k1 + 1)*(pg%y(n) + pg%d(n)*(0.5d0*dble(k1 + kb) - pg%x(n)))
        ! each piece [x(i), x(i + 1)): its integers in ka .. kb, at t = t1 .. t2 from x(i)
        do i = 1, n - 1
            k1 = max(ka, nint(pg%x(i)))
            k2 = min(kb, nint(pg%x(i + 1)) - 1)
            if (k2 < k1) cycle
            t1 = k1 - nint(pg%x(i))
            t2 = k2 - nint(pg%x(i))
            pg_sum = pg_sum + pg%y(i)*(power_sum(0, t2) - power_sum(0, t1 - 1)) &
                     + pg%d(i)*(power_sum(1, t2) - power_sum(1, t1 - 1)) &
                     + pg%c2(i)*(power_sum(2, t2) - power_sum(2, t1 - 1)) &
                     + pg%c3(i)*(power_sum(3, t2) - power_sum(3, t1 - 1))
        end do
    end function pg_sum

    pure real(dp) function power_sum(pw, nt)
        ! sum_{t=0}^{nt} t^pw for pw = 0 .. 3 (0 for nt < 0)
        implicit none
        integer, intent(in) :: pw, nt
        real(dp) :: r
        r = dble(nt)
        if (nt < 0) then
            power_sum = 0d0
        else if (pw == 0) then
            power_sum = r + 1d0
        else if (pw == 1) then
            power_sum = 0.5d0*r*(r + 1d0)
        else if (pw == 2) then
            power_sum = r*(r + 1d0)*(2d0*r + 1d0)/6d0
        else
            power_sum = (0.5d0*r*(r + 1d0))**2
        end if
    end function power_sum

    ! ------------------------------------------------ a wide P(Z): its moments and its tail toward Z = 0
    subroutine wide_moments(cell, m, gm1, g0, sl, zmean, zsig, used, kout, gout)
        ! <Z> and sigma of a wide P(Z) from a model of g (charge_lg5_20261118). The Gaussian of the central pair
        ! g(m-1), g(m) (both closures) puts <Z> ~0.4 charges low and is off in sigma by up to 4%: g bends over the
        ! width.
        !  1. the model, in z = Z - m: g also at m -+ h, h = round(1.5 sl) (ud_int); PCHIP through the four, linear
        !     beyond (a cubic through them is thrown off by the kinks of g: up to 40 charges in large grains);
        !  2. ln P is its lattice sum, ln P(m + z) - ln P(m) ~ L(z) = int_{-1/2}^{z-1/2} g (Euler-Maclaurin: exact to
        !     e^-2 pi^2 sl^2 for a smooth g); its peak: the root of g(z - 1/2), by Newton from the Gaussian's;
        !  3. the moments by 8-point Gauss-Hermite quadrature on the Gaussian of L's curvature at the peak, with the
        !     importance weights exp(L - that Gaussian).
        ! used = .false. (the central pair not decreasing, m -+ h beyond the bin's charges, or no peak): zmean, zsig
        ! untouched. kout, gout (used): the outer nodes m -+ h and g there, for tail_sums' model of the same P(Z).
        implicit none
        type(CellState), intent(in) :: cell
        integer, intent(in) :: m
        real(dp), intent(in) :: gm1, g0, sl
        real(dp), intent(inout) :: zmean, zsig
        logical, intent(out) :: used
        integer, intent(out) :: kout(2)
        real(dp), intent(out) :: gout(2)
        integer, parameter :: NGH = 8
        real(dp), parameter :: XGH(NGH) = (/-2.930637420257244d0, -1.981656756695843d0, -1.157193712446780d0, &
                                            -0.381186990207322d0, 0.381186990207322d0, 1.157193712446780d0, &
                                            1.981656756695843d0, 2.930637420257244d0/)
        real(dp), parameter :: WGH(NGH) = (/1.996040722113676d-4, 1.707798300741348d-2, 2.078023258148919d-1, &
                                            6.611470125582413d-1, 6.611470125582413d-1, 2.078023258148919d-1, &
                                            1.707798300741348d-2, 1.996040722113676d-4/)
        type(PchipG) :: pg
        real(dp) :: z, gz, dgz, dz, width, L_peak, zq(NGH), lnw(NGH), lnw_max, wq(NGH), wsum, mu, var
        integer :: h, i, it
        used = .false.
        if (.not. (sl > 0d0 .and. g0 < gm1)) return     ! the Gaussian's peak below (no division by zero)
        h = max(2, nint(1.5d0*sl))
        if (m - h < rtg(cell%bin)%iZmin .or. m + h + 1 > nint(rtg(cell%bin)%Zmax)) return
        ! 1. the model
        kout = (/m - h, m + h/)
        gout(1) = g_ud(cell, m - h)
        gout(2) = g_ud(cell, m + h)
        pg%n = 0
        call pg_add(pg, dble(-h), gout(1))
        call pg_add(pg, -1d0, gm1)
        call pg_add(pg, 0d0, g0)
        call pg_add(pg, dble(h), gout(2))
        call pg_build(pg)
        ! 2. the peak: Newton steps of at most sl, kept within the nodes (+ 1/2)
        z = 0.5d0 - g0/(g0 - gm1)
        do it = 1, 30
            call pg_value_slope(pg, z - 0.5d0, gz, dgz)
            if (.not. (dgz < 0d0)) exit
            dz = min(max(-gz/dgz, -sl), sl)
            z = min(max(z + dz, dble(-h) + 0.5d0), dble(h) + 0.5d0)
            if (abs(dz) < 1d-10) exit
        end do
        call pg_value_slope(pg, z - 0.5d0, gz, dgz)
        if (.not. (dgz < 0d0) .or. abs(gz) > 1d-6) return
        ! 3. the moments: the nodes zq of the Gaussian of width (-1/g')^1/2 at the peak, the weights relative to it
        width = sqrt(-1d0/dgz)
        L_peak = pg_integral(pg, z - 0.5d0)
        lnw_max = -huge(1d0)
        do i = 1, NGH
            zq(i) = z + sqrt(2d0)*width*XGH(i)
            lnw(i) = pg_integral(pg, zq(i) - 0.5d0) - L_peak + XGH(i)**2
            lnw_max = max(lnw_max, lnw(i))
        end do
        wsum = 0d0
        mu = 0d0
        var = 0d0
        do i = 1, NGH
            wq(i) = WGH(i)*exp(lnw(i) - lnw_max)
            wsum = wsum + wq(i)
            mu = mu + wq(i)*zq(i)
        end do
        mu = mu/wsum
        do i = 1, NGH
            var = var + wq(i)*(zq(i) - mu)**2
        end do
        var = var/wsum
        zmean = dble(m) + mu
        zsig = sqrt(max(var, 0d0))
        used = .true.
    end subroutine wide_moments

    subroutine tail_sums(cell, m, sl, kw, gw, zmean, want_a, want_d, used, alpha, Dm, kx, gx)
        ! The grain-assisted recombination alpha_i and the Coulomb factors D_j of a positive grain's P(Z) whose tail
        ! toward Z = 0 carries them (charge_lg5_20261118). alpha and D(+j) come from P(Z) near and below Z = 0, where
        ! g = ln Up(Z) - ln Down(Z + 1) bends at the kink of the Coulomb factors, and a closure that continues g from
        ! the window (linearly, or as a Gaussian) puts far too much P there: D(+1) too large by up to e^6. (On a
        ! negative grain the Gaussian D(-1) is accurate, 5e-3: not modelled.)
        !   m: the mode of P(Z); sl: its central width; kw, gw: g on the window charges (consecutive, at most 8);
        !   zmean: <Z> of the closure; kx, gx: more nodes of g (wide_moments' m -+ h: its shape over the bulk), or none.
        !  1. the gate: the tail is used if, with g continued linearly from the window's lower edge, the alpha or D(+1)
        !     integrand at Z = 1, 0, -2 comes within e^-TAIL_CUT of its value on the window (at its lowest charges and
        !     the mode);
        !  2. the model of g (PchipG): the window, the kink charges -2 .. 1, kx, and two charges between Z = 1 and the
        !     window (ud_int);
        !  3. ln P(lo) - ln P(m), lo = -6, is minus the sum of the model over lo .. m - 1, in closed form (pg_sum);
        !     P(Z) is normalised over the model's bulk m -+ (8 sl + 5) (a closure's own P(m) would not match its shape);
        !  4. P(Z) is carried up from lo charge by charge only as far as the sums go: alpha_i (the running sum read at
        !     the case-A thresholds) and D(+j) until their terms are past their peak (the integrands are log-concave)
        !     and below e^-TAIL_STOP of their sums; D(-1) = 1 + C1 <Z> plus its exact difference from that on Z <= 0.
        !     D floored at TAIL_D_FLOOR.
        ! used = .false.: alpha and Dm untouched.
        implicit none
        type(CellState), intent(in) :: cell
        integer, intent(in) :: m, kw(:), kx(:)
        real(dp), intent(in) :: sl, gw(:), zmean, gx(:)
        logical, intent(in) :: want_a, want_d
        logical, intent(out) :: used
        real(dp), intent(inout) :: alpha(RTG_NRI), Dm(ISRF_ND)
        real(dp), parameter :: TAIL_CUT = 25d0, TAIL_STOP = 20d0
        type(PchipG) :: pg
        real(dp) :: C1, sq, lnp_win(0:size(kw)), ln_peak, slope_lo, lnp_t, up(-2:3), dn(-2:3)
        real(dp) :: lnp, ln_max, sum_rel, ln_norm, lnp_k, p, q1, qk, capture, ta, td, ta_prev, td_prev, f
        real(dp) :: asum, alpha_sum(RTG_NRI), dsum(ISRF_ND), dm1_extra
        logical :: have_ud(-2:3), alpha_done
        integer :: klo, khi, n, i, j, q, k, kq, zt, dz, lo, hi, nlo, ion_order(RTG_NRI), next_ion, ion
        used = .false.
        n = size(kw)
        if (.not. (want_a .or. want_d) .or. n < 2) return
        klo = rtg(cell%bin)%iZmin
        khi = nint(rtg(cell%bin)%Zmax)
        if (.not. (m >= 1 .and. kw(1) >= -1)) return
        C1 = RTG_ESTATC**2/(RTG_KB*cell%T*rtg(cell%bin)%a)
        sq = sqrt(RTG_PI*C1/2d0)

        ! 1. the gate. ln P on the window from its lowest charge; there the integrand peaks at the lowest charges or
        !    the mode (P rises to the mode while the weights fall)
        lnp_win(0) = 0d0
        do i = 1, n
            lnp_win(i) = lnp_win(i - 1) + gw(i)
        end do
        ln_peak = max(lnp_win(0) + ln_weight(kw(1)), lnp_win(1) + ln_weight(kw(1) + 1), &
                      lnp_win(m - kw(1)) + ln_weight(m))
        slope_lo = gw(2) - gw(1)
        if (.not. (slope_lo < 0d0)) slope_lo = -1d0/max(sl*sl, 1d-12)
        do zt = 1, -2, -1
            if (zt == -1) cycle
            if (zt >= kw(1) .or. zt < klo) cycle
            dz = kw(1) - zt
            lnp_t = -(dble(dz)*gw(1) - slope_lo*dble(dz)*dble(dz + 1)/2d0)
            if (lnp_t + ln_weight(zt) > ln_peak - TAIL_CUT) then
                used = .true.
                exit
            end if
        end do
        if (.not. used) return

        ! 2. the model of g: the window; the kink charges -2 .. 1 outside it and within the bin's charges; kx; two
        !    charges between Z = 1 and the window's lowest
        pg%n = 0
        do i = 1, n
            call pg_add(pg, dble(kw(i)), gw(i))
        end do
        have_ud = .false.
        do kq = -2, 1
            if (kq >= kw(1) .and. kq <= kw(n)) cycle
            if (kq < klo .or. kq + 1 > khi) cycle
            call pg_add(pg, dble(kq), g_kink(kq))
        end do
        do q = 1, size(kx)
            if (kx(q) < klo .or. kx(q) + 1 > khi) cycle
            if (pg_has(pg, dble(kx(q)))) cycle
            call pg_add(pg, dble(kx(q)), gx(q))
        end do
        do q = 1, 2
            kq = nint(1d0 + dble(kw(1) - 1)*dble(q)/3d0)
            if (kq <= 1 .or. kq >= kw(1)) cycle
            if (pg_has(pg, dble(kq))) cycle
            call pg_add(pg, dble(kq), g_ud(cell, kq))
        end do
        call pg_build(pg)

        ! 3. the charges summed, lo .. hi, and the normalisation of the model's P(Z) over its bulk, m -+ (8 sl + 5)
        !    (log-sum-exp of ln P - ln P(m); terms below e^-745 of the largest dropped)
        lo = min(max(klo, -6), kw(1))
        hi = max(min(khi, m + ceiling(8d0*sl + 5d0)), kw(n) + 1)
        nlo = max(lo, m - ceiling(8d0*sl + 5d0))
        lnp = -pg_sum(pg, nlo, m - 1)
        ln_max = lnp
        sum_rel = 1d0
        do k = nlo + 1, hi
            lnp = lnp + pg_value(pg, dble(k - 1))
            if (lnp > ln_max) then
                sum_rel = 1d0 + sum_rel*exp(max(ln_max - lnp, -745d0))
                ln_max = lnp
            else if (lnp - ln_max > -745d0) then
                sum_rel = sum_rel + exp(lnp - ln_max)
            end if
        end do
        ln_norm = -(ln_max + log(sum_rel))

        ! 4. the sums, P(Z) carried up from ln P(lo) - ln P(m) in closed form. The ions in the order of their
        !    thresholds: alpha_i is the running sum asum when Z passes Zth_i
        do j = 1, RTG_NRI
            ion_order(j) = j
        end do
        do i = 2, RTG_NRI
            ion = ion_order(i)
            j = i - 1
            do while (j >= 1)
                if (rtg(cell%bin)%Zth(ion_order(j)) <= rtg(cell%bin)%Zth(ion)) exit
                ion_order(j + 1) = ion_order(j)
                j = j - 1
            end do
            ion_order(j + 1) = ion
        end do
        next_ion = 1
        alpha_done = .not. want_a
        alpha_sum = 0d0
        asum = 0d0
        dsum = 0d0
        dm1_extra = 0d0
        ta_prev = 0d0
        td_prev = 0d0
        q1 = 0d0
        if (C1 < 745d0) q1 = exp(-C1)
        lnp = -pg_sum(pg, lo, m - 1)
        do k = lo, hi
            if (k > lo) lnp = lnp + pg_value(pg, dble(k - 1))
            lnp_k = lnp + ln_norm
            if (.not. alpha_done) then
                do while (next_ion <= RTG_NRI)
                    if (dble(k) <= rtg(cell%bin)%Zth(ion_order(next_ion))) exit
                    alpha_sum(ion_order(next_ion)) = asum
                    next_ion = next_ion + 1
                end do
                if (next_ion > RTG_NRI) alpha_done = .true.
            end if
            if (lnp_k < -745d0) cycle
            p = exp(lnp_k)
            ta = 0d0
            if (.not. alpha_done) then
                capture = cell%geoA*ds87_J_int(cell, dble(k), abs(k), 1d0, cell%tau_ion(1))
                ta = p*capture
                asum = asum + ta
            end if
            td = 0d0
            if (want_d) then
                ! impactor charges -1, 1, 2, 3: repulsive exp(-k j C1) = qk^j, neutral 1 + j sq, attractive 1 - k j C1
                if (k > 0) then
                    qk = q1**k
                    td = p*qk
                    dsum(2) = dsum(2) + td
                    dsum(3) = dsum(3) + td*qk
                    dsum(4) = dsum(4) + td*qk*qk
                else if (k == 0) then
                    dsum(2) = dsum(2) + p*(1d0 + sq)
                    dsum(3) = dsum(3) + p*(1d0 + 2d0*sq)
                    dsum(4) = dsum(4) + p*(1d0 + 3d0*sq)
                    dm1_extra = dm1_extra + p*sq                          ! D(-1): 1 + sq against 1 + 0 C1
                else
                    dsum(2) = dsum(2) + p*(1d0 - dble(k)*C1)
                    dsum(3) = dsum(3) + p*(1d0 - 2d0*dble(k)*C1)
                    dsum(4) = dsum(4) + p*(1d0 - 3d0*dble(k)*C1)
                    f = 0d0
                    if (dble(k)*C1 > -745d0) f = exp(dble(k)*C1)        ! electrons repelled
                    dm1_extra = dm1_extra + p*(f - (1d0 + dble(k)*C1))
                end if
            end if
            ! past the peak and below e^-TAIL_STOP of the sums: the rest is negligible
            if (k > 0) then
                if ((alpha_done .or. (ta < ta_prev .and. ta <= exp(-TAIL_STOP)*asum)) .and. &
                    (.not. want_d .or. (td < td_prev .and. td <= exp(-TAIL_STOP)*dsum(2)))) exit
            end if
            ta_prev = ta
            td_prev = td
        end do
        if (want_a) then
            do while (next_ion <= RTG_NRI)
                alpha_sum(ion_order(next_ion)) = asum
                next_ion = next_ion + 1
            end do
            alpha = alpha_sum/sqrt(RI_MASS)
        end if
        if (want_d) then
            dsum(1) = 1d0 + C1*zmean + dm1_extra
            Dm = max(dsum, TAIL_D_FLOOR)
        end if
    contains
        real(dp) function ln_weight(kz)
            ! ln of the steepest wanted integrand weight at charge kz: alpha's capture rate, D(+1)
            integer, intent(in) :: kz
            real(dp) :: zz
            zz = dble(kz)
            ln_weight = -huge(1d0)
            if (want_a) ln_weight = log(max(cell%geoA*ds87_J_int(cell, zz, abs(kz), 1d0, cell%tau_ion(1)), RTG_TINY))
            if (want_d) then
                if (kz > 0) then
                    ln_weight = max(ln_weight, -zz*C1)
                else if (kz == 0) then
                    ln_weight = max(ln_weight, log(1d0 + sq))
                else
                    ln_weight = max(ln_weight, log(1d0 - zz*C1))
                end if
            end if
        end function ln_weight
        real(dp) function g_kink(kz)
            ! g at a kink charge (-2 .. 1): Up and Down of -2 .. 2, each evaluated once
            integer, intent(in) :: kz
            if (.not. have_ud(kz)) then
                call ud_int(cell, kz, up(kz), dn(kz))
                have_ud(kz) = .true.
            end if
            if (.not. have_ud(kz + 1)) then
                call ud_int(cell, kz + 1, up(kz + 1), dn(kz + 1))
                have_ud(kz + 1) = .true.
            end if
            g_kink = log(max(up(kz), RTG_TINY)) - log(max(dn(kz + 1), RTG_TINY))
        end function g_kink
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
        ! the exact sum unless _NONE. dust_debug: the result checked (check_solve).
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
        logical :: want_cr                       ! cratio and dabs present
        ! a wide P(Z): g on m_wide - 2 .. m_wide + 1 around its lattice mode (wide_window); alpha and the Coulomb
        ! factors D_tail from its tail toward Z = 0 (tail_used: tail_sums)
        integer :: m_wide, k_wide(4)
        real(dp) :: g_wide(4), D_tail(ISRF_ND)
        logical :: tail_used
        logical :: want_s
        real(dp) :: rec(CHK_NR), D_out(ISRF_ND)  ! dust_debug: the solve's record and Coulomb factors (check_solve)
        ! c, cS, cN: indexed by charge - lo + 1, from the lowest charge below the window in the recombination
        real(dp) :: cS(1 - MAX_DISCRETE_STATES:NBUF), cN(1 - MAX_DISCRETE_STATES:NBUF)
        real(dp) :: dvS, dvN, sg(2), sgm(2), sgp(2), gl, ll, gh, lh, dZS, dZN, sw
        ! window_ratio (P4) and CH2: ln P, its maximum and C1 of the walk; the terms of each charge (gk: P relative to
        ! its maximum, fk: the Coulomb factors), the partial sums for the stop (ps, px), the bound's tolerances
        real(dp), parameter :: R_EPS = 1d-6, R_CLAMP = 0.5d-10      ! CH5: 1e-6 (CH2: 1e-17)
        real(dp) :: lp(1:NBUF), pm, C1, gk(1:NBUF), fk(ISRF_ND, 1:NBUF), ps, px(ISRF_ND), sq

        if (any(rtg(ii)%egy_used /= egy(1:rtg(ii)%nG))) call rtgroups_set_group_energies(ii, egy)
#if NGSD > 0
        if (rtg(ii)%gsd .and. alpha_mode /= RTG_ALPHA_NONE .and. .not. rtg(ii)%zth_ok) call gsd_zth(ii)
#endif
        call set_cell(cell, ii, Np, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg)
#if NGSD > 0
        if (rtg(ii)%gsd) call pz_keep_cell(cell, ii, 3)
#endif
        want_d = dlnT > 0d0
        r%alpha = 0d0
        if (dust_debug) call rtgroups_record_inputs(rec, 0, ii, Np, egy, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg, &
                                                    Z_guess, dlnT, alpha_mode, present(cratio), sens, st)

        want_cr = present(cratio) .and. present(dabs)
        tail_used = .false.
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
#if NGSD > 0
            if (rtg(ii)%gsd) then
                pz_kind = 1
                pz_lo = lo
                pz_hi = hi
                pz_win(1:hi - lo + 1) = b_P(lo - b_base:hi - b_base)
            end if
#endif
        else
            ! ... or of the wide P(Z)
            call wide_closure()
        end if
        st%valid = .true.
        st%discrete = disc
        st%Zstar = Zs
        st%Zsigma = r%Zsigma
#if NGSD > 0
        if (rtg(ii)%gsd) then
            pz_zs = r%Zstar
            pz_sg = r%Zsigma
        end if
#endif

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
            call anchor_state(cell, st, r, Np, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg)
        end if

        ! 4. the exact-P(Z) Coulomb correction of a narrow P(Z), from the window (last: it extends the buffers)
        st%atail = tail_used .and. alpha_mode == RTG_ALPHA_GAUSS
        if (present(dabs)) dabs = .false.
        if (present(cratio)) then
            cratio = 1d0
            if (disc) then
                call window_ratio(cratio)
            else if (tail_used .and. want_cr) then
                cratio = D_tail
                dabs = .true.
            end if
        end if
        if (dust_debug) then
            D_out = 1d0
            if (present(cratio)) D_out = cratio
            call check_solve(rec, r, D_out, tail_used .and. want_cr, &
                             merge(TAIL_D_FLOOR, 0d0, tail_used .and. want_cr), merge(st%wlo, 0d0, disc), &
                             merge(st%whi, 0d0, disc))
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
#if NGSD > 0
            ! NGSD=1: the bin's grains are charged at its area node (rtgroups_gsd_node), as the Gaussian below
            C1 = e2instatC / (kB * T * rtg(ii)%a)
#else
            C1 = e2instatC / (kB * T * dustbins_props(ii)%asize_cm)
#endif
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
#if NGSD > 0
            call compute_Coulomb_focusing_ions(ii, T, r%Zmean, r%Zsigma, 3, Dg, a_cm=rtg(ii)%a)
#else
            call compute_Coulomb_focusing_ions(ii, T, r%Zmean, r%Zsigma, 3, Dg)
#endif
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
            ! a wide P(Z) around its lattice mode m_wide (wide_window): <Z> and sigma from a model of g over the width
            ! (wide_moments; else the Gaussian's, Z* + 1/2 and the chord's sigma), the rates at that <Z>; alpha and the
            ! Coulomb factors from the tail toward Z = 0 where it carries them (tail_sums), else the Gaussian alpha
            ! estimate; d/d ln T from the root at T(1 + dlnT), with the model's shift of <Z>
            real(dp) :: shift, g_outer(2)
            integer :: k_outer(2), n_outer
            logical :: moments_used
            call wide_window()
            r%Zmean = Zs + 0.5d0
            r%Zsigma = sigma
            call wide_moments(cell, m_wide, g_wide(2), g_wide(3), sigma, r%Zmean, r%Zsigma, moments_used, k_outer, &
                              g_outer)
            shift = r%Zmean - (Zs + 0.5d0)
            n_outer = merge(2, 0, moments_used)
            call heating_cooling(cell, r%Zmean, r%Gamma, r%Lambda)
            D_tail = 1d0
            if (alpha_mode == RTG_ALPHA_GAUSS .or. want_cr) &
                call tail_sums(cell, m_wide, sigma, k_wide, g_wide, r%Zmean, alpha_mode == RTG_ALPHA_GAUSS, want_cr, &
                               tail_used, r%alpha, D_tail, k_outer(1:n_outer), g_outer(1:n_outer))
            if (alpha_mode == RTG_ALPHA_GAUSS) then
                if (tail_used) then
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
#if NGSD > 0
            if (rtg(ii)%gsd .and. gsd_charge_gh3) call gsd_wide_gh3(cell, r%Zmean, r%Zsigma, r%Gamma, r%Lambda)
#endif
        end subroutine wide_closure
        subroutine wide_window()
            ! g at k_wide = m_wide - 2 .. m_wide + 1 around the lattice mode m_wide = ceiling(Z*) of the wide P(Z)
            ! (within the bin's charges), from Up and Down at m_wide - 2 .. m_wide + 2 (ud_int)
            integer :: iq
            real(dp) :: uq(5), dq(5)
            m_wide = min(max(ceiling(Zs), nint(rtg(ii)%Zmin) + 2), nint(rtg(ii)%Zmax) - 3)
            do iq = 1, 5
                call ud_int(cell, m_wide - 3 + iq, uq(iq), dq(iq))
            end do
            do iq = 1, 4
                k_wide(iq) = m_wide - 3 + iq
                g_wide(iq) = log(max(uq(iq), RTG_TINY)) - log(max(dq(iq + 1), RTG_TINY))
            end do
        end subroutine wide_window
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
        ! rtgroups_solve_bin's root, width and window: the full rates of eval_int_k (with d/d ln T if dlnT > 0) at
        ! the 5 (7) integer charges around the mode of P(Z) only. The steps, on the solve's LGWindow:
        !  1. the mode m, the smallest charge with g(m) <= 0 (g(m - 1) > 0), bracketed from Z_guess (lg_find_mode);
        !  2. the window: 5 charges around m, 7 where the central width sigma_l = (-1/(g(m) - g(m - 1)))^1/2 is in
        !     [LG_SIG7, SIGMA_DISCRETE) (lg_window);
        !  3. sigma_l < SIGMA_DISCRETE (narrow): P(Z) exact on the window, its tails from g continued linearly from
        !     the two increments at each edge (lg_narrow_P); its moments, Gamma and Lambda (the window's rates,
        !     continued linearly in Z on the tails), Z* and the autoionisation (lg_narrow_rates); Dcl, the Coulomb
        !     factors of ISRF_DCHARGE (lg_narrow_coulomb) and alpha (alpha_mode /= RTG_ALPHA_NONE; lg_narrow_alpha)
        !     over it; d/d ln T from the cumulative d g / d ln T, continued the same way (lg_narrow_dlnT);
        !  4. else (wide): the Gaussian of g linear through g(m - 1), g(m), of mean Z* + 1/2 (Z* = m - g(m)/s,
        !     s = g(m) - g(m - 1)) and sigma^2 = -1/s, its <Z> and sigma from a model of g over the width
        !     (wide_moments); Gamma and Lambda linear between the integers around <Z> (WDB06rt's wide closure: the
        !     rates at the mean); d/d ln T (lg_wide); alpha the Gaussian estimate (recomb_gauss); dgauss = .true.:
        !     the Coulomb factors are the Gaussian ones (ratio 1);
        !  5. either width: where the tail of P(Z) toward Z = 0 carries alpha or the Coulomb factors, those from it
        !     (tail_sums; dgauss = .false.);
        !  6. sens (with st): the d/d ln S, d/d ln N of rtgroups_predict (narrow: d ln P from the cumulative photo/Up,
        !     continued on the tails as the d/d ln T, lg_narrow_sens; wide: the central pair's Gaussian, lg_wide),
        !     and st anchored as rtgroups_solve_bin does; an alpha from the tail is not predicted (st%atail).
        ! No Coulomb-ratio walk, no recombination fit (dust_interface may still fit an important wide bin). Only for
        ! the bins with >= 5 charges (rtgroups_lg_fits); the uniform-background table, dust_charge_moments and
        ! rtg_debug_check still use rtgroups_solve_bin. Z_guess outside [Zmin, Zmax - 1]: from the continuous root
        ! (find_root). dust_debug: the result checked (check_solve).
        implicit none
        integer, intent(in) :: ii, alpha_mode
        real(dp), intent(in) :: Np(:), egy(:), c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg, Z_guess, dlnT
        type(RTGResult), intent(out) :: r
        real(dp), intent(out) :: Dcl(ISRF_ND)
        logical, intent(out) :: dgauss
        logical, intent(in), optional :: with_D     ! the Coulomb factors (default .true.)
        type(RTGState), intent(inout), optional :: st   ! the warm state: anchored with sens
        logical, intent(in), optional :: sens
        type(CellState) :: cell
        type(LGWindow) :: w
        real(dp) :: lga(RTG_NRI), rec(CHK_NR)
        integer :: j

        if (any(rtg(ii)%egy_used /= egy(1:rtg(ii)%nG))) call rtgroups_set_group_energies(ii, egy)
#if NGSD > 0
        if (rtg(ii)%gsd .and. alpha_mode /= RTG_ALPHA_NONE .and. .not. rtg(ii)%zth_ok) call gsd_zth(ii)
#endif
        call set_cell(cell, ii, Np, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg)
#if NGSD > 0
        if (rtg(ii)%gsd) call pz_keep_cell(cell, ii, 2)
#endif
        w%want_dT = dlnT > 0d0
        w%want_alpha = alpha_mode /= RTG_ALPHA_NONE
        w%want_D = .true.
        if (present(with_D)) w%want_D = with_D
        w%want_sens = .false.
        if (present(sens) .and. present(st)) w%want_sens = sens
        w%klo = nint(rtg(ii)%Zmin)
        w%khi = nint(rtg(ii)%Zmax)
        w%nev = 0
        w%nouter = 0
        w%tail_used = .false.
        if (dust_debug) call rtgroups_record_inputs(rec, 1, ii, Np, egy, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg, &
                                                    Z_guess, dlnT, alpha_mode, w%want_D, w%want_sens)
        r%alpha = 0d0
        r%Lambda_auto = 0d0
        r%dZmean = 0d0; r%dZsigma = 0d0; r%dGamma = 0d0; r%dLambda = 0d0
        Dcl = 1d0
        dgauss = .false.

        ! 1-2. the mode of P(Z) and the window around it
        call lg_find_mode(cell, w, Z_guess)
        call lg_window(cell, w)
        r%discrete = w%sl < SIGMA_DISCRETE
        if (r%discrete) then
            ! 3. narrow: P(Z) on the window and its tails; its moments, rates, Coulomb factors, alpha, d/d ln T, sens
            call lg_narrow_P(w)
            call lg_narrow_rates(cell, w, r)
            if (w%want_D) call lg_narrow_coulomb(cell, w, Dcl)
            if (w%want_alpha) call lg_narrow_alpha(cell, w, r)
            if (w%want_dT) call lg_narrow_dlnT(cell, w, r)
            if (w%want_sens) call lg_narrow_sens(cell, w, r, st)
        else
            ! 4. wide: the Gaussian of the central pair, its moments from wide_moments, the rates, d/d ln T, sens
            call lg_wide(cell, w, r)
        end if
        ! 5. alpha and the Coulomb factors from the tail toward Z = 0 where it carries them (tail_sums on the window's
        !    increments, with wide_moments' outer nodes where used); else, for a wide P(Z), the Gaussian ones
        call tail_sums(cell, w%m, w%sl, (/(w%k0 + j, j = 0, w%nw - 2)/), w%gg(0:w%nw - 2), r%Zmean, w%want_alpha, &
                       w%want_D, w%tail_used, r%alpha, Dcl, w%kouter(1:w%nouter), w%gouter(1:w%nouter))
        if (.not. r%discrete) then
            dgauss = .not. (w%tail_used .and. w%want_D)
            if (w%want_alpha .and. .not. w%tail_used) then
                call recomb_gauss(cell, r%Zstar, r%Zsigma, lga)
                r%alpha = exp(lga)
                if (w%want_sens) st%alg = lga
            end if
        end if
        ! 6. st anchored at this solve, as rtgroups_solve_bin (rtgroups_predict)
        if (w%want_sens) then
            call anchor_state(cell, st, r, Np, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg)
            st%atail = w%tail_used .and. w%want_alpha
        end if
#if NGSD > 0
        if (rtg(ii)%gsd) then
            pz_k0 = w%k0
            pz_nw = w%nw
            pz_gg(0:w%nw - 2) = w%gg(0:w%nw - 2)
            pz_nouter = w%nouter
            pz_kouter(1:w%nouter) = w%kouter(1:w%nouter)
            pz_gouter(1:w%nouter) = w%gouter(1:w%nouter)
            pz_zs = r%Zstar
            pz_sg = r%Zsigma
        end if
#endif
        call lg_clear(w)
        if (dust_debug) call check_solve(rec, r, Dcl, w%want_D .and. .not. dgauss, &
                                         merge(TAIL_D_FLOOR, 0d0, w%tail_used .and. w%want_D), 0d0, 0d0)
    end subroutine rtgroups_solve_lg

    subroutine lg_need(cell, w, kq)
        ! LG5: the rates of charge kq in the window buffers (eval_int_k, with d/d ln T if wanted), once per solve
        implicit none
        type(CellState), intent(in) :: cell
        type(LGWindow), intent(inout) :: w
        integer, intent(in) :: kq
        if (lg_ev(kq - b_base)) return
        call eval_int_k(cell, kq, w%want_dT)
        lg_ev(kq - b_base) = .true.
        w%nev = w%nev + 1
        w%ev(w%nev) = kq - b_base
    end subroutine lg_need

    logical function lg_pos(cell, w, kq)
        ! LG5: g(kq) > 0, i.e. Up(kq) > Down(kq + 1) (both floored as in gwin)
        implicit none
        type(CellState), intent(in) :: cell
        type(LGWindow), intent(inout) :: w
        integer, intent(in) :: kq
        call lg_need(cell, w, kq)
        call lg_need(cell, w, kq + 1)
        lg_pos = max(b_up(kq - b_base), RTG_TINY) > max(b_dn(kq + 1 - b_base), RTG_TINY)
    end function lg_pos

    real(dp) function lg_g(kq)
        ! LG5: g(kq) = ln Up(kq) - ln Down(kq + 1) from the window buffers
        implicit none
        integer, intent(in) :: kq
        lg_g = log(max(b_up(kq - b_base), RTG_TINY)) - log(max(b_dn(kq + 1 - b_base), RTG_TINY))
    end function lg_g

    subroutine lg_clear(w)
        ! LG5: the buffer slots of this solve no longer evaluated (before b_base moves, and at the end)
        implicit none
        type(LGWindow), intent(inout) :: w
        integer :: i
        do i = 1, w%nev
            lg_ev(w%ev(i)) = .false.
        end do
        w%nev = 0
    end subroutine lg_clear

    subroutine lg_find_mode(cell, w, Z_guess)
        ! LG5 step 1: the mode w%m of P(Z), the smallest charge with g <= 0, from kg = floor(Z_guess) on the integers
        ! (the sign of g from lg_pos): the bracket kg, kg + 1 at once (a good guess), else a secant jump from the
        ! increments at kg, kg + 1, then lg_walk. b_base is set around kg; a walk that leaves the buffers starts again
        ! once from the continuous root (find_root), as does a guess outside [Zmin, Zmax - 1]; if that second walk
        ! leaves the buffers too, w%m is its kg (before the secant jump).
        implicit none
        type(CellState), intent(in) :: cell
        type(LGWindow), intent(inout) :: w
        real(dp), intent(in) :: Z_guess
        type(RTGState), save :: st_cold                   ! (save: no default initialisation per call)
        real(dp) :: zg, Zs, sigma, pair(4), g0, g1, zr
        integer :: kg, attempt
        logical :: ok
        zg = Z_guess
        do attempt = 1, 2
            if (.not. (zg >= rtg(cell%bin)%Zmin .and. zg <= rtg(cell%bin)%Zmax - 1d0)) then
                st_cold%valid = .false.
                call find_root(cell, zg, st_cold, Zs, sigma, pair)
                zg = Zs
            end if
            kg = min(max(floor(zg), w%klo), w%khi - 1)
            call lg_clear(w)
            b_base = kg - NBUF/2
            w%m = kg
            if (lg_pos(cell, w, kg)) then
                if (kg + 1 >= w%khi) then
                    w%m = w%khi                  ! g > 0 up to the last charge: the mode at Zmax
                    return
                else if (.not. lg_pos(cell, w, kg + 1)) then
                    w%m = kg + 1
                    return
                end if
            end if
            ! the secant jump toward the root, kept within the buffers' room for the widest window
            if (kg + 1 < w%khi) then
                g0 = lg_g(kg)
                call lg_need(cell, w, kg + 1)
                call lg_need(cell, w, kg + 2)
                g1 = lg_g(kg + 1)
                if (g1 < g0) then
                    zr = dble(kg) - g0/(g1 - g0)
                    zr = min(max(zr, dble(kg - NBUF/2 + LG_NWMAX + 4)), dble(kg + NBUF/2 - LG_NWMAX - 4))
                    kg = min(max(floor(zr), w%klo), w%khi - 1)
                end if
            end if
            call lg_walk(cell, w, kg, ok)
            if (ok .or. attempt == 2) return
            zg = -huge(1d0)
        end do
    end subroutine lg_find_mode

    subroutine lg_walk(cell, w, kg, ok)
        ! LG5: the mode from kg by steps 1, 2, 4, ... toward the sign change of g, then bisection of the bracket (khi
        ! if g > 0 up to Zmax - 1, klo if g <= 0 down to Zmin). ok = .false.: a step left the buffers' room for the
        ! widest window (w%m untouched)
        implicit none
        type(CellState), intent(in) :: cell
        type(LGWindow), intent(inout) :: w
        integer, intent(in) :: kg
        logical, intent(out) :: ok
        integer :: lo, hi, kk, step, mid
        logical :: found
        ok = .false.
        found = .false.
        step = 1
        if (lg_pos(cell, w, kg)) then
            lo = kg                              ! up: g(lo) > 0
            hi = w%khi
            do
                kk = min(kg + step, w%khi - 1)
                if (kk + 1 - b_base > NBUF - LG_NWMAX - 1) return
                if (.not. lg_pos(cell, w, kk)) then
                    hi = kk
                    found = .true.
                    exit
                end if
                lo = kk
                if (kk == w%khi - 1) exit
                step = 2*step
            end do
            if (.not. found) w%m = w%khi
        else
            hi = kg                              ! down: g(hi) <= 0
            lo = w%klo
            do
                kk = max(kg - step, w%klo)
                if (kk - b_base < LG_NWMAX + 1) return
                if (lg_pos(cell, w, kk)) then
                    lo = kk
                    found = .true.
                    exit
                end if
                hi = kk
                if (kk == w%klo) exit
                step = 2*step
            end do
            if (.not. found) w%m = w%klo
        end if
        ok = .true.
        if (.not. found) return
        do while (hi - lo > 1)
            mid = (lo + hi)/2
            if (lg_pos(cell, w, mid)) then
                lo = mid
            else
                hi = mid
            end if
        end do
        w%m = hi
    end subroutine lg_walk

    subroutine lg_window(cell, w)
        ! LG5 step 2: the window k0 .. k0 + nw - 1 around the mode, within the bin's charges, its increments gg (and
        ! their d/d ln T, dg); the central pair gg(tm - 1), gg(tm) (into and out of m), its slope sc (-1e-6 if not
        ! decreasing) and width sl. 5 charges, 7 where LG_SIG7 <= sl < SIGMA_DISCRETE and the bin has them (5 leave
        ! the tails' largest errors there)
        implicit none
        type(CellState), intent(in) :: cell
        type(LGWindow), intent(inout) :: w
        integer :: hw, j, kb
        hw = 2
        do
            w%nw = 2*hw + 1
            w%k0 = min(max(w%m - hw, w%klo), w%khi - w%nw + 1)
            do j = 0, w%nw - 1
                call lg_need(cell, w, w%k0 + j)
            end do
            do j = 0, w%nw - 2
                kb = w%k0 + j - b_base
                w%gg(j) = log(max(b_up(kb), RTG_TINY)) - log(max(b_dn(kb + 1), RTG_TINY))
                if (w%want_dT) w%dg(j) = b_dup(kb)/max(b_up(kb), RTG_TINY) - b_ddn(kb + 1)/max(b_dn(kb + 1), RTG_TINY)
            end do
            w%tm = min(max(w%m - w%k0, 1), w%nw - 2)
            w%sc = w%gg(w%tm) - w%gg(w%tm - 1)
            if (.not. (w%sc < 0d0)) w%sc = -1d-6
            w%sl = sqrt(-1d0/w%sc)
            if (hw == 2 .and. w%sl >= LG_SIG7 .and. w%sl < SIGMA_DISCRETE .and. w%khi - w%klo + 1 >= 7) then
                hw = 3
                cycle
            end if
            exit
        end do
    end subroutine lg_window

    subroutine lg_narrow_P(w)
        ! LG5 step 3: P(Z) of a narrow window, exact on the window from its increments, the tails by their geometric
        ! factors exp(g_edge + s_edge n) with the slope s_edge of the two increments at each edge (sc where those do
        ! not decrease), each down to LG_EPS of the window's peak (at most LG_TAIL charges); normalised. With
        ! d/d ln T: dlnp_T = d ln P / d ln T, the cumulative d g / d ln T continued on the tails the same way, centred
        ! on P (lg_narrow_dlnT and lg_narrow_sens read it so)
        implicit none
        type(LGWindow), intent(inout) :: w
        real(dp) :: lnp(0:LG_NWMAX - 1), lnp_max, s_lo, s_hi, ds_lo, ds_hi, step, fac, s
        integer :: nw, j, n
        nw = w%nw
        s_lo = w%gg(1) - w%gg(0)
        s_hi = w%gg(nw - 2) - w%gg(nw - 3)
        if (.not. (s_lo < 0d0)) s_lo = w%sc
        if (.not. (s_hi < 0d0)) s_hi = w%sc
        ds_lo = 0d0
        ds_hi = 0d0
        if (w%want_dT) then
            ds_lo = w%dg(1) - w%dg(0)
            ds_hi = w%dg(nw - 2) - w%dg(nw - 3)
        end if
        ! the window, relative to its peak
        lnp(0) = 0d0
        w%dlnp_T(0) = 0d0
        do j = 0, nw - 2
            lnp(j + 1) = lnp(j) + w%gg(j)
            if (w%want_dT) w%dlnp_T(j + 1) = w%dlnp_T(j) + w%dg(j)
        end do
        lnp_max = maxval(lnp(0:nw - 1))
        do j = 0, nw - 1
            w%p(j) = exp(lnp(j) - lnp_max)
        end do
        ! the upper tail: P(k + 1) = P(k) exp(gg(nw - 2) + s_hi n), up to Zmax
        w%jhi = nw - 1
        if (w%k0 + w%jhi < w%khi) then
            step = exp(w%gg(nw - 2) + s_hi)
            fac = exp(s_hi)
            do n = 1, LG_TAIL
                if (w%k0 + w%jhi + 1 > w%khi) exit
                if (w%p(w%jhi) < LG_EPS .and. step < 1d0) exit
                w%p(w%jhi + 1) = w%p(w%jhi)*step
                if (w%want_dT) w%dlnp_T(w%jhi + 1) = w%dlnp_T(w%jhi) + w%dg(nw - 2) + ds_hi*dble(n)
                w%jhi = w%jhi + 1
                step = step*fac
            end do
        end if
        ! the lower tail: P(k - 1) = P(k) exp(-gg(0) + s_lo n), down to Zmin
        w%jlo = 0
        if (w%k0 > w%klo) then
            step = exp(-w%gg(0) + s_lo)
            fac = exp(s_lo)
            do n = 1, LG_TAIL
                if (w%k0 + w%jlo - 1 < w%klo) exit
                if (w%p(w%jlo) < LG_EPS .and. step < 1d0) exit
                w%p(w%jlo - 1) = w%p(w%jlo)*step
                if (w%want_dT) w%dlnp_T(w%jlo - 1) = w%dlnp_T(w%jlo) - (w%dg(0) - ds_lo*dble(n))
                w%jlo = w%jlo - 1
                step = step*fac
            end do
        end if
        s = sum(w%p(w%jlo:w%jhi))
        w%p(w%jlo:w%jhi) = w%p(w%jlo:w%jhi)/s
        if (.not. w%want_dT) return
        s = 0d0
        do j = w%jlo, w%jhi
            s = s + w%p(j)*w%dlnp_T(j)
        end do
        w%dlnp_T(w%jlo:w%jhi) = w%dlnp_T(w%jlo:w%jhi) - s
    end subroutine lg_narrow_P

    subroutine lg_rates_at(w, j, gam, lam, dlam)
        ! LG5: Gamma, Lambda (and d Lambda / d ln T) at window index j, continued linearly beyond the window
        implicit none
        type(LGWindow), intent(in) :: w
        integer, intent(in) :: j
        real(dp), intent(out) :: gam, lam, dlam
        integer :: kb
        real(dp) :: x
        dlam = 0d0
        if (j < 0) then
            kb = w%k0 - b_base
            x = dble(j)
            gam = max(b_gam(kb) + (b_gam(kb + 1) - b_gam(kb))*x, 0d0)
            lam = b_lam(kb) + (b_lam(kb + 1) - b_lam(kb))*x
            if (w%want_dT) dlam = b_dlam(kb) + (b_dlam(kb + 1) - b_dlam(kb))*x
        else if (j > w%nw - 1) then
            kb = w%k0 + w%nw - 1 - b_base
            x = dble(j - (w%nw - 1))
            gam = max(b_gam(kb) + (b_gam(kb) - b_gam(kb - 1))*x, 0d0)
            lam = b_lam(kb) + (b_lam(kb) - b_lam(kb - 1))*x
            if (w%want_dT) dlam = b_dlam(kb) + (b_dlam(kb) - b_dlam(kb - 1))*x
        else
            kb = w%k0 + j - b_base
            gam = b_gam(kb)
            lam = b_lam(kb)
            if (w%want_dT) dlam = b_dlam(kb)
        end if
    end subroutine lg_rates_at

    subroutine lg_narrow_rates(cell, w, r)
        ! LG5 step 3: the moments of a narrow P(Z); Gamma and Lambda over it (lg_rates_at, kept per charge for d/d ln T
        ! and sens); Z*, the root of g interpolated between the integers of the window (as root_on_window); the
        ! autoionisation of P(Zmin)
        implicit none
        type(CellState), intent(in) :: cell
        type(LGWindow), intent(inout) :: w
        type(RTGResult), intent(inout) :: r
        real(dp) :: mu, m2, x, EA, arrive2, je, dje
        integer :: j
        mu = 0d0
        m2 = 0d0
        r%Gamma = 0d0
        r%Lambda = 0d0
        do j = w%jlo, w%jhi
            x = dble(w%k0 + j)
            mu = mu + w%p(j)*x
            m2 = m2 + w%p(j)*x*x
            call lg_rates_at(w, j, w%gam(j), w%lam(j), w%dlam(j))
            r%Gamma = r%Gamma + w%p(j)*w%gam(j)
            r%Lambda = r%Lambda + w%p(j)*w%lam(j)
        end do
        r%Zmean = mu
        r%Zsigma = sqrt(max(m2 - mu*mu, 0d0))
        r%Zstar = dble(w%k0 + w%tm) + w%gg(w%tm - 1)/(w%gg(w%tm - 1) - w%gg(w%tm)) - 1d0
        r%Zstar = min(max(r%Zstar, rtg(cell%bin)%Zmin), rtg(cell%bin)%Zmax - 1d0)     ! as WDB06rt's root
        if (w%k0 + w%jlo == w%klo) then
            EA = electron_affinity(cell%bin, rtg(cell%bin)%Zmin)
            arrive2 = RTG_PI*rtg(cell%bin)%a**2*cell%ne*cell%ve
            je = ds87_J(rtg(cell%bin)%Zmin, -1d0, cell%tau_e, dje)
            r%Lambda_auto = w%p(w%jlo)*arrive2*je*EA*RTG_EV2ERG
        end if
    end subroutine lg_narrow_rates

    subroutine lg_narrow_coulomb(cell, w, Dcl)
        ! LG5 step 3: the Coulomb factors of the impactor charges -1, 1, 2, 3 (ISRF_DCHARGE) over a narrow P(Z):
        ! attractive 1 + |k j| C1, neutral 1 + |j| (pi C1 / 2)^1/2, repulsive exp(-|k j| C1) = qk^|j|, with
        ! qk = exp(-|k| C1) by running products away from k = 0
        implicit none
        type(CellState), intent(in) :: cell
        type(LGWindow), intent(in) :: w
        real(dp), intent(out) :: Dcl(ISRF_ND)
        real(dp) :: C1, sq, q1, qk
        integer :: j, k
        C1 = RTG_ESTATC**2/(RTG_KB*cell%T*rtg(cell%bin)%a)
        sq = sqrt(RTG_PI*C1/2d0)
        q1 = 0d0
        if (C1 < 745d0) q1 = exp(-C1)
        Dcl = 0d0
        qk = 1d0
        do j = max(w%jlo, -w%k0 + 1), w%jhi                ! k > 0
            k = w%k0 + j
            if (j == max(w%jlo, -w%k0 + 1)) then
                qk = q1**k
            else
                qk = qk*q1
            end if
            Dcl(1) = Dcl(1) + w%p(j)*(1d0 + dble(k)*C1)
            Dcl(2) = Dcl(2) + w%p(j)*qk
            Dcl(3) = Dcl(3) + w%p(j)*qk*qk
            Dcl(4) = Dcl(4) + w%p(j)*qk*qk*qk
        end do
        do j = min(w%jhi, -w%k0 - 1), w%jlo, -1            ! k < 0
            k = w%k0 + j
            if (j == min(w%jhi, -w%k0 - 1)) then
                qk = q1**(-k)
            else
                qk = qk*q1
            end if
            Dcl(1) = Dcl(1) + w%p(j)*qk
            Dcl(2) = Dcl(2) + w%p(j)*(1d0 - dble(k)*C1)
            Dcl(3) = Dcl(3) + w%p(j)*(1d0 - 2d0*dble(k)*C1)
            Dcl(4) = Dcl(4) + w%p(j)*(1d0 - 3d0*dble(k)*C1)
        end do
        if (w%jlo <= -w%k0 .and. -w%k0 <= w%jhi) then       ! k = 0
            Dcl(1) = Dcl(1) + w%p(-w%k0)*(1d0 + sq)
            Dcl(2) = Dcl(2) + w%p(-w%k0)*(1d0 + sq)
            Dcl(3) = Dcl(3) + w%p(-w%k0)*(1d0 + 2d0*sq)
            Dcl(4) = Dcl(4) + w%p(-w%k0)*(1d0 + 3d0*sq)
        end if
    end subroutine lg_narrow_coulomb

    subroutine lg_narrow_alpha(cell, w, r)
        ! LG5 step 3: the grain-assisted recombination over a narrow P(Z) (case-A thresholds; the capture rates b_A on
        ! the window, ds87_J_int on the tails)
        implicit none
        type(CellState), intent(in) :: cell
        type(LGWindow), intent(in) :: w
        type(RTGResult), intent(inout) :: r
        real(dp) :: x, capture
        integer :: j, i
        do j = w%jlo, w%jhi
            x = dble(w%k0 + j)
            if (j >= 0 .and. j <= w%nw - 1) then
                capture = b_A(w%k0 + j - b_base)
            else
                capture = cell%geoA*ds87_J_int(cell, x, abs(w%k0 + j), 1d0, cell%tau_ion(1))
            end if
            do i = 1, RTG_NRI
                if (x <= rtg(cell%bin)%Zth(i)) r%alpha(i) = r%alpha(i) + w%p(j)*capture
            end do
        end do
        r%alpha = r%alpha/sqrt(RI_MASS)
    end subroutine lg_narrow_alpha

    subroutine lg_narrow_dlnT(cell, w, r)
        ! LG5 step 3: d/d ln T of <Z>, sigma, Gamma and Lambda of a narrow P(Z), from d ln P / d ln T (dlnp_T) and the
        ! rates' own d Lambda / d ln T
        implicit none
        type(CellState), intent(in) :: cell
        type(LGWindow), intent(in) :: w
        type(RTGResult), intent(inout) :: r
        real(dp) :: dvar, x, je, dje
        integer :: j
        dvar = 0d0
        do j = w%jlo, w%jhi
            x = dble(w%k0 + j)
            r%dZmean = r%dZmean + w%p(j)*w%dlnp_T(j)*x
            dvar = dvar + w%p(j)*w%dlnp_T(j)*x*x
            r%dGamma = r%dGamma + w%p(j)*w%dlnp_T(j)*w%gam(j)
            r%dLambda = r%dLambda + w%p(j)*(w%dlnp_T(j)*w%lam(j) + w%dlam(j))
        end do
        if (r%Lambda_auto /= 0d0) then
            je = ds87_J(rtg(cell%bin)%Zmin, -1d0, cell%tau_e, dje)
            r%dLambda = r%dLambda + r%Lambda_auto*(w%dlnp_T(w%jlo) + 0.5d0 + dje)
        end if
        dvar = dvar - 2d0*r%Zmean*r%dZmean
        if (r%Zsigma > 0d0) r%dZsigma = 0.5d0*dvar/r%Zsigma
    end subroutine lg_narrow_dlnT

    subroutine lg_narrow_sens(cell, w, r, st)
        ! LG5 step 6, a narrow P(Z): d ln P / d ln S (dlnp_S) from the cumulative dg/d ln S = photo/Up of the window,
        ! continued on the tails as the d/d ln T (d ln P / d ln N = minus that: Down ~ n_e); the d/d ln S, N of <Z>,
        ! sigma, Gamma ~ S and Lambda ~ N at fixed charge; st%adla, d ln alpha_i / d ln S, N, T over P(Z) A(Z) at or
        ! below Zth_i (A ~ T^1/2 J~(Z, 1)), with d/d ln T and alpha (its d/d ln T part from dlnp_T, which lg_narrow_P
        ! has centred)
        implicit none
        type(CellState), intent(in) :: cell
        type(LGWindow), intent(inout) :: w
        type(RTGResult), intent(inout) :: r
        type(RTGState), intent(inout) :: st
        real(dp) :: dgs, dgs1, dsls, s, dvS, x, sw, cb, capture, dlj
        integer :: nw, j, i, kb
        nw = w%nw
        w%dlnp_S(0) = 0d0
        do j = 0, nw - 2
            kb = w%k0 + j - b_base
            w%dlnp_S(j + 1) = w%dlnp_S(j) + b_ph(kb)/max(b_up(kb), RTG_TINY)
        end do
        dgs = b_ph(w%k0 + nw - 2 - b_base)/max(b_up(w%k0 + nw - 2 - b_base), RTG_TINY)
        dgs1 = b_ph(w%k0 + nw - 3 - b_base)/max(b_up(w%k0 + nw - 3 - b_base), RTG_TINY)
        dsls = dgs - dgs1
        do j = nw, w%jhi
            w%dlnp_S(j) = w%dlnp_S(j - 1) + dgs + dsls*dble(j - nw + 1)
        end do
        dgs = b_ph(w%k0 - b_base)/max(b_up(w%k0 - b_base), RTG_TINY)
        dgs1 = b_ph(w%k0 + 1 - b_base)/max(b_up(w%k0 + 1 - b_base), RTG_TINY)
        dsls = dgs1 - dgs
        do j = -1, w%jlo, -1
            w%dlnp_S(j) = w%dlnp_S(j + 1) - (dgs - dsls*dble(-j))
        end do
        s = 0d0
        do j = w%jlo, w%jhi
            s = s + w%p(j)*w%dlnp_S(j)
        end do
        w%dlnp_S(w%jlo:w%jhi) = w%dlnp_S(w%jlo:w%jhi) - s
        r%dZmean_S = 0d0
        dvS = 0d0
        r%dGamma_S = 0d0
        r%dLambda_S = 0d0
        do j = w%jlo, w%jhi
            x = dble(w%k0 + j)
            r%dZmean_S = r%dZmean_S + w%p(j)*w%dlnp_S(j)*x
            dvS = dvS + w%p(j)*w%dlnp_S(j)*x*x
            r%dGamma_S = r%dGamma_S + w%p(j)*w%dlnp_S(j)*w%gam(j)
            r%dLambda_S = r%dLambda_S + w%p(j)*w%dlnp_S(j)*w%lam(j)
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
            r%dLambda_S = r%dLambda_S + r%Lambda_auto*w%dlnp_S(w%jlo)
            r%dLambda_N = r%dLambda_N + r%Lambda_auto*(1d0 - w%dlnp_S(w%jlo))
        end if
        st%adla = 0d0
        if (.not. (w%want_alpha .and. w%want_dT)) return
        do i = 1, RTG_NRI
            sw = 0d0
            do j = w%jlo, w%jhi
                x = dble(w%k0 + j)
                if (x > rtg(cell%bin)%Zth(i)) cycle
                if (j >= 0 .and. j <= nw - 1) then
                    capture = b_A(w%k0 + j - b_base)
                    dlj = b_dA(w%k0 + j - b_base)
                else
                    capture = cell%geoA*ds87_J_int(cell, x, abs(w%k0 + j), 1d0, cell%tau_ion(1), dlj)
                    dlj = 0.5d0 + dlj
                end if
                cb = w%p(j)*capture
                sw = sw + cb
                st%adla(i, 1) = st%adla(i, 1) + cb*w%dlnp_S(j)
                st%adla(i, 2) = st%adla(i, 2) - cb*w%dlnp_S(j)
                st%adla(i, 3) = st%adla(i, 3) + cb*(w%dlnp_T(j) + dlj)
            end do
            if (sw > 0d0) st%adla(i, :) = st%adla(i, :)/sw
        end do
    end subroutine lg_narrow_sens

    subroutine lg_wide(cell, w, r)
        ! LG5 step 4, a wide P(Z): the Gaussian of the central pair (mean Z* + 1/2 = m - g(m)/sc + 1/2, sigma^2 =
        ! -1/sc), its <Z> and sigma from wide_moments where it can be made (Z* stays the Gaussian's), within the bin's
        ! charges; Gamma and Lambda linear between the window's integers around <Z>. d/d ln T, and with sens the
        ! d/d ln S, N, of the Gaussian: its mean moves with dg at m - 1, m (d/d ln T from the buffers, dg/d ln S =
        ! photo/Up, dg/d ln N = -that: Down ~ n_e), Gamma and Lambda along their slope
        implicit none
        type(CellState), intent(in) :: cell
        type(LGWindow), intent(inout) :: w
        type(RTGResult), intent(inout) :: r
        real(dp) :: gb, mu, var, fr, dgb, dsc, dmu, dvar, dgs, dgs1
        integer :: j, kb, km
        logical :: moments_used
        gb = w%gg(w%tm)
        mu = 0.5d0 - gb/w%sc
        var = -1d0/w%sc
        r%Zmean = dble(w%k0 + w%tm) + mu
        r%Zsigma = sqrt(var)
        r%Zstar = r%Zmean - 0.5d0
        call wide_moments(cell, w%k0 + w%tm, w%gg(w%tm - 1), gb, w%sl, r%Zmean, r%Zsigma, moments_used, w%kouter, &
                          w%gouter)
        if (moments_used) w%nouter = 2
        ! within the bin's charges (the mode at Zmin or Zmax: the Gaussian's mean is not bounded)
        r%Zmean = min(max(r%Zmean, rtg(cell%bin)%Zmin), rtg(cell%bin)%Zmax)
        r%Zstar = min(max(r%Zstar, rtg(cell%bin)%Zmin), rtg(cell%bin)%Zmax - 1d0)
        j = min(max(floor(r%Zmean) - w%k0, 0), w%nw - 2)
        fr = r%Zmean - dble(w%k0 + j)
        kb = w%k0 + j - b_base
        r%Gamma = max((1d0 - fr)*b_gam(kb) + fr*b_gam(kb + 1), 0d0)
        r%Lambda = (1d0 - fr)*b_lam(kb) + fr*b_lam(kb + 1)
        if (w%want_dT) then
            dgb = w%dg(w%tm)
            dsc = w%dg(w%tm) - w%dg(w%tm - 1)
            dmu = -dgb/w%sc + gb*dsc/(w%sc*w%sc)
            dvar = dsc/(w%sc*w%sc)
            r%dZmean = dmu
            r%dZsigma = 0.5d0*dvar/sqrt(var)
            r%dGamma = (b_gam(kb + 1) - b_gam(kb))*dmu
            r%dLambda = (b_lam(kb + 1) - b_lam(kb))*dmu + (1d0 - fr)*b_dlam(kb) + fr*b_dlam(kb + 1)
        end if
        if (w%want_sens) then
            km = w%k0 + w%tm - b_base
            dgs = b_ph(km)/max(b_up(km), RTG_TINY)
            dgs1 = b_ph(km - 1)/max(b_up(km - 1), RTG_TINY)
            r%dZmean_S = -dgs/w%sc + gb*(dgs - dgs1)/(w%sc*w%sc)
            r%dZmean_N = -r%dZmean_S
            r%dZsigma_S = 0.5d0*((dgs - dgs1)/(w%sc*w%sc))/sqrt(var)
            r%dZsigma_N = -r%dZsigma_S
            r%dGamma_S = (b_gam(kb + 1) - b_gam(kb))*r%dZmean_S + r%Gamma
            r%dGamma_N = (b_gam(kb + 1) - b_gam(kb))*r%dZmean_N
            r%dLambda_S = (b_lam(kb + 1) - b_lam(kb))*r%dZmean_S
            r%dLambda_N = (b_lam(kb + 1) - b_lam(kb))*r%dZmean_N + r%Lambda
        end if
#if NGSD > 0
        if (rtg(cell%bin)%gsd .and. gsd_charge_gh3) call gsd_wide_gh3(cell, r%Zmean, r%Zsigma, r%Gamma, r%Lambda)
#endif
    end subroutine lg_wide

    ! ------------------------------------------------ dust_debug: the check of each charge solve
    subroutine rtgroups_record_inputs(rec, kind, ii, Np, egy, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg, Z_guess, dlnT, &
                                      alpha_mode, want_D, sens, st)
        ! dust_debug: the inputs of a charge solve into its record (lgx_bench's layout, tests/dust_charge/README.md):
        ! 1 kind (0 rtgroups_solve_bin, 1 rtgroups_solve_lg), 2 bin, 3 dlnT, 5 T, 6 ne, 7-9 n(H+, He+, He++), 10 c_red,
        ! 11 G0_bg, 12 Z_guess, 13-20 Np, 21-28 egy (8 groups: truncated or padded with 0), 29-34 st on entry (valid,
        ! discrete, Z*, wlo, whi, sigma), 35 sens, 36 the Coulomb factors wanted, 37 alpha_mode; 38-39 0
        implicit none
        real(dp), intent(out) :: rec(CHK_NR)
        integer, intent(in) :: kind, ii, alpha_mode
        real(dp), intent(in) :: Np(:), egy(:), c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg, Z_guess, dlnT
        logical, intent(in) :: want_D
        logical, intent(in), optional :: sens
        type(RTGState), intent(in), optional :: st
        integer :: n
        rec = 0d0
        rec(1:12) = (/dble(kind), dble(ii), dlnT, 0d0, T, ne, n_Hp, n_Hep, n_Hepp, c_red, G0_bg, Z_guess/)
        n = min(rtg(ii)%nG, 8)
        rec(13:12 + n) = Np(1:n)
        rec(21:20 + n) = egy(1:n)
        if (present(st)) rec(29:34) = (/merge(1d0, 0d0, st%valid), merge(1d0, 0d0, st%discrete), st%Zstar, st%wlo, &
                                       st%whi, st%Zsigma/)
        if (present(sens)) rec(35) = merge(1d0, 0d0, sens)
        rec(36) = merge(1d0, 0d0, want_D)
        rec(37) = dble(alpha_mode)
    end subroutine rtgroups_record_inputs

    subroutine rtgroups_record_result(rec, r, D, D_abs, wlo, whi)
        ! the result of a charge solve into its record (dust_debug's check_solve; lgx_bench's replay compares its own
        ! result so): 4 D_abs, 40-49 Zmean Zsigma Gamma Lambda Lambda_auto Zstar dZmean dZsigma dGamma dLambda,
        ! 50 discrete, 51-58 dZmean_S dZsigma_S dGamma_S dLambda_S dZmean_N dZsigma_N dGamma_N dLambda_N, 59-62 the
        ! Coulomb factors D of impactor charges -1, 1, 2, 3 (D_abs: the factors themselves, else a ratio over the
        ! Gaussian ones), 63-64 the window wlo, whi of a discrete WDB06rt P(Z) (else 0); 65-68 0
        implicit none
        real(dp), intent(inout) :: rec(CHK_NR)
        type(RTGResult), intent(in) :: r
        real(dp), intent(in) :: D(ISRF_ND), wlo, whi
        logical, intent(in) :: D_abs
        rec(4) = merge(1d0, 0d0, D_abs)
        rec(40:50) = (/r%Zmean, r%Zsigma, r%Gamma, r%Lambda, r%Lambda_auto, r%Zstar, r%dZmean, r%dZsigma, r%dGamma, &
                       r%dLambda, merge(1d0, 0d0, r%discrete)/)
        rec(51:58) = (/r%dZmean_S, r%dZsigma_S, r%dGamma_S, r%dLambda_S, r%dZmean_N, r%dZsigma_N, r%dGamma_N, &
                       r%dLambda_N/)
        rec(59:62) = D
        rec(63:64) = (/wlo, whi/)
        rec(65:68) = 0d0
    end subroutine rtgroups_record_result

    subroutine check_solve(rec, r, D, D_abs, D_floor, wlo, whi)
        ! dust_debug: the consistency of a charge solve's result r: every output finite; Zmin <= <Z> <= Zmax;
        ! sigma >= 0; Gamma and alpha >= 0 (not Lambda: it is net of the secondary electrons' energy, and the
        ! autoionisation's EA(Zmin) can be < 0); the Coulomb factors D >= D_floor (the solve's: TAIL_D_FLOOR for
        ! tail_sums', else 0). (A P(Z) is normalised just before its moments are taken: a broken sum shows as
        ! non-finite outputs.) A failure: the record (rec: the inputs, rtgroups_record_inputs; the result,
        ! rtgroups_record_result) appended to charge_check_<rank>.bin and a warning, at most CHK_MAX per rank (a file
        ! that cannot be written: the warnings only); a NaN stops the run.
        use amr_commons, only: myid
        implicit none
        real(dp), intent(inout) :: rec(CHK_NR)
        type(RTGResult), intent(in) :: r
        real(dp), intent(in) :: D(ISRF_ND), D_floor, wlo, whi
        logical, intent(in) :: D_abs
        character(len=200) :: fails, where
        character(len=40) :: fname
        logical :: nan
        integer :: ii, ios
        integer(kind=8) :: nbytes
        ii = nint(rec(2))
        call rtgroups_record_result(rec, r, D, D_abs, wlo, whi)
        fails = ''
        if (.not. (all(abs(rec(40:64)) <= huge(1d0)) .and. all(abs(r%alpha) <= huge(1d0)))) &
            fails = trim(fails)//', not finite'
        if (.not. (r%Zmean >= rtg(ii)%Zmin .and. r%Zmean <= rtg(ii)%Zmax)) &
            fails = trim(fails)//', <Z> outside [Zmin, Zmax]'
        if (.not. (r%Zsigma >= 0d0)) fails = trim(fails)//', sigma < 0'
        if (.not. (r%Gamma >= 0d0)) fails = trim(fails)//', Gamma < 0'
        if (.not. all(r%alpha >= 0d0)) fails = trim(fails)//', alpha < 0'
        if (.not. all(D >= D_floor)) fails = trim(fails)//', Coulomb factors below their floor'
        if (len_trim(fails) == 0) return
        nan = any(rec(40:64) /= rec(40:64)) .or. any(r%alpha /= r%alpha)
        chk_count = chk_count + 1
        if (chk_count <= CHK_MAX) then
            write(fname, '(A,I5.5,A)') 'charge_check_', myid, '.bin'
            if (chk_count == 1) then
                ! appended to: a restarted run keeps the records of the runs before it
                open(newunit=chk_unit, file=trim(fname), access='stream', form='unformatted', status='unknown', &
                     position='append', action='write', iostat=ios)
                chk_writable = ios == 0
                if (.not. chk_writable) write(*,'(3A)') ' CALIMA charge check: cannot open ', trim(fname), &
                    '; the failures are reported, not recorded'
                if (rtg(ii)%nG /= 8) write(*,'(A,I3,A)') ' CALIMA charge check: ', rtg(ii)%nG, &
                    ' photon groups, the records hold 8: they cannot be replayed exactly'
            end if
            where = ''
            if (chk_writable) then
                write(chk_unit, iostat=ios) rec
                if (ios == 0) flush(chk_unit, iostat=ios)
                if (ios == 0) inquire(unit=chk_unit, size=nbytes, iostat=ios)
                if (ios == 0) then
                    write(where, '(A,I0,2A)') ': its inputs are record ', nbytes/(8*CHK_NR), ' of ', trim(fname)
                else
                    chk_writable = .false.
                    write(*,'(3A)') ' CALIMA charge check: cannot write ', trim(fname), &
                        '; the failures are reported, not recorded'
                end if
            end if
            write(*,'(3A,I3,4A)') ' CALIMA charge check: ', trim(merge('LG5    ', 'WDB06rt', nint(rec(1)) == 1)), &
                ' solve of bin ', ii, ' fails (', trim(fails(3:)), ')', trim(where)
            write(*,'(A,5ES12.4)') '   <Z>, sigma, Gamma, Lambda, Lambda_auto = ', r%Zmean, r%Zsigma, r%Gamma, &
                r%Lambda, r%Lambda_auto
            if (chk_count == CHK_MAX) write(*,'(A,I4,A)') ' CALIMA charge check: ', CHK_MAX, &
                ' failures on this rank; no more are reported'
        end if
        if (nan) then
            write(*,'(A)') ' CALIMA charge check: NaN in a charge solve; stopping (replay: tests/dust_charge/README.md)'
            flush(6)
            call clean_stop
        end if
    end subroutine check_solve

    subroutine rtgroups_refine_alpha(ii, Np, egy, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg, r)
        ! The fitted recombination of a wide P(Z) (r from rtgroups_solve_bin of the same cell),
        ! for the bins dust_interface finds important (pyCALIMA refine_recombination)
        implicit none
        type(CellState) :: cell
        integer, intent(in) :: ii
        real(dp), intent(in) :: Np(:), egy(:), c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg
        type(RTGResult), intent(inout) :: r
        if (any(rtg(ii)%egy_used /= egy(1:rtg(ii)%nG))) call rtgroups_set_group_energies(ii, egy)
#if NGSD > 0
        if (rtg(ii)%gsd .and. .not. rtg(ii)%zth_ok) call gsd_zth(ii)
#endif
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
        ! With NGSD=1 the weights' C1 and the Gaussian are at the radius of the bin's solve, its area node
        ! rtg(ii)%a (the mirror's coulomb_factors at the node radius), not at asize.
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
#if NGSD > 0
        ! NGSD=1: at the bin's area node (rtgroups_gsd_node), as the Gaussian below
        C1 = e2instatC / (kB * T * rtg(ii)%a)
#else
        C1 = e2instatC / (kB * T * dustbins_props(ii)%asize_cm)
#endif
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
#if NGSD > 0
        call compute_Coulomb_focusing_ions(ii, T, Zmean, Zsigma, 3, Dg, a_cm=rtg(ii)%a)
#else
        call compute_Coulomb_focusing_ions(ii, T, Zmean, Zsigma, 3, Dg)
#endif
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

#if NGSD > 0
    ! ======================================================== NGSD=1: the area-node charge (RAMSES process 5)
    ! (CALIMA_GSD_dev studies/ramses_p5_20261130, DESIGN.md section 2.3.) The radius tables of the GSD chains,
    ! gsd_charging_Chain_NN_Rjj.dat in gsd_tables_dir (pyCALIMA gsd.export_ramses), are WDB06rt tables of this
    ! module's format at radii from edge to edge of every bin of a chain (neighbouring bins share their edge radius);
    ! rtgroups_gsd_read keeps them in rtr. A chain's bin is a rtg entry with gsd set (rtgroups_gsd_bins), over the
    ! radius tables of its radii. Before each solve, rtgroups_gsd_node puts the bin's area node a* in it:
    !  - the two radius tables bracketing a* (pyCALIMA gsd.charging.AreaNodeCharging.table_at), w = ln(a*/a_lo) /
    !    ln(a_hi/a_lo) and the area factors cl = a*^2 (1 - w)/a_lo^2, ch = a*^2 w/a_hi^2;
    !  - the analytic parts at a*: Zmin and Zmax (rt_group_charging._charge_bounds), the WD01 sticking, the case-A
    !    recombination thresholds and the charges where IP(a*, Z) crosses the group edges and the Mathis breaks
    !    (recombination_thresholds, GroupChargingTable's edges): the largest integer Z with IP(a*, Z) <= E, from
    !    IP's inversion (linear in Z on either side of Z = 0) checked on the integers, where pyCALIMA bisects.
    ! The kernels at a* are then the radius tables' blend per unit area at fixed potential, and the hot-gas tables
    ! their blend in ln a (gsd.charging.blend_table). gsd_fill (from u_index) forms a U node on first use in a solve:
    ! the group-collapsed K_g, H_g (both radius tables collapsed at the run's group energies, gsd_collapse) and
    ! K_bg, H_bg as cl y_lo + ch y_hi, their PCHIP slopes from the blended values (pchip_slopes' rule), and delta,
    ! Ptr, fcool, Ebar as (1 - w) y_lo + w y_hi at the log T columns khb .. khb + 2 (the cell's two and the next,
    ! for the solve's T(1 + dlnT)); a solve visits tens of the 401 nodes. The mirror, GroupChargingTable(
    ! blend_table(lo, hi, a*), egy), collapses and forms its slopes after the blend: the same to round-off, the
    ! collapse being linear. A GSD bin keeps no CH3 caches (U(Z) moves with a*): its kernels at an integer charge are
    ! those at its U (kernels), its theta(nu) computed (ds87_J_int, ds87_JL_e_int).

    subroutine rtgroups_gsd_read(nfile, fname, groupL0, groupL1, nGroups)
        ! Read the nfile radius tables fname(1:nfile) into rtr(1:nfile) (node-shared K, H and hot-gas tables with
        ! shared_tables, as init_dust_charging_rtgroups) and check them against the run's photon groups. The
        ! material must be graphite (1) or silicate (2): the materials of this module's IP and electron affinity.
        use amr_commons, only: myid
        use node_shared, only: node_reader, node_bcast_i, node_bcast_r8, node_alloc_r8_3
        implicit none
        integer, intent(in) :: nfile, nGroups
        character(len=*), intent(in) :: fname(nfile)
        real(dp), intent(in) :: groupL0(nGroups), groupL1(nGroups)
        integer :: ir, g, it, istat, ver, iu, q
        integer :: ibuf(6)
        real(dp) :: rbuf(4)
        real(dp), allocatable :: col(:)
        character(len=512) :: line

        if (allocated(rtr)) deallocate(rtr)
        allocate(rtr(1:nfile))
        do ir = 1, nfile
            associate (t => rtr(ir))
            iu = 27
            if (node_reader()) then
                open(iu, file=trim(fname(ir)), status='old', action='read', iostat=istat)
                if (istat /= 0) then
                    if (myid == 1) write(*,*) 'CALIMA GSD: cannot open the radius table ', trim(fname(ir)), &
                        ' (pyCALIMA gsd.export_ramses)'
                    call clean_stop
                end if
                do
                    read(iu, '(A)', err=91, end=91) line
                    if (line(1:1) /= '#') exit
                end do
                read(line, *, err=91, end=91) ver, t%material, t%a, t%W, t%Zmin, t%Zmax
                read(iu, *, err=91, end=91) t%nG, t%nU, t%nTs, t%nTh
            end if
            ibuf = (/ver, t%material, t%nG, t%nU, t%nTs, t%nTh/)
            rbuf = (/t%a, t%W, t%Zmin, t%Zmax/)
            call node_bcast_i(ibuf, 6)
            call node_bcast_r8(rbuf, 4)
            ver = ibuf(1) ; t%material = ibuf(2) ; t%nG = ibuf(3) ; t%nU = ibuf(4) ; t%nTs = ibuf(5) ; t%nTh = ibuf(6)
            t%a = rbuf(1) ; t%W = rbuf(2) ; t%Zmin = rbuf(3) ; t%Zmax = rbuf(4)
            if (t%nG /= nGroups .or. ver < 3 .or. (t%material /= 1 .and. t%material /= 2) .or. t%nTh < 3) then
                if (myid == 1) write(*,'(A,A,A,4I6)') ' CALIMA GSD: ', trim(fname(ir)), &
                    ' must be format >= 3, graphite or silicate, the run''s groups, >= 3 hot-gas temperatures '// &
                    '(format, material, groups, nTh):', ver, t%material, t%nG, t%nTh
                call clean_stop
            end if
            allocate(t%L0(t%nG), t%L1(t%nG), t%U(t%nU), t%lTs(t%nTs), t%egy(t%nTs,t%nG), t%lTh(t%nTh))
            call node_alloc_r8_3(t%K, t%nU, t%nTs, t%nG)
            call node_alloc_r8_3(t%H, t%nU, t%nTs, t%nG)
            call node_alloc_r8_3(t%hT, 4, t%nTh, t%nU)
            allocate(t%KgT(t%nG,t%nU), t%HgT(t%nG,t%nU), t%egy_used(t%nG), t%Kbg(t%nU), t%Hbg(t%nU), col(t%nU))
            if (node_reader()) then
                read(iu, *, err=91, end=91) t%L0
                read(iu, *, err=91, end=91) t%L1
                read(iu, *, err=91, end=91) t%U
                read(iu, *, err=91, end=91) t%lTs
                do g = 1, t%nG
                    read(iu, *, err=91, end=91) t%egy(:,g)
                end do
                do g = 1, t%nG
                    do it = 1, t%nTs
                        read(iu, *, err=91, end=91) t%K(:,it,g)
                    end do
                end do
                do g = 1, t%nG
                    do it = 1, t%nTs
                        read(iu, *, err=91, end=91) t%H(:,it,g)
                    end do
                end do
                read(iu, *, err=91, end=91) t%lTh
                do q = 1, 4
                    do it = 1, t%nTh
                        read(iu, *, err=91, end=91) col
                        t%hT(q,it,:) = col
                    end do
                end do
                read(iu, *, err=91, end=91) t%Kbg
                read(iu, *, err=91, end=91) t%Hbg
                read(iu, *, err=91, end=91) t%Zth
                close(iu)
            end if
            deallocate(col)
            call node_bcast_r8(t%L0, t%nG)
            call node_bcast_r8(t%L1, t%nG)
            call node_bcast_r8(t%U, t%nU)
            call node_bcast_r8(t%lTs, t%nTs)
            call node_bcast_r8(t%egy, t%nTs*t%nG)
            call node_bcast_r8(t%lTh, t%nTh)
            call node_bcast_r8(t%Kbg, t%nU)
            call node_bcast_r8(t%Hbg, t%nU)
            call node_bcast_r8(t%Zth, RTG_NRI)
            do g = 1, nGroups
                if (abs(t%L0(g) - groupL0(g)) > 1d-6*max(1d0,groupL0(g)) .or. &
                    abs(t%L1(g) - groupL1(g)) > 1d-6*max(1d0,groupL1(g))) then
                    if (myid == 1) write(*,*) 'CALIMA GSD: group ', g, ' edges in ', trim(fname(ir)), &
                        ' (', t%L0(g), t%L1(g), ') differ from groupL0/L1 (', groupL0(g), groupL1(g), ')'
                    call clean_stop
                end if
            end do
            t%x0 = asinh(t%U(1)/U_SCALE)
            t%dx = (asinh(t%U(t%nU)/U_SCALE) - t%x0) / dble(t%nU - 1)
            t%egy_used = -1d0
            t%nZ = nint(t%Zmax - t%Zmin) + 1
            end associate
        end do
        return
91      write(*,*) 'CALIMA GSD: cannot read the radius table ', trim(fname(ir)), &
            & ' (truncated or malformed: merged audit CODE B9 c)'
        call clean_stop
    end subroutine rtgroups_gsd_read

    real(dp) function rtgroups_gsd_radius(ir)
        ! the radius [cm] of radius table ir
        implicit none
        integer, intent(in) :: ir
        rtgroups_gsd_radius = rtr(ir)%a
    end function rtgroups_gsd_radius

    subroutine rtgroups_gsd_bins(nb, ib, r1, nr)
        ! Bins ib(1:nb) are GSD bins: bin ib(k) over the radius tables rtr(r1(k) .. r1(k) + nr(k) - 1), of one
        ! material and grid, in increasing radius (the bin's edges first and last). rtg is allocated to ndust if it is
        ! not; the recombination fit's work arrays are sized for the largest charge range (each bin's top radius).
        ! Called after rtgroups_gsd_read, before any solve; the solves need rtgroups_gsd_node first.
        use amr_commons, only: myid
        use node_shared, only: node_publish
        implicit none
        integer, intent(in) :: nb, ib(nb), r1(nb), nr(nb)
        integer :: k, ii, j, nzmax, nUmax, nal
        type(RTGroupTable), allocatable :: tmp(:)
        ! rtg for the bins (gsd_update_test's chains may have more than ndust)
        nal = max(ndust, maxval(ib(1:nb)))
        if (.not. allocated(rtg)) then
            allocate(rtg(1:nal))
        else if (size(rtg) < nal) then
            allocate(tmp(1:nal))
            tmp(1:size(rtg)) = rtg
            call move_alloc(tmp, rtg)
        end if
        do k = 1, nb
            ii = ib(k)
            if (nr(k) < 2) then
                if (myid == 1) write(*,*) 'CALIMA GSD: bin ', ii, ' needs at least 2 radius tables (its edges)'
                call clean_stop
            end if
            do j = r1(k) + 1, r1(k) + nr(k) - 1
                if (rtr(j)%a <= rtr(j - 1)%a .or. rtr(j)%material /= rtr(r1(k))%material .or. &
                    rtr(j)%nU /= rtr(r1(k))%nU .or. rtr(j)%nTh /= rtr(r1(k))%nTh .or. &
                    any(rtr(j)%U /= rtr(r1(k))%U) .or. any(rtr(j)%lTh /= rtr(r1(k))%lTh) .or. &
                    any(rtr(j)%egy /= rtr(r1(k))%egy)) then
                    if (myid == 1) write(*,*) 'CALIMA GSD: the radius tables of bin ', ii, &
                        ' must increase in radius on one material, U grid, hot-gas grid and group shapes'
                    call clean_stop
                end if
            end do
            associate (t => rtg(ii), s => rtr(r1(k)))
            t%gsd = .true.
            t%r1 = r1(k)
            t%nr = nr(k)
            t%material = s%material
            t%nG = s%nG; t%nU = s%nU; t%nTs = s%nTs; t%nTh = s%nTh
            t%W = s%W; t%x0 = s%x0; t%dx = s%dx
            t%L0 = s%L0; t%L1 = s%L1; t%U = s%U; t%lTs = s%lTs; t%egy = s%egy; t%lTh = s%lTh
            t%jpos = t%nU + 1
            do j = t%nU, 1, -1
                if (t%U(j) > 0d0) t%jpos = j
            end do
            if (allocated(t%KgT)) deallocate(t%KgT, t%HgT, t%mKT, t%mHT)
            if (allocated(t%Kbg)) deallocate(t%Kbg, t%Hbg, t%mKb, t%mHb)
            if (allocated(t%edge0)) deallocate(t%edge0, t%edge1)
            if (allocated(t%egy_used)) deallocate(t%egy_used)
            if (allocated(t%sv)) deallocate(t%sv, t%ss, t%sh, t%svh, t%ssh, t%lit)
            allocate(t%KgT(t%nG,t%nU), t%HgT(t%nG,t%nU), t%mKT(t%nG,t%nU), t%mHT(t%nG,t%nU))
            allocate(t%Kbg(t%nU), t%Hbg(t%nU), t%mKb(t%nU), t%mHb(t%nU), t%edge0(t%nG), t%edge1(t%nG))
            allocate(t%egy_used(t%nG), t%sv(t%nU), t%ss(t%nU), t%sh(t%nU), t%svh(t%nU), t%ssh(t%nU), t%lit(t%nG))
            ! the groups a generation leaves unformed enter the sums times 0: finite values
            t%KgT = 0d0; t%HgT = 0d0; t%mKT = 0d0; t%mHT = 0d0
            t%Kbg = 0d0; t%Hbg = 0d0; t%mKb = 0d0; t%mHb = 0d0
            t%svh = 0; t%ssh = 0; t%lit = .true.
            ! the bin's own blended hot-gas columns (not node-shared: they change per solve)
            nullify(t%K, t%H, t%delta, t%Ptr, t%fcool, t%Ebar, t%hT)
            allocate(t%delta(t%nU,3), t%Ptr(t%nU,3), t%fcool(t%nU,3), t%Ebar(t%nU,3))
            t%egy_used = -1d0
            t%sv = 0; t%ss = 0; t%sh = 0
            end associate
            ! a valid state at the bin's lower edge until the first rtgroups_gsd_node
            call rtgroups_gsd_node(ii, rtr(r1(k))%a)
        end do
        ! the recombination fit's work arrays: the largest charge range of any bin at its top radius (a margin of
        ! 1 % in radius for an area node at its upper edge)
        nzmax = 0
        nUmax = 0
        do ii = 1, size(rtg)
            if (rtg(ii)%gsd) then
                call rtgroups_gsd_node(ii, 1.01d0*rtr(rtg(ii)%r1 + rtg(ii)%nr - 1)%a)
                nzmax = max(nzmax, rtg(ii)%nZ)
                call rtgroups_gsd_node(ii, rtr(rtg(ii)%r1)%a)
            else
                nzmax = max(nzmax, rtg(ii)%nZ)
            end if
            nUmax = max(nUmax, rtg(ii)%nU)
        end do
        if (allocated(f_Zn)) then
            if (size(f_Zn) < nzmax + 2) deallocate(f_Zn, f_lnP, f_lnA, f_v, f_ps)
        end if
        if (.not. allocated(f_Zn)) allocate(f_Zn(nzmax + 2), f_lnP(nzmax + 2), f_lnA(nzmax + 2), f_v(nzmax + 2), &
                                            f_ps(0:nzmax + 2))
        if (allocated(f_row)) then
            if (size(f_row) < nUmax) deallocate(f_row)
        end if
        if (.not. allocated(f_row)) allocate(f_row(nUmax))
        ri_hlnm = 0.5d0*log(RI_MASS)
        call node_publish()   ! the radius tables are filled
    end subroutine rtgroups_gsd_bins

    subroutine rtgroups_gsd_photo(nb, ib, ebin)
        ! F22 on the photo-active groups (the UV groups, the user's choice of 2026-12-11): gsd_photo_e [eV], the
        ! photo-threshold, and gsd_photo_active(1:nG), the groups whose upper bound L1 exceeds it (dust_interface's
        ! gsd_precool: a cell is F22 when these groups are empty and G0_background <= 0). gsd_photo_e is the smaller of
        ! the photodesorption band's lower edge GSD_PD_BAND_LO (RTZ's G0_total sums the groups whose mean energy lies
        ! in (5.6, 13.6) eV) and the photoemission threshold of a neutral grain, IP(Z = 0, a) = W + e^2/a (1/2 +
        ! 2 (3 A)/a) (WDB06 eq. 2 with the size term of the tables' kernels), minimised per GSD bin ib(1:nb)
        ! (ebin(k), if given) over GSD_PHOTO_SCAN radii from its lower to its upper edge table (uniform in ln a,
        ! both edges exact). The mirror computes the same (pyCALIMA gsd.charging.photo_threshold,
        ! AreaNodeCharging.photo_threshold; gsd.cell.photo_active). Called once, after rtgroups_gsd_bins.
        ! Photodetachment from Z < 0 is left out (the user's decision of 2026-12-11): from the most negative charge
        ! the solver allows, Zmin, it needs only ~0.85 eV on silicate near 1.1 nm (Zmin = -3), which would keep the IR
        ! group (0.1-1 eV) active in every layout (s14, carbon7, the p5 bench). In cold and hot cells without UV its
        ! effect is nil: with only the IR group filled (N_1 = 1e-2 and 1e2 cm^-3) against no photons, on s14's
        ! silicate bin 0 at 1.05-1.6 nm (this U grid), <Z> and Gamma are identical in double precision at 15 K (n_e
        ! 1e-3 cm^-3), 80 K (0.024), 3e5 K, 1e6 K and 1e7 K, as P(Zmin) underflows. In warm ionised gas, where
        ! electron capture takes the small grains to Zmin, it is not: at a ~ 1.1 nm, |d<Z>| is 7.5e-3 (N_1 = 1) and
        ! 0.16 (N_1 = 1e2) at 8e3 K (n_e 0.1), 1.5e-3 and 0.12 at 3e4 K, 1e-5 and 1.28 at 1e5 K (n_e 1), Gamma below
        ! 3e-19 erg/s per grain: such a cell with IR photons only and no UV background is F22, its IR group zeroed in
        ! the charge (CALIMA_GSD_dev studies/decisions_20261210, the follow-up of 2026-12-11).
        implicit none
        integer, intent(in) :: nb, ib(nb)
        real(dp), intent(out), optional :: ebin(nb)
        integer :: k, j
        real(dp) :: la, lb, a, e2a, eb
        gsd_photo_e = GSD_PD_BAND_LO
        do k = 1, nb
            associate (t => rtg(ib(k)))
            la = log(rtr(t%r1)%a)
            lb = log(rtr(t%r1 + t%nr - 1)%a)
            eb = huge(1d0)
            do j = 0, GSD_PHOTO_SCAN - 1
                if (j == 0) then
                    a = rtr(t%r1)%a
                else if (j == GSD_PHOTO_SCAN - 1) then
                    a = rtr(t%r1 + t%nr - 1)%a
                else
                    a = exp(la + dble(j) * ((lb - la) / dble(GSD_PHOTO_SCAN - 1)))
                end if
                e2a = RTG_ESTATC**2 / a / RTG_EV2ERG
                eb = min(eb, t%W + 0.5d0 * e2a + 2d0 * e2a * (0.3d-8 / a))
            end do
            if (present(ebin)) ebin(k) = eb
            gsd_photo_e = min(gsd_photo_e, eb)
            end associate
        end do
        if (allocated(gsd_photo_active)) deallocate(gsd_photo_active)
        allocate(gsd_photo_active(rtg(ib(1))%nG))
        gsd_photo_active = rtg(ib(1))%L1 > gsd_photo_e
    end subroutine rtgroups_gsd_photo

    subroutine rtgroups_gsd_as_bin(ii, ir)
        ! Bin ii becomes an ordinary (staging) bin on radius table ir: the table at its own radius, with the start-up
        ! of init_dust_charging_rtgroups (edges, integer caches, sticking, the background's slopes). For the tests:
        ! the GSD solve at a* = rtr(ir)%a against the staging solve on the same table, and the cost probe.
        implicit none
        integer, intent(in) :: ii, ir
        type(CellState) :: cell
        integer :: g, k
        if (.not. allocated(rtg)) allocate(rtg(1:ndust))
        rtg(ii) = RTGroupTable()
        rtg(ii) = rtr(ir)                     ! K, H: the radius table's (pointers)
        associate (t => rtg(ii))
        ! the hot-gas tables in this module's layout (U, log T), per rank (the tests only)
        nullify(t%hT)
        allocate(t%delta(t%nU,t%nTh), t%Ptr(t%nU,t%nTh), t%fcool(t%nU,t%nTh), t%Ebar(t%nU,t%nTh))
        do k = 1, t%nTh
            t%delta(:,k) = rtr(ir)%hT(1,k,:)
            t%Ptr(:,k) = rtr(ir)%hT(2,k,:)
            t%fcool(:,k) = rtr(ir)%hT(3,k,:)
            t%Ebar(:,k) = rtr(ir)%hT(4,k,:)
        end do
        if (allocated(t%KgT)) deallocate(t%KgT, t%HgT)
        allocate(t%KgT(t%nG,t%nU), t%HgT(t%nG,t%nU), t%mKT(t%nG,t%nU), t%mHT(t%nG,t%nU))
        allocate(t%mKb(t%nU), t%mHb(t%nU), t%edge0(t%nG), t%edge1(t%nG))
        t%gsd = .false.
        t%egy_used = -1d0
        t%stick_pos = 0.5d0*(1d0 - exp(-t%a/1d-7))
        t%stick_neg = t%stick_pos / (1d0 + exp(20d0 - 468d0*(t%a/1d-7)**3))
        call pchip_slopes(t%Kbg, t%mKb, t%nU)
        call pchip_slopes(t%Hbg, t%mHb, t%nU)
        t%nZ = nint(t%Zmax - t%Zmin) + 1
        end associate
        cell%bin = ii
        do g = 1, rtg(ii)%nG
            rtg(ii)%edge0(g) = ip_edge(ii, rtg(ii)%L0(g))
            rtg(ii)%edge1(g) = ip_edge(ii, rtg(ii)%L1(g))
        end do
        do k = 1, 4
            rtg(ii)%edgebg(k) = ip_edge(ii, MATHIS_BREAKS(k))
        end do
        allocate(rtg(ii)%iuz(rtg(ii)%nZ), rtg(ii)%wuz(rtg(ii)%nZ))
        rtg(ii)%jpos = rtg(ii)%nU + 1
        do k = rtg(ii)%nU, 1, -1
            if (rtg(ii)%U(k) > 0d0) rtg(ii)%jpos = k
        end do
        do k = 1, rtg(ii)%nZ
            call u_index(cell, (rtg(ii)%Zmin + dble(k - 1))*RTG_E2EVCM/rtg(ii)%a, rtg(ii)%iuz(k), rtg(ii)%wuz(k))
        end do
        if (.not. allocated(f_Zn)) then
            allocate(f_Zn(rtg(ii)%nZ + 2), f_lnP(rtg(ii)%nZ + 2), f_lnA(rtg(ii)%nZ + 2), f_v(rtg(ii)%nZ + 2), &
                     f_ps(0:rtg(ii)%nZ + 2))
        else if (size(f_Zn) < rtg(ii)%nZ + 2) then
            deallocate(f_Zn, f_lnP, f_lnA, f_v, f_ps)
            allocate(f_Zn(rtg(ii)%nZ + 2), f_lnP(rtg(ii)%nZ + 2), f_lnA(rtg(ii)%nZ + 2), f_v(rtg(ii)%nZ + 2), &
                     f_ps(0:rtg(ii)%nZ + 2))
        end if
        if (.not. allocated(f_row)) allocate(f_row(rtg(ii)%nU))
        ri_hlnm = 0.5d0*log(RI_MASS)
    end subroutine rtgroups_gsd_as_bin

    subroutine rtgroups_gsd_node(ii, astar)
        ! GSD bin ii at its area node astar [cm] (inside the bin; at most round-off outside its edges): the bracket
        ! and blend weights, and the analytic parts at astar. Its kernels are formed anew in the next solve; Zth
        ! where a solve wants alpha (gsd_zth), the edges where the recombination fit wants them (gsd_edges).
        implicit none
        integer, intent(in) :: ii
        real(dp), intent(in) :: astar
        integer :: j, n
        real(dp) :: a0, a1, a, uait, hmax
        associate (t => rtg(ii))
        ! the bracket: numpy clip(searchsorted(radii, a*, 'right') - 1, 0, n - 2)
        n = 0
        do j = t%r1, t%r1 + t%nr - 1
            if (rtr(j)%a <= astar) n = n + 1
        end do
        t%jr = t%r1 + min(max(n - 1, 0), t%nr - 2)
        a0 = rtr(t%jr)%a
        a1 = rtr(t%jr + 1)%a
        a = astar
        if (a1 == a0) then
            t%wl = 0d0
        else
            t%wl = log(a/a0) / log(a1/a0)
        end if
        t%cl = a*a*(1d0 - t%wl)/(a0*a0)
        t%ch = a*a*t%wl/(a1*a1)
        t%a = a
        ! Zmin, Zmax (rt_group_charging._charge_bounds; WD01 eqs. 23-24, 22)
        if (t%material == 1) then
            uait = 3.9d0 + 1.2d7*a + 2.0d-8/max(a, RTG_TINY)
        else
            uait = 2.5d0 + 7.0d6*a + 8.0d-8/max(a, RTG_TINY)
        end if
        t%Zmin = dble(floor(-uait/14.4d0*1.0d8*a, kind=8)) + 1d0
        hmax = maxval(t%L1)
        t%Zmax = dble(floor(((hmax - t%W)/14.4d0*1.0d8*a + 0.5d0 - 3.0d-9/a)/(1d0 + 3.0d-9/a), kind=8))
        t%Zmax = min(t%Zmax, dble(floor(t%U(t%nU)*a/RTG_E2EVCM, kind=8)))
        t%Zmin = max(t%Zmin, dble(ceiling(t%U(1)*a/RTG_E2EVCM, kind=8)))
        t%nZ = nint(t%Zmax - t%Zmin) + 1
        t%iZmin = nint(t%Zmin)
        t%stick_pos = 0.5d0*(1d0 - exp(-a/1d-7))
        t%stick_neg = t%stick_pos / (1d0 + exp(20d0 - 468d0*(a/1d-7)**3))
        t%zth_ok = .false.
        t%edges_ok = .false.
        end associate
    end subroutine rtgroups_gsd_node

    subroutine gsd_zth(ii)
        ! GSD bin ii's case-A recombination thresholds at its a* (Zmin - 1 where none)
        implicit none
        integer, intent(in) :: ii
        integer :: j
        real(dp) :: z
        logical :: found
        do j = 1, RTG_NRI
            call gsd_last_ip(ii, RI_IP(j), z, found)
            rtg(ii)%Zth(j) = merge(z, rtg(ii)%Zmin - 1d0, found)
        end do
        rtg(ii)%zth_ok = .true.
    end subroutine gsd_zth

    subroutine gsd_edges(ii)
        ! GSD bin ii's charges where IP(a*, Z) crosses the group edges and the Mathis breaks (strictly inside
        ! (Zmin, Zmax), else NONE)
        implicit none
        integer, intent(in) :: ii
        integer :: g, k
        do g = 1, rtg(ii)%nG
            rtg(ii)%edge0(g) = gsd_edge(ii, rtg(ii)%L0(g))
            rtg(ii)%edge1(g) = gsd_edge(ii, rtg(ii)%L1(g))
        end do
        do k = 1, 4
            rtg(ii)%edgebg(k) = gsd_edge(ii, MATHIS_BREAKS(k))
        end do
        rtg(ii)%edges_ok = .true.
    end subroutine gsd_edges

    subroutine gsd_last_ip(ii, E, z, found)
        ! the largest integer z in [Zmin, Zmax] of bin ii with IP(a, z) <= E [eV] (pyCALIMA
        ! last_charge_with_ip_below), found false if there is none. IP is linear in Z on either side of Z = 0
        ! (grain_ip): z from its inversion on the side of E, then moved on the integers until IP(z) <= E < IP(z + 1)
        ! (one or two IP evaluations); a bisection if that takes more than 8 steps.
        implicit none
        integer, intent(in) :: ii
        real(dp), intent(in) :: E
        real(dp), intent(out) :: z
        logical, intent(out) :: found
        integer(kind=8) :: lo, hi, k, mid
        integer :: it
        real(dp) :: a, c1, b, x
        a = rtg(ii)%a
        lo = nint(rtg(ii)%Zmin, kind=8)
        hi = nint(rtg(ii)%Zmax, kind=8)
        found = .false.
        z = 0d0
        if (grain_ip(ii, dble(lo)) > E) return
        found = .true.
        if (grain_ip(ii, dble(hi)) <= E) then
            z = dble(hi)
            return
        end if
        ! ip(lo) <= E < ip(hi): the answer is in [lo, hi - 1]
        c1 = RTG_ESTATC**2/a/RTG_EV2ERG
        if (grain_ip(ii, 0d0) <= E) then
            b = 0.3d-8/a
            x = ((E - rtg(ii)%W)/c1 - 0.5d0 - 2d0*b)/(1d0 + b)
        else if (rtg(ii)%material == 1) then
            x = (E - GRAPHITE_WF)/c1 - 0.5d0 + 4d-8/(a + 7d-8)
        else
            x = (E - SILICATE_WF + SILICATE_GAP)/c1 - 0.5d0
        end if
        k = min(max(floor(x, kind=8), lo), hi - 1)
        do it = 1, 8
            if (grain_ip(ii, dble(k)) > E) then
                k = k - 1
            else if (grain_ip(ii, dble(k + 1)) <= E) then
                k = k + 1
            else
                z = dble(k)
                return
            end if
        end do
        do while (hi - lo > 1)                      ! ip(lo) <= E < ip(hi)
            mid = (lo + hi)/2
            if (grain_ip(ii, dble(mid)) <= E) then
                lo = mid
            else
                hi = mid
            end if
        end do
        z = dble(lo)
    end subroutine gsd_last_ip

    real(dp) function gsd_edge(ii, E)
        ! the edge charge of energy E of bin ii (ip_edge): gsd_last_ip's charge if strictly inside (Zmin, Zmax),
        ! else NONE
        implicit none
        integer, intent(in) :: ii
        real(dp), intent(in) :: E
        real(dp) :: z
        logical :: found
        gsd_edge = NONE
        call gsd_last_ip(ii, E, z, found)
        if (found .and. z > rtg(ii)%Zmin .and. z < rtg(ii)%Zmax) gsd_edge = z
    end function gsd_edge

    subroutine rtgroups_gsd_info(ii, nq, q)
        ! GSD bin ii's node set-up (L2 op 16): q(1:nq) = the bracket's lower table within the bin (0-based), w,
        ! cl, ch, W, Zmin, Zmax, the sticking (Z > 0, Z <= 0), Zth(1:RTG_NRI), edge0(1:nG), edge1(1:nG),
        ! edgebg(1:4); nq = 9 + RTG_NRI + 2 nG + 4
        implicit none
        integer, intent(in) :: ii
        integer, intent(out) :: nq
        real(dp), intent(out) :: q(:)
        integer :: nG
        if (.not. rtg(ii)%zth_ok) call gsd_zth(ii)
        if (.not. rtg(ii)%edges_ok) call gsd_edges(ii)
        nG = rtg(ii)%nG
        nq = 9 + RTG_NRI + 2*nG + 4
        q(1:9) = (/dble(rtg(ii)%jr - rtg(ii)%r1), rtg(ii)%wl, rtg(ii)%cl, rtg(ii)%ch, rtg(ii)%W, rtg(ii)%Zmin, &
                   rtg(ii)%Zmax, rtg(ii)%stick_pos, rtg(ii)%stick_neg/)
        q(10:9 + RTG_NRI) = rtg(ii)%Zth
        q(10 + RTG_NRI:9 + RTG_NRI + nG) = rtg(ii)%edge0
        q(10 + RTG_NRI + nG:9 + RTG_NRI + 2*nG) = rtg(ii)%edge1
        q(10 + RTG_NRI + 2*nG:nq) = rtg(ii)%edgebg
    end subroutine rtgroups_gsd_info

    subroutine gsd_collapse(ii, egy)
        ! GSD bin ii at the group mean energies egy: each of its radius tables collapsed to K_g(U), H_g(U) as
        ! rtgroups_set_group_energies does (no slopes: those of the blend are formed per node)
        implicit none
        integer, intent(in) :: ii
        real(dp), intent(in) :: egy(:)
        integer :: ir, g, k, j, n
        real(dp) :: eg, w
        do ir = rtg(ii)%r1, rtg(ii)%r1 + rtg(ii)%nr - 1
            if (all(rtr(ir)%egy_used == egy(1:rtr(ir)%nG))) cycle
            associate (t => rtr(ir))
            n = t%nTs
            do g = 1, t%nG
                eg = min(max(egy(g), t%egy(1,g)), t%egy(n,g))
                k = n + 1
                do j = 1, n
                    if (t%egy(j,g) >= eg) then
                        k = j
                        exit
                    end if
                end do
                j = max(1, min(n - 1, k - 1))
                if (t%egy(j+1,g) == t%egy(j,g)) then
                    w = 0d0
                else
                    w = (eg - t%egy(j,g)) / (t%egy(j+1,g) - t%egy(j,g))
                end if
                t%KgT(g,:) = (1d0 - w)*t%K(:,j,g) + w*t%K(:,j+1,g)
                t%HgT(g,:) = (1d0 - w)*t%H(:,j,g) + w*t%H(:,j+1,g)
            end do
            t%egy_used = egy(1:t%nG)
            end associate
        end do
        rtg(ii)%egy_used = egy(1:rtg(ii)%nG)
        rtg(ii)%sv = 0
        rtg(ii)%ss = 0
        rtg(ii)%svh = 0
        rtg(ii)%ssh = 0
    end subroutine gsd_collapse

    subroutine gsd_generation(ii, T, c_red, Np, G0_bg)
        ! a new solve of GSD bin ii (set_cell): its nodes are formed anew, for the groups with photons c_red N_g > 0
        ! and the background if G0_bg > 0 only (the others' kernels enter every sum times 0), its hot-gas columns from
        ! log T index khb (hot_index's at T, at most nTh - 2)
        implicit none
        integer, intent(in) :: ii
        real(dp), intent(in) :: T, c_red, Np(:), G0_bg
        integer :: n, kh, g
        real(dp) :: y, dl, fT
        gsd_gen = gsd_gen + 1
        rtg(ii)%gen = gsd_gen
        do g = 1, rtg(ii)%nG
            rtg(ii)%lit(g) = c_red*Np(g) /= 0d0
        end do
        rtg(ii)%bglit = G0_bg /= 0d0
        n = rtg(ii)%nTh
        y = min(max(log10(T), rtg(ii)%lTh(1)), rtg(ii)%lTh(n))
        dl = (rtg(ii)%lTh(n) - rtg(ii)%lTh(1)) / dble(n - 1)
        fT = (y - rtg(ii)%lTh(1)) / dl
        kh = min(int(fT), n - 2) + 1
        rtg(ii)%khb = min(kh, n - 2)
    end subroutine gsd_generation

    subroutine gsd_hot_column(ii, kh)
        ! hot_index's log T index kh of GSD bin ii as the column of its blended hot-gas tables (1 or 2: the solve's
        ! T and T(1 + dlnT) of its generation)
        implicit none
        integer, intent(in) :: ii
        integer, intent(inout) :: kh
        kh = kh - rtg(ii)%khb + 1
        if (kh < 1 .or. kh > 2) then
            write(*,*) 'CALIMA GSD: a hot-gas column outside the solve''s (bin, column)', ii, kh
            call clean_stop
        end if
    end subroutine gsd_hot_column

    subroutine gsd_fill(ii, i)
        ! GSD bin ii's blended photoemission kernels at the nodes the PCHIP between U nodes i and i + 1 reads (values
        ! i - 1 .. i + 2, slopes i, i + 1) and its hot-gas tables at i, i + 1, where this generation has not formed
        ! them; the heating kernels: gsd_fill_heat
        implicit none
        integer, intent(in) :: ii, i
        integer :: j
        do j = max(1, i - 1), min(rtg(ii)%nU, i + 2)
            if (rtg(ii)%sv(j) /= rtg(ii)%gen) call gsd_values(ii, j, .false.)
        end do
        do j = i, i + 1
            if (rtg(ii)%ss(j) /= rtg(ii)%gen) call gsd_slopes(ii, j, .false.)
            if (rtg(ii)%sh(j) /= rtg(ii)%gen) call gsd_hot(ii, j)
        end do
    end subroutine gsd_fill

    subroutine gsd_fill_heat(ii, i)
        ! as gsd_fill, the heating kernels (kernels, where a heating is asked)
        implicit none
        integer, intent(in) :: ii, i
        integer :: j
        do j = max(1, i - 1), min(rtg(ii)%nU, i + 2)
            if (rtg(ii)%svh(j) /= rtg(ii)%gen) call gsd_values(ii, j, .true.)
        end do
        do j = i, i + 1
            if (rtg(ii)%ssh(j) /= rtg(ii)%gen) call gsd_slopes(ii, j, .true.)
        end do
    end subroutine gsd_fill_heat

    subroutine gsd_fill_hot(ii, j0, j1)
        ! GSD bin ii's hot-gas tables at the nodes j0 .. j1 (break_charges reads the columns there)
        implicit none
        integer, intent(in) :: ii, j0, j1
        integer :: j
        do j = j0, j1
            if (rtg(ii)%sh(j) /= rtg(ii)%gen) call gsd_hot(ii, j)
        end do
    end subroutine gsd_fill_hot

    subroutine gsd_values(ii, j, heat)
        ! the blended photoemission (heat: heating) kernels of GSD bin ii at U node j, per unit area at fixed
        ! potential, of the lit groups and (if lit) the background
        implicit none
        integer, intent(in) :: ii, j
        logical, intent(in) :: heat
        integer :: g
        associate (t => rtg(ii), lo => rtr(rtg(ii)%jr), hi => rtr(rtg(ii)%jr + 1))
        if (heat) then
            do g = 1, t%nG
                if (t%lit(g)) t%HgT(g,j) = t%cl*lo%HgT(g,j) + t%ch*hi%HgT(g,j)
            end do
            if (t%bglit) t%Hbg(j) = t%cl*lo%Hbg(j) + t%ch*hi%Hbg(j)
            t%svh(j) = t%gen
        else
            do g = 1, t%nG
                if (t%lit(g)) t%KgT(g,j) = t%cl*lo%KgT(g,j) + t%ch*hi%KgT(g,j)
            end do
            if (t%bglit) t%Kbg(j) = t%cl*lo%Kbg(j) + t%ch*hi%Kbg(j)
            t%sv(j) = t%gen
        end if
        end associate
    end subroutine gsd_values

    subroutine gsd_slopes(ii, j, heat)
        ! the PCHIP slopes of GSD bin ii's blended photoemission (heat: heating) kernels at U node j (pchip_slopes:
        ! Fritsch-Carlson on the unit-spaced node index, one-sided at the ends), from the blended values at j - 1 ..
        ! j + 1, of the lit groups and background
        implicit none
        integer, intent(in) :: ii, j
        logical, intent(in) :: heat
        integer :: g, jm, jp
        associate (t => rtg(ii))
        if (j == 1 .or. j == t%nU) then
            jm = merge(1, t%nU - 1, j == 1)
            jp = jm + 1
            if (heat) then
                do g = 1, t%nG
                    if (t%lit(g)) t%mHT(g,j) = t%HgT(g,jp) - t%HgT(g,jm)
                end do
                if (t%bglit) t%mHb(j) = t%Hbg(jp) - t%Hbg(jm)
            else
                do g = 1, t%nG
                    if (t%lit(g)) t%mKT(g,j) = t%KgT(g,jp) - t%KgT(g,jm)
                end do
                if (t%bglit) t%mKb(j) = t%Kbg(jp) - t%Kbg(jm)
            end if
        else if (heat) then
            do g = 1, t%nG
                if (t%lit(g)) t%mHT(g,j) = fc3(t%HgT(g,j-1), t%HgT(g,j), t%HgT(g,j+1))
            end do
            if (t%bglit) t%mHb(j) = fc3(t%Hbg(j-1), t%Hbg(j), t%Hbg(j+1))
        else
            do g = 1, t%nG
                if (t%lit(g)) t%mKT(g,j) = fc3(t%KgT(g,j-1), t%KgT(g,j), t%KgT(g,j+1))
            end do
            if (t%bglit) t%mKb(j) = fc3(t%Kbg(j-1), t%Kbg(j), t%Kbg(j+1))
        end if
        if (heat) then
            t%ssh(j) = t%gen
        else
            t%ss(j) = t%gen
        end if
        end associate
    contains
        pure real(dp) function fc3(ym, y0, yp)
            real(dp), intent(in) :: ym, y0, yp
            real(dp) :: d0, d1
            d0 = y0 - ym
            d1 = yp - y0
            if (d0*d1 > 0d0) then
                fc3 = 2d0*d0*d1/(d0 + d1)
            else
                fc3 = 0d0
            end if
        end function fc3
    end subroutine gsd_slopes

    subroutine gsd_hot(ii, j)
        ! the blended hot-gas tables of GSD bin ii at U node j, at the log T columns khb .. khb + 2
        implicit none
        integer, intent(in) :: ii, j
        integer :: c, kt
        real(dp) :: w0, w1
        associate (t => rtg(ii), lo => rtr(rtg(ii)%jr), hi => rtr(rtg(ii)%jr + 1))
        w1 = t%wl
        w0 = 1d0 - w1
        do c = 1, 3
            kt = t%khb + c - 1
            t%delta(j,c) = w0*lo%hT(1,kt,j) + w1*hi%hT(1,kt,j)
            t%Ptr(j,c) = w0*lo%hT(2,kt,j) + w1*hi%hT(2,kt,j)
            t%fcool(j,c) = w0*lo%hT(3,kt,j) + w1*hi%hT(3,kt,j)
            t%Ebar(j,c) = w0*lo%hT(4,kt,j) + w1*hi%hT(4,kt,j)
        end do
        t%sh(j) = t%gen
        end associate
    end subroutine gsd_hot

    subroutine rtgroups_gsd_bin_radii(ii, n, r)
        ! GSD bin ii's radius tables' radii [cm], increasing, from its lower edge to its upper one (n of them)
        implicit none
        integer, intent(in) :: ii
        integer, intent(out) :: n
        real(dp), intent(out) :: r(:)
        integer :: j
        n = rtg(ii)%nr
        if (n > size(r)) then
            ! (review B3: gsd_charge_init limits the radii per bin to the callers' buffers)
            write(*,'(A,I4,A,I4,A,I4)') ' CALIMA GSD: bin', ii, ' has', n, ' radius tables, more than its buffer ', size(r)
            call clean_stop()
        end if
        do j = 1, n
            r(j) = rtr(rtg(ii)%r1 + j - 1)%a
        end do
    end subroutine rtgroups_gsd_bin_radii

    subroutine rtgroups_gsd_explosion(ii, a, Np, egy, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg, S_max, solve, Zstar, &
                                      Zsigma, k, diag, Z_guess)
        ! NGSD=1: the Coulomb-explosion rate k [s^-1] per grain of GSD bin ii's grains of radius a [cm] in this cell
        ! (the mirror: pyCALIMA gsd.charging.ChargeState.explosion_rate). A grain is disrupted when its electrostatic
        ! stress reaches the tensile strength S_max [erg cm^-3] (Draine & Salpeter 1979; Waxman & Draine 2000; WDB06
        ! eq. 30; Tazaki+20 eq. 5), at Z_c = ceiling(a^2 (4 pi S_max)^1/2 / e). The rate is the flux of the birth-death
        ! chain into Z_c, Up(Z_c - 1) P(Z_c - 1), P the equilibrium distribution truncated at Z_c, its ln over the
        ! charges from max(Zmin, Z_c - 1 - 20000, min(Z_c - 1, floor(Z* - 10 sigma - 10))). 0 where Z_c is above the
        ! ion field-emission limit (E = 3e8 V/cm: WD00), Z_c - 1 outside the bin's charges, Z_c - 1 - Z* above
        ! 40 max(sigma, 1/2) + 10, or ln P(Z_c - 1) below -700. solve: Z*, sigma (out) from a solve at a, cold, no
        ! alpha (LG5, or the full solve where it does not fit: the mirror's AreaNodeCharging.solve_radii); else (in)
        ! those of this cell's solve at a. Z_guess: the solve's start (e.g. the area node's Z* scaled to a at its
        ! potential), else a cold search; the solve's mode does not depend on it. Bin ii is left at radius a
        ! (rtgroups_gsd_node).
        implicit none
        integer, intent(in) :: ii
        real(dp), intent(in) :: a, Np(:), egy(:), c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg, S_max
        logical, intent(in) :: solve
        real(dp), intent(inout) :: Zstar, Zsigma
        real(dp), intent(out) :: k
        real(dp), intent(out), optional :: diag(5)   ! L2 op 19: Z_c, the window's lowest charge, ln P(Z_c - 1), Up(Z_c - 1), 1
        real(dp), intent(in), optional :: Z_guess
        real(dp), parameter :: E_IFE = 3d8, E_STATC = 4.8032047d-10, LN_MIN = -700d0
        integer, parameter :: MAX_WINDOW = GSD_WINDOW_MAX
        type(CellState) :: cell
        type(RTGState) :: st
        type(RTGResult) :: rr
        real(dp) :: Dcl(ISRF_ND), zife, m, sm, lnP, up, dn, zg, zcr
        integer :: izc, lo, n, j
        logical :: dg
        k = 0d0
        call rtgroups_gsd_node(ii, a)
        if (solve) then
            zg = -huge(1d0)
            if (present(Z_guess)) zg = Z_guess
            if (rtg_lattice .and. rtgroups_lg_fits(ii)) then
                call rtgroups_solve_lg(ii, Np, egy, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg, zg, 0d0, &
                                       RTG_ALPHA_NONE, rr, Dcl, dg)
            else
                st = RTGState()
                call rtgroups_solve_bin(ii, Np, egy, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg, zg, st, 0d0, &
                                        RTG_ALPHA_NONE, rr)
            end if
            Zstar = rr%Zstar
            Zsigma = rr%Zsigma
        end if
        zcr = a*a*sqrt(4d0*acos(-1d0)*S_max)/E_STATC
        zife = a*a*(E_IFE/299.792458d0)/E_STATC
        if (zcr > 2d9) then
            ! Z_c past any integer charge (a >~ 10 um at a huge S_max): beyond every bin's charges, no rate (merged
            ! audit CODE B9 a: ceiling overflowed the integer)
            if (present(diag)) diag = (/zcr, 0d0, 0d0, 0d0, 0d0/)
            return
        end if
        izc = ceiling(zcr)
        if (present(diag)) diag = (/dble(izc), 0d0, 0d0, 0d0, 0d0/)
        if (dble(izc) > zife .or. dble(izc - 1) > rtg(ii)%Zmax .or. dble(izc - 1) < rtg(ii)%Zmin) return
        if (dble(izc - 1) - Zstar > 40d0*max(Zsigma, 0.5d0) + 10d0) return
        lo = max(nint(rtg(ii)%Zmin), izc - 1 - MAX_WINDOW, min(izc - 1, floor(Zstar - 10d0*Zsigma - 10d0)))
        if (any(rtg(ii)%egy_used /= egy(1:rtg(ii)%nG))) call rtgroups_set_group_energies(ii, egy)
        call set_cell(cell, ii, Np, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg)
        n = izc - 1 - lo
        if (.not. allocated(gsd_lnf_w)) allocate(gsd_lnf_w(0:GSD_WINDOW_MAX))
        gsd_lnf_w(0) = 0d0
        do j = 1, n
            gsd_lnf_w(j) = gsd_lnf_w(j - 1) + g_ud(cell, lo + j - 1)
        end do
        m = maxval(gsd_lnf_w(0:n))
        sm = 0d0
        do j = 0, n
            sm = sm + exp(gsd_lnf_w(j) - m)
        end do
        lnP = gsd_lnf_w(n) - (m + log(sm))
        if (present(diag)) diag(2:3) = (/dble(lo), lnP/)
        if (lnP < LN_MIN) return
        call ud_int(cell, izc - 1, up, dn)
        k = up*exp(lnP)
        if (present(diag)) diag(4:5) = (/up, 1d0/)
    end subroutine rtgroups_gsd_explosion

    subroutine rtgroups_gsd_disruption(ii, a, law, rho, Np, egy, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg, solve, &
                                       Zstar, Zsigma, zt, ch, k, n_lo, n_hi, n_first, nk, kn, diag, Z_guess)
        ! NGSD=1: the disruption law's rates for GSD bin ii's grains of radius a [cm], bulk density rho [g cm^-3]
        ! (N = gsd_law_atoms(law, a, rho)), in this cell (the mirror: pyCALIMA gsd.charging.ChargeState.disruption_rates
        ! and disruption_steps; CALIMA_GSD_dev studies/disruption_law_20261208):
        !  - zt, ch: the law's top and channel (dust_gsd_sinks' gsd_law_top);
        !  - k [s^-1]: the flux into zt + 1, Up(zt) P(zt), P the equilibrium truncated at zt + 1 (rtgroups_gsd_explosion's
        !    first passage), 0 on 'none'. No field-emission exit: the law's 'em' channel replaces it. The window fixed:
        !    lo = max(Zmin, n - 1 - 20000, min(n - 1 - ceiling(10 sigma + 10), floor(Z* - 10 sigma - 10))) for n = zt + 1
        !    (the legacy min(n - 1, ...) drops most of P(Z) where Z* sits just above the top: a x2.15 jump);
        !  - the steps (n_lo <= n_hi): k_n = Up(n - 1) P_n(n - 1), P_n truncated at n, for the n of n_lo .. n_hi P can
        !    reach (n - 1 within the bin's charges and at most 40 max(sigma, 1/2) + 10 above Z*; 0 where ln P_n(n - 1)
        !    < -700): n = n_first .. n_first + nk - 1 in kn(1:nk), from one walk of g over the window of n_first and a
        !    running log-sum-exp (nk = 0, n_first = n_lo: none reachable); kn is grown to fit.
        ! Rates 0 where n - 1 is outside the bin's charges or out of reach (as k). solve, Zstar, Zsigma, Z_guess: as
        ! rtgroups_gsd_explosion (the solve at a, cold, no alpha; else this cell's Z*, sigma at a). One ud_int per charge
        ! (Up(Z) kept for Z + 1: g_ud's numbers). diag (op 35): the window's lowest charge, ln P(zt), Up(zt), 1 where k
        ! was evaluated. Bin ii is left at radius a.
        implicit none
        integer, intent(in) :: ii, n_lo, n_hi
        real(dp), intent(in) :: a, rho, Np(:), egy(:), c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg
        type(gsd_law_t), intent(in) :: law
        logical, intent(in) :: solve
        real(dp), intent(inout) :: Zstar, Zsigma
        integer, intent(out) :: zt, ch, n_first, nk
        real(dp), intent(out) :: k
        real(dp), allocatable, intent(inout) :: kn(:)
        real(dp), intent(out), optional :: diag(4)
        real(dp), intent(in), optional :: Z_guess
        real(dp), parameter :: LN_MIN = -700d0
        integer, parameter :: MAX_WINDOW = GSD_WINDOW_MAX
        type(CellState) :: cell
        type(RTGState) :: st
        type(RTGResult) :: rr
        real(dp) :: Dcl(ISRF_ND), zg, up0, dn0, up1, dn1, lnf, lse, lnP, upz, reach, m, sm
        integer :: n, lo, first, last, z, zmn, zmx, j
        logical :: dg, set
        k = 0d0
        nk = 0
        n_first = n_lo
        if (present(diag)) diag = 0d0
        call rtgroups_gsd_node(ii, a)
        if (solve) then
            zg = -huge(1d0)
            if (present(Z_guess)) zg = Z_guess
            if (rtg_lattice .and. rtgroups_lg_fits(ii)) then
                call rtgroups_solve_lg(ii, Np, egy, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg, zg, 0d0, &
                                       RTG_ALPHA_NONE, rr, Dcl, dg)
            else
                st = RTGState()
                call rtgroups_solve_bin(ii, Np, egy, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg, zg, st, 0d0, &
                                        RTG_ALPHA_NONE, rr)
            end if
            Zstar = rr%Zstar
            Zsigma = rr%Zsigma
        end if
        call gsd_law_top(law, a, gsd_law_atoms(law, a, rho), zt, ch)
        zmn = nint(rtg(ii)%Zmin)
        zmx = nint(rtg(ii)%Zmax)
        reach = Zstar + 40d0*max(Zsigma, 0.5d0) + 10d0
        set = .false.
        ! the first passage into zt + 1 (the mirror's _first_passage: ln P from the window's maximum and sum)
        n = zt + 1
        if (ch /= GSD_CH_NONE .and. n - 1 <= zmx .and. n - 1 >= zmn .and. &
            & dble(n - 1) - Zstar <= 40d0*max(Zsigma, 0.5d0) + 10d0) then
            call prepare()
            lo = window_lo(n)
            if (.not. allocated(gsd_lnf_w)) allocate(gsd_lnf_w(0:GSD_WINDOW_MAX))
            gsd_lnf_w(0) = 0d0
            call ud_int(cell, lo, up0, dn0)
            do j = 1, n - 1 - lo
                call ud_int(cell, lo + j, up1, dn1)
                gsd_lnf_w(j) = gsd_lnf_w(j - 1) + (log(max(up0, RTG_TINY)) - log(max(dn1, RTG_TINY)))
                up0 = up1
            end do
            m = maxval(gsd_lnf_w(0:n - 1 - lo))
            sm = 0d0
            do j = 0, n - 1 - lo
                sm = sm + exp(gsd_lnf_w(j) - m)
            end do
            lnP = gsd_lnf_w(n - 1 - lo) - (m + log(sm))
            if (present(diag)) diag(1:2) = (/dble(lo), lnP/)
            if (lnP >= LN_MIN) then
                k = up0*exp(lnP)
                if (present(diag)) diag(3:4) = (/up0, 1d0/)
            end if
        end if
        ! the steps
        if (n_hi < n_lo) return
        first = max(n_lo, zmn + 1)
        last = min(n_hi, zmx + 1)
        if (reach < dble(huge(1)) - 2d0) last = min(last, floor(reach) + 1)
        if (last < first) return
        if (.not. allocated(kn)) allocate(kn(max(last - first + 1, 64)))
        if (last - first + 1 > size(kn)) then
            deallocate(kn)
            allocate(kn(2*(last - first + 1)))
        end if
        call prepare()
        lo = window_lo(first)
        n_first = first
        nk = last - first + 1
        call ud_int(cell, lo, up0, dn0)
        lnf = 0d0
        lse = 0d0
        do z = lo, last - 1
            if (z > lo) then
                call ud_int(cell, z, up1, dn1)
                lnf = lnf + (log(max(up0, RTG_TINY)) - log(max(dn1, RTG_TINY)))
                lse = max(lse, lnf) + log1p(exp(-abs(lse - lnf)))
                up0 = up1
            end if
            if (z >= first - 1) then
                ! k_n at n = z + 1: Up(z) P_n(z), ln P_n(z) = lnf(z) - ln sum_{lo..z} e^lnf
                upz = up0
                lnP = lnf - lse
                kn(z + 2 - first) = 0d0
                if (lnP >= LN_MIN) kn(z + 2 - first) = upz*exp(max(lnP, -745d0))
            end if
        end do
    contains
        subroutine prepare()
            if (set) return
            if (any(rtg(ii)%egy_used /= egy(1:rtg(ii)%nG))) call rtgroups_set_group_energies(ii, egy)
            call set_cell(cell, ii, Np, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg)
            set = .true.
        end subroutine prepare
        integer function window_lo(nn)
            integer, intent(in) :: nn
            window_lo = max(zmn, nn - 1 - MAX_WINDOW, &
                            min(nn - 1 - ceiling(10d0*Zsigma + 10d0), floor(Zstar - 10d0*Zsigma - 10d0)))
        end function window_lo
    end subroutine rtgroups_gsd_disruption

    subroutine rtgroups_gsd_cap(ii, zt, auto, Zmean, Zsigma, Gamma, Lambda, capped, keep, ac, ae, lo, n, P)
        ! NGSD=1, the disruption law's charge cap (the mirror: pyCALIMA gsd.charging.ChargeState.capped): GSD bin ii's
        ! charge after its last solve (call it right after the solve, as rtgroups_gsd_pz) with P(Z) truncated at zt.
        ! Where the exact P(Z) (rtgroups_gsd_pz, model off) holds no charge above zt nothing changes (capped false).
        ! Else, with Pe the exact P(Z), Pc the capped one (g on every charge from max(Zmin, min(zt - ceiling(10 sigma +
        ! 10), floor(Z* - 8 sigma - 10))) to min(zt, Zmax), trimmed below 1e-12 of its maximum, normalised) and keep the
        ! share of Pe at or below zt, each of <Z>, the variance, Gamma, Lambda and alpha becomes X = X_c + keep (X_in -
        ! X_e): its value over Pc plus the solve's closure error over Pe in the share keep; the autoionisation auto (at
        ! Zmin) scales by Pc(Zmin)/Pe(Zmin), and is added to Lambda (in: without it; out: with it). For the caller's
        ! alpha = ac + keep (alpha - ae): ac, ae the recombination sum_{Z <= Zth_i} P(Z) pi a^2 v_i J~(Z, 1) / m_i^1/2
        ! (as the solve's) over Pc and Pe. lo, n, P: the capped P(Z) on lo .. lo + n - 1 (the growth's record; n = 0
        ! where it does not fit size(P)). rtgroups_gsd_pz_set gives a bin without a solve (the no-photon table) the
        ! state this needs.
        implicit none
        integer, intent(in) :: ii, zt
        real(dp), intent(in) :: auto
        real(dp), intent(inout) :: Zmean, Zsigma, Gamma, Lambda
        logical, intent(out) :: capped
        real(dp), intent(out) :: keep, ac(RTG_NRI), ae(RTG_NRI)
        integer, intent(out) :: lo, n
        real(dp), intent(out) :: P(:)
        real(dp), parameter :: LN_TAIL = log(1d-12)
        real(dp), allocatable :: pe(:), pc(:), lnf(:)
        integer :: elo, en, zt1, clo, j, k1, k2, nmax
        real(dp) :: me, mc, ve, vc, ge, le, gc, lc, g1, l1, up0, dn0, up1, dn1, m, sm, pe0, pc0, au, z
        logical :: ok
        capped = .false.
        keep = 1d0
        ac = 0d0
        ae = 0d0
        lo = 0
        n = 0
        if (pz_bin /= ii .or. pz_gen /= rtg(ii)%gen) return
        ! the exact P(Z): its highest charge is at most max(the discrete window's top, ceiling(Z* + 8 sigma + 10))
        if (pz_kind == 1 .and. .not. rtg_lattice) then
            if (pz_hi <= zt) return
            nmax = pz_hi - pz_lo + 1
        else
            if (dble(zt) >= pz_zs + 8d0*pz_sg + 10d0) return
            nmax = 2*ceiling(8d0*pz_sg + 10d0) + 3
        end if
        allocate(pe(nmax))
        call rtgroups_gsd_pz(ii, .false., nmax, elo, en, pe, ok)
        if (.not. ok .or. en == 0) then
            deallocate(pe)
            return
        end if
        if (elo + en - 1 <= zt) then
            deallocate(pe)
            return
        end if
        ! the capped P(Z)
        zt1 = min(zt, nint(rtg(ii)%Zmax))
        clo = max(nint(rtg(ii)%Zmin), min(zt1 - ceiling(10d0*pz_sg + 10d0), floor(pz_zs - 8d0*pz_sg - 10d0)))
        if (zt1 < clo) then
            clo = zt1
            allocate(pc(1))
            pc(1) = 1d0
            k1 = 1; k2 = 1
        else
            allocate(lnf(0:zt1 - clo), pc(zt1 - clo + 1))
            lnf(0) = 0d0
            call ud_int(pz_cell, clo, up0, dn0)
            do j = 1, zt1 - clo
                call ud_int(pz_cell, clo + j, up1, dn1)
                lnf(j) = lnf(j - 1) + (log(max(up0, RTG_TINY)) - log(max(dn1, RTG_TINY)))
                up0 = up1
            end do
            m = maxval(lnf)
            lnf = lnf - m
            k1 = -1; k2 = -1
            do j = 0, zt1 - clo
                if (lnf(j) > LN_TAIL) then
                    if (k1 < 0) k1 = j
                    k2 = j
                end if
            end do
            sm = 0d0
            do j = k1, k2
                pc(j - k1 + 1) = 0d0
                if (lnf(j) > LN_TAIL) pc(j - k1 + 1) = exp(lnf(j))
                sm = sm + pc(j - k1 + 1)
            end do
            pc(1:k2 - k1 + 1) = pc(1:k2 - k1 + 1)/sm
            clo = clo + k1
            k2 = k2 - k1 + 1
            k1 = 1
            deallocate(lnf)
        end if
        capped = .true.
        ! the moments and rates over both
        keep = 1d0
        me = 0d0; ve = 0d0; ge = 0d0; le = 0d0; pe0 = 0d0; ae = 0d0
        do j = 1, en
            z = dble(elo + j - 1)
            if (z > dble(zt)) keep = keep - pe(j)
            me = me + pe(j)*z
        end do
        keep = max(0d0, keep)               ! (round-off left -6e-17 where P(Z) lies wholly above zt: CODE B9 j)
        do j = 1, en
            z = dble(elo + j - 1)
            ve = ve + pe(j)*(z - me)**2
            call heating_cooling(pz_cell, z, g1, l1)
            ge = ge + pe(j)*g1
            le = le + pe(j)*l1
            if (z == rtg(ii)%Zmin) pe0 = pe0 + pe(j)
        end do
        call alpha_over(elo, en, pe, ae)
        mc = 0d0; vc = 0d0; gc = 0d0; lc = 0d0; pc0 = 0d0
        do j = 1, k2
            mc = mc + pc(j)*dble(clo + j - 1)
        end do
        do j = 1, k2
            z = dble(clo + j - 1)
            vc = vc + pc(j)*(z - mc)**2
            call heating_cooling(pz_cell, z, g1, l1)
            gc = gc + pc(j)*g1
            lc = lc + pc(j)*l1
            if (z == rtg(ii)%Zmin) pc0 = pc0 + pc(j)
        end do
        call alpha_over(clo, k2, pc, ac)
        Zmean = mc + keep*(Zmean - me)
        Zsigma = sqrt(max(vc + keep*(Zsigma**2 - ve), 0d0))
        Gamma = gc + keep*(Gamma - ge)
        au = auto
        if (au /= 0d0 .and. pe0 > 0d0) au = auto*pc0/pe0
        Lambda = lc + keep*(Lambda - le) + au
        if (k2 <= size(P)) then
            lo = clo
            n = k2
            P(1:n) = pc(1:k2)
        end if
        deallocate(pe, pc)
    contains
        subroutine alpha_over(zlo, nz, pp, al)
            integer, intent(in) :: zlo, nz
            real(dp), intent(in) :: pp(:)
            real(dp), intent(out) :: al(RTG_NRI)
            integer :: jj, ri
            real(dp) :: aa, zz
            al = 0d0
            do jj = 1, nz
                if (.not. pp(jj) > 0d0) cycle
                zz = dble(zlo + jj - 1)
                aa = pz_cell%geoA*ds87_J_int(pz_cell, zz, abs(zlo + jj - 1), 1d0, pz_cell%tau_ion(1))
                do ri = 1, RTG_NRI
                    if (zz <= rtg(ii)%Zth(ri)) al(ri) = al(ri) + pp(jj)*aa
                end do
            end do
            al = al/sqrt(RI_MASS)
        end subroutine alpha_over
    end subroutine rtgroups_gsd_cap

    subroutine rtgroups_gsd_pz_set(ii, Np, egy, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg, Zstar, Zsigma)
        ! GSD bin ii (at its current radius) in this cell as rtgroups_gsd_pz and rtgroups_gsd_cap take it after a full
        ! solve with mode Zstar and width Zsigma (the exact P(Z) within 8 sigma + 10 of Zstar): for a bin charged from
        ! the no-photon table (dust_gsd_isrf), whose Z*, sigma are the table's
        implicit none
        integer, intent(in) :: ii
        real(dp), intent(in) :: Np(:), egy(:), c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg, Zstar, Zsigma
        type(CellState) :: cell
        if (any(rtg(ii)%egy_used /= egy(1:rtg(ii)%nG))) call rtgroups_set_group_energies(ii, egy)
        call set_cell(cell, ii, Np, c_red, T, ne, n_Hp, n_Hep, n_Hepp, G0_bg)
        call pz_keep_cell(cell, ii, 3)
        pz_zs = Zstar
        pz_sg = Zsigma
    end subroutine rtgroups_gsd_pz_set

    integer function rtgroups_gsd_material(ii)
        ! GSD bin ii's material: its radius tables' code, 1 graphite or 2 silicate
        implicit none
        integer, intent(in) :: ii
        rtgroups_gsd_material = rtr(rtg(ii)%r1)%material
    end function rtgroups_gsd_material

    subroutine gsd_wide_gh3(cell, Zmean, Zsigma, gam, lam)
        ! gsd_charge_gh3 (the NGSD=1 default): Gamma and Lambda of a wide P(Z) as the 3-point Gauss-Hermite average over
        ! the Gaussian of its <Z> and sigma, weights (1, 4, 1)/6 at <Z> + sigma 3^1/2 (-1, 0, 1), in place of the rates
        ! at <Z> alone (WDB06rt's wide closure, 5-8 % low for 10-200 nm grains in cold gas: CALIMA_GSD_dev
        ! studies/charging_nort_20261130, F18). gam, lam: in, the closure's rates at <Z> (the central node); out, the
        ! average. The outer nodes, within the bin's Zmin..Zmax, take the rates linear between the integer charges
        ! around them (P(Z) lives on the integers; the kernels' continuation between them is not monotone). The mirror:
        ! pyCALIMA gsd.charging.wide_gh3. The solve's d/d ln T (the served T(1 +- 1e-5) calls) stay those of the
        ! rates at <Z> (labelled).
        implicit none
        type(CellState), intent(in) :: cell
        real(dp), intent(in) :: Zmean, Zsigma
        real(dp), intent(inout) :: gam, lam
        real(dp), parameter :: GH_X = 1.7320508075688772d0
        real(dp), parameter :: GH_W(3) = (/1d0/6d0, 4d0/6d0, 1d0/6d0/)
        real(dp) :: z, z0, f, g0, g1, l0, l1, gk(2), lk(2)
        integer :: k
        do k = 1, 2
            z = min(max(Zmean + Zsigma*merge(-GH_X, GH_X, k == 1), rtg(cell%bin)%Zmin), rtg(cell%bin)%Zmax)
            z0 = min(dble(floor(z)), rtg(cell%bin)%Zmax - 1d0)
            f = z - z0
            call heating_cooling(cell, z0, g0, l0)
            call heating_cooling(cell, z0 + 1d0, g1, l1)
            gk(k) = (1d0 - f)*g0 + f*g1
            lk(k) = (1d0 - f)*l0 + f*l1
        end do
        gam = GH_W(1)*gk(1) + GH_W(2)*gam + GH_W(3)*gk(2)
        lam = GH_W(1)*lk(1) + GH_W(2)*lam + GH_W(3)*lk(2)
    end subroutine gsd_wide_gh3

    subroutine pz_keep_cell(cell, ii, kind)
        ! the cell of GSD bin ii's solve, for rtgroups_gsd_pz (kind: 3 a full solve, 2 LG5; a discrete full solve sets 1)
        implicit none
        type(CellState), intent(in) :: cell
        integer, intent(in) :: ii, kind
        pz_cell = cell
        pz_bin = ii
        pz_gen = rtg(ii)%gen
        pz_kind = kind
        pz_nouter = 0
    end subroutine pz_keep_cell

    subroutine rtgroups_gsd_pz(ii, model, nmax, lo, n, P, ok)
        ! NGSD=1 (RAMSES process 3b): P(Z) of GSD bin ii from its last solve (call it right after the solve, before
        ! another solve or set_cell of the bin), for the growth law's Coulomb factors (the mirror: pyCALIMA
        ! gsd.charging.ChargeState.exact_distribution, model_distribution). On the charges lo .. lo + n - 1, normalised,
        ! trimmed where P < 1e-12 of its maximum (0 inside the range where trimmed):
        !  - a discrete full solve with rtg_lattice off: its window;
        !  - else (model false, or a full solve): g = ln Up(Z) - ln Down(Z + 1) (g_ud) on every charge within
        !    8 sigma + 10 of Z*, ln P its cumulative sum (exact);
        !  - model, an LG5 solve: g from the solve's own model (tail_sums' nodes: the window, the kink charges -2 .. 1
        !    within the range, wide_moments' outer nodes, two charges between Z = 1 and the window; PCHIP, linear
        !    beyond) on the same charges.
        ! ok false (n = 0): no solve of this bin left its cell, or more than nmax charges
        implicit none
        integer, intent(in) :: ii, nmax
        logical, intent(in) :: model
        integer, intent(out) :: lo, n
        real(dp), intent(out) :: P(:)
        logical, intent(out) :: ok
        real(dp), parameter :: LN_TAIL = log(1d-12)
        real(dp), allocatable :: lnf(:)
        type(PchipG) :: pg
        integer :: hi, klo, khi, j, k1, k2, kq, q, nwin
        real(dp) :: m, sm, up0, dn0, up1, dn1
        logical :: use_model
        ok = .false.
        n = 0
        lo = 0
        if (pz_bin /= ii .or. pz_gen /= rtg(ii)%gen) return
        if (pz_kind == 1 .and. .not. rtg_lattice) then
            n = pz_hi - pz_lo + 1
            if (n > nmax) then
                n = 0
                return
            end if
            lo = pz_lo
            P(1:n) = pz_win(1:n)
            ok = .true.
            return
        end if
        klo = nint(rtg(ii)%Zmin)
        khi = nint(rtg(ii)%Zmax)
        lo = max(klo, floor(pz_zs - 8d0*pz_sg - 10d0))
        hi = min(khi, ceiling(pz_zs + 8d0*pz_sg + 10d0))
        use_model = model .and. pz_kind == 2
        if (use_model) then
            nwin = pz_nw - 1
            pg%n = 0
            do j = 0, nwin - 1
                call pg_add(pg, dble(pz_k0 + j), pz_gg(j))
            end do
            do kq = -2, 1
                if (kq >= pz_k0 .and. kq <= pz_k0 + nwin - 1) cycle
                if (kq < klo .or. kq + 1 > khi .or. kq < lo .or. kq > hi - 1) cycle
                call pg_add(pg, dble(kq), g_ud(pz_cell, kq))
            end do
            do q = 1, pz_nouter
                if (pz_kouter(q) < klo .or. pz_kouter(q) + 1 > khi) cycle
                if (pg_has(pg, dble(pz_kouter(q)))) cycle
                call pg_add(pg, dble(pz_kouter(q)), pz_gouter(q))
            end do
            if (pz_k0 > 1 .and. lo <= 1) then
                do q = 1, 2
                    kq = nint(1d0 + dble(pz_k0 - 1)*dble(q)/3d0)
                    if (kq <= 1 .or. kq >= pz_k0) cycle
                    if (pg_has(pg, dble(kq))) cycle
                    call pg_add(pg, dble(kq), g_ud(pz_cell, kq))
                end do
            end if
            call pg_build(pg)
        end if
        allocate(lnf(0:hi - lo))
        lnf(0) = 0d0
        if (use_model) then
            do j = 1, hi - lo
                lnf(j) = lnf(j - 1) + pg_value(pg, dble(lo + j - 1))
            end do
        else if (hi > lo) then
            ! g_ud(Z) = ln Up(Z) - ln Down(Z + 1) with one ud_int per charge: Up(Z) kept from the call at Z, Down(Z + 1)
            ! from the call at Z + 1 (g_ud calls both at every Z: the same numbers, half the calls)
            call ud_int(pz_cell, lo, up0, dn0)
            do j = 1, hi - lo
                call ud_int(pz_cell, lo + j, up1, dn1)
                lnf(j) = lnf(j - 1) + (log(max(up0, RTG_TINY)) - log(max(dn1, RTG_TINY)))
                up0 = up1
            end do
        end if
        m = maxval(lnf)
        lnf = lnf - m
        k1 = -1
        k2 = -1
        do j = 0, hi - lo
            if (lnf(j) > LN_TAIL) then
                if (k1 < 0) k1 = j
                k2 = j
            end if
        end do
        n = k2 - k1 + 1
        if (n > nmax .or. k1 < 0) then
            n = 0
            deallocate(lnf)
            return
        end if
        sm = 0d0
        do j = k1, k2
            P(j - k1 + 1) = 0d0
            if (lnf(j) > LN_TAIL) P(j - k1 + 1) = exp(lnf(j))
            sm = sm + P(j - k1 + 1)
        end do
        P(1:n) = P(1:n)/sm
        lo = lo + k1
        deallocate(lnf)
        ok = .true.
    end subroutine rtgroups_gsd_pz

    real(dp) function rtgroups_gsd_jtilde(a, T, Z, q)
        ! DS87's J-tilde (ds87_J, with the image potential) of a grain of radius a [cm] and charge Z for an impactor of
        ! charge q at T [K] (tau = a k T / (q e)^2, ds87_tau's floors)
        implicit none
        real(dp), intent(in) :: a, T, Z, q
        rtgroups_gsd_jtilde = ds87_J(Z, q, max(a*RTG_KB*T / max(q*q*RTG_ESTATC*RTG_ESTATC, RTG_TINY), RTG_TINY))
    end function rtgroups_gsd_jtilde

    real(dp) function rtgroups_gsd_dz(a, T, q, lo, n, P)
        ! the Coulomb factor <J~(Z, q)> over P(Z) on the charges lo .. lo + n - 1 (rtgroups_gsd_pz) of a grain of radius
        ! a [cm] at T [K] (the mirror: ChargeState.ion_focusing)
        implicit none
        real(dp), intent(in) :: a, T, q, P(:)
        integer, intent(in) :: lo, n
        real(dp) :: tau
        integer :: k
        tau = max(a*RTG_KB*T / max(q*q*RTG_ESTATC*RTG_ESTATC, RTG_TINY), RTG_TINY)
        rtgroups_gsd_dz = 0d0
        do k = 1, n
            if (P(k) > 0d0) rtgroups_gsd_dz = rtgroups_gsd_dz + P(k)*ds87_J(dble(lo + k - 1), q, tau)
        end do
    end function rtgroups_gsd_dz

#ifdef RTZ
    real(dp) function rtgroups_gsd_neff(nElement, xelem_ions) result(n_eff)
        ! NGSD=1: the singly charged ions of the charge solve as one effective H+, n_eff = sum over every element RTZ
        ! tracks with a z = 1 stage of n_i (m_H+/m_i)^1/2 (H+, He+, C+, ...). Their capture currents differ only by
        ! the thermal speed, so this is exact (CALIMA_GSD_dev studies/charging_nort_20261130, follow-up 2); the solve
        ! then takes He+ at 0 and He++ as it is. The ion masses: the solve's M_HION and M_HEION, the others RTZ's
        ! atomic masses. The mirror: pyCALIMA gsd.charging.effective_ions.
        use rtz_module, only: elements
        implicit none
        real(dp), intent(in) :: nElement(:), xelem_ions(:,:)
        integer :: iel
        real(dp) :: m
        n_eff = 0d0
        do iel = 1, size(nElement)
            if (elements(iel)%n_ions < 2) cycle
            m = elements(iel)%atomic_mass_g
            if (iel == 1) m = M_HION
            if (iel == 2) m = M_HEION
            n_eff = n_eff + nElement(iel)*xelem_ions(iel,2)*sqrt(M_HION/m)
        end do
    end function rtgroups_gsd_neff

    subroutine rtgroups_gsd_ions(nElement, xelem_ions, n_z1, m_z1)
        ! the z = 1 ion densities [cm^-3] and masses [g] that rtgroups_gsd_neff sums, per element (0 where RTZ has no
        ! z = 1 stage): the single-cell replay's trace
        use rtz_module, only: elements
        implicit none
        real(dp), intent(in) :: nElement(:), xelem_ions(:,:)
        real(dp), intent(out) :: n_z1(:), m_z1(:)
        integer :: iel
        n_z1 = 0d0
        m_z1 = 0d0
        do iel = 1, size(nElement)
            if (elements(iel)%n_ions < 2) cycle
            m_z1(iel) = elements(iel)%atomic_mass_g
            if (iel == 1) m_z1(iel) = M_HION
            if (iel == 2) m_z1(iel) = M_HEION
            n_z1(iel) = nElement(iel)*xelem_ions(iel,2)
        end do
    end subroutine rtgroups_gsd_ions
#endif
#endif

end module dust_charging