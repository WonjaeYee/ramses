! rtz_coolrates_module.f90
module rtz_coolrates_module
  use amr_parameters, only: dp
  use safe_math, only: safe_exp
  implicit none

  private  ! everything is private by default
  public :: initialize_high_temperature_metal_cooling, initialize_fine_structure_tables
  public :: all_cooling

  ! The terms of all_cooling that do not depend on T (cosmic-ray heating, UVB and G0 photoheating,
  ! photoheating by the local field). The caller keeps them from its call at T (t_indep_out) and
  ! passes them to the T(1 +- 1e-5) calls of its dC/dT (t_indep_in), which then skip them
  type, public :: TIndepHeat
     real(dp) :: cosmic_ray = 0d0, uvb = 0d0, uvb_G0 = 0d0, local = 0d0
  end type TIndepHeat

  ! Constants
  real(dp):: MIN_METAL_COOL_DENS = 1.d-10 ! minimum number density to calc cooling
  real(dp):: MIN_COOL_ION = 1.d-10 !//minimum number density to calculate cooling for a particular ion
  real(dp):: KB = 1.380649d-16 ! erg/K
  real(dp):: C_CGS = 2.9979246d10 ! cm/s
  real(dp):: H_PLANCK = 6.626196d-27 ! erg * s
  real(dp):: EV_2_ERG = 1.602d-12
  real(dp), parameter:: G_GRAV_CGS = 6.67430d-8       ! cm^3 g^-1 s^-2
  real(dp), parameter:: MH_CGS = 1.6735575d-24        ! g
  real(dp), parameter:: PI_CGS = 3.1415926535897932d0

  ! Initialize the relevant arrays
  integer, parameter:: N_HIGH_T_COOLING_TEMP = 121
  real(dp):: high_t_cooling_temp(N_HIGH_T_COOLING_TEMP)
  ! log10 Lambda_ion(T, n_e) [erg cm^3 s^-1] per ion and electron, (T, n_e, element, ion stage), from one-zone Cloudy
  ! models of each ion alone (data_dir/high_T_cooling/<ELEMENT>/all_cool_ne.dat, utils/py/rtz/make_metal_cooling_tables.py).
  ! The n_e axis: lines with critical densities near the gas density are collisionally de-excited (N III 57 um: 0.62x
  ! the low-density value at n_e = 300 cm^-3, S III 0.91x); the earlier tables were the n_e = 1 cm^-3 limit only.
  ! Nothing else matters to Lambda_ion at < 0.1% (the ion's abundance, n(H+), n(H0) in ionized gas, grains), and the
  ! radiation field <= 2%: see the generator. Outside the n_e grid, clamped (below: the low-density limit).
  integer:: n_ne_cool = 0
  real(dp):: lgne_cool_min, dlgne_cool
  real(dp):: lgT_CIE_min = 0.d0, dlgT_CIE = 0.d0
  real(dp), pointer, contiguous:: high_t_cooling_rates(:,:,:,:) => null()   ! (j, i, T, n_e), node-shared with shared_tables
  integer, parameter:: N_HIGH_T_COOLING_TEMP_CIE = 500
  real(dp):: high_t_cooling_temp_CIE(N_HIGH_T_COOLING_TEMP_CIE)
  real(dp):: high_t_cooling_fracs_CIE(N_HIGH_T_COOLING_TEMP_CIE,27,27)
  logical:: high_t_cooling_rates_tflag(27,27)
  ! For the ions with a fine-structure solver (high_t_cooling_rates_tflag), the table without its
  ! ground-term fine-structure lines (log10): the table minus the solver at the table's own
  ! conditions (each n_e of the grid, no other collider). Below 1e4 K the solver replaces the table for
  ! these ions, and this keeps the optical/UV forbidden lines ([O III] 5007, [N II] 6584, ...) the
  ! solver does not have.
  real(dp), pointer, contiguous:: high_t_cooling_rates_opt(:,:,:,:) => null()
  real(dp):: fs_cool_tab(27,160,8)  ! Array for fine structure cooling rates  
  ! the CMB intensities at the lines of each fine-structure species, for the redshift they were last
  ! computed at (they depend on nothing else); per MPI rank, as the CT rate cache
  real(dp), save:: cmb3_z(27) = -1d0, cmb3_Bnu(3,27) = 0d0
  real(dp), save:: cmb2_z(27) = -1d0, cmb2_Bnu(27) = 0d0
  ! the level solvers' per-species constants (their fixed wavelengths, A and g), kept from the first call of each
  ! species (keyed by its first table line idx_0); the log10 of the last T; the collision-rate table with the
  ! colliders contiguous, fs_tab_t(k, line, itemp) = fs_cool_tab(line, itemp, k), its 161st temperature = the 160th
  real(dp), save:: fs3_c(12,27) = 0d0, fs2_c(4,27) = 0d0
  logical, save:: fs3_ok(27) = .false., fs2_ok(27) = .false.
  real(dp), save:: fs_lT_T = -1d0, fs_lT = 0d0
  real(dp), save:: fs_tab_t(8,27,161) = 0d0

  real(dp):: G0_heating_rates(26) = (/ &
    0.d0, & ! 1 - Hydrogen
    0.d0, & ! 2 - Helium
    0.d0, & ! 3
    0.d0, & ! 4
    0.d0, & ! 5
    4.561312122d-22, & ! 6 - Carbon
    0.d0, & ! 7 - Nitrogen
    0.d0, & ! 8 - Oxygen
    0.d0, & ! 9
    0.d0, & ! 10 - Neon
    0.d0, & ! 11
    2.123365613d-22, & ! 12 - Magnesium
    0.d0, & ! 13
    1.31761296d-20, & ! 14 - Silicon
    0.d0, & ! 15
    2.03835276d-21, & ! 16 - Sulfur
    0.d0, & ! 17
    0.d0, & ! 18
    0.d0, & ! 19
    0.d0, & ! 20
    0.d0, & ! 21
    0.d0, & ! 22
    0.d0, & ! 23
    0.d0, & ! 24
    0.d0, & ! 25
    1.451738808d-21 & ! 26 - Iron
    /)

CONTAINS

FUNCTION collisional_ionization_cooling_HI(T) result(rate)
    ! From Cen 1992
    implicit none
    real(dp), intent(in):: T
    real(dp):: rate
    real(dp)::term_1, term_2, term_3

    term_1 = 1.27d-21 * sqrt(T)
    term_2 = 1.d0 /(1.d0 + sqrt(T/1.d5))
    term_3 = safe_exp(-157809.1d0/T)
    rate = term_1 * term_2 * term_3

    rate = MAX(rate,1.d-100)

END FUNCTION collisional_ionization_cooling_HI

FUNCTION collisional_ionization_cooling_HeI(T) result(rate)
    ! From Cen 1992
    implicit none
    real(dp), intent(in):: T
    real(dp):: rate
    real(dp)::term_1, term_2, term_3

    term_1 = 9.38d-22 * sqrt(T)
    term_2 = 1.d0 /(1.d0 + sqrt(T/1.d5))
    term_3 = safe_exp(-285335.4d0/T)
    rate = term_1 * term_2 * term_3

    rate = MAX(rate,1.d-100)

END FUNCTION collisional_ionization_cooling_HeI

FUNCTION collisional_ionization_cooling_HeII(T) result(rate)
    ! From Cen 1992
    implicit none
    real(dp), intent(in):: T
    real(dp):: rate
    real(dp)::term_1, term_2, term_3

    term_1 = 4.95d-22 * sqrt(T)
    term_2 = 1.d0 /(1.d0 + sqrt(T/1.d5))
    term_3 = safe_exp(-631515.d0/T)
    rate = term_1 * term_2 * term_3

    rate = MAX(rate,1.d-100)

END FUNCTION collisional_ionization_cooling_HeII

FUNCTION recombination_cooling_case_B_HII(T) result(rate)
    ! From Hui & Gnedin 1997
    implicit none
    real(dp), intent(in):: T
    real(dp):: rate
    real(dp)::term_1, term_2, term_3, lam_HI

    lam_HI = 315614.d0 / T
    term_1 = 3.435d-30 * T
    term_2 = lam_HI**1.97d0
    term_3 = (1.d0 + ((lam_HI/2.25d0)**0.376d0))**(-3.72d0)
    rate = term_1 * term_2 * term_3

    rate = MAX(rate,1.d-100)

END FUNCTION recombination_cooling_case_B_HII

FUNCTION recombination_cooling_case_B_HeII(T) result(rate)
    ! From Hui & Gnedin 1997
    implicit none
    real(dp), intent(in):: T
    real(dp):: rate
    real(dp)::term_1, term_2, lam_HeI

    lam_HeI = 570670.d0 / T
    term_1 = KB * T * 1.26d-14
    term_2 = lam_HeI**0.75d0
    rate = term_1 * term_2

    rate = MAX(rate,1.d-100)

END FUNCTION recombination_cooling_case_B_HeII

FUNCTION recombination_cooling_case_B_HeIII(T) result(rate)
    ! From Hui & Gnedin 1997
    implicit none
    real(dp), intent(in):: T
    real(dp):: rate
    real(dp)::term_1, term_2, term_3, lam_HeII

    lam_HeII = 1263030.d0 / T
    term_1 = 8.d0 * 3.435d-30 * T
    term_2 = lam_HeII**1.97d0
    term_3 = (1.d0 + ((lam_HeII/2.25d0)**0.376d0))**(-3.72d0)
    rate = term_1 * term_2 * term_3

    rate = MAX(rate,1.d-100)

END FUNCTION recombination_cooling_case_B_HeIII

FUNCTION dielectronic_recombination_cooling_HeII(T) result(rate)
    ! From Black 1981
    implicit none
    real(dp), intent(in):: T
    real(dp):: rate
    real(dp)::term_1, term_2, term_3

    term_1 = 1.24d-13 / (T * sqrt(T))
    term_2 = safe_exp(-470000.d0/T)
    term_3 = 1.d0 + (0.3d0 * safe_exp(-94000.d0/T))
    rate = term_1 * term_2 * term_3

    rate = MAX(rate,1.d-100)

END FUNCTION dielectronic_recombination_cooling_HeII

FUNCTION collisional_excitation_cooling_HI(T) result(rate)
    ! From Cen 1992
    implicit none
    real(dp), intent(in):: T
    real(dp):: rate
    real(dp)::term_1, term_2, term_3

    term_1 = 7.5d-19
    term_2 = 1.d0 /(1.d0 + sqrt(T/1.d5))
    term_3 = safe_exp(-118348.d0/T)
    rate = term_1 * term_2 * term_3

    rate = MAX(rate,1.d-100)

END FUNCTION collisional_excitation_cooling_HI

FUNCTION collisional_excitation_cooling_HI_seon20(T) result(rate)
    ! From Cen 1992
    implicit none
    real(dp), intent(in):: T
    real(dp):: rate

    rate = 4.13d-19 * safe_exp(-117744.0d0/T)

    rate = MAX(rate,1.d-100)

END FUNCTION collisional_excitation_cooling_HI_seon20

FUNCTION collisional_excitation_cooling_HI_2s(T) result(rate)
    ! Collisional excitation H(1s) -> H(2s), which decays by two-photon emission and so is not in
    ! the Lyman-alpha rate of collisional_excitation_cooling_HI_seon20. Effective collision
    ! strengths of Anderson et al. (2000, 2002 erratum), as tabulated in Cloudy's h_coll_str.dat,
    ! interpolated linearly in ln(kT) and held constant outside 0.5-25 eV;
    ! Lambda = E_12 * 8.629e-6 Upsilon / (g_1 sqrt(T)) exp(-E_12/kT), g_1 = 2, E_12 = 10.199 eV.
    implicit none
    real(dp), intent(in):: T
    real(dp):: rate
    real(dp), parameter:: kT_tab(8) = (/ 0.5d0, 1.d0, 3.d0, 5.d0, 10.d0, 15.d0, 20.d0, 25.d0 /)
    real(dp), parameter:: ups_tab(8) = (/ 0.260d0, 0.296d0, 0.326d0, 0.339d0, 0.373d0, 0.406d0, 0.436d0, 0.461d0 /)
    real(dp), parameter:: E12_K = 118352.d0          ! 10.199 eV / k
    real(dp), parameter:: E12_erg = 10.199d0 * 1.602176634d-12
    real(dp):: kT, ups, w
    integer:: i

    kT = 8.617333d-5 * T
    if (kT <= kT_tab(1)) then
        ups = ups_tab(1)
    else if (kT >= kT_tab(8)) then
        ups = ups_tab(8)
    else
        i = 1
        do while (kT > kT_tab(i+1))
            i = i + 1
        end do
        w = log(kT / kT_tab(i)) / log(kT_tab(i+1) / kT_tab(i))
        ups = ups_tab(i) + w * (ups_tab(i+1) - ups_tab(i))
    end if
    rate = E12_erg * 8.629d-6 * ups / (2.d0 * sqrt(T)) * safe_exp(-E12_K / T)

    rate = MAX(rate,1.d-100)

END FUNCTION collisional_excitation_cooling_HI_2s

FUNCTION collisional_excitation_cooling_HeII(T) result(rate)
    ! From Cen 1992
    implicit none
    real(dp), intent(in):: T
    real(dp):: rate
    real(dp)::term_1, term_2, term_3

    term_1 = 5.54d-17 * (T**(-0.397d0))
    term_2 = 1.d0 /(1.d0 + sqrt(T/1.d5))
    term_3 = safe_exp(-473638.d0/T)
    rate = term_1 * term_2 * term_3

    rate = MAX(rate,1.d-100)

END FUNCTION collisional_excitation_cooling_HeII

FUNCTION bremmstrahlung(T) result(rate)
    ! Osterbrock and Ferland 2006
    implicit none
    real(dp), intent(in):: T
    real(dp):: rate
    real(dp):: g_ff

    ! Frequency-averaged Gaunt factor, Katz, Weinberg & Hernquist (1996).
    ! Without it this expression is ~24% low: benchmarking against Cloudy for a
    ! pure-H HII region gives an implied g_ff of 1.32 at 2e4 K, constant with
    ! depth, which this fit reproduces to 0.4%.
    g_ff = 1.1d0 + 0.34d0 * safe_exp(-(5.5d0 - log10(T))**2 / 3.d0)
    rate = 1.42d-27 * g_ff * sqrt(T)

END FUNCTION bremmstrahlung

FUNCTION compton_cooling(T, a) result(rate)
    ! Haiman+ 1996
    implicit none
    real(dp), intent(in):: T, a
    real(dp):: rate
    real(dp)::term_1, term_2, term_3
    real(dp):: a_inv, a_inv2

    term_1 = 1.017d-37
    a_inv = 2.727d0/a
    a_inv2 = a_inv * a_inv
    term_2 = a_inv2 * a_inv2
    term_3 = T - a_inv
    rate = term_1 * term_2 * term_3

END FUNCTION compton_cooling

FUNCTION H2_cooling(nH, nH2, T) result(rate)
    ! From Moseley 2021
    implicit none
    real(dp), intent(in):: nH, nH2, T
    real(dp):: rate
    real(dp):: T3, T3_15
    real(dp):: n1, n2, n3, n4
    real(dp):: x1, x2, x3, x4
    real(dp):: f1, f2, f3, f4

    T3 = 1d-3 * T
    n1 = 50.d0
    n2 = 450.d0
    n3 = 25.d0
    n4 = 900.d0

    x1 = nH + (5.0d0 * nH2)
    x2 = nH + (4.5d0 * nH2)
    x3 = nH + (0.75d0 * nH2)
    x4 = nH + (0.05d0 * nH2)

    f1 = 1.1d-25 * sqrt(T3) * safe_exp(-0.51d0 / T3)
    f1 = f1 * (((0.7d0 * x1) / (1.d0 + (x1/n1))) + ((0.30d0 * x1)/(1.d0 + (x1/(10.d0*n1)))))

    f2 = 2.0d-25 * T3 * safe_exp(-1.d0 / T3)
    f2 = f2 * (((0.35d0 * x2) / (1.d0 + (x2/n2))) + ((0.65d0 * x2)/(1.d0 + (x2/(10.d0*n2)))))

    T3_15 = T3 * sqrt(T3)
    f3 = 2.4d-24 * T3_15 * safe_exp(-2.0d0 / T3)
    f3 = f3 * (x3 / (1.d0 + (x3/n3)))

    f4 = 1.7d-23 * T3_15 * safe_exp(-4.0d0 / T3)
    f4 = f4 * (((0.45d0 * x4) / (1.d0 + (x4/n4))) + ((0.55d0 * x4)/(1.d0 + (x4/(10.d0*n4)))))

    rate = nH2 * (f1 + f2 + f3 + f4)

    rate = MAX(rate,1.d-100)

END FUNCTION H2_cooling

FUNCTION H2_cooling_G15(T) result(rate)
    ! Cooling due to molecular hydrogen from https://ui.adsabs.harvard.edu/abs/2015MNRAS.453.2901G/abstract
    ! see appendix 4.2.1 eqn 30
    ! returns erg/s
    implicit none
    real(dp), intent(in)::T
    real(dp)::rate
    real(dp)::logT3

    logT3 = LOG10(T/1.d3)
    rate = 0.d0
    rate = -20.584225d0
    rate = rate + (5.0194035d0 * logT3)
    rate = rate - (1.5738805d0 * logT3**2.d0)
    rate = rate - (4.7155769d0 * logT3**3.d0)
    rate = rate + (2.4714161d0 * logT3**4.d0)
    rate = rate + (5.4710750d0 * logT3**5.d0)
    rate = rate - (3.9467356d0 * logT3**6.d0)
    rate = rate - (2.2148338d0 * logT3**7.d0)
    rate = rate + (1.8161874d0 * logT3**8.d0)
    rate = (10.d0**(rate))

    rate = MAX(rate,1.d-100)

END FUNCTION H2_cooling_G15

FUNCTION H2_cooling_GA08(T, n_e, n_HI, n_HII, n_HeI, n_H2) result(rate)
    ! Cooling due to molecular hydrogen
    implicit none
    real(dp), intent(in)::T, n_e, n_HI, n_HII, n_HeI, n_H2
    real(dp)::t3, lt, lt3, ltt, loc_T
    real(dp)::gphdl, HDLR, HDLV, gaHI, gaH2, gaHp, gaHe, gael, galdl
    real(dp)::rate

    rate = 0d0
    loc_T = min(T,9999.9d0)
    if (loc_T .le. 10.d0) then
        return
    end if
    
    lt = log10(loc_T)
    t3 = loc_T/1000.d0
    lt3 = log10(t3)

    ! From glover 2011
    gphdl = H2_cooling_G15(loc_T)

    ! Initialise
    gaHI = 0.d0
    gaH2 = 0.d0
    gaHp = 0.d0
    gaHe = 0.d0
    gael = 0.d0

    ! Glover & Abel (2008) ; low-density limit

    ! Excitation by HI
    if (loc_T .lt. 100.d0) then
        gaHI = 10.d0**(-16.818342d0        &
        &         + 37.383713d0*lt3      &
        &         + 58.145166d0*lt3**2.d0   &
        &         + 48.656103d0*lt3**3.d0   &
        &         + 20.159831d0*lt3**4.d0   &
        &         + 3.847961d0*lt3**5.d0)
    else if (loc_T .lt. 1000.d0) then
        gaHI = 10.d0**(-24.311209d0        &
        &         + 3.5692468d0*lt3      &
        &         - 11.33286d0*lt3**2.d0    &
        &         - 27.850082d0*lt3**3.d0   &
        &         - 21.328264d0*lt3**4.d0   &
        &         - 4.2519023d0*lt3**5.d0)
    ! harley checked that extrapolation to 1e4K is ok
    else if (loc_T .lt. 10000.d0) then
        gaHI = 10.d0**(-24.311209d0        &
        &         + 4.6450521d0*lt3       &
        &         - 3.7209846d0*lt3**2.d0    &
        &         + 5.9369081d0*lt3**3.d0    &
        &         - 5.5108047d0*lt3**4.d0    &
        &         + 1.5538288d0*lt3**5.d0)
    end if

    ! Excitation by H2
    ! harley checked that extrapolation to 1e4K is ok
    if (loc_T .lt. 10000.d0) then
        gaH2 = 10.d0**(-23.962112d0         &
        &        + 2.0943374d0*lt3       &
        &        - 0.77151436d0*lt3**2.d0   &
        &        + 0.43693353d0*lt3**3.d0   &
        &        - 0.14913216d0*lt3**4.d0   &
        &        - 0.033638326d0*lt3**5.d0)
    end if

    ! Excitation by He
    ! harley checked that extrapolation to 1e4K is ok
    if (loc_T .lt. 10000.d0) then
        gaHe = 10.d0**(-23.689237d0        &
        &        + 2.1892372d0*lt3      &
        &        - 0.81520438d0*lt3**2.d0   &
        &        + 0.29036281d0*lt3**3.d0   &
        &        - 0.16596184d0*lt3**4.d0   &
        &        + 0.19191375d0*lt3**5.d0)
    end if

    ! Excitation by H+
    ! Update from glover 2015
    if (loc_T .lt. 10000.d0) then
        gaHp = 10.d0**(-22.089523d0      &
        &        + 1.5714711d0*lt3       &
        &        + 0.015391166d0*lt3**2.d0  &
        &        - 0.23619985d0*lt3**3.d0   &
        &        - 0.51002221d0*lt3**4.d0   &
        &        + 0.32168730d0*lt3**5.d0)
    end if

    ! Excitation by electrons
    ! Update from glover 2015
    if (loc_T .lt. 500.d0) then
        gael = 10.d0**(-21.928796d0         &
        &           + 16.815730d0*lt3       &
        &           + 96.743155d0*lt3**2.d0    &
        &           + 343.19180d0*lt3**3.d0    &
        &           + 734.71651d0*lt3**4.d0    &
        &           + 983.67576d0*lt3**5.d0    &
        &           + 801.81247d0*lt3**6.d0    &
        &           + 364.14446d0*lt3**7.d0    &
        &           + 70.609154d0*lt3**8.d0)    
    else if (loc_T .lt. 10000.d0) then
        gael = 10.d0**(-22.921189d0         &
        &           + 1.6802758d0*lt3       &
        &           + 0.93310622d0*lt3**2.d0   &
        &           + 4.0406627d0*lt3**3.d0    &
        &           - 4.7274036d0*lt3**4.d0    &
        &           - 8.8077017d0*lt3**5.d0    &
        &           + 8.9167183d0*lt3**6.d0    &
        &           + 6.4380698d0*lt3**7.d0    &
        &           - 6.3701156d0*lt3**8.d0)    
    end if

    galdl = gaHI*n_HI + gaH2*n_H2 + gaHe*n_HeI + gaHp*n_HII + gael*n_e ! erg/s

    rate = n_H2*gphdl/(1.d0 + gphdl/galdl) ! erg/cm^3/s

    rate = MAX(rate,1.d-100)

END FUNCTION H2_cooling_GA08

FUNCTION cooling_H2GP(nH,nH2,Tgas) result(rate)
    !cooling from Galli&Palla98
    !taken fron krome
    real(dp), intent(in)::nH,nH2,Tgas
    real(dp)::tm, logT, T3
    real(dp)::rate
    real(dp)::LDL,HDLR,HDLV,HDL

    rate = 0.d0

    tm = max(Tgas, 13.0d0)    ! no cooling below 13 Kelvin
    tm = min(Tgas, 1.d5)      ! fixes numerics
    logT = log10(tm)
    T3 = tm * 1.d-3

    !low density limit in erg/s
    LDL = 1.d1**(-103.d0+97.59d0*logT-48.05d0*logT**2 + 10.8d0*logT**3-0.9032d0*logT**4)*nH

    !this will avoid a division by zero and useless calculations
    if(LDL.eq.0d0) then
        rate = 0d0
        return
    end if

    !high density limit
    HDLR = ((9.5e-22*t3**3.76)/(1.+0.12*t3**2.1)*safe_exp(-(0.13/t3)**3)+&
        3.e-24*safe_exp(-0.51/t3)) !erg/s
    HDLV = (6.7e-19*safe_exp(-5.86/t3) + 1.6e-18*safe_exp(-11.7/t3)) !erg/s
    HDL  = HDLR + HDLV !erg/s

    !to avoid division by zero
    if (HDL.eq.0d0) then
        rate = 0d0
    else
        rate = nH2/(1d0/HDL+1d0/LDL) !erg/cm3/s
    endif

    rate = MAX(rate,1.d-100)

END FUNCTION cooling_H2GP

SUBROUTINE initialize_high_temperature_metal_cooling()
    ! Cloudy tables of metal line cooling
    ! which are valid at high temperature
    use amr_commons, only: myid
    use hydro_parameters, only: data_dir
    implicit none
    integer :: unit_num, ios, i, j

    if(myid.eq.1) write(*,*) 'Initializing High Temperature Metal Cooling Rates'

    ! Load temperatures
    open(newunit=unit_num, file=trim(data_dir)//'/high_T_cooling/temperatures.dat', status='old', action='read', iostat=ios)
    if (ios /= 0) then
        if(myid==1) write(*,*) 'Error: Could not open high T temperatures file'
        return
    end if

    do i = 1, N_HIGH_T_COOLING_TEMP
        read(unit_num, *, iostat=ios) high_t_cooling_temp(i)
        if (ios /= 0) exit
    end do
    close(unit_num)

    ! The per-ion tables on the (T, n_e) grid, -50 (log) where an element has no table
    call read_metal_cooling_ne('CARBON', 6)
    call read_metal_cooling_ne('NITROGEN', 7)
    call read_metal_cooling_ne('OXYGEN', 8)
    call read_metal_cooling_ne('NEON', 10)
    call read_metal_cooling_ne('MAGNESIUM', 12)
    call read_metal_cooling_ne('SILICON', 14)
    call read_metal_cooling_ne('SULPHUR', 16)
    call read_metal_cooling_ne('IRON', 26)

    ! Set all of the fine structure lines to true
    ! prob a better way of doing this but fine for now
    high_t_cooling_rates_tflag = .false.

    ! CI
    high_t_cooling_rates_tflag(6,1) = .true.
    ! CII
    high_t_cooling_rates_tflag(6,2) = .true.
    ! NII
    high_t_cooling_rates_tflag(7,2) = .true.
    ! OI
    high_t_cooling_rates_tflag(8,1) = .true.
    ! OIII
    high_t_cooling_rates_tflag(8,3) = .true.
    ! NeII
    high_t_cooling_rates_tflag(10,2) = .true.
    ! SiI
    high_t_cooling_rates_tflag(14,1) = .true.
    ! SiII
    high_t_cooling_rates_tflag(14,2) = .true.
    ! SI
    high_t_cooling_rates_tflag(16,1) = .true.
    ! FeI
    high_t_cooling_rates_tflag(26,1) = .true.
    ! FeII
    high_t_cooling_rates_tflag(26,2) = .true.


    ! Now we have to do the same thing, but load in the CIE data

    ! Load temperatures
    open(newunit=unit_num, file=trim(data_dir)//'/high_T_cooling/CIE/T_CIE.txt', status='old', action='read', iostat=ios)
    if (ios /= 0) then
        if(myid==1) write(*,*) 'Error: Could not open high T CIE temperatures file'
        return
    end if

    do i = 1, N_HIGH_T_COOLING_TEMP_CIE
        read(unit_num, *, iostat=ios) high_t_cooling_temp_CIE
        if (ios /= 0) exit
    end do
    close(unit_num)

    ! CARBON
    open(newunit=unit_num, file=trim(data_dir)//'/high_T_cooling/CIE/C_CIE.txt', status='old', action='read', iostat=ios)
    if (ios /= 0) then
        if(myid==1) write(*,*) 'Error: Could not open high temperature cooling carbon CIE fracs'
        return
    end if

    do i = 1, N_HIGH_T_COOLING_TEMP_CIE
        read(unit_num, *, iostat=ios) high_t_cooling_fracs_CIE(i,6,1:7)
        if (ios /= 0) exit
    end do
    close(unit_num)

    ! NITROGEN
    open(newunit=unit_num, file=trim(data_dir)//'/high_T_cooling/CIE/N_CIE.txt', status='old', action='read', iostat=ios)
    if (ios /= 0) then
        if(myid==1) write(*,*) 'Error: Could not open high temperature cooling nitrogen CIE fracs'
        return
    end if

    do i = 1, N_HIGH_T_COOLING_TEMP_CIE
        read(unit_num, *, iostat=ios) high_t_cooling_fracs_CIE(i,7,1:8)
        if (ios /= 0) exit
    end do
    close(unit_num)

    ! OXYGEN
    open(newunit=unit_num, file=trim(data_dir)//'/high_T_cooling/CIE/O_CIE.txt', status='old', action='read', iostat=ios)
    if (ios /= 0) then
        if(myid==1) write(*,*) 'Error: Could not open high temperature cooling oxygen CIE fracs'
        return
    end if

    do i = 1, N_HIGH_T_COOLING_TEMP_CIE
        read(unit_num, *, iostat=ios) high_t_cooling_fracs_CIE(i,8,1:9)
        if (ios /= 0) exit
    end do
    close(unit_num)

    ! NEON
    open(newunit=unit_num, file=trim(data_dir)//'/high_T_cooling/CIE/Ne_CIE.txt', status='old', action='read', iostat=ios)
    if (ios /= 0) then
        if(myid==1) write(*,*) 'Error: Could not open high temperature cooling neon CIE fracs'
        return
    end if

    do i = 1, N_HIGH_T_COOLING_TEMP_CIE
        read(unit_num, *, iostat=ios) high_t_cooling_fracs_CIE(i,10,1:11)
        if (ios /= 0) exit
    end do
    close(unit_num)

    ! MAGNESIUM
    open(newunit=unit_num, file=trim(data_dir)//'/high_T_cooling/CIE/Mg_CIE.txt', status='old', action='read', iostat=ios)
    if (ios /= 0) then
        if(myid==1) write(*,*) 'Error: Could not open high temperature cooling oxygen CIE fracs'
        return
    end if

    do i = 1, N_HIGH_T_COOLING_TEMP_CIE
        read(unit_num, *, iostat=ios) high_t_cooling_fracs_CIE(i,12,1:13)
        if (ios /= 0) exit
    end do
    close(unit_num)

    ! SILICON
    open(newunit=unit_num, file=trim(data_dir)//'/high_T_cooling/CIE/Si_CIE.txt', status='old', action='read', iostat=ios)
    if (ios /= 0) then
        if(myid==1) write(*,*) 'Error: Could not open high temperature cooling silicon CIE fracs'
        return
    end if

    do i = 1, N_HIGH_T_COOLING_TEMP_CIE
        read(unit_num, *, iostat=ios) high_t_cooling_fracs_CIE(i,14,1:15)
        if (ios /= 0) exit
    end do
    close(unit_num)

    ! SULFUR
    open(newunit=unit_num, file=trim(data_dir)//'/high_T_cooling/CIE/S_CIE.txt', status='old', action='read', iostat=ios)
    if (ios /= 0) then
        if(myid==1) write(*,*) 'Error: Could not open high temperature cooling sulfur CIE fracs'
        return
    end if

    do i = 1, N_HIGH_T_COOLING_TEMP_CIE
        read(unit_num, *, iostat=ios) high_t_cooling_fracs_CIE(i,16,1:17)
        if (ios /= 0) exit
    end do
    close(unit_num)

    ! IRON
    open(newunit=unit_num, file=trim(data_dir)//'/high_T_cooling/CIE/Fe_CIE.txt', status='old', action='read', iostat=ios)
    if (ios /= 0) then
        if(myid==1) write(*,*) 'Error: Could not open high temperature cooling iron CIE fracs'
        return
    end if

    do i = 1, N_HIGH_T_COOLING_TEMP_CIE
        read(unit_num, *, iostat=ios) high_t_cooling_fracs_CIE(i,26,1:27)
        if (ios /= 0) exit
    end do
    close(unit_num)
    lgT_CIE_min = log10(high_t_cooling_temp_CIE(1))
    dlgT_CIE = log10(high_t_cooling_temp_CIE(2)) - lgT_CIE_min

END SUBROUTINE initialize_high_temperature_metal_cooling

SUBROUTINE read_metal_cooling_ne(elname, iz)
    ! data_dir/high_T_cooling/<elname>/all_cool_ne.dat: '#' lines, "n_ne lg_ne_min dlg_ne", then n_ne blocks (n_e
    ! increasing) of iz+1 rows (ion stages) of the N_HIGH_T_COOLING_TEMP log10 Lambda. The first file read sets the
    ! n_e grid and allocates the tables; the others must have the same grid. With shared_tables, node rank 0 reads
    ! the file into the node's shared tables; every rank of the node takes part in the allocation.
    use amr_commons, only: myid
    use hydro_parameters, only: data_dir
    use node_shared, only: node_reader, node_bcast_i, node_bcast_r8, node_alloc_r8_4
    implicit none
    character(len=*), intent(in):: elname
    integer, intent(in):: iz
    real(dp):: buf_t(N_HIGH_T_COOLING_TEMP)
    integer:: u, ios, k, j, n
    real(dp):: lg0, dlg
    integer:: ibuf(2)
    real(dp):: rbuf(2)
    character(len=512):: fname, line

    fname = trim(data_dir)//'/high_T_cooling/'//trim(elname)//'/all_cool_ne.dat'
    n = 0 ; lg0 = 0.d0 ; dlg = 0.d0 ; ios = 0
    if (node_reader()) then
    open(newunit=u, file=trim(fname), status='old', action='read', iostat=ios)
    if (ios /= 0) then
        if (myid == 1) write(*,*) 'Error: cannot open '//trim(fname)//' (metal-line cooling on (T, n_e), made by '// &
             'utils/py/rtz/make_metal_cooling_tables.py; it belongs in the RTZ data directory)'
        call clean_stop
    end if
    do
        read(u, '(A)', iostat=ios) line
        if (ios /= 0) exit
        if (line(1:1) /= '#') then
            backspace(u)
            exit
        end if
    end do
    if (ios == 0) read(u, *, iostat=ios) n, lg0, dlg
    end if
    ibuf = (/n, ios/) ; rbuf = (/lg0, dlg/)
    call node_bcast_i(ibuf, 2)
    call node_bcast_r8(rbuf, 2)
    n = ibuf(1) ; ios = ibuf(2) ; lg0 = rbuf(1) ; dlg = rbuf(2)
    if (ios == 0) then
        if (n_ne_cool == 0) then
            n_ne_cool = n ; lgne_cool_min = lg0 ; dlgne_cool = dlg
            call node_alloc_r8_4(high_t_cooling_rates, 27, 27, N_HIGH_T_COOLING_TEMP, n_ne_cool)
            call node_alloc_r8_4(high_t_cooling_rates_opt, 27, 27, N_HIGH_T_COOLING_TEMP, n_ne_cool)
            if (node_reader()) high_t_cooling_rates = -50.d0
        else if (n /= n_ne_cool .or. abs(lg0 - lgne_cool_min) > 1d-6 .or. abs(dlg - dlgne_cool) > 1d-6) then
            if (myid == 1) write(*,*) 'Error: '//trim(fname)//' has another n_e grid than the other elements'
            call clean_stop
        end if
        if (node_reader()) then
        do k = 1, n_ne_cool
            do j = 1, iz + 1
                if (ios == 0) then
                    read(u, *, iostat=ios) buf_t
                    high_t_cooling_rates(j, iz, :, k) = buf_t
                end if
            end do
        end do
        end if
    end if
    if (node_reader()) close(u)
    if (ios /= 0) then
        if (myid == 1) write(*,*) 'Error: cannot read '//trim(fname)
        call clean_stop
    end if
END SUBROUTINE read_metal_cooling_ne

FUNCTION get_high_t_cooling_rates(T, ne, element_number_densities, element_ion_fractions, temp_smooth) result(rate)
    ! Computes the high-temperature cooling rates
    ! derived from Harley's custom cloudy models
    use rtz_module, only: elements, active_elements, n_active
    implicit none
    real(dp), intent(in):: T, ne, temp_smooth
    real(dp), intent(in):: element_number_densities(27)
    real(dp), intent(in):: element_ion_fractions(27,27)
    real(dp):: rate
    real(dp):: loc_T, log_T, t_min, t_max, dt, t_scale_fac
    real(dp):: frac_high, frac_low, loc_cooling_rate, loc_temp_smooth
    integer:: idx_low, i, j, CIE_Tidx, i_act
    real(dp):: CIE_frac_used, CIE_frac_theo
    real(dp):: x_ne, w_ne, w00, w10, w01, w11
    integer:: ine, ine2
    real(dp), parameter:: ln10 = 2.302585092994045684d0

    ! below 1000 K the tables are taken at 1000 K and scaled by exp(-(2000/1000)^5) = 1.3e-14:
    ! negligible, so the ~100 table interpolations are skipped
    if (T <= 1000.d0) then
        rate = 1.d-100
        return
    end if

    loc_T = max(T,1000.d0)
    log_T = log10(loc_T)
    t_min = 3.d0
    t_max = 9.d0
    dt = 0.05d0
    rate = 0.d0
    t_scale_fac = safe_exp(-1.d0 * ((2000.d0/loc_T)**5))

    ! bounds for temperature --> no cooling
    if (log_T < t_min) then
        return
    end if

    ! Still cool above 10^9 K but set a bound
    if (log_T > t_max) then 
        log_T = t_max
    end if

    ! Prepare for 1D interpolation
    idx_low = floor((log_T - t_min)/dt) + 1

    ! temporal fix: in case of log_T == t_max
    if (1<=idx_low .and. idx_low<=120) then
        frac_high = (log_T - high_t_cooling_temp(idx_low)) / (high_t_cooling_temp(idx_low+1) - high_t_cooling_temp(idx_low))
        frac_low = 1.0 - frac_high
    else
        idx_low = 120
        frac_high = 1.0
        frac_low = 0.0
    end if

    ! and linear in log n_e on the table's n_e grid, clamped at its ends
    x_ne = (log10(max(ne, 1.d-30)) - lgne_cool_min) / dlgne_cool + 1.d0
    ine = min(max(int(x_ne), 1), max(n_ne_cool - 1, 1))
    ine2 = min(ine + 1, n_ne_cool)
    w_ne = min(max(x_ne - real(ine, dp), 0.d0), 1.d0)
    if (ine2 == ine) w_ne = 0.d0
    ! the four weights of the bilinear interpolation in (log T, log n_e), once per call
    w00 = frac_low * (1.d0 - w_ne) ; w10 = frac_high * (1.d0 - w_ne)
    w01 = frac_low * w_ne         ; w11 = frac_high * w_ne

    ! Use NGP interpolation for CIE --> temperature spacing is very fine so ok
    CIE_Tidx = 1 + NINT((log_T - lgT_CIE_min) / dlgT_CIE)
    CIE_Tidx = MAX(MIN(CIE_Tidx,N_HIGH_T_COOLING_TEMP_CIE),1) ! Clamp

    ! Loop over active metal elements -- not including H and He
    do i_act = 1, n_active
       i = active_elements(i_act)
       if (i < 3) cycle

       ! Skip elements with too low number density
       if (element_number_densities(i) .lt. MIN_COOL_ION) then
          cycle
       end if

       ! Loop over 1 fewer than n_ions to handle untracked ionization states if needed
       do j = 1, elements(i)%n_ions - 1
          ! Interpolate the cooling rate for the ion
          ! Below 1e4 K the fine-structure solver takes over the ground-term lines of these ions;
          ! the rest of their table (the optical lines) stays. A table weighted by exactly 0 is skipped
          loc_temp_smooth = 1.d0
          if (high_t_cooling_rates_tflag(i,j) .and. temp_smooth == 0.d0) then
              loc_cooling_rate = exp(ln10 * (w00 * high_t_cooling_rates_opt(j,i,idx_low,ine) + w10 * high_t_cooling_rates_opt(j,i,idx_low+1,ine) &
                                       + w01 * high_t_cooling_rates_opt(j,i,idx_low,ine2) + w11 * high_t_cooling_rates_opt(j,i,idx_low+1,ine2)))
          else
              loc_cooling_rate = exp(ln10 * (w00 * high_t_cooling_rates(j,i,idx_low,ine) + w10 * high_t_cooling_rates(j,i,idx_low+1,ine) &
                                       + w01 * high_t_cooling_rates(j,i,idx_low,ine2) + w11 * high_t_cooling_rates(j,i,idx_low+1,ine2)))
              if (high_t_cooling_rates_tflag(i,j) .and. temp_smooth /= 1.d0) then
                  loc_cooling_rate = temp_smooth * loc_cooling_rate + (1.d0 - temp_smooth) &
                     * exp(ln10 * (w00 * high_t_cooling_rates_opt(j,i,idx_low,ine) + w10 * high_t_cooling_rates_opt(j,i,idx_low+1,ine) &
                               + w01 * high_t_cooling_rates_opt(j,i,idx_low,ine2) + w11 * high_t_cooling_rates_opt(j,i,idx_low+1,ine2)))
              end if
          end if

         ! Multiply cooling rate by ion and electron number densities
         rate = rate + (element_number_densities(i) * element_ion_fractions(i,j) * ne * loc_cooling_rate * loc_temp_smooth)

       end do

       ! Account for untracked ionization states here
       if (elements(i)%n_ions .eq. elements(i)%atomic_number + 1) then
          ! In this case, we are tracking all of the ions so nothing special needs to be donw
          j = elements(i)%n_ions

          ! Interpolate the cooling rate for the ion
          ! Below 1e4 K the fine-structure solver takes over the ground-term lines of these ions;
          ! the rest of their table (the optical lines) stays. A table weighted by exactly 0 is skipped
          loc_temp_smooth = 1.d0
          if (high_t_cooling_rates_tflag(i,j) .and. temp_smooth == 0.d0) then
              loc_cooling_rate = exp(ln10 * (w00 * high_t_cooling_rates_opt(j,i,idx_low,ine) + w10 * high_t_cooling_rates_opt(j,i,idx_low+1,ine) &
                                       + w01 * high_t_cooling_rates_opt(j,i,idx_low,ine2) + w11 * high_t_cooling_rates_opt(j,i,idx_low+1,ine2)))
          else
              loc_cooling_rate = exp(ln10 * (w00 * high_t_cooling_rates(j,i,idx_low,ine) + w10 * high_t_cooling_rates(j,i,idx_low+1,ine) &
                                       + w01 * high_t_cooling_rates(j,i,idx_low,ine2) + w11 * high_t_cooling_rates(j,i,idx_low+1,ine2)))
              if (high_t_cooling_rates_tflag(i,j) .and. temp_smooth /= 1.d0) then
                  loc_cooling_rate = temp_smooth * loc_cooling_rate + (1.d0 - temp_smooth) &
                     * exp(ln10 * (w00 * high_t_cooling_rates_opt(j,i,idx_low,ine) + w10 * high_t_cooling_rates_opt(j,i,idx_low+1,ine) &
                               + w01 * high_t_cooling_rates_opt(j,i,idx_low,ine2) + w11 * high_t_cooling_rates_opt(j,i,idx_low+1,ine2)))
              end if
          end if

         ! Multiply cooling rate by ion and electron number densities
         rate = rate + (element_number_densities(i) * element_ion_fractions(i,j) * ne * loc_cooling_rate * loc_temp_smooth)
       else
         ! In this case we aren't tracking all of the ions so we need to pull the CIE data
         CIE_frac_used = element_ion_fractions(i,elements(i)%n_ions) ! The CIE fractions should be rescaled by this value
         CIE_frac_theo = SUM(high_t_cooling_fracs_CIE(CIE_Tidx,i,elements(i)%n_ions:elements(i)%atomic_number+1))

         ! Now loop over all of the untracked fractions
         do j = elements(i)%n_ions, elements(i)%atomic_number+1

          ! Interpolate the cooling rate for the ion
          ! Below 1e4 K the fine-structure solver takes over the ground-term lines of these ions;
          ! the rest of their table (the optical lines) stays. A table weighted by exactly 0 is skipped
          loc_temp_smooth = 1.d0
          if (high_t_cooling_rates_tflag(i,j) .and. temp_smooth == 0.d0) then
              loc_cooling_rate = exp(ln10 * (w00 * high_t_cooling_rates_opt(j,i,idx_low,ine) + w10 * high_t_cooling_rates_opt(j,i,idx_low+1,ine) &
                                       + w01 * high_t_cooling_rates_opt(j,i,idx_low,ine2) + w11 * high_t_cooling_rates_opt(j,i,idx_low+1,ine2)))
          else
              loc_cooling_rate = exp(ln10 * (w00 * high_t_cooling_rates(j,i,idx_low,ine) + w10 * high_t_cooling_rates(j,i,idx_low+1,ine) &
                                       + w01 * high_t_cooling_rates(j,i,idx_low,ine2) + w11 * high_t_cooling_rates(j,i,idx_low+1,ine2)))
              if (high_t_cooling_rates_tflag(i,j) .and. temp_smooth /= 1.d0) then
                  loc_cooling_rate = temp_smooth * loc_cooling_rate + (1.d0 - temp_smooth) &
                     * exp(ln10 * (w00 * high_t_cooling_rates_opt(j,i,idx_low,ine) + w10 * high_t_cooling_rates_opt(j,i,idx_low+1,ine) &
                               + w01 * high_t_cooling_rates_opt(j,i,idx_low,ine2) + w11 * high_t_cooling_rates_opt(j,i,idx_low+1,ine2)))
              end if
          end if

          rate = rate + ((CIE_frac_used / CIE_frac_theo) * element_number_densities(i) * high_t_cooling_fracs_CIE(CIE_Tidx,i,j) * ne * loc_cooling_rate * loc_temp_smooth)
         end do

       endif


    end do

    rate = rate * t_scale_fac

    rate = MAX(rate,1.d-100)

END FUNCTION get_high_t_cooling_rates

SUBROUTINE initialize_fine_structure_tables()
    ! Initialization for fine structure cooling tables
    use amr_commons, only: myid
    use hydro_parameters, only: data_dir
    implicit none
    integer :: unit_num, ios, i, j
    integer, parameter::N_LINES = 27
    character(len=19), parameter, dimension(N_LINES) :: file_names = (/ &
        'CII_158um_rates.dat', 'CI_609um_rates.dat ', 'CI_230um_rates.dat ', 'CI_370um_rates.dat ', &
        'NII_205um_rates.dat', 'NII_76um_rates.dat ', 'NII_122um_rates.dat', 'OI_63um_rates.dat  ',  &
        'OI_44um_rates.dat  ', 'OI_145um_rates.dat ', 'NeII_13um_rates.dat', 'SiII_35um_rates.dat', &
        'OIII_88um_rates.dat', 'OIII_33um_rates.dat', 'OIII_52um_rates.dat', 'FeI_14um_rates.dat ', &
        'FeI_24um_rates.dat ', 'FeI_35um_rates.dat ', 'FeII_26um_rates.dat', 'FeII_15um_rates.dat', &
        'FeII_35um_rates.dat', 'SiI_130um_rates.dat', 'SiI_45um_rates.dat ', 'SiI_68um_rates.dat ', &
        'SI_17um_rates.dat  ', 'SI_25um_rates.dat  ', 'SI_56um_rates.dat  ' /)

    if(myid.eq.1) write(*,*) 'Initializing Fine Structure Cooling Tables'

    ! Check that all files exist and load them in
    do i=1,N_LINES
        ! Open the fine structure file
        open(newunit=unit_num, file=trim(data_dir)//'/fine_structure_data/'//trim(file_names(i)), status='old', action='read', iostat=ios)
        if (ios /= 0) then
            if(myid==1) write(*,*) 'Error: Could not open '//trim(file_names(i))//' high temperature cooling iron rates'
            return
        end if

        ! Read the file into the fine structure array
        do j = 1, 160
            read(unit_num, *, iostat=ios) fs_cool_tab(i,j,:)
            if (ios /= 0) exit
        end do
        close(unit_num)

    end do
    do i=1,N_LINES
        do j=1,160
            fs_tab_t(:,i,j) = fs_cool_tab(i,j,:)
        end do
    end do
    fs_tab_t(:,:,161) = fs_tab_t(:,:,160)

    call build_optical_metal_tables()
    
END SUBROUTINE initialize_fine_structure_tables

SUBROUTINE build_optical_metal_tables()
    ! high_t_cooling_rates_opt: see its declaration. The Cloudy tables are per ion and electron, one
    ! zone of the ion alone at each n_e of the grid (n_ion = 1 cm^-3), so the fine-structure solver is
    ! evaluated with n_ion = 1, that n_e and no other collider, at z = 0, and divided by n_e.
    use amr_commons, only: myid
    use node_shared, only: node_reader, node_publish
    implicit none
    integer:: i, j, k, m, nclamp
    real(dp):: T, tab, fs, ne
    nclamp = 0
    if (node_reader()) then
    high_t_cooling_rates_opt = high_t_cooling_rates
    do i = 1, 27
       do j = 1, 27
          if (.not. high_t_cooling_rates_tflag(i,j)) cycle
          do m = 1, n_ne_cool
             ne = 10.d0**(lgne_cool_min + (m - 1) * dlgne_cool)
             do k = 1, N_HIGH_T_COOLING_TEMP
                if (high_t_cooling_temp(k) > 4.95d0) exit          ! the solver's table ends at 10^4.975 K
                T = 10.d0**high_t_cooling_temp(k)
                fs = fine_structure_ion(i, j, T, 1.d0, 0.d0, 0.d0, ne, 0.d0, 0.d0, 0.d0, 0.d0, 0.d0) / ne
                tab = 10.d0**high_t_cooling_rates(j,i,k,m)
                if (tab - fs <= 0.d0 .and. T > 3.d3) nclamp = nclamp + 1   ! the solver above the table's total
                high_t_cooling_rates_opt(j,i,k,m) = log10(max(tab - fs, 1.d-50))
             end do
          end do
       end do
    end do
    end if
    call node_publish()   ! the node's shared tables are filled: the other ranks may read them
    if (myid == 1) write(*,'(A,I0,A,I0,A)') ' Built the optical metal-line tables (table minus fine structure) on ', &
         n_ne_cool, ' n_e; above 3000 K the solver exceeds the table at ', nclamp, ' (T, n_e, ion) points'
END SUBROUTINE build_optical_metal_tables

FUNCTION fine_structure_ion(i, j, T, n_ion, nH, nHp, ne, nH2, nHe, nHep, nHepp, z) result(rate)
    ! The fine-structure solver of element i, ion stage j (0 if there is none)
    implicit none
    integer, intent(in):: i, j
    real(dp), intent(in):: T, n_ion, nH, nHp, ne, nH2, nHe, nHep, nHepp, z
    real(dp):: rate
    rate = 0.d0
    select case (100*i + j)
    case (601);  rate = CI_fine_structure(T, n_ion, nH, nHp, ne, nH2, nHe, nHep, nHepp, z)
    case (602);  rate = CII_fine_structure(T, n_ion, nH, nHp, ne, nH2, nHe, nHep, nHepp, z)
    case (702);  rate = NII_fine_structure(T, n_ion, nH, nHp, ne, nH2, nHe, nHep, nHepp, z)
    case (801);  rate = OI_fine_structure(T, n_ion, nH, nHp, ne, nH2, nHe, nHep, nHepp, z)
    case (803);  rate = OIII_fine_structure(T, n_ion, nH, nHp, ne, nH2, nHe, nHep, nHepp, z)
    case (1002); rate = NeII_fine_structure(T, n_ion, nH, nHp, ne, nH2, nHe, nHep, nHepp, z)
    case (1401); rate = SiI_fine_structure(T, n_ion, nH, nHp, ne, nH2, nHe, nHep, nHepp, z)
    case (1402); rate = SiII_fine_structure(T, n_ion, nH, nHp, ne, nH2, nHe, nHep, nHepp, z)
    case (1601); rate = SI_fine_structure(T, n_ion, nH, nHp, ne, nH2, nHe, nHep, nHepp, z)
    case (2601); rate = FeI_fine_structure(T, n_ion, nH, nHp, ne, nH2, nHe, nHep, nHepp, z)
    case (2602); rate = FeII_fine_structure(T, n_ion, nH, nHp, ne, nH2, nHe, nHep, nHepp, z)
    end select
END FUNCTION fine_structure_ion

FUNCTION lvg_escape_prob(tau) result(beta)
    ! Smooth LVG / Sobolev escape probability beta(tau) = (1 - exp(-tau)) / tau.
    implicit none
    real(dp), intent(in):: tau
    real(dp):: beta
    if (tau .le. 0.d0) then
       beta = 1.d0
    else if (tau .lt. 1.d-4) then
       beta = 1.d0 - 0.5d0*tau + (tau*tau)/6.d0
    else if (tau .gt. 50.d0) then
       beta = 1.d0 / tau
    else
       beta = (1.d0 - exp(-tau)) / tau
    end if
END FUNCTION lvg_escape_prob

FUNCTION fs_dvdr(dvdr_strain, T, mass_amu, L_cap) result(dvdr)
    ! Effective 1D velocity gradient [s^-1] combining resolved symmetric strain and
    ! static thermal-width floor v_th / L_cap for a species of mass mass_amu.
    implicit none
    real(dp), intent(in):: dvdr_strain, T, mass_amu, L_cap
    real(dp):: dvdr, v_th
    v_th = sqrt(2.d0 * KB * max(T, 1.d0) / (mass_amu * MH_CGS))
    dvdr = sqrt(dvdr_strain*dvdr_strain + (v_th / max(L_cap, 1.d-30))**2)
END FUNCTION fs_dvdr

FUNCTION three_level(g_0, g_1, g_2, lam_10, lam_20, lam_21, &
                     A_10, A_20, A_21, z, T, n_ion, ne, nH, &
                     nHp, nHe, nHep, nHepp, nH2, &
                     idx_0, idx_1, idx_2, dvdr_in, T_rad_bg_in, W_rad_bg_in) result(rate)
    ! Harley's three-level ion solver (with optional LVG escape probability & diluted T_rad background)
    implicit none
    real(dp), intent(in):: g_0, g_1, g_2
    real(dp), intent(in):: lam_10, lam_20, lam_21
    real(dp), intent(in):: A_10, A_20, A_21
    real(dp), intent(in):: z, T, n_ion
    real(dp), intent(in):: ne, nH, nHp, nHe, nHep, nHepp, nH2
    integer, intent(in):: idx_0, idx_1, idx_2
    real(dp), intent(in), optional:: dvdr_in, T_rad_bg_in, W_rad_bg_in
    real(dp):: rate

    real(dp):: T_cmb, T_bg, W_bg, B_ir_10, B_ir_20, B_ir_21, logT, tmin, tmax, delta_temp
    real(dp):: nu_10, nu_20, nu_21
    real(dp):: E_10, E_20, E_21
    real(dp):: B_01, B_02, B_12, B_10, B_20, B_21
    real(dp):: B_nu_10, B_nu_20, B_nu_21
    real(dp):: frac_high, frac_low
    real(dp):: q10_oH2, q20_oH2, q21_oH2
    real(dp):: q10_pH2, q20_pH2, q21_pH2
    real(dp):: q10_H, q20_H, q21_H
    real(dp):: q10_Hp, q20_Hp, q21_Hp
    real(dp):: q10_e, q20_e, q21_e
    real(dp):: q10_He, q20_He, q21_He
    real(dp):: q10_Hep, q20_Hep, q21_Hep
    real(dp):: q10_Hepp, q20_Hepp, q21_Hepp
    real(dp):: C_10, C_20, C_21, C_01, C_02, C_12
    real(dp):: C_10_col, C_20_col, C_21_col, C_01_col, C_02_col, C_12_col
    real(dp):: A10_eff, A20_eff, A21_eff
    real(dp):: beta_10, beta_20, beta_21, tau_10, tau_20, tau_21
    real(dp):: fac_10, fac_20, fac_21
    real(dp):: n2_n1_top, n2_n1_bot, n2_n1
    real(dp):: n1_n0_top, n1_n0_bot, n1_n0
    real(dp):: n_0, n_1, n_2
    real(dp):: cool_0, cool_1, cool_2
    real(dp):: heat_0, heat_1, heat_2
    real(dp):: lam_10_scaled, lam_20_scaled, lam_21_scaled
    logical:: use_esc
    integer:: itemp_low, itemp_high, iter_esc, n_esc_iter

    ! Initialize the result
    rate = 1d-50

    T_cmb = 2.725d0 * (1.d0 + z) ! CMB temperature

    ! Get log T and enforce bounds
    if (T /= fs_lT_T) then          ! shared by all the species at this T
       fs_lT_T = T
       fs_lT = log10(T)
    end if
    logT = fs_lT

    !// Enforce bounds on temperature
    tmin = 1.d0
    tmax = 4.975d0
    delta_temp = 0.025d0
    logT = max(logT,1.d0)
    logT = min(logT,tmax)

    if (.not. fs3_ok(idx_0)) then          ! the species' constants, at its first call
       nu_10 = C_CGS / (lam_10 * 1d-4) ! Hz
       nu_20 = C_CGS / (lam_20 * 1d-4) ! Hz
       nu_21 = C_CGS / (lam_21 * 1d-4) ! Hz

       E_10 = (H_PLANCK * C_CGS / (lam_10 * 1d-4)) / KB ! E/K (K)
       E_20 = (H_PLANCK * C_CGS / (lam_20 * 1d-4)) / KB ! E/K (K)
       E_21 = (H_PLANCK * C_CGS / (lam_21 * 1d-4)) / KB ! E/K (K)

       lam_10_scaled = lam_10 * 1.d-4
       lam_20_scaled = lam_20 * 1.d-4
       lam_21_scaled = lam_21 * 1.d-4
       B_01 = A_10 * (lam_10_scaled * lam_10_scaled * lam_10_scaled) * (g_1 / g_0) / (2.d0 * H_PLANCK * C_CGS)
       B_02 = A_20 * (lam_20_scaled * lam_20_scaled * lam_20_scaled) * (g_2 / g_0) / (2.d0 * H_PLANCK * C_CGS)
       B_12 = A_21 * (lam_21_scaled * lam_21_scaled * lam_21_scaled) * (g_2 / g_1) / (2.d0 * H_PLANCK * C_CGS)

       B_10 = (g_0 / g_1) * B_01
       B_20 = (g_0 / g_2) * B_02
       B_21 = (g_1 / g_2) * B_12
       fs3_c(1:12,idx_0) = (/nu_10, nu_20, nu_21, E_10, E_20, E_21, B_01, B_02, B_12, B_10, B_20, B_21/)
       fs3_ok(idx_0) = .true.
    else
       nu_10 = fs3_c(1,idx_0)
       nu_20 = fs3_c(2,idx_0)
       nu_21 = fs3_c(3,idx_0)
       E_10 = fs3_c(4,idx_0)
       E_20 = fs3_c(5,idx_0)
       E_21 = fs3_c(6,idx_0)
       B_01 = fs3_c(7,idx_0)
       B_02 = fs3_c(8,idx_0)
       B_12 = fs3_c(9,idx_0)
       B_10 = fs3_c(10,idx_0)
       B_20 = fs3_c(11,idx_0)
       B_21 = fs3_c(12,idx_0)
    end if

    ! Background radiation field: CMB plus optional diluted dust/IR blackbody W_bg * B_nu(T_bg)
    if (z /= cmb3_z(idx_0)) then
       cmb3_z(idx_0) = z
       cmb3_Bnu(1,idx_0) = (2.d0 * H_PLANCK * (nu_10 * nu_10 * nu_10) / (C_CGS*C_CGS)) / (safe_exp(H_PLANCK * nu_10 / (KB * T_cmb)) - 1.d0)
       cmb3_Bnu(2,idx_0) = (2.d0 * H_PLANCK * (nu_20 * nu_20 * nu_20) / (C_CGS*C_CGS)) / (safe_exp(H_PLANCK * nu_20 / (KB * T_cmb)) - 1.d0)
       cmb3_Bnu(3,idx_0) = (2.d0 * H_PLANCK * (nu_21 * nu_21 * nu_21) / (C_CGS*C_CGS)) / (safe_exp(H_PLANCK * nu_21 / (KB * T_cmb)) - 1.d0)
    end if
    B_nu_10 = cmb3_Bnu(1,idx_0)
    B_nu_20 = cmb3_Bnu(2,idx_0)
    B_nu_21 = cmb3_Bnu(3,idx_0)
    if (present(T_rad_bg_in)) then
       if (T_rad_bg_in > T_cmb) then
          W_bg = 1.d0
          if (present(W_rad_bg_in)) W_bg = min(max(W_rad_bg_in, 0.d0), 1.d0)
          if (W_bg > 0.d0) then
             T_bg = T_rad_bg_in
             B_ir_10 = (2.d0 * H_PLANCK * (nu_10 * nu_10 * nu_10) / (C_CGS*C_CGS)) / max(safe_exp(H_PLANCK * nu_10 / (KB * T_bg)) - 1.d0, 1.d-300)
             B_ir_20 = (2.d0 * H_PLANCK * (nu_20 * nu_20 * nu_20) / (C_CGS*C_CGS)) / max(safe_exp(H_PLANCK * nu_20 / (KB * T_bg)) - 1.d0, 1.d-300)
             B_ir_21 = (2.d0 * H_PLANCK * (nu_21 * nu_21 * nu_21) / (C_CGS*C_CGS)) / max(safe_exp(H_PLANCK * nu_21 / (KB * T_bg)) - 1.d0, 1.d-300)
             B_nu_10 = B_nu_10 + W_bg * max(B_ir_10 - B_nu_10, 0.d0)
             B_nu_20 = B_nu_20 + W_bg * max(B_ir_20 - B_nu_20, 0.d0)
             B_nu_21 = B_nu_21 + W_bg * max(B_ir_21 - B_nu_21, 0.d0)
          end if
       end if
    end if

    ! Find temperature index
    itemp_low = floor((logT - tmin)/delta_temp) + 1
    itemp_high = itemp_low + 1
    frac_high = (logT - (tmin + (real(itemp_low-1,dp) * delta_temp))) / delta_temp
    frac_low = 1.d0 - frac_high

    ! All collison strengths are in cm^3 s^-1
    ! For collisions with o-H2
    q10_oH2 = (fs_tab_t(7,idx_0,itemp_low) * frac_low) + (fs_tab_t(7,idx_0,itemp_high) * frac_high)
    q20_oH2 = (fs_tab_t(7,idx_1,itemp_low) * frac_low) + (fs_tab_t(7,idx_1,itemp_high) * frac_high)
    q21_oH2 = (fs_tab_t(7,idx_2,itemp_low) * frac_low) + (fs_tab_t(7,idx_2,itemp_high) * frac_high)

    ! For collisions with p-H2
    q10_pH2 = (fs_tab_t(8,idx_0,itemp_low) * frac_low) + (fs_tab_t(8,idx_0,itemp_high) * frac_high)
    q20_pH2 = (fs_tab_t(8,idx_1,itemp_low) * frac_low) + (fs_tab_t(8,idx_1,itemp_high) * frac_high)
    q21_pH2 = (fs_tab_t(8,idx_2,itemp_low) * frac_low) + (fs_tab_t(8,idx_2,itemp_high) * frac_high)

    ! For collisions with H
    q10_H = (fs_tab_t(5,idx_0,itemp_low) * frac_low) + (fs_tab_t(5,idx_0,itemp_high) * frac_high)
    q20_H = (fs_tab_t(5,idx_1,itemp_low) * frac_low) + (fs_tab_t(5,idx_1,itemp_high) * frac_high)
    q21_H = (fs_tab_t(5,idx_2,itemp_low) * frac_low) + (fs_tab_t(5,idx_2,itemp_high) * frac_high)

    ! For collisions with H+
    q10_Hp = (fs_tab_t(2,idx_0,itemp_low) * frac_low) + (fs_tab_t(2,idx_0,itemp_high) * frac_high)
    q20_Hp = (fs_tab_t(2,idx_1,itemp_low) * frac_low) + (fs_tab_t(2,idx_1,itemp_high) * frac_high)
    q21_Hp = (fs_tab_t(2,idx_2,itemp_low) * frac_low) + (fs_tab_t(2,idx_2,itemp_high) * frac_high)

    ! For collisions with e
    q10_e = (fs_tab_t(1,idx_0,itemp_low) * frac_low) + (fs_tab_t(1,idx_0,itemp_high) * frac_high)
    q20_e = (fs_tab_t(1,idx_1,itemp_low) * frac_low) + (fs_tab_t(1,idx_1,itemp_high) * frac_high)
    q21_e = (fs_tab_t(1,idx_2,itemp_low) * frac_low) + (fs_tab_t(1,idx_2,itemp_high) * frac_high)

    ! For collisions with He
    q10_He = (fs_tab_t(6,idx_0,itemp_low) * frac_low) + (fs_tab_t(6,idx_0,itemp_high) * frac_high)
    q20_He = (fs_tab_t(6,idx_1,itemp_low) * frac_low) + (fs_tab_t(6,idx_1,itemp_high) * frac_high)
    q21_He = (fs_tab_t(6,idx_2,itemp_low) * frac_low) + (fs_tab_t(6,idx_2,itemp_high) * frac_high)

    ! For collisions with He+
    q10_Hep = (fs_tab_t(3,idx_0,itemp_low) * frac_low) + (fs_tab_t(3,idx_0,itemp_high) * frac_high)
    q20_Hep = (fs_tab_t(3,idx_1,itemp_low) * frac_low) + (fs_tab_t(3,idx_1,itemp_high) * frac_high)
    q21_Hep = (fs_tab_t(3,idx_2,itemp_low) * frac_low) + (fs_tab_t(3,idx_2,itemp_high) * frac_high)

    ! For collisions with He++
    q10_Hepp = (fs_tab_t(4,idx_0,itemp_low) * frac_low) + (fs_tab_t(4,idx_0,itemp_high) * frac_high)
    q20_Hepp = (fs_tab_t(4,idx_1,itemp_low) * frac_low) + (fs_tab_t(4,idx_1,itemp_high) * frac_high)
    q21_Hepp = (fs_tab_t(4,idx_2,itemp_low) * frac_low) + (fs_tab_t(4,idx_2,itemp_high) * frac_high)

    ! Net collision strengths note the 75-25 ortho-para H2
    C_10 = (q10_e * ne) + (q10_H * nH) + (q10_Hp * nHp) + (q10_oH2 * 0.75d0 * nH2) + (q10_pH2 * 0.25d0 * nH2) + (q10_He * nHe) + (q10_Hep * nHep) + (q10_Hepp * nHepp)
    C_20 = (q20_e * ne) + (q20_H * nH) + (q20_Hp * nHp) + (q20_oH2 * 0.75d0 * nH2) + (q20_pH2 * 0.25d0 * nH2) + (q20_He * nHe) + (q20_Hep * nHep) + (q20_Hepp * nHepp)
    C_21 = (q21_e * ne) + (q21_H * nH) + (q21_Hp * nHp) + (q21_oH2 * 0.75d0 * nH2) + (q21_pH2 * 0.25d0 * nH2) + (q21_He * nHe) + (q21_Hep * nHep) + (q21_Hepp * nHepp)

    C_10_col = C_10
    C_20_col = C_20
    C_21_col = C_21
    C_01_col = C_10_col * (g_1/g_0) * safe_exp(-1.d0 * E_10 / T)
    C_02_col = C_20_col * (g_2/g_0) * safe_exp(-1.d0 * E_20 / T)
    C_12_col = C_21_col * (g_2/g_1) * safe_exp(-1.d0 * E_21 / T)

    use_esc = .false.
    if (present(dvdr_in)) then
       if (dvdr_in > 0.d0) use_esc = .true.
    end if
    beta_10 = 1.d0; beta_20 = 1.d0; beta_21 = 1.d0
    if (use_esc) then
       lam_10_scaled = lam_10 * 1.d-4
       lam_20_scaled = lam_20 * 1.d-4
       lam_21_scaled = lam_21 * 1.d-4
       fac_10 = (A_10 * lam_10_scaled**3 * n_ion) / (8.d0 * PI_CGS * dvdr_in)
       fac_20 = (A_20 * lam_20_scaled**3 * n_ion) / (8.d0 * PI_CGS * dvdr_in)
       fac_21 = (A_21 * lam_21_scaled**3 * n_ion) / (8.d0 * PI_CGS * dvdr_in)
       n_esc_iter = 4
    else
       n_esc_iter = 1
    end if

    do iter_esc = 1, n_esc_iter
       A10_eff = beta_10 * A_10
       A20_eff = beta_20 * A_20
       A21_eff = beta_21 * A_21

       C_01 = C_01_col + beta_10 * (B_01 * B_nu_10)
       C_02 = C_02_col + beta_20 * (B_02 * B_nu_20)
       C_12 = C_12_col + beta_21 * (B_12 * B_nu_21)

       C_10 = C_10_col + beta_10 * (B_10 * B_nu_10)
       C_20 = C_20_col + beta_20 * (B_20 * B_nu_20)
       C_21 = C_21_col + beta_21 * (B_21 * B_nu_21)

       ! Analytic solution to the 3 level system (see Paul Goldsmith papers)
       ! Done this way to avoid numerical errors
       n2_n1_top = (C_12 * (C_01 + C_02)) + (C_02 * (A10_eff + C_10))
       n2_n1_bot = ((A21_eff + C_21 + C_20) * (C_01 + C_02)) - (C_20 * C_02)
       n2_n1 = n2_n1_top / n2_n1_bot

       n1_n0_top = ((A21_eff + C_21 + C_20) * (C_01 + C_02)) - (C_20 * C_02)
       n1_n0_bot = ((A21_eff + C_21 + C_20) * (A10_eff + C_10)) + (C_20 * C_12)
       n1_n0 = n1_n0_top / n1_n0_bot

       n_0 = 1.d0 / (1.d0 + n1_n0 + (n2_n1 * n1_n0))
       n_1 = 1.d0 / (1.d0 + n2_n1 + (1.d0/n1_n0))
       n_2 = 1.d0 / (1.d0 + (1.d0/n2_n1) + ((1.d0/n2_n1)*(1.d0/n1_n0)))

       if (use_esc .and. iter_esc < n_esc_iter) then
          tau_10 = fac_10 * ((g_1/g_0)*n_0 - n_1)
          tau_20 = fac_20 * ((g_2/g_0)*n_0 - n_2)
          tau_21 = fac_21 * ((g_2/g_1)*n_1 - n_2)
          if (iter_esc == 1 .and. max(tau_10, tau_20, tau_21) < 1.d-7) exit
          beta_10 = lvg_escape_prob(tau_10)
          beta_20 = lvg_escape_prob(tau_20)
          beta_21 = lvg_escape_prob(tau_21)
       end if
    end do

    ! Cooling and heating rates (both scaled by beta_ul for exact detailed balance at T = T_bg)
    cool_0 = beta_10 * (A_10 + (B_10 * B_nu_10)) * E_10 * KB * n_1 * n_ion
    cool_1 = beta_20 * (A_20 + (B_20 * B_nu_20)) * E_20 * KB * n_2 * n_ion
    cool_2 = beta_21 * (A_21 + (B_21 * B_nu_21)) * E_21 * KB * n_2 * n_ion

    heat_0 = beta_10 * B_01 * B_nu_10 * E_10 * KB * n_0 * n_ion
    heat_1 = beta_20 * B_02 * B_nu_20 * E_20 * KB * n_0 * n_ion
    heat_2 = beta_21 * B_12 * B_nu_21 * E_21 * KB * n_1 * n_ion

    ! Total cooling rate
    rate = (cool_0 + cool_1 + cool_2) - (heat_0 + heat_1 + heat_2)

END FUNCTION three_level

FUNCTION two_level(g_0, g_1, lam_10, A_10, z, T, &
                n_ion, ne, nH,  nHp,  nHe,  nHep, & 
                nHepp,  nH2, idx_0, dvdr_in, T_rad_bg_in, W_rad_bg_in) result(rate)
    ! Harley's two-level ion solver (with optional LVG escape probability & diluted T_rad background)
    implicit none
    real(dp), intent(in):: g_0, g_1
    real(dp), intent(in):: lam_10
    real(dp), intent(in):: A_10
    real(dp), intent(in):: z, T, n_ion
    real(dp), intent(in):: ne, nH, nHp, nHe, nHep, nHepp, nH2
    integer, intent(in):: idx_0
    real(dp), intent(in), optional:: dvdr_in, T_rad_bg_in, W_rad_bg_in
    real(dp):: rate

    real(dp):: T_cmb, T_bg, W_bg, B_ir_10, logT, tmin, tmax, delta_temp
    real(dp):: nu_10
    real(dp):: E_10
    real(dp):: B_01, B_10
    real(dp):: B_nu_10
    real(dp):: frac_high, frac_low
    real(dp):: q10_oH2
    real(dp):: q10_pH2
    real(dp):: q10_H
    real(dp):: q10_Hp
    real(dp):: q10_e
    real(dp):: q10_He
    real(dp):: q10_Hep
    real(dp):: q10_Hepp
    real(dp):: C_10, C_01
    real(dp):: nu_over_nl
    real(dp):: n_0, n_1
    real(dp):: cool_0
    real(dp):: heat_0
    real(dp):: t1, t2
    real(dp):: lam_10_scaled
    real(dp):: beta_10, tau_10, fac_10
    logical:: use_esc
    integer:: itemp_low, itemp_high, iter_esc, n_esc_iter

    ! Initialize the result
    rate = 1d-50

    T_cmb = 2.725d0 * (1.d0 + z) ! CMB temperature

    ! Get log T and enforce bounds
    if (T /= fs_lT_T) then          ! shared by all the species at this T
       fs_lT_T = T
       fs_lT = log10(T)
    end if
    logT = fs_lT

    !// Enforce bounds on temperature
    tmin = 1.d0
    tmax = 4.975d0
    delta_temp = 0.025d0
    logT = max(logT,1.d0)
    logT = min(logT,tmax)

    if (.not. fs2_ok(idx_0)) then          ! the species' constants, at its first call
       nu_10 = C_CGS / (lam_10 * 1d-4) ! Hz

       E_10 = (H_PLANCK * C_CGS / (lam_10 * 1d-4)) / KB ! E/K (K)

       lam_10_scaled = lam_10 * 1.d-4
       B_01 = A_10 * (lam_10_scaled * lam_10_scaled * lam_10_scaled) * (g_1 / g_0) / (2.d0 * H_PLANCK * C_CGS)

       B_10 = (g_0 / g_1) * B_01
       fs2_c(1:4,idx_0) = (/nu_10, E_10, B_01, B_10/)
       fs2_ok(idx_0) = .true.
    else
       nu_10 = fs2_c(1,idx_0)
       E_10 = fs2_c(2,idx_0)
       B_01 = fs2_c(3,idx_0)
       B_10 = fs2_c(4,idx_0)
    end if

    ! Background radiation field: CMB plus optional diluted dust/IR blackbody W_bg * B_nu(T_bg)
    if (z /= cmb2_z(idx_0)) then
       cmb2_z(idx_0) = z
       cmb2_Bnu(idx_0) = (2.d0 * H_PLANCK * (nu_10 * nu_10 * nu_10) / (C_CGS*C_CGS)) / (safe_exp(H_PLANCK * nu_10 / (KB * T_cmb)) - 1.d0)
    end if
    B_nu_10 = cmb2_Bnu(idx_0)
    if (present(T_rad_bg_in)) then
       if (T_rad_bg_in > T_cmb) then
          W_bg = 1.d0
          if (present(W_rad_bg_in)) W_bg = min(max(W_rad_bg_in, 0.d0), 1.d0)
          if (W_bg > 0.d0) then
             T_bg = T_rad_bg_in
             B_ir_10 = (2.d0 * H_PLANCK * (nu_10 * nu_10 * nu_10) / (C_CGS*C_CGS)) / max(safe_exp(H_PLANCK * nu_10 / (KB * T_bg)) - 1.d0, 1.d-300)
             B_nu_10 = B_nu_10 + W_bg * max(B_ir_10 - B_nu_10, 0.d0)
          end if
       end if
    end if

    ! Find temperature index.
    itemp_low = floor((logT - tmin)/delta_temp) + 1
    itemp_high = itemp_low + 1
    frac_high = (logT - (tmin + (real(itemp_low-1,dp) * delta_temp))) / delta_temp
    frac_low = 1.d0 - frac_high

    ! All collison strengths are in cm^3 s^-1
    ! For collisions with o-H2
    q10_oH2 = (fs_tab_t(7,idx_0,itemp_low) * frac_low) + (fs_tab_t(7,idx_0,itemp_high) * frac_high)

    ! For collisions with p-H2
    q10_pH2 = (fs_tab_t(8,idx_0,itemp_low) * frac_low) + (fs_tab_t(8,idx_0,itemp_high) * frac_high)

    ! For collisions with H
    q10_H = (fs_tab_t(5,idx_0,itemp_low) * frac_low) + (fs_tab_t(5,idx_0,itemp_high) * frac_high)

    ! For collisions with H+
    q10_Hp = (fs_tab_t(2,idx_0,itemp_low) * frac_low) + (fs_tab_t(2,idx_0,itemp_high) * frac_high)

    ! For collisions with e
    q10_e = (fs_tab_t(1,idx_0,itemp_low) * frac_low) + (fs_tab_t(1,idx_0,itemp_high) * frac_high)

    ! For collisions with He
    q10_He = (fs_tab_t(6,idx_0,itemp_low) * frac_low) + (fs_tab_t(6,idx_0,itemp_high) * frac_high)

    ! For collisions with He+
    q10_Hep = (fs_tab_t(3,idx_0,itemp_low) * frac_low) + (fs_tab_t(3,idx_0,itemp_high) * frac_high)

    ! For collisions with He++
    q10_Hepp = (fs_tab_t(4,idx_0,itemp_low) * frac_low) + (fs_tab_t(4,idx_0,itemp_high) * frac_high)

    ! Net collision strengths note the 75-25 ortho-para H2
    C_10 = (q10_e * ne) + (q10_H * nH) + (q10_Hp * nHp) + (q10_oH2 * 0.75d0 * nH2) + (q10_pH2 * 0.25d0 * nH2) + (q10_He * nHe) + (q10_Hep * nHep) + (q10_Hepp * nHepp)
    
    C_01 = C_10 * (g_1/g_0) * safe_exp(-1.d0 * E_10 / T)

    use_esc = .false.
    if (present(dvdr_in)) then
       if (dvdr_in > 0.d0) use_esc = .true.
    end if
    beta_10 = 1.d0
    if (use_esc) then
       lam_10_scaled = lam_10 * 1.d-4
       fac_10 = (A_10 * lam_10_scaled**3 * n_ion) / (8.d0 * PI_CGS * dvdr_in)
       n_esc_iter = 4
    else
       n_esc_iter = 1
    end if

    do iter_esc = 1, n_esc_iter
       ! Analytic solution to the 2 level system (modified version of Paul Goldsmith papers)
       t1 = (beta_10 * (B_01 * B_nu_10) + C_01)
       t2 = (beta_10 * (A_10 + B_10 * B_nu_10) + C_10)

       nu_over_nl = t1 / t2
       n_0 = 1.d0 / (nu_over_nl + 1.d0)
       n_1 = 1.d0 / ((1.d0/nu_over_nl) + 1.d0)

       if (use_esc .and. iter_esc < n_esc_iter) then
          tau_10 = fac_10 * ((g_1/g_0)*n_0 - n_1)
          if (iter_esc == 1 .and. tau_10 < 1.d-7) exit
          beta_10 = lvg_escape_prob(tau_10)
       end if
    end do

    ! Cooling and heating rates (both scaled by beta_10 for exact detailed balance at T = T_bg)
    cool_0 = beta_10 * (A_10 + (B_10 * B_nu_10)) * E_10 * KB * n_1 * n_ion

    heat_0 = beta_10 * B_01 * B_nu_10 * E_10 * KB * n_0 * n_ion

    ! Total cooling rate
    rate = cool_0 - heat_0

END FUNCTION two_level

! OI fine structure calculation function 
FUNCTION OI_fine_structure(T, n_ion, nH, nHp, &
                           ne, nH2, nHe, nHep, &
                           nHepp, z, dvdr_in, T_rad_bg_in, W_rad_bg_in) result(rate)
    implicit none
    real(dp), intent(in):: T, z, n_ion, nH, nHp
    real(dp), intent(in):: ne, nH2, nHe, nHep, nHepp
    real(dp), intent(in), optional:: dvdr_in, T_rad_bg_in, W_rad_bg_in
    real(dp):: rate

    real(dp):: g_0, g_1, g_2 ! Degeneracy variables
    real(dp):: A_10, A_20, A_21 ! Transition rates (s^-1)
    real(dp):: lam_10, lam_20, lam_21 ! Wavelengths (microns)

    g_0 = 5.d0
    g_1 = 3.d0
    g_2 = 1.d0
    
    lam_10 = 63.1679d0
    lam_20 = 44.0453d0
    lam_21 = 145.495d0
    
    A_10 = 8.910d-5
    A_20 = 1.340d-10
    A_21 = 1.750d-5
    
    ! Call three_level function
    rate = three_level(g_0, g_1, g_2, &
                        lam_10, lam_20, lam_21, &
                        A_10, A_20, A_21, &
                        z, T, &
                        n_ion, ne, nH, nHp, nHe, nHep, nHepp, nH2, &
                        8, 9, 10, dvdr_in=dvdr_in, T_rad_bg_in=T_rad_bg_in, W_rad_bg_in=W_rad_bg_in)

END FUNCTION OI_fine_structure

! OIII fine structure calculation function 
FUNCTION OIII_fine_structure(T, n_ion, nH, nHp, &
                           ne, nH2, nHe, nHep, &
                           nHepp, z, dvdr_in, T_rad_bg_in, W_rad_bg_in) result(rate)
    implicit none
    real(dp), intent(in):: T, z, n_ion, nH, nHp
    real(dp), intent(in):: ne, nH2, nHe, nHep, nHepp
    real(dp), intent(in), optional:: dvdr_in, T_rad_bg_in, W_rad_bg_in
    real(dp):: rate

    real(dp):: g_0, g_1, g_2 ! Degeneracy variables
    real(dp):: A_10, A_20, A_21 ! Transition rates (s^-1)
    real(dp):: lam_10, lam_20, lam_21 ! Wavelengths (microns)
    
    g_0 = 1.d0
    g_1 = 3.d0
    g_2 = 5.d0
    
    lam_10 = 88.3323d0
    lam_20 = 32.6523d0
    lam_21 = 51.8004d0
    
    A_10 = 2.597d-5
    A_20 = 3.170d-11
    A_21 = 9.760d-5
    
    ! Call three_level function
    rate = three_level(g_0, g_1, g_2, &
                       lam_10, lam_20, lam_21, &
                       A_10, A_20, A_21, &
                       z, T, &
                       n_ion, ne, nH, nHp, nHe, nHep, nHepp, nH2, &
                       13, 14, 15, dvdr_in=dvdr_in, T_rad_bg_in=T_rad_bg_in, W_rad_bg_in=W_rad_bg_in)
    
END FUNCTION OIII_fine_structure

FUNCTION CI_fine_structure(T, n_ion, nH, nHp, &
                           ne, nH2, nHe, nHep, &
                           nHepp, z, dvdr_in, T_rad_bg_in, W_rad_bg_in) result(rate)
    implicit none
    real(dp), intent(in):: T, z, n_ion, nH, nHp
    real(dp), intent(in):: ne, nH2, nHe, nHep, nHepp
    real(dp), intent(in), optional:: dvdr_in, T_rad_bg_in, W_rad_bg_in
    real(dp):: rate

    real(dp):: g_0, g_1, g_2 ! Degeneracy variables
    real(dp):: A_10, A_20, A_21 ! Transition rates (s^-1)
    real(dp):: lam_10, lam_20, lam_21 ! Wavelengths (microns)

    g_0 = 1.d0
    g_1 = 3.d0
    g_2 = 5.d0
    
    lam_10 = 609.590d0
    lam_20 = 230.352d0
    lam_21 = 370.269d0
    
    A_10 = 7.930d-8
    A_20 = 1.000d-30
    A_21 = 2.650d-7
    
    ! Call three_level function
    rate = three_level(g_0, g_1, g_2, &
                       lam_10, lam_20, lam_21, &
                       A_10, A_20, A_21, &
                       z, T, &
                       n_ion, ne, nH, nHp, nHe, nHep, nHepp, nH2, &
                       2, 3, 4, dvdr_in=dvdr_in, T_rad_bg_in=T_rad_bg_in, W_rad_bg_in=W_rad_bg_in)

END FUNCTION CI_fine_structure

FUNCTION CII_fine_structure(T, n_ion, nH, nHp, &
                           ne, nH2, nHe, nHep, &
                           nHepp, z, dvdr_in, T_rad_bg_in, W_rad_bg_in) result(rate)
    implicit none
    real(dp), intent(in):: T, z, n_ion, nH, nHp
    real(dp), intent(in):: ne, nH2, nHe, nHep, nHepp
    real(dp), intent(in), optional:: dvdr_in, T_rad_bg_in, W_rad_bg_in
    real(dp):: rate

    real(dp):: g_0, g_1 ! Degeneracy variables
    real(dp):: A_10 ! Transition rates (s^-1)
    real(dp):: lam_10 ! Wavelengths (microns)

    g_0 = 2.d0
    g_1 = 4.d0
    
    lam_10 = 157.636d0
    
    A_10 = 2.290d-6
    
    ! Call two_level function
    rate = two_level(g_0, g_1, &
                    lam_10, &
                    A_10, &
                    z, T, &
                    n_ion, ne, nH, nHp, nHe, nHep, nHepp, nH2, &
                    1, dvdr_in=dvdr_in, T_rad_bg_in=T_rad_bg_in, W_rad_bg_in=W_rad_bg_in)

END FUNCTION CII_fine_structure

FUNCTION NII_fine_structure(T, n_ion, nH, nHp, &
                           ne, nH2, nHe, nHep, &
                           nHepp, z, dvdr_in, T_rad_bg_in, W_rad_bg_in) result(rate)
    implicit none
    real(dp), intent(in):: T, z, n_ion, nH, nHp
    real(dp), intent(in):: ne, nH2, nHe, nHep, nHepp
    real(dp), intent(in), optional:: dvdr_in, T_rad_bg_in, W_rad_bg_in
    real(dp):: rate

    real(dp):: g_0, g_1, g_2 ! Degeneracy variables
    real(dp):: A_10, A_20, A_21 ! Transition rates (s^-1)
    real(dp):: lam_10, lam_20, lam_21 ! Wavelengths (microns)

    g_0 = 1.d0
    g_1 = 3.d0
    g_2 = 5.d0
    
    lam_10 = 205.244d0
    lam_20 = 76.4318d0
    lam_21 = 121.767d0
    
    A_10 = 2.080d-06
    A_20 = 1.000d-30
    A_21 = 7.460d-06
    
    ! Call three_level function
    rate = three_level(g_0, g_1, g_2, &
                       lam_10, lam_20, lam_21, &
                       A_10, A_20, A_21, &
                       z, T, &
                       n_ion, ne, nH, nHp, nHe, nHep, nHepp, nH2, &
                       5, 6, 7, dvdr_in=dvdr_in, T_rad_bg_in=T_rad_bg_in, W_rad_bg_in=W_rad_bg_in)

END FUNCTION NII_fine_structure

FUNCTION SiI_fine_structure(T, n_ion, nH, nHp, &
                           ne, nH2, nHe, nHep, &
                           nHepp, z, dvdr_in, T_rad_bg_in, W_rad_bg_in) result(rate)
    implicit none
    real(dp), intent(in):: T, z, n_ion, nH, nHp
    real(dp), intent(in):: ne, nH2, nHe, nHep, nHepp
    real(dp), intent(in), optional:: dvdr_in, T_rad_bg_in, W_rad_bg_in
    real(dp):: rate

    real(dp):: g_0, g_1, g_2 ! Degeneracy variables
    real(dp):: A_10, A_20, A_21 ! Transition rates (s^-1)
    real(dp):: lam_10, lam_20, lam_21 ! Wavelengths (microns)

    g_0 = 1.d0
    g_1 = 3.d0
    g_2 = 5.d0
    
    lam_10 = 129.641d0
    lam_20 = 44.7993d0
    lam_21 = 68.4548d0
    
    A_10 = 8.250d-6
    A_20 = 3.490d-10
    A_21 = 4.210d-5
    
    ! Call three_level function
    rate = three_level(g_0, g_1, g_2, &
                       lam_10, lam_20, lam_21, &
                       A_10, A_20, A_21, &
                       z, T, &
                       n_ion, ne, nH, nHp, nHe, nHep, nHepp, nH2, &
                       22, 23, 24, dvdr_in=dvdr_in, T_rad_bg_in=T_rad_bg_in, W_rad_bg_in=W_rad_bg_in)

END FUNCTION SiI_fine_structure

FUNCTION SiII_fine_structure(T, n_ion, nH, nHp, &
                           ne, nH2, nHe, nHep, &
                           nHepp, z, dvdr_in, T_rad_bg_in, W_rad_bg_in) result(rate)
    implicit none
    real(dp), intent(in):: T, z, n_ion, nH, nHp
    real(dp), intent(in):: ne, nH2, nHe, nHep, nHepp
    real(dp), intent(in), optional:: dvdr_in, T_rad_bg_in, W_rad_bg_in
    real(dp):: rate

    real(dp):: g_0, g_1 ! Degeneracy variables
    real(dp):: A_10 ! Transition rates (s^-1)
    real(dp):: lam_10 ! Wavelengths (microns)
    
    g_0 = 2.d0
    g_1 = 4.d0
    
    lam_10 = 34.8046d0
    
    A_10 = 2.131d-4
    
    ! Call two_level function
    rate = two_level(g_0, g_1, &
                    lam_10, &
                    A_10, &
                    z, T, &
                    n_ion, ne, nH, nHp, nHe, nHep, nHepp, nH2, &
                    12, dvdr_in=dvdr_in, T_rad_bg_in=T_rad_bg_in, W_rad_bg_in=W_rad_bg_in)

END FUNCTION SiII_fine_structure

FUNCTION NeII_fine_structure(T, n_ion, nH, nHp, &
                           ne, nH2, nHe, nHep, &
                           nHepp, z, dvdr_in, T_rad_bg_in, W_rad_bg_in) result(rate)
    implicit none
    real(dp), intent(in):: T, z, n_ion, nH, nHp
    real(dp), intent(in):: ne, nH2, nHe, nHep, nHepp
    real(dp), intent(in), optional:: dvdr_in, T_rad_bg_in, W_rad_bg_in
    real(dp):: rate

    real(dp):: g_0, g_1 ! Degeneracy variables
    real(dp):: A_10 ! Transition rates (s^-1)
    real(dp):: lam_10 ! Wavelengths (microns)
    
    g_0 = 4.d0
    g_1 = 2.d0
    
    lam_10 = 12.8101d0
    
    A_10 = 8.590d-3
    
    ! Call two_level function
    rate = two_level(g_0, g_1, &
                    lam_10, &
                    A_10, &
                    z, T, &
                    n_ion, ne, nH, nHp, nHe, nHep, nHepp, nH2, &
                    11, dvdr_in=dvdr_in, T_rad_bg_in=T_rad_bg_in, W_rad_bg_in=W_rad_bg_in)

END FUNCTION NeII_fine_structure

FUNCTION FeI_fine_structure(T, n_ion, nH, nHp, &
                           ne, nH2, nHe, nHep, &
                           nHepp, z, dvdr_in, T_rad_bg_in, W_rad_bg_in) result(rate)
    implicit none
    real(dp), intent(in):: T, z, n_ion, nH, nHp
    real(dp), intent(in):: ne, nH2, nHe, nHep, nHepp
    real(dp), intent(in), optional:: dvdr_in, T_rad_bg_in, W_rad_bg_in
    real(dp):: rate

    real(dp):: g_0, g_1, g_2 ! Degeneracy variables
    real(dp):: A_10, A_20, A_21 ! Transition rates (s^-1)
    real(dp):: lam_10, lam_20, lam_21 ! Wavelengths (microns)

    g_0 = 9.d0
    g_1 = 7.d0
    g_2 = 5.d0
    
    lam_10 = 24.0358d0
    lam_20 = 14.2005d0
    lam_21 = 34.7038d0
    
    A_10 = 2.510d-3
    A_20 = 1.000d-30
    A_21 = 1.560d-3
    
    ! Call three_level function
    rate = three_level(g_0, g_1, g_2, &
                       lam_10, lam_20, lam_21, &
                       A_10, A_20, A_21, &
                       z, T, &
                       n_ion, ne, nH, nHp, nHe, nHep, nHepp, nH2, &
                       17, 16, 18, dvdr_in=dvdr_in, T_rad_bg_in=T_rad_bg_in, W_rad_bg_in=W_rad_bg_in)

END FUNCTION FeI_fine_structure

FUNCTION FeII_fine_structure(T, n_ion, nH, nHp, &
                           ne, nH2, nHe, nHep, &
                           nHepp, z, dvdr_in, T_rad_bg_in, W_rad_bg_in) result(rate)
    implicit none
    real(dp), intent(in):: T, z, n_ion, nH, nHp
    real(dp), intent(in):: ne, nH2, nHe, nHep, nHepp
    real(dp), intent(in), optional:: dvdr_in, T_rad_bg_in, W_rad_bg_in
    real(dp):: rate

    real(dp):: g_0, g_1, g_2 ! Degeneracy variables
    real(dp):: A_10, A_20, A_21 ! Transition rates (s^-1)
    real(dp):: lam_10, lam_20, lam_21 ! Wavelengths (microns)

    g_0 = 10.d0
    g_1 = 8.d0
    g_2 = 6.d0
    
    lam_10 = 25.9811d0
    lam_20 = 14.9731d0
    lam_21 = 35.3394d0
    
    A_10 = 2.050d-3
    A_20 = 1.000d-30
    A_21 = 1.560d-3
    
    ! Call three_level function 
    rate = three_level(g_0, g_1, g_2, &
                       lam_10, lam_20, lam_21, &
                       A_10, A_20, A_21, &
                       z, T, &
                       n_ion, ne, nH, nHp, nHe, nHep, nHepp, nH2, &
                       19, 20, 21, dvdr_in=dvdr_in, T_rad_bg_in=T_rad_bg_in, W_rad_bg_in=W_rad_bg_in)

END FUNCTION FeII_fine_structure

FUNCTION SI_fine_structure(T, n_ion, nH, nHp, &
                           ne, nH2, nHe, nHep, &
                           nHepp, z, dvdr_in, T_rad_bg_in, W_rad_bg_in) result(rate)
    implicit none
    real(dp), intent(in):: T, z, n_ion, nH, nHp
    real(dp), intent(in):: ne, nH2, nHe, nHep, nHepp
    real(dp), intent(in), optional:: dvdr_in, T_rad_bg_in, W_rad_bg_in
    real(dp):: rate

    real(dp):: g_0, g_1, g_2 ! Degeneracy variables
    real(dp):: A_10, A_20, A_21 ! Transition rates (s^-1)
    real(dp):: lam_10, lam_20, lam_21 ! Wavelengths (microns)

    g_0 = 5.d0
    g_1 = 3.d0
    g_2 = 1.d0
    
    lam_10 = 25.2421d0
    lam_20 = 17.4278d0
    lam_21 = 56.2957d0
    
    A_10 = 1.400d-3
    A_20 = 7.050d-8
    A_21 = 3.020d-4
    
    ! Call three_level function 
    rate = three_level(g_0, g_1, g_2, &
                       lam_10, lam_20, lam_21, &
                       A_10, A_20, A_21, &
                       z, T, &
                       n_ion, ne, nH, nHp, nHe, nHep, nHepp, nH2, &
                       26, 25, 27, dvdr_in=dvdr_in, T_rad_bg_in=T_rad_bg_in, W_rad_bg_in=W_rad_bg_in)

END FUNCTION SI_fine_structure

FUNCTION dust_recombination_cooling(T, G0, ne, f_dg, nH) result(rate)
    ! Dust recombination cooling
    implicit none
    real(dp), intent(in):: T, G0, ne, f_dg, nH
    real(dp):: rate
    real(dp):: beta_drc

    beta_drc = 0.74d0 / (T**0.068d0)
    rate = (1.5d0 * 4.65d-30) * (T**0.94d0) * ((G0 * sqrt(T) / (0.5*ne))**beta_drc) * ne * 0.5d0 * f_dg * nH
    ! rate = 4.65d-30 * (T**0.94d0) * ((G0 * sqrt(T) / (0.5*ne))**beta_drc) * ne * 0.5d0 * f_dg * nH

    rate = MAX(rate,1.d-100)

END FUNCTION dust_recombination_cooling

FUNCTION dust_recombination_cooling_WD01(T, G0, ne, f_dg, nH) result(rate)
    ! Dust recombination cooling from WD01
    implicit none
    real(dp), intent(in):: T, G0, ne, f_dg, nH
    real(dp):: rate
    real(dp):: Gfac, D0, D1, D2, D3, D4

    Gfac = log(1.7d0 * G0 * sqrt(T) / ne + 50.d0)
    D0 = 0.4535d0
    D1 = 2.234d0
    D2 = -6.266d0
    D3 = 1.442d0
    D4 = 0.05089d0
    rate = 1d-28 * ne * nH * f_dg * (T**(D0 + D1/Gfac)) * safe_exp(D2 + D3*Gfac - D4*Gfac*Gfac)

    rate = MAX(rate,1.d-100)

END FUNCTION dust_recombination_cooling_WD01

FUNCTION dust_gas_collisional_cooling(T, G0, xH2, aexp, nH, f_dg) result(rate)
    use rtz_module, only: G0_draine
    implicit none
    real(dp), intent(in):: T, G0, xH2, aexp, nH, f_dg
    real(dp):: rate
    real(dp):: dust_hc_const, T_dust

    dust_hc_const = 1.0d-33 + ((3.8d-33 - 1.0d-33) * max(min(xH2,1.d0),0.d0))

    ! Bialy & Sternberg (2019): 16.4 I_UV^(1/6), with I_UV in Draine units = G0 / G0_draine
    T_dust = 16.4d0 * ((G0 / G0_draine)**(1.d0/6.d0))
    T_dust = max( T_dust, 2.725d0 / aexp ) ! Limit dust temp minimum to CMB temp

    rate = dust_hc_const * sqrt(T) * (T - T_dust) * ( 1.d0 - ( 0.8d0 * safe_exp(-75.d0/T) ) )
    ! rate = 1.5d0 * rate * nH * nH * f_dg
    rate = rate * nH * nH * f_dg

    rate = MAX(rate,1.d-100)

END FUNCTION dust_gas_collisional_cooling

FUNCTION PE_efficiency(G0, T, ne) result(rate)
    implicit none
    real(dp), intent(in):: G0, T, ne
    real(dp):: rate
    real(dp):: phi_pah, fact

    phi_pah = 0.5d0 ! wolfire+(03)
    fact = G0 * sqrt(T) / (ne * phi_pah)
    rate = (4.9d-2/(1.d0 + 4.d-3 * (fact**0.73d0))) + (3.7d-2 * ((T/1.d4)**0.7d0) / (1.d0 + 2.d-4 * fact))

    rate = MAX(rate,1.d-100)

END FUNCTION PE_efficiency

FUNCTION photoelectric_heating(T, G0, ne, f_dg, nH) result(rate)
    implicit none
    real(dp), intent(in):: T, G0, ne, f_dg, nH
    real(dp):: rate
    real(dp):: eps_PE

    eps_PE = PE_efficiency(G0, T, ne)
    rate = 1.5d0 * 1.3d-24 * eps_PE * G0 * f_dg * nH ! [erg/cm3/s]
    ! rate = 1.3d-24 * eps_PE * G0 * f_dg * nH ! [erg/cm3/s]

    rate = MAX(rate,1.d-100)

END FUNCTION photoelectric_heating

FUNCTION photoelectric_heating_WD01(T, G0, ne, f_dg, nH) result(rate)
    ! This is from weingartner and draine 2001
    implicit none
    real(dp), intent(in):: T, G0, ne, f_dg, nH
    real(dp):: rate
    real(dp):: C0, C1, C2, C3, C4, C5, C6
    real(dp):: Gfac

    C0 = 5.22d0
    C1 = 2.25d0
    C2 = 0.04996d0
    C3 = 0.00430d0
    C4 = 0.147d0
    C5 = 0.431d0
    C6 = 0.692d0

    Gfac = 1.7d0 * G0 * sqrt(T) / ne
    rate = 1.7d-26 * G0 * f_dg * nH * (C0 + C1 * (T**C4))
    rate = rate / (1.d0 + C2 * (Gfac**C5) * (1.d0 + C3 * (Gfac**C6)))

    rate = MAX(rate,1.d-100)

END FUNCTION photoelectric_heating_WD01

FUNCTION cosmic_ray_heating(xe, n_HI, n_HeI, n_H2, ne, xi_h_cr, &
                           element_number_densities, element_ion_fractions) result(rate)
    use rtz_module, only: elements
    use cosmic_ray_ionization_module
    implicit none
    real(dp), intent(in):: xe, n_HI, n_HeI, n_H2, ne, xi_h_cr
    real(dp), intent(in):: element_number_densities(27)
    real(dp), intent(in):: element_ion_fractions(27,27)
    real(dp):: rate
    real(dp):: q_cr, phi_s
    real(dp):: total_cosmic_ray_ionization_rate
    real(dp):: HI_cosmic_ray_ionization_rate_primary
    real(dp):: He_cosmic_ray_ionization_rate_primary
    real(dp):: H2_cosmic_ray_ionization_rate_primary
    real(dp):: induced_UV_heat_scale_fac, x_ion

    integer:: i, j

    q_cr = 6.43d0 * ( 1.d0 + 4.06d0 * sqrt( xe / (0.07d0 + xe) ) ) * EV_2_ERG ! Bialy 2019

    phi_s = secondary_cr_rates(xe)
    total_cosmic_ray_ionization_rate = xi_h_cr * (1.0 + phi_s)

    HI_cosmic_ray_ionization_rate_primary = cosmic_ray_ionization_rates(1,1) * xi_h_cr
    He_cosmic_ray_ionization_rate_primary = cosmic_ray_ionization_rates(2,1) * xi_h_cr
    H2_cosmic_ray_ionization_rate_primary = 2.0d0 * xi_h_cr

    rate = 0.d0

    ! HI
    rate = rate + ( n_HI * HI_cosmic_ray_ionization_rate_primary * q_cr ) ! erg/s/cm^3

    ! HeI
    rate = rate + ( n_HeI * He_cosmic_ray_ionization_rate_primary * q_cr ) ! erg/s/cm^3

    ! H2
    rate = rate + ( n_H2 * H2_cosmic_ray_ionization_rate_primary * q_cr ) ! erg/s/cm^3

    ! Direct heating of the electrons from cosmic rays
    rate = rate + (ne * xi_h_cr * 287.d0 * EV_2_ERG) ! erg/s/cm^3

    ! Cosmic ray heating on metals
    ! --> Here we skip H and He as it's done separately above.
    ! CR-induced UV comes from H2 Lyman-Werner excitation, so scale by the molecular fraction.
    induced_UV_heat_scale_fac = (H2_cosmic_ray_ionization_rate_primary / 1d-16) &
                              * min(max(2.d0 * n_H2 / max(n_HI + 2.d0 * n_H2, 1.d-30), 0.d0), 1.d0)

    do i = 3, 27
       ! Skip unused elements
       if (elements(i)%atomic_number .lt. 1) then
          cycle
       end if

       ! Skip elements with too low number density
       if (element_number_densities(i) .lt. MIN_COOL_ION) then
          cycle
       end if

       ! Loop over all ions
       do j = 1,elements(i)%n_ions - 1
          x_ion = element_ion_fractions(i,j)

          ! This is the primary heating term from ionization
          rate = rate + (element_number_densities(i) * x_ion * q_cr * cosmic_ray_ionization_rates(i,j) * total_cosmic_ray_ionization_rate) ! erg/s/cm^3

          ! This is the secondary heating term from induced UV emission
          ! Only happens for the ground state
            if (j .eq. 1) then
                rate = rate + ( element_number_densities(i) * x_ion & 
                                * cosmic_ray_ionization_rates_induced_UV_heat(i) & 
                                * cosmic_ray_ionization_rates_induced_UV(i) * EV_2_ERG & 
                                * induced_UV_heat_scale_fac ) ! erg/s/cm^3
            end if

       end do ! END LOOP OVER IONS

    end do ! END LOOP OVER ELEMENTS

    rate = MAX(rate,1.d-100)

END FUNCTION cosmic_ray_heating

FUNCTION photoheating_UVB(element_number_densities, element_ion_fractions) result(rate)
    ! Photoheating contribution from a UVB
    use rtz_module, only: elements
    use photoionization_UVB_module
    implicit none
    real(dp), intent(in):: element_number_densities(27)
    real(dp), intent(in):: element_ion_fractions(27,27)
    real(dp):: rate

    integer:: i, j
   
    rate = 0.d0

    ! Loop over all elements
    do i = 1, 27
       ! Skip unused elements
       if (elements(i)%atomic_number .lt. 1) then
          cycle
       end if

       ! Skip elements with too low number density
       if (element_number_densities(i) .lt. MIN_COOL_ION) then
          cycle
       end if

       ! Loop over all ions
       do j = 1,elements(i)%n_ions - 1
          rate = rate + (element_number_densities(i) * element_ion_fractions(i,j) * HM12_UVB_z(i,j,2)) ! erg/s/cm^3
       end do ! END LOOP OVER IONS

    end do ! END LOOP OVER ELEMENTS

    rate = MAX(rate,1.d-100)

END FUNCTION photoheating_UVB

FUNCTION photoheating_UVB_G0(G0, element_number_densities, element_ion_fractions) result(rate)
    ! Photoheating from the G0 background
    ! Note that this only impacts the ground state
    use rtz_module, only: elements, G0_draine
    implicit none
    real(dp), intent(in):: G0
    real(dp), intent(in):: element_number_densities(27)
    real(dp), intent(in):: element_ion_fractions(27,27)
    real(dp):: rate

    integer:: i

    rate = 0.d0

    ! Loop over all elements except H and He
    do i = 3, 27
       ! Skip unused elements
       if (elements(i)%atomic_number .lt. 1) then
          cycle
       end if

       ! Skip elements with too low number density
       if (element_number_densities(i) .lt. MIN_COOL_ION) then
          cycle
       end if

       rate = rate + (element_number_densities(i) * element_ion_fractions(i,1) * G0_heating_rates(i) * G0 / G0_draine) ! erg/s/cm^3, rates per Draine field as G0_photo_rate
    
    end do

    rate = MAX(rate,1.d-100)

END FUNCTION photoheating_UVB_G0

FUNCTION Epump(nH, T, xH2, xHI) result(Ep)
    ! Energy converted to heat from UV pumping
    ! see Appendix A http://articles.adsabs.harvard.edu/cgi-bin/nph-iarticle_query?1990ApJ...365..620B&amp;data_type=PDF_HIGH&amp;whole_paper=YES&amp;type=PRINTER&amp;filetype=.pdf
    implicit none
    real(dp), intent(in):: nH, T, xH2, xHI
    real(dp):: Ep
    real(dp):: Crad, Cdex, Cfrac
    Crad = 2.0d-7     !radiation de-excitation rate Burton 1990
    Cdex = (1.0d-12)*((1.4d0*xH2*safe_exp(-18100.d0/(T + 1200.d0))) + (1.d0*xHI*safe_exp(-1000.d0/T)))*sqrt(T)*nH !collisional de-excitation rate Burton 1990
    Cfrac = Cdex / (Cdex + Crad)
    Ep = 2.d0 * Cfrac * EV_2_ERG  !ergs
END FUNCTION Epump

FUNCTION H2_heating_bialy(G0, k_pd, nH2, nH, T, xH2, xHI, xHII, xe, f_dg, xi_h2_cr, h2_formation_dust) result(rate)
    ! Heating from H2 formation and destruction following Bialy 2018
    ! k_pd: the H2 photodissociation rate per molecule the chemistry uses [s-1] (D0 I_UV in Bialy
    ! & Sternberg 2019); G0 [Habing] only enters the primordial formation channel
    use molecules_module, only: alpha_H2_dust, alpha_H2_prim
    implicit none
    real(dp), intent(in):: G0, k_pd, nH2, nH, T, xH2, xHI, xHII, xe, f_dg, xi_h2_cr, h2_formation_dust
    real(dp):: rate
    real(dp):: E_pump, ncrit_factor, n_crit
    real(dp):: Hrate_H2_pump
    real(dp):: E_pd, Hrate_H2_pd
    real(dp):: Hrate_H2_form
    real(dp):: E_form1_dust, E_form2_dust, H2_formation_rate_dust
    real(dp):: E_form1_prim, E_form2_prim, H2_formation_rate_prim

    ! D0 I_UV is k_pd, the photodissociation rate the chemistry uses (rtz_cool_step, de_H2), so the
    ! heating is 0.4 eV per dissociation plus 9 pumps per dissociation at 1.12 eV each.

    E_pump = 1.12d0 * EV_2_ERG
    n_crit = 1.1d5 / sqrt(T/1000.d0)
    ncrit_factor = 1.d0 / (1.d0 + (n_crit/nH))

    ! heating from H2 pumping
    Hrate_H2_pump = 9.d0 * k_pd * E_pump * nH2 * ncrit_factor ! erg/s/cm^3

    ! heating from H2 photodissociation
    E_pd = 0.4d0 * EV_2_ERG
    Hrate_H2_pd = k_pd * E_pd * nH2 ! erg/s/cm^3

    ! heating from H2 formation
    Hrate_H2_form = 0.d0

    ! heating from H2 formation --> dust channel
    E_form1_dust = 0.2d0 * EV_2_ERG
    E_form2_dust = 4.48d0 * EV_2_ERG * ncrit_factor
    if (h2_formation_dust .eq. -1d0) then
        ! This means that either CALIMA is not active or H2ondust=.false.
        H2_formation_rate_dust = alpha_H2_dust(T, f_dg)
    else
        ! Use the precomputed H2 formation rate from CALIMA (see dust_surface_chemistry.f90)
        H2_formation_rate_dust = h2_formation_dust
    end if

    Hrate_H2_form = Hrate_H2_form + (H2_formation_rate_dust * (E_form1_dust + E_form2_dust) * nH * nH * xHI) ! erg/s/cm^3

    ! heating from H2 formation --> primordial channel
    E_form1_prim = 0.6d0 * EV_2_ERG
    E_form2_prim = 3.13d0 * EV_2_ERG * ncrit_factor
    H2_formation_rate_prim = alpha_H2_prim(T, xe, xi_h2_cr, G0, xHI, xHII, nH)

    Hrate_H2_form = Hrate_H2_form + (H2_formation_rate_prim * (E_form1_prim + E_form2_prim) * nH * nH * xHI) ! erg/s/cm^3
    
    rate = Hrate_H2_pd + Hrate_H2_form + Hrate_H2_pump

    rate = MAX(rate,1.d-100)

END FUNCTION H2_heating_bialy

FUNCTION H2_heating(G0, nH2, nH, T, xH2, xHI, xHII, xe, f_dg, xi_h2_cr) result(rate)
    ! Heating from the formation and destruction of the H2 molecule
    ! This is the same as Katz 2017
    use molecules_module, only: alpha_H2
    implicit none
    real(dp), intent(in):: G0, nH2, nH, T, xH2, xHI, xHII, xe, f_dg, xi_h2_cr
    real(dp):: rate
    real(dp):: fpump, Ebpump, EUV, kUV, HrateLW, H2_formation_rate

    rate = 0.d0

    ! Heating from destruction and pumping
    fpump = 6.94d0 ! Pumping fraction in the ISM: Draine and Bertoldi 1996
    Ebpump = max(Epump(nH, T, xH2, xHI), 0.d0) ! Pumping energy in ergs
    EUV = 0.4d0 * EV_2_ERG ! Energy from photodissociation in ergs (Black and Dalgarno 1977)

    kUV = G0 * 5.68d-11 
    HrateLW = ((kUV*fpump*Ebpump) + (kUV*EUV))*nH2 ! [erg/s/cm3] = [#/s]*[erg/#]*[cm-3]

    rate = rate + max(HrateLW, 0.d0)

    ! Heating from H2 formation
    H2_formation_rate = alpha_H2(T, f_dg, xe, xi_h2_cr, G0, xHI, xHII, nH)
    rate = rate + (2.4d-12 * H2_formation_rate * xHI * nH * nH) ! [cm3 s-1]

    rate = MAX(rate,1.d-100)

END FUNCTION H2_heating

FUNCTION CT_heat_cool(T, element_number_densities, element_ion_fractions) result(rate)
    ! Heating and cooling from charge exchange reactions
    use charge_exchange_module
    implicit none
    real(dp), intent(in):: T
    real(dp), intent(in):: element_number_densities(27)
    real(dp), intent(in):: element_ion_fractions(27,27)
    real(dp):: rate
    real(dp):: loc_nHI, loc_nHII
    
    rate = 0.d0

    loc_nHI = element_number_densities(1) * element_ion_fractions(1,1)
    loc_nHII = element_number_densities(1) * element_ion_fractions(1,2)

    ! Helium
    rate = rate + (charge_transfer_recombination(2, 2, T) * loc_nHI * element_number_densities(2) * element_ion_fractions(2,2) * 10.99d0 * EV_2_ERG) ! H + He+ -> He + H+ 

    ! Carbon
    rate = rate + (charge_transfer_ionization(1, 6, T) * loc_nHII * element_number_densities(6) * element_ion_fractions(6,1) * 2.34d0 * EV_2_ERG) ! H+ + C -> C+ + H
    rate = rate + (charge_transfer_recombination(2, 6, T) * loc_nHI * element_number_densities(6) * element_ion_fractions(6,2) * (-2.34d0) * EV_2_ERG) ! H + C+ -> C + H+
    rate = rate + (charge_transfer_recombination(3, 6, T) * loc_nHI * element_number_densities(6) * element_ion_fractions(6,3) * 4.01d0 * EV_2_ERG) ! H + C++ -> C+ + H+
    rate = rate + (charge_transfer_recombination(4, 6, T) * loc_nHI * element_number_densities(6) * element_ion_fractions(6,4) * 5.73d0 * EV_2_ERG) ! H + C+++ -> C++ + H+
    rate = rate + (charge_transfer_recombination(5, 6, T) * loc_nHI * element_number_densities(6) * element_ion_fractions(6,5) * 11.3d0 * EV_2_ERG) ! H + C++++ -> C+++ + H+

    ! Nitrogen
    rate = rate + (charge_transfer_ionization(1, 7, T) * loc_nHII * element_number_densities(7) * element_ion_fractions(7,1) * (-0.94d0) * EV_2_ERG) ! H+ + N -> N+ + H
    rate = rate + (charge_transfer_recombination(2, 7, T) * loc_nHI * element_number_densities(7) * element_ion_fractions(7,2) * 0.94d0 * EV_2_ERG) ! H + N+ -> N + H+
    rate = rate + (charge_transfer_recombination(3, 7, T) * loc_nHI * element_number_densities(7) * element_ion_fractions(7,3) * 4.56d0 * EV_2_ERG) ! H + N++ -> N+ + H+
    rate = rate + (charge_transfer_recombination(4, 7, T) * loc_nHI * element_number_densities(7) * element_ion_fractions(7,4) * 6.40d0 * EV_2_ERG) ! H + N+++ -> N++ + H+
    rate = rate + (charge_transfer_recombination(5, 7, T) * loc_nHI * element_number_densities(7) * element_ion_fractions(7,5) * 11.0d0 * EV_2_ERG) ! H + N++++ -> N+++ + H+

    ! Oxygen
    rate = rate + (charge_transfer_ionization(1, 8, T) * loc_nHII * element_number_densities(8) * element_ion_fractions(8,1) * (-0.02d0) * EV_2_ERG) ! H+ + O -> O+ + H
    rate = rate + (charge_transfer_recombination(2, 8, T) * loc_nHI * element_number_densities(8) * element_ion_fractions(8,2) * 0.02d0 * EV_2_ERG) ! H + O+ -> O + H+
    rate = rate + (charge_transfer_recombination(3, 8, T) * loc_nHI * element_number_densities(8) * element_ion_fractions(8,3) * 6.65d0 * EV_2_ERG) ! H + O++ -> O+ + H+
    rate = rate + (charge_transfer_recombination(4, 8, T) * loc_nHI * element_number_densities(8) * element_ion_fractions(8,4) * 5.00d0 * EV_2_ERG) ! H + O+++ -> O++ + H+
    rate = rate + (charge_transfer_recombination(5, 8, T) * loc_nHI * element_number_densities(8) * element_ion_fractions(8,5) * 8.47d0 * EV_2_ERG) ! H + O++++ -> O+++ + H+

    ! Neon
    rate = rate + (charge_transfer_recombination(4, 10, T) * loc_nHI * element_number_densities(10) * element_ion_fractions(10,4) * 5.82d0 * EV_2_ERG) ! H + Ne+++ -> Ne++ + H+
    rate = rate + (charge_transfer_recombination(5, 10, T) * loc_nHI * element_number_densities(10) * element_ion_fractions(10,5) * 8.60d0 * EV_2_ERG) ! H + Ne++++ -> Ne+++ + H+

    ! Magnesium
    rate = rate + (charge_transfer_ionization(1, 12, T) * loc_nHII * element_number_densities(12) * element_ion_fractions(12,1) * 1.52d0 * EV_2_ERG) ! H+ + Mg -> Mg+ + H
    rate = rate + (charge_transfer_ionization(2, 12, T) * loc_nHII * element_number_densities(12) * element_ion_fractions(12,2) * (-1.44d0) * EV_2_ERG) ! H+ + Mg+ -> Mg++ + H
    rate = rate + (charge_transfer_recombination(3, 12, T) * loc_nHI * element_number_densities(12) * element_ion_fractions(12,3) * 1.44d0 * EV_2_ERG) ! H + Mg++ -> Mg+ + H+
    rate = rate + (charge_transfer_recombination(4, 12, T) * loc_nHI * element_number_densities(12) * element_ion_fractions(12,4) * 5.73d0 * EV_2_ERG) ! H + Mg+++ -> Mg++ + H+
    rate = rate + (charge_transfer_recombination(5, 12, T) * loc_nHI * element_number_densities(12) * element_ion_fractions(12,5) * 8.60d0 * EV_2_ERG) ! H + Mg++++ -> Mg+++ + H+

    ! Silicon
    rate = rate + (charge_transfer_ionization(1, 14, T) * loc_nHII * element_number_densities(14) * element_ion_fractions(14,1) * 0.12d0 * EV_2_ERG) ! H+ + Si -> Si+ + H
    rate = rate + (charge_transfer_ionization(2, 14, T) * loc_nHII * element_number_densities(14) * element_ion_fractions(14,2) * (-2.72d0) * EV_2_ERG) ! H+ + Si+ -> Si++ + H+
    rate = rate + (charge_transfer_recombination(3, 14, T) * loc_nHI * element_number_densities(14) * element_ion_fractions(14,3) * 2.72d0 * EV_2_ERG) ! H + Si++ -> Si+ + H+
    rate = rate + (charge_transfer_recombination(4, 14, T) * loc_nHI * element_number_densities(14) * element_ion_fractions(14,4) * 4.23d0 * EV_2_ERG) ! H + Si+++ -> Si++ + H+
    rate = rate + (charge_transfer_recombination(5, 14, T) * loc_nHI * element_number_densities(14) * element_ion_fractions(14,5) * 7.49d0 * EV_2_ERG) ! H + Si++++ -> Si+++ + H+

    ! Sulfur
    rate = rate + (charge_transfer_recombination(2, 16, T) * loc_nHI * element_number_densities(16) * element_ion_fractions(16,2) * (-3.24d0) * EV_2_ERG) ! H + S+ -> S + H+
    rate = rate + (charge_transfer_recombination(4, 16, T) * loc_nHI * element_number_densities(16) * element_ion_fractions(16,4) * 5.73d0 * EV_2_ERG) ! H + S+++ -> S++ + H+
    rate = rate + (charge_transfer_recombination(5, 16, T) * loc_nHI * element_number_densities(16) * element_ion_fractions(16,5) * 8.60d0 * EV_2_ERG) ! H + S++++ -> S+++ + H+

    ! Iron
    rate = rate + (charge_transfer_ionization(2, 26, T) * loc_nHII * element_number_densities(26) * element_ion_fractions(26,2) * (-2.56d0) * EV_2_ERG) ! H+ + Fe+ -> Fe++ + H+
    rate = rate + (charge_transfer_recombination(3, 26, T) * loc_nHI * element_number_densities(26) * element_ion_fractions(26,3) * 2.56d0 * EV_2_ERG) ! H + Fe++ -> Fe+ + H+
    rate = rate + (charge_transfer_recombination(4, 26, T) * loc_nHI * element_number_densities(26) * element_ion_fractions(26,4) * 6.30d0 * EV_2_ERG) ! H + Fe+++ -> Fe++ + H+
    rate = rate + (charge_transfer_recombination(5, 26, T) * loc_nHI * element_number_densities(26) * element_ion_fractions(26,5) * 10.0d0 * EV_2_ERG) ! H + Fe++++ -> Fe+++ + H+

END FUNCTION CT_heat_cool

FUNCTION local_photoheating(dNp, element_number_densities, element_ion_fractions, ilevel, trans_dust_in) result(rate)
    ! Heating due to photoionization from the local radiation field.
    ! Sub-ionizing FUV groups (< 13.6 eV) on metals (ii >= 3) are attenuated by in-cell
    ! dust transmission trans_dust_in to stay consistent with metal photoionization.
    use rtz_module, only: elements, active_elements, n_active
    use rt_parameters, only: nGroups, PHrate, group_egy
    implicit none
    real(dp), intent(in):: element_number_densities(27)
    real(dp), intent(in):: element_ion_fractions(27,27)
    real(dp), dimension(nGroups), intent(in):: dNp
    integer, intent(in):: ilevel
    real(dp), intent(in), optional:: trans_dust_in
    real(dp):: rate, td_fuv, fuv_att
    integer:: i_act,ii,jj,kk

    td_fuv = 1.d0
    if (present(trans_dust_in)) td_fuv = trans_dust_in

    rate = 0.d0
    do i_act=1,n_active
       ii = active_elements(i_act)
       do jj=1,elements(ii)%n_ions - 1
          do kk=1,nGroups
             fuv_att = 1.d0
             if (ii >= 3 .and. group_egy(kk) < 13.6d0) fuv_att = td_fuv
             rate = rate + dNp(kk) * fuv_att * element_number_densities(ii) &
                    * element_ion_fractions(ii,jj) * PHrate(kk,ii,jj)
          end do
       end do
    end do

    rate = MAX(rate,1.d-100)
END FUNCTION local_photoheating

FUNCTION CO_cooling_koyama_00(n, nH2, nHI, nCO, T) result(rate)
    implicit none
    real(dp), intent(in):: n, nH2, nCO, T, nHI
    real(dp):: rate
    real(dp):: rot, vib_H, vib_H2, k_B, T_pivot
    real(dp):: T_scaled, term_a, kb_T, rot_numerator, rot_denominator

    ! CO cooling

    T_pivot = 3080.d0
    T_scaled = T / 1.d3
    term_a = (3.3d6 * sqrt(T_scaled * sqrt(T_scaled))) / n

    kb_T = kB * T
    rot_numerator = n * nCO * 4.d0 * (kb_T * kb_T) * 9.7d-8
    rot_denominator = n * 2.76d0 * kB * (1.d0 + term_a + 1.5d0 * sqrt(term_a))
    rot = rot_numerator / rot_denominator

    vib_H2 = nH2 * nCO * T_pivot * kB * 4.3d-14 * T * safe_exp(-(3.14d5/T)**(1.d0/3.d0)) * safe_exp(-T_pivot/T)
    vib_H = nHI * nCO * T_pivot * kB * 3.0d-12 * sqrt(T) * safe_exp(-(2000.d0/T)**3.43d0) * safe_exp(-T_pivot/T)

    rate = (rot + vib_H2 + vib_H)

    rate = MAX(rate,1.d-100)
END FUNCTION CO_cooling_koyama_00

FUNCTION CO_cooling_lvg_raw(n_eff, nH2, nHI, nCO, T, dvdr_eff) result(rate)
    ! Optically thick LVG CO rovibrational cooling [erg cm^-3 s^-1]:
    !   - Rotational: exact rigid-rotor LTE LVG sum over J=1..100 with beta(tau_J) = (1-exp(-tau_J))/tau_J
    !     using a single-exp recurrence, bridged to the Hollenbach & McKee (1979) / Koyama & Inutsuka (2000)
    !     low-density limit L_0(T) via the Hollenbach & McKee harmonic bridge (matches CO_cooling_koyama_00
    !     in the optically thin, low-density limit).
    !   - Vibrational (v=1->0): 2-level LTE saturation + LVG escape probability.
    implicit none
    real(dp), intent(in):: n_eff, nH2, nHI, nCO, T, dvdr_eff
    real(dp):: rate

    ! CO rigid-rotor constants: B0 = 2.7657 K, A10 = 7.203e-8 s^-1,
    ! (8 * pi^3 * mu_d^2) / (3 * h) = 3 * A10 * lam_10^3 / (8 * pi) = 1.513e-10 cm^3 s^-1
    integer, parameter:: J_MAX_CO = 100
    real(dp), parameter:: B0_CO = 2.7657d0
    real(dp), parameter:: A10_CO = 7.203d-8
    real(dp), parameter:: TAU_CO_CONST = 1.513d-10
    ! Vibrational v=1->0: E_v/kB = 3080 K, A_vib = 30.3 s^-1, A_vib*lam^3/(8*pi) = 1.23e-10 cm^3 s^-1
    real(dp), parameter:: T_PIVOT = 3080.d0
    real(dp), parameter:: A_VIB_CO = 30.3d0
    real(dp), parameter:: TAU_VIB_CONST = 1.23d-10
    real(dp):: T_scaled, L0, Z_part, q_step, e_dE_cur, e_EJ_cur
    real(dp):: e_EJ_arr(J_MAX_CO), e_dE_arr(J_MAX_CO)
    real(dp):: f_J, A_J, tau_J, beta_J, L_LTE
    real(dp):: L_rot, rot, C_vib, tau_vib, beta_vib, A_vib_eff, vib
    real(dp):: nCO_over_dvdr, rJ, twoJp1
    integer:: J, J_top

    if (nCO <= 0.d0 .or. n_eff <= 0.d0 .or. T <= 1.d0) then
       rate = 0.d0
       return
    end if

    ! 1. Low-density limit L_0(T) matching CO_cooling_koyama_00 (Hollenbach & McKee 1979)
    T_scaled = T * 1.d-3
    L0 = (4.d0 * KB * T * T * 9.7d-8) / (2.76d0 * 3.3d6 * sqrt(T_scaled * sqrt(T_scaled)))

    ! 2. Exact rigid-rotor LTE LVG cooling per CO molecule L_LTE(T, N_CO/dv)
    !    Single-exp recurrence: q = exp(-2*B0/T), exp(-dE_J) = q^J, exp(-E_J) = exp(-E_{J-1})*exp(-dE_J).
    nCO_over_dvdr = nCO / max(dvdr_eff, 1.d-30)
    q_step = safe_exp(-2.d0 * B0_CO / T)
    Z_part = 1.d0
    e_dE_cur = 1.d0
    e_EJ_cur = 1.d0
    J_top = 0
    do J = 1, J_MAX_CO
       e_dE_cur = e_dE_cur * q_step
       e_EJ_cur = e_EJ_cur * e_dE_cur
       if (e_EJ_cur < 1.d-14) exit
       J_top = J
       e_dE_arr(J) = e_dE_cur
       e_EJ_arr(J) = e_EJ_cur
       Z_part = Z_part + dble(2*J + 1) * e_EJ_cur
    end do

    L_LTE = 0.d0
    do J = 1, J_top
       rJ = dble(J)
       twoJp1 = dble(2*J + 1)
       f_J = twoJp1 * e_EJ_arr(J) / Z_part
       A_J = 3.d0 * A10_CO * (rJ**4) / twoJp1
       tau_J = TAU_CO_CONST * (rJ / twoJp1) * nCO_over_dvdr * f_J * max((1.d0 / e_dE_arr(J)) - 1.d0, 0.d0)
       beta_J = lvg_escape_prob(tau_J)
       L_LTE = L_LTE + f_J * beta_J * A_J * (2.d0 * KB * B0_CO * rJ)
    end do

    ! 3. Hollenbach & McKee (1979) bridge between low-density L_0 and optically thick L_LTE
    if (L_LTE > 0.d0 .and. L0 > 0.d0) then
       L_rot = 1.d0 / (1.d0/L0 + n_eff/L_LTE + 1.5d0 * sqrt(n_eff / (L0 * L_LTE)))
       rot = nCO * n_eff * L_rot
    else
       rot = 0.d0
    end if

    ! 4. Vibrational v=1->0 cooling with 2-level LTE cap & LVG escape probability
    C_vib = nH2 * (4.3d-14 * T * safe_exp(-(3.14d5/T)**(1.d0/3.d0))) &
          + nHI * (3.0d-12 * sqrt(T) * safe_exp(-(2000.d0/T)**3.43d0))
    tau_vib = TAU_VIB_CONST * nCO_over_dvdr
    beta_vib = lvg_escape_prob(tau_vib)
    A_vib_eff = max(beta_vib * A_VIB_CO, 1.d-30)
    vib = nCO * T_PIVOT * KB * safe_exp(-T_PIVOT/T) * (C_vib / (1.d0 + C_vib / A_vib_eff))

    rate = rot + vib
END FUNCTION CO_cooling_lvg_raw

FUNCTION CO_cooling_lvg(n, nH2, nHI, nCO, T, dvdr_strain, T_cmb, T_rad_bg, W_rad_bg, L_max) result(rate)
    ! Net optically thick LVG CO cooling with capped static Jeans-length floor and
    ! diluted background subtraction: rate_bg = rate(T_cmb) + W * max(rate(T_rad_bg) - rate(T_cmb), 0),
    ! matching the CMB + W*B_nu(T_d) background used in the fine-structure solvers with no cutoff jump.
    implicit none
    real(dp), intent(in):: n, nH2, nHI, nCO, T, dvdr_strain, T_cmb
    real(dp), intent(in), optional:: T_rad_bg, W_rad_bg, L_max
    real(dp):: rate
    real(dp):: n_eff, rho_g, L_jeans, v_th_co, dvdr_eff, rate_T, rate_cmb, rate_ir, rate_bg, W_bg

    if (nCO <= 0.d0 .or. T <= 1.d0) then
       rate = 1.d-100
       return
    end if

    n_eff = max(nH2 + nHI, 1.d-30)
    rho_g = max(1.4d0 * MH_CGS * max(n, 1.d-30), 1.d-40)
    L_jeans = sqrt(PI_CGS * KB * T / (G_GRAV_CGS * 2.33d0 * MH_CGS * rho_g))
    if (present(L_max)) then
       if (L_max > 0.d0) L_jeans = min(L_jeans, L_max)
    end if
    v_th_co = sqrt(2.d0 * KB * T / (28.d0 * MH_CGS))
    dvdr_eff = sqrt(dvdr_strain*dvdr_strain + (v_th_co / max(L_jeans, 1.d-30))**2)

    rate_T = CO_cooling_lvg_raw(n_eff, nH2, nHI, nCO, T, dvdr_eff)
    if (T_cmb > 1.d0) then
       rate_cmb = CO_cooling_lvg_raw(n_eff, nH2, nHI, nCO, T_cmb, dvdr_eff)
    else
       rate_cmb = 0.d0
    end if
    rate_bg = rate_cmb
    if (present(T_rad_bg)) then
       if (T_rad_bg > T_cmb) then
          W_bg = 1.d0
          if (present(W_rad_bg)) W_bg = min(max(W_rad_bg, 0.d0), 1.d0)
          if (W_bg > 0.d0) then
             rate_ir = CO_cooling_lvg_raw(n_eff, nH2, nHI, nCO, T_rad_bg, dvdr_eff)
             rate_bg = rate_cmb + W_bg * max(rate_ir - rate_cmb, 0.d0)
          end if
       end if
    end if
    rate = max(rate_T - rate_bg, 1.d-100)
END FUNCTION CO_cooling_lvg

SUBROUTINE all_cooling(T, ne, aexp, element_number_densities, element_ion_fractions, &
                     nCO, f_shd, trans_dust, local_G0, background_G0, f_dg, xe, xi_h_cr, xi_h2_cr, ss_factor, dNp, ilevel, rate, &
                     saved_cooling_rates, saved_cooling_rates_names, t_indep_out, t_indep_in, &
                     dvdr_in, T_rad_bg_in, W_rad_bg_in, L_max_in, L_ion_in)
    ! Main cooling driver
    ! 
    ! T --> Temperature [K]
    ! ne --> Electron number density [cm^-3]
    ! aexp --> Scale factor
    ! element_number_densities --> vector with element number densities [cm^-3]
    ! element_ion_fractions --> 2D array with ion fractions
    ! G0 --> habing band radiation field (MW units)
    ! trans_dust --> transmission of the advected field through the dust inside the cell (as in f_shd)
    ! f_dg --> dust to gas mass ratio normalized by MW value
    ! xe --> electron fraction i.e. ne / (rho/mH)
    ! xi_h_cr --> cosmic ray ionization rate
    use rtz_module, only: elements, G0_draine
    use rt_parameters, only: nGroups, isH2_rtz, rt_advect, rtz_include_charge_exchange, &
                             rtz_include_cosmic_ray_ionization, rtz_include_HM12_UVB, &
                             rtz_include_photoionization, rtz_equilibrium_test, isLW, &
                             group_csn, rt_c_cgs, rtz_optically_thick_lines
#ifdef CALIMA
    use dust_commons, only: dust_helper,dust_pe_heating,dust_coll_cooling,pah_pe_heating
    use dust_interface, only: compute_dust_coolrates
#endif
    implicit none
    real(dp), intent(in):: T, ne, aexp, f_shd, trans_dust, local_G0, background_G0, f_dg, xe, xi_h_cr, xi_h2_cr, ss_factor, nCO
    real(dp), intent(in):: element_number_densities(27)
    real(dp), intent(in):: element_ion_fractions(27,27)
    real(dp), dimension(nGroups), intent(in):: dNp
    integer, intent(in):: ilevel
    real(dp), intent(inout):: rate
    real(dp), dimension(50), intent(inout)::saved_cooling_rates
    character(len=20), dimension(50), intent(inout)::saved_cooling_rates_names
    ! t_indep_out: returns the terms that do not depend on T. t_indep_in: those terms from a call
    ! with every argument but T the same (rtz_cool_step's call at T, for its T(1 +- 1e-5) calls)
    type(TIndepHeat), intent(out), optional :: t_indep_out
    type(TIndepHeat), intent(in),  optional :: t_indep_in
    real(dp), intent(in), optional :: dvdr_in, T_rad_bg_in, W_rad_bg_in, L_max_in, L_ion_in
    real(dp) :: dvdr_strain, T_rad_bg, W_rad_bg, T_bg_line, rho_g_lvg, L_jeans_lvg, L_ion_lvg, L_max_lvg, dvdr_eff_fs
    logical :: reuse
    real(dp):: nH_I, nH_II, nH2, nHe_I, nHe_II, nHe_III, nH, xHI, xHII, xH2
    real(dp):: metal_cool_smooth_f1, metal_cool_smooth_f2
    real(dp):: cooling_HI, cooling_HII, cooling_HeI, cooling_HeII
    real(dp):: cooling_HeIII, cooling_bremmstrahlung, cooling_compton
    real(dp):: cooling_H2, total_primordial_cooling
    real(dp):: high_T_metal_cooling
    real(dp):: n_ion_fs, z, total_fine_structure
    real(dp):: cooling_fine_structure_CI, cooling_fine_structure_CII
    real(dp):: cooling_fine_structure_NII
    real(dp):: cooling_fine_structure_OI, cooling_fine_structure_OIII
    real(dp):: cooling_fine_structure_NeII
    real(dp):: cooling_fine_structure_SiI, cooling_fine_structure_SiII
    real(dp):: cooling_fine_structure_SI
    real(dp):: cooling_fine_structure_FeI, cooling_fine_structure_FeII
    real(dp):: dust_cooling, dust_rec_cooling_rate, dust_coll_cooling_rate
    real(dp):: CO_cooling
    real(dp):: photoelectric_heat
    real(dp):: cosmic_ray_heat
    real(dp):: uvb_photoheat
    real(dp):: uvb_photoheat_G0
    real(dp):: h2_heat,h2_formation_dust,k_pd_H2
    real(dp):: G0_shd
    integer:: ig
    real(dp):: charge_transfer_heat_cool
    real(dp):: photoheating
    real(dp):: total_cooling, total_heating
    integer:: save_cooling_counter

    reuse = present(t_indep_in)
    ! The FUV field the grains and the sub-ionising photoheating see: the advected field through the
    ! dust inside the cell, as the H2 (f_shd) and CALIMA's charging see it, plus the unattenuated background
    G0_shd = local_G0*trans_dust + background_G0
    ! mode 3: the background is the field of the test, through the same dust (rtz_cool_step, bg_dust)
    if (rtz_equilibrium_test .eq. 3) G0_shd = (local_G0 + background_G0)*trans_dust
    h2_formation_dust = -1.d0
    save_cooling_counter = 1
    if (rtz_equilibrium_test > 0) saved_cooling_rates_names = ''

    nH_I = element_number_densities(1) * element_ion_fractions(1,1)
    nH_II = element_number_densities(1) * element_ion_fractions(1,2)
    if (isH2_rtz) then 
       nH2 = element_number_densities(1) * element_ion_fractions(1,3) * 0.5d0
    else
       nH2 = 1.d-40
    end if
    nHe_I = element_number_densities(2) * element_ion_fractions(2,1)
    nHe_II = element_number_densities(2) * element_ion_fractions(2,2)
    nHe_III = element_number_densities(2) * element_ion_fractions(2,3)

    nH = nH_I + nH_II + (2.0 * nH2)
    xHI = element_ion_fractions(1,1)
    xHII = element_ion_fractions(1,2)
    if (isH2_rtz) then 
       xH2 = element_ion_fractions(1,3) * 0.5d0 
    else
       xH2 = 1.d-40
    end if

    ! metal cool smoothing parameters
    metal_cool_smooth_f1 = 0.5d0 * (tanh( (5.d-3) * ( T - 1.d4 ) ) + 1.d0 )
    metal_cool_smooth_f2 = 0.5d0 * (tanh( (5.d-3) * ( (-1.d0 * T) + 1.d4 ) ) + 1.d0 )

    ! Cooling from primordial species
    cooling_HI = (collisional_ionization_cooling_HI(T) + collisional_excitation_cooling_HI_seon20(T) &
                  + collisional_excitation_cooling_HI_2s(T)) * ne * nH_I
    cooling_HII = recombination_cooling_case_B_HII(T) * ne * nH_II
    cooling_HeI = collisional_ionization_cooling_HeI(T) * ne * nHe_I
    cooling_HeII = (collisional_ionization_cooling_HeII(T) + collisional_excitation_cooling_HeII(T) + recombination_cooling_case_B_HeII(T) + dielectronic_recombination_cooling_HeII(T)) * ne * nHe_II
    cooling_HeIII = recombination_cooling_case_B_HeIII(T) * ne * nHe_III
    cooling_bremmstrahlung = bremmstrahlung(T) * ne * (nH_II + nHe_II + (4.d0 * nHe_III))
    cooling_compton = compton_cooling(T,aexp) * ne
    if (isH2_rtz) then 
       cooling_H2 = H2_cooling(nH_I, nH2, T) 
    !    cooling_H2 = H2_cooling_GA08(T, ne, nH_I, nH_II, nHe_I, nH2)
    !    cooling_H2 = cooling_H2GP(nH_I,nH2,T)
    else
       cooling_H2 = 0.d0
    end if

    total_primordial_cooling = cooling_HI + cooling_HII
    total_primordial_cooling = total_primordial_cooling + cooling_HeI + cooling_HeII + cooling_HeIII
    total_primordial_cooling = total_primordial_cooling + cooling_bremmstrahlung + cooling_compton + cooling_H2

    ! Save cooling rates (only read when rtz_equilibrium_test > 0)
    if (rtz_equilibrium_test > 0) then
       saved_cooling_rates(save_cooling_counter) = cooling_HI; saved_cooling_rates_names(save_cooling_counter) = 'cool_HI'; save_cooling_counter = save_cooling_counter + 1
       saved_cooling_rates(save_cooling_counter) = cooling_HII; saved_cooling_rates_names(save_cooling_counter) = 'cool_HII'; save_cooling_counter = save_cooling_counter + 1
       saved_cooling_rates(save_cooling_counter) = cooling_HeI; saved_cooling_rates_names(save_cooling_counter) = 'cool_HeI'; save_cooling_counter = save_cooling_counter + 1
       saved_cooling_rates(save_cooling_counter) = cooling_HeII; saved_cooling_rates_names(save_cooling_counter) = 'cool_HeII'; save_cooling_counter = save_cooling_counter + 1
       saved_cooling_rates(save_cooling_counter) = cooling_HeIII; saved_cooling_rates_names(save_cooling_counter) = 'cool_HeIII'; save_cooling_counter = save_cooling_counter + 1
       saved_cooling_rates(save_cooling_counter) = cooling_bremmstrahlung; saved_cooling_rates_names(save_cooling_counter) = 'cool_bremm'; save_cooling_counter = save_cooling_counter + 1
       saved_cooling_rates(save_cooling_counter) = cooling_compton; saved_cooling_rates_names(save_cooling_counter) = 'cool_compton'; save_cooling_counter = save_cooling_counter + 1
       saved_cooling_rates(save_cooling_counter) = cooling_H2; saved_cooling_rates_names(save_cooling_counter) = 'cool_H2'; save_cooling_counter = save_cooling_counter + 1
    end if

    ! Metal line cooling -- high temperature
    high_T_metal_cooling = 0.d0
    high_T_metal_cooling = get_high_t_cooling_rates(T, ne, element_number_densities, &
                                                    element_ion_fractions, metal_cool_smooth_f1)

    ! Save cooling rates
    if (rtz_equilibrium_test > 0) then
       saved_cooling_rates(save_cooling_counter) = high_T_metal_cooling; saved_cooling_rates_names(save_cooling_counter) = 'high_T_metal_cool'; save_cooling_counter = save_cooling_counter + 1
    end if

    ! Metal line cooling -- low temperature (fine structure; LVG escape probability & IR background
    ! active only when rtz_optically_thick_lines = .true.)
    z = (1.d0 / aexp) - 1.d0
    total_fine_structure = 0.d0
    dvdr_strain = 0.d0
    T_rad_bg = 0.d0
    W_rad_bg = 0.d0
    L_max_lvg = 0.d0
    L_jeans_lvg = 1.d30
    L_ion_lvg = 1.d30
    if (rtz_optically_thick_lines) then
       if (present(dvdr_in)) dvdr_strain = max(dvdr_in, 0.d0)
       if (present(T_rad_bg_in)) T_rad_bg = max(T_rad_bg_in, 0.d0)
       if (present(W_rad_bg_in)) then
          W_rad_bg = min(max(W_rad_bg_in, 0.d0), 1.d0)
       else if (T_rad_bg > 0.d0) then
          W_rad_bg = 1.d0
       end if
       rho_g_lvg = max(1.4d0 * MH_CGS * max(nH, 1.d-30), 1.d-40)
       L_jeans_lvg = max(sqrt(PI_CGS * KB * max(T, 1.d0) / (G_GRAV_CGS * 2.33d0 * MH_CGS * rho_g_lvg)), 1.d-30)
       if (present(L_max_in)) then
          if (L_max_in > 0.d0) then
             L_max_lvg = L_max_in
             L_jeans_lvg = min(L_jeans_lvg, L_max_lvg)
          end if
       end if
       ! Ionized H II coolants ([N II], [O III], [Ne II]) are not Jeans-bounded:
       ! cap their static escape length at the local cell size L_ion_in (dx_cgs).
       L_ion_lvg = L_jeans_lvg
       if (present(L_ion_in)) then
          if (L_ion_in > 0.d0) L_ion_lvg = min(L_jeans_lvg, L_ion_in)
       end if
    end if

    ! Only below 1.1e4 K, but every column is saved at every T (zero above it), so that the
    ! coolrates.dat columns do not shift with temperature
    if (elements(6)%atomic_number .gt. 0) then 
        ! CI cooling
        n_ion_fs = element_number_densities(6) * element_ion_fractions(6,1)
        cooling_fine_structure_CI = 0.d0
        if (n_ion_fs .gt. MIN_COOL_ION .and. T .lt. 1.1d4) then
            dvdr_eff_fs = 0.d0
            if (rtz_optically_thick_lines) dvdr_eff_fs = fs_dvdr(dvdr_strain, T, 12.d0, L_jeans_lvg)
            cooling_fine_structure_CI = CI_fine_structure(T, n_ion_fs, nH_I, nH_II, &
                                                        ne, nH2, nHe_I, nHe_II, &
                                                        nHe_III, z, &
                                                        dvdr_in=dvdr_eff_fs, T_rad_bg_in=T_rad_bg, W_rad_bg_in=W_rad_bg)
            total_fine_structure = total_fine_structure + cooling_fine_structure_CI
        end if
        ! Save cooling rates
        if (rtz_equilibrium_test > 0) then
            saved_cooling_rates(save_cooling_counter) = cooling_fine_structure_CI * metal_cool_smooth_f2; saved_cooling_rates_names(save_cooling_counter) = 'cool_CI'; save_cooling_counter = save_cooling_counter + 1
        end if
        
        ! CII cooling
        n_ion_fs = element_number_densities(6) * element_ion_fractions(6,2)
        cooling_fine_structure_CII = 0.d0
        if (n_ion_fs .gt. MIN_COOL_ION .and. T .lt. 1.1d4) then 
            dvdr_eff_fs = 0.d0
            if (rtz_optically_thick_lines) dvdr_eff_fs = fs_dvdr(dvdr_strain, T, 12.d0, L_jeans_lvg)
            cooling_fine_structure_CII = CII_fine_structure(T, n_ion_fs, nH_I, nH_II, &
                                                            ne, nH2, nHe_I, nHe_II, &
                                                            nHe_III, z, &
                                                            dvdr_in=dvdr_eff_fs, T_rad_bg_in=T_rad_bg, W_rad_bg_in=W_rad_bg)
            total_fine_structure = total_fine_structure + cooling_fine_structure_CII
        end if
        ! Save cooling rates
        if (rtz_equilibrium_test > 0) then
            saved_cooling_rates(save_cooling_counter) = cooling_fine_structure_CII * metal_cool_smooth_f2; saved_cooling_rates_names(save_cooling_counter) = 'cool_CII'; save_cooling_counter = save_cooling_counter + 1
        end if
    end if
    
    if (elements(7)%atomic_number .gt. 0) then 
        ! NII cooling
        n_ion_fs = element_number_densities(7) * element_ion_fractions(7,2)
        cooling_fine_structure_NII = 0.d0
        if (n_ion_fs .gt. MIN_COOL_ION .and. T .lt. 1.1d4) then
            dvdr_eff_fs = 0.d0
            if (rtz_optically_thick_lines) dvdr_eff_fs = fs_dvdr(dvdr_strain, T, 14.d0, L_ion_lvg)
            cooling_fine_structure_NII = NII_fine_structure(T, n_ion_fs, nH_I, nH_II, &
                                                            ne, nH2, nHe_I, nHe_II, &
                                                            nHe_III, z, &
                                                            dvdr_in=dvdr_eff_fs, T_rad_bg_in=T_rad_bg, W_rad_bg_in=W_rad_bg)
            total_fine_structure = total_fine_structure + cooling_fine_structure_NII
        end if
        ! Save cooling rates
        if (rtz_equilibrium_test > 0) then
            saved_cooling_rates(save_cooling_counter) = cooling_fine_structure_NII * metal_cool_smooth_f2; saved_cooling_rates_names(save_cooling_counter) = 'cool_NII'; save_cooling_counter = save_cooling_counter + 1
        end if
    end if
    
    if (elements(8)%atomic_number .gt. 0) then 
        ! OI cooling
        n_ion_fs = element_number_densities(8) * element_ion_fractions(8,1)
        cooling_fine_structure_OI = 0.d0
        if (n_ion_fs .gt. MIN_COOL_ION .and. T .lt. 1.1d4) then
            dvdr_eff_fs = 0.d0
            if (rtz_optically_thick_lines) dvdr_eff_fs = fs_dvdr(dvdr_strain, T, 16.d0, L_jeans_lvg)
            cooling_fine_structure_OI = OI_fine_structure(T, n_ion_fs, nH_I, nH_II, &
                                                        ne, nH2, nHe_I, nHe_II, &
                                                        nHe_III, z, &
                                                        dvdr_in=dvdr_eff_fs, T_rad_bg_in=T_rad_bg, W_rad_bg_in=W_rad_bg)
            total_fine_structure = total_fine_structure + cooling_fine_structure_OI
        end if
        ! Save cooling rates
        if (rtz_equilibrium_test > 0) then
            saved_cooling_rates(save_cooling_counter) = cooling_fine_structure_OI * metal_cool_smooth_f2; saved_cooling_rates_names(save_cooling_counter) = 'cool_OI'; save_cooling_counter = save_cooling_counter + 1
        end if

        ! OIII cooling
        n_ion_fs = element_number_densities(8) * element_ion_fractions(8,3)
        cooling_fine_structure_OIII = 0.d0
        if (n_ion_fs .gt. MIN_COOL_ION .and. T .lt. 1.1d4) then
            dvdr_eff_fs = 0.d0
            if (rtz_optically_thick_lines) dvdr_eff_fs = fs_dvdr(dvdr_strain, T, 16.d0, L_ion_lvg)
            cooling_fine_structure_OIII = OIII_fine_structure(T, n_ion_fs, nH_I, nH_II, &
                                                            ne, nH2, nHe_I, nHe_II, &
                                                            nHe_III, z, &
                                                            dvdr_in=dvdr_eff_fs, T_rad_bg_in=T_rad_bg, W_rad_bg_in=W_rad_bg)
            total_fine_structure = total_fine_structure + cooling_fine_structure_OIII
        end if
        ! Save cooling rates
        if (rtz_equilibrium_test > 0) then
            saved_cooling_rates(save_cooling_counter) = cooling_fine_structure_OIII * metal_cool_smooth_f2; saved_cooling_rates_names(save_cooling_counter) = 'cool_OIII'; save_cooling_counter = save_cooling_counter + 1
        end if
    end if

    if (elements(10)%atomic_number .gt. 0) then 
        ! NeII cooling
        n_ion_fs = element_number_densities(10) * element_ion_fractions(10,2)
        cooling_fine_structure_NeII = 0.d0
        if (n_ion_fs .gt. MIN_COOL_ION .and. T .lt. 1.1d4) then
            dvdr_eff_fs = 0.d0
            if (rtz_optically_thick_lines) dvdr_eff_fs = fs_dvdr(dvdr_strain, T, 20.d0, L_ion_lvg)
            cooling_fine_structure_NeII = NeII_fine_structure(T, n_ion_fs, nH_I, nH_II, &
                                                            ne, nH2, nHe_I, nHe_II, &
                                                            nHe_III, z, &
                                                            dvdr_in=dvdr_eff_fs, T_rad_bg_in=T_rad_bg, W_rad_bg_in=W_rad_bg)
            total_fine_structure = total_fine_structure + cooling_fine_structure_NeII
        end if
        ! Save cooling rates
        if (rtz_equilibrium_test > 0) then
            saved_cooling_rates(save_cooling_counter) = cooling_fine_structure_NeII * metal_cool_smooth_f2; saved_cooling_rates_names(save_cooling_counter) = 'cool_NeII'; save_cooling_counter = save_cooling_counter + 1
        end if
    end if
    
    if (elements(14)%atomic_number .gt. 0) then 
        ! SiI cooling
        n_ion_fs = element_number_densities(14) * element_ion_fractions(14,1)
        cooling_fine_structure_SiI = 0.d0
        if (n_ion_fs .gt. MIN_COOL_ION .and. T .lt. 1.1d4) then
            dvdr_eff_fs = 0.d0
            if (rtz_optically_thick_lines) dvdr_eff_fs = fs_dvdr(dvdr_strain, T, 28.d0, L_jeans_lvg)
            cooling_fine_structure_SiI = SiI_fine_structure(T, n_ion_fs, nH_I, nH_II, &
                                                            ne, nH2, nHe_I, nHe_II, &
                                                            nHe_III, z, &
                                                            dvdr_in=dvdr_eff_fs, T_rad_bg_in=T_rad_bg, W_rad_bg_in=W_rad_bg)
            total_fine_structure = total_fine_structure + cooling_fine_structure_SiI
        end if
        ! Save cooling rates
        if (rtz_equilibrium_test > 0) then
            saved_cooling_rates(save_cooling_counter) = cooling_fine_structure_SiI * metal_cool_smooth_f2; saved_cooling_rates_names(save_cooling_counter) = 'cool_SiI'; save_cooling_counter = save_cooling_counter + 1
        end if

        ! SiII cooling
        n_ion_fs = element_number_densities(14) * element_ion_fractions(14,2)
        cooling_fine_structure_SiII = 0.d0
        if (n_ion_fs .gt. MIN_COOL_ION .and. T .lt. 1.1d4) then
            dvdr_eff_fs = 0.d0
            if (rtz_optically_thick_lines) dvdr_eff_fs = fs_dvdr(dvdr_strain, T, 28.d0, L_jeans_lvg)
            cooling_fine_structure_SiII = SiII_fine_structure(T, n_ion_fs, nH_I, nH_II, &
                                                            ne, nH2, nHe_I, nHe_II, &
                                                            nHe_III, z, &
                                                            dvdr_in=dvdr_eff_fs, T_rad_bg_in=T_rad_bg, W_rad_bg_in=W_rad_bg)
            total_fine_structure = total_fine_structure + cooling_fine_structure_SiII
        end if
        ! Save cooling rates
        if (rtz_equilibrium_test > 0) then
            saved_cooling_rates(save_cooling_counter) = cooling_fine_structure_SiII * metal_cool_smooth_f2; saved_cooling_rates_names(save_cooling_counter) = 'cool_SiII'; save_cooling_counter = save_cooling_counter + 1
        end if
    end if
    
    if (elements(16)%atomic_number .gt. 0) then 
        ! SI cooling
        n_ion_fs = element_number_densities(16) * element_ion_fractions(16,1)
        cooling_fine_structure_SI = 0.d0
        if (n_ion_fs .gt. MIN_COOL_ION .and. T .lt. 1.1d4) then
            dvdr_eff_fs = 0.d0
            if (rtz_optically_thick_lines) dvdr_eff_fs = fs_dvdr(dvdr_strain, T, 32.d0, L_jeans_lvg)
            cooling_fine_structure_SI = SI_fine_structure(T, n_ion_fs, nH_I, nH_II, &
                                                          ne, nH2, nHe_I, nHe_II, &
                                                          nHe_III, z, &
                                                          dvdr_in=dvdr_eff_fs, T_rad_bg_in=T_rad_bg, W_rad_bg_in=W_rad_bg)
            total_fine_structure = total_fine_structure + cooling_fine_structure_SI
        end if
        ! Save cooling rates
        if (rtz_equilibrium_test > 0) then
            saved_cooling_rates(save_cooling_counter) = cooling_fine_structure_SI * metal_cool_smooth_f2; saved_cooling_rates_names(save_cooling_counter) = 'cool_SI'; save_cooling_counter = save_cooling_counter + 1
        end if
    end if
    
    if (elements(26)%atomic_number .gt. 0) then 
        ! FeI cooling
        n_ion_fs = element_number_densities(26) * element_ion_fractions(26,1)
        cooling_fine_structure_FeI = 0.d0
        if (n_ion_fs .gt. MIN_COOL_ION .and. T .lt. 1.1d4) then 
            dvdr_eff_fs = 0.d0
            if (rtz_optically_thick_lines) dvdr_eff_fs = fs_dvdr(dvdr_strain, T, 56.d0, L_jeans_lvg)
            cooling_fine_structure_FeI = FeI_fine_structure(T, n_ion_fs, nH_I, nH_II, &
                                                            ne, nH2, nHe_I, nHe_II, &
                                                            nHe_III, z, &
                                                            dvdr_in=dvdr_eff_fs, T_rad_bg_in=T_rad_bg, W_rad_bg_in=W_rad_bg)
            total_fine_structure = total_fine_structure + cooling_fine_structure_FeI
        end if 
        ! Save cooling rates
        if (rtz_equilibrium_test > 0) then
            saved_cooling_rates(save_cooling_counter) = cooling_fine_structure_FeI * metal_cool_smooth_f2; saved_cooling_rates_names(save_cooling_counter) = 'cool_FeI'; save_cooling_counter = save_cooling_counter + 1
        end if
        
        ! FeII cooling
        n_ion_fs = element_number_densities(26) * element_ion_fractions(26,2)
        cooling_fine_structure_FeII = 0.d0
        if (n_ion_fs .gt. MIN_COOL_ION .and. T .lt. 1.1d4) then
            dvdr_eff_fs = 0.d0
            if (rtz_optically_thick_lines) dvdr_eff_fs = fs_dvdr(dvdr_strain, T, 56.d0, L_jeans_lvg)
            cooling_fine_structure_FeII = FeII_fine_structure(T, n_ion_fs, nH_I, nH_II, &
                                                            ne, nH2, nHe_I, nHe_II, &
                                                            nHe_III, z, &
                                                            dvdr_in=dvdr_eff_fs, T_rad_bg_in=T_rad_bg, W_rad_bg_in=W_rad_bg)
            total_fine_structure = total_fine_structure + cooling_fine_structure_FeII
        end if  
        ! Save cooling rates
        if (rtz_equilibrium_test > 0) then
            saved_cooling_rates(save_cooling_counter) = cooling_fine_structure_FeII * metal_cool_smooth_f2; saved_cooling_rates_names(save_cooling_counter) = 'cool_FeII'; save_cooling_counter = save_cooling_counter + 1
        end if
    end if   

    ! Smooth the fine structure cooling with temeprature if needed
    total_fine_structure = total_fine_structure * metal_cool_smooth_f2

    ! Dust cooling
#ifndef CALIMA
    dust_rec_cooling_rate = dust_recombination_cooling(T, G0_shd, ne, f_dg, element_number_densities(1))
    ! dust_rec_cooling = dust_recombination_cooling_WD01(T, G0_shd, ne, f_dg, element_number_densities(1))
    dust_coll_cooling_rate =  dust_gas_collisional_cooling(T, G0_shd, xH2*2.d0, aexp, element_number_densities(1), f_dg) 
    
    ! Photoelectric heating --> note factor of 1.7 is because IUV
    photoelectric_heat = photoelectric_heating(T, G0_shd, ne, f_dg, element_number_densities(1))
    ! photoelectric_heat = photoelectric_heating_WD01(T, G0_shd, ne, f_dg, element_number_densities(1))

#else
    call compute_dust_coolrates(dust_helper, G0_shd, T, ne, element_number_densities(:),&
                                element_ion_fractions(:,:),nH2,nCO,dust_rec_cooling_rate,&
                                photoelectric_heat,dust_coll_cooling_rate,h2_formation_dust,dNp)
    if ((.not.dust_pe_heating).and.(.not.pah_pe_heating)) then
        dust_rec_cooling_rate = dust_recombination_cooling(T, G0_shd, ne, f_dg, element_number_densities(1))
        photoelectric_heat = photoelectric_heating(T, G0_shd, ne, f_dg, element_number_densities(1))
    end if
    if (.not.dust_coll_cooling) then
        dust_coll_cooling_rate =  dust_gas_collisional_cooling(T, G0_shd, xH2*2.d0, aexp, element_number_densities(1), f_dg) 
    end if
#endif
    dust_cooling = dust_rec_cooling_rate + dust_coll_cooling_rate
    
    ! Save cooling rates
    if (rtz_equilibrium_test > 0) then
       saved_cooling_rates(save_cooling_counter) = dust_rec_cooling_rate; saved_cooling_rates_names(save_cooling_counter) = 'cool_dust_rec'; save_cooling_counter = save_cooling_counter + 1
       saved_cooling_rates(save_cooling_counter) = dust_coll_cooling_rate; saved_cooling_rates_names(save_cooling_counter) = 'cool_dust_col'; save_cooling_counter = save_cooling_counter + 1
    end if

#ifdef CO
    T_bg_line = 2.725d0 * (1.d0 + z)
    if (rtz_optically_thick_lines) then
       CO_cooling = CO_cooling_lvg(nH, nH2, nH_I, nCO, T, dvdr_strain, T_bg_line, &
                                   T_rad_bg=T_rad_bg, W_rad_bg=W_rad_bg, L_max=L_max_lvg)
    else
       if (T > T_bg_line) then
          CO_cooling = max(CO_cooling_koyama_00(nH, nH2, nH_I, nCO, T) &
                         - CO_cooling_koyama_00(nH, nH2, nH_I, nCO, T_bg_line), 1.d-100)
       else
          CO_cooling = 1.d-100
       end if
    end if
    if (rtz_equilibrium_test > 0) then
       saved_cooling_rates(save_cooling_counter) = CO_cooling; saved_cooling_rates_names(save_cooling_counter) = 'cool_CO'; save_cooling_counter = save_cooling_counter + 1
    end if
#endif

    ! Save cooling rates
    if (rtz_equilibrium_test > 0) then
       saved_cooling_rates(save_cooling_counter) = photoelectric_heat; saved_cooling_rates_names(save_cooling_counter) = 'heat_PE'; save_cooling_counter = save_cooling_counter + 1
    end if

    ! Cosmic ray heating
    if (rtz_include_cosmic_ray_ionization .or. rtz_equilibrium_test > 0) then
       if (reuse) then
          cosmic_ray_heat = t_indep_in%cosmic_ray
       else
          cosmic_ray_heat = cosmic_ray_heating(xe, nH_I, nHe_I, nH2, &
                                               ne, xi_h_cr, &
                                               element_number_densities, &
                                               element_ion_fractions)
          if (present(t_indep_out)) t_indep_out%cosmic_ray = cosmic_ray_heat
       end if
    else
       cosmic_ray_heat = 0.d0
    end if

    ! Save cooling rates
    if (rtz_equilibrium_test > 0) then
       saved_cooling_rates(save_cooling_counter) = cosmic_ray_heat; saved_cooling_rates_names(save_cooling_counter) = 'heat_CR'; save_cooling_counter = save_cooling_counter + 1
    end if

    ! Photoheating from the UV background
    if (rtz_include_HM12_UVB .or. rtz_equilibrium_test > 0) then
       if (reuse) then
          uvb_photoheat = t_indep_in%uvb
       else
          uvb_photoheat = photoheating_UVB(element_number_densities, element_ion_fractions)
          uvb_photoheat = uvb_photoheat * ss_factor ! Account for self-shielding
          if (present(t_indep_out)) t_indep_out%uvb = uvb_photoheat
       end if
    else
       uvb_photoheat = 0.d0
    end if

    ! Save cooling rates
    if (rtz_equilibrium_test > 0) then
       saved_cooling_rates(save_cooling_counter) = uvb_photoheat; saved_cooling_rates_names(save_cooling_counter) = 'heat_UVB'; save_cooling_counter = save_cooling_counter + 1
    end if

    ! Photoheating from the G0 FUV background ONLY (advected FUV metal photoheating
    ! is already counted in local_photoheating(dNp) when rt_advect=.true.).
    if (reuse) then
       uvb_photoheat_G0 = t_indep_in%uvb_G0
    else
       uvb_photoheat_G0 = photoheating_UVB_G0(background_G0 * merge(trans_dust, 1.d0, rtz_equilibrium_test .eq. 3), &
                                              element_number_densities, element_ion_fractions)
       if (present(t_indep_out)) t_indep_out%uvb_G0 = uvb_photoheat_G0
    end if

    ! Save cooling rates
    if (rtz_equilibrium_test > 0) then
       saved_cooling_rates(save_cooling_counter) = uvb_photoheat_G0; saved_cooling_rates_names(save_cooling_counter) = 'heat_G0'; save_cooling_counter = save_cooling_counter + 1
    end if

    ! Heating from H2 formation and destruction
    if (isH2_rtz .or. rtz_equilibrium_test > 0) then
       k_pd_H2 = 0.d0
       if (rtz_include_photoionization) then
          k_pd_H2 = background_G0 / G0_draine * 5.68d-11
          if (rtz_equilibrium_test .eq. 3) k_pd_H2 = k_pd_H2 * f_shd
          if (rt_advect) then
             do ig=1,nGroups
                if (isLW(ig).eq.1) k_pd_H2 = k_pd_H2 + group_csn(ig,1,3) * rt_c_cgs(ilevel) * dNp(ig) * f_shd
             end do
          end if
       end if
       h2_heat = H2_heating_bialy(local_G0*f_shd+background_G0*merge(f_shd, 1d0, rtz_equilibrium_test .eq. 3), k_pd_H2, nH2, nH, T, xH2, xHI, xHII, xe, f_dg, &
                                  xi_h2_cr, h2_formation_dust)
    else
       h2_heat = 0.d0
    end if

    ! Save cooling rates
    if (rtz_equilibrium_test > 0) then
       saved_cooling_rates(save_cooling_counter) = h2_heat; saved_cooling_rates_names(save_cooling_counter) = 'heat_H2'; save_cooling_counter = save_cooling_counter + 1
    end if

    ! Heating and cooling from charge transfer reactions
    if (rtz_include_charge_exchange) then
       charge_transfer_heat_cool = CT_heat_cool(T, element_number_densities, element_ion_fractions)
    else
       charge_transfer_heat_cool = 0.d0
    end if

    ! Save cooling rates
    if (rtz_equilibrium_test > 0) then
       saved_cooling_rates(save_cooling_counter) = charge_transfer_heat_cool; saved_cooling_rates_names(save_cooling_counter) = 'heat_CT'; save_cooling_counter = save_cooling_counter + 1
    end if

    ! Photoheating from the local radiation field
    if (rt_advect) then
       if (reuse) then
          photoheating = t_indep_in%local
       else
          photoheating = local_photoheating(dNp, element_number_densities, element_ion_fractions, ilevel, trans_dust_in=trans_dust)
          if (present(t_indep_out)) t_indep_out%local = photoheating
       end if

       ! Save cooling rates
       if (rtz_equilibrium_test > 0) then
          saved_cooling_rates(save_cooling_counter) = photoheating; saved_cooling_rates_names(save_cooling_counter) = 'heat_PH'; save_cooling_counter = save_cooling_counter + 1
       end if
    end if

    !////////////////////////////////////////////////////
    !//           Calculate Heating & Cooling          //
    !////////////////////////////////////////////////////
    
    !!!!!! Sum all of the cooling rates
    total_cooling = total_primordial_cooling + dust_cooling + high_T_metal_cooling + total_fine_structure 
#ifdef CO
    total_cooling = total_cooling + CO_cooling
#endif

    !!!!!! Sum all of the heating rates
    total_heating = photoelectric_heat + uvb_photoheat_G0

    if (rtz_include_cosmic_ray_ionization) then
       total_heating = total_heating + cosmic_ray_heat
    end if

    if (rtz_include_charge_exchange) then
       total_heating = total_heating + charge_transfer_heat_cool
    end if

    if (rtz_include_HM12_UVB) then 
       total_heating = total_heating + uvb_photoheat
    end if

    if (isH2_rtz) then
       total_heating = total_heating + h2_heat
    end if

    if (rt_advect) then
       total_heating = total_heating + photoheating
    end if

    rate = total_heating - total_cooling

END SUBROUTINE all_cooling

end module rtz_coolrates_module