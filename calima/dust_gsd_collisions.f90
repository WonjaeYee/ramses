!################################################################
! dust_gsd_collisions: the grain-grain collision model of the GSD (NGSD=1) for one chain in one cell: the
! rate coefficients and products of every pair of collision nodes, for the two-moment operator
! (dust_gsd_collide).
!
! Relative velocities (pyCALIMA gsd.velocities.RelativeVelocity, gsd.grain_motion), per node pair:
! - dV^2 = 3 kT / m_red (the Brownian rms) + the turbulent dV^2 of Ormel & Cuzzi (2007, eqs. 16-18, the full
!   closed form) with the exact class boundary y*(St) (their eq. 21d, 60 bisections per node), Epstein
!   stopping times t_s = rho_s a / (rho_gas v_th), driven at v_turb on the scale L;
! - the gas is the cell's: rho_gas, the mean mass per particle mu (v_th = (8 kT / pi mu m_H)^1/2), and the
!   viscosity nu = v_th / (3 n_H) [(1 - x)/sigma_n + x/(x sigma_C + (1 - x) sigma_n)], x = n_e/n_H,
!   sigma_C = pi (e^2/kT)^2 ln Lambda (RAMSES's relvel_ormel2007; the mirror with rho_gas, mu_particle, x_ion);
! - no systematic drift (mu = 0) and neutral grains (no Coulomb factors; process 5 brings the charges).
! The relative velocity is then a Maxwellian of rms dV, and the collisions (pyCALIMA gsd.shattering.
! GrainCollisions, direct evaluation, table_ppd=None) are, with sigma = pi (a_p + a_q)^2 and the mean speed
! v_mean = (8/3 pi)^1/2 dV:
! - shattering: the flux above v_shat, K = sigma v_mean (1 + U^2) e^-U^2 (U = (3/2)^1/2 v_shat / dV), in
!   GSD_NSPEED channels of equal flux, each at its flux-quantile impact speed (the mirror's quantile row at
!   zero drift, gsd_flux_quantile.dat); each grain loses m_ej = phi/(1 + phi) m, phi = E_imp/(m Q*_D),
!   Q*_D = P1/(2 rho) (KT10), keeps m - m_ej, and m_ej goes to fragments dN/da ~ a^-3.3 between the chain's
!   lowest edge and (0.0204 m_ej/m)^(1/3) a;
! - sticking: the flux below the Chokshi et al. (1993) threshold (HY09 eq. 8, F_stick = 10, the reduced
!   modulus E_Y / (2 (1 - nu^2))), K = sigma v_mean [1 - (1 + chi^2) e^-chi^2], chi = (3/2)^1/2 v_coag / dV,
!   into one grain of m_p + m_q;
! - between the thresholds the grains bounce.
! The material constants per chain come from gsd_collisions_Chain_NN.dat (pyCALIMA's HY09 Table 2 records).
! Constants: the mirror's (k_B 1.380649e-16, m_H 1.6735575e-24, e 4.8032047e-10), pi = acos(-1).
!################################################################
module dust_gsd_collisions
    use amr_parameters, only: dp
    use dust_gsd_pieces, only: GSD_NBMAX, gsd_expm1, gsd_log1p, gsd_cbrt
    implicit none
    private

    integer, parameter, public :: GSD_NSPEED = 4                      ! shattering channels (the mirror's n_speed)
    integer, parameter, public :: GSD_NCH = GSD_NSPEED + 1            ! channels per pair: shattering, then sticking
    integer, parameter, public :: GSD_NPAIR_MAX = (2*GSD_NBMAX) * (2*GSD_NBMAX + 1) / 2
    real(dp), parameter :: KB = 1.380649d-16, MH = 1.6735575d-24, E_STATC = 4.8032047d-10
    real(dp), parameter :: SIGMA_N = 2d-15, COULOMB_LOG = 20d0, DV_MIN = 1d-10, F_STICK = 10d0
    real(dp), parameter :: FRAG_MAX = 0.0204d0                        ! a_f,max^3 = 0.0204 (m_ej/m) a^3

    ! A chain's material (HY09 Table 2; the mirror's shattering.ShatterMaterial at the chain's density)
    type, public :: gsd_material_t
        character(len=32) :: name = ''
        real(dp) :: rho = 0d0, c0 = 0d0, s = 0d0, v_shat = 0d0, P1 = 0d0, P_v = 0d0, gamma = 0d0
        real(dp) :: E_young = 0d0, nu = 0d0
    end type gsd_material_t

    ! The cell's gas: T [K], n_H [cm^-3], v_turb [cm/s], L [cm], rho_gas [g cm^-3], mu (per particle),
    ! x_ion = n_e/n_H (clipped to [0, 1])
    type, public :: gsd_gas_t
        real(dp) :: T = 0d0, n_H = 0d0, v_turb = 0d0, L = 0d0, rho_gas = 0d0, mu = 0d0, x_ion = 0d0
    end type gsd_gas_t

    ! the quantile row: u(z) on n_z points of z = ln y in [z_min, z_max], y clipped to [e^z_min, y_max]
    integer :: q_n = 0
    real(dp) :: q_zmin = 0d0, q_zmax = 0d0, q_ymax = 0d0
    real(dp), allocatable :: q_u(:)

    ! the current chain and cell (gsd_coll_set), the current nodes (gsd_coll_nodes) and the pairs' alpha
    type(gsd_material_t) :: mat
    logical :: do_shat = .false., do_coag = .false., turb = .false.
    real(dp) :: a_frag = 0d0, Q_D = 0d0, T_g = 0d0, tau_L = 0d0, tau_eta = 0d0, rho_g = 0d0, v_th = 0d0, v_g = 0d0
    integer :: np_cur = 0
    real(dp), dimension(1:2*GSD_NBMAX) :: na, nm, nSt, nSs, nys, na56
    logical :: need_vc = .false.          ! the test mode's fields: the full coagulation threshold
    real(dp), dimension(1:GSD_NPAIR_MAX) :: pair_alpha
    ! per cell (gsd_coll_set): pi, the mean-speed factor, the material's factors of the Chokshi threshold, |v_shat|;
    ! per quantile row: e^z_min and the channels' log(1 - (k - 1/2)/n); per pair: the flux above the threshold
    real(dp) :: pi_c = 0d0, msn_c = 0d0, g56_c = 0d0, e13_c = 0d0, srho_c = 0d0, vsh_c = 0d0, q_ymin = 0d0
    real(dp), dimension(1:GSD_NSPEED) :: lks_c = 0d0
    integer :: lc_ip = -1
    real(dp) :: lc_val = 0d0
    logical :: mat_set = .false.
    real(dp) :: m_gam = 0d0, m_E = 0d0, m_nu = 0d0, m_rho = 0d0, m_vsh = 0d0

    public :: gsd_quantile_set, gsd_flux_quantile, gsd_coll_set, gsd_coll_nodes, gsd_coll_rates, &
        & gsd_coll_products, gsd_coll_fields, gsd_coll_ystar

contains

    !------------------------------------------------------------
    ! The quantile row (gsd_flux_quantile.dat, the mirror's velocities._QuantileTable at s = 0):
    ! in: n points u(1:n) on z in [zmin, zmax], ymax
    !------------------------------------------------------------
    subroutine gsd_quantile_set(n, zmin, zmax, ymax, u)
        integer, intent(in) :: n
        real(dp), intent(in) :: zmin, zmax, ymax
        real(dp), dimension(1:n), intent(in) :: u
        if (allocated(q_u)) deallocate(q_u)
        allocate(q_u(0:n-1))
        q_u(0:n-1) = u(1:n)
        q_n = n; q_zmin = zmin; q_zmax = zmax; q_ymax = ymax
        q_ymin = exp(q_zmin)
    end subroutine gsd_quantile_set

    ! the normalised speed above which a fraction e^-y of the collision flux lies, at zero drift (the
    ! mirror's flux_quantile / _bilinear at s = 0)
    real(dp) function gsd_flux_quantile(y)
        real(dp), intent(in) :: y
        real(dp) :: zk, fz, tz
        integer :: j
        zk = log(min(max(y, q_ymin), q_ymax))
        fz = min(max((zk - q_zmin) / (q_zmax - q_zmin) * dble(q_n - 1), 0d0), dble(q_n - 1) - 1d-9)
        j = int(fz)
        tz = fz - dble(j)
        gsd_flux_quantile = (1d0 - tz) * q_u(j) + tz * q_u(j+1)
    end function gsd_flux_quantile

    !------------------------------------------------------------
    ! The chain and the cell for the next collision terms.
    ! in: the chain's material m, shat/coag (the processes on), afrag (the smallest fragment radius [cm],
    !     the chain's lowest edge), g (the cell's gas)
    !------------------------------------------------------------
    subroutine gsd_coll_set(m, shat, coag, afrag, g)
        type(gsd_material_t), intent(in) :: m
        logical, intent(in) :: shat, coag
        real(dp), intent(in) :: afrag
        type(gsd_gas_t), intent(in) :: g
        real(dp) :: pi, nu, x, sigma_C
        integer :: it
        pi = acos(-1d0)
        mat = m
        do_shat = shat; do_coag = coag
        if (.not. (mat_set .and. mat%gamma == m_gam .and. mat%E_young == m_E .and. mat%nu == m_nu .and. &
                & mat%rho == m_rho .and. mat%v_shat == m_vsh)) then
            ! the material's constants (the same chain's material on every call: computed when it changes)
            pi_c = pi
            msn_c = sqrt(8d0 / (3d0 * pi)) * sqrt(1.5d0)
            g56_c = mat%gamma**(5d0 / 6d0)
            e13_c = (mat%E_young / (2d0 * (1d0 - mat%nu**2)))**(1d0 / 3d0)
            srho_c = sqrt(mat%rho)
            vsh_c = sqrt(max(mat%v_shat**2 + 0d0, 0d0))
            do it = 1, GSD_NSPEED
                lks_c(it) = gsd_log1p(-((dble(it - 1) + 0.5d0) / dble(GSD_NSPEED)))
            end do
            m_gam = mat%gamma; m_E = mat%E_young; m_nu = mat%nu; m_rho = mat%rho; m_vsh = mat%v_shat
            mat_set = .true.
        end if
        lc_ip = -1
        a_frag = afrag
        Q_D = mat%P1 / (2d0 * mat%rho)
        T_g = g%T
        rho_g = g%rho_gas
        v_th = sqrt(8d0 * KB * g%T / (pi * g%mu * MH))
        v_g = g%v_turb
        turb = g%v_turb > 0d0 .and. g%L > 0d0
        if (turb) then
            tau_L = g%L / g%v_turb
            x = min(max(g%x_ion, 0d0), 1d0)
            sigma_C = pi * (E_STATC**2 / (KB * g%T))**2 * COULOMB_LOG
            nu = v_th / (3d0 * g%n_H) * ((1d0 - x) / SIGMA_N + x / (x * sigma_C + (1d0 - x) * SIGMA_N))
            tau_eta = tau_L / sqrt(max(g%v_turb * g%L / nu, 1d0))
        end if
    end subroutine gsd_coll_set

    ! y* = t*/t_s of Ormel & Cuzzi's eq. 21d for St = t_s/tau_L (the mirror's ormel_cuzzi_y_star)
    ! (the root of g(y) = 2/3 y (y - 1)^2 - 1/(1 + y) + St/(1 + St) on [0, 1.6], increasing there with g' >= 0.12:
    ! Newton steps kept inside the bracket, bisecting when a step leaves it; 1.6 when g(1.6) <= 0, St -> 0. The
    ! mirror bisects 60 times, so the two agree to round-off)
    real(dp) function gsd_coll_ystar(St)
        real(dp), intent(in) :: St
        real(dp) :: rhs, lo, hi, y, g, dg, yn
        integer :: it
        rhs = -St / (1d0 + St)
        lo = 0d0; hi = 1.6d0
        if (2d0 / 3d0 * hi * (hi - 1d0)**2 - 1d0 / (1d0 + hi) - rhs <= 0d0) then
            gsd_coll_ystar = hi
            return
        end if
        y = 0.8d0
        do it = 1, 60
            g = 2d0 / 3d0 * y * (y - 1d0)**2 - 1d0 / (1d0 + y) - rhs
            if (g < 0d0) then
                lo = y
            else
                hi = y
            end if
            dg = 2d0 / 3d0 * (y - 1d0) * (3d0 * y - 1d0) + 1d0 / (1d0 + y)**2
            yn = y - g / dg
            if (.not. (yn > lo .and. yn < hi)) yn = 0.5d0 * (lo + hi)
            if (abs(yn - y) <= 2d-16 * y .or. hi - lo <= 2d-16 * hi) then
                y = yn
                exit
            end if
            y = yn
        end do
        gsd_coll_ystar = y
    end function gsd_coll_ystar

    !------------------------------------------------------------
    ! The nodes of the next terms: np nodes of radii a(1:np) [cm] and masses m(1:np) [g]
    !------------------------------------------------------------
    subroutine gsd_coll_nodes(np, a, m)
        integer, intent(in) :: np
        real(dp), dimension(:), intent(in) :: a, m
        integer :: p
        real(dp) :: t_s
        np_cur = np
        na(1:np) = a(1:np); nm(1:np) = m(1:np)
        lc_ip = -1
        if (do_coag) then
            do p = 1, np
                na56(p) = sqrt(a(p)) * gsd_cbrt(a(p))
            end do
        end if
        if (.not. turb) return
        do p = 1, np
            t_s = mat%rho * a(p) / (rho_g * v_th)
            nSt(p) = t_s / tau_L
            nys(p) = gsd_coll_ystar(nSt(p))
            if (nSt(p) >= 1d0) then
                nSs(p) = 1d0
            else
                nSs(p) = nys(p) * nSt(p)
            end if
        end do
    end subroutine gsd_coll_nodes

    !------------------------------------------------------------
    ! The rate coefficients K(1:GSD_NCH) [cm^3 s^-1] of nodes p and q: GSD_NSPEED shattering channels, then
    ! sticking (0 where a process is off). ip: the pair's slot, which keeps its alpha for gsd_coll_products.
    ! nch <- GSD_NCH. With dv, also dV, v_mean, K_shat, v_coag, K_stick (gsd_coll_fields, the test mode).
    !------------------------------------------------------------
    subroutine gsd_coll_rates(p, q, ip, nch, K)
        integer, intent(in) :: p, q, ip
        integer, intent(out) :: nch
        real(dp), dimension(:), intent(out) :: K
        real(dp) :: dV, v_mean, K_shat, v_c, K_stick
        call pair_rates(p, q, ip, dV, v_mean, K_shat, v_c, K_stick)
        nch = GSD_NCH
        K(1:GSD_NSPEED) = K_shat / dble(GSD_NSPEED)
        K(GSD_NCH) = K_stick
    end subroutine gsd_coll_rates

    ! the pair's fields, as the mirror's _pair_fields (test mode): dV, v_mean, K_shat, v_imp(1:GSD_NSPEED),
    ! v_coag, K_stick
    subroutine gsd_coll_fields(p, q, dV, v_mean, K_shat, v_imp, v_c, K_stick)
        integer, intent(in) :: p, q
        real(dp), intent(out) :: dV, v_mean, K_shat, v_c, K_stick
        real(dp), dimension(:), intent(out) :: v_imp
        integer :: k
        need_vc = .true.
        call pair_rates(p, q, 1, dV, v_mean, K_shat, v_c, K_stick)
        need_vc = .false.
        do k = 1, GSD_NSPEED
            v_imp(k) = impact_speed(pair_alpha(1), log_flux_above(pair_alpha(1)), k)
        end do
    end subroutine gsd_coll_fields

    subroutine pair_rates(p, q, ip, dV, v_mean, K_shat, v_c, K_stick)
        integer, intent(in) :: p, q, ip
        real(dp), intent(out) :: dV, v_mean, K_shat, v_c, K_stick
        real(dp) :: pi, ap, aq, mp, mq, sig, dV2, br, alpha, u, f, chi, R12, msn, vlb
        pi = pi_c
        msn = msn_c
        ap = na(p); aq = na(q); mp = nm(p); mq = nm(q)
        sig = pi * (ap + aq)**2
        br = sqrt(3d0 * KB * T_g * (mp + mq) / (mp * mq))
        dV2 = br**2
        if (turb) dV2 = dV2 + turbulent_dv(p, q)**2
        dV = sqrt(dV2)
        alpha = sqrt(1.5d0) / max(dV, DV_MIN)
        pair_alpha(ip) = alpha
        v_mean = msn / alpha
        K_shat = 0d0; K_stick = 0d0; v_c = 0d0
        if (do_shat) then
            u = max(alpha * mat%v_shat, 0d0)
            ! above u^2 = 760, u^2 - ln(1 + u^2) > 753: exp underflows to 0 exactly
            f = 0d0
            if (u**2 <= 760d0) f = exp(gsd_log1p(u**2) - u**2)
            K_shat = sig * v_mean * f
        end if
        if (do_coag .and. .not. need_vc) then
            ! v_c >= 2.14 F_stick (1/2) gamma^5/6 / (E^1/3 min(a)^5/6 rho^1/2): if even that bound saturates the
            ! factor (chi^2 > 45), it is 1, as with the full threshold
            vlb = 2.14d0 * F_STICK * 0.5d0 * g56_c / (e13_c * min(na56(p), na56(q)) * srho_c)
            if ((alpha * vlb)**2 > 45d0 * (1d0 + 1d-12)) then
                K_stick = sig * v_mean * 1d0
                return
            end if
        end if
        if (do_coag) then
            R12 = ap * aq / (ap + aq)
            v_c = 2.14d0 * F_STICK * sqrt((ap**3 + aq**3) / (ap + aq)**3) * g56_c &
                & / (e13_c * R12**(5d0 / 6d0) * srho_c)
            chi = max(alpha * v_c, 0d0)
            ! above chi^2 = 45, chi^2 - ln(1 + chi^2) > 41 and expm1 is -1 exactly
            f = 1d0
            if (chi**2 <= 45d0) f = -gsd_expm1(gsd_log1p(chi**2) - chi**2)
            K_stick = sig * v_mean * f
        end if
    end subroutine pair_rates

    ! Ormel & Cuzzi's turbulent dV of nodes p and q (the mirror's ormel_cuzzi_dv, full form, exact y*)
    real(dp) function turbulent_dv(p, q)
        integer, intent(in) :: p, q
        real(dp) :: Se, St1, St2, S12, dI, dII
        Se = tau_eta / tau_L
        St1 = nSt(p); St2 = nSt(q)
        S12 = min(max(max(nSs(p), nSs(q)), Se), 1d0)
        if (St1 + St2 > 0d0) then
            dI = (St1 - St2) / (St1 + St2) * (cls1(St1) - cls1(St2))
        else
            dI = 0d0
        end if
        dII = cls2(St1) + cls2(St2)
        turbulent_dv = sqrt(1.5d0 * v_g**2 * max(dI + dII, 0d0))
    contains
        real(dp) function cls1(S)
            real(dp), intent(in) :: S
            cls1 = S**2 / (S12 + S) - S**2 / (1d0 + S)
        end function cls1
        real(dp) function cls2(S)
            real(dp), intent(in) :: S
            cls2 = S12 - Se + S**2 / (S + S12) - S**2 / (S + Se)
        end function cls2
    end function turbulent_dv

    ! the impact speed [cm/s] of shattering channel k of a pair with alpha = (3/2)^1/2 / dV: the flux quantile
    ! C(u) = C(U) (1 - (k - 1/2)/GSD_NSPEED) above U = alpha v_shat; lc = ln C(U) (log_flux_above, shared by the
    ! pair's channels)
    real(dp) function log_flux_above(alpha)
        real(dp), intent(in) :: alpha
        real(dp) :: Ua
        Ua = alpha * vsh_c
        Ua = max(Ua, 0d0)
        log_flux_above = gsd_log1p(Ua**2) - Ua**2
    end function log_flux_above

    real(dp) function impact_speed(alpha, lc, k)
        real(dp), intent(in) :: alpha, lc
        integer, intent(in) :: k
        real(dp) :: y, v_q
        y = -(lc + lks_c(k))
        v_q = gsd_flux_quantile(y) / alpha
        impact_speed = sqrt(max(v_q**2 - 0d0, mat%v_shat**2))
    end function impact_speed

    !------------------------------------------------------------
    ! The products of one collision of nodes p and q in channel c (pair slot ip): for grain p (1) and q (2),
    ! the remnant mass rem [g] (the merged grain for sticking, in rem(1)), the fragments' mass frag [g] and
    ! their radius range [alo, ahi] [cm]
    !------------------------------------------------------------
    subroutine gsd_coll_products(p, q, ip, c, rem, frag, ahi, alo)
        integer, intent(in) :: p, q, ip, c
        real(dp), dimension(2), intent(out) :: rem, frag, ahi, alo
        real(dp) :: v
        rem = 0d0; frag = 0d0; ahi = 1d0; alo = 1d0
        if (c == GSD_NCH) then
            rem(1) = nm(p) + nm(q)
            return
        end if
        if (ip /= lc_ip) then
            lc_val = log_flux_above(pair_alpha(ip))
            lc_ip = ip
        end if
        v = impact_speed(pair_alpha(ip), lc_val, c)
        call shatter(na(p), nm(p), nm(q), v, rem(1), frag(1), ahi(1))
        call shatter(na(q), nm(q), nm(p), v, rem(2), frag(2), ahi(2))
        alo = a_frag
    end subroutine gsd_coll_products

    ! grain a1 (mass m1) hit by m2 at v: the remnant, the ejected mass (KT10) and the largest fragment radius
    ! (the mirror's _shatter_products / ejected_mass)
    subroutine shatter(a1, m1, m2, v, r, e, h)
        real(dp), intent(in) :: a1, m1, m2, v
        real(dp), intent(out) :: r, e, h
        real(dp) :: Ei, phi, f
        Ei = 0.5d0 * m1 * m2 / (m1 + m2) * v**2
        phi = Ei / (m1 * Q_D)
        e = phi / (1d0 + phi) * m1
        f = min(max(e / m1, 0d0), 1d0)
        h = gsd_cbrt(FRAG_MAX * f) * a1
        r = m1 - e
    end subroutine shatter

end module dust_gsd_collisions
