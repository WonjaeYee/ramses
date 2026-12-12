!################################################################
! dust_gsd_pieces: the in-bin pieces of the GSD's cell operators (NGSD=1).
!
! A chain is a run of bins contiguous in grain mass, of one bulk density (a dust chemtype's bins;
! dust_gsd_update builds them). Given every bin's number N [cm^-3] and mass M [g cm^-3], the closure
! rebuilds each bin's number distribution as up to GSD_KP pieces: power laws dN/du = A u^lam on
! [u1, u2] (u = a/a_L, a_L the bin's lower edge) or spikes (all of a piece's number at u1 = u2). The
! pieces of a bin carry exactly its N and M, so every integral over the profile (the remap, the sinks)
! is exact and realisable.
!
! Closures (gsd_closure, namelist; chosen once at init, gsd_pieces_select):
! - 'ea' (default): edge-aware. A bin whose neighbour in the chain is empty (its mean dN/da below
!   GSD_EPS times the bin's; the chain's ends count as empty) is a front: a truncated power law with the
!   neighbour's exponent, on [1, u_c] or [u_c, u_R], blended with the PL2M base by the front weight.
! - 'pl2m': one power law over the bin, its exponent fixed by M/N (EA's base).
! The exponent comes from the exact solve of the mean mass (to the mirror's exits, |f| < 1e-15 r or
! |dbeta| < 1e-10), not from the drift's beta table (dust_gsd_closure): the mirror's cell operators solve
! it exactly.
!
! Mirror: pyCALIMA gsd.closures (pieces, _ea_nb, _solve_cut, _ip, _mom, _amplitudes) and gsd.pl2m
! (BinProfile; _kernels.solve_beta). The arithmetic follows the mirror's operation by operation; pi is
! acos(-1), not constants.f90's 8-digit value. The two root solves (solve_beta, solve_cut) reach the
! mirror's exits by safeguarded Newton steps where the mirror iterates Illinois (2026-11-29, the cost of
! process 4): the roots agree to those exits, not bit for bit.
!
! gsd_nodes queries the same pieces for the collision operator (dust_gsd_collide): two nodes per bin, each
! with half the bin's number, the lower at the mean mass of the lower half (the mirror's collisions.bin_nodes,
! rule 'median').
!################################################################
module dust_gsd_pieces
    use amr_parameters, only: dp
    use hydro_parameters, only: ndust
    use, intrinsic :: iso_c_binding, only: c_double
    implicit none
    private

    integer, parameter, public :: GSD_KP = 4                     ! pieces per bin: base, right front, left front, spike
    integer, parameter, public :: GSD_NBMAX = max(ndust, 64)     ! bins per chain (the test mode's chains too)
    integer, parameter, public :: GSD_CLOSURE_EA = 1, GSD_CLOSURE_PL2M = 2
    real(dp), parameter :: GSD_EPS = 1d-6                        ! ea: front threshold
    real(dp), parameter :: GSD_LAM_FRONT = 0d0                   ! ea: front exponent next to a front
    real(dp), parameter :: GSD_NARROW = 1d-7                     ! truncated supports narrower than this: spikes
    real(dp), parameter :: GSD_BETA_MAX = 150d0, GSD_LN_POWER_MAX = 300d0
    real(dp), parameter, public :: GSD_ALPHA_FRAG0 = 3.3d0       ! the fragments' slope of the chain's constants
    integer, parameter :: GSD_BETA_NITER = 56

    ! A chain: nb bins with mass edges m_e(0:nb) [g] (bin i is [m_e(i-1), m_e(i)]), radii a_e [cm], the
    ! bins' mass ratios eta (one value on a uniform grid, as the mirror's MassGrid.etas), u_R = eta^(1/3),
    ! the radius widths da, and mfac = 4/3 pi rho
    type, public :: gsd_chain_t
        integer :: nb = 0
        real(dp) :: rho = 0d0, mfac = 0d0
        real(dp), dimension(0:GSD_NBMAX) :: m_e = 0d0, a_e = 0d0
        real(dp), dimension(1:GSD_NBMAX) :: eta = 1d0, uR = 1d0, da = 0d0
        ! the PL2M profile's per-bin constants: ln eta, the exponent cap bm and its mean mass ratios r(-bm), r(bm)
        real(dp), dimension(1:GSD_NBMAX) :: le = 0d0, bm = 0d0, r_lo = 1d0, r_hi = 1d0
        ! the full-bin <u^3> of EA's flat front (exponent GSD_LAM_FRONT): the bound of a front's mean mass
        real(dp), dimension(1:GSD_NBMAX) :: mom0 = 1d0
        ! the collision operator's per-chain constants: the edges' powers a^(4 - alpha), a^(1 - alpha) for the
        ! fragments' slope GSD_ALPHA_FRAG0, and the log grids (ln e(0), 1/ln(e(1)/e(0))) of the mass and radius edges
        real(dp), dimension(0:GSD_NBMAX) :: GM0 = 0d0, GN0 = 0d0
        real(dp), dimension(2) :: geo_m = 0d0, geo_a = 0d0
    end type gsd_chain_t

    ! The pieces of every bin of a chain: piece k of bin i is dN/du = A u^lam on [u1, u2] with number n,
    ! or, if sp, all of n at u1. Unused pieces have n = 0.
    type, public :: gsd_pieces_t
        real(dp), dimension(1:GSD_KP,1:GSD_NBMAX) :: n, A, lam, u1, u2
        logical, dimension(1:GSD_KP,1:GSD_NBMAX) :: sp
    end type gsd_pieces_t

    integer, public :: gsd_closure_id = GSD_CLOSURE_EA
    ! within one collide call (gsd_beta_warm, set by dust_gsd_collide): each bin's last exponent starts its next solve,
    ! the stage-2 state being close to stage 1's; reset per call, so results do not depend on the cells' order
    logical, public :: gsd_beta_warm = .false.
    logical, dimension(1:GSD_NBMAX) :: beta_have = .false.
    real(dp), dimension(1:GSD_NBMAX) :: beta_last = 0d0

    interface
        real(c_double) function expm1(x) bind(c, name='expm1')
            import :: c_double
            real(c_double), value :: x
        end function expm1
        real(c_double) function log1p(x) bind(c, name='log1p')
            import :: c_double
            real(c_double), value :: x
        end function log1p
        real(c_double) function cbrt(x) bind(c, name='cbrt')
            import :: c_double
            real(c_double), value :: x
        end function cbrt
    end interface

    public :: gsd_area_nodes
    public :: gsd_chain_set, gsd_pieces_select, gsd_pieces, gsd_nodes, gsd_ip, gsd_mom, gsd_cubic_p, gsd_np_interp, &
        & gsd_beta_reset, gsd_cbrt, &
        & gsd_expm1, gsd_log1p

contains

    !------------------------------------------------------------
    ! The closure from its name (namelist gsd_closure): 'ea' or 'pl2m'; ok false otherwise.
    !------------------------------------------------------------
    subroutine gsd_pieces_select(name, ok)
        character(len=*), intent(in) :: name
        logical, intent(out) :: ok
        ok = .true.
        select case (trim(name))
        case ('ea')
            gsd_closure_id = GSD_CLOSURE_EA
        case ('pl2m')
            gsd_closure_id = GSD_CLOSURE_PL2M
        case default
            ok = .false.
        end select
    end subroutine gsd_pieces_select

    !------------------------------------------------------------
    ! ch <- the chain of nb bins with mass edges m_e(0:nb) [g] and bulk density rho [g cm^-3]
    !------------------------------------------------------------
    subroutine gsd_chain_set(ch, nb, m_e, rho)
        type(gsd_chain_t), intent(out) :: ch
        integer, intent(in) :: nb
        real(dp), dimension(0:nb), intent(in) :: m_e
        real(dp), intent(in) :: rho
        real(dp) :: pi, r1
        integer :: i
        logical :: uniform
        pi = acos(-1d0)
        ch%nb = nb
        ch%rho = rho
        ch%mfac = 4d0 / 3d0 * pi * rho
        ch%m_e(0:nb) = m_e
        do i = 0, nb
            ch%a_e(i) = (3d0 * m_e(i) / (4d0 * pi * rho))**(1d0/3d0)
        end do
        r1 = m_e(1) / m_e(0)
        uniform = .true.
        do i = 1, nb
            if (abs(m_e(i) / m_e(i-1) - r1) > 1d-9 * abs(r1)) uniform = .false.
        end do
        do i = 1, nb
            if (uniform) then
                ch%eta(i) = r1
            else
                ch%eta(i) = m_e(i) / m_e(i-1)
            end if
            ch%uR(i) = ch%eta(i)**(1d0/3d0)
            ch%da(i) = ch%a_e(i) - ch%a_e(i-1)
            ch%le(i) = log(ch%eta(i))
            ch%bm(i) = min(GSD_BETA_MAX, GSD_LN_POWER_MAX / ch%le(i))
            ch%r_lo(i) = mean_ratio(-ch%bm(i), ch%le(i))
            ch%r_hi(i) = mean_ratio(ch%bm(i), ch%le(i))
            ch%mom0(i) = gsd_mom(GSD_LAM_FRONT, 1d0, ch%uR(i), 3d0)
        end do
        do i = 0, nb
            ch%GM0(i) = ch%a_e(i)**(4d0 - GSD_ALPHA_FRAG0)
            ch%GN0(i) = ch%a_e(i)**(1d0 - GSD_ALPHA_FRAG0)
        end do
        ch%geo_m(1) = log(ch%m_e(0)); ch%geo_m(2) = 1d0 / log(ch%m_e(1) / ch%m_e(0))
        ch%geo_a(1) = log(ch%a_e(0)); ch%geo_a(2) = 1d0 / log(ch%a_e(1) / ch%a_e(0))
    end subroutine gsd_chain_set

    !------------------------------------------------------------
    ! P <- the pieces of the chain's bins (N(1:nb) [cm^-3], M(1:nb) [g cm^-3]) under the run's closure
    !------------------------------------------------------------
    subroutine gsd_pieces(ch, N, M, P)
        type(gsd_chain_t), intent(in) :: ch
        real(dp), dimension(:), intent(in) :: N, M
        type(gsd_pieces_t), intent(out) :: P
        real(dp), dimension(1:GSD_NBMAX) :: ratio, u_delta, r
        logical, dimension(1:GSD_NBMAX) :: delta_b
        real(dp) :: lamc, pw
        integer :: i, k, nb

        nb = ch%nb
        call pl2m_state(ch, N, M, ratio, delta_b, u_delta)
        P%n(:,1:nb) = 0d0; P%A(:,1:nb) = 0d0; P%lam(:,1:nb) = 0d0
        P%u1(:,1:nb) = 1d0; P%u2(:,1:nb) = 1d0; P%sp(:,1:nb) = .false.
        if (gsd_closure_id == GSD_CLOSURE_PL2M) then
            ! the mirror's _from_profile: the profile's own amplitude (empty bins: no piece, no exponent)
            do i = 1, nb
                if (.not. N(i) > 0d0) cycle
                P%n(1,i) = N(i)
                P%sp(1,i) = delta_b(i)
                if (delta_b(i)) then
                    P%lam(1,i) = pl2m_lam(ch, i, ratio(i))
                    P%u1(1,i) = u_delta(i); P%u2(1,i) = u_delta(i)
                else
                    lamc = pl2m_lam(ch, i, ratio(i))
                    P%lam(1,i) = lamc
                    P%u2(1,i) = ch%uR(i)
                    pw = lamc + 1d0
                    if (abs(lamc + 1d0) < 1d-12) then
                        P%A(1,i) = N(i) / log(ch%uR(i))
                    else
                        P%A(1,i) = N(i) / ((ch%uR(i)**pw - 1d0**pw) / pw)
                    end if
                end if
            end do
            return
        end if
        ! ea: the in-bin state clipped into the bin (the mirror's _state)
        do i = 1, nb
            if (N(i) > 0d0) then
                r(i) = M(i) / N(i) / ch%m_e(i-1)
            else
                r(i) = 0.5d0 * (1d0 + ch%eta(i))
            end if
            r(i) = min(max(r(i), 1d0), ch%eta(i))
        end do
        call ea_pieces(ch, N, r, ratio, delta_b, u_delta, P)
        do i = 1, nb
            do k = 1, GSD_KP
                if (P%n(k,i) /= 0d0 .and. .not. P%sp(k,i)) P%A(k,i) = P%n(k,i) / gsd_ip(P%lam(k,i), P%u1(k,i), P%u2(k,i))
            end do
        end do
    end subroutine gsd_pieces

    !------------------------------------------------------------
    ! The two collision nodes of every bin of a chain (the mirror's collisions.bin_nodes, rule 'median'):
    ! each holds half the bin's number; the lower sits at the mean mass of the lower half of the grains, the
    ! upper takes the rest of the mass exactly. wid are the mass widths of the nodes' intervals [m_L, m_med]
    ! and [m_med, m_R] (0 for spikes), which spread the products of their collisions. Empty bins: weight 0,
    ! masses at the bin's geometric centre.
    ! PL2M: bin_nodes' own closed form on the profile. EA (closures._nodes_nb): the median from the pieces,
    ! in closed form for one power-law piece (_quantile_one), else by bisection of the cumulative number
    ! (_mass_of_lowest), stopped once it can no longer move (the mirror's 80 bisections give the same bits).
    ! in:  ch, N(1:nb) [cm^-3], M(1:nb) [g cm^-3], P (gsd_pieces of the same N, M)
    ! out: mnod(1:2,1:nb) [g], wnod(1:2,1:nb) [cm^-3], wid(1:2,1:nb) [g]
    !------------------------------------------------------------
    subroutine gsd_nodes(ch, N, M, P, mnod, wnod, wid)
        type(gsd_chain_t), intent(in) :: ch
        real(dp), dimension(:), intent(in) :: N, M
        type(gsd_pieces_t), intent(in) :: P
        real(dp), dimension(:,:), intent(out) :: mnod, wnod, wid
        real(dp) :: mL, mR, mc, mbar, lam, p1, uR, u_med, lo, m_med, us, mlow, x1, tsplit
        integer :: i, j, active, single
        logical :: allspike
        do i = 1, ch%nb
            mL = ch%m_e(i-1); mR = ch%m_e(i)
            mc = sqrt(mL * mR)
            mnod(1:2,i) = mc; wnod(1:2,i) = 0d0; wid(1:2,i) = 0d0
            if (.not. N(i) > 0d0) cycle
            if (gsd_closure_id == GSD_CLOSURE_PL2M) then
                wnod(1:2,i) = 0.5d0 * N(i)
                if (P%sp(1,i)) then
                    mnod(1:2,i) = mL * P%u1(1,i)**3
                    cycle
                end if
                lam = P%lam(1,i); uR = ch%uR(i); p1 = lam + 1d0
                if (abs(p1) < 1d-12) then
                    u_med = sqrt(uR)
                else
                    u_med = (0.5d0 * (1d0 + uR**p1))**(1d0 / p1)
                end if
                lo = int_pow(lam + 3d0, u_med) / int_pow(lam, u_med)
                mnod(1,i) = mL * lo
                mnod(2,i) = 2d0 * M(i) / N(i) - mnod(1,i)
                m_med = mL * u_med**3
                wid(1,i) = m_med - mL; wid(2,i) = mR - m_med
                cycle
            end if
            mbar = M(i) / N(i)
            if (N(i) < 1d-300) then
                mnod(1:2,i) = min(max(mbar, mL), mR)
                wnod(1:2,i) = 0.5d0 * N(i)
                cycle
            end if
            allspike = .true.; active = 0; single = -1
            do j = 1, GSD_KP
                if (P%n(j,i) /= 0d0) then
                    active = active + 1
                    single = j
                    if (.not. P%sp(j,i)) allspike = .false.
                end if
            end do
            if (active /= 1) then
                single = -1
            else if (P%sp(single,i)) then
                single = -1
            end if
            wnod(1:2,i) = 0.5d0 * N(i)
            tsplit = 0.5d0 * N(i)
            if (allspike) then
                mnod(1:2,i) = mbar
                cycle
            end if
            call lowest(P, i, ch%uR(i), tsplit, single, us, mlow)
            x1 = min(max(mL * mlow / tsplit, mL), mR)
            mnod(1,i) = x1
            mnod(2,i) = min(max(2d0 * mbar - x1, mL), mR)
            if (.not. (wnod(1,i) > 0d0 .and. wnod(2,i) > 0d0)) cycle
            m_med = mL * us**3
            wid(1,i) = m_med - mL
            wid(2,i) = mR - m_med
        end do
    contains
        ! the mirror's pl2m.int_pow from 1 to u (lam = -1 handled)
        real(dp) function int_pow(lm, u)
            real(dp), intent(in) :: lm, u
            real(dp) :: pp
            pp = lm + 1d0
            if (abs(lm + 1d0) < 1d-12) then
                int_pow = log(u / 1d0)
            else
                int_pow = (u**pp - 1d0**pp) / pp
            end if
        end function int_pow
    end subroutine gsd_nodes

    ! (u*, mass/m_L of the t lowest grains of bin i): closed form for one power-law piece, else bisection on
    ! the cumulative number (the mirror's _lowest, _quantile_one, _mass_of_lowest)
    subroutine lowest(P, i, uR, t, single, us, mlow)
        type(gsd_pieces_t), intent(in) :: P
        integer, intent(in) :: i, single
        real(dp), intent(in) :: uR, t
        real(dp), intent(out) :: us, mlow
        real(dp) :: f, L, pp, lo, hi, mid, c, mm, ulo, uhi, lo0, hi0
        integer :: it
        if (single >= 1) then
            f = min(max(t / P%n(single,i), 0d0), 1d0)
            if (f <= 0d0) then
                us = P%u1(single,i); mlow = 0d0
                return
            end if
            if (P%lam(single,i) == 0d0) then
                ! a flat piece's quantile is linear
                us = P%u1(single,i) + f * (P%u2(single,i) - P%u1(single,i))
                us = min(max(us, P%u1(single,i)), P%u2(single,i))
                mlow = t * gsd_mom(0d0, P%u1(single,i), us, 3d0)
                return
            end if
            L = log(P%u2(single,i) / P%u1(single,i))
            pp = P%lam(single,i) + 1d0
            if (abs(pp * L) < 1d-12) then
                us = P%u1(single,i) * exp(f * L)
            else
                us = P%u1(single,i) * exp(log1p(f * expm1(pp * L)) / pp)
            end if
            us = min(max(us, P%u1(single,i)), P%u2(single,i))
            mlow = t * gsd_mom(P%lam(single,i), P%u1(single,i), us, 3d0)
            return
        end if
        lo = 0d0; hi = log(uR)
        do it = 1, 80
            lo0 = lo; hi0 = hi
            mid = 0.5d0 * (lo + hi)
            call cum(P, i, exp(mid), c, mm)
            if (c >= t) then
                hi = mid
            else
                lo = mid
            end if
            if (lo == lo0 .and. hi == hi0) exit
        end do
        ulo = exp(lo); uhi = exp(hi)
        call cum(P, i, ulo, c, mm)
        if (c > t) then
            us = ulo; mlow = t * ulo**3
        else
            us = uhi; mlow = mm + (t - c) * uhi**3
        end if
    end subroutine lowest

    ! number and mass/m_L of bin i's grains below u (spikes at u count as below; the mirror's _cum)
    subroutine cum(P, i, u, c, mm)
        type(gsd_pieces_t), intent(in) :: P
        integer, intent(in) :: i
        real(dp), intent(in) :: u
        real(dp), intent(out) :: c, mm
        real(dp) :: hi
        integer :: j
        c = 0d0; mm = 0d0
        do j = 1, GSD_KP
            if (P%n(j,i) == 0d0) cycle
            if (P%sp(j,i)) then
                if (P%u1(j,i) <= u) then
                    c = c + P%n(j,i)
                    mm = mm + P%n(j,i) * P%u1(j,i)**3
                end if
                cycle
            end if
            hi = min(u, P%u2(j,i))
            if (hi > P%u1(j,i)) then
                c = c + P%A(j,i) * gsd_ip(P%lam(j,i), P%u1(j,i), hi)
                mm = mm + P%A(j,i) * gsd_ip(P%lam(j,i) + 3d0, P%u1(j,i), hi)
            end if
        end do
    end subroutine cum

    !------------------------------------------------------------
    ! The PL2M state of every bin (the mirror's BinProfile): the mean mass ratio M/(N m_L) (empty bins: the bin's
    ! centre), the spike flag (states closer to an edge than |beta| <= beta_max reaches) and, for spikes, their
    ! position u_delta. The exponent and amplitude come from pl2m_lam, where they are used.
    !------------------------------------------------------------
    subroutine pl2m_state(ch, N, M, ratio, delta, u_delta)
        type(gsd_chain_t), intent(in) :: ch
        real(dp), dimension(:), intent(in) :: N, M
        real(dp), dimension(:), intent(out) :: ratio, u_delta
        logical, dimension(:), intent(out) :: delta
        integer :: i
        logical :: filled
        do i = 1, ch%nb
            filled = N(i) > 0d0
            if (filled) then
                ratio(i) = M(i) / N(i) / ch%m_e(i-1)
            else
                ratio(i) = 0.5d0 * (1d0 + ch%eta(i))
            end if
            delta(i) = filled .and. (ratio(i) <= ch%r_lo(i) .or. ratio(i) >= ch%r_hi(i))
            u_delta(i) = 1d0
            if (delta(i)) u_delta(i) = min(max(ratio(i), 1d0), ch%eta(i))**(1d0/3d0)
        end do
    end subroutine pl2m_state

    ! the radius exponent lam = 3 beta + 2 of bin i's power law at mean mass ratio ratio (the mirror's BinProfile.lam)
    real(dp) function pl2m_lam(ch, i, ratio)
        type(gsd_chain_t), intent(in) :: ch
        integer, intent(in) :: i
        real(dp), intent(in) :: ratio
        real(dp) :: beta
        if (gsd_beta_warm .and. beta_have(i)) then
            beta = solve_beta(ratio, ch%le(i), ch%eta(i), ch%bm(i), ch%r_lo(i), ch%r_hi(i), beta_last(i))
        else
            beta = solve_beta(ratio, ch%le(i), ch%eta(i), ch%bm(i), ch%r_lo(i), ch%r_hi(i))
        end if
        if (gsd_beta_warm) then
            beta_last(i) = beta
            beta_have(i) = .true.
        end if
        pl2m_lam = 3d0 * beta + 2d0
    end function pl2m_lam

    ! a new collide call: no bin's last exponent yet
    subroutine gsd_beta_reset()
        beta_have(:) = .false.
    end subroutine gsd_beta_reset

    ! m_bar/m_L of dN/dm ~ m^b in a bin with ln(eta) = le (the mirror's _mean_ratio)
    real(dp) function mean_ratio(b, le)
        real(dp), intent(in) :: b, le
        if (abs(b + 1d0) < 1d-9) then
            mean_ratio = (exp(le) - 1d0) / le
        else if (abs(b + 2d0) < 1d-9) then
            mean_ratio = le / (1d0 - exp(-le))
        else
            mean_ratio = (b + 1d0) / (b + 2d0) * expm1((b + 2d0) * le) / expm1((b + 1d0) * le)
        end if
    end function mean_ratio

    ! the exponent beta whose mean mass ratio is ratio (eta = e^le): the mirror's _kernels.solve_beta exits
    ! (|f| < 1e-15 r, or the bracket below 1e-10), reached by Newton steps on the monotone mean_ratio
    ! instead of Illinois (5 evaluations per solve instead of 13-16; the roots agree to the exits). The start
    ! eta/(eta - r) - 1/(r - 1) - 2 is exact at both edges and at the bin's centre; a step that leaves the
    ! bracket, or has no usable slope, bisects it.
    real(dp) function solve_beta(ratio, le, eta, bm, r_lo, r_hi, guess)
        real(dp), intent(in) :: ratio, le, eta, bm, r_lo, r_hi
        real(dp), intent(in), optional :: guess
        real(dp) :: r, a, b, fa, fb, c, fc, R_c, dl, cn
        integer :: it
        r = min(max(ratio, r_lo), r_hi)
        a = -bm; b = bm
        fa = r_lo - r; fb = r_hi - r
        if (fa >= 0d0) then
            solve_beta = a
            return
        end if
        if (fb <= 0d0) then
            solve_beta = b
            return
        end if
        if (present(guess)) then
            c = guess
        else
            c = eta / (eta - r) - 1d0 / (r - 1d0) - 2d0
        end if
        if (.not. (c > a .and. c < b)) c = 0.5d0 * (a + b)
        do it = 1, 4 * GSD_BETA_NITER
            call ratio_dlog(c, le, R_c, dl)
            fc = R_c - r
            if (fc == 0d0 .or. b - a < 1d-10) exit
            if (fc > 0d0) then
                b = c
            else
                a = c
            end if
            if (abs(fc) < 1d-15 * r) exit
            cn = a - 1d0
            if (dl > 0d0 .and. dl < huge(dl)) cn = c - fc / (R_c * dl)
            if (.not. (cn > a .and. cn < b)) cn = 0.5d0 * (a + b)
            c = cn
        end do
        solve_beta = c
    end function solve_beta

    ! mean_ratio(b, le) (its general branch's arithmetic) and its log-derivative, from the same expm1
    ! (E_k = expm1((b+k) le)): d ln(ratio)/db = 1/((b+1)(b+2)) + le (1/E2 - 1/E1); dl = 0 (no slope) next
    ! to b = -1, -2
    subroutine ratio_dlog(b, le, R_b, dl)
        real(dp), intent(in) :: b, le
        real(dp), intent(out) :: R_b, dl
        real(dp) :: E1, E2
        if (abs(b + 1d0) < 1d-6 .or. abs(b + 2d0) < 1d-6) then
            R_b = mean_ratio(b, le)
            dl = 0d0
            return
        end if
        E1 = expm1((b + 1d0) * le)
        E2 = expm1((b + 2d0) * le)
        R_b = (b + 1d0) / (b + 2d0) * E2 / E1
        dl = 1d0 / ((b + 1d0) * (b + 2d0)) + le * (1d0 / E2 - 1d0 / E1)
    end subroutine ratio_dlog

    !------------------------------------------------------------
    ! The edge-aware pieces (the mirror's _ea_nb, ea: the neighbour's exponent): N, the clipped mean mass
    ! ratios r, the PL2M state (ratio, delta_b, u_delta) -> P (amplitudes set by the caller). A bin's PL2M
    ! exponent is solved only where it is used: in its base piece when that has weight, or in a neighbour's front
    ! exponent when its coefficient (1 - the neighbour's front weight) is not zero. Elsewhere the mirror's value
    ! is multiplied by zero or sits in a piece of no weight, so the pieces are the same.
    !------------------------------------------------------------
    subroutine ea_pieces(ch, N, r, ratio, delta_b, u_delta, P)
        type(gsd_chain_t), intent(in) :: ch
        real(dp), dimension(:), intent(in) :: N, r, ratio, u_delta
        logical, dimension(:), intent(in) :: delta_b
        type(gsd_pieces_t), intent(inout) :: P
        real(dp), dimension(1:GSD_NBMAX) :: eR_, eL_, lam_b
        logical, dimension(1:GSD_NBMAX) :: have
        real(dp) :: dens, qR, qL, eR, eL, w0, w1, w2, w3, ri, lr, ll, uR, mfr
        integer :: i, nb
        nb = ch%nb
        eR_(1:nb) = 0d0; eL_(1:nb) = 0d0
        have(1:nb) = .false.
        do i = 1, nb
            if (N(i) <= 0d0) cycle
            dens = N(i) / ch%da(i)
            if (.not. dens > 0d0) cycle
            qR = 0d0; qL = 0d0
            if (i < nb) qR = (N(i+1) / ch%da(i+1)) / dens
            if (i > 1) qL = (N(i-1) / ch%da(i-1)) / dens
            ! (tested before dividing: q ~ 1e302 next to a bin that survived an explosion with N ~ 1e-300 would
            ! overflow q / GSD_EPS; the same values: merged audit CODE B5)
            if (qR < GSD_EPS) eR_(i) = 1d0 - qR / GSD_EPS
            if (qL < GSD_EPS) eL_(i) = 1d0 - qL / GSD_EPS
        end do
        do i = 1, nb
            if (N(i) <= 0d0) cycle
            uR = ch%uR(i)
            eR = eR_(i); eL = eL_(i)
            w0 = (1d0 - eL) * (1d0 - eR)
            w1 = eR * (1d0 - eL)
            w2 = eL * (1d0 - eR)
            w3 = eL * eR
            if (delta_b(i)) then
                P%sp(1,i) = .true.
                P%u1(1,i) = u_delta(i); P%u2(1,i) = u_delta(i)
            else
                P%u1(1,i) = 1d0; P%u2(1,i) = uR
            end if
            P%n(1,i) = w0 * N(i)
            ri = r(i)
            if (w1 > 0d0) then
                lr = GSD_LAM_FRONT
                if (i > 1) then
                    if (N(i-1) > 0d0 .and. .not. delta_b(i-1)) then
                        if (1d0 - eL_(i-1) /= 0d0) then
                            lr = (1d0 - eL_(i-1)) * lamb(i-1) + eL_(i-1) * GSD_LAM_FRONT
                        else
                            lr = eL_(i-1) * GSD_LAM_FRONT
                        end if
                    end if
                end if
                if (lr == GSD_LAM_FRONT) then
                    mfr = ch%mom0(i)
                else
                    mfr = gsd_mom(lr, 1d0, uR, 3d0)
                end if
                if (1d0 + 1d-13 < ri .and. ri <= mfr) then
                    P%lam(2,i) = lr; P%u1(2,i) = 1d0; P%u2(2,i) = solve_cut(ri, lr, uR, .true.)
                    if (P%u2(2,i) < 1d0 + GSD_NARROW) then
                        P%sp(2,i) = .true.
                        P%u1(2,i) = ri**(1d0/3d0); P%u2(2,i) = P%u1(2,i)
                    end if
                    P%n(2,i) = w1 * N(i)
                else
                    P%n(1,i) = P%n(1,i) + w1 * N(i)
                end if
            end if
            if (w2 > 0d0) then
                ll = GSD_LAM_FRONT
                if (i < nb) then
                    if (N(i+1) > 0d0 .and. .not. delta_b(i+1)) then
                        if (1d0 - eR_(i+1) /= 0d0) then
                            ll = (1d0 - eR_(i+1)) * lamb(i+1) + eR_(i+1) * GSD_LAM_FRONT
                        else
                            ll = eR_(i+1) * GSD_LAM_FRONT
                        end if
                    end if
                end if
                if (ll == GSD_LAM_FRONT) then
                    mfr = ch%mom0(i)
                else
                    mfr = gsd_mom(ll, 1d0, uR, 3d0)
                end if
                if (mfr <= ri .and. ri < uR**3 * (1d0 - 1d-13)) then
                    P%lam(3,i) = ll; P%u1(3,i) = solve_cut(ri, ll, uR, .false.); P%u2(3,i) = uR
                    if (P%u2(3,i) < P%u1(3,i) * (1d0 + GSD_NARROW)) then
                        P%sp(3,i) = .true.
                        P%u1(3,i) = ri**(1d0/3d0); P%u2(3,i) = P%u1(3,i)
                    end if
                    P%n(3,i) = w2 * N(i)
                else
                    P%n(1,i) = P%n(1,i) + w2 * N(i)
                end if
            end if
            if (w3 > 0d0) then
                P%u1(4,i) = ri**(1d0/3d0); P%u2(4,i) = P%u1(4,i)
                P%sp(4,i) = .true.
                P%n(4,i) = w3 * N(i)
            end if
            if (P%n(1,i) /= 0d0 .and. .not. delta_b(i)) P%lam(1,i) = lamb(i)
        end do
    contains
        ! bin j's PL2M exponent, solved once per call
        real(dp) function lamb(j)
            integer, intent(in) :: j
            if (.not. have(j)) then
                lam_b(j) = pl2m_lam(ch, j, ratio(j))
                have(j) = .true.
            end if
            lamb = lam_b(j)
        end function lamb
    end subroutine ea_pieces

    ! the support cut u_c of u^lam with <u^3> = r: right, [1, u_c]; else [u_c, uR], solved in the log width
    ! L: the mirror's _solve_cut exits (|f| < 1e-15 r, or the bracket below 1e-15 L_max), reached by Newton
    ! steps from Illinois's first point (4-6 evaluations instead of 6-10); a step that leaves the bracket, or
    ! has no usable slope, bisects it
    real(dp) function solve_cut(r, lam, uR, right)
        real(dp), intent(in) :: r, lam, uR
        logical, intent(in) :: right
        real(dp) :: Lmax, a, b, fa, fb, c, fc, d, cn, x, dx
        integer :: it
        Lmax = log(uR)
        a = 0d0; b = Lmax
        fa = cut_f(a, r, lam, uR, right)
        fb = cut_f(b, r, lam, uR, right)
        if (fa >= 0d0) then
            solve_cut = merge(1d0, uR, right)
            return
        end if
        if (fb <= 0d0) then
            solve_cut = merge(uR, 1d0, right)
            return
        end if
        c = (a * fb - b * fa) / (fb - fa)
        if (lam == 0d0) then
            ! a flat profile's <u^3> is a cubic in the support's end, convex and increasing: Newton from above
            if (right) then
                x = min((4d0 * r)**(1d0/3d0), uR)
                do it = 1, 60
                    dx = (((x + 1d0) * x + 1d0) * x + 1d0 - 4d0 * r) / ((3d0 * x + 2d0) * x + 1d0)
                    x = x - dx
                    if (abs(dx) <= 1d-15 * x) exit
                end do
                cn = log(x)
            else
                x = uR
                do it = 1, 60
                    dx = (((x + uR) * x + uR**2) * x + uR**3 - 4d0 * r) / ((3d0 * x + 2d0 * uR) * x + uR**2)
                    x = x - dx
                    if (abs(dx) <= 1d-15 * x) exit
                end do
                cn = log(uR / x)
            end if
            if (cn > a .and. cn < b) c = cn
        end if
        do it = 1, 200
            call cut_fd(c, r, lam, uR, right, fc, d)
            if (fc == 0d0 .or. b - a < 1d-15 * Lmax .or. abs(fc) < 1d-15 * r) exit
            if (fc > 0d0) then
                b = c
            else
                a = c
            end if
            cn = a - 1d0
            if (d > 0d0 .and. d < huge(d)) cn = c - fc / d
            if (.not. (cn > a .and. cn < b)) cn = 0.5d0 * (a + b)
            c = cn
        end do
        if (right) then
            solve_cut = exp(c)
        else
            solve_cut = uR * exp(-c)
        end if
    end function solve_cut

    real(dp) function cut_f(L, r, lam, uR, right)
        real(dp), intent(in) :: L, r, lam, uR
        logical, intent(in) :: right
        if (right) then
            cut_f = gsd_mom(lam, 1d0, exp(L), 3d0) - r
        else
            cut_f = r - gsd_mom(lam, uR * exp(-L), uR, 3d0)
        end if
    end function cut_f

    ! cut_f (gsd_mom's and lphi's arithmetic) and its derivative in L: <u^3> on a support of log
    ! width L' has d ln<u^3>/dL' = (p+3) h((p+3) L') - p h(p L'), h = lphi' from lphi's own expm1, and the
    ! left support's u1^3 = (uR e^-L)^3 adds -3
    subroutine cut_fd(L, r, lam, uR, right, f, d)
        real(dp), intent(in) :: L, r, lam, uR
        logical, intent(in) :: right
        real(dp), intent(out) :: f, d
        real(dp) :: u1, u2, Lp, p, m, l1, h1, l2, h2
        if (right) then
            u1 = 1d0; u2 = exp(L)
        else
            u1 = uR * exp(-L); u2 = uR
        end if
        if (lam == 0d0 .and. u2 > u1 * (1d0 + 1d-14)) then
            ! the flat piece: <u^3> = (u2^3 + u2^2 u1 + u2 u1^2 + u1^3)/4 (gsd_mom's), and its slope in L through the
            ! moving end (u2 = e^L on the right, u1 = uR e^-L on the left)
            m = (((u2 + u1) * u2 + u1**2) * u2 + u1**3) / 4d0
            if (right) then
                f = m - r
                d = u2 * ((3d0 * u2 + 2d0 * u1) * u2 + u1**2) / 4d0
            else
                f = r - m
                d = u1 * ((3d0 * u1 + 2d0 * u2) * u1 + u2**2) / 4d0
            end if
            return
        end if
        if (u2 <= u1 * (1d0 + 1d-14)) then
            m = u1**3d0
            d = 0d0
        else
            Lp = log(u2 / u1)
            p = lam + 1d0
            call lphi_h((p + 3d0) * Lp, l1, h1)
            call lphi_h(p * Lp, l2, h2)
            m = u1**3d0 * exp(l1 - l2)
            d = m * ((p + 3d0) * h1 - p * h2)
            if (.not. right) d = d - 3d0 * m
        end if
        if (right) then
            f = m - r
        else
            f = r - m
            d = -d
        end if
    end subroutine cut_fd

    ! log(expm1(z)/z), stable for any z
    real(dp) function lphi(z)
        real(dp), intent(in) :: z
        if (abs(z) < 1d-8) then
            lphi = 0.5d0 * z
        else if (z > 0d0) then
            lphi = z + log(-expm1(-z)) - log(z)
        else
            lphi = log(-expm1(z)) - log(-z)
        end if
    end function lphi

    ! lz = lphi(z) (bit for bit) and hz = lphi'(z) = 1/(1 - e^-z) - 1/z from the same expm1 (1/2 + z/12 at the
    ! origin)
    subroutine lphi_h(z, lz, hz)
        real(dp), intent(in) :: z
        real(dp), intent(out) :: lz, hz
        real(dp) :: e
        if (abs(z) < 1d-8) then
            lz = 0.5d0 * z
            hz = 0.5d0 + z / 12d0
        else if (z > 0d0) then
            e = expm1(-z)
            lz = z + log(-e) - log(z)
            hz = -1d0 / e - 1d0 / z
        else
            e = expm1(z)
            lz = log(-e) - log(-z)
            hz = (1d0 + e) / e - 1d0 / z
        end if
    end subroutine lphi_h

    !------------------------------------------------------------
    ! The area nodes of a chain's bins: a*(i) = int a^3 dN / int a^2 dN [cm] from the closure's pieces, and the
    ! weights w(i) = int a^2 dN / a*^2 [cm^-3]; an empty bin (N = 0, or no area) gets the bin's centre (the radius of
    ! its geometric mean mass) and w = 0 (pyCALIMA closures.area_node; dust_gsd_charging re-exports it). P: the
    ! pieces of (N, M) (gsd_pieces).
    !------------------------------------------------------------
    subroutine gsd_area_nodes(ch, N, P, astar, w)
        type(gsd_chain_t), intent(in) :: ch
        real(dp), dimension(:), intent(in) :: N
        type(gsd_pieces_t), intent(in) :: P
        real(dp), dimension(:), intent(out) :: astar, w
        integer :: i, k
        real(dp) :: b2, b3, a2, a3, aL
        do i = 1, ch%nb
            b2 = 0d0
            b3 = 0d0
            do k = 1, GSD_KP
                if (P%n(k,i) == 0d0) cycle
                if (P%sp(k,i)) then
                    b2 = b2 + P%n(k,i) * P%u1(k,i)**2
                    b3 = b3 + P%n(k,i) * P%u1(k,i)**3
                else
                    b2 = b2 + P%A(k,i) * gsd_ip(P%lam(k,i) + 2d0, P%u1(k,i), P%u2(k,i))
                    b3 = b3 + P%A(k,i) * gsd_ip(P%lam(k,i) + 3d0, P%u1(k,i), P%u2(k,i))
                end if
            end do
            aL = ch%a_e(i-1)
            a2 = b2 * aL**2
            a3 = b3 * aL**3
            if (N(i) > 0d0 .and. a2 > 0d0) then
                astar(i) = a3 / a2
                w(i) = a2 / astar(i)**2
            else
                astar(i) = gsd_cbrt(sqrt(ch%m_e(i-1) * ch%m_e(i)) / ch%mfac)
                w(i) = 0d0
            end if
        end do
    end subroutine gsd_area_nodes

    ! integral of u^lam du over [u1, u2] (0 if empty)
    real(dp) function gsd_ip(lam, u1, u2)
        real(dp), intent(in) :: lam, u1, u2
        real(dp) :: L, p
        if (u2 <= u1) then
            gsd_ip = 0d0
            return
        end if
        if (lam == 0d0) then
            gsd_ip = u2 - u1
            return
        end if
        L = log(u2 / u1)
        p = lam + 1d0
        gsd_ip = exp(p * log(u1) + lphi(p * L)) * L
    end function gsd_ip

    ! <u^k> of u^lam on [u1, u2]
    real(dp) function gsd_mom(lam, u1, u2, k)
        real(dp), intent(in) :: lam, u1, u2, k
        real(dp) :: L, p
        if (u2 <= u1 * (1d0 + 1d-14)) then
            gsd_mom = u1**k
            return
        end if
        if (lam == 0d0 .and. k == 3d0) then
            ! (u2^4 - u1^4) / (4 (u2 - u1)) without the cancellation
            gsd_mom = (((u2 + u1) * u2 + u1**2) * u2 + u1**3) / 4d0
            return
        end if
        L = log(u2 / u1)
        p = lam + 1d0
        gsd_mom = u1**k * exp(lphi((p + k) * L) - lphi(p * L))
    end function gsd_mom

    ! A int (d0 + d1 u)^3 u^lam du over [u1, u2]: the mass integral of a piece whose image radius is d0 + d1 u
    real(dp) function gsd_cubic_p(A, lam, d0, d1, u1, u2)
        real(dp), intent(in) :: A, lam, d0, d1, u1, u2
        gsd_cubic_p = A * (d0**3 * gsd_ip(lam, u1, u2) + 3d0 * d0**2 * d1 * gsd_ip(lam + 1d0, u1, u2) &
            & + 3d0 * d0 * d1**2 * gsd_ip(lam + 2d0, u1, u2) + d1**3 * gsd_ip(lam + 3d0, u1, u2))
    end function gsd_cubic_p

    !------------------------------------------------------------
    ! numpy.interp(x, xp(1:n), fp(1:n)): linear, constant beyond the ends (xp increasing)
    !------------------------------------------------------------
    real(dp) function gsd_np_interp(x, xp, fp, n)
        integer, intent(in) :: n
        real(dp), intent(in) :: x
        real(dp), dimension(1:n), intent(in) :: xp, fp
        integer :: lo, hi, mid
        real(dp) :: slope
        if (x > xp(n)) then
            gsd_np_interp = fp(n)
            return
        end if
        if (x < xp(1)) then
            gsd_np_interp = fp(1)
            return
        end if
        if (x == xp(n)) then
            gsd_np_interp = fp(n)
            return
        end if
        lo = 1; hi = n
        do while (hi - lo > 1)
            mid = (lo + hi) / 2
            if (xp(mid) <= x) then
                lo = mid
            else
                hi = mid
            end if
        end do
        if (xp(lo) == x) then
            gsd_np_interp = fp(lo)
            return
        end if
        slope = (fp(lo+1) - fp(lo)) / (xp(lo+1) - xp(lo))
        gsd_np_interp = slope * (x - xp(lo)) + fp(lo)
    end function gsd_np_interp

    real(dp) function gsd_expm1(x)
        real(dp), intent(in) :: x
        gsd_expm1 = expm1(x)
    end function gsd_expm1

    real(dp) function gsd_log1p(x)
        real(dp), intent(in) :: x
        gsd_log1p = log1p(x)
    end function gsd_log1p

    ! the cube root (libm's cbrt: cheaper than x**(1/3), and correctly rounded where pow with the rounded 1/3 is not)
    real(dp) function gsd_cbrt(x)
        real(dp), intent(in) :: x
        gsd_cbrt = cbrt(x)
    end function gsd_cbrt

end module dust_gsd_pieces
