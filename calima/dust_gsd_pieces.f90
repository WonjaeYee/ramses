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
! The exponent comes from the exact solve of the mean mass (Illinois, |dbeta| < 1e-10), not from the
! drift's beta table (dust_gsd_closure): the mirror's cell operators solve it exactly.
!
! Mirror: pyCALIMA gsd.closures (pieces, _ea_nb, _solve_cut, _ip, _mom, _amplitudes) and gsd.pl2m
! (BinProfile; _kernels.solve_beta). The arithmetic follows the mirror's operation by operation; pi is
! acos(-1), not constants.f90's 8-digit value.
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
    integer, parameter :: GSD_BETA_NITER = 56

    ! A chain: nb bins with mass edges m_e(0:nb) [g] (bin i is [m_e(i-1), m_e(i)]), radii a_e [cm], the
    ! bins' mass ratios eta (one value on a uniform grid, as the mirror's MassGrid.etas), u_R = eta^(1/3),
    ! the radius widths da, and mfac = 4/3 pi rho
    type, public :: gsd_chain_t
        integer :: nb = 0
        real(dp) :: rho = 0d0, mfac = 0d0
        real(dp), dimension(0:GSD_NBMAX) :: m_e = 0d0, a_e = 0d0
        real(dp), dimension(1:GSD_NBMAX) :: eta = 1d0, uR = 1d0, da = 0d0
    end type gsd_chain_t

    ! The pieces of every bin of a chain: piece k of bin i is dN/du = A u^lam on [u1, u2] with number n,
    ! or, if sp, all of n at u1. Unused pieces have n = 0.
    type, public :: gsd_pieces_t
        real(dp), dimension(1:GSD_KP,1:GSD_NBMAX) :: n, A, lam, u1, u2
        logical, dimension(1:GSD_KP,1:GSD_NBMAX) :: sp
    end type gsd_pieces_t

    integer, public :: gsd_closure_id = GSD_CLOSURE_EA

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

    public :: gsd_chain_set, gsd_pieces_select, gsd_pieces, gsd_ip, gsd_mom, gsd_cubic_p, gsd_np_interp, &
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
        end do
    end subroutine gsd_chain_set

    !------------------------------------------------------------
    ! P <- the pieces of the chain's bins (N(1:nb) [cm^-3], M(1:nb) [g cm^-3]) under the run's closure
    !------------------------------------------------------------
    subroutine gsd_pieces(ch, N, M, P)
        type(gsd_chain_t), intent(in) :: ch
        real(dp), dimension(:), intent(in) :: N, M
        type(gsd_pieces_t), intent(out) :: P
        real(dp), dimension(1:GSD_NBMAX) :: lam_b, u_delta, A_b, r
        logical, dimension(1:GSD_NBMAX) :: delta_b
        integer :: i, k, nb

        nb = ch%nb
        call pl2m_profile(ch, N, M, lam_b, delta_b, u_delta, A_b)
        P%n(:,1:nb) = 0d0; P%A(:,1:nb) = 0d0; P%lam(:,1:nb) = 0d0
        P%u1(:,1:nb) = 1d0; P%u2(:,1:nb) = 1d0; P%sp(:,1:nb) = .false.
        if (gsd_closure_id == GSD_CLOSURE_PL2M) then
            ! the mirror's _from_profile: the profile's own amplitude
            do i = 1, nb
                if (N(i) > 0d0) P%n(1,i) = N(i)
                P%sp(1,i) = delta_b(i)
                P%lam(1,i) = lam_b(i)
                if (delta_b(i)) then
                    P%u1(1,i) = u_delta(i); P%u2(1,i) = u_delta(i)
                else
                    P%u2(1,i) = ch%uR(i)
                    P%A(1,i) = A_b(i)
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
        call ea_pieces(ch, N, r, lam_b, delta_b, u_delta, P)
        do i = 1, nb
            do k = 1, GSD_KP
                if (P%n(k,i) /= 0d0 .and. .not. P%sp(k,i)) P%A(k,i) = P%n(k,i) / gsd_ip(P%lam(k,i), P%u1(k,i), P%u2(k,i))
            end do
        end do
    end subroutine gsd_pieces

    !------------------------------------------------------------
    ! The PL2M profile of every bin (the mirror's BinProfile): the radius exponent lam, the spike flag
    ! (states closer to an edge than |beta| <= beta_max reaches) and its position u_delta, the amplitude A
    !------------------------------------------------------------
    subroutine pl2m_profile(ch, N, M, lam, delta, u_delta, A)
        type(gsd_chain_t), intent(in) :: ch
        real(dp), dimension(:), intent(in) :: N, M
        real(dp), dimension(:), intent(out) :: lam, u_delta, A
        logical, dimension(:), intent(out) :: delta
        integer :: i
        real(dp) :: eta, ratio, bm, le, r_lo, r_hi, p
        logical :: filled
        do i = 1, ch%nb
            eta = ch%eta(i)
            filled = N(i) > 0d0
            if (filled) then
                ratio = M(i) / N(i) / ch%m_e(i-1)
            else
                ratio = 0.5d0 * (1d0 + eta)
            end if
            le = log(eta)
            bm = min(GSD_BETA_MAX, GSD_LN_POWER_MAX / le)
            r_lo = mean_ratio(-bm, le)
            r_hi = mean_ratio(bm, le)
            delta(i) = filled .and. (ratio <= r_lo .or. ratio >= r_hi)
            u_delta(i) = min(max(ratio, 1d0), eta)**(1d0/3d0)
            lam(i) = 3d0 * solve_beta(ratio, le, bm, r_lo, r_hi) + 2d0
            A(i) = 0d0
            if (filled .and. .not. delta(i)) then
                p = lam(i) + 1d0
                if (abs(lam(i) + 1d0) < 1d-12) then
                    A(i) = N(i) / log(ch%uR(i))
                else
                    A(i) = N(i) / ((ch%uR(i)**p - 1d0**p) / p)
                end if
            end if
        end do
    end subroutine pl2m_profile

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

    ! the exponent beta whose mean mass ratio is ratio (Illinois on the monotone mean_ratio; the
    ! mirror's _kernels.solve_beta, to |dbeta| < 1e-10)
    real(dp) function solve_beta(ratio, le, bm, r_lo, r_hi)
        real(dp), intent(in) :: ratio, le, bm, r_lo, r_hi
        real(dp) :: r, a, b, fa, fb, c, fc
        integer :: it, side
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
        side = 0
        c = 0d0
        do it = 1, 4 * GSD_BETA_NITER
            c = (a * fb - b * fa) / (fb - fa)
            fc = mean_ratio(c, le) - r
            if (fc == 0d0 .or. b - a < 1d-10) exit
            if (fc > 0d0) then
                b = c; fb = fc
                if (side == -1) fa = fa * 0.5d0
                side = -1
            else
                a = c; fa = fc
                if (side == 1) fb = fb * 0.5d0
                side = 1
            end if
            if (abs(fc) < 1d-15 * r) exit
        end do
        solve_beta = c
    end function solve_beta

    !------------------------------------------------------------
    ! The edge-aware pieces (the mirror's _ea_nb, ea: the neighbour's exponent): N, the clipped mean mass
    ! ratios r, the PL2M base (lam_b, delta_b, u_delta) -> P (amplitudes set by the caller)
    !------------------------------------------------------------
    subroutine ea_pieces(ch, N, r, lam_b, delta_b, u_delta, P)
        type(gsd_chain_t), intent(in) :: ch
        real(dp), dimension(:), intent(in) :: N, r, lam_b, u_delta
        logical, dimension(:), intent(in) :: delta_b
        type(gsd_pieces_t), intent(inout) :: P
        real(dp), dimension(1:GSD_NBMAX) :: eR_, eL_
        real(dp) :: dens, qR, qL, eR, eL, w0, w1, w2, w3, ri, lr, ll, uR
        integer :: i, nb
        nb = ch%nb
        eR_(1:nb) = 0d0; eL_(1:nb) = 0d0
        do i = 1, nb
            if (N(i) <= 0d0) cycle
            dens = N(i) / ch%da(i)
            if (.not. dens > 0d0) cycle
            qR = 0d0; qL = 0d0
            if (i < nb) qR = (N(i+1) / ch%da(i+1)) / dens
            if (i > 1) qL = (N(i-1) / ch%da(i-1)) / dens
            eR_(i) = max(0d0, 1d0 - qR / GSD_EPS)
            eL_(i) = max(0d0, 1d0 - qL / GSD_EPS)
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
                P%lam(1,i) = lam_b(i); P%u1(1,i) = 1d0; P%u2(1,i) = uR
            end if
            P%n(1,i) = w0 * N(i)
            ri = r(i)
            if (w1 > 0d0) then
                lr = GSD_LAM_FRONT
                if (i > 1) then
                    if (N(i-1) > 0d0 .and. .not. delta_b(i-1)) lr = (1d0 - eL_(i-1)) * lam_b(i-1) + eL_(i-1) * GSD_LAM_FRONT
                end if
                if (1d0 + 1d-13 < ri .and. ri <= gsd_mom(lr, 1d0, uR, 3d0)) then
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
                    if (N(i+1) > 0d0 .and. .not. delta_b(i+1)) ll = (1d0 - eR_(i+1)) * lam_b(i+1) + eR_(i+1) * GSD_LAM_FRONT
                end if
                if (gsd_mom(ll, 1d0, uR, 3d0) <= ri .and. ri < uR**3 * (1d0 - 1d-13)) then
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
        end do
    end subroutine ea_pieces

    ! the support cut u_c of u^lam with <u^3> = r: right, [1, u_c]; else [u_c, uR] (Illinois in the
    ! log width; the mirror's _solve_cut)
    real(dp) function solve_cut(r, lam, uR, right)
        real(dp), intent(in) :: r, lam, uR
        logical, intent(in) :: right
        real(dp) :: Lmax, a, b, fa, fb, c, fc
        integer :: it, side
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
        side = 0
        c = a
        do it = 1, 200
            c = (a * fb - b * fa) / (fb - fa)
            fc = cut_f(c, r, lam, uR, right)
            if (fc == 0d0 .or. b - a < 1d-15 * Lmax .or. abs(fc) < 1d-15 * r) exit
            if (fc > 0d0) then
                b = c; fb = fc
                if (side == -1) fa = fa * 0.5d0
                side = -1
            else
                a = c; fa = fc
                if (side == 1) fb = fb * 0.5d0
                side = 1
            end if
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

    ! integral of u^lam du over [u1, u2] (0 if empty)
    real(dp) function gsd_ip(lam, u1, u2)
        real(dp), intent(in) :: lam, u1, u2
        real(dp) :: L, p
        if (u2 <= u1) then
            gsd_ip = 0d0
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

end module dust_gsd_pieces
