!################################################################
! dust_gsd_closure: the in-bin profile of the GSD's bins (NGSD=1) and the in-bin drift law, for the
! per-moment drift (calima/dust_dynamics.f90).
!
! The profile (pyCALIMA gsd.pl2m, gsd.drift._profile). A bin state (Ntilde, M) has the mean mass ratio
! r = m_bar/m_min = (M/Ntilde)/r_lo, and inside the bin dN/du ~ u^lambda, u = a/a_min,
! lambda = 3 beta(q) + 2, q = ln(r)/ln(eta), eta = m_max/m_min. beta(q) is interpolated in a table
! built here at start-up, on the same 257 Chebyshev points in q and with the same Illinois solve as
! the mirror's beta_tables. The log mean mass q, not the linear (r - 1)/(eta - 1): beta + 3/2 is odd
! about q = 1/2 in every bin, whereas in the linear variable the lower half of a wide bin falls inside
! the table's first interval (eta = 1.25e5: lambda -28.6 for an exact -4.9). A state closer to an edge than a power law with |beta| <= beta_max(eta)
! can reach is a spike at its mean mass, u = r^(1/3).
!
! The drift law (pyCALIMA gsd.drift: law_radii, _law_pieces, _flux_moments). Inside a bin the drift
! w(u) is a polynomial law through its values at fixed sizes (gsd_unode, the law's nodes):
! - 'linear': piecewise linear through the edges and the geometric centre (2 pieces);
! - 'quadratic': one quadratic through the same three;
! - 'cubic': one cubic through the edges and the geometric thirds.
! gsd_flux_moments gives int w dN and int w^2 dN of the right- and left-moving grains of a state
! (per unit N; with m dN per unit M), in closed form: each piece is split at its derivative's zeros into
! monotone parts, each part at its own zero, and u^(lambda+j) is integrated exactly on each part. The
! powers come from two pow calls per interval and a recurrence. gsd_law_max_abs gives the law's
! maximum |w| over the bin, for the drift CFL.
!
! Everything is per bin, through the bins' bounds of dust_gsd: any set of bins uses it unchanged.
! gsd_kernel_test (namelist) checks this module against the mirror (tests/dust_gsd/kernel).
!################################################################
module dust_gsd_closure
    use amr_parameters, only: dp
    use dust_gsd, only: gsd_nbin, gsd_rlo, gsd_rhi
    implicit none
    private

    integer, parameter :: GSD_NTAB = 257                  ! the beta(s) table's points (the mirror's)
    real(dp), parameter :: GSD_BETA_MAX = 150d0, GSD_LN_POWER_MAX = 300d0
    real(dp), dimension(1:GSD_NTAB,1:max(gsd_nbin,1)) :: tab_q = 0d0, tab_beta = 0d0
    real(dp), dimension(1:max(gsd_nbin,1)) :: ln_eta = 1d0             ! ln(m_max/m_min)
    real(dp), dimension(1:max(gsd_nbin,1)), public :: gsd_eta = 1d0      ! m_max/m_min
    real(dp), dimension(1:max(gsd_nbin,1)), public :: gsd_uR = 1d0       ! a_max/a_min
    real(dp), dimension(1:max(gsd_nbin,1)) :: rsp_lo = 1d0, rsp_hi = 1d0  ! spike bounds on m_bar/m_min

    ! The drift law: its nodes (u = a/a_min, per bin) and pieces (first and last node), and per piece
    ! the inverse Vandermonde that gives the polynomial's coefficients from the node values
    integer, public :: gsd_nnode = 3                      ! values per bin: 3, or 4 for the cubic
    integer :: npiece = 2
    integer, dimension(1:2,1:2) :: piece_nodes = 0       ! (first node, last node) of each piece
    real(dp), dimension(1:4,1:max(gsd_nbin,1)), public :: gsd_unode = 1d0
    real(dp), dimension(1:4,1:4,1:2,1:max(gsd_nbin,1)) :: vinv = 0d0   ! (coefficient j, node, piece, bin)

    public :: gsd_closure_init, gsd_profile, gsd_flux_moments, gsd_law_max_abs, gsd_mass_mean_u, &
        & gsd_run_kernel_test

contains

    !------------------------------------------------------------
    ! The bins' tables and the law (init_CALIMA_dust, after gsd_init). law: 'linear', 'quadratic' or
    ! 'cubic' (namelist gsd_drift_law).
    !------------------------------------------------------------
    subroutine gsd_closure_init(law, myid)
        character(len=*), intent(in) :: law
        integer, intent(in) :: myid
        integer :: k, i, ip, n
        real(dp) :: bm, le, q, r, pi
        real(dp), dimension(1:4) :: t

        pi = acos(-1d0)
        select case (trim(law))
        case ('linear')
            gsd_nnode = 3; npiece = 2; t(1:3) = (/0d0, 0.5d0, 1d0/)
            piece_nodes(:,1) = (/1, 2/); piece_nodes(:,2) = (/2, 3/)
        case ('quadratic')
            gsd_nnode = 3; npiece = 1; t(1:3) = (/0d0, 0.5d0, 1d0/)
            piece_nodes(:,1) = (/1, 3/)
        case ('cubic')
            gsd_nnode = 4; npiece = 1; t(1:4) = (/0d0, 1d0/3d0, 2d0/3d0, 1d0/)
            piece_nodes(:,1) = (/1, 4/)
        case default
            if (myid == 1) write(*,*) 'ERROR: gsd_drift_law must be linear, quadratic or cubic, not ', trim(law)
            call clean_stop()
        end select

        do k = 1, gsd_nbin
            gsd_eta(k) = gsd_rhi(k) / gsd_rlo(k)
            gsd_uR(k) = gsd_eta(k)**(1d0/3d0)
            le = log(gsd_eta(k))
            ln_eta(k) = le
            bm = min(GSD_BETA_MAX, GSD_LN_POWER_MAX / le)
            rsp_lo(k) = mean_ratio(-bm, le)
            rsp_hi(k) = mean_ratio(bm, le)
            do i = 1, GSD_NTAB
                q = 0.5d0 * (1d0 - cos(pi * dble(i-1) / dble(GSD_NTAB-1)))
                r = min(max(gsd_eta(k)**q, 1d0 + 1d-12), gsd_eta(k) * (1d0 - 1d-12))
                tab_q(i,k) = q
                tab_beta(i,k) = solve_beta(r, le, bm)
            end do
            gsd_unode(1:gsd_nnode,k) = gsd_uR(k)**t(1:gsd_nnode)
            do ip = 1, npiece
                n = piece_nodes(2,ip) - piece_nodes(1,ip) + 1
                call invert_vandermonde(gsd_unode(piece_nodes(1,ip):piece_nodes(2,ip),k), n, vinv(:,:,ip,k))
            end do
        end do
        if (myid == 1 .and. gsd_nbin > 0) write(*,'(A,A,A,I2,A)') ' CALIMA GSD: drift law ', trim(law), ' (', &
            & gsd_nnode, ' drift values per bin)'
    end subroutine gsd_closure_init

    ! m_bar/m_min of the power law of exponent b in a bin of ln(eta) = le (pyCALIMA _kernels._mean_ratio)
    pure real(dp) function mean_ratio(b, le)
        real(dp), intent(in) :: b, le
        if (abs(b + 1d0) < 1d-9) then
            mean_ratio = (exp(le) - 1d0) / le
        else if (abs(b + 2d0) < 1d-9) then
            mean_ratio = le / (1d0 - exp(-le))
        else
            mean_ratio = (b + 1d0) / (b + 2d0) * expm1_((b + 2d0) * le) / expm1_((b + 1d0) * le)
        end if
    end function mean_ratio

    ! exp(x) - 1 without cancellation near 0
    pure real(dp) function expm1_(x)
        real(dp), intent(in) :: x
        if (abs(x) < 1d-5) then
            expm1_ = x * (1d0 + x * (0.5d0 + x / 6d0))
        else
            expm1_ = exp(x) - 1d0
        end if
    end function expm1_

    ! The exponent whose mean mass ratio is r: Illinois on the monotone ratio(beta), as the mirror's
    ! _kernels.solve_beta (56 iterations x 4 at most)
    pure real(dp) function solve_beta(r_in, le, bm)
        real(dp), intent(in) :: r_in, le, bm
        real(dp) :: r, a, b, c, fa, fb, fc, r_lo, r_hi
        integer :: it, side
        r_lo = mean_ratio(-bm, le); r_hi = mean_ratio(bm, le)
        r = min(max(r_in, r_lo), r_hi)
        a = -bm; b = bm; fa = r_lo - r; fb = r_hi - r
        if (fa >= 0d0) then; solve_beta = a; return; end if
        if (fb <= 0d0) then; solve_beta = b; return; end if
        side = 0; c = 0d0
        do it = 1, 4 * 56
            c = (a * fb - b * fa) / (fb - fa)
            fc = mean_ratio(c, le) - r
            if (fc == 0d0 .or. b - a < 1d-10) exit
            if (fc > 0d0) then
                b = c; fb = fc
                if (side == -1) fa = 0.5d0 * fa
                side = -1
            else
                a = c; fa = fc
                if (side == 1) fb = 0.5d0 * fb
                side = 1
            end if
            if (abs(fc) < 1d-15 * r) exit
        end do
        solve_beta = c
    end function solve_beta

    ! v(1:n, 1:n): the inverse of the Vandermonde matrix V(i,j) = u(i)^(j-1), by Gauss-Jordan
    subroutine invert_vandermonde(u, n, v)
        integer, intent(in) :: n
        real(dp), dimension(1:n), intent(in) :: u
        real(dp), dimension(1:4,1:4), intent(out) :: v
        real(dp), dimension(1:4,1:8) :: a
        real(dp) :: f
        integer :: i, j, p
        a = 0d0
        do i = 1, n
            do j = 1, n
                a(i,j) = u(i)**(j-1)
            end do
            a(i,n+i) = 1d0
        end do
        do j = 1, n
            p = j - 1 + maxloc(abs(a(j:n,j)), 1)
            if (p /= j) a((/j,p/),1:2*n) = a((/p,j/),1:2*n)
            a(j,1:2*n) = a(j,1:2*n) / a(j,j)
            do i = 1, n
                if (i == j) cycle
                f = a(i,j)
                a(i,1:2*n) = a(i,1:2*n) - f * a(j,1:2*n)
            end do
        end do
        v = 0d0
        ! the polynomial's coefficient j from the node values: c = V^-1 w, rows = coefficients
        v(1:n,1:n) = a(1:n,n+1:2*n)
    end subroutine invert_vandermonde

    !------------------------------------------------------------
    ! The profile of bin k's state (nt = Ntilde, m = M): lambda, whether it is a spike, and the spike's
    ! u (pyCALIMA gsd.drift._profile with tables). An empty state gets the mid-bin profile.
    !------------------------------------------------------------
    pure subroutine gsd_profile(k, nt, m, lam, spike, us)
        integer, intent(in) :: k
        real(dp), intent(in) :: nt, m
        real(dp), intent(out) :: lam, us
        logical, intent(out) :: spike
        real(dp) :: r, q, beta
        integer :: lo, hi, mid
        if (nt > 0d0) then
            r = (m / nt) / gsd_rlo(k)
            spike = (r <= rsp_lo(k)) .or. (r >= rsp_hi(k))
        else
            r = 0.5d0 * (1d0 + gsd_eta(k))
            spike = .false.
        end if
        us = min(max(r, 1d0), gsd_eta(k))**(1d0/3d0)
        r = min(max(r, rsp_lo(k)), rsp_hi(k))
        q = log(r) / ln_eta(k)
        ! linear interpolation in the table (np.interp)
        if (q <= tab_q(1,k)) then
            beta = tab_beta(1,k)
        else if (q >= tab_q(GSD_NTAB,k)) then
            beta = tab_beta(GSD_NTAB,k)
        else
            lo = 1; hi = GSD_NTAB
            do while (hi - lo > 1)
                mid = (lo + hi) / 2
                if (tab_q(mid,k) <= q) then; lo = mid; else; hi = mid; end if
            end do
            beta = (tab_beta(hi,k) - tab_beta(lo,k)) / (tab_q(hi,k) - tab_q(lo,k)) * (q - tab_q(lo,k)) + tab_beta(lo,k)
        end if
        lam = 3d0 * beta + 2d0
    end subroutine gsd_profile

    ! int_u1^u2 u^(p+j) du for j = 0..nj-1, from two pow calls (pyCALIMA pl2m.int_pow)
    pure subroutine int_pows(p, u1, u2, nj, ints)
        real(dp), intent(in) :: p, u1, u2
        integer, intent(in) :: nj
        real(dp), dimension(0:nj-1), intent(out) :: ints
        real(dp) :: a1, a2, e
        integer :: j
        a1 = u1**(p + 1d0); a2 = u2**(p + 1d0)
        do j = 0, nj - 1
            e = p + 1d0 + dble(j)
            if (abs(e) < 1d-12) then
                ints(j) = log(u2 / u1)
            else
                ints(j) = (a2 - a1) / e
            end if
            a1 = a1 * u1; a2 = a2 * u2
        end do
    end subroutine int_pows

    ! sum_j c(j) u^j, j = 0..deg
    pure real(dp) function poly(c, deg, u)
        integer, intent(in) :: deg
        real(dp), dimension(0:3), intent(in) :: c
        real(dp), intent(in) :: u
        integer :: j
        poly = c(deg)
        do j = deg - 1, 0, -1
            poly = poly * u + c(j)
        end do
    end function poly

    ! The polynomial's critical points inside (ua, ub): r1 <= r2, n of them (0, 1 or 2)
    pure subroutine critical_points(c, deg, ua, ub, n, r)
        integer, intent(in) :: deg
        real(dp), dimension(0:3), intent(in) :: c
        real(dp), intent(in) :: ua, ub
        integer, intent(out) :: n
        real(dp), dimension(1:2), intent(out) :: r
        real(dp) :: a, b, cc, disc, sq, x(2)
        integer :: i, m
        n = 0; r = ub
        if (deg <= 1) return
        m = 0
        if (deg == 2) then
            if (c(2) /= 0d0) then
                m = 1; x(1) = -c(1) / (2d0 * c(2))
            end if
        else
            a = 3d0 * c(3); b = 2d0 * c(2); cc = c(1)
            if (a /= 0d0) then
                disc = b * b - 4d0 * a * cc
                if (disc >= 0d0) then
                    sq = sqrt(disc)
                    m = 2; x(1) = min((-b - sq) / (2d0 * a), (-b + sq) / (2d0 * a))
                    x(2) = max((-b - sq) / (2d0 * a), (-b + sq) / (2d0 * a))
                end if
            else if (b /= 0d0) then
                m = 1; x(1) = -cc / b
            end if
        end if
        do i = 1, m
            if (x(i) > ua .and. x(i) < ub) then
                n = n + 1; r(n) = x(i)
            end if
        end do
    end subroutine critical_points

    ! The zero of the polynomial in [x0, x1], where it is monotone and p(x0) p(x1) < 0 (Illinois)
    pure real(dp) function root_in(c, deg, x0, x1, p0, p1)
        integer, intent(in) :: deg
        real(dp), dimension(0:3), intent(in) :: c
        real(dp), intent(in) :: x0, x1, p0, p1
        real(dp) :: a, b, fa, fb, x, fx
        integer :: it, side
        a = x0; b = x1; fa = p0; fb = p1; side = 0; x = 0.5d0 * (a + b)
        do it = 1, 100
            x = (a * fb - b * fa) / (fb - fa)
            fx = poly(c, deg, x)
            if (fx == 0d0 .or. b - a <= 4d0 * epsilon(1d0) * abs(b)) exit
            if (fx * fa > 0d0) then
                a = x; fa = fx
                if (side == 1) fb = 0.5d0 * fb
                side = 1
            else
                b = x; fb = fx
                if (side == -1) fa = 0.5d0 * fa
                side = -1
            end if
        end do
        root_in = x
    end function root_in

    ! The law's piece ip of bin k: its interval [ua, ub], degree and coefficients c(0:deg) from the
    ! node values wn(1:gsd_nnode)
    pure subroutine piece_coefs(k, ip, wn, ua, ub, deg, c)
        integer, intent(in) :: k, ip
        real(dp), dimension(1:4), intent(in) :: wn
        real(dp), intent(out) :: ua, ub
        integer, intent(out) :: deg
        real(dp), dimension(0:3), intent(out) :: c
        integer :: j, n0
        n0 = piece_nodes(1,ip)
        deg = piece_nodes(2,ip) - n0
        ua = gsd_unode(n0,k); ub = gsd_unode(piece_nodes(2,ip),k)
        c = 0d0
        do j = 0, deg
            c(j) = sum(vinv(j+1,1:deg+1,ip,k) * wn(n0:n0+deg))
        end do
    end subroutine piece_coefs

    !------------------------------------------------------------
    ! int w dN and int w^2 dN of bin k's state (profile lam, spike, us) over its right-moving (w > 0)
    ! and left-moving (w < 0) grains, per unit N, and the same with m dN per unit M, for the law through
    ! wn(1:gsd_nnode): P = (1N, 1M, 2N, 2M) for w > 0, Q likewise for w < 0 (Q1 <= 0 <= Q2).
    !------------------------------------------------------------
    pure subroutine gsd_flux_moments(k, lam, spike, us_in, wn, P, Q)
        integer, intent(in) :: k
        real(dp), intent(in) :: lam, us_in
        logical, intent(in) :: spike
        real(dp), dimension(1:4), intent(in) :: wn
        real(dp), dimension(1:4), intent(out) :: P, Q
        real(dp), dimension(0:3) :: c
        real(dp), dimension(0:6) :: cc, ints
        real(dp), dimension(1:2) :: norm, rc
        real(dp), dimension(1:4) :: knots
        real(dp) :: ua, ub, us, ws, u1, u2, sgn, f1, f2, p0, x0, x1, q0, q1, root, wp, wm
        integer :: ip, deg, i, j, nc, m, iv
        real(dp), dimension(0:0) :: idummy
        P = 0d0; Q = 0d0; ws = 0d0
        us = min(max(us_in, 1d0), gsd_uR(k))
        call int_pows(lam, 1d0, gsd_uR(k), 1, idummy); norm(1) = idummy(0)
        call int_pows(lam + 3d0, 1d0, gsd_uR(k), 1, idummy); norm(2) = idummy(0)
        do ip = 1, npiece
            call piece_coefs(k, ip, wn, ua, ub, deg, c)
            cc = 0d0
            do i = 0, deg
                do j = 0, deg
                    cc(i+j) = cc(i+j) + c(i) * c(j)
                end do
            end do
            if (.not. spike) then
                call critical_points(c, deg, ua, ub, nc, rc)
                knots(1) = ua
                knots(2) = merge(rc(1), ua, nc >= 1)
                knots(3) = merge(rc(2), knots(2), nc >= 2)
                knots(4) = ub
                do iv = 1, 3                                  ! the monotone parts
                    x0 = knots(iv); x1 = knots(iv+1)
                    if (x1 <= x0) cycle
                    q0 = poly(c, deg, x0); q1 = poly(c, deg, x1)
                    if (q0 * q1 < 0d0) then
                        root = root_in(c, deg, x0, x1, q0, q1)
                    else
                        root = x1
                    end if
                    do i = 1, 2                               ! the part's one-signed intervals
                        u1 = merge(x0, root, i == 1); u2 = merge(root, x1, i == 1)
                        if (u2 <= u1) cycle
                        sgn = poly(c, deg, 0.5d0 * (u1 + u2))
                        if (sgn == 0d0) cycle
                        do m = 1, 2
                            p0 = lam + 3d0 * dble(m - 1)
                            call int_pows(p0, u1, u2, 2 * deg + 1, ints(0:2*deg))
                            f1 = sum(c(0:deg) * ints(0:deg)) / norm(m)
                            f2 = sum(cc(0:2*deg) * ints(0:2*deg)) / norm(m)
                            if (sgn > 0d0) then
                                P(m) = P(m) + max(f1, 0d0); P(m+2) = P(m+2) + max(f2, 0d0)
                            else
                                Q(m) = Q(m) + min(f1, 0d0); Q(m+2) = Q(m+2) + max(f2, 0d0)
                            end if
                        end do
                    end do
                end do
            end if
            if (us >= ua .and. us <= ub) ws = poly(c, deg, us)
        end do
        if (spike) then                                       ! every grain at us: powers of w there
            wp = max(ws, 0d0); wm = min(ws, 0d0)
            P = (/wp, wp, wp * wp, wp * wp/)
            Q = (/wm, wm, wm * wm, wm * wm/)
        end if
    end subroutine gsd_flux_moments

    ! The law's max |w| over bin k, for the drift CFL: at the pieces' ends and critical points
    pure real(dp) function gsd_law_max_abs(k, wn)
        integer, intent(in) :: k
        real(dp), dimension(1:4), intent(in) :: wn
        real(dp), dimension(0:3) :: c
        real(dp), dimension(1:2) :: rc
        real(dp) :: ua, ub
        integer :: ip, deg, nc, i
        gsd_law_max_abs = 0d0
        do ip = 1, npiece
            call piece_coefs(k, ip, wn, ua, ub, deg, c)
            call critical_points(c, deg, ua, ub, nc, rc)
            gsd_law_max_abs = max(gsd_law_max_abs, abs(poly(c, deg, ua)), abs(poly(c, deg, ub)))
            do i = 1, nc
                gsd_law_max_abs = max(gsd_law_max_abs, abs(poly(c, deg, rc(i))))
            end do
        end do
    end function gsd_law_max_abs

    ! The mass-weighted mean u = a/a_min of bin k's state (for its mass-weighted stopping time)
    pure real(dp) function gsd_mass_mean_u(k, lam, spike, us)
        integer, intent(in) :: k
        real(dp), intent(in) :: lam, us
        logical, intent(in) :: spike
        real(dp), dimension(0:1) :: ints
        if (spike) then
            gsd_mass_mean_u = min(max(us, 1d0), gsd_uR(k))
        else
            call int_pows(lam + 3d0, 1d0, gsd_uR(k), 2, ints)
            gsd_mass_mean_u = ints(1) / ints(0)
        end if
    end function gsd_mass_mean_u

    !------------------------------------------------------------
    ! The parity test with the mirror (namelist gsd_kernel_test; tests/dust_gsd/kernel): reads states
    ! from gsd_kernel_test.in (a line with their number, then per state: bin, Ntilde, M and the
    ! gsd_nnode node values), writes per state lambda, spike, u_spike, P(1:4), Q(1:4) and the law's
    ! max |w| to gsd_kernel_test.out, and stops.
    !------------------------------------------------------------
    subroutine gsd_run_kernel_test()
        integer :: n, i, k, u_in, u_out
        real(dp) :: nt, m, lam, us
        real(dp), dimension(1:4) :: wn, P, Q
        logical :: spike
        open(newunit=u_in, file='gsd_kernel_test.in', status='old', action='read')
        open(newunit=u_out, file='gsd_kernel_test.out', status='replace', action='write')
        read(u_in,*) n
        do i = 1, n
            wn = 0d0
            read(u_in,*) k, nt, m, wn(1:gsd_nnode)
            call gsd_profile(k, nt, m, lam, spike, us)
            call gsd_flux_moments(k, lam, spike, us, wn, P, Q)
            write(u_out,'(I4,ES26.17E3,L3,11ES26.17E3)') k, lam, spike, us, P, Q, gsd_law_max_abs(k, wn), &
                & gsd_mass_mean_u(k, lam, spike, us)
        end do
        close(u_in); close(u_out)
        write(*,'(A,I6,A)') ' CALIMA GSD: kernel test written for', n, ' states (gsd_kernel_test.out)'
        call clean_stop()
    end subroutine gsd_run_kernel_test

end module dust_gsd_closure
