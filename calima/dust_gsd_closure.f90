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
! powers come from one pow per interval end and a recurrence. gsd_law_max_abs gives the law's maximum
! |w| over the bin, for the drift CFL.
!
! The drift's face loop uses the same arithmetic in three parts, so that nothing is computed twice
! (results identical to gsd_flux_moments to the bit): gsd_law_analyse splits a face's law into its
! one-signed intervals once for the four face states that cross it; gsd_state_init gives a state's
! normalisations and its powers at the bin's fixed knots (its top edge, and the centre node of the
! piecewise-linear law) once for the two faces it crosses; gsd_state_moments integrates one state over
! the intervals of one sign. The profile's table lookup goes through a guide (O(1), the bisection's
! interval) and a table of the intervals' slopes.
!
! Four shortcuts change the arithmetic at round-off (the cost study drift_cost_20261127):
! - a law whose nodes lie on one line in u to 1e-12 of max|w| (the Epstein drift and the test drifts,
!   which are linear in a, whatever gsd_drift_law) is integrated as that line, one piece of degree 1
!   with its zero in closed form;
! - u^(lambda+4) = u^(lambda+1) u^3: one pow per knot;
! - u_R^pe without pow: exp(pe ln u_R) with ln u_R in double-double and an inline exp (gsd_pow_uR), within
!   1 ulp of pow (0.4 % of the values differ, by 1 ulp);
! - one division per state (Montgomery's simultaneous inversion): the normalised integrals of a degree-1
!   piece, (u2^(pe+j) - u1^(pe+j)) / (pe + j) / norm for j = 0..2 and both moments, are the end powers'
!   differences times the state's g(j) = pe / ((pe + j) (u_R^pe - 1)), the six g from one reciprocal
!   (gsd_state_init); likewise the mass-weighted mean u. A state with pe + j within 1e-12 of 0 (the
!   logarithmic integrals) keeps the divisions, as does a piece of higher degree beyond j = 2.
!
! Everything is per bin, through the bins' bounds of dust_gsd: any set of bins uses it unchanged.
! gsd_kernel_test (namelist) checks this module against the mirror (tests/dust_gsd/kernel).
!################################################################
module dust_gsd_closure
    use amr_parameters, only: dp
    use, intrinsic :: ieee_arithmetic, only: ieee_fma
    use dust_gsd, only: gsd_nbin, gsd_rlo, gsd_rhi
    implicit none
    private

    integer, parameter :: GSD_NTAB = 257                  ! the beta(s) table's points (the mirror's)
    real(dp), parameter :: GSD_BETA_MAX = 150d0, GSD_LN_POWER_MAX = 300d0
    real(dp), dimension(1:GSD_NTAB,1:max(gsd_nbin,1)) :: tab_q = 0d0, tab_beta = 0d0
    real(dp), dimension(1:GSD_NTAB,1:max(gsd_nbin,1)) :: tab_slope = 0d0  ! (beta(i+1) - beta(i)) / (q(i+1) - q(i))
    ! the guide to the table (q is the same in every bin): tab_q(guide(j)) <= j/GSD_NGUIDE < tab_q(guide(j)+1)
    integer, parameter :: GSD_NGUIDE = 4096
    integer, dimension(0:GSD_NGUIDE) :: guide = 1
    real(dp), dimension(1:max(gsd_nbin,1)) :: ln_eta = 1d0             ! ln(m_max/m_min)
    real(dp), dimension(1:max(gsd_nbin,1)), public :: gsd_eta = 1d0      ! m_max/m_min
    real(dp), dimension(1:max(gsd_nbin,1)), public :: gsd_uR = 1d0       ! a_max/a_min
    real(dp), dimension(1:max(gsd_nbin,1)), public :: gsd_rlo13 = 1d0    ! r_lo^(1/3) = a_min/a_ref
    real(dp), dimension(1:max(gsd_nbin,1)) :: rsp_lo = 1d0, rsp_hi = 1d0  ! spike bounds on m_bar/m_min
    real(dp), dimension(1:max(gsd_nbin,1)) :: uR3 = 1d0                    ! (a_max/a_min)^3
    real(dp), dimension(1:max(gsd_nbin,1)) :: inv_uR_m1 = 1d0                ! 1/(u_R - 1)
    ! gsd_pow_uR: ln 2 and ln u_R in double-double, 2^(j/32) (j = 0..31) in double-double
    real(dp), parameter :: LN2_HI = 6.931471805599453094d-01, LN2_LO = 2.3190468138462996d-17
    real(dp), dimension(1:max(gsd_nbin,1)) :: ln_uR_hi = 0d0, ln_uR_lo = 0d0
    real(dp), dimension(0:31) :: exp2_hi = 1d0, exp2_lo = 0d0

    ! The drift law: its nodes (u = a/a_min, per bin) and pieces (first and last node), and per piece
    ! the inverse Vandermonde that gives the polynomial's coefficients from the node values
    integer, public :: gsd_nnode = 3                      ! values per bin: 3, or 4 for the cubic
    integer :: npiece = 2
    integer, dimension(1:2,1:2) :: piece_nodes = 0       ! (first node, last node) of each piece
    real(dp), dimension(1:4,1:max(gsd_nbin,1)), public :: gsd_unode = 1d0
    real(dp), dimension(1:4,1:max(gsd_nbin,1)) :: tnode = 0d0          ! (u_node - 1)/(u_R - 1), the line's test
    real(dp), dimension(1:4,1:4,1:2,1:max(gsd_nbin,1)) :: vinv = 0d0   ! (coefficient j, node, piece, bin)

    ! A face's law, analysed once for the four face states that cross it (gsd_law_analyse): its npc
    ! pieces' coefficients and its nint one-signed intervals [u1, u2] (piece ip, w > 0 if pos), in the
    ! order gsd_flux_moments sums them.
    ! No default initialisation (it would be redone at every intent(out)).
    type, public :: gsd_law_t
        integer :: nint, npc
        integer, dimension(1:2) :: deg
        real(dp), dimension(1:2) :: ua, ub
        real(dp), dimension(0:3,1:2) :: c
        real(dp), dimension(0:6,1:2) :: cc
        real(dp), dimension(1:12) :: u1, u2
        integer, dimension(1:12) :: ip
        logical, dimension(1:12) :: pos
    end type gsd_law_t

    ! A state's profile (lam, spike, us clamped into the bin) and, for m = 1, 2 (int dN, int m dN, p = lam,
    ! lam + 3): pe = p + 1, u^pe at the top edge (aR), and either (fast) g(j,m) = pe / ((pe + j) (aR - 1)),
    ! j = 0..2, from one division, or (not fast: some pe + j within 1e-12 of 0) the normalisation
    ! norm = int_1^uR u^p du (gsd_state_init)
    type, public :: gsd_state_t
        real(dp) :: lam, us
        logical :: spike, fast
        real(dp), dimension(1:2) :: pe, norm, aR
        real(dp), dimension(0:2,1:2) :: g
    end type gsd_state_t

    public :: gsd_closure_init, gsd_profile, gsd_flux_moments, gsd_law_max_abs, gsd_mass_mean_u, &
        & gsd_run_kernel_test, gsd_law_analyse, gsd_state_init, gsd_state_moments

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
            gsd_rlo13(k) = gsd_rlo(k)**(1d0/3d0)
            le = log(gsd_eta(k))
            ln_eta(k) = le
            inv_uR_m1(k) = 1d0 / (gsd_uR(k) - 1d0)
            call pow_uR_tables(k, gsd_uR(k))
            bm = min(GSD_BETA_MAX, GSD_LN_POWER_MAX / le)
            rsp_lo(k) = mean_ratio(-bm, le)
            rsp_hi(k) = mean_ratio(bm, le)
            do i = 1, GSD_NTAB
                q = 0.5d0 * (1d0 - cos(pi * dble(i-1) / dble(GSD_NTAB-1)))
                r = min(max(gsd_eta(k)**q, 1d0 + 1d-12), gsd_eta(k) * (1d0 - 1d-12))
                tab_q(i,k) = q
                tab_beta(i,k) = solve_beta(r, le, bm)
            end do
            do i = 1, GSD_NTAB - 1
                tab_slope(i,k) = (tab_beta(i+1,k) - tab_beta(i,k)) / (tab_q(i+1,k) - tab_q(i,k))
            end do
            gsd_unode(1:gsd_nnode,k) = gsd_uR(k)**t(1:gsd_nnode)
            tnode(1:gsd_nnode,k) = (gsd_unode(1:gsd_nnode,k) - 1d0) / (gsd_uR(k) - 1d0)
            uR3(k) = gsd_uR(k) * gsd_uR(k) * gsd_uR(k)
            do ip = 1, npiece
                n = piece_nodes(2,ip) - piece_nodes(1,ip) + 1
                call invert_vandermonde(gsd_unode(piece_nodes(1,ip):piece_nodes(2,ip),k), n, vinv(:,:,ip,k))
            end do
        end do
        if (gsd_nbin > 0) then
            ip = 1
            do i = 0, GSD_NGUIDE
                do while (ip < GSD_NTAB - 1)
                    if (tab_q(ip+1,1) > dble(i) / dble(GSD_NGUIDE)) exit
                    ip = ip + 1
                end do
                guide(i) = ip
            end do
        end if
        if (myid == 1 .and. gsd_nbin > 0) write(*,'(A,A,A,I2,A)') ' CALIMA GSD: drift law ', trim(law), ' (', &
            & gsd_nnode, ' drift values per bin)'
    end subroutine gsd_closure_init

    ! ---- double-double helpers, for the tables of gsd_pow_uR only (initialisation) ----
    ! s + e = a + b exactly
    pure subroutine dd_two_sum(a, b, s, e)
        real(dp), intent(in) :: a, b
        real(dp), intent(out) :: s, e
        real(dp) :: bb
        s = a + b; bb = s - a; e = (a - (s - bb)) + (b - bb)
    end subroutine dd_two_sum

    ! (ch, cl) = (ah, al) (bh, bl); outputs never aliased to inputs
    pure subroutine dd_mul(ah, al, bh, bl, ch, cl)
        real(dp), intent(in) :: ah, al, bh, bl
        real(dp), intent(out) :: ch, cl
        real(dp) :: p, e
        p = ah * bh; e = ieee_fma(ah, bh, -p) + (ah * bl + al * bh)
        ch = p + e; cl = e - (ch - p)
    end subroutine dd_mul

    ! (ch, cl) = (ah, al) + (bh, bl)
    pure subroutine dd_add(ah, al, bh, bl, ch, cl)
        real(dp), intent(in) :: ah, al, bh, bl
        real(dp), intent(out) :: ch, cl
        real(dp) :: s, e
        call dd_two_sum(ah, bh, s, e)
        e = e + (al + bl)
        ch = s + e; cl = e - (ch - s)
    end subroutine dd_add

    ! exp(xh + xl) in double-double (|x| < 700): x = n ln 2 + 1024 r, exp(r) by its Taylor series to r^12
    ! (|r| < 3.4e-4), squared ten times
    pure subroutine dd_exp(xh, xl, yh, yl)
        real(dp), intent(in) :: xh, xl
        real(dp), intent(out) :: yh, yl
        real(dp) :: th, tl, rh, rl, sh, sl, f, ph, pl
        integer :: n, i
        n = nint(xh / LN2_HI)
        call dd_mul(dble(n), 0d0, LN2_HI, LN2_LO, th, tl)
        call dd_add(xh, xl, -th, -tl, rh, rl)
        rh = rh / 1024d0; rl = rl / 1024d0
        f = 1d0
        do i = 2, 12
            f = f * dble(i)
        end do
        sh = 1d0 / f; sl = 0d0
        do i = 11, 0, -1
            f = f / dble(i + 1)                              ! i!
            call dd_mul(sh, sl, rh, rl, ph, pl)
            call dd_add(ph, pl, 1d0 / f, 0d0, sh, sl)
        end do
        do i = 1, 10
            call dd_mul(sh, sl, sh, sl, ph, pl)
            sh = ph; sl = pl
        end do
        yh = scale_pow2(n) * sh; yl = scale_pow2(n) * sl
    end subroutine dd_exp

    ! ln y in double-double: libm's log, refined by two Newton steps on dd_exp
    pure subroutine dd_log(y, lh, ll)
        real(dp), intent(in) :: y
        real(dp), intent(out) :: lh, ll
        real(dp) :: eh, el, dh, dl, th, tl
        integer :: it
        lh = log(y); ll = 0d0
        do it = 1, 2
            call dd_exp(lh, ll, eh, el)
            call dd_add(y, 0d0, -eh, -el, dh, dl)
            call dd_add(lh, ll, (dh + dl) / eh, 0d0, th, tl)
            lh = th; ll = tl
        end do
    end subroutine dd_log

    ! the tables of gsd_pow_uR: 2^(j/32), j = 0..31, and ln u_R of bin k, in double-double (gsd_closure_init)
    subroutine pow_uR_tables(k, uR)
        integer, intent(in) :: k
        real(dp), intent(in) :: uR
        real(dp) :: th, tl
        integer :: j
        do j = 0, 31
            call dd_mul(dble(j) / 32d0, 0d0, LN2_HI, LN2_LO, th, tl)
            call dd_exp(th, tl, exp2_hi(j), exp2_lo(j))
        end do
        call dd_log(uR, ln_uR_hi(k), ln_uR_lo(k))
    end subroutine pow_uR_tables

    ! ---- u_R^pe without pow (item 5): exp(pe ln u_R) with ln u_R in double-double (ln_uR_hi + ln_uR_lo), the
    ! product's rounding error kept (an fma), and an inline exp with 2^(j/32) in double-double (exp2_hi, exp2_lo):
    ! within ~1 ulp of pow. A plain exp(pe * log(u_R)) is |pe ln u_R| ulps off (up to ~300).
    pure real(dp) function gsd_pow_uR(k, pe)
        integer, intent(in) :: k
        real(dp), intent(in) :: pe
        real(dp) :: xh, xl
        xh = pe * ln_uR_hi(k)
        xl = ieee_fma(pe, ln_uR_hi(k), -xh) + pe * ln_uR_lo(k)
        gsd_pow_uR = fexp2(xh, xl)
    end function gsd_pow_uR

    ! exp(xh + xl), |xl| <= ulp(xh), |xh| <= 700: n = nearest(32 xh / ln 2), r = xh + xl - n ln2/32 (|r| <= ln2/64;
    ! n ln2/32 in two parts, the first through an fma), exp(r) - 1 by its degree-6 Taylor polynomial (truncation
    ! 3e-18), then times 2^(j/32) (double-double) and 2^m, n = 32 m + j
    pure real(dp) function fexp2(xh, xl)
        real(dp), intent(in) :: xh, xl
        real(dp), parameter :: INV_LN2_32 = 46.16624130844683d0
        real(dp), parameter :: LN2_32_HI = LN2_HI / 32d0, LN2_32_LO = LN2_LO / 32d0
        real(dp) :: x, fn, r, q, r2, qa, qb
        integer :: n, j
        x = min(max(xh, -700d0), 700d0)
        fn = anint(x * INV_LN2_32)
        n = int(fn)
        r = ieee_fma(-fn, LN2_32_HI, x)
        r = (r - fn * LN2_32_LO) + merge(xl, 0d0, x == xh)
        ! exp(r) - 1 to degree 6 (truncation 3e-18 relative), in Estrin's form (a short dependency chain)
        r2 = r * r
        qa = 0.5d0 + r * (1d0/6d0)
        qb = (1d0/24d0 + r * (1d0/120d0)) + r2 * (1d0/720d0)
        q = (r + r2 * qa) + (r2 * r2) * qb
        j = iand(n, 31)
        fexp2 = (exp2_hi(j) + ieee_fma(exp2_hi(j), q, exp2_lo(j) * (1d0 + q))) * scale_pow2((n - j) / 32)
    end function fexp2

    ! 2^m, |m| <= 1022, exactly
    pure real(dp) function scale_pow2(m)
        integer, intent(in) :: m
        scale_pow2 = transfer(ishft(int(m + 1023, 8), 52), 1d0)
    end function scale_pow2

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
    ! u (pyCALIMA gsd.drift._profile with tables; us = 1 when not a spike, where nothing uses it). An
    ! empty state gets the mid-bin profile.
    !------------------------------------------------------------
    pure subroutine gsd_profile(k, nt, m, lam, spike, us)
        integer, intent(in) :: k
        real(dp), intent(in) :: nt, m
        real(dp), intent(out) :: lam, us
        logical, intent(out) :: spike
        real(dp) :: r, q, beta
        integer :: lo
        if (nt > 0d0) then
            r = (m / nt) / gsd_rlo(k)
            spike = (r <= rsp_lo(k)) .or. (r >= rsp_hi(k))
        else
            r = 0.5d0 * (1d0 + gsd_eta(k))
            spike = .false.
        end if
        us = 1d0
        if (spike) us = min(max(r, 1d0), gsd_eta(k))**(1d0/3d0)
        r = min(max(r, rsp_lo(k)), rsp_hi(k))
        q = log(r) / ln_eta(k)
        ! linear interpolation in the table (np.interp)
        if (q <= tab_q(1,k)) then
            beta = tab_beta(1,k)
        else if (q >= tab_q(GSD_NTAB,k)) then
            beta = tab_beta(GSD_NTAB,k)
        else
            ! the interval tab_q(lo) <= q < tab_q(lo+1) (the bisection's), from the guide
            lo = guide(min(max(int(q * dble(GSD_NGUIDE)), 0), GSD_NGUIDE))
            do while (lo > 1)
                if (tab_q(lo,k) <= q) exit
                lo = lo - 1
            end do
            do while (lo < GSD_NTAB - 1)
                if (tab_q(lo+1,k) > q) exit
                lo = lo + 1
            end do
            beta = tab_slope(lo,k) * (q - tab_q(lo,k)) + tab_beta(lo,k)
        end if
        lam = 3d0 * beta + 2d0
    end subroutine gsd_profile

    ! int_u1^u2 u^(pe-1+j) du for j = 0..nj-1 from the end powers a1 = u1^pe, a2 = u2^pe, by recurrence
    ! (pyCALIMA pl2m.int_pow)
    pure subroutine int_pows(pe, u1, u2, a1_in, a2_in, nj, ints)
        real(dp), intent(in) :: pe, u1, u2, a1_in, a2_in
        integer, intent(in) :: nj
        real(dp), dimension(0:nj-1), intent(out) :: ints
        real(dp) :: a1, a2, e
        integer :: j
        a1 = a1_in; a2 = a2_in
        do j = 0, nj - 1
            e = pe + dble(j)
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
    pure subroutine gsd_flux_moments(k, lam, spike, us, wn, P, Q)
        integer, intent(in) :: k
        real(dp), intent(in) :: lam, us
        logical, intent(in) :: spike
        real(dp), dimension(1:4), intent(in) :: wn
        real(dp), dimension(1:4), intent(out) :: P, Q
        type(gsd_law_t) :: L
        type(gsd_state_t) :: st
        call gsd_law_analyse(k, wn, L)
        call gsd_state_init(k, lam, spike, us, st)
        call gsd_state_moments(k, st, L, .true., .true., P)
        call gsd_state_moments(k, st, L, .false., .true., Q)
    end subroutine gsd_flux_moments

    ! The law through wn(1:gsd_nnode) in bin k: its pieces' coefficients and the one-signed intervals
    ! (each piece split at its derivative's zeros into monotone parts, each part at its own zero). A law
    ! on one line in u (to 1e-12 of max|w|) is that line, one piece of degree 1 over the bin.
    pure subroutine gsd_law_analyse(k, wn, L)
        integer, intent(in) :: k
        real(dp), dimension(1:4), intent(in) :: wn
        type(gsd_law_t), intent(out) :: L
        real(dp), dimension(0:3) :: c
        real(dp), dimension(0:6) :: cc
        real(dp), dimension(1:2) :: rc
        real(dp), dimension(1:4) :: knots
        real(dp) :: ua, ub, u1, u2, sgn, x0, x1, q0, q1, root
        integer :: ip, deg, i, j, nc, iv
        real(dp) :: dev
        L%nint = 0
        dev = 0d0
        do i = 2, gsd_nnode - 1
            dev = max(dev, abs(wn(i) - (wn(1) + (wn(gsd_nnode) - wn(1)) * tnode(i,k))))
        end do
        if (dev <= 1d-12 * maxval(abs(wn(1:gsd_nnode)))) then
            L%npc = 1; L%deg(1) = 1; L%ua(1) = 1d0; L%ub(1) = gsd_uR(k)
            L%c(:,1) = 0d0; L%cc(:,1) = 0d0
            L%c(1,1) = (wn(gsd_nnode) - wn(1)) * inv_uR_m1(k)
            L%c(0,1) = wn(1) - L%c(1,1)
            L%cc(0,1) = L%c(0,1) * L%c(0,1); L%cc(1,1) = 2d0 * L%c(0,1) * L%c(1,1); L%cc(2,1) = L%c(1,1) * L%c(1,1)
            root = gsd_uR(k)
            if (wn(1) * wn(gsd_nnode) < 0d0) root = min(max(-L%c(0,1) / L%c(1,1), 1d0), gsd_uR(k))
            do i = 1, 2
                u1 = merge(1d0, root, i == 1); u2 = merge(root, gsd_uR(k), i == 1)
                if (u2 <= u1) cycle
                sgn = L%c(0,1) + L%c(1,1) * (0.5d0 * (u1 + u2))
                if (sgn == 0d0) cycle
                call add_interval(L, u1, u2, 1, sgn > 0d0)
            end do
            return
        end if
        L%npc = npiece
        do ip = 1, npiece
            call piece_coefs(k, ip, wn, ua, ub, deg, c)
            cc = 0d0
            do i = 0, deg
                do j = 0, deg
                    cc(i+j) = cc(i+j) + c(i) * c(j)
                end do
            end do
            L%ua(ip) = ua; L%ub(ip) = ub; L%deg(ip) = deg; L%c(:,ip) = c; L%cc(:,ip) = cc
            call critical_points(c, deg, ua, ub, nc, rc)
            knots(1) = ua
            knots(2) = merge(rc(1), ua, nc >= 1)
            knots(3) = merge(rc(2), knots(2), nc >= 2)
            knots(4) = ub
            do iv = 1, 3                                      ! the monotone parts
                x0 = knots(iv); x1 = knots(iv+1)
                if (x1 <= x0) cycle
                q0 = poly(c, deg, x0); q1 = poly(c, deg, x1)
                if (q0 * q1 < 0d0) then
                    root = root_in(c, deg, x0, x1, q0, q1)
                else
                    root = x1
                end if
                do i = 1, 2                                   ! the part's one-signed intervals
                    u1 = merge(x0, root, i == 1); u2 = merge(root, x1, i == 1)
                    if (u2 <= u1) cycle
                    sgn = poly(c, deg, 0.5d0 * (u1 + u2))
                    if (sgn == 0d0) cycle
                    call add_interval(L, u1, u2, ip, sgn > 0d0)
                end do
            end do
        end do
    end subroutine gsd_law_analyse

    ! One more one-signed interval of L
    pure subroutine add_interval(L, u1, u2, ip, pos)
        integer, intent(in) :: ip
        type(gsd_law_t), intent(inout) :: L
        real(dp), intent(in) :: u1, u2
        logical, intent(in) :: pos
        L%nint = L%nint + 1
        L%u1(L%nint) = u1; L%u2(L%nint) = u2; L%ip(L%nint) = ip; L%pos(L%nint) = pos
    end subroutine add_interval

    ! A state of bin k (profile lam, spike, us) with its normalisations and powers at the fixed knots;
    ! a spike needs none
    pure subroutine gsd_state_init(k, lam, spike, us, st)
        integer, intent(in) :: k
        real(dp), intent(in) :: lam, us
        logical, intent(in) :: spike
        type(gsd_state_t), intent(out) :: st
        integer :: m
        real(dp) :: e11, e12, e21, e22, d1, d2, prod, r1, r2
        st%lam = lam; st%spike = spike; st%us = min(max(us, 1d0), gsd_uR(k))
        st%pe = 1d0; st%norm = 1d0; st%aR = 1d0; st%fast = .false.
        if (spike) return
        st%pe(1) = lam + 1d0; st%pe(2) = (lam + 3d0) + 1d0
        st%aR(1) = gsd_pow_uR(k, st%pe(1))
        st%aR(2) = st%aR(1) * uR3(k)
        ! g(j,m) = pe(m) / ((pe(m) + j) (aR(m) - 1)), j = 0..2, from the one reciprocal of d1 d2, d_m = (aR(m) - 1)
        ! (pe(m) + 1) (pe(m) + 2); a pe + j within 1e-12 of 0 (a logarithmic integral) or an unsafe product keeps
        ! the divisions
        e11 = st%pe(1) + 1d0; e12 = st%pe(1) + 2d0; e21 = st%pe(2) + 1d0; e22 = st%pe(2) + 2d0
        d1 = (st%aR(1) - 1d0) * (e11 * e12); d2 = (st%aR(2) - 1d0) * (e21 * e22); prod = d1 * d2
        if (min(abs(st%pe(1)), abs(e11), abs(e12), abs(st%pe(2)), abs(e21), abs(e22)) >= 1d-12 .and. &
            & abs(prod) >= tiny(1d0) .and. abs(prod) <= huge(1d0)) then
            st%fast = .true.
            prod = 1d0 / prod
            r1 = d2 * prod; r2 = d1 * prod                      ! 1/d1, 1/d2
            st%g(0,1) = (e11 * e12) * r1; st%g(1,1) = (st%pe(1) * e12) * r1; st%g(2,1) = (st%pe(1) * e11) * r1
            st%g(0,2) = (e21 * e22) * r2; st%g(1,2) = (st%pe(2) * e22) * r2; st%g(2,2) = (st%pe(2) * e21) * r2
            return
        end if
        do m = 1, 2
            if (abs(st%pe(m)) < 1d-12) then
                st%norm(m) = log(gsd_uR(k) / 1d0)
            else
                st%norm(m) = (st%aR(m) - 1d0) / st%pe(m)
            end if
        end do
    end subroutine gsd_state_init

    ! u^pe(m) of state st at a knot u of bin k: the bin's edges' from st (1**x = 1 exactly), else pow
    pure subroutine knot_pows(k, st, u, a)
        integer, intent(in) :: k
        type(gsd_state_t), intent(in) :: st
        real(dp), intent(in) :: u
        real(dp), dimension(1:2), intent(out) :: a
        if (u == 1d0) then
            a = 1d0
        else if (u == gsd_uR(k)) then
            a = st%aR
        else
            a(1) = u**st%pe(1); a(2) = a(1) * (u * u * u)
        end if
    end subroutine knot_pows

    ! int w dN and int w^2 dN of state st over the analysed law L's right-moving (pos) or left-moving
    ! grains: R = (1N, 1M, 2N, 2M) as P or Q of gsd_flux_moments; with first = .false. only R(3:4)
    pure subroutine gsd_state_moments(k, st, L, pos, first, R)
        integer, intent(in) :: k
        type(gsd_state_t), intent(in) :: st
        type(gsd_law_t), intent(in) :: L
        logical, intent(in) :: pos, first
        real(dp), dimension(1:4), intent(out) :: R
        real(dp), dimension(0:6) :: ints
        real(dp), dimension(1:2) :: a1, a2
        real(dp) :: ws, f1, f2, u1, u2, b1, b2, F0, F1_, F2_, gn
        integer :: n, ip, deg, m
        R = 0d0
        if (st%spike) then                                    ! every grain at us: powers of w there
            ws = 0d0
            do ip = 1, L%npc
                if (st%us >= L%ua(ip) .and. st%us <= L%ub(ip)) ws = poly(L%c(:,ip), L%deg(ip), st%us)
            end do
            ws = merge(max(ws, 0d0), min(ws, 0d0), pos)
            R = (/ws, ws, ws * ws, ws * ws/)
            return
        end if
        f1 = 0d0
        do n = 1, L%nint
            if (L%pos(n) .neqv. pos) cycle
            ip = L%ip(n); deg = L%deg(ip)
            call knot_pows(k, st, L%u1(n), a1)
            call knot_pows(k, st, L%u2(n), a2)
            u1 = L%u1(n); u2 = L%u2(n)
            do m = 1, 2
                if (st%fast .and. deg == 1) then
                    ! the normalised integrals F_j = (u2^(pe+j) - u1^(pe+j)) g(j), no division
                    b1 = a1(m); b2 = a2(m)
                    F0 = (b2 - b1) * st%g(0,m)
                    b1 = b1 * u1; b2 = b2 * u2
                    F1_ = (b2 - b1) * st%g(1,m)
                    b1 = b1 * u1; b2 = b2 * u2
                    F2_ = (b2 - b1) * st%g(2,m)
                    if (first) f1 = L%c(0,ip) * F0 + L%c(1,ip) * F1_
                    f2 = L%cc(0,ip) * F0 + L%cc(1,ip) * F1_ + L%cc(2,ip) * F2_
                else if (st%fast) then
                    call int_pows(st%pe(m), u1, u2, a1(m), a2(m), 2 * deg + 1, ints(0:2*deg))
                    gn = st%g(0,m) * st%pe(m)                     ! 1/norm
                    if (first) f1 = sum(L%c(0:deg,ip) * ints(0:deg)) * gn
                    f2 = sum(L%cc(0:2*deg,ip) * ints(0:2*deg)) * gn
                else
                    call int_pows(st%pe(m), u1, u2, a1(m), a2(m), 2 * deg + 1, ints(0:2*deg))
                    if (first) f1 = sum(L%c(0:deg,ip) * ints(0:deg)) / st%norm(m)
                    f2 = sum(L%cc(0:2*deg,ip) * ints(0:2*deg)) / st%norm(m)
                end if
                if (pos) then
                    R(m) = R(m) + max(f1, 0d0); R(m+2) = R(m+2) + max(f2, 0d0)
                else
                    R(m) = R(m) + min(f1, 0d0); R(m+2) = R(m+2) + max(f2, 0d0)
                end if
            end do
        end do
    end subroutine gsd_state_moments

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
        real(dp) :: pe, a, den
        if (spike) then
            gsd_mass_mean_u = min(max(us, 1d0), gsd_uR(k))
        else
            ! (u_R^(pe+1) - 1) / (pe + 1) over (u_R^pe - 1) / pe, one division (the logarithmic cases keep two)
            pe = (lam + 3d0) + 1d0
            a = gsd_pow_uR(k, pe)
            den = (pe + 1d0) * (a - 1d0)
            if (abs(pe) >= 1d-12 .and. abs(pe + 1d0) >= 1d-12 .and. den /= 0d0) then
                gsd_mass_mean_u = (pe * (a * gsd_uR(k) - 1d0)) / den
            else
                call int_pows(pe, 1d0, gsd_uR(k), 1d0, a, 2, ints)
                gsd_mass_mean_u = ints(1) / ints(0)
            end if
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
        real(dp) :: nt, m, lam, us, um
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
            um = gsd_mass_mean_u(k, lam, spike, us)
            ! u_spike of every state, as the mirror's (gsd_profile gives it to spikes only)
            if (nt > 0d0) then
                us = min(max((m / nt) / gsd_rlo(k), 1d0), gsd_eta(k))**(1d0/3d0)
            else
                us = min(max(0.5d0 * (1d0 + gsd_eta(k)), 1d0), gsd_eta(k))**(1d0/3d0)
            end if
            write(u_out,'(I4,ES26.17E3,L3,11ES26.17E3)') k, lam, spike, us, P, Q, gsd_law_max_abs(k, wn), um
        end do
        close(u_in); close(u_out)
        write(*,'(A,I6,A)') ' CALIMA GSD: kernel test written for', n, ' states (gsd_kernel_test.out)'
        call clean_stop()
    end subroutine gsd_run_kernel_test

end module dust_gsd_closure
