!################################################################
! dust_gsd_remap: size-space transport of the GSD's bins (NGSD=1). Grains move along da/dt = v(a); a
! grain at a ends a step at X(a). The bins' pieces (dust_gsd_pieces) are carried along those
! characteristics and cut at the fixed bin edges, their number and mass integrated analytically.
!
! - The velocity is tabulated on GSD_NTAB radii spaced geometrically over [0.3 a_min, 3 a_max] of the
!   chain (gsd_vtable_t, built once per chain) and is linear in a between them. gsd_advance follows a
!   grain exactly through that table, cell by cell: in a cell with v = v0 + g (a - a0) the grain moves as
!   x(t) = x + v(x) t expm1(g t)/(g t), so a step has no stiffness limit and a root of v (an equilibrium
!   radius) is approached, never crossed. Grains carried below the table vanish (0); above it they move
!   at the last point's velocity.
! - The velocity law is an argument (gsd_law_iface: v(a, ln a)), evaluated only at the table points a
!   step visits and cached for the step (gsd_vtable_new_law): thermal sputtering.
! - Growth (RAMSES process 3b, dust_gsd_exchange): v(a) = n G(a) - E(a) ('lebourlot12': min(n G, cap a/3) - E),
!   n the key element's density, which the exchange's root varies. G and E (gsd_ge_iface) are cached at the
!   visited points once per substep (tg, te, gstamp; gsd_vtable_new_growth), the velocity once per n
!   (gsd_vtable_set_n). The prepared remap (gsd_remap_prepare, once per substep per chain) holds every piece's
!   sub-interval nodes, their start cells in the table and the moments I_j = int u^(lam+j) du, j = 0..3, of every
!   sub-interval (by the geometric recurrence over a piece's nodes); gsd_remap_mass(n) is then the chain's mass
!   after dt (with what grew past its top, without what fell below it), the cubic of each sub-interval's image
!   from its moments (a fresh gsd_ip only where an image crosses the lowest edge), and gsd_remap_bins(n) the
!   binned remap at the root's n (a fresh gsd_ip only where an image crosses a bin edge).
! - gsd_remap: each piece's support is split into GSD_NPC sub-intervals, geometric in a, whose images
!   are taken linear in a; each image is cut at the bin edges. Grains below the chain are lost (their
!   mass is what the caller returns to the gas), grains above it are overflow. gsd_realisable then clips
!   round-off (bins with N <= 1e-30 sum(N) emptied, M into [N m_L, N m_R]).
!
! Mirror: pyCALIMA gsd.remap (velocity_table, remap, realisable), gsd._kernels (advance_one,
! advance), gsd.closures (remap_pieces, _remap_pieces).
!################################################################
module dust_gsd_remap
    use amr_parameters, only: dp
    use dust_gsd_pieces, only: gsd_chain_t, gsd_pieces_t, GSD_KP, GSD_NBMAX, gsd_ip, gsd_cubic_p, gsd_expm1, gsd_log1p
    implicit none
    private

    integer, parameter, public :: GSD_NTAB = 2000      ! the velocity table's radii (the mirror's table_points)
    ! ... with the field emission (the mirror's cell.EMISSION_TABLE_POINTS): its rate is a sawtooth in a, one tooth per
    ! step of Z_top, which 2000 points alias by up to 7 % in a bin's mass (graphite, 1e7 K)
    integer, parameter, public :: GSD_NTAB_EM = 20000
    integer, parameter, public :: GSD_NPC = 4          ! sub-intervals per piece (the mirror's n_pieces)
    integer, parameter :: GSD_NSUB = GSD_KP * GSD_NBMAX * GSD_NPC          ! sub-intervals of a chain's pieces
    integer, parameter :: GSD_NNOD = GSD_KP * GSD_NBMAX * (GSD_NPC + 1)    ! their nodes (and the spikes')

    ! A chain's velocity table of n radii (GSD_NTAB; the disruption law's field emission GSD_NTAB_EM): the radii ta and
    ! their logs (fixed), the law's values tf at the points a step has visited (stamp(k) == now). Growth: G and E at
    ! the points visited in this substep (gstamp(k) == gnow), the key density gn and the cap gcap (< 0: none) of the
    ! current velocity
    type, public :: gsd_vtable_t
        integer :: n = 0
        real(dp), dimension(:), allocatable :: ta, lnta, tf, tg, te
        integer, dimension(:), allocatable :: stamp, gstamp
        integer :: now = 0, gnow = 0
        real(dp) :: gn = 0d0, gcap = -1d0
    end type gsd_vtable_t

    ! The prepared remap of one chain's pieces (gsd_remap_prepare): nn nodes (radius x, start cell kc in the
    ! table: 0 below it, GSD_NTAB at or above its top; image xi at the key density n_img), and ns sub-intervals
    ! (or spikes): the node of the lower end (a sub-interval's upper end is the next node), the bin's lower edge
    ! aL, the piece's amplitude A and exponent lam, the ends' u = a/aL, and the moments mom(j) = int u^(lam+j) du
    ! over [up, uq] (a spike: its number in mom(0))
    type, public :: gsd_prep_t
        integer :: nn = 0, ns = 0
        real(dp), dimension(1:GSD_NNOD) :: x = 0d0, xi = 0d0
        integer, dimension(1:GSD_NNOD) :: kc = 0
        integer, dimension(1:GSD_NSUB) :: inod = 0
        logical, dimension(1:GSD_NSUB) :: sp = .false.
        real(dp), dimension(1:GSD_NSUB) :: aL = 0d0, A = 0d0, lam = 0d0, up = 0d0, uq = 0d0
        real(dp), dimension(0:3,1:GSD_NSUB) :: mom = 0d0
        real(dp) :: n_img = -huge(1d0)
    end type gsd_prep_t

    abstract interface
        ! the velocity da/dt [cm s^-1] at radius a [cm], ln a given
        real(dp) function gsd_law_iface(a, lna)
            import :: dp
            real(dp), intent(in) :: a, lna
        end function gsd_law_iface
    end interface
    public :: gsd_law_iface

    abstract interface
        ! growth (dust_gsd_exchange): G [cm s^-1 per cm^-3 of the key element] and E [cm s^-1] at radius a [cm]
        subroutine gsd_ge_iface(a, lna, G, E)
            import :: dp
            real(dp), intent(in) :: a, lna
            real(dp), intent(out) :: G, E
        end subroutine gsd_ge_iface
    end interface
    public :: gsd_ge_iface

    public :: gsd_vtable_init, gsd_vtable_new_law, gsd_advance, gsd_remap, gsd_realisable, gsd_bin_of
    public :: gsd_vtable_new_growth, gsd_vtable_set_n, gsd_vtable_max_v, gsd_remap_prepare, gsd_remap_mass, &
        & gsd_remap_bins

contains

    !------------------------------------------------------------
    ! vt <- the radii of the chain's velocity table: numpy.geomspace(0.3 a_min, 3 a_max, n), n = npts (default
    ! GSD_NTAB)
    !------------------------------------------------------------
    subroutine gsd_vtable_init(vt, ch, npts)
        type(gsd_vtable_t), intent(out) :: vt
        type(gsd_chain_t), intent(in) :: ch
        integer, intent(in), optional :: npts
        real(dp) :: lo, hi, l0, l1, step
        integer :: k, n
        n = GSD_NTAB
        if (present(npts)) n = npts
        vt%n = n
        allocate(vt%ta(n), vt%lnta(n), vt%tf(n), vt%tg(n), vt%te(n), vt%stamp(n), vt%gstamp(n))
        vt%tf = 0d0; vt%tg = 0d0; vt%te = 0d0
        lo = ch%a_e(0) * 0.3d0
        hi = ch%a_e(ch%nb) * 3d0
        l0 = log10(lo); l1 = log10(hi)
        step = (l1 - l0) / dble(n - 1)
        do k = 1, n
            vt%ta(k) = 10d0**(dble(k - 1) * step + l0)
        end do
        vt%ta(1) = lo
        vt%ta(n) = hi
        vt%lnta = log(vt%ta)
        vt%stamp = 0
        vt%now = 0
        vt%gstamp = 0
        vt%gnow = 0
    end subroutine gsd_vtable_init

    ! a new law (or a new cell): forget the cached values
    subroutine gsd_vtable_new_law(vt)
        type(gsd_vtable_t), intent(inout) :: vt
        vt%now = vt%now + 1
        if (vt%now == huge(vt%now)) then
            vt%stamp = 0
            vt%now = 1
        end if
    end subroutine gsd_vtable_new_law

    real(dp) function tab_v(vt, law, k)
        type(gsd_vtable_t), intent(inout) :: vt
        procedure(gsd_law_iface) :: law
        integer, intent(in) :: k
        if (vt%stamp(k) /= vt%now) then
            vt%tf(k) = law(vt%ta(k), vt%lnta(k))
            vt%stamp(k) = vt%now
        end if
        tab_v = vt%tf(k)
    end function tab_v

    ! expm1(z)/z, continuous at 0
    real(dp) function phi1(z)
        real(dp), intent(in) :: z
        if (abs(z) < 1d-8) then
            phi1 = 1d0 + 0.5d0 * z
        else
            phi1 = gsd_expm1(z) / z
        end if
    end function phi1

    !------------------------------------------------------------
    ! The radius after dt [s] of a grain now at x [cm] (0 if it fell below the table), through the table
    ! of law (the mirror's _kernels.advance_one)
    !------------------------------------------------------------
    real(dp) function gsd_advance(vt, law, x0, dt)
        type(gsd_vtable_t), intent(inout) :: vt
        procedure(gsd_law_iface) :: law
        real(dp), intent(in) :: x0, dt
        integer :: k, lo, hi, mid, it, n
        real(dp) :: x, t, a0, a1, f0, f1, g, fx, target, ft, z, tau
        logical :: up
        n = vt%n
        x = x0; t = dt
        if (x < vt%ta(1)) then
            gsd_advance = 0d0
            return
        end if
        if (x >= vt%ta(n)) then
            k = n
        else
            lo = 1; hi = n
            do while (hi - lo > 1)
                mid = (lo + hi) / 2
                if (vt%ta(mid) <= x) then
                    lo = mid
                else
                    hi = mid
                end if
            end do
            k = lo
        end if
        do it = 1, 4 * n + 8
            if (k >= n) then
                ! above the table: constant velocity of the last point
                x = x + tab_v(vt, law, n) * t
                gsd_advance = max(x, 0d0)
                if (.not. x > 0d0) gsd_advance = 0d0
                return
            end if
            a0 = vt%ta(k); a1 = vt%ta(k+1)
            f0 = tab_v(vt, law, k); f1 = tab_v(vt, law, k+1)
            g = (f1 - f0) / (a1 - a0)
            fx = f0 + g * (x - a0)
            if (fx == 0d0) then
                gsd_advance = x
                return
            end if
            up = fx > 0d0
            if (up) then
                target = a1; ft = f1
            else
                target = a0; ft = f0
            end if
            if (ft == 0d0 .or. ((ft > 0d0) .neqv. up)) then
                ! a root of v lies ahead in this cell: approach it, never cross
                gsd_advance = x + fx * t * phi1(g * t)
                return
            end if
            z = g * (target - x) / fx
            if (z <= -1d0) then
                ! the node's velocity is below round-off of x's: the edge is not reached (merged audit CODE B5)
                gsd_advance = x + fx * t * phi1(g * t)
                return
            end if
            if (abs(z) < 1d-8) then
                tau = (target - x) / fx
            else
                tau = gsd_log1p(z) / g
            end if
            if (tau >= t) then
                gsd_advance = x + fx * t * phi1(g * t)
                return
            end if
            t = t - tau
            x = target
            if (up) then
                k = k + 1
            else
                k = k - 1
                if (k < 1) then
                    gsd_advance = 0d0
                    return
                end if
            end if
        end do
        gsd_advance = x
    end function gsd_advance

    !------------------------------------------------------------
    ! The bin of radius x in the chain: 0 below its lowest edge, nb+1 at or above its top edge
    !------------------------------------------------------------
    integer function gsd_bin_of(ch, x)
        type(gsd_chain_t), intent(in) :: ch
        real(dp), intent(in) :: x
        integer :: lo, hi, mid
        if (x < ch%a_e(0)) then
            gsd_bin_of = 0
            return
        end if
        if (x >= ch%a_e(ch%nb)) then
            gsd_bin_of = ch%nb + 1
            return
        end if
        lo = 0; hi = ch%nb
        do while (hi - lo > 1)
            mid = (lo + hi) / 2
            if (ch%a_e(mid) <= x) then
                lo = mid
            else
                hi = mid
            end if
        end do
        gsd_bin_of = lo + 1
    end function gsd_bin_of

    !------------------------------------------------------------
    ! The pieces P of the chain's bins carried over dt along law: N1, M1 (before the round-off clip),
    ! the number lost below the chain, the number and mass above it (the mirror's remap_pieces and
    ! _remap_pieces); lost_spm: the mass, at the start, of the spikes lost below the chain (each leaves whole,
    ! at the moment it reaches the edge: a jump no shorter dt resolves, gsd_chain_duu)
    !------------------------------------------------------------
    subroutine gsd_remap(ch, P, vt, law, dt, N1, M1, lost, oN, oM, lost_spm)
        type(gsd_chain_t), intent(in) :: ch
        type(gsd_pieces_t), intent(in) :: P
        type(gsd_vtable_t), intent(inout) :: vt
        procedure(gsd_law_iface) :: law
        real(dp), intent(in) :: dt
        real(dp), dimension(:), intent(out) :: N1, M1
        real(dp), intent(out) :: lost, oN, oM
        real(dp), intent(out), optional :: lost_spm
        real(dp), dimension(0:GSD_NPC) :: nodes, X, tq
        real(dp) :: aL, lo, hi, ratio, Ai, li, pa, qa, Xp, Xq, up_, uq_, n_piece, s, d1, c0, x_hi, u_hi, x_lo, u_lo
        real(dp) :: x1, x2, u1, u2, mfac, Xd
        integer :: i, jj, k, j, j0, j1, nb

        nb = ch%nb
        mfac = ch%mfac
        do k = 0, GSD_NPC
            tq(k) = dble(k) / dble(GSD_NPC)
        end do
        N1(1:nb) = 0d0; M1(1:nb) = 0d0
        lost = 0d0; oN = 0d0; oM = 0d0
        if (present(lost_spm)) lost_spm = 0d0
        do i = 1, nb
            aL = ch%a_e(i-1)
            do jj = 1, GSD_KP
                if (P%n(jj,i) == 0d0) cycle
                lo = aL * P%u1(jj,i)
                hi = aL * P%u2(jj,i)
                ratio = 1d0
                if (lo > 0d0) ratio = hi / lo
                if (P%sp(jj,i)) then
                    Xd = gsd_advance(vt, law, lo, dt)
                    j = gsd_bin_of(ch, Xd)
                    if (j < 1 .or. Xd <= 0d0) then
                        lost = lost + P%n(jj,i)
                        if (present(lost_spm)) lost_spm = lost_spm + P%n(jj,i) * mfac * lo**3
                    else if (j > nb) then
                        oN = oN + P%n(jj,i)
                        oM = oM + P%n(jj,i) * mfac * Xd**3
                    else
                        N1(j) = N1(j) + P%n(jj,i)
                        M1(j) = M1(j) + P%n(jj,i) * mfac * Xd**3
                    end if
                    cycle
                end if
                do k = 0, GSD_NPC
                    nodes(k) = lo * ratio**tq(k)
                    X(k) = gsd_advance(vt, law, nodes(k), dt)
                end do
                Ai = P%A(jj,i)
                li = P%lam(jj,i)
                do k = 0, GSD_NPC - 1
                    pa = nodes(k); qa = nodes(k+1)
                    if (qa <= pa) cycle
                    Xp = X(k); Xq = X(k+1)
                    up_ = pa / aL; uq_ = qa / aL
                    if (Xq - Xp <= 1d-14 * max(Xq, 1d-300)) then
                        n_piece = Ai * gsd_ip(li, up_, uq_)
                        j = gsd_bin_of(ch, Xp)
                        if (j < 1 .or. Xp <= 0d0) then
                            lost = lost + n_piece
                        else if (j > nb) then
                            oN = oN + n_piece
                            oM = oM + n_piece * mfac * Xp**3
                        else
                            N1(j) = N1(j) + n_piece
                            M1(j) = M1(j) + n_piece * mfac * Xp**3
                        end if
                        cycle
                    end if
                    s = (Xq - Xp) / (qa - pa)
                    d1 = s * aL
                    c0 = Xp - s * pa
                    if (Xp < ch%a_e(0)) then
                        x_hi = min(Xq, ch%a_e(0))
                        u_hi = (pa + (x_hi - Xp) / s) / aL
                        lost = lost + Ai * gsd_ip(li, up_, u_hi)
                    end if
                    if (Xq > ch%a_e(nb)) then
                        x_lo = max(Xp, ch%a_e(nb))
                        u_lo = (pa + (x_lo - Xp) / s) / aL
                        oN = oN + Ai * gsd_ip(li, u_lo, uq_)
                        oM = oM + mfac * gsd_cubic_p(Ai, li, c0, d1, u_lo, uq_)
                    end if
                    j0 = max(gsd_bin_of(ch, Xp), 1)
                    j1 = min(gsd_bin_of(ch, Xq), nb)
                    do j = j0, j1
                        x1 = max(Xp, ch%a_e(j-1))
                        x2 = min(Xq, ch%a_e(j))
                        if (x2 <= x1) cycle
                        u1 = (pa + (x1 - Xp) / s) / aL
                        u2 = (pa + (x2 - Xp) / s) / aL
                        N1(j) = N1(j) + Ai * gsd_ip(li, u1, u2)
                        M1(j) = M1(j) + mfac * gsd_cubic_p(Ai, li, c0, d1, u1, u2)
                    end do
                end do
            end do
        end do
    end subroutine gsd_remap

    !------------------------------------------------------------
    ! Growth (dust_gsd_exchange). A new substep's G and E: forget the cached values
    !------------------------------------------------------------
    subroutine gsd_vtable_new_growth(vt)
        type(gsd_vtable_t), intent(inout) :: vt
        vt%gnow = vt%gnow + 1
        if (vt%gnow == huge(vt%gnow)) then
            vt%gstamp = 0
            vt%gnow = 1
        end if
    end subroutine gsd_vtable_new_growth

    ! the growth velocity at the key density n [cm^-3], cap [s^-1] ('lebourlot12'; < 0: none)
    subroutine gsd_vtable_set_n(vt, n, cap)
        type(gsd_vtable_t), intent(inout) :: vt
        real(dp), intent(in) :: n, cap
        vt%gn = n
        vt%gcap = cap
        call gsd_vtable_new_law(vt)
    end subroutine gsd_vtable_set_n

    ! the growth velocity at table point k: n G - E, or min(n G, cap a/3) - E (the mirror's CellLaw._growth)
    real(dp) function tab_g(vt, ge, k)
        type(gsd_vtable_t), intent(inout) :: vt
        procedure(gsd_ge_iface) :: ge
        integer, intent(in) :: k
        real(dp) :: g
        if (vt%stamp(k) /= vt%now) then
            if (vt%gstamp(k) /= vt%gnow) then
                call ge(vt%ta(k), vt%lnta(k), vt%tg(k), vt%te(k))
                vt%gstamp(k) = vt%gnow
            end if
            g = vt%gn * vt%tg(k)
            if (vt%gcap >= 0d0) g = min(g, vt%gcap * vt%ta(k) / 3d0)
            vt%tf(k) = g - vt%te(k)
            vt%stamp(k) = vt%now
        end if
        tab_g = vt%tf(k)
    end function tab_g

    ! max |v| of the current growth velocity over the table points in [lo, hi]: the exchange's gate
    real(dp) function gsd_vtable_max_v(vt, ge, lo, hi)
        type(gsd_vtable_t), intent(inout) :: vt
        procedure(gsd_ge_iface) :: ge
        real(dp), intent(in) :: lo, hi
        integer :: k
        gsd_vtable_max_v = 0d0
        do k = 1, vt%n
            if (vt%ta(k) < lo) cycle
            if (vt%ta(k) > hi) exit
            gsd_vtable_max_v = max(gsd_vtable_max_v, abs(tab_g(vt, ge, k)))
        end do
    end function gsd_vtable_max_v

    ! the cell of the table where x starts (gsd_advance's bisection): 0 below the table, GSD_NTAB at or above it
    integer function start_cell(vt, x)
        type(gsd_vtable_t), intent(in) :: vt
        real(dp), intent(in) :: x
        integer :: lo, hi, mid
        if (x < vt%ta(1)) then
            start_cell = 0
        else if (x >= vt%ta(vt%n)) then
            start_cell = vt%n
        else
            lo = 1; hi = vt%n
            do while (hi - lo > 1)
                mid = (lo + hi) / 2
                if (vt%ta(mid) <= x) then
                    lo = mid
                else
                    hi = mid
                end if
            end do
            start_cell = lo
        end if
    end function start_cell

    !------------------------------------------------------------
    ! gsd_advance under the growth velocity, from the start cell k0 of x0 (start_cell): the same walk
    !------------------------------------------------------------
    real(dp) function advance_g(vt, ge, x0, k0, dt)
        type(gsd_vtable_t), intent(inout) :: vt
        procedure(gsd_ge_iface) :: ge
        real(dp), intent(in) :: x0, dt
        integer, intent(in) :: k0
        integer :: k, it, n
        real(dp) :: x, t, a0, a1, f0, f1, g, fx, target, ft, z, tau
        logical :: up
        n = vt%n
        x = x0; t = dt
        if (k0 < 1) then
            advance_g = 0d0
            return
        end if
        k = k0
        do it = 1, 4 * n + 8
            if (k >= n) then
                x = x + tab_g(vt, ge, n) * t
                advance_g = max(x, 0d0)
                if (.not. x > 0d0) advance_g = 0d0
                return
            end if
            a0 = vt%ta(k); a1 = vt%ta(k+1)
            f0 = tab_g(vt, ge, k); f1 = tab_g(vt, ge, k+1)
            g = (f1 - f0) / (a1 - a0)
            fx = f0 + g * (x - a0)
            if (fx == 0d0) then
                advance_g = x
                return
            end if
            up = fx > 0d0
            if (up) then
                target = a1; ft = f1
            else
                target = a0; ft = f0
            end if
            if (ft == 0d0 .or. ((ft > 0d0) .neqv. up)) then
                advance_g = x + fx * t * phi1(g * t)
                return
            end if
            z = g * (target - x) / fx
            if (z <= -1d0) then
                ! the node's velocity is below round-off of x's: the edge is not reached (merged audit CODE B5)
                advance_g = x + fx * t * phi1(g * t)
                return
            end if
            if (abs(z) < 1d-8) then
                tau = (target - x) / fx
            else
                tau = gsd_log1p(z) / g
            end if
            if (tau >= t) then
                advance_g = x + fx * t * phi1(g * t)
                return
            end if
            t = t - tau
            x = target
            if (up) then
                k = k + 1
            else
                k = k - 1
                if (k < 1) then
                    advance_g = 0d0
                    return
                end if
            end if
        end do
        advance_g = x
    end function advance_g

    !------------------------------------------------------------
    ! The prepared remap R of the pieces P of chain ch in table vt (once per substep): the sub-interval nodes of
    ! every piece (gsd_remap's: lo ratio^(k/GSD_NPC)), their start cells, and the moments of each sub-interval,
    ! I_j(k) = int u^(lam+j) du over [u_k, u_k+1] = u1^p e^(p k h) expm1(p h)/p, p = lam + j + 1,
    ! h = ln(u2/u1)/GSD_NPC (h itself at p = 0): one exp and one expm1 per piece and exponent
    !------------------------------------------------------------
    subroutine gsd_remap_prepare(ch, P, vt, R)
        type(gsd_chain_t), intent(in) :: ch
        type(gsd_pieces_t), intent(in) :: P
        type(gsd_vtable_t), intent(in) :: vt
        type(gsd_prep_t), intent(inout) :: R
        real(dp), dimension(0:GSD_NPC) :: tq
        real(dp) :: aL, lo, hi, ratio, h, lu1, pp, e0, c, q, qk
        integer :: i, jj, k, j, i0, s0
        do k = 0, GSD_NPC
            tq(k) = dble(k) / dble(GSD_NPC)
        end do
        R%nn = 0; R%ns = 0
        R%n_img = -huge(1d0)
        do i = 1, ch%nb
            aL = ch%a_e(i-1)
            do jj = 1, GSD_KP
                if (P%n(jj,i) == 0d0) cycle
                lo = aL * P%u1(jj,i)
                hi = aL * P%u2(jj,i)
                if (P%sp(jj,i)) then
                    R%nn = R%nn + 1
                    R%x(R%nn) = lo
                    R%kc(R%nn) = start_cell(vt, lo)
                    R%ns = R%ns + 1
                    R%inod(R%ns) = R%nn
                    R%sp(R%ns) = .true.
                    R%aL(R%ns) = aL
                    R%mom(:,R%ns) = 0d0
                    R%mom(0,R%ns) = P%n(jj,i)
                    cycle
                end if
                ratio = 1d0
                if (lo > 0d0) ratio = hi / lo
                i0 = R%nn + 1
                do k = 0, GSD_NPC
                    R%nn = R%nn + 1
                    R%x(R%nn) = lo * ratio**tq(k)
                    R%kc(R%nn) = start_cell(vt, R%x(R%nn))
                end do
                s0 = R%ns
                do k = 0, GSD_NPC - 1
                    R%ns = R%ns + 1
                    R%inod(R%ns) = i0 + k
                    R%sp(R%ns) = .false.
                    R%aL(R%ns) = aL
                    R%A(R%ns) = P%A(jj,i)
                    R%lam(R%ns) = P%lam(jj,i)
                    R%up(R%ns) = R%x(i0 + k) / aL
                    R%uq(R%ns) = R%x(i0 + k + 1) / aL
                end do
                h = log(P%u2(jj,i) / P%u1(jj,i)) / dble(GSD_NPC)
                lu1 = log(P%u1(jj,i))
                do j = 0, 3
                    pp = P%lam(jj,i) + dble(j) + 1d0
                    if (pp == 0d0) then
                        do k = 1, GSD_NPC
                            R%mom(j, s0 + k) = h
                        end do
                    else
                        e0 = exp(pp * lu1)
                        c = gsd_expm1(pp * h) / pp
                        q = 1d0 + pp * c
                        qk = 1d0
                        do k = 1, GSD_NPC
                            R%mom(j, s0 + k) = e0 * qk * c
                            qk = qk * q
                        end do
                    end if
                end do
            end do
        end do
    end subroutine gsd_remap_prepare

    ! the images of R's nodes after dt at the key density n (the table's velocity set for n: gsd_vtable_set_n)
    subroutine prep_images(R, vt, ge, n, dt)
        type(gsd_prep_t), intent(inout) :: R
        type(gsd_vtable_t), intent(inout) :: vt
        procedure(gsd_ge_iface) :: ge
        real(dp), intent(in) :: n, dt
        integer :: k
        do k = 1, R%nn
            R%xi(k) = advance_g(vt, ge, R%x(k), R%kc(k), dt)
        end do
        R%n_img = n
    end subroutine prep_images

    !------------------------------------------------------------
    ! The chain's grain mass [g cm^-3] after dt at the key density n (gsd_vtable_set_n done for n): every
    ! sub-interval's image mass from its moments, less the part below the chain's lowest edge (lost), with what
    ! grew past its top (the mirror's M.sum() + overflow_M, before the round-off clip)
    !------------------------------------------------------------
    real(dp) function gsd_remap_mass(ch, R, vt, ge, n, dt)
        type(gsd_chain_t), intent(in) :: ch
        type(gsd_prep_t), intent(inout) :: R
        type(gsd_vtable_t), intent(inout) :: vt
        procedure(gsd_ge_iface) :: ge
        real(dp), intent(in) :: n, dt
        real(dp) :: tot, Xp, Xq, pa, qa, s, d1, c0, x_hi, u_hi, mfac, a0
        integer :: is, ip
        call prep_images(R, vt, ge, n, dt)
        mfac = ch%mfac
        a0 = ch%a_e(0)
        tot = 0d0
        do is = 1, R%ns
            ip = R%inod(is)
            Xp = R%xi(ip)
            if (R%sp(is)) then
                if (Xp >= a0 .and. Xp > 0d0) tot = tot + R%mom(0,is) * mfac * Xp**3
                cycle
            end if
            Xq = R%xi(ip + 1)
            pa = R%x(ip); qa = R%x(ip + 1)
            if (qa <= pa) cycle
            if (Xq - Xp <= 1d-14 * max(Xq, 1d-300)) then
                if (Xp >= a0 .and. Xp > 0d0) tot = tot + R%A(is) * R%mom(0,is) * mfac * Xp**3
                cycle
            end if
            if (Xq <= a0) cycle
            s = (Xq - Xp) / (qa - pa)
            d1 = s * R%aL(is)
            c0 = Xp - s * pa
            tot = tot + mfac * R%A(is) * (c0**3 * R%mom(0,is) + 3d0 * c0**2 * d1 * R%mom(1,is) &
                & + 3d0 * c0 * d1**2 * R%mom(2,is) + d1**3 * R%mom(3,is))
            if (Xp < a0) then
                x_hi = min(Xq, a0)
                u_hi = (pa + (x_hi - Xp) / s) / R%aL(is)
                tot = tot - mfac * gsd_cubic_p(R%A(is), R%lam(is), c0, d1, R%up(is), u_hi)
            end if
        end do
        gsd_remap_mass = tot
    end function gsd_remap_mass

    !------------------------------------------------------------
    ! The binned remap at the key density n (gsd_remap's N1, M1, lost, oN, oM, before the round-off clip): the
    ! images of the last gsd_remap_mass if it was at n, else new ones; a sub-interval whose image lies in one bin
    ! from its moments, one that crosses an edge by gsd_remap's cuts. lost_spm: as gsd_remap's, the mass at the
    ! start of the spikes lost below the chain (merged audit CODE B1: the exchange's jump, gsd_jump_m)
    !------------------------------------------------------------
    subroutine gsd_remap_bins(ch, R, vt, ge, n, dt, N1, M1, lost, oN, oM, lost_spm)
        type(gsd_chain_t), intent(in) :: ch
        type(gsd_prep_t), intent(inout) :: R
        type(gsd_vtable_t), intent(inout) :: vt
        procedure(gsd_ge_iface) :: ge
        real(dp), intent(in) :: n, dt
        real(dp), dimension(:), intent(out) :: N1, M1
        real(dp), intent(out) :: lost, oN, oM
        real(dp), intent(out), optional :: lost_spm
        real(dp) :: Xp, Xq, pa, qa, s, d1, c0, x_hi, u_hi, x_lo, u_lo, x1, x2, u1, u2, mfac, aL, Ai, li, n_piece
        integer :: is, ip, j, j0, j1, nb
        if (R%n_img /= n) then
            call gsd_vtable_set_n(vt, n, vt%gcap)
            call prep_images(R, vt, ge, n, dt)
        end if
        nb = ch%nb
        mfac = ch%mfac
        N1(1:nb) = 0d0; M1(1:nb) = 0d0
        lost = 0d0; oN = 0d0; oM = 0d0
        if (present(lost_spm)) lost_spm = 0d0
        do is = 1, R%ns
            ip = R%inod(is)
            Xp = R%xi(ip)
            if (R%sp(is)) then
                j = gsd_bin_of(ch, Xp)
                if (j < 1 .or. Xp <= 0d0) then
                    lost = lost + R%mom(0,is)
                    if (present(lost_spm)) lost_spm = lost_spm + R%mom(0,is) * mfac * R%x(ip)**3
                else if (j > nb) then
                    oN = oN + R%mom(0,is)
                    oM = oM + R%mom(0,is) * mfac * Xp**3
                else
                    N1(j) = N1(j) + R%mom(0,is)
                    M1(j) = M1(j) + R%mom(0,is) * mfac * Xp**3
                end if
                cycle
            end if
            Xq = R%xi(ip + 1)
            pa = R%x(ip); qa = R%x(ip + 1)
            if (qa <= pa) cycle
            aL = R%aL(is); Ai = R%A(is); li = R%lam(is)
            if (Xq - Xp <= 1d-14 * max(Xq, 1d-300)) then
                n_piece = Ai * R%mom(0,is)
                j = gsd_bin_of(ch, Xp)
                if (j < 1 .or. Xp <= 0d0) then
                    lost = lost + n_piece
                else if (j > nb) then
                    oN = oN + n_piece
                    oM = oM + n_piece * mfac * Xp**3
                else
                    N1(j) = N1(j) + n_piece
                    M1(j) = M1(j) + n_piece * mfac * Xp**3
                end if
                cycle
            end if
            s = (Xq - Xp) / (qa - pa)
            d1 = s * aL
            c0 = Xp - s * pa
            j0 = gsd_bin_of(ch, Xp)
            j1 = gsd_bin_of(ch, Xq)
            if (j0 == j1 .and. j0 >= 1 .and. j0 <= nb) then
                N1(j0) = N1(j0) + Ai * R%mom(0,is)
                M1(j0) = M1(j0) + mfac * Ai * (c0**3 * R%mom(0,is) + 3d0 * c0**2 * d1 * R%mom(1,is) &
                    & + 3d0 * c0 * d1**2 * R%mom(2,is) + d1**3 * R%mom(3,is))
                cycle
            end if
            if (Xp < ch%a_e(0)) then
                x_hi = min(Xq, ch%a_e(0))
                u_hi = (pa + (x_hi - Xp) / s) / aL
                lost = lost + Ai * gsd_ip(li, R%up(is), u_hi)
            end if
            if (Xq > ch%a_e(nb)) then
                x_lo = max(Xp, ch%a_e(nb))
                u_lo = (pa + (x_lo - Xp) / s) / aL
                oN = oN + Ai * gsd_ip(li, u_lo, R%uq(is))
                oM = oM + mfac * gsd_cubic_p(Ai, li, c0, d1, u_lo, R%uq(is))
            end if
            j0 = max(j0, 1)
            j1 = min(j1, nb)
            do j = j0, j1
                x1 = max(Xp, ch%a_e(j-1))
                x2 = min(Xq, ch%a_e(j))
                if (x2 <= x1) cycle
                u1 = (pa + (x1 - Xp) / s) / aL
                u2 = (pa + (x2 - Xp) / s) / aL
                N1(j) = N1(j) + Ai * gsd_ip(li, u1, u2)
                M1(j) = M1(j) + mfac * gsd_cubic_p(Ai, li, c0, d1, u1, u2)
            end do
        end do
    end subroutine gsd_remap_bins

    !------------------------------------------------------------
    ! Round-off clip after a remap: bins with N <= tiny emptied, the others' M held in [N m_L, N m_R]
    ! (tiny = 1e-30 times the remapped state's total number, as the mirror's remap)
    !------------------------------------------------------------
    subroutine gsd_realisable(ch, N, M, tiny)
        type(gsd_chain_t), intent(in) :: ch
        real(dp), dimension(:), intent(inout) :: N, M
        real(dp), intent(in) :: tiny
        integer :: i
        do i = 1, ch%nb
            if (N(i) > tiny) then
                M(i) = min(max(M(i), N(i) * ch%m_e(i-1)), N(i) * ch%m_e(i))
            else
                N(i) = 0d0
                M(i) = 0d0
            end if
        end do
    end subroutine gsd_realisable

end module dust_gsd_remap
