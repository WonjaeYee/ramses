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
!   step visits and cached for the step (gsd_vtable_new_law): thermal sputtering now, a growth law later.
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
    integer, parameter, public :: GSD_NPC = 4          ! sub-intervals per piece (the mirror's n_pieces)

    ! A chain's velocity table: the radii ta and their logs (fixed), the law's values tf at the points a
    ! step has visited (stamp(k) == now)
    type, public :: gsd_vtable_t
        real(dp), dimension(1:GSD_NTAB) :: ta = 0d0, lnta = 0d0, tf = 0d0
        integer, dimension(1:GSD_NTAB) :: stamp = 0
        integer :: now = 0
    end type gsd_vtable_t

    abstract interface
        ! the velocity da/dt [cm s^-1] at radius a [cm], ln a given
        real(dp) function gsd_law_iface(a, lna)
            import :: dp
            real(dp), intent(in) :: a, lna
        end function gsd_law_iface
    end interface
    public :: gsd_law_iface

    public :: gsd_vtable_init, gsd_vtable_new_law, gsd_advance, gsd_remap, gsd_realisable, gsd_bin_of

contains

    !------------------------------------------------------------
    ! vt <- the radii of the chain's velocity table: numpy.geomspace(0.3 a_min, 3 a_max, GSD_NTAB)
    !------------------------------------------------------------
    subroutine gsd_vtable_init(vt, ch)
        type(gsd_vtable_t), intent(out) :: vt
        type(gsd_chain_t), intent(in) :: ch
        real(dp) :: lo, hi, l0, l1, step
        integer :: k
        lo = ch%a_e(0) * 0.3d0
        hi = ch%a_e(ch%nb) * 3d0
        l0 = log10(lo); l1 = log10(hi)
        step = (l1 - l0) / dble(GSD_NTAB - 1)
        do k = 1, GSD_NTAB
            vt%ta(k) = 10d0**(dble(k - 1) * step + l0)
        end do
        vt%ta(1) = lo
        vt%ta(GSD_NTAB) = hi
        vt%lnta = log(vt%ta)
        vt%stamp = 0
        vt%now = 0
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
        n = GSD_NTAB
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
    ! _remap_pieces)
    !------------------------------------------------------------
    subroutine gsd_remap(ch, P, vt, law, dt, N1, M1, lost, oN, oM)
        type(gsd_chain_t), intent(in) :: ch
        type(gsd_pieces_t), intent(in) :: P
        type(gsd_vtable_t), intent(inout) :: vt
        procedure(gsd_law_iface) :: law
        real(dp), intent(in) :: dt
        real(dp), dimension(:), intent(out) :: N1, M1
        real(dp), intent(out) :: lost, oN, oM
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
