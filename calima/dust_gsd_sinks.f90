!################################################################
! dust_gsd_sinks: size-dependent sinks of the GSD's bins (NGSD=1), per moment, and power-law deposits.
!
! A sink at rate k(a) [s^-1] removes grains where they are (the Coulomb explosion; later the freeze-out
! and the molecular carbon loss). Held fixed over a step its exact solution is dN/da(t + dt) =
! dN/da(t) exp(-k(a) dt), so each bin's number and mass survive by the number- and mass-weighted means
! of exp(-k dt) over the bin's pieces (dust_gsd_pieces): N' = int exp(-k dt) dN, M' = int m exp(-k dt) dN.
! exp(-k dt) is taken linear in u = a/a_L between GSD_NNODE + 1 nodes per bin and integrated exactly
! against each piece (second order in the node spacing; a constant k is exact). Where most survives the
! fraction is 1 minus the mean lost fraction (expm1), so a zero rate leaves the bin exactly as it was.
!
! gsd_deposit_power_law lays mass down as dN/da ~ a^-alpha between two radii, exactly per bin (the
! fragments of the explosion and, in process 4, of shattering).
!
! Mirror: pyCALIMA gsd.sinks (survival_weights, sink_per_moment, deposit_power_law) and gsd.closures
! (bin_weights, _piece_weights, _hat_into).
!################################################################
module dust_gsd_sinks
    use amr_parameters, only: dp
    use dust_gsd_pieces, only: gsd_chain_t, gsd_pieces_t, GSD_KP, gsd_ip, gsd_mom, gsd_expm1, gsd_np_interp
    implicit none
    private

    integer, parameter, public :: GSD_NNODE = 32       ! node intervals per bin (the mirror's N_NODES)

    public :: gsd_survival, gsd_sink_samples, gsd_deposit_power_law

contains

    !------------------------------------------------------------
    ! The fractions (fN, fM) of each bin's number and mass that survive a sink held over dt [s], whose
    ! rate at the GSD_NNODE + 1 nodes of bin i is k(0:GSD_NNODE, i) [s^-1]; empty bins return 1.
    ! The nodes are u = 1 + (u_R - 1) q/GSD_NNODE.
    !------------------------------------------------------------
    subroutine gsd_survival(ch, P, N, k, dt, fN, fM)
        type(gsd_chain_t), intent(in) :: ch
        type(gsd_pieces_t), intent(in) :: P
        real(dp), dimension(:), intent(in) :: N
        real(dp), dimension(0:,:), intent(in) :: k
        real(dp), intent(in) :: dt
        real(dp), dimension(:), intent(out) :: fN, fM
        real(dp), dimension(0:GSD_NNODE) :: u, w, kept, lostf
        real(dp) :: s, f_kept, f_lost, kk
        integer :: i, q, im
        do i = 1, ch%nb
            if (N(i) <= 0d0) then
                fN(i) = 1d0; fM(i) = 1d0
                cycle
            end if
            do q = 0, GSD_NNODE
                u(q) = 1d0 + (ch%uR(i) - 1d0) * (dble(q) * (1d0 / dble(GSD_NNODE)))
                kk = max(k(q,i), 0d0)
                kept(q) = exp(-kk * dt)
                lostf(q) = -gsd_expm1(-kk * dt)
            end do
            u(GSD_NNODE) = 1d0 + (ch%uR(i) - 1d0)
            do im = 1, 2
                call piece_weights(P, i, u, merge(0d0, 3d0, im == 1), w)
                s = sum(w)
                if (.not. s > 0d0) s = 1d0
                f_kept = sum(w * kept) / s
                f_lost = sum(w * lostf) / s
                if (f_kept < 0.5d0) then
                    s = f_kept
                else
                    s = 1d0 - f_lost
                end if
                s = min(max(s, 0d0), 1d0)
                if (im == 1) then
                    fN(i) = s
                else
                    fM(i) = s
                end if
            end do
        end do
    end subroutine gsd_survival

    !------------------------------------------------------------
    ! The rate k [s^-1] at the sink nodes of every bin from ns samples (a_s [cm], increasing; k_s [s^-1]):
    ! log-linear in a between them, constant beyond the first and last (the mirror's _explode)
    !------------------------------------------------------------
    subroutine gsd_sink_samples(ch, ns, a_s, k_s, k)
        type(gsd_chain_t), intent(in) :: ch
        integer, intent(in) :: ns
        real(dp), dimension(:), intent(in) :: a_s, k_s
        real(dp), dimension(0:,:), intent(out) :: k
        real(dp), dimension(1:ns) :: la, lk
        real(dp) :: u
        integer :: i, q
        la = log(a_s(1:ns))
        lk = log(max(k_s(1:ns), 1d-300))
        do i = 1, ch%nb
            do q = 0, GSD_NNODE
                u = 1d0 + (ch%uR(i) - 1d0) * (dble(q) * (1d0 / dble(GSD_NNODE)))
                if (q == GSD_NNODE) u = 1d0 + (ch%uR(i) - 1d0)
                k(q,i) = exp(gsd_np_interp(log(ch%a_e(i-1) * u), la, lk, ns))
            end do
        end do
    end subroutine gsd_sink_samples

    !------------------------------------------------------------
    ! The weights w(0:GSD_NNODE) over bin i's nodes u of the average of a quantity linear in u between
    ! them, under the measure u^extra dN of its pieces (extra 0: number, 3: mass); they sum to 1
    !------------------------------------------------------------
    subroutine piece_weights(P, i, u, extra, w)
        type(gsd_pieces_t), intent(in) :: P
        integer, intent(in) :: i
        real(dp), dimension(0:GSD_NNODE), intent(in) :: u
        real(dp), intent(in) :: extra
        real(dp), dimension(0:GSD_NNODE), intent(out) :: w
        real(dp) :: tot, wgt, pp, norm, a, b, h, i0, i1
        integer :: j, q
        w = 0d0
        tot = 0d0
        do j = 1, GSD_KP
            if (P%n(j,i) == 0d0) cycle
            if (P%sp(j,i)) then
                wgt = P%n(j,i) * P%u1(j,i)**extra
                call hat_into(w, u, P%u1(j,i), wgt)
                tot = tot + wgt
                cycle
            end if
            pp = P%lam(j,i) + extra
            wgt = P%n(j,i) * gsd_mom(P%lam(j,i), P%u1(j,i), P%u2(j,i), extra)
            norm = gsd_ip(pp, P%u1(j,i), P%u2(j,i))
            if (.not. norm > 0d0) cycle
            do q = 0, GSD_NNODE - 1
                a = max(u(q), P%u1(j,i))
                b = min(u(q+1), P%u2(j,i))
                if (b <= a) cycle
                h = u(q+1) - u(q)
                i0 = gsd_ip(pp, a, b)
                i1 = gsd_ip(pp + 1d0, a, b)
                w(q) = w(q) + wgt * (u(q+1) * i0 - i1) / h / norm
                w(q+1) = w(q+1) + wgt * (i1 - u(q) * i0) / h / norm
            end do
            tot = tot + wgt
        end do
        if (tot > 0d0) w = w / tot
    end subroutine piece_weights

    subroutine hat_into(w, u, ud, scale)
        real(dp), dimension(0:GSD_NNODE), intent(inout) :: w
        real(dp), dimension(0:GSD_NNODE), intent(in) :: u
        real(dp), intent(in) :: ud, scale
        integer :: j
        real(dp) :: t
        j = 0
        if (ud <= u(0)) then
            j = 0
        else if (ud >= u(GSD_NNODE)) then
            j = GSD_NNODE - 1
        else
            do while (j < GSD_NNODE - 1 .and. u(j+1) <= ud)
                j = j + 1
            end do
        end if
        t = min(max((ud - u(j)) / (u(j+1) - u(j)), 0d0), 1d0)
        w(j) = w(j) + scale * (1d0 - t)
        w(j+1) = w(j+1) + scale * t
    end subroutine hat_into

    !------------------------------------------------------------
    ! mass [g cm^-3] of grains with dN/da ~ a^-alpha on [a_lo, a_hi] [cm], per bin of the chain: dN, dM,
    ! and the mass below its lowest edge and above its top edge. alpha must not be 1 or 4.
    !------------------------------------------------------------
    subroutine gsd_deposit_power_law(ch, mass, a_lo, a_hi, alpha, dN, dM, below, above)
        type(gsd_chain_t), intent(in) :: ch
        real(dp), intent(in) :: mass, a_lo, a_hi, alpha
        real(dp), dimension(:), intent(out) :: dN, dM
        real(dp), intent(out) :: below, above
        real(dp) :: eN, eM, norm, x0, x1
        integer :: i, nb
        nb = ch%nb
        dN(1:nb) = 0d0; dM(1:nb) = 0d0
        below = 0d0; above = 0d0
        if (mass <= 0d0) return
        if (a_hi <= ch%a_e(0)) then
            below = mass
            return
        end if
        eN = 1d0 - alpha
        eM = 4d0 - alpha
        norm = mass * eM / (ch%mfac * (a_hi**eM - a_lo**eM))
        do i = 1, nb
            x0 = min(max(ch%a_e(i-1), a_lo), a_hi)
            x1 = min(max(ch%a_e(i), a_lo), a_hi)
            dN(i) = norm * (x1**eN - x0**eN) / eN
            dM(i) = norm * ch%mfac * (x1**eM - x0**eM) / eM
        end do
        if (a_lo < ch%a_e(0)) below = norm * ch%mfac * (min(ch%a_e(0), a_hi)**eM - a_lo**eM) / eM
        if (a_hi > ch%a_e(nb)) above = norm * ch%mfac * (a_hi**eM - max(ch%a_e(nb), a_lo)**eM) / eM
    end subroutine gsd_deposit_power_law

end module dust_gsd_sinks
