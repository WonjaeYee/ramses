!################################################################
! dust_gsd_collide: the two-moment grain-grain collision operator of a chain (NGSD=1), MPRK22 in time
! (the pyCALIMA mirror's gsd.collisions.collide).
!
! Each bin's grains are two nodes (dust_gsd_pieces gsd_nodes: half its number each, the lower at the mean
! mass of the lower half). The collision model (procedure pointers, set by the caller: dust_gsd_collisions
! for the run, McKinnon+18's test kernels in gsd_update_test) gives, for every pair of nodes p <= q, the rate
! coefficient of each channel and the products of one collision for each grain: a remnant (the merged grain,
! or the cratered target), and fragments dN/da ~ a^-alpha_f between two radii.
! - Pairs collide at r = K w_p w_q (half for p = q), removing one grain from each node; the products are
!   given to the two donor bins in proportion to their masses.
! - A remnant is spread uniformly in mass over the width of its parent nodes' intervals (bounded inside their
!   image) and split exactly over the bins; fragments are integrated exactly per bin (the partial end bins
!   exactly, the bins between by a difference array). Below the chain: the sink (collector 'remove', the gas)
!   or, with keep_small, grains at the lowest edge (McKinnon's tests). Above it: the overflow.
! - Mass that stays in its bin does not move (the flows' diagonal), and nor does the number of a bin's grains
!   that stay in it (netted in the number gains).
! The mass of the bins, the overflow and the sink is a conservative production-destruction system advanced
! by MPRK22 (Kopecz & Meister 2018): positive for any step and conservative to round-off. Number losses are
! Patankar-implicit, number gains follow the delivered mass. The steps adapt to errmax on the stage
! difference of both moments and on how far the number had to move to keep each bin's mean mass inside it.
!
! The exact gates (E1-E5 of the design, studies/ramses_p4_20261129): empty nodes and zero-rate channels are
! skipped (as the mirror); with gsd_coll_gate (default), a channel that over the whole call (dt) would move
! less than 1e-14 / n of the chain's number and of its mass (n: the channels with a positive rate) is
! skipped, so what the skipped channels would move over the call is at most 1e-14 of the chain's content.
! The number a collision moves is bounded by its two grains plus its products, at most (m_p + m_q)/m_e(0)
! grains in the chain (fragments are not lighter than the chain's lowest edge, or go to the sink).
! (Not relative to the gross collision rates, which include the grains that stay in their bin, 1e3-1e9 times
! the net rate; nor per MPRK22 step, which over 1e3 steps adds up beyond round-off: L2, 2026-11-29.)
!################################################################
module dust_gsd_collide
    use amr_parameters, only: dp
    use dust_gsd_pieces, only: gsd_chain_t, gsd_pieces_t, GSD_NBMAX, gsd_pieces, gsd_nodes, gsd_beta_warm, gsd_beta_reset, &
        & GSD_ALPHA_FRAG0, gsd_cbrt
    use dust_gsd_collisions, only: GSD_NCH, GSD_NPAIR_MAX
    implicit none
    private

    real(dp), parameter, public :: GSD_COLL_ERRMAX = 1d-3, GSD_COLL_ATOL = 1d-8
    integer, parameter, public :: GSD_COLL_MAXSTEPS = 100000
    real(dp), parameter :: GATE_EPS = 1d-14
    integer, parameter :: NP_MAX = 2 * GSD_NBMAX

    ! The collision model of the next call: nodes (np, a [cm], m [g]); the rate coefficients K(1:nch)
    ! [cm^3 s^-1] of pair (p, q) in slot ip; the products of channel c of that pair (dust_gsd_collisions)
    abstract interface
        subroutine nodes_iface(np, a, m)
            import :: dp
            integer, intent(in) :: np
            real(dp), dimension(:), intent(in) :: a, m
        end subroutine nodes_iface
        subroutine rates_iface(p, q, ip, nch, K)
            import :: dp
            integer, intent(in) :: p, q, ip
            integer, intent(out) :: nch
            real(dp), dimension(:), intent(out) :: K
        end subroutine rates_iface
        subroutine products_iface(p, q, ip, c, rem, frag, ahi, alo)
            import :: dp
            integer, intent(in) :: p, q, ip, c
            real(dp), dimension(2), intent(out) :: rem, frag, ahi, alo
        end subroutine products_iface
    end interface
    procedure(nodes_iface), pointer, public :: gsd_model_nodes => null()
    procedure(rates_iface), pointer, public :: gsd_model_rates => null()
    procedure(products_iface), pointer, public :: gsd_model_products => null()

    logical, public :: gsd_coll_gate = .true.             ! the E3 gate (gsd_update_test switches it)
    integer(kind=8), public :: gsd_coll_nskip = 0         ! channels the gate skipped

    ! the pair sum's work arrays (pairs in the order visited, their rates)
    integer :: npair = 0
    integer, dimension(1:GSD_NPAIR_MAX) :: pp, qq, pnc
    real(dp), dimension(1:GSD_NCH,1:GSD_NPAIR_MAX) :: rr

    public :: gsd_collide, gsd_coll_terms

contains

    !------------------------------------------------------------
    ! One chain over dt [s] (the mirror's collide, errmax and atol its defaults unless given).
    ! in:    ch, dt, keep_small (fragments below the chain kept as grains at its lowest edge; else the sink),
    !        alpha_f (the fragments' dN/da ~ a^-alpha_f; not 1 or 4), errmax, atol
    ! inout: N(1:nb) [cm^-3], M(1:nb) [g cm^-3]
    ! out:   oN, oM (grown past the chain's top [cm^-3], [g cm^-3]), sinkM (fragments below it [g cm^-3]),
    !        nsteps, nforced (steps at the smallest step, 1e-12 dt, with the error above errmax), worst (their
    !        largest error), ok (false: GSD_COLL_MAXSTEPS steps did not reach dt; N, M then unchanged)
    !------------------------------------------------------------
    subroutine gsd_collide(ch, N, M, dt, keep_small, alpha_f, errmax, atol, oN, oM, sinkM, nsteps, nforced, &
            & worst, ok)
        type(gsd_chain_t), intent(in) :: ch
        real(dp), dimension(:), intent(inout) :: N, M
        real(dp), intent(in) :: dt, alpha_f, errmax, atol
        logical, intent(in) :: keep_small
        real(dp), intent(out) :: oN, oM, sinkM, worst
        integer, intent(out) :: nsteps, nforced
        logical, intent(out) :: ok
        integer :: nb, nz, k
        real(dp) :: t, h, tiny, err, fac, oN2, sz, sN
        logical :: have0
        real(dp), dimension(0:GSD_NBMAX+1) :: z, z1, z2, th, scale_z
        real(dp), dimension(0:GSD_NBMAX-1) :: Nc, N1, N2, N2h, M1, M2h, L0, L1, Lm, scale_N
        real(dp), dimension(0:GSD_NBMAX+1,0:GSD_NBMAX-1) :: F0, F1, Fm
        real(dp), dimension(0:GSD_NBMAX,0:GSD_NBMAX-1) :: H0, H1, Hm
        nb = ch%nb
        nz = nb + 2
        ok = .true.
        call gsd_beta_reset()
        gsd_beta_warm = .true.
        nsteps = 0; nforced = 0; worst = 0d0
        oN = 0d0; oM = 0d0; sinkM = 0d0
        Nc(0:nb-1) = N(1:nb)
        z(0:nb-1) = M(1:nb)
        call hold_mean_mass(ch, Nc, z(0:nb-1), 1d-30 * max(sum(Nc(0:nb-1)), 1d-300))
        z(nb) = 0d0; z(nb+1) = 0d0
        t = 0d0
        h = dt
        have0 = .false.
        do while (t < dt * (1d0 - 1d-12))
            if (nsteps >= GSD_COLL_MAXSTEPS) then
                ok = .false.
                gsd_beta_warm = .false.
                return
            end if
            h = min(h, dt - t)
            tiny = 1d-30 * max(sum(Nc(0:nb-1)), 1d-300)
            ! the old state's terms (kept from a rejected attempt: the state has not changed)
            if (.not. have0) call gsd_coll_terms(ch, Nc(0:nb-1), z(0:nb-1), keep_small, alpha_f, dt, F0, L0, H0)
            have0 = .true.
            if (.not. (any(F0(0:nz-1,0:nb-1) /= 0d0) .or. any(L0(0:nb-1) /= 0d0))) exit
            ! stage 1 (first order): the rates at the old state
            call patankar(nz, nb, z, z, F0, h, z1)
            do k = 0, nz - 1
                th(k) = 0d0
                if (z(k) > 0d0) th(k) = z1(k) / z(k)
            end do
            call number(nb, Nc, Nc, th, L0, H0, h, N1, oN2)
            M1(0:nb-1) = z1(0:nb-1)
            call hold_mean_mass(ch, N1, M1, tiny)
            ! stage 2: the mean of the rates, denominators at stage 1
            call gsd_coll_terms(ch, N1(0:nb-1), M1(0:nb-1), keep_small, alpha_f, dt, F1, L1, H1)
            z1(0:nb-1) = M1(0:nb-1)
            Fm(0:nz-1,0:nb-1) = 0.5d0 * (F0(0:nz-1,0:nb-1) + F1(0:nz-1,0:nb-1))
            Lm(0:nb-1) = 0.5d0 * (L0(0:nb-1) + L1(0:nb-1))
            Hm(0:nb,0:nb-1) = 0.5d0 * (H0(0:nb,0:nb-1) + H1(0:nb,0:nb-1))
            call patankar(nz, nb, z, z1, Fm, h, z2)
            do k = 0, nz - 1
                th(k) = 0d0
                if (z1(k) > 0d0) th(k) = z2(k) / z1(k)
            end do
            call number(nb, Nc, N1, th, Lm, Hm, h, N2, oN2)
            N2h(0:nb-1) = N2(0:nb-1)
            M2h(0:nb-1) = z2(0:nb-1)
            call hold_mean_mass(ch, N2h, M2h, tiny)
            ! the error: both moments' stage difference and the move that held the mean masses
            sz = atol * max(sum(z(0:nz-1)), 1d-300)
            sN = atol * max(sum(Nc(0:nb-1)), 1d-300)
            err = 0d0
            do k = 0, nz - 1
                scale_z(k) = max(max(z(k), z2(k)), sz)
                err = max(err, abs(z2(k) - z1(k)) / scale_z(k))
            end do
            do k = 0, nb - 1
                scale_N(k) = max(max(Nc(k), N2(k)), sN)
                err = max(err, abs(N2(k) - N1(k)) / scale_N(k))
                if (M2h(k) > 0d0) err = max(err, abs(N2h(k) - N2(k)) / scale_N(k))
            end do
            if (err <= errmax .or. h <= 1d-12 * dt) then
                if (err > errmax) then
                    nforced = nforced + 1
                    worst = max(worst, err)
                end if
                t = t + h
                nsteps = nsteps + 1
                Nc(0:nb-1) = N2h(0:nb-1)
                z(0:nb-1) = M2h(0:nb-1)
                z(nb:nb+1) = z2(nb:nb+1)
                oN = oN + oN2
                have0 = .false.
            end if
            fac = 0.9d0 * sqrt(errmax / max(err, 1d-300))
            h = h * min(5d0, max(0.2d0, fac))
        end do
        N(1:nb) = Nc(0:nb-1)
        M(1:nb) = z(0:nb-1)
        oM = z(nb)
        sinkM = z(nb+1)
        gsd_beta_warm = .false.
    end subroutine gsd_collide

    !------------------------------------------------------------
    ! The collision terms of a chain at (N, M) (the mirror's _terms, one node rule: median): mass flows
    ! F(k, i) [g cm^-3 s^-1] from donor bin i to receiver k (0:nb-1 bins, nb overflow, nb+1 sink), number
    ! losses L(i) and number gains H(k, i) (k = nb: overflow) [cm^-3 s^-1]; bins, nodes and donors 0-based.
    ! hgate [s]: the time the gate measures the channels' effect over (collide: the call's dt; <= 0: no gate).
    !------------------------------------------------------------
    subroutine gsd_coll_terms(ch, N, M, keep_small, alpha_f, hgate, F, L, H)
        type(gsd_chain_t), intent(in) :: ch
        real(dp), dimension(0:), intent(in) :: N, M
        logical, intent(in) :: keep_small
        real(dp), intent(in) :: alpha_f, hgate
        real(dp), dimension(0:,0:), intent(out) :: F, H
        real(dp), dimension(0:), intent(out) :: L
        type(gsd_pieces_t) :: Pc
        real(dp), dimension(1:2,1:GSD_NBMAX) :: mn, wn, wid2
        real(dp), dimension(0:NP_MAX-1) :: mf, wf
        real(dp), dimension(1:NP_MAX) :: af, mf1
        real(dp), dimension(0:GSD_NBMAX,0:GSD_NBMAX-1) :: D
        real(dp), dimension(0:GSD_NBMAX,0:1) :: wid
        real(dp), dimension(0:GSD_NBMAX) :: GM, GN
        real(dp), dimension(1:GSD_NCH) :: K
        real(dp), dimension(2) :: rem, frag, ahi, alo
        real(dp), dimension(2) :: geo_m, geo_a
        real(dp) :: pi, eM, eN, mfac, fac, r, thrN, thrM, mp, mq, fp, fq, mr, hw, mfr
        real(dp) :: m_own, w_own, l_own, m_oth, w_oth, l_oth, s_own, s_oth, lop, loq, acc
        real(dp) :: lo_last, Llo_last, PloM_last, PloN_last
        integer :: nb, np, p, q, i, ia, j, jb, c, nc, kk, st, ncount, ii, jj
        integer :: jl
        nb = ch%nb
        np = 2 * nb
        pi = acos(-1d0)
        F(0:nb+1,0:nb-1) = 0d0
        L(0:nb-1) = 0d0
        H(0:nb,0:nb-1) = 0d0
        D(0:nb,0:nb-1) = 0d0
        call gsd_pieces(ch, N(0:nb-1), M(0:nb-1), Pc)
        call gsd_nodes(ch, N(0:nb-1), M(0:nb-1), Pc, mn, wn, wid2)
        do i = 0, nb - 1
            wid(i,0) = wid2(1,i+1); wid(i,1) = wid2(2,i+1)
            do ia = 0, 1
                mf(2*i+ia) = mn(ia+1,i+1)
                wf(2*i+ia) = wn(ia+1,i+1)
                mf1(2*i+ia+1) = mf(2*i+ia)
                af(2*i+ia+1) = gsd_cbrt(3d0 * mf(2*i+ia) / (4d0 * pi * ch%rho))
            end do
        end do
        call gsd_model_nodes(np, af, mf1)
        eM = 4d0 - alpha_f
        eN = 1d0 - alpha_f
        mfac = 4d0 / 3d0 * pi * ch%rho
        if (alpha_f == GSD_ALPHA_FRAG0) then
            GM(0:nb) = ch%GM0(0:nb)
            GN(0:nb) = ch%GN0(0:nb)
        else
            do kk = 0, nb
                GM(kk) = ch%a_e(kk)**eM
                GN(kk) = ch%a_e(kk)**eN
            end do
        end if
        lo_last = -1d0; Llo_last = 0d0; PloM_last = 0d0; PloN_last = 0d0
        geo_m = ch%geo_m
        geo_a = ch%geo_a
        ! pass 1: every pair's channel rates
        npair = 0
        ncount = 0
        do p = 0, np - 1
            if (wf(p) <= 0d0) cycle
            do q = p, np - 1
                if (wf(q) <= 0d0) cycle
                npair = npair + 1
                pp(npair) = p; qq(npair) = q
                call gsd_model_rates(p + 1, q + 1, npair, nc, K)
                pnc(npair) = nc
                fac = 1d0
                if (q == p) fac = 0.5d0
                do c = 1, nc
                    r = fac * K(c) * wf(p) * wf(q)
                    rr(c,npair) = r
                    if (r > 0d0) ncount = ncount + 1
                end do
            end do
        end do
        thrN = 0d0; thrM = 0d0
        if (gsd_coll_gate .and. ncount > 0 .and. hgate > 0d0) then
            thrN = GATE_EPS * sum(N(0:nb-1)) / (hgate * dble(ncount))
            thrM = GATE_EPS * sum(M(0:nb-1)) / (hgate * dble(ncount))
        end if
        ! pass 2: the losses and the products' deposits
        do kk = 1, npair
            p = pp(kk); q = qq(kk)
            i = p / 2; ia = mod(p, 2)
            j = q / 2; jb = mod(q, 2)
            mp = mf(p); mq = mf(q)
            fp = mp / (mp + mq)
            fq = 1d0 - fp
            lop = node_lo(i, ia); loq = node_lo(j, jb)
            do c = 1, pnc(kk)
                r = rr(c,kk)
                if (.not. r > 0d0) cycle
                if (r * (2d0 + (mp + mq) / ch%m_e(0)) < thrN .and. r * (mp + mq) < thrM) then
                    gsd_coll_nskip = gsd_coll_nskip + 1
                    cycle
                end if
                L(i) = L(i) + r
                L(j) = L(j) + r
                call gsd_model_products(p + 1, q + 1, kk, c, rem, frag, ahi, alo)
                do st = 1, 2
                    mr = rem(st)
                    if (mr > 0d0) then
                        if (st == 1) then
                            m_own = mp; w_own = wid(i,ia); l_own = lop; m_oth = mq; w_oth = wid(j,jb); l_oth = loq
                        else
                            m_own = mq; w_own = wid(j,jb); l_own = loq; m_oth = mp; w_oth = wid(i,ia); l_oth = lop
                        end if
                        s_own = min(mr / m_own, 1d0)
                        s_oth = max(0d0, min((mr - m_own) / m_oth, 1d0))
                        hw = bounded_hw(0.5d0 * (w_own * s_own + w_oth * s_oth), mr, l_own * s_own + l_oth * s_oth, &
                            & (l_own + w_own) * s_own + (l_oth + w_oth) * s_oth)
                        call deposit_segment(i, j, fp, fq, r, mr, hw)
                    end if
                    mfr = frag(st)
                    if (mfr > 0d0) call fragments(i, j, fp, fq, r, mfr, alo(st), ahi(st))
                end do
            end do
        end do
        ! the full-bin fragment deposits from the difference array; mass staying in its bin does not move. Each
        ! donor's running sum stops at its last entry, where the exact sum returns to zero, and only positive sums
        ! deposit: the round-off residual of the sum (~1e-16 of the donor's fragment flow) would otherwise flow, with
        ! either sign, into every bin past the fragments' range (the mirror's _finish, pyCALIMA PR #44)
        do ii = 0, nb - 1
            acc = 0d0
            jl = -1
            do jj = nb - 1, 0, -1
                if (D(jj,ii) /= 0d0) then
                    jl = jj
                    exit
                end if
            end do
            do jj = 0, jl - 1
                acc = acc + D(jj,ii)
                if (acc > 0d0) then
                    F(jj,ii) = F(jj,ii) + acc * (GM(jj+1) - GM(jj)) / eM
                    H(jj,ii) = H(jj,ii) + acc / mfac * (GN(jj+1) - GN(jj)) / eN
                end if
            end do
        end do
        do kk = 0, nb - 1
            F(kk,kk) = 0d0
        end do
    contains
        ! the lower mass edge of node ia's interval in bin ii ([m_L, m_med] or [m_med, m_R])
        real(dp) function node_lo(ii_, ia_)
            integer, intent(in) :: ii_, ia_
            if (ia_ == 0) then
                node_lo = ch%m_e(ii_)
            else
                node_lo = ch%m_e(ii_+1) - wid(ii_,1)
            end if
        end function node_lo

        ! the half-width of a product's deposit, kept inside [lo_, hi_]
        real(dp) function bounded_hw(hw_, mr_, lo_, hi_)
            real(dp), intent(in) :: hw_, mr_, lo_, hi_
            bounded_hw = max(0d0, min(hw_, mr_ - lo_, hi_ - mr_))
        end function bounded_hw

        ! one grain per collision (rate r_) of mass spread uniformly over [mr_ - hw_, mr_ + hw_], split
        ! across the bins it overlaps (the mirror's _deposit_segment)
        subroutine deposit_segment(i_, j_, fp_, fq_, r_, mr_, hw_)
            integer, intent(in) :: i_, j_
            real(dp), intent(in) :: fp_, fq_, r_, mr_, hw_
            real(dp) :: lo, hi, x1, x2, frac, dm, dn
            integer :: k, k0, k1
            lo = mr_ - hw_
            hi = mr_ + hw_
            k = bin_of(ch%m_e, nb, mr_, geo_m)
            if (hw_ <= 0d0 .or. in_bin(k, lo, hi)) then
                if (k >= 0) then
                    F(k,i_) = F(k,i_) + r_ * mr_ * fp_
                    F(k,j_) = F(k,j_) + r_ * mr_ * fq_
                    H(k,i_) = H(k,i_) + r_ * fp_
                    H(k,j_) = H(k,j_) + r_ * fq_
                    return
                end if
                lo = mr_
                hi = mr_
            end if
            if (lo < ch%m_e(0)) then
                x2 = min(hi, ch%m_e(0))
                if (hi <= lo) then
                    frac = 1d0
                    dm = r_ * frac * mr_
                else
                    frac = (x2 - lo) / (2d0 * hw_)
                    dm = r_ * frac * (0.5d0 * (lo + x2))
                end if
                if (keep_small) then
                    F(0,i_) = F(0,i_) + dm * fp_
                    F(0,j_) = F(0,j_) + dm * fq_
                    H(0,i_) = H(0,i_) + dm / ch%m_e(0) * fp_
                    H(0,j_) = H(0,j_) + dm / ch%m_e(0) * fq_
                else
                    F(nb+1,i_) = F(nb+1,i_) + dm * fp_
                    F(nb+1,j_) = F(nb+1,j_) + dm * fq_
                end if
                if (hi <= ch%m_e(0)) return
                lo = ch%m_e(0)
            end if
            k0 = bin_of(ch%m_e, nb, lo, geo_m)
            k1 = bin_of(ch%m_e, nb, hi, geo_m)
            do k = k0, k1
                x1 = max(lo, ch%m_e(k))
                if (k < nb) then
                    x2 = min(hi, ch%m_e(k+1))
                else
                    x2 = hi
                end if
                if (x2 <= x1) cycle
                dn = r_ * (x2 - x1) / (2d0 * hw_)
                dm = dn * 0.5d0 * (x1 + x2)
                F(k,i_) = F(k,i_) + dm * fp_
                F(k,j_) = F(k,j_) + dm * fq_
                H(k,i_) = H(k,i_) + dn * fp_
                H(k,j_) = H(k,j_) + dn * fq_
            end do
        end subroutine deposit_segment

        logical function in_bin(k, lo, hi)
            integer, intent(in) :: k
            real(dp), intent(in) :: lo, hi
            in_bin = .false.
            if (k >= 0 .and. k < nb) in_bin = lo >= ch%m_e(k) .and. hi < ch%m_e(k+1)
        end function in_bin

        ! r_ mf_ of fragments with dN/da ~ a^-alpha_f on [lo, hi] (the mirror's _fragments)
        subroutine fragments(i_, j_, fp_, fq_, r_, mf_, lo, hi)
            integer, intent(in) :: i_, j_
            real(dp), intent(in) :: fp_, fq_, r_, mf_, lo, hi
            real(dp) :: a0, aT, dm, dn, Llo, PloM, PloN, Lhi, PhiM, PhiN, cM, cN, y1M, y2M, y1N, y2N
            integer :: j0, j1, jj_, pass
            logical :: up, inside_lo, inside_hi, l_in, h_in
            a0 = ch%a_e(0); aT = ch%a_e(nb)
            if (hi <= lo .or. hi <= a0) then
                dm = r_ * mf_
                if (keep_small) then
                    F(0,i_) = F(0,i_) + dm * fp_
                    F(0,j_) = F(0,j_) + dm * fq_
                    H(0,i_) = H(0,i_) + dm / ch%m_e(0) * fp_
                    H(0,j_) = H(0,j_) + dm / ch%m_e(0) * fq_
                else
                    F(nb+1,i_) = F(nb+1,i_) + dm * fp_
                    F(nb+1,j_) = F(nb+1,j_) + dm * fq_
                end if
                return
            end if
            if (lo /= lo_last) then
                lo_last = lo
                Llo_last = log(lo)
                PloM_last = exp(eM * Llo_last)
                PloN_last = exp(eN * Llo_last)
            end if
            Llo = Llo_last
            PloM = PloM_last
            PloN = PloN_last
            Lhi = log(hi)
            PhiM = exp(eM * Lhi)
            PhiN = exp(eN * Lhi)
            cM = r_ * mf_ * eM / (PhiM - PloM)
            cN = cM / mfac
            if (lo < a0) then
                dm = cM * (GM(0) - PloM) / eM
                if (keep_small) then
                    F(0,i_) = F(0,i_) + dm * fp_
                    F(0,j_) = F(0,j_) + dm * fq_
                    H(0,i_) = H(0,i_) + dm / ch%m_e(0) * fp_
                    H(0,j_) = H(0,j_) + dm / ch%m_e(0) * fq_
                else
                    F(nb+1,i_) = F(nb+1,i_) + dm * fp_
                    F(nb+1,j_) = F(nb+1,j_) + dm * fq_
                end if
            end if
            if (hi > aT) then
                up = lo > aT
                if (up) then
                    dm = cM * (PhiM - PloM) / eM
                    dn = cN * (PhiN - PloN) / eN
                else
                    dm = cM * (PhiM - GM(nb)) / eM
                    dn = cN * (PhiN - GN(nb)) / eN
                end if
                F(nb,i_) = F(nb,i_) + dm * fp_
                F(nb,j_) = F(nb,j_) + dm * fq_
                H(nb,i_) = H(nb,i_) + dn * fp_
                H(nb,j_) = H(nb,j_) + dn * fq_
            end if
            if (lo >= aT) return
            inside_lo = lo > a0
            inside_hi = hi < aT
            j0 = 0
            if (inside_lo) j0 = bin_log(ch%a_e, nb, Llo, geo_a, lo)
            j1 = nb - 1
            if (inside_hi) j1 = bin_log(ch%a_e, nb, Lhi, geo_a, hi)
            if (j1 > nb - 1) j1 = nb - 1
            do pass = 1, 2
                jj_ = j0
                if (pass == 2) jj_ = j1
                l_in = inside_lo .and. lo > ch%a_e(jj_)
                h_in = inside_hi .and. hi < ch%a_e(jj_+1)
                y1M = GM(jj_); y2M = GM(jj_+1); y1N = GN(jj_); y2N = GN(jj_+1)
                if (l_in) then
                    y1M = PloM; y1N = PloN
                end if
                if (h_in) then
                    y2M = PhiM; y2N = PhiN
                end if
                dm = cM * (y2M - y1M) / eM
                dn = cN * (y2N - y1N) / eN
                F(jj_,i_) = F(jj_,i_) + dm * fp_
                F(jj_,j_) = F(jj_,j_) + dm * fq_
                H(jj_,i_) = H(jj_,i_) + dn * fp_
                H(jj_,j_) = H(jj_,j_) + dn * fq_
                if (j1 == j0) exit
            end do
            if (j1 - j0 >= 2) then
                D(j0+1,i_) = D(j0+1,i_) + cM * fp_
                D(j0+1,j_) = D(j0+1,j_) + cM * fq_
                D(j1,i_) = D(j1,i_) - cM * fp_
                D(j1,j_) = D(j1,j_) - cM * fq_
            end if
        end subroutine fragments
    end subroutine gsd_coll_terms

    ! the bin (0-based; -1 below, nb above) of x on the edges e(0:nb): bin_log's result, by comparison with the
    ! edges in chains of up to 8 bins (no log), else bin_log
    integer function bin_of(e, nb, x, geo)
        integer, intent(in) :: nb
        real(dp), dimension(0:), intent(in) :: e
        real(dp), intent(in) :: x
        real(dp), dimension(2), intent(in) :: geo
        integer :: k
        if (nb > 8) then
            bin_of = bin_log(e, nb, log(x), geo, x)
            return
        end if
        if (x < e(0)) then
            bin_of = -1
            return
        end if
        k = 0
        do while (k < nb)
            if (.not. x >= e(k+1)) exit
            k = k + 1
        end do
        bin_of = k
    end function bin_of

    ! the bin (0-based; -1 below, nb above) of x = exp(lx) on the edges e(0:nb), from geo = (ln e(0),
    ! 1/ln(e(1)/e(0))) corrected against the edges (the mirror's _bin_log)
    integer function bin_log(e, nb, lx, geo, x)
        integer, intent(in) :: nb
        real(dp), dimension(0:), intent(in) :: e
        real(dp), intent(in) :: lx, x
        real(dp), dimension(2), intent(in) :: geo
        integer :: k
        k = floor((lx - geo(1)) * geo(2))
        if (k < 0) then
            if (lx < geo(1)) then
                k = -1
            else
                k = 0
            end if
        end if
        if (k > nb) k = nb
        do while (k > 0 .and. k <= nb)
            if (.not. x < e(k)) exit
            k = k - 1
        end do
        do while (k >= 0 .and. k < nb)
            if (.not. x >= e(k+1)) exit
            k = k + 1
        end do
        if (k == 0 .and. x < e(0)) k = -1
        bin_log = k
    end function bin_log

    !------------------------------------------------------------
    ! The Patankar step z = solve(A, zo), A = I + h (diag(colsum F) - F)/z_den (the mirror's _patankar):
    ! columns sum to 1 (conservative), an M-matrix (positive). Donors below 1e-30 of the total do not donate.
    ! A is column diagonally dominant, so Gaussian elimination keeps its diagonal pivots without row swaps.
    !------------------------------------------------------------
    subroutine patankar(nz, nb, zo, zd, F, h, zn)
        integer, intent(in) :: nz, nb
        real(dp), dimension(0:), intent(in) :: zo, zd
        real(dp), dimension(0:,0:), intent(in) :: F
        real(dp), intent(in) :: h
        real(dp), dimension(0:), intent(out) :: zn
        real(dp), dimension(0:GSD_NBMAX+1,0:GSD_NBMAX+1) :: A
        real(dp), dimension(0:GSD_NBMAX+1) :: inv, b
        real(dp) :: tiny, cs, piv, fct
        integer :: i, k, l
        tiny = 1d-30 * max(sum(zd(0:nz-1)), 1d-300)
        inv(0:nz-1) = 0d0
        do i = 0, nb - 1
            if (zd(i) > tiny) inv(i) = 1d0 / zd(i)
        end do
        A(0:nz-1,0:nz-1) = 0d0
        do i = 0, nb - 1
            cs = 0d0
            do k = 0, nz - 1
                cs = cs + F(k,i)
                A(k,i) = -h * F(k,i) * inv(i)
            end do
            A(i,i) = 1d0 + h * cs * inv(i)
        end do
        do i = nb, nz - 1
            A(i,i) = 1d0
        end do
        b(0:nz-1) = zo(0:nz-1)
        do k = 0, nz - 2
            piv = A(k,k)
            do i = k + 1, nz - 1
                if (A(i,k) == 0d0) cycle
                fct = A(i,k) / piv
                A(i,k) = 0d0
                do l = k + 1, nz - 1
                    A(i,l) = A(i,l) - fct * A(k,l)
                end do
                b(i) = b(i) - fct * b(k)
            end do
        end do
        do k = nz - 1, 0, -1
            cs = b(k)
            do l = k + 1, nz - 1
                cs = cs - A(k,l) * zn(l)
            end do
            zn(k) = cs / A(k,k)
        end do
        ! clipped after the solve, as the mirror (np.maximum(solve, 0)): a round-off negative must not enter the
        ! other components
        zn(0:nz-1) = max(zn(0:nz-1), 0d0)
        ! the columns of A sum to 1, so the solution's sum is the right-hand side's. This elimination order
        ! drifts by ~3e-16 per solve where LAPACK's (the mirror's) stays at round-off (1.3e-13 against 1.0e-14
        ! over 451 MPRK22 steps, L2 2026-11-29), so the defect, from compensated (Kahan) sums, is added to the
        ! largest component: one rounding of 1e-16 relative there, and the sum exact
        cs = ksum(zo, nz) - ksum(zn, nz)
        l = maxloc(zn(0:nz-1), dim=1) - 1
        if (zn(l) + cs >= 0d0) zn(l) = zn(l) + cs
    contains
        real(dp) function ksum(v, n)
            real(dp), dimension(0:), intent(in) :: v
            integer, intent(in) :: n
            real(dp) :: c, y, t
            integer :: j
            ksum = 0d0; c = 0d0
            do j = 0, n - 1
                y = v(j) - c
                t = ksum + y
                c = (t - ksum) - y
                ksum = t
            end do
        end function ksum
    end subroutine patankar

    !------------------------------------------------------------
    ! The number after a Patankar step (the mirror's _number): losses implicit in N, gains carried by the
    ! delivered mass (donor ratios th); the same-bin gains and losses netted first. Nn(0:nb-1); og: overflow.
    !------------------------------------------------------------
    subroutine number(nb, No, Nd, th, L, H, hs, Nn, og)
        integer, intent(in) :: nb
        real(dp), dimension(0:), intent(in) :: No, Nd, th, L
        real(dp), dimension(0:,0:), intent(in) :: H
        real(dp), intent(in) :: hs
        real(dp), dimension(0:), intent(out) :: Nn
        real(dp), intent(out) :: og
        real(dp), dimension(0:GSD_NBMAX-1) :: Lc, same
        real(dp) :: g, loss, hk
        integer :: i, k
        do i = 0, nb - 1
            same(i) = min(L(i), H(i,i))
            Lc(i) = L(i) - same(i)
        end do
        do k = 0, nb
            g = 0d0
            do i = 0, nb - 1
                hk = H(k,i)
                if (k == i) hk = hk - same(i)
                g = g + hk * th(i)
            end do
            if (k == nb) then
                og = hs * g
            else
                loss = 0d0
                if (Nd(k) > 0d0) loss = Lc(k) / Nd(k)
                Nn(k) = (No(k) + hs * g) / (1d0 + hs * loss)
            end if
        end do
    end subroutine number

    ! the realisable state nearest (N, M) with the mass kept (the mirror's _hold_mean_mass): N moved to hold
    ! each bin's mean mass inside it; bins with N <= tiny or M <= 0 emptied
    subroutine hold_mean_mass(ch, N, M, tiny)
        type(gsd_chain_t), intent(in) :: ch
        real(dp), dimension(0:), intent(inout) :: N, M
        real(dp), intent(in) :: tiny
        integer :: i
        do i = 0, ch%nb - 1
            if (N(i) > tiny .and. M(i) > 0d0) then
                N(i) = min(max(N(i), M(i) / ch%m_e(i+1)), M(i) / ch%m_e(i))
            else
                N(i) = 0d0
                M(i) = 0d0
            end if
        end do
    end subroutine hold_mean_mass

end module dust_gsd_collide
