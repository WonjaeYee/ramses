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
! The disruption law (gsd_law_t, gsd_law_top; CALIMA_GSD_dev studies/disruption_law_20261208, the user's choices of
! 2026-12-09): the highest charge Z_top a grain of radius a and N atoms holds, Z_top = min(floor(q_th N),
! ceil(min(x_f, x_em)) - 1), with x_f = a^2 (4 pi S(a))^1/2 / e the fracture charge (S(a) = S_inf + (S_id - S_inf) /
! (1 + (a/a_S)^p_S)) and x_em^2 = (E_inf a_em^2 / e)^2 + c_em^2 N the emission charge (a_em: the radius of the N atoms
! at rho_em, or a). Past it the channel: 'th' or 'f' destroy the grain (the Coulomb explosion's sink), 'em' sheds
! nu_em atoms as an ion and returns it to Z_top (ion field emission, an erosion), 'none' nothing (rule 'continuum'
! above its field-emission charge). Rule 'continuum' is the grains' rule before the law: Z_c = ceil(a^2 (4 pi
! S_inf)^1/2 / e) at every size, none above the E_inf field. gsd_law_rate is the rate k(a) = k_{Z_top(a)+1}(a) from the
! precool's samples (dust_interface's disruption_samples): at fixed n log-linear in a between the bracketing samples.
!
! Mirror: pyCALIMA gsd.sinks (survival_weights, sink_per_moment, deposit_power_law), gsd.closures
! (bin_weights, _piece_weights, _hat_into), models.dust_charge.disruption (DisruptionLaw.top, atoms, emission_speed)
! and gsd.cell.DisruptionSamples (rate).
!################################################################
module dust_gsd_sinks
    use amr_parameters, only: dp
    use dust_gsd_pieces, only: gsd_chain_t, gsd_pieces_t, GSD_KP, gsd_ip, gsd_mom, gsd_expm1, gsd_np_interp
    implicit none
    private

    integer, parameter, public :: GSD_NNODE = 32       ! node intervals per bin (the mirror's N_NODES)

    ! The disruption law's constants (the mirror's: disruption.E_STATC, V_PER_STATV, AMU, M_C, M_SILICATE_ATOM,
    ! RHO_PAH, C_C60) and codes: the rules, the channels past the top
    real(dp), parameter, public :: GSD_E_STATC = 4.8032047d-10            ! esu
    real(dp), parameter, public :: GSD_V_PER_STATV = 299.792458d0         ! V per statvolt
    real(dp), parameter, public :: GSD_AMU = 1.66053906660d-24            ! g
    real(dp), parameter, public :: GSD_M_C = 12.011d0 * GSD_AMU            ! g: a carbon atom
    real(dp), parameter, public :: GSD_M_SIL = 172.24d0 / 7d0 * GSD_AMU    ! g: MgFeSiO4's mean atom
    real(dp), parameter, public :: GSD_RHO_PAH = 2.24d0                   ! g cm^-3: the PAHs' radius convention
    real(dp), parameter, public :: GSD_C_C60 = 1.8095032082378975d0       ! c_em of C60's q = 14 (c_of_kappa(7.07e3))
    real(dp), parameter :: LAW_PI = 3.141592653589793d0
    integer, parameter, public :: GSD_LAW_SEAM = 1, GSD_LAW_CONTINUUM = 2
    integer, parameter, public :: GSD_CH_NONE = 0, GSD_CH_TH = 1, GSD_CH_F = 2, GSD_CH_EM = 3

    ! A disruption law (the mirror's DisruptionLaw; the defaults are its CARBON): the strengths [erg cm^-3], a_S [cm],
    ! p_S, E_inf [V/cm], c_em, q_th (0: none), nu_em (atoms per emitted ion), rho_em [g cm^-3] (<= 0: the particle's
    ! own radius, the mirror's None), m_atom [g]
    type, public :: gsd_law_t
        integer :: rule = GSD_LAW_SEAM
        real(dp) :: S_inf = 1d10, S_id = 1d12, a_S = 3d-7, p_S = 4d0, E_inf = 3d8, c_em = GSD_C_C60, q_th = 0.2d0
        real(dp) :: nu_em = 1d0, rho_em = GSD_RHO_PAH, m_atom = GSD_M_C
    end type gsd_law_t

    public :: gsd_survival, gsd_sink_samples, gsd_deposit_power_law
    public :: gsd_law_atoms, gsd_law_top, gsd_law_rate, gsd_law_nodes, gsd_law_speed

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

    !------------------------------------------------------------
    ! The number of atoms of mass law%m_atom [g] in a sphere of radius a [cm] at density rho [g cm^-3] (the mirror's
    ! disruption.atoms; a**3d0 is numpy's pow, not a*a*a)
    !------------------------------------------------------------
    real(dp) function gsd_law_atoms(law, a, rho)
        type(gsd_law_t), intent(in) :: law
        real(dp), intent(in) :: a, rho
        gsd_law_atoms = 4d0 * LAW_PI * rho * a**3d0 / (3d0 * law%m_atom)
    end function gsd_law_atoms

    !------------------------------------------------------------
    ! (Z_top, channel) of the law for a particle of radius a [cm] and n atoms (the mirror's DisruptionLaw.top, its
    ! operations in its order): module doc. The channel is decided on the continuous x (emission where x_em < x_f);
    ! the thermodynamic limit binds where floor(q_th n) <= ceil(min(x_f, x_em)) - 1.
    !------------------------------------------------------------
    subroutine gsd_law_top(law, a, n, zt, ch)
        type(gsd_law_t), intent(in) :: law
        real(dp), intent(in) :: a, n
        integer, intent(out) :: zt, ch
        real(dp), parameter :: ZBIG = 2d9
        real(dp) :: s, xf, xe, xem, aem, zc, zth
        if (law%rule == GSD_LAW_CONTINUUM) then
            zc = min(real(ceiling(min(a * a * sqrt(4d0 * LAW_PI * law%S_inf) / GSD_E_STATC, ZBIG), 8), dp), ZBIG)
            ch = GSD_CH_F
            if (zc > a * a * (law%E_inf / GSD_V_PER_STATV) / GSD_E_STATC) ch = GSD_CH_NONE
            zt = int(zc) - 1
            return
        end if
        s = law%S_inf
        if (law%a_S > 0d0) s = law%S_inf + (law%S_id - law%S_inf) / (1d0 + (a / law%a_S)**law%p_S)
        xf = a * a * sqrt(4d0 * LAW_PI * s) / GSD_E_STATC
        aem = a
        if (law%rho_em > 0d0) aem = (3d0 * n * law%m_atom / (4d0 * LAW_PI * law%rho_em))**(1d0 / 3d0)
        xe = aem * aem * (law%E_inf / GSD_V_PER_STATV) / GSD_E_STATC
        xem = sqrt(xe * xe + law%c_em**2 * n)
        zc = real(ceiling(min(min(xf, xem), ZBIG), 8), dp) - 1d0
        zth = huge(1d0)
        if (law%q_th > 0d0) zth = real(floor(min(law%q_th * n, ZBIG), 8), dp)
        if (zth <= zc) then
            zt = int(zth)
            ch = GSD_CH_TH
        else
            zt = int(zc)
            ch = GSD_CH_F
            if (xem < xf) ch = GSD_CH_EM
        end if
    end subroutine gsd_law_top

    !------------------------------------------------------------
    ! The disruption rate k(a) [s^-1] at radius a [cm] from ns samples (radii a_s, increasing, their logs la_s; per
    ! sample the first charge nf of its steps, their count cnt and offset off (0-based) in lnk, the ln k_n, n = nf ..
    ! nf + cnt - 1, floored at ln 1e-300): k_{Z_top(a)+1}(a), at fixed n log-linear in a between the bracketing
    ! samples (constant beyond the first and last), ln 1e-300 where a sample has no rate for n; 0 where the channel at
    ! a is not one of chans (true per GSD_CH_* code, 0:3) or a < a_min (the mirror's DisruptionSamples.rate). The grains
    ! of radius a hold n_a = gsd_law_atoms(law, a, rho) atoms.
    !------------------------------------------------------------
    real(dp) function gsd_law_rate(law, rho, a_min, ns, a_s, la_s, nf, cnt, off, lnk, chans, a)
        type(gsd_law_t), intent(in) :: law
        real(dp), intent(in) :: rho, a_min, a
        integer, intent(in) :: ns
        real(dp), dimension(:), intent(in) :: a_s, la_s, lnk
        integer, dimension(:), intent(in) :: nf, cnt, off
        logical, dimension(0:3), intent(in) :: chans
        integer :: zt, ch, n, j0, j1, lo, hi, mid
        real(dp) :: w
        gsd_law_rate = 0d0
        if (ns < 1 .or. a < a_min) return
        call gsd_law_top(law, a, gsd_law_atoms(law, a, rho), zt, ch)
        if (.not. chans(ch)) return
        n = zt + 1
        if (ns == 1) then
            j0 = 1; j1 = 1; w = 0d0
        else
            ! j0: the last sample at or below a (numpy searchsorted 'right' - 1), clipped to 1 .. ns - 1
            lo = 0; hi = ns + 1
            do while (hi - lo > 1)
                mid = (lo + hi) / 2
                if (a_s(mid) <= a) then
                    lo = mid
                else
                    hi = mid
                end if
            end do
            j0 = min(max(lo, 1), ns - 1)
            j1 = j0 + 1
            w = min(max((log(a) - la_s(j0)) / (la_s(j1) - la_s(j0)), 0d0), 1d0)
        end if
        gsd_law_rate = exp((1d0 - w) * ln_at(j0) + w * ln_at(j1))
    contains
        real(dp) function ln_at(j)
            integer, intent(in) :: j
            integer :: idx
            idx = n - nf(j)
            if (idx >= 0 .and. idx < cnt(j)) then
                ln_at = lnk(off(j) + idx + 1)
            else
                ln_at = log(1d-300)
            end if
        end function ln_at
    end function gsd_law_rate

    !------------------------------------------------------------
    ! The law's rate (gsd_law_rate, channels chans) at the sink nodes of every bin of the chain: k(0:GSD_NNODE, i)
    ! [s^-1] at a = a_e(i-1) u, u = 1 + (u_R - 1) q/GSD_NNODE (gsd_sink_samples' nodes)
    !------------------------------------------------------------
    subroutine gsd_law_nodes(ch, law, ns, a_s, nf, cnt, off, lnk, chans, k)
        type(gsd_chain_t), intent(in) :: ch
        type(gsd_law_t), intent(in) :: law
        integer, intent(in) :: ns
        real(dp), dimension(:), intent(in) :: a_s, lnk
        integer, dimension(:), intent(in) :: nf, cnt, off
        logical, dimension(0:3), intent(in) :: chans
        real(dp), dimension(0:,:), intent(out) :: k
        real(dp), dimension(1:max(ns,1)) :: la
        real(dp) :: u
        integer :: i, q
        la(1:ns) = log(a_s(1:ns))
        do i = 1, ch%nb
            do q = 0, GSD_NNODE
                u = 1d0 + (ch%uR(i) - 1d0) * (dble(q) * (1d0 / dble(GSD_NNODE)))
                if (q == GSD_NNODE) u = 1d0 + (ch%uR(i) - 1d0)
                k(q,i) = gsd_law_rate(law, ch%rho, ch%a_e(0), ns, a_s, la, nf, cnt, off, lnk, chans, ch%a_e(i-1) * u)
            end do
        end do
    end subroutine gsd_law_nodes

    !------------------------------------------------------------
    ! da/dt [cm s^-1] (<= 0) of grains of radius a [cm] and density rho [g cm^-3] that emit ions at rate [s^-1]:
    ! law%nu_em atoms of law%m_atom each (the mirror's DisruptionLaw.emission_speed)
    !------------------------------------------------------------
    real(dp) function gsd_law_speed(law, a, rate, rho)
        type(gsd_law_t), intent(in) :: law
        real(dp), intent(in) :: a, rate, rho
        gsd_law_speed = -law%nu_em * law%m_atom * rate / (4d0 * LAW_PI * a * a * rho)
    end function gsd_law_speed

end module dust_gsd_sinks
