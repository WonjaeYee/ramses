module dust_dynamics
    use amr_parameters
    use constants, only: twopi, pi, e2instatC, kB, mH
    use hydro_parameters, only: n_elements,nvar
    use dust_commons

    implicit none

#ifdef RT
    ! Radiation-pressure and drag state of the level cells of one stencil sweep
    ! (get_dust_courant_dt, dust_push_fine; radpressure_acc_once). It depends only on
    ! the cell's uold and rtuold, which a sweep does not change, yet every cell is in
    ! the 6^ndim stencil of 3^ndim grids. Direct-mapped on (grid, son), at most
    ! RP_NMAX entries; an entry is valid for the sweep that wrote it (rp_stamp).
    ! Allocated for a sweep and freed after it (rp_new_sweep, rp_end_sweep): with
    ! ntva = 6, 22-37 MB per rank (1-3D) while the dust is swept, none otherwise.
    integer, parameter :: RP_NMAX = 131072
    integer, save :: rp_n = 0, rp_sweep = 0
    integer, allocatable, save :: rp_key(:), rp_stamp(:)
    real(dp), allocatable, save :: rp_val(:,:)
#endif
    logical, save :: tva_rt_checked = .false.   ! check_tva_rt_params done
#if NGSD > 0
    ! The per-cell quantities of the GSD drift (calculate_gsd_drag_fluxes) in one dust sweep (dust_diffusion_fine):
    ! a leaf cell's pressure, sound speed, dust fraction, 1/max(rho_g c_s, smallr) and its bins' dust fractions, mean
    ! masses, profiles and mass-weighted mean stopping times depend only on its uold, which the sweep does not change,
    ! yet the cell is in the stencils of 3^ndim grids (in the profile set of 2 in 1-D, 4 in 3-D). Direct-mapped on
    ! (grid, son) as rp_val, at most GC_NMAX entries; an entry is valid for the sweep that wrote it (gc_stamp), a
    ! collision recomputes, so the values are always those of the direct computation. Allocated on the first sweep
    ! and kept: (4 + 6 ntva) doubles per entry, 42 MB per rank with ntva = 6.
    integer, parameter :: GC_NMAX = 131072
    integer, save :: gc_n = 0, gc_sweep = 0
    integer, allocatable, save :: gc_key(:), gc_stamp(:)
    real(dp), allocatable, save :: gc_val(:,:)
#endif
    ! Results of draine2011_stopping_time past its linear regime, direct-mapped on the bit
    ! patterns of its six arguments: a cell's stopping times are evaluated once in each of the
    ! overlapping stencils that hold it (3^ndim of them in the flux routine), and a hit returns
    ! what the root search would return, bit for bit.
    ! 0.9 MB, allocated on the first call (Draine drag runs only)
    integer, parameter :: TS_MEMO_N = 16384
    integer(kind=8), allocatable, save :: ts_memo_key(:,:)
    real(dp), allocatable, save :: ts_memo_val(:)
    ! The rms relative velocity Delta V of two grains (target and projectile), the width of their
    ! Gaussian relative velocity distribution (see gaussian_collision_speeds for the speeds the kernels
    ! use), of the collision model dust_velocity_model: grain_relative_velocity points to its function,
    ! set once at init (select_velocity_model). For further details see Section 2.3.1 in Rodriguez
    ! Montero et al. (2023).
    ! T            => gas temperature [K]
    ! rho_gas      => gas density [g/cm**3]
    ! nH           => Hydrogen number density [1/cm**3]
    ! ne           => electron number density [1/cm**3] (the ionised fraction of the gas viscosity)
    ! v_turb       => turbulent velocity [cm]
    ! local_mu     => local mean molecular weight
    ! inject_L     => turbulent injection scale [cm]
    ! target_a     => target grain radius [cm]
    ! projectile_a => projectile grain radius [cm]
    ! target_s     => target grain material density [g/cm**3]
    ! projectile_s => projectile grain material density [g/cm**3]
    ! target_m     => target grain mass [g]
    ! projectile_m => projectile grain mass [g]
    abstract interface
        function relative_velocity_model(T,rho_gas,nH,ne,v_turb,local_mu,inject_L,target_a,projectile_a, &
                                         target_s,projectile_s,target_m,projectile_m) result(dV)
            import :: dp
            real(dp), intent(in) :: T,rho_gas,nH,ne,v_turb,local_mu,inject_L
            real(dp), intent(in) :: target_a,target_s,target_m
            real(dp), intent(in) :: projectile_a,projectile_s,projectile_m
            real(dp) :: dV
        end function relative_velocity_model
    end interface
    procedure(relative_velocity_model), pointer, save :: grain_relative_velocity => null()

    contains

    subroutine select_velocity_model()
        ! grain_relative_velocity => the model of dust_velocity_model: Ormel2007, Hirashita2019, or
        ! else the turbulent velocity itself
        select case (trim(dust_velocity_model))
        case ('Ormel2007')
            grain_relative_velocity => relvel_ormel2007
        case ('Hirashita2019')
            grain_relative_velocity => relvel_hirashita2019
        case default
            grain_relative_velocity => relvel_turbulent
        end select
    end subroutine select_velocity_model

    subroutine check_tva_rt_params()
        ! The trapped-IR radiation pressure on the dust needs a non-thermal energy variable, the IR
        ! group and the GLF flux (Rosdahl & Teyssier 2015, footnote 3: the trapped/streaming
        ! partition matches the GLF diffusion). Checked once, on the first TVA step, when the RT
        ! parameters have been read (check_params_dust runs before read_rt_params)
#ifdef RT
        use amr_commons, only: myid
        use hydro_parameters, only: nener
        use rt_parameters, only: rt_isIRtrap, rt_isIR, rt_use_hll
        logical :: ok
#endif
        if (tva_rt_checked) return
        tva_rt_checked = .true.
#ifdef RT
        if (.not. (dust_tva .and. rt_isIRtrap)) return
        ok = .true.
        if (nener <= 0) then
            if (myid == 1) write(*,*) 'Error: rt_isIRtrap needs a non-thermal energy ', &
                                      'variable; recompile with NENER>=1 (and NVAR+1)'
            ok = .false.
        end if
        if (.not. rt_isIR) then
            if (myid == 1) write(*,*) 'Error: rt_isIRtrap requires rt_isIR=.true. ', &
                                      '(the trapped variable is the IR group)'
            ok = .false.
        end if
        if (ndust <= 0) then
            if (myid == 1) write(*,*) 'Error: trapped-IR pressure on dust requires NDUST>0'
            ok = .false.
        end if
        if (rt_use_hll) then
            if (myid == 1) write(*,*) 'Error: rt_isIRtrap is only consistent with ', &
                                      "rt_flux_scheme='glf', not 'hll'"
            ok = .false.
        end if
        if (.not. ok) call clean_stop
#endif
    end subroutine check_tva_rt_params

    function draine2011_stopping_time(a, rho_s, D, nH, T, coul) result(t_s)
        ! Effective stopping time t_s = |w|/|D| [s] of a grain under the drag of
        ! Draine (2011) eq. (24)-(25), after Draine & Salpeter (1979): the drift
        ! w at which F = 2 pi a^2 n_H kT G(s) balances m_d |D|, s = w/(2kT/m_H)^1/2,
        !   G(s) = 8s/(3 sqrt(pi)) (1 + 9 pi s^2/64)^1/2 + coul s/(3 sqrt(pi)/4 + s^3),
        ! coul = (n_H+/n_H) phi^2 ln(Lambda), or its average over the charge
        ! distribution (drag_model='draine2011_pz'). With coul = 0 and s << 1 this is
        ! Epstein drag on the hydrogen alone. G is not monotonic for large coul, so
        ! take the smallest root, the branch a grain reaches from rest: past the local
        ! maximum of G it jumps to the collisional branch (Draine's runaway). cgs.
        real(dp), intent(in) :: a, rho_s, D, nH, T, coul
        real(dp) :: t_s
        real(dp) :: G_target, g0, s_lin, s_lo, s_hi, s_new, f_lo, f_hi, f_new, c0, b, p3, q3, u, s_min
        integer  :: it, side, m, h
        integer(kind=8) :: k(6)

        g0       = (8d0 + 4d0*coul) / (3d0*sqrt(pi))          ! dG/ds at s = 0
        G_target = (2d0/3d0) * a * rho_s * abs(D) / (max(nH, 1d-30) * kB * T)
        s_lin    = G_target / g0
        if (s_lin < 1d-3) then
            ! Linear regime, G = g0*s up to O(s^2)
            t_s = (2d0/3d0) * a * rho_s * sqrt(2d0*kB*T/mH) / (max(nH, 1d-30) * kB * T * g0)
            return
        end if
        c0 = 8d0/(3d0*sqrt(pi))
        b  = 9d0*pi/64d0
        if (coul == 0d0) then
            ! No Coulomb drag: G^2 = c0^2 s^2 (1 + b s^2) is a quadratic in s^2, whose positive root
            ! (in the form without cancellation) is the drift
            s_new = sqrt(2d0*G_target**2 / (c0**2 + sqrt(c0**4 + 4d0*b*c0**2*G_target**2)))
            t_s = s_new * sqrt(2d0*kB*T/mH) / abs(D)
            return
        end if
        ! the root search below, unless these arguments were the last ones in their slot
        k = (/ transfer(a, 0_8), transfer(rho_s, 0_8), transfer(D, 0_8), &
               transfer(nH, 0_8), transfer(T, 0_8), transfer(coul, 0_8) /)
        if (.not. allocated(ts_memo_key)) then
            allocate(ts_memo_key(6, 0:TS_MEMO_N-1), ts_memo_val(0:TS_MEMO_N-1))
            ts_memo_key = 0_8
            ts_memo_val = -1d0
        end if
        h = ts_memo_slot(k)
        if (all(ts_memo_key(:, h) == k) .and. ts_memo_val(h) >= 0d0) then
            t_s = ts_memo_val(h)
            return
        end if
        ! Bracket the smallest root by stepping out by 1.2 from deep in the linear regime (1e-3 s_lin),
        ! so that the bracket holds the first crossing of G_target, the branch a grain reaches from
        ! rest. The steps below s_min cannot end the step-out and are skipped, on the same grid: G is
        ! below U(s) = max(g0, c0) s + (c0 b/2) s^3 (sqrt(1 + x) <= 1 + x/2; s^3 >= 0 in the Coulomb
        ! term, which is dropped if coul < 0), and s_min, the root of U = G_target, is that of the
        ! cubic s^3 + p3 s = q3 (Cardano).
        p3 = max(g0, c0) / (0.5d0*c0*b)
        q3 = G_target / (0.5d0*c0*b)
        u = (0.5d0*q3 + sqrt(0.25d0*q3**2 + p3**3/27d0))**(1d0/3d0)
        s_min = u - p3/(3d0*u)
        s_lo = 1d-3 * s_lin
        m = floor(log(s_min/s_lo) / log(1.2d0))
        if (m > 0) then
            s_lo = s_lo * 1.2d0**m
            if (s_lo > s_min) s_lo = s_lo / 1.2d0
        end if
        s_hi = s_lo
        do it = 1, 400
            s_hi = 1.2d0 * s_lo
            if (G_draine(s_hi) >= G_target) exit
            s_lo = s_hi
        end do
        ! Illinois (regula falsi that halves the weight of a retained end) in [s_lo, s_hi], to a
        ! relative 1e-12 in s: superlinear, typically 5-8 evaluations of G instead of 50 bisections
        f_lo = G_draine(s_lo) - G_target
        f_hi = G_draine(s_hi) - G_target
        side = 0
        do it = 1, 100
            if (s_hi - s_lo <= 1d-12 * s_hi) exit
            s_new = (s_lo*f_hi - s_hi*f_lo) / (f_hi - f_lo)
            if (.not. (s_new > s_lo .and. s_new < s_hi)) s_new = 0.5d0*(s_lo + s_hi)
            f_new = G_draine(s_new) - G_target
            if (f_new >= 0d0) then
                s_hi = s_new; f_hi = f_new
                if (side == -1) f_lo = 0.5d0*f_lo
                side = -1
            else
                s_lo = s_new; f_lo = f_new
                if (side == 1) f_hi = 0.5d0*f_hi
                side = 1
            end if
            if (f_new == 0d0) then
                s_lo = s_new; s_hi = s_new
                exit
            end if
        end do
        t_s = 0.5d0 * (s_lo + s_hi) * sqrt(2d0*kB*T/mH) / abs(D)
        ts_memo_key(:, h) = k
        ts_memo_val(h) = t_s
    contains
        real(dp) function G_draine(s)
            real(dp), intent(in) :: s
            G_draine = 8d0*s/(3d0*sqrt(pi)) * sqrt(1d0 + 9d0*pi*s**2/64d0) &
                     + coul*s/(0.75d0*sqrt(pi) + s**3)
        end function G_draine
    end function draine2011_stopping_time

    pure integer function ts_memo_slot(k)
        ! slot of draine2011_stopping_time's arguments (their bit patterns) in its memo
        integer(kind=8), intent(in) :: k(6)
        integer(kind=8) :: x
        integer :: i
        x = 0_8
        do i = 1, 6
            x = ieor(ishftc(x, 23), k(i))
            x = ieor(x, ishft(x, -31))
        end do
        x = ieor(x, ishft(x, -12))
        ts_memo_slot = int(iand(ieor(x, ishft(x, -24)), int(TS_MEMO_N - 1, 8)))
    end function ts_memo_slot

    function relvel_ormel2007(T,rho_gas,nH,ne,v_turb,local_mu,inject_L,target_a,projectile_a, &
                              target_s,projectile_s,target_m,projectile_m) result(dV)
        ! dust_velocity_model = 'Ormel2007': the Brownian motion and the analytical turbulent model of
        ! Ormel & Cuzzi (2007), in the formulation of Kawasaki & Machida (2023)
        implicit none
        real(dp), intent(in) :: T,rho_gas,nH,ne,v_turb,local_mu,inject_L
        real(dp), intent(in) :: target_a,target_s,target_m
        real(dp), intent(in) :: projectile_a,projectile_s,projectile_m
        real(dp) :: dV

        real(dp) :: dV_thermal,v_th
        real(dp) :: tau_L,Re,tau_eta,rc,x_ion,sigma_C,nu
        real(dp) :: St1,St2,St_star,dVI2,dVII2
        ! Gas viscosity: neutral (H, H2) kinetic cross-section, as Ormel et al. (2009), and the Coulomb
        ! logarithm of the ion-ion collisions (Braginskii 1965)
        real(dp), parameter :: sigma_neutral = 2d-15, coulomb_log = 20d0
        real(dp) :: ts_target,ts_projectile
        real(dp) :: St_target,St_projectile
        real(dp) :: Stmin,dV_turb

        ! Cache for gas-phase invariants to avoid redundant calculations within a cell
        real(dp),save :: last_T=-1d0, last_rho_gas=-1d0, last_nH=-1d0, last_v_turb=-1d0, last_mu=-1d0, last_L=-1d0
        real(dp),save :: last_ne=-1d0
        real(dp),save :: v_th_save, tau_L_save, Re_save, tau_eta_save
        if (T /= last_T .or. rho_gas /= last_rho_gas .or. nH /= last_nH .or. &
            v_turb /= last_v_turb .or. local_mu /= last_mu .or. inject_L /= last_L .or. &
            ne /= last_ne) then

            last_T = T; last_rho_gas = rho_gas; last_nH = nH
            last_v_turb = v_turb; last_mu = local_mu; last_L = inject_L
            last_ne = ne

            ! Thermal velocity: the Maxwellian mean speed of the gas particles, with no adiabatic index
            v_th_save = sqrt(8d0 * kB * T / (pi * mH * local_mu))

            if (v_turb > 0d0) then
                ! Kinematic viscosity of the neutral + ionised (x_ion = ne/nH) mixture, each weighted by
                ! its mass fraction: nu = sum_s f_s v_th mfp_s / 3. Neutrals collide (with neutrals and
                ! ions) at sigma_neutral; ions also with each other through Coulomb collisions,
                ! sigma_C = pi rc^2 ln(Lambda) (Braginskii 1965). The Coulomb mean free path alone,
                ! used at any ionisation before, gave Re ~ 1e20-1e24 in neutral gas at 10-100 K.
                x_ion = min(max(ne / nH, 0d0), 1d0)
                ! Distance of closest particle approach (ionised)
                rc = e2instatC / (kB * T)
                sigma_C = pi * rc**2 * coulomb_log
                nu = v_th_save / (3d0 * nH) * ((1d0 - x_ion) / sigma_neutral &
                                              + x_ion / (x_ion * sigma_C + (1d0 - x_ion) * sigma_neutral))
                ! Eddie injection timescale
                tau_L_save = inject_L / v_turb
                ! Reynolds number (ratio of inertial to viscous forces)
                Re_save = max(v_turb * inject_L / nu, 1d0)
                ! Disipation timescale
                tau_eta_save = tau_L_save / sqrt(Re_save)
            end if
        end if

        v_th = v_th_save

        ! 1. Contribution to relative velocity from thermal (Brownian) motion: (8 kB T / pi m_red)^1/2
        dV_thermal = sqrt(8.d0 * kB * T * (target_m + projectile_m)/(pi * target_m * projectile_m))
        if (v_turb <= 0d0) then
            dV = dV_thermal
            return
        end if

        ! 2. Assume that the injection scale of turbulence is a cell size of inject_L length and
        ! the velocity is given by the largest size eddie velocity
        tau_L = tau_L_save
        Re = Re_save
        tau_eta = tau_eta_save

        ! 3. Stopping time computation (we are always in the Epstein regime for large particles)
        ts_target = target_s * target_a / (rho_gas * v_th)
        ts_projectile = projectile_s * projectile_a / (rho_gas * v_th)

        ! 4. Stokes' number for both particles, ordered St1 >= St2: the callers pass the pair in
        ! either order, and with the larger grain as projectile the tightly coupled branch took
        ! the square root of a negative number (NaN)
        St_target = ts_target / tau_L
        St_projectile = ts_projectile / tau_L
        St1 = max(St_target, St_projectile)
        St2 = min(St_target, St_projectile)

        ! 5. Finally the turbulent relative velocity: the full closed form of Ormel & Cuzzi (2007,
        ! Eqs. 16-18), continuous across the tightly coupled, intermediate and heavy regimes (their
        ! Eqs. 26-29 are its limits; switching between those left jumps of up to x2.4 at tau_eta
        ! and tau_L). Times are in units of tau_L, so Stmin = tau_eta/tau_L = Re^-1/2. The class I/II
        ! boundary eddy is t* = 1.6 t_s (their Sect. 3.2.1), within [tau_eta, tau_L], and t* = tau_L
        ! once t_s >= tau_L; no root solve, and the exact boundary differs by a few per cent, only
        ! for 0.1 < St < 1.
        Stmin = tau_eta / tau_L
        if (St1 < 1d0) then
            St_star = min(max(1.6d0 * St1, Stmin), 1d0)
        else
            St_star = 1d0
        end if
        if (St1 + St2 > 0d0) then
            dVI2 = (St1 - St2) / (St1 + St2) * (St1**2 / (St_star + St1) - St1**2 / (1d0 + St1) &
                                              - St2**2 / (St_star + St2) + St2**2 / (1d0 + St2))
        else
            dVI2 = 0d0
        end if
        dVII2 = 2d0 * (St_star - Stmin) + St1**2 / (St1 + St_star) - St1**2 / (St1 + Stmin) &
                                        + St2**2 / (St2 + St_star) - St2**2 / (St2 + Stmin)
        dV_turb = sqrt(3d0/2d0) * v_turb * sqrt(max(dVI2 + dVII2, 0d0))
        dV = sqrt(dV_thermal**2d0 + dV_turb**2d0)
    end function relvel_ormel2007

    function relvel_hirashita2019(T,rho_gas,nH,ne,v_turb,local_mu,inject_L,target_a,projectile_a, &
                                  target_s,projectile_s,target_m,projectile_m) result(dV)
        ! dust_velocity_model = 'Hirashita2019': the velocity scaling with the Mach number of the model
        ! of Hirashita & Aoyama (2019), a further approximation of the full Ormel & Cuzzi (2007) model
        ! (see their Appendix C)
        implicit none
        real(dp), intent(in) :: T,rho_gas,nH,ne,v_turb,local_mu,inject_L
        real(dp), intent(in) :: target_a,target_s,target_m
        real(dp), intent(in) :: projectile_a,projectile_s,projectile_m
        real(dp) :: dV
        real(dp) :: cs_gas,Mach,v_target,v_projectile

        ! Gas sound speed (assumed gas with adiabatic constant of 5d0/3d0)
        cs_gas = sqrt(5d0/3d0 * kB * T / (mH * local_mu))
        Mach = v_turb / cs_gas
        v_target = 1.1d5 * (Mach**(3d0/2d0)) * sqrt(target_a/1d-5) * ((T/1d4)**(1d0/4d0)) * (nH**(-1d0/4d0)) * sqrt(target_s/3.5d0)
        v_projectile = 1.1d5 * (Mach**(3d0/2d0)) * sqrt(projectile_a/1d-5) * ((T/1d4)**(1d0/4d0)) * (nH**(-1d0/4d0)) * sqrt(projectile_s/3.5d0)
        ! Each grain velocity is a random, isotropic turbulent velocity of rms v(a), independent of
        ! the other (Gaussian reading, as Flower et al. 2005 and Guillet et al. 2020 for Ormel's
        ! velocities): the relative velocity is Gaussian with rms (v_t^2 + v_p^2)^1/2, and the
        ! collision kernels average over that distribution (gaussian_collision_speeds). Not one
        ! random cos(theta) draw: the draw used the star-formation stream (pm_commons localseed),
        ! unseeded (-1) before the first star forms, from which ranf returns only negative numbers
        ! (cos(theta) clamped to -1, every collision head-on).
        dV = sqrt(v_target**2 + v_projectile**2)
    end function relvel_hirashita2019

    function relvel_turbulent(T,rho_gas,nH,ne,v_turb,local_mu,inject_L,target_a,projectile_a, &
                              target_s,projectile_s,target_m,projectile_m) result(dV)
        ! any other dust_velocity_model: the relative velocity is the turbulent velocity
        implicit none
        real(dp), intent(in) :: T,rho_gas,nH,ne,v_turb,local_mu,inject_L
        real(dp), intent(in) :: target_a,target_s,target_m
        real(dp), intent(in) :: projectile_a,projectile_s,projectile_m
        real(dp) :: dV
        dV = v_turb
    end function relvel_turbulent

    logical function tva_collision_drift()
        ! The TVA drift enters the grain-grain collisions when it exists and something collides
        tva_collision_drift = dust_tva .and. dust_drift_collisions .and. ntva > 1 .and. &
                              (dust_coagulation .or. dust_shattering .or. pah_freezing)
    end function tva_collision_drift

    subroutine store_tva_drift(ind_grid, ncache, wcell)
        ! Copy the cell-centred drift [code units] of the ncache grids' own cells into tva_wdrift,
        ! indexed by cell as uold, for the dust update in cooling_fine
        use amr_commons, only: ncoarse, ngridmax
        integer, intent(in) :: ncache
        integer, dimension(1:nvector), intent(in) :: ind_grid
        real(dp), dimension(1:nvector,1:2,1:2,1:2,1:ntva,1:ndim), intent(in) :: wcell
        integer :: i, i2, j2, k2, ind_son, iskip, j2max, k2max
        if (.not. allocated(tva_wdrift)) then
            allocate(tva_wdrift(1:ncoarse+twotondim*ngridmax, 1:ntva, 1:ndim))
            tva_wdrift = 0d0
        end if
        j2max = 0; k2max = 0
        if (ndim > 1) j2max = 1
        if (ndim > 2) k2max = 1
        do k2 = 0, k2max; do j2 = 0, j2max; do i2 = 0, 1
            ind_son = 1 + i2 + 2*j2 + 4*k2
            iskip = ncoarse + (ind_son-1)*ngridmax
            do i = 1, ncache
                tva_wdrift(iskip+ind_grid(i),1:ntva,1:ndim) = wcell(i,1+i2,1+j2,1+k2,1:ntva,1:ndim)
            end do
        end do; end do; end do
    end subroutine store_tva_drift

    pure subroutine gaussian_collision_speeds(dV, mu, V, v_stick, v_mean, v_rms)
        ! Speeds of a grain pair whose relative velocity is Gaussian, each component of variance
        ! dV^2/3, shifted by a systematic drift mu (the TVA drift difference of the two species):
        ! a skewed Maxwellian of the relative speed, f(v) = alpha/(sqrt(pi) mu) v
        ! [exp(-alpha^2 (v-mu)^2) - exp(-alpha^2 (v+mu)^2)], alpha = sqrt(3/2)/dV
        ! (Guillet et al. 2020, A&A 643, A17, Appendix C, after Flower et al. 2005).
        ! dV      => rms relative velocity of the random part [cm/s] (grain_relative_velocity)
        ! mu      => systematic relative drift [cm/s] (0 without TVA)
        ! V       => velocity limit of the collisions that count [cm/s] (sticking threshold)
        ! v_stick <= int_0^V v f(v) dv: collisions below V (coagulation, sticking; Eqs. 18-19)
        ! v_mean  <= int_0^inf v f(v) dv: all collisions (collision rate), sqrt(8/(3 pi)) dV for mu = 0
        ! v_rms   <= (dV^2 + mu^2)^1/2: rms relative speed (impact energy)
        real(dp), intent(in)  :: dV, mu, V
        real(dp), intent(out) :: v_stick, v_mean, v_rms
        real(dp), parameter :: sqrt_8_3pi = 0.9213177319235613d0, sqrt_pi = 1.7724538509055159d0
        real(dp) :: a, xi, chi, h, ex, e_xi

        v_rms = sqrt(dV**2 + mu**2)
        if (v_rms <= 0d0) then
            v_stick = 0d0; v_mean = 0d0
            return
        end if
        if (dV <= 1d-8 * mu) then
            ! pure drift (no random part): every collision at mu
            v_mean = mu
            v_stick = 0d0
            if (mu < V) v_stick = mu
            return
        end if
        a = sqrt(1.5d0) / dV
        xi = a * mu
        chi = a * max(V, 0d0)
        if (xi < 1d-4) then
            ! no drift (Eq. 18): f is a Maxwellian; the drift correction is O(xi^2)
            v_mean = sqrt_8_3pi * dV
            if (chi**2 >= 50d0) then
                ! (1 + chi^2) exp(-chi^2) < 1e-20 < 2^-54: the bracket below is 1 exactly
                v_stick = v_mean
            else
                v_stick = v_mean * (1d0 - (1d0 + chi**2) * exp(-chi**2))
            end if
            return
        end if
        e_xi = exp(-xi**2)
        v_mean = (e_xi / sqrt_pi + (xi + 0.5d0 / xi) * erf(xi)) / a
        if (chi <= 0d0) then
            ! no threshold (V <= 0): h and ex below vanish exactly, so no collision sticks
            v_stick = 0d0
            return
        end if
        if (chi - xi > 27d0) then
            ! threshold far above the distribution: every collision counts
            v_stick = v_mean
            return
        end if
        ! Eq. 19 / C.16, h = erf(xi) - (erf(chi+xi) - erf(chi-xi))/2 in erfc form, so that it keeps
        ! its precision when xi and chi are both several sigma
        if (chi >= xi) then
            h = 1d0 - erfc(xi) + 0.5d0 * erfc(chi + xi) - 0.5d0 * erfc(chi - xi)
        else
            h = -erfc(xi) + 0.5d0 * erfc(chi + xi) + 0.5d0 * erfc(xi - chi)
        end if
        ex = e_xi - 0.5d0 * (exp(-(chi - xi)**2) * (1d0 + chi / xi) &
                                   + exp(-(chi + xi)**2) * (1d0 - chi / xi))
        v_stick = (ex / sqrt_pi + (xi + 0.5d0 / xi) * h) / a
        v_stick = min(max(v_stick, 0d0), v_mean)
    end subroutine gaussian_collision_speeds

    subroutine dust_shock_destruction(tempvar,shocked_mass,metal_load,numofSN, &
                                        &SN_type,cell_vol,fraction_loadSN)
        ! This subroutines encapsulated the whole computation of
        ! destruction of dust in the gas shocked above 100 km/s
        ! tempvar         => uold for the cell chosen
        ! shocked_mass    => gas mass shocked above 100 km/s
        ! metal_load      => metal mass loaded in ejecta
        ! numofSN         => number SN events taking place of star particle
        ! SN_type         => type of SN event (Ia or II)
        ! cell_vol        => cell volume
        ! fraction_loadSN => fraction_loadSN
        implicit none

        real(dp),dimension(1:nvar),intent(inout)        :: tempvar
        real(dp),intent(in)                             :: shocked_mass
        real(dp),dimension(1:n_elements),intent(inout)  :: metal_load
        real(dp),intent(in)                             :: numofSN,cell_vol
        real(dp),intent(in)                             :: fraction_loadSN
        character(len=2),intent(in)                     :: SN_type

        integer                                         :: ii,jj,jj1,jj2,kk
        real(dp)                                        :: Mgas,Mdust
        real(dp)                                        :: dMdust,newMdust
        real(dp)                                        :: mmet
        real(dp),dimension(1:ndust)                     :: Mdust_sha
        real(dp),dimension(1:npah)                      :: Mpah_sha

        Mgas = tempvar(1)
        Mdust_sha(:) = 0.0d0

        ! 1. First do regular dust grains
        if (dust_SNdest) then
            do ii=1,ndchemtype
                jj1 = istart_chemtype(ii)
                jj2 = jj1 + dustbins_per_chemtype(ii) - 1
                do jj=jj1,jj2
                    Mdust = tempvar(idust-1+jj)
                    ! Yohan's model
                    ! (eqn 13 Granato,2021, and eqn 19 in Aoyama et al. 2017)
                    ! +size dependance like thermal sputtering
                    dMdust = -(1d0-(1d0-MIN(1d0-exp(-dustbins_props(jj)%SNdest_eff*0.1d0/dustbins_props(jj)%asize),1.0d0)*&
                                & MIN(shocked_mass/Mgas,1.0d0))**numofSN)*Mdust
                    newMdust = MAX(Mdust+dMdust,0d0)
                    dMdust = max(Mdust - newMdust,0d0)
                    tempvar(idust-1+jj) = newMdust

                    ! TODO: Code the production of smaller grains via shattering in shocks
                    
                    ! Move destroyed dust mass to the metal variables
                    if (dMdust.lt.0d0) then
                        print*,'NEGATIVE DUST IN SHOCK DESTRUCTION!!'
                        PRINT*, 'SN type:',SN_type
                        print*, 'dMdust:',dMdust
                        print*, 'newMdust:',newMdust
                        stop
                    end if
                    mmet = dMdust * cell_vol * fraction_loadSN
                    do kk = 1, dustbins_props(jj)%nelements
                        metal_load(dustbins_props(jj)%el_index(kk)) = metal_load(dustbins_props(jj)%el_index(kk)) + &
                            dustbins_props(jj)%el_mfractions(kk) * mmet
                    end do
                    if (dust_log) then
                        if (SN_type == 'II') then
                            dM_SNIId(npah+jj) = dM_SNIId(npah+jj) - dMdust*cell_vol
                        else
                            dM_SNIad(npah+jj) = dM_SNIad(npah+jj) - dMdust*cell_vol
                        end if
                    end if
                end do
            end do
        end if

#if NPAH>0
        ! 2. Now do PAHs
        if (dust_pahs .and. pah_sn_destruction) then
            do ii=1,npah
                Mdust = tempvar(ipah+ii-1)
                dMdust = -(1d0-(1d0-pahbins_props(ii)%SNdest_eff*MIN(shocked_mass/Mgas,1.0d0))**numofSN)*Mdust
                newMdust = MAX(Mdust+dMdust,0d0)
                dMdust = max(Mdust - newMdust,0d0)
                tempvar(ipah+ii-1) = newMdust
                ! Update carbon density with destroyed PAHs
                metal_load(pahbins_props(ii)%C_index) = metal_load(pahbins_props(ii)%C_index) + dMdust*cell_vol*fraction_loadSN ! carbon
                if (dust_log) then
                    if (SN_type == 'II') then
                        dM_SNIId(ii) = dM_SNIId(ii) - dMdust*cell_vol
                    else
                        dM_SNIad(ii) = dM_SNIad(ii) - dMdust*cell_vol
                    end if
                end if
            end do
        end if
#endif

        ! 3. Check that the metals and dust/pahs are not negative
        if (any(metal_load .lt. 0d0)) then
            print*,'NEGATIVE METALS AFTER SHOCK DESTRUCTION!!'
            PRINT*, 'SN type:',SN_type
            print*,'metals:',metal_load
            print*,'dust:',tempvar(idust:idust+ndust-1)
            if (dust_pahs) print*,'pahs:',tempvar(ipah:ipah+npah-1)
            print*,'tempvar: ',tempvar
            stop
        end if
        if (any(tempvar(idust:idust+ndust-1) .lt. 0d0)) then
            print*,'NEGATIVE DUST AFTER SHOCK DESTRUCTION!!'
            print*, 'SN type:',SN_type
            print*,'dust:',tempvar(idust:idust+ndust-1)
            stop
        end if
        if (dust_pahs .and. any(tempvar(ipah:ipah+npah-1) .lt. 0d0)) then
            print*,'NEGATIVE PAHS AFTER SHOCK DESTRUCTION!!'
            print*, 'SN type:',SN_type
            print*,'pahs:',tempvar(ipah:ipah+npah-1)
            stop
        end if
    end subroutine dust_shock_destruction

#ifdef RT
    subroutine rp_new_sweep()
        ! start a sweep: the cache entries of the previous one become invalid
        use amr_commons, only: ngridmax
        implicit none
        if (.not. allocated(rp_key)) then
            rp_n = min(RP_NMAX, twotondim*ngridmax)
            allocate(rp_key(rp_n), rp_stamp(rp_n))
            allocate(rp_val((1 + max(1, ntva))*ndim + max(1, ntva) + ntva + 2, rp_n))
            rp_key = 0
            rp_stamp = 0
        end if
        rp_sweep = rp_sweep + 1
    end subroutine rp_new_sweep

    subroutine rp_end_sweep()
        ! end a sweep: the cache is freed until the next one
        implicit none
        if (allocated(rp_key)) deallocate(rp_key, rp_stamp, rp_val)
    end subroutine rp_end_sweep

    subroutine radpressure_acc_once(icell, cell_state, cell_rt_state, ilevel, dx, gas_acc, tva_acc, &
                                    irtrap_share, drag_state)
        ! compute_gas_dust_radpressure_acc of the level cell icell (uold/rtuold index), computed
        ! once per sweep and copied for the other stencils that hold the cell; a cache collision
        ! recomputes, so the outputs are always those of the direct call
        use amr_commons, only: ncoarse, ngridmax
        use dust_radpressure_module, only: compute_gas_dust_radpressure_acc
        implicit none
        integer, intent(in) :: icell, ilevel
        real(dp), dimension(:), intent(in) :: cell_state, cell_rt_state
        real(dp), intent(in) :: dx
        real(dp), dimension(1:ndim), intent(out) :: gas_acc
        real(dp), dimension(max(1, ntva), 1:ndim), intent(out) :: tva_acc
        real(dp), dimension(max(1, ntva)), intent(out) :: irtrap_share
        real(dp), dimension(1:ntva+2), intent(out) :: drag_state
        integer :: s, n1, n2, n3
        ! slot of (grid, son): (grid - 1) 2^ndim + son - 1, modulo the cache size
        s = mod(mod(icell - ncoarse - 1, ngridmax)*twotondim + (icell - ncoarse - 1)/ngridmax, rp_n) + 1
        n1 = ndim
        n2 = n1 + max(1, ntva)*ndim
        n3 = n2 + max(1, ntva)
        if (rp_key(s) == icell .and. rp_stamp(s) == rp_sweep) then
            gas_acc = rp_val(1:n1, s)
            tva_acc = reshape(rp_val(n1+1:n2, s), (/ max(1, ntva), ndim /))
            irtrap_share = rp_val(n2+1:n3, s)
            drag_state = rp_val(n3+1:n3+ntva+2, s)
            return
        end if
        call compute_gas_dust_radpressure_acc(cell_state, cell_rt_state, ilevel, dx, gas_acc, tva_acc, &
                                              irtrap_share, drag_state)
        rp_key(s) = icell
        rp_stamp(s) = rp_sweep
        rp_val(1:n1, s) = gas_acc
        rp_val(n1+1:n2, s) = reshape(tva_acc, (/ n2 - n1 /))
        rp_val(n2+1:n3, s) = irtrap_share
        rp_val(n3+1:n3+ntva+2, s) = drag_state
    end subroutine radpressure_acc_once
#endif

    subroutine draine_ts_cells(ngrid, dx, Pg, Ptrap, rho_mix, eps, eps_tot, a_rad_g, a_rad_d, s_IRtrap, &
                               drag_state, do_irtrap, scale_v, scale_t, ts)
        use hydro_parameters, only: smallr, iu1, iu2, ju1, ju2, ku1, ku2
        ! Draine (2011) stopping time [code] of every TVA species at every cell of a stencil, from
        ! the magnitude of its full driving acceleration D (main.tex eq:draine_terminal): G(s) is
        ! nonlinear in the drift, so in 2D/3D t_s(|D|) differs from t_s(|D_idim|) of a direction
        ! sweep. D_k = grad(P_g)/rho + a_k - a_mix (- the trapped-IR term), with the gradients of
        ! the flux routine: central inside the stencil, one-sided on its outer planes. In 1D this is
        ! t_s(|D_x|), bit for bit the value the flux routine had computed from its own D_x.
        integer, intent(in) :: ngrid
        real(dp), intent(in) :: dx, scale_v, scale_t
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2), intent(in) :: Pg, Ptrap, rho_mix, eps_tot
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:ntva), intent(in) :: eps, s_IRtrap
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:ndim), intent(in) :: a_rad_g
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:ntva, 1:ndim), intent(in) :: a_rad_d
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:ntva+2), intent(in) :: drag_state
        logical, intent(in) :: do_irtrap
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:ntva), intent(out) :: ts
        integer :: l, i, j, k, d, jbin, i0, j0, k0, lo, hi, c
        real(dp) :: gP, gT, amix, rho
        real(dp), dimension(1:ntva) :: D2
        do k = ku1, ku2; do j = ju1, ju2; do i = iu1, iu2; do l = 1, ngrid
            rho = max(rho_mix(l,i,j,k), smallr)
            D2 = 0.0_dp
            do d = 1, ndim
                i0 = 0; j0 = 0; k0 = 0
                if (d == 1) then; i0 = 1; c = i; lo = iu1; hi = iu2; end if
                if (d == 2) then; j0 = 1; c = j; lo = ju1; hi = ju2; end if
                if (d == 3) then; k0 = 1; c = k; lo = ku1; hi = ku2; end if
                if (c == lo) then
                    gP = (Pg(l,i+i0,j+j0,k+k0) - Pg(l,i,j,k)) / dx
                    gT = (Ptrap(l,i+i0,j+j0,k+k0) - Ptrap(l,i,j,k)) / dx
                else if (c == hi) then
                    gP = (Pg(l,i,j,k) - Pg(l,i-i0,j-j0,k-k0)) / dx
                    gT = (Ptrap(l,i,j,k) - Ptrap(l,i-i0,j-j0,k-k0)) / dx
                else
                    gP = (Pg(l,i+i0,j+j0,k+k0) - Pg(l,i-i0,j-j0,k-k0)) / (2.0_dp * dx)
                    gT = (Ptrap(l,i+i0,j+j0,k+k0) - Ptrap(l,i-i0,j-j0,k-k0)) / (2.0_dp * dx)
                end if
                amix = (1.0_dp - eps_tot(l,i,j,k)) * a_rad_g(l,i,j,k,d)
                do jbin = 1, ntva
                    amix = amix + eps(l,i,j,k,jbin) * a_rad_d(l,i,j,k,jbin,d)
                end do
                do jbin = 1, ntva
                    D2(jbin) = D2(jbin) + (gP / rho + a_rad_d(l,i,j,k,jbin,d) - amix &
                        - merge(gT * (s_IRtrap(l,i,j,k,jbin) / max(rho_mix(l,i,j,k) * eps(l,i,j,k,jbin), smallr) &
                                      - 1.0_dp / rho), 0.0_dp, do_irtrap))**2
                end do
            end do
            do jbin = 1, ntva
                ts(l,i,j,k,jbin) = draine2011_stopping_time(tva_a_cm(jbin), tva_s_cgs(jbin), sqrt(D2(jbin)) * scale_v / scale_t, &
                    drag_state(l,i,j,k,1), drag_state(l,i,j,k,2), drag_state(l,i,j,k,2+jbin)) / scale_t
            end do
        end do; end do; end do; end do
    end subroutine draine_ts_cells

    subroutine get_dust_courant_dt(ilevel)
        ! ====================================================================
        ! Compute the dust-drift CFL timestep constraint by accessing uold
        ! directly and evaluating the true face pressure gradient.
        !
        ! The subroutine reuses the full AMR stencil-building infrastructure
        ! from dust_upwind_correct1 and mirrors the primitive-extraction step
        ! from calculate_pure_drag_fluxes so that the CFL bound is tight and
        ! consistent with the numerical scheme being stabilised.
        !
        !   (1) Advection (hyperbolic) CFL:
        !         dt <= courant_factor * dx / |w_drift_face|
        !       where w_drift_face is the TVA drift velocity evaluated using
        !       the true face pressure gradient (P_R - P_L)/dx.
        !
        ! MPI reduces to the global minimum and updates dtnew(ilevel).
        ! ====================================================================
        use amr_commons
        use const
        use hydro_commons
        use hydro_parameters, only: courant_factor, smallr, smallc, gamma, neul, npah
#ifdef RT
        use rt_hydro_commons, only: rtuold, nrtvar
        use dust_radpressure_module, only: compute_gas_dust_radpressure_acc
        use rt_parameters, only: rt_isIR, rt_isIRtrap, iIRtrapVar
#endif
        use mpi_mod
#if NGSD > 0
        use dust_gsd, only: gsd_rlo, gsd_rhi
#endif
        implicit none
        integer, intent(in) :: ilevel
#if NGSD > 0
        real(dp) :: gsd_wfac, gsd_ts_bound
#endif

        ! ----------------------------------------------------------------
        ! Stencil workspace (same dimensions / SAVE as dust_upwind_correct1)
        ! ----------------------------------------------------------------
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:nvar_all), save :: uloc

        integer, dimension(1:nvector), save :: ind_grid, ind_cell, ind_father
        integer, dimension(1:nvector), save :: igrid_nbor, ind_exist, ind_nexist, ind_buffer
        integer, dimension(1:nvector, 1:threetondim) :: nbors_father_cells
        integer, dimension(1:nvector, 0:twondim)     :: ibuffer_father
        real(dp), dimension(1:nvector, 0:twondim, 1:nvar_all) :: u1
        real(dp), dimension(1:nvector, 1:twotondim,  1:nvar_all) :: u2

        ! ----------------------------------------------------------------
        ! Cell-centred primitive fields (same structure as calc_pure_drag)
        ! ----------------------------------------------------------------
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2),          save :: Pg, rho_mix, c_s, eps_tot_arr
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:ntva), save :: eps_arr

        ! Radiation acceleration arrays
#ifdef RT
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:ndim), save :: a_rad_g
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:ntva, 1:ndim), save :: a_rad_d

        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:nrtvar), save :: rt_uloc
        real(dp), dimension(1:nvector, 0:twondim, 1:nrtvar) :: rt_u1
        real(dp), dimension(1:nvector, 1:twotondim, 1:nrtvar) :: rt_u2
#endif

        ! ----------------------------------------------------------------
        ! Loop indices, scalars
        ! ----------------------------------------------------------------
        integer  :: i, j, k, l, jbin, idim, ivar, ind_son, iskip
        integer  :: ncache, ngrid, igrid, nexist, nbuffer, ind_father_idx
        integer  :: i0, j0, k0, i1, j1, k1, i2, j2, k2, i3, j3, k3
        integer  :: i1min, i1max, j1min, j1max, k1min, k1max
        integer  :: i2min, i2max, j2min, j2max, k2min, k2max
        integer  :: i3min, i3max, j3min, j3max, k3min, k3max
        integer  :: ilo, ihi, jlo, jhi, klo, khi

        real(dp) :: dx, scale, dt_loc, dt_all, dtcell
        real(dp) :: scale_l, scale_t, scale_d, scale_v, scale_nH, scale_T2
        real(dp), dimension(1:ntva) :: agrain_code, sgrain_code, t_s_face_arr

        ! Face-centred quantities
        real(dp) :: Pg_L, Pg_R, Pg_face
        real(dp) :: rho_L, rho_R, rho_face, rho_g_face
        real(dp) :: eps_tot_L, eps_tot_R, eps_tot_face
        real(dp) :: eps_face_bin, c_s_face
        real(dp) :: grad_P, t_s_face, avg_ts_face, u_drift, D_i
        real(dp) :: eken, rho_gas_cell, erad_cell
        integer  :: irad
        ! Trapped-IR radiation pressure and per-bin Rosseland opacity share.
        ! Declared unconditionally: the drift driver below references them
        ! outside the #ifdef RT guards (they stay zero without RT).
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2) :: Ptrap
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:ntva), save :: s_IRtrap
        ! n_H, T and per-bin Coulomb coefficient for the Draine drag laws
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:ntva+2), save :: drag_state
        real(dp) :: Ptrap_L, Ptrap_R, grad_Ptrap
        real(dp), dimension(1:ntva) :: s_IRtrap_face
        logical  :: do_irtrap
        real(dp) :: a_rad_g_face, a_rad_mix, w_g, w_d_val, sum_eps_ts_D
        real(dp) :: w_cap, wmax_all
        integer(kind=8) :: nclip_all
        real(dp), dimension(1:ntva) :: a_rad_d_face, D_bin
        ! Draine stopping times from |D| (2D/3D) at the stencil cells; a face takes their mean
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:ntva), save :: ts_draine
        logical  :: draine_cells

#ifndef WITHOUTMPI
        integer  :: info
#endif

        call check_tva_rt_params()
        if (numbtot(1,ilevel) == 0) return

        call units(scale_l, scale_t, scale_d, scale_v, scale_nH, scale_T2)

        agrain_code = tva_a_cm / scale_l
        sgrain_code = tva_s_cgs / scale_d

        scale  = boxlen / dble(icoarse_max - icoarse_min + 1)
        dx     = 0.5d0**ilevel * scale
        dt_loc = dtnew(ilevel)      ! upper bound: current level timestep

        ! ----------------------------------------------------------------
        ! PART A: Simple analytic CFL for the drift-test mode
        ! ----------------------------------------------------------------
        if (use_w_drift_test) then
#if NGSD > 0
            ! GSD: the bins' fastest grains (the test drift at their edges), at the Courant number 1/(2 ndim)
            ! that keeps every bin inside its bounds (calculate_gsd_drag_fluxes)
            gsd_wfac = 1.0_dp
            if (gsd_w_test_a0 > 0.0_dp) then
                gsd_wfac = 0.0_dp
                do jbin = 1, ntva
                    gsd_wfac = max(gsd_wfac, abs(tva_a_cm(jbin) * gsd_rlo(jbin)**(1.0_dp/3.0_dp) / gsd_w_test_a0 &
                        & - gsd_w_test_offset), abs(tva_a_cm(jbin) * gsd_rhi(jbin)**(1.0_dp/3.0_dp) / gsd_w_test_a0 &
                        & - gsd_w_test_offset))
                end do
            end if
            do i = 1, ndim
                if (abs(w_drift_test(i)) * gsd_wfac > 0.0_dp) &
                    dt_loc = min(dt_loc, min(courant_factor, 0.5_dp) * dx / (dble(ndim) * abs(w_drift_test(i)) * gsd_wfac))
            end do
#else
            do i = 1, ndim
                if (abs(w_drift_test(i)) > 0.0_dp) &
                    dt_loc = min(dt_loc, courant_factor * dx / abs(w_drift_test(i)))
            end do
#endif
        end if

        ! ----------------------------------------------------------------
        ! PART B: Stencil-based CFL using the true face pressure gradient
        ! ----------------------------------------------------------------
        if (.not. use_w_drift_test) then
#ifdef RT
            if (dust_radpressure) call rp_new_sweep()
#endif
            ! Index bounds — identical to dust_upwind_correct1
            i1min=0; i1max=0; i2min=0; i2max=0; i3min=1; i3max=1
            j1min=0; j1max=0; j2min=0; j2max=0; j3min=1; j3max=1
            k1min=0; k1max=0; k2min=0; k2max=0; k3min=1; k3max=1
            if (ndim>0) then; i1max=2; i2max=1; i3max=2; end if
            if (ndim>1) then; j1max=2; j2max=1; j3max=2; end if
            if (ndim>2) then; k1max=2; k2max=1; k3max=2; end if

            ilo = min(1,iu1+1); ihi = max(1,iu2-1)
            jlo = min(1,ju1+1); jhi = max(1,ju2-1)
            klo = min(1,ku1+1); khi = max(1,ku2-1)

            ncache = active(ilevel)%ngrid
            do igrid = 1, ncache, nvector
                ngrid = min(nvector, ncache - igrid + 1)
                do i = 1, ngrid
                    ind_grid(i) = active(ilevel)%igrid(igrid+i-1)
                end do

                ! Get the father cells for this batch of grids
                do i = 1, ngrid
                    ind_cell(i) = father(ind_grid(i))
                end do
                call get3cubefather(ind_cell, nbors_father_cells, ngrid, ilevel)

                ! ============================================================
                ! Fill uloc stencil — identical to dust_upwind_correct1
                ! ============================================================
                do k1=k1min,k1max; do j1=j1min,j1max; do i1=i1min,i1max
                    nbuffer=0; nexist=0
                    ind_father_idx = 1+i1+3*j1+9*k1
                    do i = 1, ngrid
                        igrid_nbor(i) = son(nbors_father_cells(i, ind_father_idx))
                        if (igrid_nbor(i) > 0) then
                            nexist = nexist+1; ind_exist(nexist) = i
                        else
                            nbuffer = nbuffer+1; ind_nexist(nbuffer) = i
                            ind_buffer(nbuffer) = nbors_father_cells(i, ind_father_idx)
                        end if
                    end do

                    if (nbuffer > 0) then
                        call getnborfather(ind_buffer, ibuffer_father, nbuffer, ilevel)
                        do j=0,twondim; do ivar=1,nvar_all; do i=1,nbuffer
                            u1(i,j,ivar) = uold(ibuffer_father(i,j), ivar)
                        end do; end do; end do
                        call interpol_hydro(u1, u2, nbuffer)

#ifdef RT
                        if (dust_radpressure) then
                            do j=0,twondim; do ivar=1,nrtvar; do i=1,nbuffer
                                rt_u1(i,j,ivar) = rtuold(ibuffer_father(i,j), ivar)
                            end do; end do; end do
                            call rt_interpol_hydro(rt_u1, rt_u2, nbuffer)
                        end if
#endif
                    end if

                    do k2=k2min,k2max; do j2=j2min,j2max; do i2=i2min,i2max
                        ind_son = 1+i2+2*j2+4*k2
                        iskip   = ncoarse + (ind_son-1)*ngridmax
                        do i=1,nexist; ind_cell(i) = iskip + igrid_nbor(ind_exist(i)); end do
                        i3=1; j3=1; k3=1
                        if (ndim>0) i3 = 1+2*(i1-1)+i2
                        if (ndim>1) j3 = 1+2*(j1-1)+j2
                        if (ndim>2) k3 = 1+2*(k1-1)+k2
                        do ivar=1,nvar_all
                            do i=1,nexist;  uloc(ind_exist(i), i3,j3,k3,ivar) = uold(ind_cell(i),ivar); end do
                            do i=1,nbuffer; uloc(ind_nexist(i),i3,j3,k3,ivar) = u2(i,ind_son,ivar);     end do
                        end do

#ifdef RT
                        if (dust_radpressure) then
                            do ivar=1,nrtvar
                                do i=1,nexist;  rt_uloc(ind_exist(i), i3,j3,k3,ivar) = rtuold(ind_cell(i),ivar); end do
                                do i=1,nbuffer; rt_uloc(ind_nexist(i),i3,j3,k3,ivar) = rt_u2(i,ind_son,ivar);     end do
                            end do

                            ! Compute the radiation pressures for each cell (level cells: once per sweep)
                            do i=1,nexist
                                call radpressure_acc_once(ind_cell(i), uloc(ind_exist(i),i3,j3,k3,:),&
                                                                        rt_uloc(ind_exist(i),i3,j3,k3,:),& 
                                                                        ilevel,dx,& 
                                                                        a_rad_g(ind_exist(i),i3,j3,k3,:),&
                                                                        a_rad_d(ind_exist(i),i3,j3,k3,:,:),&
                                                                        s_IRtrap(ind_exist(i),i3,j3,k3,:),&
                                                                        drag_state(ind_exist(i),i3,j3,k3,:))
                            end do
                            do i=1,nbuffer
                                call compute_gas_dust_radpressure_acc(uloc(ind_nexist(i),i3,j3,k3,:),&
                                                                        rt_uloc(ind_nexist(i),i3,j3,k3,:),& 
                                                                        ilevel,dx,& 
                                                                        a_rad_g(ind_nexist(i),i3,j3,k3,:),&
                                                                        a_rad_d(ind_nexist(i),i3,j3,k3,:,:),&
                                                                        s_IRtrap(ind_nexist(i),i3,j3,k3,:),&
                                                                        drag_state(ind_nexist(i),i3,j3,k3,:))
                            end do
                        end if
#endif
                    end do; end do; end do
                end do; end do; end do

                ! ============================================================
                ! STEP 1: Cell-centred primitive extraction
                ! ============================================================
                do k=ku1,ku2; do j=ju1,ju2; do i=iu1,iu2; do l=1,ngrid
                    if (tva_test_mode == TVA_TEST_DIFFUSE) then
                        rho_mix(l,i,j,k) = 1.0_dp
                    else
                        rho_mix(l,i,j,k) = max(uloc(l,i,j,k,1), smallr)
                    end if
                    eps_tot_arr(l,i,j,k) = 0.0_dp
                    do jbin = 1, ntva
                        eps_arr(l,i,j,k,jbin) = uloc(l,i,j,k,ipah+jbin-1) / rho_mix(l,i,j,k)
                        eps_tot_arr(l,i,j,k)  = eps_tot_arr(l,i,j,k) + eps_arr(l,i,j,k,jbin)
                    end do
                    eps_tot_arr(l,i,j,k) = min(max(eps_tot_arr(l,i,j,k), 0.0_dp), 1.0_dp-smallr)
                    rho_gas_cell = rho_mix(l,i,j,k) * (1.0_dp - eps_tot_arr(l,i,j,k))

                    eken = 0.0_dp
                    do idim = 1, ndim
                        eken = eken + uloc(l,i,j,k,idim+1)**2
                    end do
                    eken = half * eken / rho_mix(l,i,j,k)**2

                    ! Same NENER subtraction as the flux routines (see comment there).
                    erad_cell = 0.0_dp
#if NENER>0
                    do irad = 1, nener
                        erad_cell = erad_cell + uloc(l,i,j,k,nhydro+irad) / rho_mix(l,i,j,k)
                    end do
#endif

                    if (tva_test_mode == TVA_TEST_DIFFUSE) then
                        Pg(l,i,j,k)  = (1.0_dp - eps_tot_arr(l,i,j,k)) * rho_mix(l,i,j,k)
                        c_s(l,i,j,k) = 1.0_dp
                    else
                        ! the Godunov pressure (ctoprim): all the internal energy is the gas's
                        Pg(l,i,j,k)  = max((gamma-1.0_dp) * rho_mix(l,i,j,k) * &
                            max(uloc(l,i,j,k,neul)/rho_mix(l,i,j,k) - eken - erad_cell, &
                                smallc**2/gamma/(gamma-1.0_dp)), &
                            smallr * smallc**2)
                        c_s(l,i,j,k) = sqrt(gamma * Pg(l,i,j,k) / max(rho_gas_cell, smallr))
                    end if
                end do; end do; end do; end do

                ! Trapped-IR pressure, same definition as the flux routine so
                ! this CFL bound applies to the drift actually taken.
                do_irtrap = .false.
#if defined(RT) && NENER>0
                do_irtrap = rt_isIR .and. rt_isIRtrap
#endif
                Ptrap = 0.0_dp
#ifndef RT
                ! Without RT nothing fills the share array; it is a save
                ! variable, so zero it rather than read it uninitialised.
                s_IRtrap = 0.0_dp
#endif
#if defined(RT) && NENER>0
                if (do_irtrap) then
                    do k=ku1,ku2; do j=ju1,ju2; do i=iu1,iu2; do l=1,ngrid
                        Ptrap(l,i,j,k) = (gamma_rad(iIRtrapVar-nhydro) - 1.0_dp) &
                                       * max(uloc(l,i,j,k,iIRtrapVar), 0.0_dp)
                    end do; end do; end do; end do
                end if
#endif

                ! Draine drag: the cells' stopping times of their full |D|, as the fluxes
                draine_cells = draine_on .and. (tva_test_mode == TVA_TEST_NONE &
                               .or. tva_test_mode >= TVA_TEST_SPRESS)
#ifdef RT
                if (draine_cells) call draine_ts_cells(ngrid, dx, Pg, Ptrap, rho_mix, eps_arr, eps_tot_arr, &
                                                       a_rad_g, a_rad_d, s_IRtrap, drag_state, do_irtrap, &
                                                       scale_v, scale_t, ts_draine)
#else
                draine_cells = .false.
#endif

                ! ============================================================
                ! STEP 2: Face CFL from true pressure gradient
                ! ============================================================
                do idim = 1, ndim
                    do k = merge(kf1, klo, idim == 3), merge(kf2, khi, idim == 3)
                    do j = merge(jf1, jlo, idim == 2), merge(jf2, jhi, idim == 2)
                    do i = merge(if1, ilo, idim == 1), merge(if2, ihi, idim == 1)
                        do l = 1, ngrid

                            ! --- Gather left/right cell quantities at this face ---
                            if (idim == 1) then
                                Pg_L      = Pg(l,i-1,j,k);       Pg_R      = Pg(l,i,j,k)
                                Ptrap_L   = Ptrap(l,i-1,j,k);    Ptrap_R   = Ptrap(l,i,j,k)
                                s_IRtrap_face(1:ntva) = half * (s_IRtrap(l,i-1,j,k,1:ntva) + s_IRtrap(l,i,j,k,1:ntva))
                                rho_L     = rho_mix(l,i-1,j,k);  rho_R     = rho_mix(l,i,j,k)
                                eps_tot_L = eps_tot_arr(l,i-1,j,k); eps_tot_R = eps_tot_arr(l,i,j,k)
                                c_s_face  = half * (c_s(l,i-1,j,k) + c_s(l,i,j,k))
#ifdef RT
                                if (dust_radpressure) then
                                    a_rad_g_face = half * (a_rad_g(l,i-1,j,k,idim) + a_rad_g(l,i,j,k,idim))
                                    do jbin = 1, ntva
                                        a_rad_d_face(jbin) = half * (a_rad_d(l,i-1,j,k,jbin,idim) + a_rad_d(l,i,j,k,jbin,idim))
                                    end do
                                else
                                    a_rad_g_face = 0.0_dp
                                    a_rad_d_face = 0.0_dp
                                end if
#else
                                a_rad_g_face = 0.0_dp
                                a_rad_d_face = 0.0_dp
#endif
                            else if (idim == 2) then
                                Pg_L      = Pg(l,i,j-1,k);       Pg_R      = Pg(l,i,j,k)
                                Ptrap_L   = Ptrap(l,i,j-1,k);    Ptrap_R   = Ptrap(l,i,j,k)
                                s_IRtrap_face(1:ntva) = half * (s_IRtrap(l,i,j-1,k,1:ntva) + s_IRtrap(l,i,j,k,1:ntva))
                                rho_L     = rho_mix(l,i,j-1,k);  rho_R     = rho_mix(l,i,j,k)
                                eps_tot_L = eps_tot_arr(l,i,j-1,k); eps_tot_R = eps_tot_arr(l,i,j,k)
                                c_s_face  = half * (c_s(l,i,j-1,k) + c_s(l,i,j,k))
#ifdef RT
                                if (dust_radpressure) then
                                    a_rad_g_face = half * (a_rad_g(l,i,j-1,k,idim) + a_rad_g(l,i,j,k,idim))
                                    do jbin = 1, ntva
                                        a_rad_d_face(jbin) = half * (a_rad_d(l,i,j-1,k,jbin,idim) + a_rad_d(l,i,j,k,jbin,idim))
                                    end do
                                else
                                    a_rad_g_face = 0.0_dp
                                    a_rad_d_face = 0.0_dp
                                end if
#else
                                a_rad_g_face = 0.0_dp
                                a_rad_d_face = 0.0_dp
#endif
                            else
                                Pg_L      = Pg(l,i,j,k-1);       Pg_R      = Pg(l,i,j,k)
                                Ptrap_L   = Ptrap(l,i,j,k-1);    Ptrap_R   = Ptrap(l,i,j,k)
                                s_IRtrap_face(1:ntva) = half * (s_IRtrap(l,i,j,k-1,1:ntva) + s_IRtrap(l,i,j,k,1:ntva))
                                rho_L     = rho_mix(l,i,j,k-1);  rho_R     = rho_mix(l,i,j,k)
                                eps_tot_L = eps_tot_arr(l,i,j,k-1); eps_tot_R = eps_tot_arr(l,i,j,k)
                                c_s_face  = half * (c_s(l,i,j,k-1) + c_s(l,i,j,k))
#ifdef RT
                                if (dust_radpressure) then
                                    a_rad_g_face = half * (a_rad_g(l,i,j,k-1,idim) + a_rad_g(l,i,j,k,idim))
                                    do jbin = 1, ntva
                                        a_rad_d_face(jbin) = half * (a_rad_d(l,i,j,k-1,jbin,idim) + a_rad_d(l,i,j,k,jbin,idim))
                                    end do
                                else
                                    a_rad_g_face = 0.0_dp
                                    a_rad_d_face = 0.0_dp
                                end if
#else
                                a_rad_g_face = 0.0_dp
                                a_rad_d_face = 0.0_dp
#endif
                            end if

                            grad_P       = (Pg_R - Pg_L) / dx
                            grad_Ptrap   = (Ptrap_R - Ptrap_L) / dx
                            Pg_face      = half * (Pg_L + Pg_R)
                            rho_face     = half * (rho_L + rho_R)
                            eps_tot_face = half * (eps_tot_L + eps_tot_R)
                            eps_tot_face = min(max(eps_tot_face, 0.0_dp), 1.0_dp - smallr)
                            rho_g_face   = max(rho_face * (1.0_dp - eps_tot_face), smallr)

                            do jbin = 1, ntva
                                if (idim == 1) then
                                    eps_face_bin = half * (eps_arr(l,i-1,j,k,jbin) + eps_arr(l,i,j,k,jbin))
                                else if (idim == 2) then
                                    eps_face_bin = half * (eps_arr(l,i,j-1,k,jbin) + eps_arr(l,i,j,k,jbin))
                                else
                                    eps_face_bin = half * (eps_arr(l,i,j,k-1,jbin) + eps_arr(l,i,j,k,jbin))
                                end if
                                eps_face_bin = max(eps_face_bin, 0.0_dp)

                                if (tva_test_mode == TVA_TEST_DIFFUSE) then
                                    t_s_face = 0.1_dp
                                else if (tva_test_mode == TVA_TEST_SHOCK) then
                                    t_s_face = eps_face_bin * rho_face / drag_coefficient(max(jbin-npah,1))
                                else if (tva_test_mode == TVA_TEST_BLAST1D) then
                                    t_s_face = 6d-3
                                else
                                    t_s_face = epstein_coef * (sgrain_code(jbin) * agrain_code(jbin)) / &
                                        max(rho_g_face * c_s_face, smallr)
                                end if

                                t_s_face_arr(jbin) = t_s_face
                            end do

                            a_rad_mix = (1.0_dp - eps_tot_face) * a_rad_g_face
                            do jbin = 1, ntva
                                if (idim == 1) then
                                    eps_face_bin = half * (eps_arr(l,i-1,j,k,jbin) + eps_arr(l,i,j,k,jbin))
                                else if (idim == 2) then
                                    eps_face_bin = half * (eps_arr(l,i,j-1,k,jbin) + eps_arr(l,i,j,k,jbin))
                                else
                                    eps_face_bin = half * (eps_arr(l,i,j,k-1,jbin) + eps_arr(l,i,j,k,jbin))
                                end if
                                eps_face_bin = max(eps_face_bin, 0.0_dp)
                                a_rad_mix = a_rad_mix + eps_face_bin * a_rad_d_face(jbin)
                            end do

                            sum_eps_ts_D = 0.0_dp
                            do jbin = 1, ntva
                                if (idim == 1) then
                                    eps_face_bin = half * (eps_arr(l,i-1,j,k,jbin) + eps_arr(l,i,j,k,jbin))
                                else if (idim == 2) then
                                    eps_face_bin = half * (eps_arr(l,i,j-1,k,jbin) + eps_arr(l,i,j,k,jbin))
                                else
                                    eps_face_bin = half * (eps_arr(l,i,j,k-1,jbin) + eps_arr(l,i,j,k,jbin))
                                end if
                                eps_face_bin = max(eps_face_bin, 0.0_dp)
                                D_bin(jbin) = grad_P / max(rho_face, smallr) + a_rad_d_face(jbin) - a_rad_mix
                                if (do_irtrap) then
                                    D_bin(jbin) = D_bin(jbin) - grad_Ptrap *          &
                                        ( s_IRtrap_face(jbin)                         &
                                          / max(eps_face_bin * rho_face, smallr)      &
                                          - 1.0_dp / max(rho_face, smallr) )
                                end if
                                ! Draine (2011) drag is nonlinear in the drift, so its
                                ! stopping time needs the driving acceleration D first.
                                if (draine_cells) then
                                    if (idim == 1) then
                                        t_s_face_arr(jbin) = half * (ts_draine(l,i-1,j,k,jbin) + ts_draine(l,i,j,k,jbin))
                                    else if (idim == 2) then
                                        t_s_face_arr(jbin) = half * (ts_draine(l,i,j-1,k,jbin) + ts_draine(l,i,j,k,jbin))
                                    else
                                        t_s_face_arr(jbin) = half * (ts_draine(l,i,j,k-1,jbin) + ts_draine(l,i,j,k,jbin))
                                    end if
                                end if
                                sum_eps_ts_D = sum_eps_ts_D + eps_face_bin * t_s_face_arr(jbin) * D_bin(jbin)
                            end do

                            ! The dust update sums ndim independent directional flux
                            ! divergences (dust_upwind_correct1/2), so the per-direction
                            ! bound needs a 1/ndim -- cmpdt does the equivalent with
                            ! ndim*c + sum|u| (hydro/courant_fine.f90:288-296). Without it a
                            ! 3D cell can lose more dust in one step than it holds.
                            ! The cap must match the one applied in the flux routines, or
                            ! this bound would not be a bound on the drift actually used.
                            w_cap = tva_wmax_cs * c_s_face
                            w_g = -sum_eps_ts_D
                            if (tva_wmax_cs > 0.0_dp .and. abs(w_g) > w_cap) then
                                tva_nclip = tva_nclip + 1
                                tva_wmax_seen = max(tva_wmax_seen, abs(w_g) / max(c_s_face, smallc))
                                w_g = sign(w_cap, w_g)
                            end if
                            u_drift = abs(w_g)
                            if (u_drift > 0.0_dp) then
                                dtcell = courant_factor * dx / (dble(ndim) * u_drift)
                                dt_loc = min(dt_loc, dtcell)
                            end if

#if NGSD > 0
                            ! GSD: <t_s> bounded by every bin's largest grains (a_max/a_ref = r_hi^(1/3))
                            gsd_ts_bound = 0.0_dp
                            do jbin = 1, ntva
                                if (idim == 1) then
                                    eps_face_bin = half * (eps_arr(l,i-1,j,k,jbin) + eps_arr(l,i,j,k,jbin))
                                else if (idim == 2) then
                                    eps_face_bin = half * (eps_arr(l,i,j-1,k,jbin) + eps_arr(l,i,j,k,jbin))
                                else
                                    eps_face_bin = half * (eps_arr(l,i,j,k-1,jbin) + eps_arr(l,i,j,k,jbin))
                                end if
                                gsd_ts_bound = gsd_ts_bound + max(eps_face_bin, 0.0_dp) * t_s_face_arr(jbin) * &
                                    & gsd_rhi(jbin)**(1.0_dp/3.0_dp) * abs(D_bin(jbin))
                            end do
#endif
                            do jbin = 1, ntva
                                w_d_val = t_s_face_arr(jbin) * D_bin(jbin) - sum_eps_ts_D
                                if (tva_wmax_cs > 0.0_dp .and. abs(w_d_val) > w_cap) then
                                    tva_nclip = tva_nclip + 1
                                    tva_wmax_seen = max(tva_wmax_seen, abs(w_d_val) / max(c_s_face, smallc))
                                    w_d_val = sign(w_cap, w_d_val)
                                end if
                                u_drift = abs(w_d_val)
#if NGSD > 0
                                ! GSD: the bin's fastest grains, at its upper edge, at the Courant number 1/(2 ndim)
                                ! that keeps every bin inside its bounds (calculate_gsd_drag_fluxes). Uncapped, the
                                ! node drifts are linear in a, which every law holds exactly, so the edges bound them;
                                ! a capped cell's law is scaled to the cap there, so the cap bounds it
                                u_drift = gsd_rhi(jbin)**(1.0_dp/3.0_dp) * t_s_face_arr(jbin) * abs(D_bin(jbin)) + gsd_ts_bound
                                if (tva_wmax_cs > 0.0_dp) u_drift = min(u_drift, w_cap)
                                if (u_drift > 0.0_dp) dt_loc = min(dt_loc, min(courant_factor, 0.5_dp) * dx / &
                                    & (dble(ndim) * u_drift))
#else
                                if (u_drift > 0.0_dp) then
                                    dtcell = courant_factor * dx / (dble(ndim) * u_drift)
                                    dt_loc = min(dt_loc, dtcell)
                                end if
#endif
                            end do
                        end do
                    end do; end do; end do
                end do
            end do
#ifdef RT
            call rp_end_sweep()
#endif
        end if
        dt_all = dt_loc
        nclip_all = tva_nclip
        wmax_all = tva_wmax_seen
#ifndef WITHOUTMPI
        call MPI_ALLREDUCE(dt_loc, dt_all, 1, MPI_DOUBLE_PRECISION, MPI_MIN, MPI_COMM_WORLD, info)
        if (dust_debug) then   ! the clipping report: two more global reductions per level and step
            call MPI_ALLREDUCE(tva_nclip, nclip_all, 1, MPI_INTEGER8, MPI_SUM, MPI_COMM_WORLD, info)
            call MPI_ALLREDUCE(tva_wmax_seen, wmax_all, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, info)
        end if
#endif
        ! Say so when the drift is what is setting the timestep. t_s ~ 1/rho_gas, so a
        ! single low-density cell can throttle every rank; without this the collapse is
        ! invisible. Once per coarse step, rank 1 only.
        if (myid == 1 .and. dt_all < dtnew(ilevel) .and. nstep_coarse /= tva_last_warn_step) then
            tva_last_warn_step = nstep_coarse
            write(*,'(A,I3,A,ES10.3,A,ES10.3)') &
                ' TVA: dust drift sets dt at level ', ilevel, ': ', dt_all, ' vs hydro ', dtnew(ilevel)
            if (dust_debug .and. nclip_all > 0) write(*,'(A,I12,A,ES10.3)') &
                '      drift clipped at tva_wmax_cs*c_s in ', nclip_all, &
                ' faces; max |w|/c_s = ', wmax_all
        end if
        tva_nclip = 0
        tva_wmax_seen = 0d0
        dtnew(ilevel) = min(dtnew(ilevel), dt_all)

    end subroutine get_dust_courant_dt

    subroutine dust_upwind_correct1(ind_grid,ncache,ilevel)
        use amr_commons
        use hydro_commons
#if NGSD > 0
        use dust_gsd, only: gsd_iN
#endif
        implicit none
        integer::ilevel,ncache
        integer,dimension(1:nvector)::ind_grid

        ! Cache blocks matching the sizes found in godfine1
        real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar_all),save::uloc
        logical ,dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2),save::ok
        real(dp),dimension(1:nvector,if1:if2,jf1:jf2,kf1:kf2,1:ntva,1:ndim),save::dflux
        real(dp),dimension(1:nvector,if1:if2,jf1:jf2,kf1:kf2,1:ndim),save::eflux
#if NGSD > 0
        ! the GSD bins' number fluxes (calculate_gsd_drag_fluxes)
        real(dp),dimension(1:nvector,if1:if2,jf1:jf2,kf1:kf2,1:ntva,1:ndim),save::nflux
        ! the stencil's cell indices (0 for a cell interpolated from the coarser level), the cell cache's keys
        integer,dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2),save::icell_loc
#endif
        
        integer,dimension(1:nvector),save::ind_cell, ind_father, igrid_nbor, ind_exist, ind_nexist, ind_buffer
        integer,dimension(1:nvector,1:threetondim)::nbors_father_cells
        integer,dimension(1:nvector,0:twondim)::ibuffer_father
        real(dp),dimension(1:nvector,0:twondim,1:nvar_all)::u1
        real(dp),dimension(1:nvector,1:twotondim,1:nvar_all)::u2

        logical :: keep_drift
        real(dp), allocatable, save :: wcell_save(:,:,:,:,:,:)
        integer::i,j,ivar,idim,iskip,ind_son,nb_noneigh
        integer::i0,j0,k0,i1,j1,k1,i2,j2,k2,i3,j3,k3,nexist,nbuffer,ind_father_idx,i3max_loop,j3max_loop,k3max_loop
        integer::i1min,i1max,j1min,j1max,k1min,k1max
        integer::i2min,i2max,j2min,j2max,k2min,k2max
        integer::i3min,i3max,j3min,j3max,k3min,k3max
        real(dp)::dx,scale,oneontwotondim,dt
        real(dp)::scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2
        real(dp),dimension(1:ntva)::agrain_code,sgrain_code

        ! Get the current code units
        call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)

        ! Get grain radii and material density in code units
        agrain_code = tva_a_cm / scale_l
        sgrain_code = tva_s_cgs / scale_d

        oneontwotondim = 1d0/dble(twotondim)
        scale=boxlen/dble(icoarse_max-icoarse_min+1)
        dx=0.5d0**ilevel*scale
        dt=dtnew(ilevel)

        ! Integer constants
        i1min=0; i1max=0; i2min=0; i2max=0; i3min=1; i3max=1
        j1min=0; j1max=0; j2min=0; j2max=0; j3min=1; j3max=1
        k1min=0; k1max=0; k2min=0; k2max=0; k3min=1; k3max=1
        if(ndim>0)then
            i1max=2; i2max=1; i3max=2
        end if
        if(ndim>1)then
            j1max=2; j2max=1; j3max=2
        end if
        if(ndim>2)then
            k1max=2; k2max=1; k3max=2
        end if

        ! Gather 3^ndim neighboring father cells
        do i=1,ncache
            ind_cell(i)=father(ind_grid(i))
        end do
        call get3cubefather(ind_cell,nbors_father_cells,ncache,ilevel)

        ! Loop over neighboring grid tree to construct localized uloc stencil block
        do k1=k1min,k1max; do j1=j1min,j1max; do i1=i1min,i1max
            ! Check if neighboring grid exists
            nbuffer=0; nexist=0
            ind_father_idx=1+i1+3*j1+9*k1
            do i=1,ncache
                igrid_nbor(i)=son(nbors_father_cells(i,ind_father_idx))
                if(igrid_nbor(i)>0) then
                    nexist=nexist+1
                    ind_exist(nexist)=i
                else
                    nbuffer=nbuffer+1
                    ind_nexist(nbuffer)=i
                    ind_buffer(nbuffer)=nbors_father_cells(i,ind_father_idx)
                end if
            end do

            ! If not, interpolate hydro variables from parent cells
            if(nbuffer>0) then
                call getnborfather(ind_buffer,ibuffer_father,nbuffer,ilevel)
                do j=0,twondim; do ivar=1,nvar_all; do i=1,nbuffer
                    u1(i,j,ivar)=uold(ibuffer_father(i,j),ivar)
                end do; end do; end do
                call interpol_hydro(u1,u2,nbuffer)
            endif

            do k2=k2min,k2max; do j2=j2min,j2max; do i2=i2min,i2max
                ind_son=1+i2+2*j2+4*k2
                iskip=ncoarse+(ind_son-1)*ngridmax
                do i=1,nexist
                ind_cell(i)=iskip+igrid_nbor(ind_exist(i))
                end do
                i3=1; j3=1; k3=1
                if(ndim>0)i3=1+2*(i1-1)+i2
                if(ndim>1)j3=1+2*(j1-1)+j2
                if(ndim>2)k3=1+2*(k1-1)+k2

                do ivar=1,nvar_all
                    do i=1,nexist;  uloc(ind_exist(i),i3,j3,k3,ivar)=uold(ind_cell(i),ivar); end do
                    do i=1,nbuffer; uloc(ind_nexist(i),i3,j3,k3,ivar)=u2(i,ind_son,ivar); end do
                end do
                do i=1,nexist;  ok(ind_exist(i),i3,j3,k3)=son(ind_cell(i))>0; end do
                do i=1,nbuffer; ok(ind_nexist(i),i3,j3,k3)=.false.; end do
#if NGSD > 0
                do i=1,nexist;  icell_loc(ind_exist(i),i3,j3,k3)=ind_cell(i); end do
                do i=1,nbuffer; icell_loc(ind_nexist(i),i3,j3,k3)=0; end do
#endif
            end do; end do; end do
        end do; end do; end do

        ! Call the actual mathematical worker to get our upwinded mass corrections
        keep_drift = tva_collision_drift()
        if (keep_drift) then
            if (.not. allocated(wcell_save)) allocate(wcell_save(1:nvector,1:2,1:2,1:2,1:ntva,1:ndim))
#if NGSD > 0
            call calculate_gsd_drag_fluxes(uloc,dflux,nflux,eflux,dx,dt,ncache,agrain_code,sgrain_code,wcell=wcell_save, &
                & icell=icell_loc)
        else
            call calculate_gsd_drag_fluxes(uloc,dflux,nflux,eflux,dx,dt,ncache,agrain_code,sgrain_code,icell=icell_loc)
#else
            call calculate_pure_drag_fluxes(uloc,dflux,eflux,dx,dt,ncache,agrain_code,sgrain_code,wcell=wcell_save)
        else
            call calculate_pure_drag_fluxes(uloc,dflux,eflux,dx,dt,ncache,agrain_code,sgrain_code)
#endif
        end if

        ! Keep the cell-centred drift of every species for the grain-grain collisions of the
        ! dust update (cooling_fine runs after this step on the same cells)
        if (keep_drift) call store_tva_drift(ind_grid, ncache, wcell_save)

        ! Synchronize at refinement boundaries: if a finer cell exists next to this face,
        ! zero out the flux; the finer level handles it and restricts it down later
        do idim=1,ndim
            i0=0; j0=0; k0=0
            if(idim==1)i0=1
            if(idim==2)j0=1
            if(idim==3)k0=1
            
            i3max_loop = 1
            j3max_loop = 1
            k3max_loop = 1
            if(ndim>0) i3max_loop = 2+i0
            if(ndim>1) j3max_loop = 2+j0
            if(ndim>2) k3max_loop = 2+k0
            
            do k3=1,k3max_loop; do j3=1,j3max_loop; do i3=1,i3max_loop
                do i=1,ncache
                    if(ok(i,i3-i0,j3-j0,k3-k0) .or. ok(i,i3,j3,k3))then
                        dflux(i,i3,j3,k3,:,idim)=0.0d0
                        eflux(i,i3,j3,k3,idim)=0.0d0
#if NGSD > 0
                        nflux(i,i3,j3,k3,:,idim)=0.0d0
#endif
                    end if
                end do
            end do; end do; end do
        end do

        ! Apply the divergence of the fluxes to update unew array
        do idim=1,ndim
            i0=0; j0=0; k0=0
            if(idim==1)i0=1
            if(idim==2)j0=1
            if(idim==3)k0=1
            do k2=0,k2max; do j2=0,j2max; do i2=0,i2max
                ind_son=1+i2+2*j2+4*k2
                iskip=ncoarse+(ind_son-1)*ngridmax
                do i=1,ncache
                    ind_cell(i)=iskip+ind_grid(i)
                end do
                i3=1+i2; j3=1+j2; k3=1+k2
                
                do ivar=1,ntva
                    do i=1,ncache
                        unew(ind_cell(i),ipah+ivar-1)=unew(ind_cell(i),ipah+ivar-1)+ &
                            (dflux(i,i3,j3,k3,ivar,idim) - dflux(i,i3+i0,j3+j0,k3+k0,ivar,idim))
                    end do
#if NGSD > 0
                    do i=1,ncache
                        unew(ind_cell(i),gsd_iN(ivar))=unew(ind_cell(i),gsd_iN(ivar))+ &
                            (nflux(i,i3,j3,k3,ivar,idim) - nflux(i,i3+i0,j3+j0,k3+k0,ivar,idim))
                    end do
#endif
                end do

                do i=1,ncache
                    unew(ind_cell(i),neul)=unew(ind_cell(i),neul)+ &
                        (eflux(i,i3,j3,k3,idim) - eflux(i,i3+i0,j3+j0,k3+k0,idim))
                end do
            end do; end do; end do
        end do


        ! The gas carries the opposite of the drift mass flux (barycentric frame), so that
        ! the gas species plus the TVA species still sum to rho
        if (ps_active) call tva_gas_counterflux(uloc,dflux,ind_grid,ncache)
        ! Update neighboring coarser cells (flux correction at coarse-fine boundaries)
        do idim=1,ndim
            i0=0; j0=0; k0=0
            if(idim==1)i0=1
            if(idim==2)j0=1
            if(idim==3)k0=1

            ! Left boundary: check if neighbor coarser cell exists
            nb_noneigh=0
            do i=1,ncache
                if (son(nbor(ind_grid(i),2*idim-1))==0) then
                    nb_noneigh = nb_noneigh + 1
                    ind_buffer(nb_noneigh) = nbor(ind_grid(i),2*idim-1)
                    ind_cell(nb_noneigh) = i
                end if
            end do
            ! Update conservative variables
            do ivar=1,ntva
                do k3=k3min,k3max-k0
                do j3=j3min,j3max-j0
                do i3=i3min,i3max-i0
                    do i=1,nb_noneigh
                        unew(ind_buffer(i),ipah+ivar-1)=unew(ind_buffer(i),ipah+ivar-1) &
                            - dflux(ind_cell(i),i3,j3,k3,ivar,idim)*oneontwotondim
#if NGSD > 0
                        unew(ind_buffer(i),gsd_iN(ivar))=unew(ind_buffer(i),gsd_iN(ivar)) &
                            - nflux(ind_cell(i),i3,j3,k3,ivar,idim)*oneontwotondim
#endif
                    end do
                end do; end do; end do
            end do
            do k3=k3min,k3max-k0
            do j3=j3min,j3max-j0
            do i3=i3min,i3max-i0
                do i=1,nb_noneigh
                    unew(ind_buffer(i),neul)=unew(ind_buffer(i),neul) &
                        - eflux(ind_cell(i),i3,j3,k3,idim)*oneontwotondim
                end do
            end do; end do; end do

            ! Right boundary: check if neighbor coarser cell exists
            nb_noneigh=0
            do i=1,ncache
                if (son(nbor(ind_grid(i),2*idim))==0) then
                    nb_noneigh = nb_noneigh + 1
                    ind_buffer(nb_noneigh) = nbor(ind_grid(i),2*idim)
                    ind_cell(nb_noneigh) = i
                end if
            end do
            ! Update conservative variables
            do ivar=1,ntva
                do k3=k3min+k0,k3max
                do j3=j3min+j0,j3max
                do i3=i3min+i0,i3max
                    do i=1,nb_noneigh
                        unew(ind_buffer(i),ipah+ivar-1)=unew(ind_buffer(i),ipah+ivar-1) &
                            + dflux(ind_cell(i),i3+i0,j3+j0,k3+k0,ivar,idim)*oneontwotondim
#if NGSD > 0
                        unew(ind_buffer(i),gsd_iN(ivar))=unew(ind_buffer(i),gsd_iN(ivar)) &
                            + nflux(ind_cell(i),i3+i0,j3+j0,k3+k0,ivar,idim)*oneontwotondim
#endif
                    end do
                end do; end do; end do
            end do
            do k3=k3min+k0,k3max
            do j3=j3min+j0,j3max
            do i3=i3min+i0,i3max
                do i=1,nb_noneigh
                    unew(ind_buffer(i),neul)=unew(ind_buffer(i),neul) &
                        + eflux(ind_cell(i),i3+i0,j3+j0,k3+k0,idim)*oneontwotondim
                end do
            end do; end do; end do
        end do

    end subroutine dust_upwind_correct1

    subroutine tva_gas_counterflux(uloc,dflux,ind_grid,ncache)
        ! In the terminal-velocity approximation rho is the mixture density and the TVA
        ! species drift with w_d relative to the barycentre, so the gas drifts with
        ! w_g = -sum(rho_d w_d)/rho_g: every face carrying the TVA mass flux
        ! Ftot = sum(dflux) must carry -Ftot of gas. It is shared between the gas slots
        ! (elements, CO, ion stages, H2) in proportion to their densities in the upwind
        ! cell of the gas drift, so that sum(gas top slots) gets exactly -Ftot and the
        ! ions of every element exactly their element's share. Applied like dflux:
        ! to this grid's cells and, at coarse-fine boundaries, to the coarse neighbour.
        use amr_commons
        use hydro_commons
        implicit none
        integer::ncache
        integer,dimension(1:nvector)::ind_grid
        real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar_all)::uloc
        real(dp),dimension(1:nvector,if1:if2,jf1:jf2,kf1:kf2,1:ntva,1:ndim)::dflux
        real(dp),allocatable,dimension(:,:,:,:,:,:),save::gflux
        integer,dimension(1:nvector)::ind_buffer,ind_lcl
        integer::i,g,idim,i0,j0,k0,i2,j2,k2,i3,j3,k3,iu,ju,ku,ind_son,iskip,nb_noneigh
        integer::i2max,j2max,k2max,i3min,i3max,j3min,j3max,k3min,k3max
        real(dp)::ftot,sup,oneontwotondim

        if(ps_ngas==0)return
        if(.not.allocated(gflux))allocate(gflux(1:nvector,if1:if2,jf1:jf2,kf1:kf2,1:ps_ngas,1:ndim))
        oneontwotondim=1d0/dble(twotondim)
        i2max=0; j2max=0; k2max=0; i3min=1; i3max=1; j3min=1; j3max=1; k3min=1; k3max=1
        if(ndim>0)then; i2max=1; i3max=2; end if
        if(ndim>1)then; j2max=1; j3max=2; end if
        if(ndim>2)then; k2max=1; k3max=2; end if

        gflux=0d0
        do idim=1,ndim
            i0=0; j0=0; k0=0
            if(idim==1)i0=1
            if(idim==2)j0=1
            if(idim==3)k0=1
            do k3=k3min,k3max+k0; do j3=j3min,j3max+j0; do i3=i3min,i3max+i0
                do i=1,ncache
                    ftot=sum(dflux(i,i3,j3,k3,1:ntva,idim))
                    if(ftot==0d0)cycle
                    ! upwind cell of the gas (mass flux -ftot)
                    if(ftot<0d0)then
                        iu=i3-i0; ju=j3-j0; ku=k3-k0
                    else
                        iu=i3; ju=j3; ku=k3
                    end if
                    sup=0d0
                    do g=1,ps_ngastop
                        sup=sup+max(uloc(i,iu,ju,ku,ps_gastop(g)),0d0)
                    end do
                    if(sup<=0d0)cycle
                    do g=1,ps_ngas
                        gflux(i,i3,j3,k3,g,idim)=-ftot*max(uloc(i,iu,ju,ku,ps_gas(g)),0d0)/sup
                    end do
                end do
            end do; end do; end do
        end do

        ! this grid's cells
        do idim=1,ndim
            i0=0; j0=0; k0=0
            if(idim==1)i0=1
            if(idim==2)j0=1
            if(idim==3)k0=1
            do k2=0,k2max; do j2=0,j2max; do i2=0,i2max
                ind_son=1+i2+2*j2+4*k2
                iskip=ncoarse+(ind_son-1)*ngridmax
                i3=1+i2; j3=1+j2; k3=1+k2
                do g=1,ps_ngas
                    do i=1,ncache
                        unew(iskip+ind_grid(i),ps_gas(g))=unew(iskip+ind_grid(i),ps_gas(g))+ &
                            (gflux(i,i3,j3,k3,g,idim)-gflux(i,i3+i0,j3+j0,k3+k0,g,idim))
                    end do
                end do
            end do; end do; end do
        end do

        ! coarser neighbours across coarse-fine boundaries
        do idim=1,ndim
            i0=0; j0=0; k0=0
            if(idim==1)i0=1
            if(idim==2)j0=1
            if(idim==3)k0=1
            nb_noneigh=0
            do i=1,ncache
                if(son(nbor(ind_grid(i),2*idim-1))==0)then
                    nb_noneigh=nb_noneigh+1
                    ind_buffer(nb_noneigh)=nbor(ind_grid(i),2*idim-1)
                    ind_lcl(nb_noneigh)=i
                end if
            end do
            do g=1,ps_ngas
                do k3=k3min,k3max-k0; do j3=j3min,j3max-j0; do i3=i3min,i3max-i0
                    do i=1,nb_noneigh
                        unew(ind_buffer(i),ps_gas(g))=unew(ind_buffer(i),ps_gas(g)) &
                            - gflux(ind_lcl(i),i3,j3,k3,g,idim)*oneontwotondim
                    end do
                end do; end do; end do
            end do
            nb_noneigh=0
            do i=1,ncache
                if(son(nbor(ind_grid(i),2*idim))==0)then
                    nb_noneigh=nb_noneigh+1
                    ind_buffer(nb_noneigh)=nbor(ind_grid(i),2*idim)
                    ind_lcl(nb_noneigh)=i
                end if
            end do
            do g=1,ps_ngas
                do k3=k3min+k0,k3max; do j3=j3min+j0,j3max; do i3=i3min+i0,i3max
                    do i=1,nb_noneigh
                        unew(ind_buffer(i),ps_gas(g))=unew(ind_buffer(i),ps_gas(g)) &
                            + gflux(ind_lcl(i),i3+i0,j3+j0,k3+k0,g,idim)*oneontwotondim
                    end do
                end do; end do; end do
            end do
        end do
    end subroutine tva_gas_counterflux
    subroutine calculate_pure_drag_fluxes(uloc, dflux, eflux, dx, dt, ngrid, &
                                        & agrain_code, sgrain_code, wcell)
        use amr_parameters
        use hydro_parameters
        use const
        implicit none

        ! ========================================================================
        ! 1. GLOBAL INPUT
        ! ========================================================================
        integer, intent(in) :: ngrid
        real(dp), intent(in) :: dx, dt

        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:nvar), intent(in)  :: uloc
        real(dp), dimension(1:nvector, if1:if2, jf1:jf2, kf1:kf2, 1:ntva, 1:ndim), intent(out) :: dflux
        real(dp), dimension(1:nvector, if1:if2, jf1:jf2, kf1:kf2, 1:ndim), intent(out) :: eflux
        
        real(dp), dimension(1:ntva), intent(in) :: agrain_code, sgrain_code
        ! Cell-centred drift of every TVA species in the grid's own cells (1:2 per active
        ! direction), for the grain-grain collisions (dust_drift_collisions)
        real(dp), dimension(1:nvector, 1:2, 1:2, 1:2, 1:ntva, 1:ndim), intent(out), optional :: wcell

        ! ========================================================================
        ! 2. LOCAL WORKSPACE FIELDS
        ! ========================================================================
        integer  :: l, i, j, k, jbin, idim
        integer  :: ilo, ihi, jlo, jhi, klo, khi
        integer  :: ilo_f, ihi_f, jlo_f, jhi_f, klo_f, khi_f
        
        ! Cell-Centered Base Primitives
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2) :: Pg, rho_mix, c_s, eint_cell, eps_tot
        real(dp) :: f_in, room
        integer  :: io_l, jo_l, ko_l
        real(dp), parameter :: EPS_ROOM = 0.999_dp   ! the eps_tot ceiling of ctoprim and cmpdt
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:ntva) :: eps
        
        ! Arrays strictly matching Lebreuilly 2019 formulation
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:ntva) :: rhod_cell, w_d_cell
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:ntva) :: slope_rhod, rhod_pred
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2) :: w_g_cell, wg_pred
        
        real(dp) :: eken, rho_gas_cell, grad_P_cell, erad_cell
        integer  :: irad
        real(dp) :: dlft, drgt, dcen, theta
        real(dp) :: rhod_state_L, rhod_state_R, w_state_L, w_state_R, w_face
        real(dp) :: wg_state_L, wg_state_R, wg_face, Pg_upwind, H_gdnv
        
        real(dp), dimension(1:ntva) :: t_s_intrinsic
        real(dp) :: avg_ts_cell
        real(dp) :: w_cap_cell

        dflux = 0.0_dp
        eflux = 0.0_dp
        if (present(wcell)) wcell = 0.0_dp

        ilo = MIN(1, iu1+1); ihi = MAX(1, iu2-1)
        jlo = MIN(1, ju1+1); jhi = MAX(1, ju2-1)
        klo = MIN(1, ku1+1); khi = MAX(1, ku2-1)
        ! Transverse ranges for the FACE loop, clamped to the flux arrays.
        ! dflux/eflux are dimensioned (if1:if2, jf1:jf2, kf1:kf2) = 1:3,
        ! but ilo/jlo/klo above are MIN(1,iu1+1) = 0 in any active dimension
        ! (iu1 = ju1 = -1), so the transverse index started at 0 and every 2D or
        ! 3D run died with "Index '0' ... below lower bound of 1". RAMSES's own
        ! umuscl uses MIN(1,iu1+2) for exactly this loop. Only indices 1..3 are
        ! ever read back (i3 <= 2 and i3+i0 <= 3 in the update loops), so the
        ! clamp discards nothing. In 1D ju1=ju2=ku1=ku2=1, so jlo=jhi=klo=khi=1
        ! already and this is a no-op.
        ilo_f = MAX(ilo, if1); ihi_f = MIN(ihi, if2)
        jlo_f = MAX(jlo, jf1); jhi_f = MIN(jhi, jf2)
        klo_f = MAX(klo, kf1); khi_f = MIN(khi, kf2)

        ! ========================================================================
        ! STEP 1: BASE PRIMITIVE EXTRACTION
        ! ========================================================================
        do k = ku1, ku2; do j = ju1, ju2; do i = iu1, iu2; do l = 1, ngrid
            if (tva_test_mode == TVA_TEST_DIFFUSE) then
                rho_mix(l,i,j,k) = 1.0_dp
            else
                rho_mix(l,i,j,k) = max(uloc(l,i,j,k,1), smallr) 
            end if 
            
            eps_tot(l,i,j,k) = 0.0_dp
            do jbin = 1, ntva
                eps(l,i,j,k,jbin) = uloc(l,i,j,k,ipah+jbin-1) / rho_mix(l,i,j,k) 
                eps_tot(l,i,j,k) = eps_tot(l,i,j,k) + eps(l,i,j,k,jbin)
            end do
            eps_tot(l,i,j,k) = MIN(MAX(eps_tot(l,i,j,k), zero), 1.0_dp - smallr)
            
            rho_gas_cell = rho_mix(l,i,j,k) * (one - eps_tot(l,i,j,k))
            
            eken = 0.0_dp
            do idim = 1, ndim
                eken = eken + uloc(l,i,j,k,idim+1)**2
            end do
            eken = half * eken / rho_mix(l,i,j,k)**2
            
            ! Non-thermal (NENER) energy must come out before the thermal
            ! pressure, exactly as ctoprim does (hydro/umuscl.f90). With
            ! rt_isIRtrap the trapped IR lives in uold(:,inener) and is inside
            ! uold(:,neul), so without this it would be counted as gas thermal
            ! pressure and double-count against the trapped-IR drift term.
            erad_cell = 0.0_dp
#if NENER>0
            do irad = 1, nener
                erad_cell = erad_cell + uloc(l,i,j,k,nhydro+irad) / rho_mix(l,i,j,k)
            end do
#endif
            eint_cell(l,i,j,k) = max((uloc(l,i,j,k,neul) / rho_mix(l,i,j,k)) - eken - erad_cell, smallc**2/gamma/(gamma-one))
            
            if (tva_test_mode == TVA_TEST_DIFFUSE) then
                Pg(l,i,j,k) = 1.0_dp**2 * (one - eps_tot(l,i,j,k)) * rho_mix(l,i,j,k)
                c_s(l,i,j,k) = 1.0_dp
            else
                ! The gas pressure is the Godunov one, (gamma-1)(E - E_kin - E_rad) as in ctoprim: the
                ! internal energy per unit mixture mass eint_cell is all the gas's, so
                ! P_g = (gamma-1) rho_gas (eint rho/rho_gas). (gamma-1) rho_gas eint was (1-eps) times it,
                ! whose gradient adds -P grad(eps), a spurious drift at every dust front.
                Pg(l,i,j,k) = max((gamma - 1.0_dp) * rho_mix(l,i,j,k) * eint_cell(l,i,j,k), smallr*smallc**2)
                c_s(l,i,j,k) = sqrt(gamma * Pg(l,i,j,k) / rho_gas_cell)
            end if
        end do; end do; end do; end do


        ! ========================================================================
        ! MAIN DIRECTION SWEEP LOOP
        ! ========================================================================
        do idim = 1, ndim
            ! ====================================================================
            ! STEP 2: CELL-CENTERED KINEMATICS (Lebreuilly 2019)
            ! ====================================================================
            do k = ku1, ku2; do j = ju1, ju2; do i = iu1, iu2; do l = 1, ngrid
                ! 2a. Cell-Centered Pressure Gradients (using one-sided differences at stencil boundaries)
                if (idim == 1) then
                    if (i == iu1) then
                        grad_P_cell = (Pg(l,i+1,j,k) - Pg(l,i,j,k)) / dx
                    else if (i == iu2) then
                        grad_P_cell = (Pg(l,i,j,k) - Pg(l,i-1,j,k)) / dx
                    else
                        grad_P_cell = (Pg(l,i+1,j,k) - Pg(l,i-1,j,k)) / (2.0_dp * dx)
                    end if
                else if (idim == 2) then
                    if (j == ju1) then
                        grad_P_cell = (Pg(l,i,j+1,k) - Pg(l,i,j,k)) / dx
                    else if (j == ju2) then
                        grad_P_cell = (Pg(l,i,j,k) - Pg(l,i,j-1,k)) / dx
                    else
                        grad_P_cell = (Pg(l,i,j+1,k) - Pg(l,i,j-1,k)) / (2.0_dp * dx)
                    end if
                else
                    if (k == ku1) then
                        grad_P_cell = (Pg(l,i,j,k+1) - Pg(l,i,j,k)) / dx
                    else if (k == ku2) then
                        grad_P_cell = (Pg(l,i,j,k) - Pg(l,i,j,k-1)) / dx
                    else
                        grad_P_cell = (Pg(l,i,j,k+1) - Pg(l,i,j,k-1)) / (2.0_dp * dx)
                    end if
                end if

                ! 2b. Cell-Centered Intrinsic Stopping Times
                avg_ts_cell = 0.0_dp
                do jbin = 1, ntva
                    rhod_cell(l,i,j,k,jbin) = rho_mix(l,i,j,k) * eps(l,i,j,k,jbin)

                    if (tva_test_mode == TVA_TEST_DIFFUSE) then
                        t_s_intrinsic(jbin) = 0.1_dp
                    else if (tva_test_mode == TVA_TEST_SHOCK) then
                        t_s_intrinsic(jbin) = (eps(l,i,j,k,jbin) * rho_mix(l,i,j,k)) / drag_coefficient(max(jbin-npah,1))
                    else if (tva_test_mode == TVA_TEST_BLAST1D) then
                        t_s_intrinsic(jbin) = 6d-3
                    else
                        t_s_intrinsic(jbin) = epstein_coef * (sgrain_code(jbin) * agrain_code(jbin)) / &
                                            max((one - eps_tot(l,i,j,k)) * rho_mix(l,i,j,k) * c_s(l,i,j,k), smallr) 
                    end if
                    avg_ts_cell = avg_ts_cell + eps(l,i,j,k,jbin) * t_s_intrinsic(jbin)
                end do

                ! 2c. Cell-Centered Drift Velocities
                if (use_w_drift_test) then
                    do jbin = 1, ntva
                        w_d_cell(l,i,j,k,jbin) = w_drift_test(idim)
                    end do
                    w_g_cell(l,i,j,k) = - (eps_tot(l,i,j,k) / max(one - eps_tot(l,i,j,k), smallr)) * w_drift_test(idim)
                else
                    ! Barycentric frame: sum_i rho_i w_i + rho_g w_g = 0 with
                    ! w_d,i = (t_s,i - avg_ts)*D and D = grad_P/rho_mix gives w_g = -avg_ts*D.
                    ! There is no 1/(1-eps_tot) factor here -- this must agree with the
                    ! radiation-pressure solver and with get_dust_courant_dt, which both
                    ! divide by rho_mix alone.
                    w_g_cell(l,i,j,k) = -avg_ts_cell * grad_P_cell / max(rho_mix(l,i,j,k), smallr)
                    do jbin = 1, ntva
                        w_d_cell(l,i,j,k,jbin) = (t_s_intrinsic(jbin) - avg_ts_cell) * grad_P_cell / rho_mix(l,i,j,k)
                    end do
                    ! Same cap as get_dust_courant_dt: TVA is only valid for Stokes << 1.
                    if (tva_wmax_cs > 0.0_dp) then
                        w_cap_cell = tva_wmax_cs * c_s(l,i,j,k)
                        if (abs(w_g_cell(l,i,j,k)) > w_cap_cell) &
                            w_g_cell(l,i,j,k) = sign(w_cap_cell, w_g_cell(l,i,j,k))
                        do jbin = 1, ntva
                            if (abs(w_d_cell(l,i,j,k,jbin)) > w_cap_cell) &
                                w_d_cell(l,i,j,k,jbin) = sign(w_cap_cell, w_d_cell(l,i,j,k,jbin))
                        end do
                    end if
                end if
            end do; end do; end do; end do

            ! The drift of the grid's own cells, for the grain-grain collisions
            if (present(wcell)) then
                do k = 1, min(2, ku2); do j = 1, min(2, ju2); do i = 1, 2; do l = 1, ngrid
                    wcell(l,i,j,k,1:ntva,idim) = w_d_cell(l,i,j,k,1:ntva)
                end do; end do; end do; end do
            end if

            ! ====================================================================
            ! STEP 3: TVD SPATIAL SLOPES 
            ! ====================================================================
            slope_rhod = 0.0_dp
            
            if (slope_type > 0) then
                if (slope_type == 2) then
                    theta = 2.0_dp
                else
                    theta = 1.0_dp
                end if
                
                do k = klo, khi; do j = jlo, jhi; do i = ilo, ihi; do l = 1, ngrid
                    ! --- Dust Density Slopes ---
                    do jbin = 1, ntva
                        ! Rho_d Slope
                        if (idim == 1) then
                            dlft = rhod_cell(l,i,j,k,jbin) - rhod_cell(l,i-1,j,k,jbin) 
                            drgt = rhod_cell(l,i+1,j,k,jbin) - rhod_cell(l,i,j,k,jbin) 
                        else if (idim == 2) then
                            dlft = rhod_cell(l,i,j,k,jbin) - rhod_cell(l,i,j-1,k,jbin)
                            drgt = rhod_cell(l,i,j+1,k,jbin) - rhod_cell(l,i,j,k,jbin)
                        else
                            dlft = rhod_cell(l,i,j,k,jbin) - rhod_cell(l,i,j,k-1,jbin)
                            drgt = rhod_cell(l,i,j,k+1,jbin) - rhod_cell(l,i,j,k,jbin)
                        end if
                        dcen = half * (dlft + drgt)
                        if (slope_type == 6) then
                            slope_rhod(l,i,j,k,jbin) = dcen
                        else
                            if (dlft * drgt <= 0.0_dp) then; slope_rhod(l,i,j,k,jbin) = 0.0_dp
                            else; slope_rhod(l,i,j,k,jbin) = sign(1.0_dp, dcen) * min(theta * min(abs(dlft), abs(drgt)), abs(dcen))
                            end if
                        end if
                    end do
                end do; end do; end do; end do
            end if


            ! ====================================================================
            ! STEP 4: POINT 1 - TEMPORAL PREDICTOR (INCLUDING COMPRESSIBILITY)
            ! ====================================================================
            do k = klo, khi; do j = jlo, jhi; do i = ilo, ihi; do l = 1, ngrid
                ! Predictor for Dust Density (w * grad_rho + rho * grad_w)
                do jbin = 1, ntva
                    ! Advective part only: the compression term rho_d dw/dx would need the drift
                    ! slope, and at the cells next to the stencil edge that slope uses a drift
                    ! whose pressure gradient is one-sided there but centred in the neighbouring
                    ! grid's stencil. The two grids sharing a face would then build different
                    ! fluxes for it, which does not conserve the dust mass (see STEP 5).
                    rhod_pred(l,i,j,k,jbin) = rhod_cell(l,i,j,k,jbin) - 0.5_dp * (dt / dx) * &
                        w_d_cell(l,i,j,k,jbin) * slope_rhod(l,i,j,k,jbin)
                    rhod_pred(l,i,j,k,jbin) = MAX(rhod_pred(l,i,j,k,jbin), 0.0_dp)
                end do
            end do; end do; end do; end do

            ! ====================================================================
            ! STEP 5: POINTS 2, 3 & 4 - INTERFACE RECONSTRUCTION & UPWIND FLUX
            ! ====================================================================
            do k = merge(kf1, klo_f, idim == 3), merge(kf2, khi_f, idim == 3)
            do j = merge(jf1, jlo_f, idim == 2), merge(jf2, jhi_f, idim == 2)
            do i = merge(if1, ilo_f, idim == 1), merge(if2, ihi_f, idim == 1)
                do l = 1, ngrid
                    
                    ! --- A. GAS ENTHALPY FLUX ---
                    ! Reconstruct L and R states for the gas drift at the face
                    if (idim == 1) then
                        wg_state_L = w_g_cell(l,i-1,j,k)
                        wg_state_R = w_g_cell(l,i,j,k)
                    else if (idim == 2) then
                        wg_state_L = w_g_cell(l,i,j-1,k)
                        wg_state_R = w_g_cell(l,i,j,k)
                    else
                        wg_state_L = w_g_cell(l,i,j,k-1)
                        wg_state_R = w_g_cell(l,i,j,k)
                    end if
                    
                    ! Point 3: Unique Averaged Face Velocity
                    wg_face = 0.5_dp * (wg_state_L + wg_state_R)
                    
                    ! Upwind Thermal Pressure based on face velocity
                    if (wg_face >= 0.0_dp) then
                        if (idim == 1) then; Pg_upwind = Pg(l,i-1,j,k)
                        else if (idim == 2) then; Pg_upwind = Pg(l,i,j-1,k)
                        else; Pg_upwind = Pg(l,i,j,k-1)
                        end if
                    else
                        Pg_upwind = Pg(l,i,j,k)
                    end if
                    
                    H_gdnv = (gamma / (gamma - 1.0_dp)) * Pg_upwind
                    eflux(l,i,j,k,idim) = wg_face * H_gdnv * (dt / dx)


                    ! --- B. DUST MASS FLUX ---
                    do jbin = 1, ntva
                        ! Point 2: Interpolate rho_d and w to the interfaces
                        if (idim == 1) then
                            rhod_state_L = rhod_pred(l,i-1,j,k,jbin) + half * slope_rhod(l,i-1,j,k,jbin)
                            rhod_state_R = rhod_pred(l,i,j,k,jbin)   - half * slope_rhod(l,i,j,k,jbin)
                            w_state_L    = w_d_cell(l,i-1,j,k,jbin)
                            w_state_R    = w_d_cell(l,i,j,k,jbin)
                        else if (idim == 2) then
                            rhod_state_L = rhod_pred(l,i,j-1,k,jbin) + half * slope_rhod(l,i,j-1,k,jbin)
                            rhod_state_R = rhod_pred(l,i,j,k,jbin)   - half * slope_rhod(l,i,j,k,jbin)
                            w_state_L    = w_d_cell(l,i,j-1,k,jbin)
                            w_state_R    = w_d_cell(l,i,j,k,jbin)
                        else
                            rhod_state_L = rhod_pred(l,i,j,k-1,jbin) + half * slope_rhod(l,i,j,k-1,jbin)
                            rhod_state_R = rhod_pred(l,i,j,k,jbin)   - half * slope_rhod(l,i,j,k,jbin)
                            w_state_L    = w_d_cell(l,i,j,k-1,jbin)
                            w_state_R    = w_d_cell(l,i,j,k,jbin)
                        end if

                        ! Safety clamp
                        rhod_state_L = MAX(rhod_state_L, zero)
                        rhod_state_R = MAX(rhod_state_R, zero)

                        ! Point 3: Unique Averaged Face Velocity
                        ! The face drift is the mean of the two cells' drifts, not a reconstruction
                        ! from drift slopes: every quantity a face flux uses is then computed the same
                        ! way by the two grids that share the face (the drift of a cell needs the
                        ! pressure on both sides, one-sided at the stencil edge), so the fluxes match
                        ! and the dust mass is conserved.
                        w_face = half * (w_state_L + w_state_R)

                        ! Point 4: Upwind Method for Flux Estimation
                        if (w_face >= zero) then 
                            dflux(l,i,j,k,jbin,idim) = w_face * rhod_state_L * (dt / dx)
                        else
                            dflux(l,i,j,k,jbin,idim) = w_face * rhod_state_R * (dt / dx)
                        end if
                    end do

                end do
            end do; end do; end do

            ! ====================================================================
            ! STEP 6: ROOM FOR THE DUST, AND POSITIVITY. Nothing else keeps eps_tot < 1: the mixture
            ! density is not changed by the drift, so a cell where dust converges can
            ! be given more dust than its mass (negative gas). The net dust inflow
            ! through each of its 2 ndim faces is limited to that share of the room
            ! rho (EPS_ROOM - eps_tot), scaling the species fluxes of the face alike
            ! (conservative; inactive unless eps_tot approaches EPS_ROOM). Likewise the
            ! outflow of each species through a face is at most 1/(2 ndim) of the donor's
            ! content: the drift CFL bounds |w| dt/dx, not the predicted face states, and a
            ! cell could be emptied below zero (inactive where the CFL keeps it positive)
            ! ====================================================================
            io_l = 0; jo_l = 0; ko_l = 0
            if (idim == 1) io_l = 1
            if (idim == 2) jo_l = 1
            if (idim == 3) ko_l = 1
            do k = merge(kf1, klo_f, idim == 3), merge(kf2, khi_f, idim == 3)
            do j = merge(jf1, jlo_f, idim == 2), merge(jf2, jhi_f, idim == 2)
            do i = merge(if1, ilo_f, idim == 1), merge(if2, ihi_f, idim == 1)
                do l = 1, ngrid
                    f_in = sum(dflux(l,i,j,k,1:ntva,idim))
                    if (f_in > 0.0_dp) then
                        room = rho_mix(l,i,j,k) * (EPS_ROOM - eps_tot(l,i,j,k))
                    else
                        room = rho_mix(l,i-io_l,j-jo_l,k-ko_l) * (EPS_ROOM - eps_tot(l,i-io_l,j-jo_l,k-ko_l))
                    end if
                    room = max(room, 0.0_dp) / dble(2*ndim)
                    if (abs(f_in) > room) dflux(l,i,j,k,1:ntva,idim) = dflux(l,i,j,k,1:ntva,idim) * (room / abs(f_in))
                    ! and no face takes more than its share of a species out of the donor (rho_d >= 0)
                    do jbin = 1, ntva
                        if (dflux(l,i,j,k,jbin,idim) > 0.0_dp) then
                            dflux(l,i,j,k,jbin,idim) = min(dflux(l,i,j,k,jbin,idim), &
                                max(rhod_cell(l,i-io_l,j-jo_l,k-ko_l,jbin), 0.0_dp) / dble(2*ndim))
                        else
                            dflux(l,i,j,k,jbin,idim) = max(dflux(l,i,j,k,jbin,idim), &
                                -max(rhod_cell(l,i,j,k,jbin), 0.0_dp) / dble(2*ndim))
                        end if
                    end do
                end do
            end do; end do; end do

        end do
    end subroutine calculate_pure_drag_fluxes

#if NGSD > 0
    !------------------------------------------------------------
    ! The pure-drag TVA step of the two-moment GSD (NGSD=1), for every bin's mass (dflux) and number
    ! (nflux): the mirror of pyCALIMA gsd.drift.tva_fluxes. As calculate_pure_drag_fluxes, with:
    ! - the drift w(a) = (t_s(a) - <t_s>) grad P / rho at each bin's law nodes (dust_gsd_closure), t_s(a)
    !   the Epstein stopping time, <t_s> = sum_i eps_i t_s(a_M,i) with a_M,i bin i's mass-weighted mean
    !   radius (the barycentric frame); with use_w_drift_test and gsd_w_test_a0 > 0, the test drift
    !   w(a) = w_drift_test (a / gsd_w_test_a0 - gsd_w_test_offset);
    ! - each cell's two face states: N with its limited slope, and M with its limited slope clipped so that
    !   both faces' mean masses stay within the cell's and its neighbours' range (they then average to the
    !   cell; clamped into the bin against round-off); no predictor;
    ! - the face's law, the mean of the two cells' node values, and the flux grain by grain: the
    !   right-moving grains of the left cell and the left-moving grains of the right cell, each at its own
    !   w with the MUSCL-Hancock predictor of linear advection, f_R - (c w/2)(f_R - f_L) from the donor's
    !   face states (gsd_flux_moments);
    ! - the room and positivity limiters of calculate_pure_drag_fluxes, scaling a packet's N and M alike.
    ! For every grain size the new cell is a positive combination of its face states and the incoming
    ! packets while c max|w| <= 1/(2 ndim) (get_dust_courant_dt): no bin leaves its bounds.
    ! wcell: each bin's mass-weighted drift w^M, for the grain-grain collisions. icell: the stencil's cell indices
    ! (0 for interpolated cells), for the sweep's cell cache (gc_val; without it nothing is cached).
    !------------------------------------------------------------
    subroutine calculate_gsd_drag_fluxes(uloc, dflux, nflux, eflux, dx, dt, ngrid, agrain_code, sgrain_code, wcell, icell)
        use amr_parameters
        use amr_commons, only: ncoarse, ngridmax
        use hydro_parameters
        use const
        use dust_gsd, only: gsd_iN, gsd_rlo, gsd_rhi
        use dust_gsd_closure, only: gsd_profile, gsd_flux_moments, gsd_mass_mean_u, gsd_unode, gsd_nnode, gsd_law_max_abs, &
            & gsd_rlo13, gsd_law_t, gsd_state_t, gsd_law_analyse, gsd_state_init, gsd_state_moments
        implicit none
        integer, intent(in) :: ngrid
        real(dp), intent(in) :: dx, dt
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:nvar), intent(in)  :: uloc
        real(dp), dimension(1:nvector, if1:if2, jf1:jf2, kf1:kf2, 1:ntva, 1:ndim), intent(out) :: dflux, nflux
        real(dp), dimension(1:nvector, if1:if2, jf1:jf2, kf1:kf2, 1:ndim), intent(out) :: eflux
        real(dp), dimension(1:ntva), intent(in) :: agrain_code, sgrain_code
        real(dp), dimension(1:nvector, 1:2, 1:2, 1:2, 1:ntva, 1:ndim), intent(out), optional :: wcell
        integer, dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2), intent(in), optional :: icell

        real(dp), parameter :: EPS_ROOM = 0.999_dp
        ! the stencil's cell fields (fixed shape, the bins first); mbar = M/Ntilde, set in the filled cells
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2), save :: Pg, rho_mix, c_s, eps_tot
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2), save :: inv_rgcs   ! 1/max(rho_g c_s, smallr)
        real(dp), dimension(1:ntva, 1:nvector, iu1:iu2, ju1:ju2, ku1:ku2), save :: Mc, Nc, mbar, eps, ts_mean, lamC, usC
        logical, dimension(1:ntva, 1:nvector, iu1:iu2, ju1:ju2, ku1:ku2), save :: spC
        ! one pencil along idim through the grid's cells: its cells s = -1..4 are (ci(s), cj(s), ck(s)); the node
        ! drifts and the face states of s = 0..3; the faces s-1|s, s = 1..3
        integer, dimension(-1:4) :: ci, cj, ck
        real(dp), dimension(1:4, 1:ntva, 0:3) :: wn
        real(dp), dimension(0:3) :: w_g
        real(dp), dimension(1:ntva, 0:3) :: NL, ML, NR, MR
        type(gsd_state_t), dimension(1:ntva, 0:3) :: stL, stR      ! the face states' profiles
        type(gsd_law_t) :: law
        integer  :: l, i, j, k, jbin, idim, n, n_out, i_out, s, sl, t1, t2, n1, n2, il, jl, kl, ic, slot, o
        real(dp) :: eken, erad_cell, eint, rho_gas_cell, grad_P, D, avg_ts, theta, c, h, room, f_in, w_cap
        real(dp) :: dlft, drgt, dcen, dM, dN, lam, us, ts_node, Pg_upwind, wg_face
        real(dp) :: w_law, m_lo, m_hi, nb, hN, hM, nl_f, nr_f, hmin, hmax, nsum
        real(dp), dimension(1:4) :: wf, P, Q, PL_, QL_, PR_, QR_
        real(dp), dimension(1:ntva) :: FNp, FMp, FNn, FMn, ts_pre, a_test
        real(dp) :: kp, kn, inv_2dx
        logical  :: spk
        integer  :: irad

        dflux = 0.0_dp; nflux = 0.0_dp; eflux = 0.0_dp
        inv_2dx = 1.0_dp / (2.0_dp * dx)
        if (present(wcell)) wcell = 0.0_dp
        c = dt / dx; h = 0.5_dp * c
        theta = merge(2.0_dp, 1.0_dp, slope_type == 2)
        ! the bins' constant factors of t_s and of the test drift (the same doubles as per cell)
        do jbin = 1, ntva
            ts_pre(jbin) = epstein_coef * sgrain_code(jbin) * (agrain_code(jbin) * gsd_rlo13(jbin))
            a_test(jbin) = tva_a_cm(jbin) * gsd_rlo13(jbin)
        end do

        ! ---- the cells: primitives, the bins' states and mass-weighted mean stopping times ----
        ! Only the cells some face of the grid uses: at most one index outside the grid's own 1..2 (the
        ! primitives), and that one in 0..3 (the mean stopping times, for the drift at the law nodes)
        do k = ku1, ku2; do j = ju1, ju2; do i = iu1, iu2; do l = 1, ngrid
            n_out = 0; i_out = 1
            if (i < 1 .or. i > 2) then; n_out = n_out + 1; i_out = i; end if
            if (j < 1 .or. j > 2) then; n_out = n_out + 1; i_out = j; end if
            if (k < 1 .or. k > 2) then; n_out = n_out + 1; i_out = k; end if
            if (n_out > 1) cycle
            rho_mix(l,i,j,k) = max(uloc(l,i,j,k,1), smallr)
            do jbin = 1, ntva
                Mc(jbin,l,i,j,k) = max(uloc(l,i,j,k,ipah+jbin-1), 0.0_dp)
                Nc(jbin,l,i,j,k) = max(uloc(l,i,j,k,gsd_iN(jbin)), 0.0_dp)
            end do
            ! a level cell computed earlier in the sweep: its values from the cache
            ic = 0; slot = 0
            if (present(icell)) ic = icell(l,i,j,k)
            if (ic > 0) then
                slot = mod(mod(ic - ncoarse - 1, ngridmax)*twotondim + (ic - ncoarse - 1)/ngridmax, gc_n) + 1
                if (gc_key(slot) == ic .and. gc_stamp(slot) == gc_sweep) then
                    Pg(l,i,j,k) = gc_val(1,slot); c_s(l,i,j,k) = gc_val(2,slot)
                    eps_tot(l,i,j,k) = gc_val(3,slot); inv_rgcs(l,i,j,k) = gc_val(4,slot)
                    o = 4
                    eps(:,l,i,j,k) = gc_val(o+1:o+ntva,slot); o = o + ntva
                    mbar(:,l,i,j,k) = gc_val(o+1:o+ntva,slot); o = o + ntva
                    lamC(:,l,i,j,k) = gc_val(o+1:o+ntva,slot); o = o + ntva
                    usC(:,l,i,j,k) = gc_val(o+1:o+ntva,slot); o = o + ntva
                    ts_mean(:,l,i,j,k) = gc_val(o+1:o+ntva,slot); o = o + ntva
                    spC(:,l,i,j,k) = gc_val(o+1:o+ntva,slot) > 0.5_dp
                    cycle
                end if
            end if
            eps_tot(l,i,j,k) = 0.0_dp
            do jbin = 1, ntva
                mbar(jbin,l,i,j,k) = 0.0_dp
                if (Nc(jbin,l,i,j,k) > 0.0_dp) mbar(jbin,l,i,j,k) = Mc(jbin,l,i,j,k) / Nc(jbin,l,i,j,k)
                eps(jbin,l,i,j,k) = Mc(jbin,l,i,j,k) / rho_mix(l,i,j,k)
                eps_tot(l,i,j,k) = eps_tot(l,i,j,k) + eps(jbin,l,i,j,k)
            end do
            eps_tot(l,i,j,k) = MIN(MAX(eps_tot(l,i,j,k), zero), 1.0_dp - smallr)
            rho_gas_cell = rho_mix(l,i,j,k) * (one - eps_tot(l,i,j,k))
            eken = 0.0_dp
            do idim = 1, ndim
                eken = eken + uloc(l,i,j,k,idim+1)**2
            end do
            eken = half * eken / rho_mix(l,i,j,k)**2
            erad_cell = 0.0_dp
#if NENER>0
            do irad = 1, nener
                erad_cell = erad_cell + uloc(l,i,j,k,nhydro+irad) / rho_mix(l,i,j,k)
            end do
#endif
            eint = max((uloc(l,i,j,k,neul) / rho_mix(l,i,j,k)) - eken - erad_cell, smallc**2/gamma/(gamma-one))
            Pg(l,i,j,k) = max((gamma - 1.0_dp) * rho_mix(l,i,j,k) * eint, smallr*smallc**2)
            c_s(l,i,j,k) = sqrt(gamma * Pg(l,i,j,k) / rho_gas_cell)
            ! the profiles: in the mean stopping times' cells, and in every level cell (for the cache: the next
            ! grids of the sweep need them)
            if ((i_out < 0 .or. i_out > 3) .and. ic <= 0) cycle
            inv_rgcs(l,i,j,k) = 1.0_dp / max(rho_gas_cell * c_s(l,i,j,k), smallr)
            do jbin = 1, ntva
                call gsd_profile(jbin, Nc(jbin,l,i,j,k), Mc(jbin,l,i,j,k), lam, spk, us)
                lamC(jbin,l,i,j,k) = lam; spC(jbin,l,i,j,k) = spk; usC(jbin,l,i,j,k) = us
                ts_mean(jbin,l,i,j,k) = ts_pre(jbin) * gsd_mass_mean_u(jbin, lam, spk, us) * inv_rgcs(l,i,j,k)
            end do
            if (ic > 0) then
                gc_key(slot) = ic; gc_stamp(slot) = gc_sweep
                gc_val(1,slot) = Pg(l,i,j,k); gc_val(2,slot) = c_s(l,i,j,k)
                gc_val(3,slot) = eps_tot(l,i,j,k); gc_val(4,slot) = inv_rgcs(l,i,j,k)
                o = 4
                gc_val(o+1:o+ntva,slot) = eps(:,l,i,j,k); o = o + ntva
                gc_val(o+1:o+ntva,slot) = mbar(:,l,i,j,k); o = o + ntva
                gc_val(o+1:o+ntva,slot) = lamC(:,l,i,j,k); o = o + ntva
                gc_val(o+1:o+ntva,slot) = usC(:,l,i,j,k); o = o + ntva
                gc_val(o+1:o+ntva,slot) = ts_mean(:,l,i,j,k); o = o + ntva
                gc_val(o+1:o+ntva,slot) = merge(1.0_dp, 0.0_dp, spC(:,l,i,j,k))
            end if
        end do; end do; end do; end do

        do idim = 1, ndim
            ! the pencils along idim through the grid's cells: transverse indices t1, t2 in 1..2 (1 in an absent
            ! dimension)
            n1 = 2; n2 = 2
            if (idim == 1) then; n1 = min(2, ju2); n2 = min(2, ku2); end if
            if (idim == 2) n2 = min(2, ku2)
            do t2 = 1, n2; do t1 = 1, n1
            do s = -1, 4
                if (idim == 1) then; ci(s) = s; cj(s) = t1; ck(s) = t2
                else if (idim == 2) then; ci(s) = t1; cj(s) = s; ck(s) = t2
                else; ci(s) = t1; cj(s) = t2; ck(s) = s; end if
            end do
            do l = 1, ngrid
            ! ---- the drift at the bins' law nodes, in the pencil's cells 0..3 ----
            do s = 0, 3
                i = ci(s); j = cj(s); k = ck(s)
                ! the centred pressure gradient, as calculate_pure_drag_fluxes
                grad_P = (Pg(l,ci(s+1),cj(s+1),ck(s+1)) - Pg(l,ci(s-1),cj(s-1),ck(s-1))) * inv_2dx
                D = grad_P / rho_mix(l,i,j,k)
                if (use_w_drift_test) then
                    ! the test drift; the gas moves against the dust's mass flux, with each bin's w^M
                    f_in = 0.0_dp
                    do jbin = 1, ntva
                        do n = 1, gsd_nnode
                            if (gsd_w_test_a0 > 0.0_dp) then
                                wn(n,jbin,s) = w_drift_test(idim) * (a_test(jbin) * &
                                    & gsd_unode(n,jbin) / gsd_w_test_a0 - gsd_w_test_offset)
                            else
                                wn(n,jbin,s) = w_drift_test(idim)
                            end if
                        end do
                        call gsd_flux_moments(jbin, lamC(jbin,l,i,j,k), spC(jbin,l,i,j,k), usC(jbin,l,i,j,k), &
                            & wn(1:4,jbin,s), P, Q)
                        f_in = f_in + eps(jbin,l,i,j,k) * (P(2) + Q(2))
                    end do
                    w_g(s) = -f_in / max(one - eps_tot(l,i,j,k), smallr)
                else
                    ! barycentric frame: w(a) = (t_s(a) - <t_s>) D, w_g = -<t_s> D
                    avg_ts = sum(eps(1:ntva,l,i,j,k) * ts_mean(1:ntva,l,i,j,k))
                    w_g(s) = -avg_ts * D
                    w_cap = tva_wmax_cs * c_s(l,i,j,k)
                    if (tva_wmax_cs > 0.0_dp) w_g(s) = max(min(w_g(s), w_cap), -w_cap)
                    do jbin = 1, ntva
                        do n = 1, gsd_nnode
                            ts_node = ts_pre(jbin) * gsd_unode(n,jbin) * inv_rgcs(l,i,j,k)
                            wn(n,jbin,s) = (ts_node - avg_ts) * D
                            if (tva_wmax_cs > 0.0_dp) wn(n,jbin,s) = max(min(wn(n,jbin,s), w_cap), -w_cap)
                        end do
                        ! a quadratic or cubic law through capped nodes can exceed the cap between them: it is
                        ! scaled to the cap (the piecewise-linear law never exceeds its nodes)
                        if (tva_wmax_cs > 0.0_dp) then
                            if (maxval(abs(wn(1:gsd_nnode,jbin,s))) >= w_cap) then
                                wf = 0.0_dp
                                wf(1:gsd_nnode) = wn(1:gsd_nnode,jbin,s)
                                w_law = gsd_law_max_abs(jbin, wf)
                                if (w_law > w_cap) wn(1:gsd_nnode,jbin,s) = wn(1:gsd_nnode,jbin,s) * (w_cap / w_law)
                            end if
                        end if
                    end do
                end if
            end do

            ! the bins' mass-weighted drift in the grid's own cells (the pencil's 1..2), for the grain-grain collisions
            if (present(wcell)) then
                do s = 1, 2
                    i = ci(s); j = cj(s); k = ck(s)
                    do jbin = 1, ntva
                        call gsd_flux_moments(jbin, lamC(jbin,l,i,j,k), spC(jbin,l,i,j,k), usC(jbin,l,i,j,k), &
                            & wn(1:4,jbin,s), P, Q)
                        wcell(l,i,j,k,jbin,idim) = P(2) + Q(2)
                    end do
                end do
            end if

            ! ---- each cell's face states: N with its limited slope, M's clipped to the neighbours' mean masses ----
            do s = 0, 3
                i = ci(s); j = cj(s); k = ck(s)
                il = ci(s-1); jl = cj(s-1); kl = ck(s-1)
                do jbin = 1, ntva
                    dM = 0.0_dp; dN = 0.0_dp
                    if (slope_type > 0) then
                        dlft = Mc(jbin,l,i,j,k) - Mc(jbin,l,il,jl,kl)
                        drgt = Mc(jbin,l,ci(s+1),cj(s+1),ck(s+1)) - Mc(jbin,l,i,j,k)
                        dcen = half * (dlft + drgt)
                        if (dlft * drgt > 0.0_dp) dM = sign(1.0_dp, dcen) * min(theta * min(abs(dlft), abs(drgt)), abs(dcen))
                        dlft = Nc(jbin,l,i,j,k) - Nc(jbin,l,il,jl,kl)
                        drgt = Nc(jbin,l,ci(s+1),cj(s+1),ck(s+1)) - Nc(jbin,l,i,j,k)
                        dcen = half * (dlft + drgt)
                        if (dlft * drgt > 0.0_dp) dN = sign(1.0_dp, dcen) * min(theta * min(abs(dlft), abs(drgt)), abs(dcen))
                    end if
                    ! the range of the mean masses M/Ntilde of the cell and its two neighbours (the filled ones), inside
                    ! the bin (the bin's bounds for an empty cell)
                    m_lo = gsd_rlo(jbin); m_hi = gsd_rhi(jbin)
                    if (Nc(jbin,l,i,j,k) > 0.0_dp) then
                        m_lo = huge(1.0_dp); m_hi = -huge(1.0_dp)
                        do n = -1, 1
                            nb = Nc(jbin,l,ci(s+n),cj(s+n),ck(s+n))
                            if (nb > 0.0_dp) then
                                m_lo = min(m_lo, mbar(jbin,l,ci(s+n),cj(s+n),ck(s+n)))
                                m_hi = max(m_hi, mbar(jbin,l,ci(s+n),cj(s+n),ck(s+n)))
                            end if
                        end do
                        m_lo = max(m_lo, gsd_rlo(jbin)); m_hi = min(m_hi, gsd_rhi(jbin))
                    end if
                    ! N takes its full limited slope; M's half-slope its own, clipped so that both faces' mean masses
                    ! stay in [m_lo, m_hi]: max(m_lo N_R - M, M - m_hi N_L) <= h_M <= min(m_hi N_R - M, M - m_lo N_L),
                    ! never empty (N_L + N_R = 2N, m_lo <= M/N <= m_hi); a round-off crossing takes the midpoint. The
                    ! mirror's _reconstruct (the user's construction, 2026-11-27)
                    hN = 0.5_dp * dN
                    nl_f = Nc(jbin,l,i,j,k) - hN; nr_f = Nc(jbin,l,i,j,k) + hN
                    hmin = max(m_lo * nr_f - Mc(jbin,l,i,j,k), Mc(jbin,l,i,j,k) - m_hi * nl_f)
                    hmax = min(m_hi * nr_f - Mc(jbin,l,i,j,k), Mc(jbin,l,i,j,k) - m_lo * nl_f)
                    if (hmin <= hmax) then
                        hM = min(max(0.5_dp * dM, hmin), hmax)
                    else
                        hM = 0.5_dp * (hmin + hmax)
                    end if
                    if (.not. (Nc(jbin,l,i,j,k) > 0.0_dp)) hM = 0.0_dp
                    ! the face states, clamped into the bin against round-off
                    NL(jbin,s) = max(nl_f, 0.0_dp)
                    ML(jbin,s) = min(max(Mc(jbin,l,i,j,k) - hM, gsd_rlo(jbin) * NL(jbin,s)), gsd_rhi(jbin) * NL(jbin,s))
                    NR(jbin,s) = max(nr_f, 0.0_dp)
                    MR(jbin,s) = min(max(Mc(jbin,l,i,j,k) + hM, gsd_rlo(jbin) * NR(jbin,s)), gsd_rhi(jbin) * NR(jbin,s))
                    ! their profiles, with the powers both faces use. Face states equal to the cell (both slopes
                    ! zero) take the cell's profile; an empty face state (N = M = 0) is never used, its packets
                    ! being zero (the flux loop skips it)
                    if (NL(jbin,s) == Nc(jbin,l,i,j,k) .and. ML(jbin,s) == Mc(jbin,l,i,j,k) .and. &
                        & NR(jbin,s) == Nc(jbin,l,i,j,k) .and. MR(jbin,s) == Mc(jbin,l,i,j,k)) then
                        if (Nc(jbin,l,i,j,k) > 0.0_dp) then
                            call gsd_state_init(jbin, lamC(jbin,l,i,j,k), spC(jbin,l,i,j,k), usC(jbin,l,i,j,k), &
                                & stL(jbin,s))
                            stR(jbin,s) = stL(jbin,s)
                        end if
                    else
                        if (NL(jbin,s) > 0.0_dp) then
                            call gsd_profile(jbin, NL(jbin,s), ML(jbin,s), lam, spk, us)
                            call gsd_state_init(jbin, lam, spk, us, stL(jbin,s))
                        end if
                        if (NR(jbin,s) > 0.0_dp) then
                            call gsd_profile(jbin, NR(jbin,s), MR(jbin,s), lam, spk, us)
                            call gsd_state_init(jbin, lam, spk, us, stR(jbin,s))
                        end if
                    end if
                end do
            end do

            ! ---- the fluxes through the pencil's faces s-1|s, s = 1..3 (face index = the right cell's) ----
            do s = 1, 3
                sl = s - 1
                i = ci(s); j = cj(s); k = ck(s)
                il = ci(sl); jl = cj(sl); kl = ck(sl)
                ! the gas enthalpy flux, as calculate_pure_drag_fluxes
                wg_face = 0.5_dp * (w_g(sl) + w_g(s))
                if (wg_face >= 0.0_dp) then
                    Pg_upwind = Pg(l,il,jl,kl)
                else
                    Pg_upwind = Pg(l,i,j,k)
                end if
                eflux(l,i,j,k,idim) = wg_face * (gamma / (gamma - 1.0_dp)) * Pg_upwind * c
                ! the bins: the left cell's right-moving grains and the right cell's left-moving ones, the face's
                ! law analysed once for the four states; the left face states only for the predictor's w^2 terms
                do jbin = 1, ntva
                    wf = 0.0_dp
                    wf(1:gsd_nnode) = 0.5_dp * (wn(1:gsd_nnode,jbin,sl) + wn(1:gsd_nnode,jbin,s))
                    ! (an empty face state's moments are not needed: its packets are zero)
                    nsum = NR(jbin,sl) + NL(jbin,sl) + NL(jbin,s) + NR(jbin,s)
                    if (nsum == 0.0_dp) then
                        FNp(jbin) = 0.0_dp; FMp(jbin) = 0.0_dp; FNn(jbin) = 0.0_dp; FMn(jbin) = 0.0_dp
                        cycle
                    end if
                    call gsd_law_analyse(jbin, wf, law)
                    PR_ = 0.0_dp; PL_ = 0.0_dp; QL_ = 0.0_dp; QR_ = 0.0_dp
                    if (NR(jbin,sl) > 0.0_dp) call gsd_state_moments(jbin, stR(jbin,sl), law, .true., .true., PR_)
                    if (NL(jbin,sl) > 0.0_dp) call gsd_state_moments(jbin, stL(jbin,sl), law, .true., .false., PL_)
                    FNp(jbin) = c * (NR(jbin,sl) * (PR_(1) - h * PR_(3)) + h * NL(jbin,sl) * PL_(3))
                    FMp(jbin) = c * (MR(jbin,sl) * (PR_(2) - h * PR_(4)) + h * ML(jbin,sl) * PL_(4))
                    if (NL(jbin,s) > 0.0_dp) call gsd_state_moments(jbin, stL(jbin,s), law, .false., .true., QL_)
                    if (NR(jbin,s) > 0.0_dp) call gsd_state_moments(jbin, stR(jbin,s), law, .false., .false., QR_)
                    FNn(jbin) = c * (NL(jbin,s) * (QL_(1) + h * QL_(3)) - h * NR(jbin,s) * QR_(3))
                    FMn(jbin) = c * (ML(jbin,s) * (QL_(2) + h * QL_(4)) - h * MR(jbin,s) * QR_(4))
                end do
                ! room for the dust (as calculate_pure_drag_fluxes): every packet of the face scaled alike
                f_in = sum(FMp + FMn)
                if (f_in > 0.0_dp) then
                    room = rho_mix(l,i,j,k) * (EPS_ROOM - eps_tot(l,i,j,k))
                else
                    room = rho_mix(l,il,jl,kl) * (EPS_ROOM - eps_tot(l,il,jl,kl))
                end if
                room = max(room, 0.0_dp) / dble(2*ndim)
                if (abs(f_in) > room) then
                    FNp = FNp * (room / abs(f_in)); FMp = FMp * (room / abs(f_in))
                    FNn = FNn * (room / abs(f_in)); FMn = FMn * (room / abs(f_in))
                end if
                ! positivity: no packet takes more than 1/(2 ndim) of its donor's N or M; N and M alike
                do jbin = 1, ntva
                    kp = 1.0_dp; kn = 1.0_dp
                    if (FMp(jbin) > Mc(jbin,l,il,jl,kl) / dble(2*ndim)) &
                        & kp = min(kp, Mc(jbin,l,il,jl,kl) / dble(2*ndim) / FMp(jbin))
                    if (FNp(jbin) > Nc(jbin,l,il,jl,kl) / dble(2*ndim)) &
                        & kp = min(kp, Nc(jbin,l,il,jl,kl) / dble(2*ndim) / FNp(jbin))
                    if (-FMn(jbin) > Mc(jbin,l,i,j,k) / dble(2*ndim)) &
                        & kn = min(kn, Mc(jbin,l,i,j,k) / dble(2*ndim) / (-FMn(jbin)))
                    if (-FNn(jbin) > Nc(jbin,l,i,j,k) / dble(2*ndim)) &
                        & kn = min(kn, Nc(jbin,l,i,j,k) / dble(2*ndim) / (-FNn(jbin)))
                    dflux(l,i,j,k,jbin,idim) = kp * FMp(jbin) + kn * FMn(jbin)
                    nflux(l,i,j,k,jbin,idim) = kp * FNp(jbin) + kn * FNn(jbin)
                end do
            end do
            end do
            end do; end do
        end do
    end subroutine calculate_gsd_drag_fluxes
#endif

    subroutine dust_diffusion_fine(ilevel)
        use amr_commons
        use hydro_commons
        implicit none
        integer::ilevel

        integer::i,igrid,ncache,ngrid
        integer,dimension(1:nvector),save::ind_grid

        if (numbtot(1,ilevel)==0) return
        if (verbose) write(*,222) ilevel
#if NGSD > 0
        ! a new sweep: the cell cache's entries of the previous one become invalid
        if (.not. allocated(gc_key)) then
            gc_n = min(GC_NMAX, twotondim*ngridmax)
            allocate(gc_key(gc_n), gc_stamp(gc_n), gc_val(4 + 6*ntva, gc_n))
            gc_key = 0; gc_stamp = 0
        end if
        gc_sweep = gc_sweep + 1
#endif

        ! Loop over active grids by vector sweeps
        ncache = active(ilevel)%ngrid
        do igrid=1,ncache,nvector
            ngrid=min(nvector,ncache-igrid+1)
            do i=1,ngrid
                ind_grid(i)=active(ilevel)%igrid(igrid+i-1)
            end do
            call dust_upwind_correct1(ind_grid,ngrid,ilevel)
        end do
222 format('   Entering dust diffusion for level ',i2)

    end subroutine dust_diffusion_fine
#ifdef RT
    
    subroutine dust_push_fine(ilevel)
        use amr_commons
        use hydro_commons
        implicit none
        integer::ilevel

        integer::i,igrid,ncache,ngrid
        integer,dimension(1:nvector),save::ind_grid

        if (numbtot(1,ilevel)==0) return
        if (verbose) write(*,222) ilevel
        call rp_new_sweep()

        ! Loop over active grids by vector sweeps
        ncache = active(ilevel)%ngrid
        do igrid=1,ncache,nvector
            ngrid=min(nvector,ncache-igrid+1)
            do i=1,ngrid
                ind_grid(i)=active(ilevel)%igrid(igrid+i-1)
            end do
            call dust_upwind_correct2(ind_grid,ngrid,ilevel)
        end do
        call rp_end_sweep()
222 format('   Entering dust push for level ',i2)

    end subroutine dust_push_fine

    subroutine dust_upwind_correct2(ind_grid,ncache,ilevel)
        use amr_commons
        use hydro_commons
        use rt_hydro_commons, only: rtuold, nrtvar
        use dust_radpressure_module, only: compute_gas_dust_radpressure_acc
        implicit none
        integer::ilevel,ncache
        integer,dimension(1:nvector)::ind_grid

        ! Cache blocks matching the sizes found in godfine1
        real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar_all),save::uloc
        logical ,dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2),save::ok
        real(dp),dimension(1:nvector,if1:if2,jf1:jf2,kf1:kf2,1:ntva,1:ndim),save::dflux
        real(dp),dimension(1:nvector,if1:if2,jf1:jf2,kf1:kf2,1:ndim),save::eflux

        ! Drag heating per unit volume and time at the cell centres, and the radiation accelerations
        real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2),save::qdrag
        real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:ndim),save::a_rad_g
        real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:ntva,1:ndim),save::a_rad_d
        ! Trapped-IR Rosseland opacity share per bin, chi_R,k/chi_R,tot
        real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:ntva),save::s_IRtrap
        ! n_H, T and per-bin Coulomb coefficient for the Draine drag laws
        real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:ntva+2),save::drag_state
        
        integer,dimension(1:nvector),save::ind_cell, ind_father, igrid_nbor, ind_exist, ind_nexist, ind_buffer
        integer,dimension(1:nvector,1:threetondim)::nbors_father_cells
        integer,dimension(1:nvector,0:twondim)::ibuffer_father
        real(dp),dimension(1:nvector,0:twondim,1:nvar_all)::u1
        real(dp),dimension(1:nvector,1:twotondim,1:nvar_all)::u2
        real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nrtvar),save::rt_uloc
        real(dp),dimension(1:nvector,0:twondim,1:nrtvar)::rt_u1
        real(dp),dimension(1:nvector,1:twotondim,1:nrtvar)::rt_u2

        logical :: keep_drift
        real(dp), allocatable, save :: wcell_save(:,:,:,:,:,:)
        integer::i,j,ivar,idim,iskip,ind_son,nb_noneigh
        integer::i0,j0,k0,i1,j1,k1,i2,j2,k2,i3,j3,k3,nexist,nbuffer,ind_father_idx,i3max_loop,j3max_loop,k3max_loop
        integer::i1min,i1max,j1min,j1max,k1min,k1max
        integer::i2min,i2max,j2min,j2max,k2min,k2max
        integer::i3min,i3max,j3min,j3max,k3min,k3max
        real(dp)::dx,scale,oneontwotondim,dt
        real(dp)::scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2
        real(dp),dimension(1:ntva)::agrain_code,sgrain_code

        ! Get the current code units
        call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)

        ! Get grain radii and material density in code units
        agrain_code = tva_a_cm / scale_l
        sgrain_code = tva_s_cgs / scale_d

        oneontwotondim = 1d0/dble(twotondim)
        scale=boxlen/dble(icoarse_max-icoarse_min+1)
        dx=0.5d0**ilevel*scale
        dt=dtnew(ilevel)

        ! Integer constants
        i1min=0; i1max=0; i2min=0; i2max=0; i3min=1; i3max=1
        j1min=0; j1max=0; j2min=0; j2max=0; j3min=1; j3max=1
        k1min=0; k1max=0; k2min=0; k2max=0; k3min=1; k3max=1
        if(ndim>0)then
            i1max=2; i2max=1; i3max=2
        end if
        if(ndim>1)then
            j1max=2; j2max=1; j3max=2
        end if
        if(ndim>2)then
            k1max=2; k2max=1; k3max=2
        end if

        ! Gather 3^ndim neighboring father cells
        do i=1,ncache
            ind_cell(i)=father(ind_grid(i))
        end do
        call get3cubefather(ind_cell,nbors_father_cells,ncache,ilevel)

        ! Loop over neighboring grid tree to construct localized uloc stencil block
        do k1=k1min,k1max; do j1=j1min,j1max; do i1=i1min,i1max
            ! Check if neighboring grid exists
            nbuffer=0; nexist=0
            ind_father_idx=1+i1+3*j1+9*k1
            do i=1,ncache
                igrid_nbor(i)=son(nbors_father_cells(i,ind_father_idx))
                if(igrid_nbor(i)>0) then
                    nexist=nexist+1
                    ind_exist(nexist)=i
                else
                    nbuffer=nbuffer+1
                    ind_nexist(nbuffer)=i
                    ind_buffer(nbuffer)=nbors_father_cells(i,ind_father_idx)
                end if
            end do

            ! If not, interpolate hydro variables from parent cells
            if(nbuffer>0) then
                call getnborfather(ind_buffer,ibuffer_father,nbuffer,ilevel)
                do j=0,twondim; do ivar=1,nvar_all; do i=1,nbuffer
                    u1(i,j,ivar)=uold(ibuffer_father(i,j),ivar)
                end do; end do; end do
                call interpol_hydro(u1,u2,nbuffer)

                do j=0,twondim; do ivar=1,nrtvar; do i=1,nbuffer
                    rt_u1(i,j,ivar)=rtuold(ibuffer_father(i,j),ivar)
                end do; end do; end do
                call rt_interpol_hydro(rt_u1,rt_u2,nbuffer)
            endif

            do k2=k2min,k2max; do j2=j2min,j2max; do i2=i2min,i2max
                ind_son=1+i2+2*j2+4*k2
                iskip=ncoarse+(ind_son-1)*ngridmax
                do i=1,nexist
                ind_cell(i)=iskip+igrid_nbor(ind_exist(i))
                end do
                i3=1; j3=1; k3=1
                if(ndim>0)i3=1+2*(i1-1)+i2
                if(ndim>1)j3=1+2*(j1-1)+j2
                if(ndim>2)k3=1+2*(k1-1)+k2

                do ivar=1,nvar_all
                    do i=1,nexist;  uloc(ind_exist(i),i3,j3,k3,ivar)=uold(ind_cell(i),ivar); end do
                    do i=1,nbuffer; uloc(ind_nexist(i),i3,j3,k3,ivar)=u2(i,ind_son,ivar); end do
                end do

                do ivar=1,nrtvar
                    do i=1,nexist;  rt_uloc(ind_exist(i),i3,j3,k3,ivar)=rtuold(ind_cell(i),ivar); end do
                    do i=1,nbuffer; rt_uloc(ind_nexist(i),i3,j3,k3,ivar)=rt_u2(i,ind_son,ivar); end do
                end do

                ! Compute the radiation pressures for each cell (level cells: once per sweep)
                do i=1,nexist
                    call radpressure_acc_once(ind_cell(i), uloc(ind_exist(i),i3,j3,k3,:),&
                                                            rt_uloc(ind_exist(i),i3,j3,k3,:),& 
                                                            ilevel,dx,& 
                                                            a_rad_g(ind_exist(i),i3,j3,k3,:),&
                                                            a_rad_d(ind_exist(i),i3,j3,k3,:,:),&
                                                            s_IRtrap(ind_exist(i),i3,j3,k3,:),&
                                                            drag_state(ind_exist(i),i3,j3,k3,:))
                end do

                do i=1,nbuffer
                    call compute_gas_dust_radpressure_acc(uloc(ind_nexist(i),i3,j3,k3,:),&
                                                            rt_uloc(ind_nexist(i),i3,j3,k3,:),& 
                                                            ilevel,dx,& 
                                                            a_rad_g(ind_nexist(i),i3,j3,k3,:),&
                                                            a_rad_d(ind_nexist(i),i3,j3,k3,:,:),&
                                                            s_IRtrap(ind_nexist(i),i3,j3,k3,:),&
                                                            drag_state(ind_nexist(i),i3,j3,k3,:))
                end do

                do i=1,nexist;  ok(ind_exist(i),i3,j3,k3)=son(ind_cell(i))>0; end do
                do i=1,nbuffer; ok(ind_nexist(i),i3,j3,k3)=.false.; end do
            end do; end do; end do
        end do; end do; end do

        ! Call the actual mathematical worker to get our upwinded mass corrections
        keep_drift = tva_collision_drift()
        if (keep_drift) then
            if (.not. allocated(wcell_save)) allocate(wcell_save(1:nvector,1:2,1:2,1:2,1:ntva,1:ndim))
            call calculate_drag_rad_fluxes(uloc,dflux,eflux,qdrag,dx,dt,ncache,&
                                            a_rad_g,a_rad_d,s_IRtrap,drag_state,agrain_code,sgrain_code,&
                                            wcell=wcell_save)
        else
            call calculate_drag_rad_fluxes(uloc,dflux,eflux,qdrag,dx,dt,ncache,&
                                            a_rad_g,a_rad_d,s_IRtrap,drag_state,agrain_code,sgrain_code)
        end if

        ! Keep the cell-centred drift of every species for the grain-grain collisions of the
        ! dust update (cooling_fine runs after this step on the same cells)
        if (keep_drift) call store_tva_drift(ind_grid, ncache, wcell_save)

        ! Synchronize at refinement boundaries: if a finer cell exists next to this face,
        ! zero out the flux; the finer level handles it and restricts it down later
        do idim=1,ndim
            i0=0; j0=0; k0=0
            if(idim==1)i0=1
            if(idim==2)j0=1
            if(idim==3)k0=1
            
            i3max_loop = 1
            j3max_loop = 1
            k3max_loop = 1
            if(ndim>0) i3max_loop = 2+i0
            if(ndim>1) j3max_loop = 2+j0
            if(ndim>2) k3max_loop = 2+k0
            
            do k3=1,k3max_loop; do j3=1,j3max_loop; do i3=1,i3max_loop
                do i=1,ncache
                    if(ok(i,i3-i0,j3-j0,k3-k0) .or. ok(i,i3,j3,k3))then
                        dflux(i,i3,j3,k3,:,idim)=0.0d0
                        eflux(i,i3,j3,k3,idim)=0.0d0
                    end if
                end do
            end do; end do; end do
        end do

        ! Apply the divergence of the fluxes to update unew array
        do idim=1,ndim
            i0=0; j0=0; k0=0
            if(idim==1)i0=1
            if(idim==2)j0=1
            if(idim==3)k0=1
            do k2=0,k2max; do j2=0,j2max; do i2=0,i2max
                ind_son=1+i2+2*j2+4*k2
                iskip=ncoarse+(ind_son-1)*ngridmax
                do i=1,ncache
                    ind_cell(i)=iskip+ind_grid(i)
                end do
                i3=1+i2; j3=1+j2; k3=1+k2
                
                ! 1. Dust Mass Update
                do ivar=1,ntva
                    do i=1,ncache
                        unew(ind_cell(i),ipah+ivar-1)=unew(ind_cell(i),ipah+ivar-1)+ &
                            (dflux(i,i3,j3,k3,ivar,idim) - dflux(i,i3+i0,j3+j0,k3+k0,ivar,idim))
                    end do
                end do

                do i=1,ncache
                    ! 2. Total Energy Update
                    unew(ind_cell(i),neul)=unew(ind_cell(i),neul)+ &
                        (eflux(i,i3,j3,k3,idim) - eflux(i,i3+i0,j3+j0,k3+k0,idim))
                end do
            end do; end do; end do
        end do

        ! Drag heating of the radiation-driven drift, a source in each cell (no flux to correct)
        do k2=0,k2max; do j2=0,j2max; do i2=0,i2max
            ind_son=1+i2+2*j2+4*k2
            iskip=ncoarse+(ind_son-1)*ngridmax
            do i=1,ncache
                unew(iskip+ind_grid(i),neul)=unew(iskip+ind_grid(i),neul)+qdrag(i,1+i2,1+j2,1+k2)*dt
            end do
        end do; end do; end do


        ! The gas carries the opposite of the drift mass flux (barycentric frame), so that
        ! the gas species plus the TVA species still sum to rho
        if (ps_active) call tva_gas_counterflux(uloc,dflux,ind_grid,ncache)
        ! Update neighboring coarser cells (flux correction at coarse-fine boundaries)
        do idim=1,ndim
            i0=0; j0=0; k0=0
            if(idim==1)i0=1
            if(idim==2)j0=1
            if(idim==3)k0=1

            ! Left boundary: check if neighbor coarser cell exists
            nb_noneigh=0
            do i=1,ncache
                if (son(nbor(ind_grid(i),2*idim-1))==0) then
                    nb_noneigh = nb_noneigh + 1
                    ind_buffer(nb_noneigh) = nbor(ind_grid(i),2*idim-1)
                    ind_cell(nb_noneigh) = i
                end if
            end do
            ! Update conservative variables
            do ivar=1,ntva
                do k3=k3min,k3max-k0
                do j3=j3min,j3max-j0
                do i3=i3min,i3max-i0
                    do i=1,nb_noneigh
                        unew(ind_buffer(i),ipah+ivar-1)=unew(ind_buffer(i),ipah+ivar-1) &
                            - dflux(ind_cell(i),i3,j3,k3,ivar,idim)*oneontwotondim
                    end do
                end do; end do; end do
            end do
            do k3=k3min,k3max-k0
            do j3=j3min,j3max-j0
            do i3=i3min,i3max-i0
                do i=1,nb_noneigh
                    unew(ind_buffer(i),neul)=unew(ind_buffer(i),neul) &
                        - eflux(ind_cell(i),i3,j3,k3,idim)*oneontwotondim
                end do
            end do; end do; end do



            ! Right boundary: check if neighbor coarser cell exists
            nb_noneigh=0
            do i=1,ncache
                if (son(nbor(ind_grid(i),2*idim))==0) then
                    nb_noneigh = nb_noneigh + 1
                    ind_buffer(nb_noneigh) = nbor(ind_grid(i),2*idim)
                    ind_cell(nb_noneigh) = i
                end if
            end do
            ! Update conservative variables
            do ivar=1,ntva
                do k3=k3min+k0,k3max
                do j3=j3min+j0,j3max
                do i3=i3min+i0,i3max
                    do i=1,nb_noneigh
                        unew(ind_buffer(i),ipah+ivar-1)=unew(ind_buffer(i),ipah+ivar-1) &
                            + dflux(ind_cell(i),i3+i0,j3+j0,k3+k0,ivar,idim)*oneontwotondim
                    end do
                end do; end do; end do
            end do
            do k3=k3min+k0,k3max
            do j3=j3min+j0,j3max
            do i3=i3min+i0,i3max
                do i=1,nb_noneigh
                    unew(ind_buffer(i),neul)=unew(ind_buffer(i),neul) &
                        + eflux(ind_cell(i),i3+i0,j3+j0,k3+k0,idim)*oneontwotondim
                end do
            end do; end do; end do
        end do

    end subroutine dust_upwind_correct2

    subroutine calculate_drag_rad_fluxes(uloc, dflux, eflux, qdrag, dx, dt, ngrid, &
                                        & a_rad_g, a_rad_d, s_IRtrap, drag_state, &
                                        & agrain_code, sgrain_code, wcell)
        use amr_parameters
        use hydro_parameters
        use const
        use amr_commons, only: nstep
        use rt_parameters, only: rt_isIR, rt_isIRtrap, iIRtrapVar
        implicit none

        ! ========================================================================
        ! 1. GLOBAL INPUT
        ! ========================================================================
        integer, intent(in) :: ngrid
        real(dp), intent(in) :: dx, dt

        ! Stencil array dimensions bound dynamically by the active refinement level blocks
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:nvar), intent(in)  :: uloc
        real(dp), dimension(1:nvector, if1:if2, jf1:jf2, kf1:kf2, 1:ntva, 1:ndim), intent(out) :: dflux
        real(dp), dimension(1:nvector, if1:if2, jf1:jf2, kf1:kf2, 1:ndim), intent(out) :: eflux
        ! Drag heating [code energy per volume and time] at the cell centres: the radiation and
        ! trapped-IR work on the drift of every phase relative to the barycentre
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2), intent(out) :: qdrag
        ! Radiation acceleration arrays [code units]
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:ndim), intent(in) :: a_rad_g
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:ntva, 1:ndim), intent(in) :: a_rad_d
        ! Trapped-IR Rosseland opacity share per bin, chi_R,k/chi_R,tot
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:ntva), intent(in) :: s_IRtrap
        ! n_H, T and per-bin Coulomb coefficient for the Draine drag laws
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:ntva+2), intent(in) :: drag_state
        ! Grain properties (sizes and material densities) [code units]
        real(dp), dimension(1:ntva), intent(in)   :: agrain_code, sgrain_code
        ! Cell-centred drift of every TVA species in the grid's own cells (1:2 per active
        ! direction), for the grain-grain collisions (dust_drift_collisions)
        real(dp), dimension(1:nvector, 1:2, 1:2, 1:2, 1:ntva, 1:ndim), intent(out), optional :: wcell

        ! ========================================================================
        ! 2. LOCAL WORKSPACE FIELDS
        ! ========================================================================
        integer  :: l, i, j, k, jbin, idim
        integer  :: ilo, ihi, jlo, jhi, klo, khi
        integer  :: ilo_f, ihi_f, jlo_f, jhi_f, klo_f, khi_f
        
        ! Cell-centered primitive caches across the localized block
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2) :: Pg, rho_mix, c_s, eint_cell, eps_tot
        real(dp) :: f_in, room
        integer  :: io_l, jo_l, ko_l
        real(dp), parameter :: EPS_ROOM = 0.999_dp   ! the eps_tot ceiling of ctoprim and cmpdt
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:ntva) :: eps
        ! Trapped-IR radiation pressure, exactly as the Riemann solver sees it
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2) :: Ptrap
        real(dp) :: grad_Ptrap_cell
        logical  :: do_irtrap, irtrap_diag
        
        ! Arrays strictly matching Lebreuilly 2019 formulation
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:ntva) :: rhod_cell, w_d_cell
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:ntva) :: slope_rhod, rhod_pred
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2) :: w_g_cell
        
        real(dp) :: eken, rho_gas_cell, grad_P_cell, erad_cell
        integer  :: irad
        real(dp) :: dlft, drgt, dcen, theta
        real(dp) :: rhod_state_L, rhod_state_R, w_state_L, w_state_R, w_face
        real(dp) :: wg_state_L, wg_state_R, wg_face, Pg_upwind, H_gdnv, flux_mass_bin
        real(dp) :: scale_l, scale_t, scale_d, scale_v, scale_nH, scale_T2

        real(dp), dimension(1:ntva) :: t_s_intrinsic, D_bin, a_rad_d_cell
        real(dp) :: avg_ts_cell, a_rad_g_cell, a_rad_mix, sum_eps_ts_D
        real(dp) :: w_cap_cell, share_gas, q_work
        ! Trapped-IR part of the dust flux (2e, 5C): per species the stopping time and the
        ! velocity B of F_t = A zeta + B rho_d (A = -grad(P_trap) t_s), both cap-scaled, the
        ! drift without that part, and the slopes of that drift and of the opacity shares.
        ! Static: they double the stencil work arrays, too much for the stack in 3D.
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:ntva), save :: tau_t_cell, B_t_cell, w_r_cell
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:ntva), save :: slope_zeta
        real(dp), dimension(1:ntva) :: D_t_bin
        real(dp) :: W_t, f_cap, w_unc, G_face, A_face, B_face, zeta_L, zeta_R, zeta_up, rhod_up_B
        real(dp) :: flux_A, v_lim
        integer  :: io, jo, ko
        ! Draine stopping times from |D| (2D/3D), at every stencil cell
        real(dp), dimension(1:nvector, iu1:iu2, ju1:ju2, ku1:ku2, 1:ntva), save :: ts_draine
        logical  :: draine_cells

        ! Initialize output flux arrays
        dflux = 0.0_dp
        eflux = 0.0_dp
        qdrag = 0.0_dp
        if (present(wcell)) wcell = 0.0_dp
        call units(scale_l, scale_t, scale_d, scale_v, scale_nH, scale_T2)

        ! Establish safe bounds for cell-centered loops inside the stencil buffer limits
        ilo = MIN(1, iu1+1); ihi = MAX(1, iu2-1)
        jlo = MIN(1, ju1+1); jhi = MAX(1, ju2-1)
        klo = MIN(1, ku1+1); khi = MAX(1, ku2-1)
        ! Transverse ranges for the FACE loop, clamped to the flux arrays.
        ! dflux/eflux are dimensioned (if1:if2, jf1:jf2, kf1:kf2) = 1:3,
        ! but ilo/jlo/klo above are MIN(1,iu1+1) = 0 in any active dimension
        ! (iu1 = ju1 = -1), so the transverse index started at 0 and every 2D or
        ! 3D run died with "Index '0' ... below lower bound of 1". RAMSES's own
        ! umuscl uses MIN(1,iu1+2) for exactly this loop. Only indices 1..3 are
        ! ever read back (i3 <= 2 and i3+i0 <= 3 in the update loops), so the
        ! clamp discards nothing. In 1D ju1=ju2=ku1=ku2=1, so jlo=jhi=klo=khi=1
        ! already and this is a no-op.
        ilo_f = MAX(ilo, if1); ihi_f = MIN(ihi, if2)
        jlo_f = MAX(jlo, jf1); jhi_f = MIN(jhi, jf2)
        klo_f = MAX(klo, kf1); khi_f = MIN(khi, kf2)

        ! ========================================================================
        ! STEP 1: PRIMITIVE VARIABLE & GAS DENSITY EXTRACTION (CELL-CENTERED)
        ! ========================================================================
        do k = ku1, ku2; do j = ju1, ju2; do i = iu1, iu2; do l = 1, ngrid
            if (tva_test_mode == TVA_TEST_DIFFUSE) then
                rho_mix(l,i,j,k) = 1.0_dp
            else
                rho_mix(l,i,j,k) = max(uloc(l,i,j,k,1), smallr) 
            end if 
            
            eps_tot(l,i,j,k) = 0.0_dp
            do jbin = 1, ntva
                eps(l,i,j,k,jbin) = uloc(l,i,j,k,ipah+jbin-1) / rho_mix(l,i,j,k) 
                eps_tot(l,i,j,k) = eps_tot(l,i,j,k) + eps(l,i,j,k,jbin)
            end do
            eps_tot(l,i,j,k) = MIN(MAX(eps_tot(l,i,j,k), zero), 1.0_dp - smallr)
            
            rho_gas_cell = rho_mix(l,i,j,k) * (one - eps_tot(l,i,j,k))
            
            eken = 0.0_dp
            do idim = 1, ndim
                eken = eken + uloc(l,i,j,k,idim+1)**2
            end do
            eken = half * eken / rho_mix(l,i,j,k)**2
            
            ! Non-thermal (NENER) energy must come out before the thermal
            ! pressure, exactly as ctoprim does (hydro/umuscl.f90). With
            ! rt_isIRtrap the trapped IR lives in uold(:,inener) and is inside
            ! uold(:,neul), so without this it would be counted as gas thermal
            ! pressure and double-count against the trapped-IR drift term.
            erad_cell = 0.0_dp
#if NENER>0
            do irad = 1, nener
                erad_cell = erad_cell + uloc(l,i,j,k,nhydro+irad) / rho_mix(l,i,j,k)
            end do
#endif
            eint_cell(l,i,j,k) = max((uloc(l,i,j,k,neul) / rho_mix(l,i,j,k)) - eken - erad_cell, smallc**2/gamma/(gamma-one))
            
            if (tva_test_mode == TVA_TEST_DIFFUSE) then
                Pg(l,i,j,k) = 1.0_dp**2 * (one - eps_tot(l,i,j,k)) * rho_mix(l,i,j,k)
                c_s(l,i,j,k) = 1.0_dp
            else
                ! The gas pressure is the Godunov one, (gamma-1)(E - E_kin - E_rad) as in ctoprim: the
                ! internal energy per unit mixture mass eint_cell is all the gas's, so
                ! P_g = (gamma-1) rho_gas (eint rho/rho_gas). (gamma-1) rho_gas eint was (1-eps) times it,
                ! whose gradient adds -P grad(eps), a spurious drift at every dust front.
                Pg(l,i,j,k) = max((gamma - 1.0_dp) * rho_mix(l,i,j,k) * eint_cell(l,i,j,k), smallr*smallc**2)
                c_s(l,i,j,k) = sqrt(gamma * Pg(l,i,j,k) / rho_gas_cell)
            end if
        end do; end do; end do; end do

        ! ========================================================================
        ! STEP 1b: TRAPPED-IR RADIATION PRESSURE (CELL-CENTERED)
        ! ------------------------------------------------------------------------
        ! In optically thick cells the IR is stored in a NENER slot and behaves
        ! as a fluid pressure, so the Godunov solver already applies
        ! -grad(P_trap)/rho_mix to the mixture barycenter. Physically the force
        ! acts on the dust, which carries the IR opacity, so TVA needs the
        ! differential part. Use exactly the same expression the Riemann solver
        ! uses, (gamma_rad-1)*E_trap, so the barycentric term cancels exactly
        ! whatever the rt_c_fraction normalisation turns out to be.
        ! ========================================================================
        do_irtrap = .false.
#if NENER>0
        do_irtrap = rt_isIR .and. rt_isIRtrap
#endif
        ! dustyirtrap test diagnostic (dust_debug): the trapped-IR drift on the first step,
        ! while the state is still the analytic one set by condinit, so plot-dustyirtrap.py
        ! can check it against the closed-form prediction
        irtrap_diag = dust_debug .and. do_irtrap .and. tva_test_mode == TVA_TEST_IRTRAP .and. nstep <= 1
        Ptrap = 0.0_dp
#if NENER>0
        if (do_irtrap) then
            do k = ku1, ku2; do j = ju1, ju2; do i = iu1, iu2; do l = 1, ngrid
                Ptrap(l,i,j,k) = (gamma_rad(iIRtrapVar-nhydro) - 1.0_dp) &
                               * max(uloc(l,i,j,k,iIRtrapVar), 0.0_dp)
            end do; end do; end do; end do
        end if
#endif

        ! Draine drag: the stopping time of the full |D| of each cell, once, for every sweep
        draine_cells = draine_on .and. (tva_test_mode == TVA_TEST_NONE &
                       .or. tva_test_mode >= TVA_TEST_SPRESS) .and. .not. use_w_drift_test
        if (draine_cells) call draine_ts_cells(ngrid, dx, Pg, Ptrap, rho_mix, eps, eps_tot, a_rad_g, a_rad_d, &
                                               s_IRtrap, drag_state, do_irtrap, scale_v, scale_t, ts_draine)

        ! ========================================================================
        ! MAIN DIRECTION SWEEP LOOP (idim = 1: X-sweep, 2: Y-sweep, 3: Z-sweep)
        ! ========================================================================
        do idim = 1, ndim

            ! ====================================================================
            ! STEP 2: CELL-CENTERED KINEMATICS (Lebreuilly 2019 + Radiation Pressure)
            ! ====================================================================
            do k = ku1, ku2; do j = ju1, ju2; do i = iu1, iu2; do l = 1, ngrid
                ! 2a. Cell-Centered Pressure Gradients
                if (idim == 1) then
                    if (i == iu1) then
                        grad_P_cell = (Pg(l,i+1,j,k) - Pg(l,i,j,k)) / dx
                    else if (i == iu2) then
                        grad_P_cell = (Pg(l,i,j,k) - Pg(l,i-1,j,k)) / dx
                    else
                        grad_P_cell = (Pg(l,i+1,j,k) - Pg(l,i-1,j,k)) / (2.0_dp * dx)
                    end if
                else if (idim == 2) then
                    if (j == ju1) then
                        grad_P_cell = (Pg(l,i,j+1,k) - Pg(l,i,j,k)) / dx
                    else if (j == ju2) then
                        grad_P_cell = (Pg(l,i,j,k) - Pg(l,i,j-1,k)) / dx
                    else
                        grad_P_cell = (Pg(l,i,j+1,k) - Pg(l,i,j-1,k)) / (2.0_dp * dx)
                    end if
                else
                    if (k == ku1) then
                        grad_P_cell = (Pg(l,i,j,k+1) - Pg(l,i,j,k)) / dx
                    else if (k == ku2) then
                        grad_P_cell = (Pg(l,i,j,k) - Pg(l,i,j,k-1)) / dx
                    else
                        grad_P_cell = (Pg(l,i,j,k+1) - Pg(l,i,j,k-1)) / (2.0_dp * dx)
                    end if
                end if

                ! 2a-bis. Same difference stencil for the trapped-IR pressure:
                ! central in the interior, one-sided on the outermost stencil
                ! planes where no ghost data exists.
                grad_Ptrap_cell = 0.0_dp
                if (do_irtrap) then
                    if (idim == 1) then
                        if (i == iu1) then
                            grad_Ptrap_cell = (Ptrap(l,i+1,j,k) - Ptrap(l,i,j,k)) / dx
                        else if (i == iu2) then
                            grad_Ptrap_cell = (Ptrap(l,i,j,k) - Ptrap(l,i-1,j,k)) / dx
                        else
                            grad_Ptrap_cell = (Ptrap(l,i+1,j,k) - Ptrap(l,i-1,j,k)) / (2.0_dp * dx)
                        end if
                    else if (idim == 2) then
                        if (j == ju1) then
                            grad_Ptrap_cell = (Ptrap(l,i,j+1,k) - Ptrap(l,i,j,k)) / dx
                        else if (j == ju2) then
                            grad_Ptrap_cell = (Ptrap(l,i,j,k) - Ptrap(l,i,j-1,k)) / dx
                        else
                            grad_Ptrap_cell = (Ptrap(l,i,j+1,k) - Ptrap(l,i,j-1,k)) / (2.0_dp * dx)
                        end if
                    else
                        if (k == ku1) then
                            grad_Ptrap_cell = (Ptrap(l,i,j,k+1) - Ptrap(l,i,j,k)) / dx
                        else if (k == ku2) then
                            grad_Ptrap_cell = (Ptrap(l,i,j,k) - Ptrap(l,i,j,k-1)) / dx
                        else
                            grad_Ptrap_cell = (Ptrap(l,i,j,k+1) - Ptrap(l,i,j,k-1)) / (2.0_dp * dx)
                        end if
                    end if
                end if

                ! 2b. Cell-Centered Intrinsic Stopping Times
                avg_ts_cell = 0.0_dp
                do jbin = 1, ntva
                    rhod_cell(l,i,j,k,jbin) = rho_mix(l,i,j,k) * eps(l,i,j,k,jbin)

                    if (tva_test_mode == TVA_TEST_DIFFUSE) then
                        t_s_intrinsic(jbin) = 0.1_dp
                    else if (tva_test_mode == TVA_TEST_SHOCK) then
                        t_s_intrinsic(jbin) = (eps(l,i,j,k,jbin) * rho_mix(l,i,j,k)) / drag_coefficient(max(jbin-npah,1))
                    else if (tva_test_mode == TVA_TEST_BLAST1D) then
                        t_s_intrinsic(jbin) = 6d-3
                    else
                        t_s_intrinsic(jbin) = epstein_coef * (sgrain_code(jbin) * agrain_code(jbin)) / &
                                            max((one - eps_tot(l,i,j,k)) * rho_mix(l,i,j,k) * c_s(l,i,j,k), smallr) 
                    end if
                    avg_ts_cell = avg_ts_cell + eps(l,i,j,k,jbin) * t_s_intrinsic(jbin)
                end do

                ! 2c. Cell-Centered Drift Velocities
                if (use_w_drift_test) then
                    do jbin = 1, ntva
                        w_d_cell(l,i,j,k,jbin) = w_drift_test(idim)
                    end do
                    w_g_cell(l,i,j,k) = - (eps_tot(l,i,j,k) / max(one - eps_tot(l,i,j,k), smallr)) * w_drift_test(idim)
                    if (do_irtrap) then
                        tau_t_cell(l,i,j,k,:) = 0.0_dp
                        B_t_cell(l,i,j,k,:) = 0.0_dp
                        w_r_cell(l,i,j,k,:) = w_d_cell(l,i,j,k,:)
                    end if
                else
                    a_rad_g_cell = a_rad_g(l,i,j,k,idim)
                    a_rad_mix = (1.0_dp - eps_tot(l,i,j,k)) * a_rad_g_cell
                    do jbin = 1, ntva
                        a_rad_d_cell(jbin) = a_rad_d(l,i,j,k,jbin,idim)
                        a_rad_mix = a_rad_mix + eps(l,i,j,k,jbin) * a_rad_d_cell(jbin)
                    end do

                    sum_eps_ts_D = 0.0_dp
                    do jbin = 1, ntva
                        D_bin(jbin) = grad_P_cell / max(rho_mix(l,i,j,k), smallr) + a_rad_d_cell(jbin) - a_rad_mix
                        ! Trapped-IR differential acceleration:
                        !   a_k    = -(s_k/rho_k) grad(P_trap)   (force on bin k)
                        !   a_bary = -(1/rho_mix) grad(P_trap)   (already applied by godunov)
                        !   D_k   += a_k - a_bary
                        D_t_bin(jbin) = 0.0_dp
                        if (do_irtrap) then
                            D_t_bin(jbin) = - grad_Ptrap_cell *                      &
                                ( s_IRtrap(l,i,j,k,jbin)                             &
                                  / max(rhod_cell(l,i,j,k,jbin), smallr)             &
                                  - 1.0_dp / max(rho_mix(l,i,j,k), smallr) )
                            D_bin(jbin) = D_bin(jbin) + D_t_bin(jbin)
                        end if
                        ! Draine (2011) drag is nonlinear in the drift, so its
                        ! stopping time needs the driving acceleration D first.
                        if (draine_cells) t_s_intrinsic(jbin) = ts_draine(l,i,j,k,jbin)
                        sum_eps_ts_D = sum_eps_ts_D + eps(l,i,j,k,jbin) * t_s_intrinsic(jbin) * D_bin(jbin)
                    end do
                    if (irtrap_diag) then
                        if ((i == 1 .or. i == 2) .and. j == 1 .and. k == 1 .and. idim == 1) then
                            do jbin = 1, ntva
                                write(*,'(A,I3,A,I2,6(A,ES14.6))') 'IRTRAP_DIAG step=',nstep, &
                                  ' bin=',jbin,                                            &
                                  ' grad_Ptrap=',grad_Ptrap_cell,                          &
                                  ' share=',s_IRtrap(l,i,j,k,jbin),                        &
                                  ' rho_d=',rhod_cell(l,i,j,k,jbin),                       &
                                  ' D=',D_bin(jbin),                                       &
                                  ' t_s=',t_s_intrinsic(jbin),                             &
                                  ' ts_D=',t_s_intrinsic(jbin)*D_bin(jbin)
                            end do
                        end if
                    end if

                    w_g_cell(l,i,j,k) = -sum_eps_ts_D
                    do jbin = 1, ntva
                        w_d_cell(l,i,j,k,jbin) = t_s_intrinsic(jbin) * D_bin(jbin) - sum_eps_ts_D
                    end do
                    ! Same cap as get_dust_courant_dt: TVA is only valid for Stokes << 1.
                    if (tva_wmax_cs > 0.0_dp) then
                        w_cap_cell = tva_wmax_cs * c_s(l,i,j,k)
                        if (abs(w_g_cell(l,i,j,k)) > w_cap_cell) &
                            w_g_cell(l,i,j,k) = sign(w_cap_cell, w_g_cell(l,i,j,k))
                        do jbin = 1, ntva
                            if (abs(w_d_cell(l,i,j,k,jbin)) > w_cap_cell) &
                                w_d_cell(l,i,j,k,jbin) = sign(w_cap_cell, w_d_cell(l,i,j,k,jbin))
                        end do
                    end if
                    ! 2e. The trapped-IR part of the drift, w_t = t_s D_t - W_t with W_t = sum eps t_s D_t,
                    ! moves the flux F_t = rho_d w_t = A zeta + B rho_d, A = -grad(P_trap) t_s and
                    ! B = grad(P_trap) t_s/rho - W_t (zeta = s_IRtrap, the opacity share). Kept apart
                    ! from the rest of the drift w_r = w - w_t, which is upwinded as before; a capped
                    ! drift scales both parts alike.
                    if (do_irtrap) then
                        W_t = 0.0_dp
                        do jbin = 1, ntva
                            W_t = W_t + eps(l,i,j,k,jbin) * t_s_intrinsic(jbin) * D_t_bin(jbin)
                        end do
                        do jbin = 1, ntva
                            w_unc = t_s_intrinsic(jbin) * D_bin(jbin) - sum_eps_ts_D
                            f_cap = 1.0_dp
                            if (w_unc /= 0.0_dp) f_cap = w_d_cell(l,i,j,k,jbin) / w_unc
                            tau_t_cell(l,i,j,k,jbin) = f_cap * t_s_intrinsic(jbin)
                            B_t_cell(l,i,j,k,jbin) = f_cap * (grad_Ptrap_cell * t_s_intrinsic(jbin) &
                                                     / max(rho_mix(l,i,j,k), smallr) - W_t)
                            w_r_cell(l,i,j,k,jbin) = w_d_cell(l,i,j,k,jbin) &
                                                     - f_cap * (t_s_intrinsic(jbin) * D_t_bin(jbin) - W_t)
                        end do
                    end if
                    ! 2d. Drag heating, this direction's part of sum_s f_s . w_s over the phases s
                    ! (the gas and every TVA species), f_s the radiation and trapped-IR force density
                    ! on phase s. The radiation momentum goes to the mixture with the work f . u on
                    ! the barycentre only (cooling_fine); the work on the drift relative to it is
                    ! what the drag turns into gas heat in the terminal regime. The pressure-driven
                    ! part needs no term: -w_g . grad(P_g) is inside the divergence of the enthalpy
                    ! flux H_g w_g. Gravity accelerates every phase alike and does no work here.
                    ! Where the drift is capped the driving force exceeds the drag at the capped drift,
                    ! and only the drag's part is dissipated: each phase's work is scaled by its cap
                    ! factor f = w_capped/w_uncapped, so that the heat is the friction rho |dv|^2/t_s
                    ! the capped drift represents (f = 1, exactly, where nothing is capped).
                    f_cap = 1.0_dp
                    if (sum_eps_ts_D /= 0.0_dp) f_cap = w_g_cell(l,i,j,k) / (-sum_eps_ts_D)
                    share_gas = 1.0_dp
                    do jbin = 1, ntva
                        share_gas = share_gas - s_IRtrap(l,i,j,k,jbin)
                    end do
                    share_gas = max(share_gas, 0.0_dp)
                    q_work = f_cap * (rho_mix(l,i,j,k) * (one - eps_tot(l,i,j,k)) * a_rad_g_cell &
                             - share_gas * grad_Ptrap_cell) * w_g_cell(l,i,j,k)
                    do jbin = 1, ntva
                        w_unc = t_s_intrinsic(jbin) * D_bin(jbin) - sum_eps_ts_D
                        f_cap = 1.0_dp
                        if (w_unc /= 0.0_dp) f_cap = w_d_cell(l,i,j,k,jbin) / w_unc
                        q_work = q_work + f_cap * (rhod_cell(l,i,j,k,jbin) * a_rad_d_cell(jbin) &
                                 - s_IRtrap(l,i,j,k,jbin) * grad_Ptrap_cell) * w_d_cell(l,i,j,k,jbin)
                    end do
                    qdrag(l,i,j,k) = qdrag(l,i,j,k) + q_work
                end if
            end do; end do; end do; end do

            ! The drift of the grid's own cells, for the grain-grain collisions
            if (present(wcell)) then
                do k = 1, min(2, ku2); do j = 1, min(2, ju2); do i = 1, 2; do l = 1, ngrid
                    wcell(l,i,j,k,1:ntva,idim) = w_d_cell(l,i,j,k,1:ntva)
                end do; end do; end do; end do
            end if

            ! ====================================================================
            ! STEP 3: TVD SPATIAL SLOPES 
            ! ====================================================================
            slope_rhod = 0.0_dp
            
            if (slope_type > 0) then
                if (slope_type == 2) then
                    theta = 2.0_dp
                else
                    theta = 1.0_dp
                end if
                
                do k = klo, khi; do j = jlo, jhi; do i = ilo, ihi; do l = 1, ngrid
                    ! --- Dust Density Slopes ---
                    do jbin = 1, ntva
                        ! Rho_d Slope
                        if (idim == 1) then
                            dlft = rhod_cell(l,i,j,k,jbin) - rhod_cell(l,i-1,j,k,jbin) 
                            drgt = rhod_cell(l,i+1,j,k,jbin) - rhod_cell(l,i,j,k,jbin) 
                        else if (idim == 2) then
                            dlft = rhod_cell(l,i,j,k,jbin) - rhod_cell(l,i,j-1,k,jbin)
                            drgt = rhod_cell(l,i,j+1,k,jbin) - rhod_cell(l,i,j,k,jbin)
                        else
                            dlft = rhod_cell(l,i,j,k,jbin) - rhod_cell(l,i,j,k-1,jbin)
                            drgt = rhod_cell(l,i,j,k+1,jbin) - rhod_cell(l,i,j,k,jbin)
                        end if
                        dcen = half * (dlft + drgt)
                        if (slope_type == 6) then
                            slope_rhod(l,i,j,k,jbin) = dcen
                        else
                            if (dlft * drgt <= 0.0_dp) then; slope_rhod(l,i,j,k,jbin) = 0.0_dp
                            else; slope_rhod(l,i,j,k,jbin) = sign(1.0_dp, dcen) * min(theta * min(abs(dlft), abs(drgt)), abs(dcen))
                            end if
                        end if
                    end do
                end do; end do; end do; end do
            end if
            ! Slopes of the opacity shares (as slope_rhod)
            io = merge(1, 0, idim == 1); jo = merge(1, 0, idim == 2); ko = merge(1, 0, idim == 3)
            if (do_irtrap) then
                slope_zeta = 0.0_dp
                if (slope_type > 0) then
                    do k = klo, khi; do j = jlo, jhi; do i = ilo, ihi; do l = 1, ngrid
                        do jbin = 1, ntva
                            slope_zeta(l,i,j,k,jbin) = limited_slope(s_IRtrap(l,i-io,j-jo,k-ko,jbin), &
                                s_IRtrap(l,i,j,k,jbin), s_IRtrap(l,i+io,j+jo,k+ko,jbin), theta,      &
                                slope_type == 6)
                        end do
                    end do; end do; end do; end do
                end if
            end if

            ! ====================================================================
            ! STEP 4: TEMPORAL PREDICTOR
            ! ====================================================================
            do k = klo, khi; do j = jlo, jhi; do i = ilo, ihi; do l = 1, ngrid
                do jbin = 1, ntva
                    ! Advective part only: the compression term rho_d dw/dx would need the drift
                    ! slope, and at the cells next to the stencil edge that slope uses a drift
                    ! whose pressure gradient is one-sided there but centred in the neighbouring
                    ! grid's stencil. The two grids sharing a face would then build different
                    ! fluxes for it, which does not conserve the dust mass (see STEP 5).
                    rhod_pred(l,i,j,k,jbin) = rhod_cell(l,i,j,k,jbin) - 0.5_dp * (dt / dx) * &
                        w_d_cell(l,i,j,k,jbin) * slope_rhod(l,i,j,k,jbin)
                    rhod_pred(l,i,j,k,jbin) = MAX(rhod_pred(l,i,j,k,jbin), 0.0_dp)
                end do
            end do; end do; end do; end do

            ! ====================================================================
            ! STEP 5: INTERFACE RECONSTRUCTION & UPWIND FLUX
            ! ====================================================================
            do k = merge(kf1, klo_f, idim == 3), merge(kf2, khi_f, idim == 3)
            do j = merge(jf1, jlo_f, idim == 2), merge(jf2, jhi_f, idim == 2)
            do i = merge(if1, ilo_f, idim == 1), merge(if2, ihi_f, idim == 1)
                do l = 1, ngrid
                    
                    ! --- A. GAS ENTHALPY FLUX ---
                    if (idim == 1) then
                        wg_state_L = w_g_cell(l,i-1,j,k)
                        wg_state_R = w_g_cell(l,i,j,k)
                    else if (idim == 2) then
                        wg_state_L = w_g_cell(l,i,j-1,k)
                        wg_state_R = w_g_cell(l,i,j,k)
                    else
                        wg_state_L = w_g_cell(l,i,j,k-1)
                        wg_state_R = w_g_cell(l,i,j,k)
                    end if
                    
                    wg_face = 0.5_dp * (wg_state_L + wg_state_R)
                    
                    if (wg_face >= 0.0_dp) then
                        if (idim == 1) then; Pg_upwind = Pg(l,i-1,j,k)
                        else if (idim == 2) then; Pg_upwind = Pg(l,i,j-1,k)
                        else; Pg_upwind = Pg(l,i,j,k-1)
                        end if
                    else
                        Pg_upwind = Pg(l,i,j,k)
                    end if
                    
                    H_gdnv = (gamma / (gamma - 1.0_dp)) * Pg_upwind
                    eflux(l,i,j,k,idim) = wg_face * H_gdnv * (dt / dx)

                    ! --- B. DUST MASS FLUX ---
                    ! The drift stress (momentum) and the drift kinetic-energy flux are O(St^2)
                    ! and left out, as are the drift kinetic energy and its work in the energy
                    ! (Lebreuilly et al. 2019); the drag heating (2d) is O(St).
                    do jbin = 1, ntva
                        if (idim == 1) then
                            rhod_state_L = rhod_pred(l,i-1,j,k,jbin) + half * slope_rhod(l,i-1,j,k,jbin)
                            rhod_state_R = rhod_pred(l,i,j,k,jbin)   - half * slope_rhod(l,i,j,k,jbin)
                            w_state_L    = w_d_cell(l,i-1,j,k,jbin)
                            w_state_R    = w_d_cell(l,i,j,k,jbin)
                        else if (idim == 2) then
                            rhod_state_L = rhod_pred(l,i,j-1,k,jbin) + half * slope_rhod(l,i,j-1,k,jbin)
                            rhod_state_R = rhod_pred(l,i,j,k,jbin)   - half * slope_rhod(l,i,j,k,jbin)
                            w_state_L    = w_d_cell(l,i,j-1,k,jbin)
                            w_state_R    = w_d_cell(l,i,j,k,jbin)
                        else
                            rhod_state_L = rhod_pred(l,i,j,k-1,jbin) + half * slope_rhod(l,i,j,k-1,jbin)
                            rhod_state_R = rhod_pred(l,i,j,k,jbin)   - half * slope_rhod(l,i,j,k,jbin)
                            w_state_L    = w_d_cell(l,i,j,k-1,jbin)
                            w_state_R    = w_d_cell(l,i,j,k,jbin)
                        end if

                        rhod_state_L = MAX(rhod_state_L, zero)
                        rhod_state_R = MAX(rhod_state_R, zero)
                        if (do_irtrap) then
                            ! the drift without its trapped-IR part (5C adds that part's own flux)
                            w_state_L = w_r_cell(l,i-io,j-jo,k-ko,jbin)
                            w_state_R = w_r_cell(l,i,j,k,jbin)
                        end if

                        ! The face drift is the mean of the two cells' drifts, not a reconstruction
                        ! from drift slopes: every quantity a face flux uses is then computed the same
                        ! way by the two grids that share the face (the drift of a cell needs the
                        ! pressure on both sides, one-sided at the stencil edge), so the fluxes match
                        ! and the dust mass is conserved.
                        w_face = half * (w_state_L + w_state_R)

                        if (w_face >= zero) then 
                            flux_mass_bin = w_face * rhod_state_L * (dt / dx)
                        else
                            flux_mass_bin = w_face * rhod_state_R * (dt / dx)
                        end if

                        ! --- C. TRAPPED-IR DUST FLUX ---
                        ! F_t = A zeta + B rho_d (2e). For a single absorber F_t hardly depends on
                        ! rho_d (zeta = 1): its characteristic speed dF_t/drho_d ~ -eps w_t is ~1/eps
                        ! below the drift, so upwinding rho_d on the drift would diffuse the dust
                        ! ~1/eps too much. Instead the share zeta is upwinded on the sign of A (stable:
                        ! dzeta_k/drho_k >= 0, and A has one sign for every species) and rho_d on the
                        ! sign of the small velocity B. A minor absorber, zeta ~ rho_d, is still carried
                        ! at its drift. grad(P_trap) at the face is the face difference.
                        ! A zeta does not vanish with the dust in a draining cell (zeta = 1 for a
                        ! lone absorber), so it is limited to the upwind density times the smaller of
                        ! the drift cap and dx/(2 ndim dt), which keeps rho_d >= 0. In smooth flow
                        ! A zeta / rho_d is the (capped) drift, inside that bound.
                        if (do_irtrap) then
                            G_face = (Ptrap(l,i,j,k) - Ptrap(l,i-io,j-jo,k-ko)) / dx
                            A_face = -G_face * half * (tau_t_cell(l,i-io,j-jo,k-ko,jbin) + tau_t_cell(l,i,j,k,jbin))
                            zeta_L = min(max(s_IRtrap(l,i-io,j-jo,k-ko,jbin) + half * slope_zeta(l,i-io,j-jo,k-ko,jbin), &
                                             0.0_dp), 1.0_dp)
                            zeta_R = min(max(s_IRtrap(l,i,j,k,jbin) - half * slope_zeta(l,i,j,k,jbin), 0.0_dp), 1.0_dp)
                            zeta_up = merge(zeta_L, zeta_R, A_face >= zero)
                            v_lim = dx / (2.0_dp * dble(ndim) * dt)
                            if (tva_wmax_cs > 0.0_dp) v_lim = min(v_lim, tva_wmax_cs &
                                * max(c_s(l,i-io,j-jo,k-ko), c_s(l,i,j,k)))
                            flux_A = A_face * zeta_up
                            flux_A = sign(min(abs(flux_A), v_lim * merge(rhod_state_L, rhod_state_R, A_face >= zero)), &
                                          flux_A)
                            B_face = half * (B_t_cell(l,i-io,j-jo,k-ko,jbin) + B_t_cell(l,i,j,k,jbin))
                            rhod_up_B = merge(rhod_state_L, rhod_state_R, B_face >= zero)
                            flux_mass_bin = flux_mass_bin + (flux_A + B_face * rhod_up_B) * (dt / dx)
                        end if
                        dflux(l,i,j,k,jbin,idim) = flux_mass_bin
                    end do

                end do
            end do; end do; end do

            ! ====================================================================
            ! STEP 6: ROOM FOR THE DUST, AND POSITIVITY. Nothing else keeps eps_tot < 1: the mixture
            ! density is not changed by the drift, so a cell where dust converges can
            ! be given more dust than its mass (negative gas). The net dust inflow
            ! through each of its 2 ndim faces is limited to that share of the room
            ! rho (EPS_ROOM - eps_tot), scaling the species fluxes of the face alike
            ! (conservative; inactive unless eps_tot approaches EPS_ROOM). Likewise the
            ! outflow of each species through a face is at most 1/(2 ndim) of the donor's
            ! content: the drift CFL bounds |w| dt/dx, not the predicted face states, and a
            ! cell could be emptied below zero (inactive where the CFL keeps it positive)
            ! ====================================================================
            io_l = 0; jo_l = 0; ko_l = 0
            if (idim == 1) io_l = 1
            if (idim == 2) jo_l = 1
            if (idim == 3) ko_l = 1
            do k = merge(kf1, klo_f, idim == 3), merge(kf2, khi_f, idim == 3)
            do j = merge(jf1, jlo_f, idim == 2), merge(jf2, jhi_f, idim == 2)
            do i = merge(if1, ilo_f, idim == 1), merge(if2, ihi_f, idim == 1)
                do l = 1, ngrid
                    f_in = sum(dflux(l,i,j,k,1:ntva,idim))
                    if (f_in > 0.0_dp) then
                        room = rho_mix(l,i,j,k) * (EPS_ROOM - eps_tot(l,i,j,k))
                    else
                        room = rho_mix(l,i-io_l,j-jo_l,k-ko_l) * (EPS_ROOM - eps_tot(l,i-io_l,j-jo_l,k-ko_l))
                    end if
                    room = max(room, 0.0_dp) / dble(2*ndim)
                    if (abs(f_in) > room) dflux(l,i,j,k,1:ntva,idim) = dflux(l,i,j,k,1:ntva,idim) * (room / abs(f_in))
                    ! and no face takes more than its share of a species out of the donor (rho_d >= 0)
                    do jbin = 1, ntva
                        if (dflux(l,i,j,k,jbin,idim) > 0.0_dp) then
                            dflux(l,i,j,k,jbin,idim) = min(dflux(l,i,j,k,jbin,idim), &
                                max(rhod_cell(l,i-io_l,j-jo_l,k-ko_l,jbin), 0.0_dp) / dble(2*ndim))
                        else
                            dflux(l,i,j,k,jbin,idim) = max(dflux(l,i,j,k,jbin,idim), &
                                -max(rhod_cell(l,i,j,k,jbin), 0.0_dp) / dble(2*ndim))
                        end if
                    end do
                end do
            end do; end do; end do
        end do
        
    contains
        pure real(dp) function limited_slope(qm, q0, qp, theta_lim, central)
            ! slope of q at a cell from its neighbours, limited as in STEP 3 (MinMod, or
            ! monotonized central with theta_lim = 2); central: the unlimited central slope
            real(dp), intent(in) :: qm, q0, qp, theta_lim
            logical, intent(in) :: central
            real(dp) :: dl, dr, dc
            dl = q0 - qm
            dr = qp - q0
            dc = 0.5_dp * (dl + dr)
            if (central) then
                limited_slope = dc
            else if (dl * dr <= 0.0_dp) then
                limited_slope = 0.0_dp
            else
                limited_slope = sign(1.0_dp, dc) * min(theta_lim * min(abs(dl), abs(dr)), abs(dc))
            end if
        end function limited_slope
    end subroutine calculate_drag_rad_fluxes
#endif

end module dust_dynamics