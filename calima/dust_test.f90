subroutine run_dust_solver_test()
    use amr_parameters, only: dp, z_ave
    use hydro_parameters, only: n_elements, ndust, npah
    use dust_commons
    use dust_interface, only: compute_dust_update
    use constants, only: amu2g, yr2sec
    use dust_init, only: init_dust_depletion_tests
    use amr_commons, only: myid
    use dust_rhs_mod, only: last_dydt_dust_per_proc, last_dydt_pah_per_proc
#ifdef RTZ
    use rtz_module, only: elements
#endif

    implicit none

    real(dp), dimension(:), allocatable :: nElement
    real(dp), dimension(:,:), allocatable :: xelem_ions
    real(dp), dimension(:), allocatable :: rho_dust
    real(dp), dimension(:), allocatable :: rho_pah
    real(dp) :: dt, t_yr
    integer :: iElement, step, unit_log, i, jj
    logical :: step_ok
    external :: clean_stop
    character(len=80) :: log_filename
    integer :: n_active, ip, n_not_ok
    real(dp), allocatable :: nel_save(:), rd_save(:), rp_save(:)
    real(dp) :: t_cpu0, t_cpu1
    logical :: debug_save

    real(dp) :: dummy_dUU

    dummy_dUU = 0.0_dp

    ! Only run on processor 1 to avoid duplicate/interfering outputs and files
    if (myid /= 1) return

    ! Any combination of processes: one alone for the analytic checks, or a pair such as cluster
    ! evaporation + coalescence for a stiff balance
    n_active = count([dust_accretion, dust_sputtering, dust_sublimation, dust_coagulation, dust_shattering, &
                      pah_sputtering, pah_coalescence, pah_freezing, pah_cluster_evaporation, pah_photolysis])

    if (n_active < 1) then
        write(*,*) 'ERROR: at least one dust process (accretion, sputtering, sublimation, coagulation, shattering)'
        write(*,*) 'or PAH process (sputtering, coalescence, freezing, cluster evaporation, photolysis) must be active.'
        call clean_stop()
    end if

    write(*,*) '========================================='
    write(*,*) 'RUNNING CALIMA DUST SOLVER TEST'
    write(*,*) '  test_nH          = ', test_nH
    write(*,*) '  test_Tk          = ', test_Tk
    write(*,*) '  test_ne          = ', test_ne
    write(*,*) '  test_mu          = ', test_mu
    write(*,*) '  test_G0          = ', test_G0
    write(*,*) '  test_sigma       = ', test_sigma, ' cm/s'
    write(*,*) '  test_nsteps      = ', test_nsteps
    write(*,*) '  test_dt          = ', test_dt, ' yr'
    write(*,*) '  dust_solver_type = ', dust_solver_type
    write(*,*) '  dust_accretion   = ', dust_accretion
    write(*,*) '  dust_sputtering  = ', dust_sputtering
    write(*,*) '  dust_sublimation = ', dust_sublimation
    write(*,*) '  dust_coagulation = ', dust_coagulation
    write(*,*) '  dust_shattering  = ', dust_shattering
    write(*,*) '  pah_sputtering   = ', pah_sputtering
    write(*,*) '  pah_coalescence  = ', pah_coalescence
    write(*,*) '  pah_freezing     = ', pah_freezing
    write(*,*) '  pah_cluster_evaporation = ', pah_cluster_evaporation
    write(*,*) '  pah_photolysis   = ', pah_photolysis
    write(*,*) '========================================='

    allocate(nElement(1:n_elements))
    allocate(xelem_ions(1:n_elements, 1:n_elements))
    if (ndust > 0) allocate(rho_dust(1:ndust))
    if (npah > 0) allocate(rho_pah(1:npah))

    nElement = 0.0_dp
    xelem_ions = 0.0_dp
    if (ndust > 0) rho_dust = 0.0_dp
    if (npah > 0) rho_pah = 0.0_dp

    ! Initialise elemental abundances as in rtz_cooling_module.f90
    nElement(1)  = test_nH   
    if (n_elements >= 2)  nElement(2)  = test_nH * 8.51d-02 ! Helium
    if (n_elements >= 6)  nElement(6)  = test_nH * 2.69d-04 * z_ave ! Carbon
    if (n_elements >= 7)  nElement(7)  = test_nH * 6.76d-05 * z_ave ! Nitrogen
    if (n_elements >= 8)  nElement(8)  = test_nH * 4.90d-04 * z_ave ! Oxygen
    if (n_elements >= 10) nElement(10) = test_nH * 8.51d-05 * z_ave ! Neon
    if (n_elements >= 12) nElement(12) = test_nH * 3.98d-05 * z_ave ! Magnesium
    if (n_elements >= 14) nElement(14) = test_nH * 3.24d-05 * z_ave ! Silicon
    if (n_elements >= 16) nElement(16) = test_nH * 1.32d-05 * z_ave ! Sulfur
    if (n_elements >= 26) nElement(26) = test_nH * 3.16d-05 * z_ave ! Iron

    ! Set ionization states to neutral
    xelem_ions = 0.0_dp
    do iElement = 1, n_elements
        xelem_ions(iElement, 1) = 1.0_dp
    end do

    ! Deplete elements and initialize dust and PAH densities
    call init_dust_depletion_tests(nElement, rho_dust, rho_pah)

    ! Set up dust_helper
    call dust_helper%reset()
    dust_helper%local_Tk = test_Tk
    dust_helper%local_nH = test_nH
    dust_helper%local_ne = test_ne
    dust_helper%local_mu = test_mu

    ! Estimate local total mass density
    dust_helper%local_rho = test_nH * (1.4_dp * amu2g)
    dust_helper%local_dx = 1.0d18 ! dummy cell size (e.g. 1 pc)
    dust_helper%local_vol = dust_helper%local_dx**3
    dust_helper%local_Jeans = 4.81973044d19 * sqrt(test_Tk/test_nH)
    dust_helper%local_G0 = test_G0
    dust_helper%local_nCO = 0.0_dp
    dust_helper%G0_background = 0.0_dp
    dust_helper%local_sigma = test_sigma

    ! Copy cross sections
    if (allocated(sigca_dust) .and. ndust > 0) then
        dust_helper%csa_dust = sigca_dust
        dust_helper%css_dust = sigcs_dust
        dust_helper%csr_dust = sigcr_dust
    end if
    if (dust_ratd .and. allocated(sigcrat_dust) .and. ndust > 0) then
        dust_helper%csrat_dust = sigcrat_dust
    end if
    if (allocated(sigca_pah) .and. npah > 0) then
        dust_helper%csa_pah = sigca_pah
        dust_helper%css_pah = sigcs_pah
        dust_helper%csr_pah = sigcr_pah
    end if

    ! Set starting dust densities
    if (ndust > 0) dust_helper%rho_dust = rho_dust
    if (npah > 0) dust_helper%rho_pah = rho_pah

    ! Determine log filename: test_name if set, otherwise the active dust process
    log_filename = 'dust_test.log'
    if (len_trim(test_name) > 0) then
        log_filename = 'dust_'//trim(test_name)//'_test.log'
    else if (dust_accretion) then
        log_filename = 'dust_accretion_test.log'
    else if (dust_sputtering) then
        log_filename = 'dust_sputtering_test.log'
    else if (dust_coagulation) then
        log_filename = 'dust_coagulation_test.log'
    else if (dust_shattering) then
        log_filename = 'dust_shattering_test.log'
    end if

    ! Open log file for output
    unit_log = 888
    open(unit=unit_log, file=trim(log_filename), status='replace')

    ! Header for log file
    write(unit_log, '(A)') '# CALIMA DUST SOLVER EVOLUTION TEST'
    write(unit_log, '(A,ES15.7)') '# nH = ', test_nH
    write(unit_log, '(A,ES15.7)') '# Tk = ', test_Tk
    write(unit_log, '(A,ES15.7)') '# ne = ', test_ne
    write(unit_log, '(A,I0)') '# Steps = ', test_nsteps
    write(unit_log, '(A,ES15.7)') '# dt_yr = ', test_dt
    write(unit_log, '(A,I0)') '# ndust = ', ndust
    write(unit_log, '(A,I0)') '# npah = ', npah
    write(unit_log, '(A,L1)') '# dust_accretion = ', dust_accretion
    write(unit_log, '(A,L1)') '# dust_sputtering = ', dust_sputtering
    write(unit_log, '(A,L1)') '# dust_coagulation = ', dust_coagulation
    write(unit_log, '(A,L1)') '# dust_shattering = ', dust_shattering
    write(unit_log, '(A,ES15.7)') '# local_mu = ', dust_helper%local_mu
    write(unit_log, '(A,A)') '# dust_tables_dir = ', trim(dust_tables_dir)
    write(unit_log, '(A,I0)') '# dust_solver_type = ', dust_solver_type
    write(unit_log, '(A,L1)') '# solver_substepped = ', solver_substepped
    write(unit_log, '(A,ES15.7)') '# errmax = ', errmax
    write(unit_log, '(A,ES15.7)') '# G0 = ', test_G0
    write(unit_log, '(A,ES15.7)') '# sigma = ', test_sigma
    write(unit_log, '(A,L1)') '# dust_sublimation = ', dust_sublimation
    write(unit_log, '(A,L1)') '# pah_sputtering = ', pah_sputtering
    write(unit_log, '(A,L1)') '# pah_coalescence = ', pah_coalescence
    write(unit_log, '(A,L1)') '# pah_freezing = ', pah_freezing
    write(unit_log, '(A,L1)') '# pah_cluster_evaporation = ', pah_cluster_evaporation
    write(unit_log, '(A,L1)') '# pah_photolysis = ', pah_photolysis
    do i = 1, npah
        write(unit_log, '(A,I0,A,ES15.7,A,ES15.7,A,I0,A,L1)') '# PAH ', i, ' mpah = ', pahbins_props(i)%mpah, &
            ' apah_cm = ', pahbins_props(i)%apah_cm, ' nc = ', pahbins_props(i)%nc, ' is_cluster = ', pahbins_props(i)%is_cluster
    end do
    do i = 1, n_elements
#ifdef RTZ
        write(unit_log, '(A,I0,A,I0,A,ES15.7E3)') '# GasElement ', i, ' atomic_number = ', elements(i)%atomic_number, ' mass_g = ', elements(i)%atomic_mass_g
#else
        write(unit_log, '(A,I0,A,I0,A,ES15.7E3)') '# GasElement ', i, ' atomic_number = ', i, ' mass_g = ', el_atomic_masses_g(i)
#endif
    end do
    do i = 1, ndust
        write(unit_log, '(A,I0,A,ES15.7,A,ES15.7)') '# Bin ', i, ' k0_acc = ', dustbins_props(i)%k0_acc, ' nhmax_acc = ', dustbins_props(i)%nhmax_acc
        write(unit_log, '(A,I0,A,ES15.7,A,ES15.7,A,ES15.7,A,ES15.7,A,ES15.7,A,ES15.7,A,I0)') &
            '# Bin ', i, ' asize = ', dustbins_props(i)%asize, &
            ' sgrain = ', dustbins_props(i)%sgrain, &
            ' mgrain = ', dustbins_props(i)%mgrain, &
            ' amin = ', dustbins_props(i)%amin, &
            ' amax = ', dustbins_props(i)%amax, &
            ' surf_energy = ', dustbins_props(i)%surf_energy, &
            ' interact_group = ', dustbins_props(i)%interact_group
        write(unit_log, '(A,I0,A,ES15.7,A,ES15.7,A,ES15.7)') &
            '# Bin ', i, ' tensile_strength = ', dustbins_props(i)%tensile_strength, &
            ' Youngs_modulus = ', dustbins_props(i)%Youngs_modulus, &
            ' Poisson_ratio = ', dustbins_props(i)%Poisson_ratio
        write(unit_log, '(A,I0,A,I0)') '# Bin ', i, ' nelements = ', dustbins_props(i)%nelements
        do jj = 1, dustbins_props(i)%nelements
            write(unit_log, '(A,I0,A,I0,A,I0,A,ES15.7,A,ES15.7)') &
                '# Bin ', i, ' element ', jj, ' index = ', dustbins_props(i)%el_index(jj), &
                ' mfraction = ', dustbins_props(i)%el_mfractions(jj), &
                ' mass_g = ', dustbins_props(i)%el_atomic_masses_g(jj)
        end do
    end do

    ! Rates of every process at the initial state, for the analytic checks: one step of 1e-12 dt with
    ! dust_debug on fills last_dydt_*_per_proc from the RHS at (to 1e-12) the initial state, which is then
    ! restored. One accepted substep leaves the solver's saved step at its 'none' value, so the run below
    ! starts as it would without this call. Species 1..npah are the PAH bins, npah+1..npah+ndust the dust bins.
    nel_save = nElement
    if (ndust > 0) rd_save = dust_helper%rho_dust
    if (npah > 0) rp_save = dust_helper%rho_pah
    debug_save = dust_debug
    dust_debug = .true.
    call compute_dust_update(dust_helper, nElement, xelem_ions, 1.0d-12 * test_dt * yr2sec, step_ok=step_ok, dUU=dummy_dUU)
    if (allocated(last_dydt_dust_per_proc)) then
        do ip = 1, ndust_processes
            do i = 1, ndust + npah
                if (any(last_dydt_dust_per_proc(i, ip, :) /= 0.0_dp)) &
                    write(unit_log, '(A,A,A,I0,2(A,ES23.15E3))') '# Rate dust ', trim(dust_processes_list(ip)%name), &
                        ' species ', i, ' gain = ', last_dydt_dust_per_proc(i, ip, 1), ' loss = ', last_dydt_dust_per_proc(i, ip, 2)
            end do
        end do
    end if
    if (allocated(last_dydt_pah_per_proc)) then
        do ip = 1, npah_processes
            do i = 1, ndust + npah
                if (any(last_dydt_pah_per_proc(i, ip, :) /= 0.0_dp)) &
                    write(unit_log, '(A,A,A,I0,2(A,ES23.15E3))') '# Rate pah ', trim(pah_processes_list(ip)%name), &
                        ' species ', i, ' gain = ', last_dydt_pah_per_proc(i, ip, 1), ' loss = ', last_dydt_pah_per_proc(i, ip, 2)
            end do
        end do
    end if
    nElement = nel_save
    if (ndust > 0) dust_helper%rho_dust = rd_save
    if (npah > 0) dust_helper%rho_pah = rp_save
    dust_debug = debug_save
    if (.not. dust_debug) then
        if (allocated(last_dydt_dust_per_proc)) deallocate(last_dydt_dust_per_proc)
        if (allocated(last_dydt_pah_per_proc)) deallocate(last_dydt_pah_per_proc)
    end if
    ode_naccepted = 0
    ode_nrejected = 0
    ode_nreduced = 0

    write(unit_log, '(A)', advance='no') '# Time(yr)  ne(cm-3)'
    do i = 1, n_elements
        write(unit_log, '(A,I0,A)', advance='no') '  Gas_El_', i, '(cm-3)'
    end do
    do i = 1, ndust
        write(unit_log, '(A,I0,A)', advance='no') '  Dust_Bin_', i, '(g/cm3)'
    end do
    do i = 1, npah
        write(unit_log, '(A,I0,A)', advance='no') '  PAH_Bin_', i, '(g/cm3)'
    end do
    write(unit_log, *) ''

    ! Write initial state (t = 0). The rows carry 17 digits: tests/calima_checks/dust_onecell checks mass conservation to round-off
    write(unit_log, '(ES24.16E3,ES24.16E3)', advance='no') 0.0_dp, dust_helper%local_ne
    do i = 1, n_elements
        write(unit_log, '(A,ES24.16E3)', advance='no') ' ', nElement(i)
    end do
    do i = 1, ndust
        write(unit_log, '(A,ES24.16E3)', advance='no') ' ', dust_helper%rho_dust(i)
    end do
    do i = 1, npah
        write(unit_log, '(A,ES24.16E3)', advance='no') ' ', dust_helper%rho_pah(i)
    end do
    write(unit_log, *) ''

    ! Step size in seconds
    dt = test_dt * yr2sec
    t_yr = 0.0_dp
    n_not_ok = 0
#ifdef RT
    ! The PAH charges of the two routines that share its rate model, on the same fields (tests/calima_checks/
    ! dust_onecell): they must agree to round-off. Before fix/calima-harley-review the PEH one took the PAH size in
    ! microns for the ionisation potentials (both 3.9 eV) and the charge-only one in cm.
    if (npah > 0) call pah_charge_consistency(unit_log)
#endif

    call cpu_time(t_cpu0)

    do step = 1, test_nsteps
        dust_helper%local_ne = test_ne

        ! Call the dust solver interface
        call compute_dust_update(dust_helper, nElement, xelem_ions, dt, step_ok=step_ok, dUU=dummy_dUU)
        
        t_yr = t_yr + test_dt

        ! Print to log file
        write(unit_log, '(ES24.16E3,ES24.16E3)', advance='no') t_yr, dust_helper%local_ne
        do i = 1, n_elements
            write(unit_log, '(A,ES24.16E3)', advance='no') ' ', nElement(i)
        end do
        do i = 1, ndust
            write(unit_log, '(A,ES24.16E3)', advance='no') ' ', dust_helper%rho_dust(i)
        end do
        do i = 1, npah
            write(unit_log, '(A,ES24.16E3)', advance='no') ' ', dust_helper%rho_pah(i)
        end do
        write(unit_log, *) ''

        if (.not. step_ok) then
            write(*,*) 'WARNING: step_ok = .false. at step ', step
            n_not_ok = n_not_ok + 1
        end if
    end do

    ! Cost and failures of the run (the ODE substep counts need dust_log = .true.)
    call cpu_time(t_cpu1)
    write(unit_log, '(A,ES15.7)') '# cpu_s = ', t_cpu1 - t_cpu0
    write(unit_log, '(A,I0)') '# steps_not_ok = ', n_not_ok
    if (dust_log) write(unit_log, '(A,I0,A,I0,A,I0)') '# ode_accepted = ', ode_naccepted, &
        ' rejected = ', ode_nrejected, ' reduced = ', ode_nreduced

    close(unit_log)
    write(*,*) 'CALIMA DUST SOLVER TEST COMPLETE. Log written to ', trim(log_filename)
    write(*,*) 'Stopping run now.'
    call clean_stop()

#ifdef RT
contains

    subroutine pah_charge_consistency(unit)
        ! '# PAHCHG' lines in the log: for each PAH bin and each field (N photons cm^-3 in each of 6 groups between 2
        ! and 12.5 eV), n_e and T, the charge distribution of compute_pah_charge_equilibrium ('chg') and of
        ! compute_pah_peh_equilibrium ('peh'), and the latter's photo-electron share of the absorbed power.
        ! The driver runs in CALIMA's initialisation, before RT reads its groups and sets the cross-sections: the
        ! groups here are its own, with sigma c = 1e-17 cm^2 per C atom (x 0.01 below 6 eV) for both charges. Both
        ! routines get the same inputs, which is all the comparison needs.
        use constants, only: eV2erg
        use pah_photoelectric_heating, only: compute_pah_charge_equilibrium, compute_pah_peh_equilibrium
        integer, intent(in) :: unit
        integer, parameter :: ng = 6
        real(dp), parameter :: E(ng) = [2d0, 4d0, 6.5d0, 8.5d0, 10.5d0, 12.5d0]
        real(dp), parameter :: Nlist(3) = [1d-3, 1d-1, 1d1], nelist(2) = [1d-4, 1d-1], Tlist(2) = [1d2, 8d3]
        real(dp) :: Np(ng), Erad(ng), Pabs(ng), Pinj, Prad, Prec, csn(ng)
        real(dp), allocatable :: f_chg(:), f_peh(:)
        integer :: ii, a, b, c, ns
        character(len=96) :: fmt
        do ii = 1, npah
            ns = pahbins_props(ii)%ncharge_states
            csn = 1d-17 * pahbins_props(ii)%nc * 2.99792458d10
            where (E < 6d0) csn = 1d-2 * csn
            allocate(f_chg(ns), f_peh(ns))
            write(fmt, '(A,I0,A,I0,A)') '(A,I0,3(A,ES10.3),A,', ns, 'ES24.16,A,', ns, 'ES24.16,A,ES12.4)'
            do a = 1, size(Nlist)
                Np = Nlist(a)
                Erad = Np * E * eV2erg
                do b = 1, size(nelist)
                    do c = 1, size(Tlist)
                        f_chg = 0d0 ; f_peh = 0d0 ; Pabs = 0d0 ; Pinj = 0d0 ; Prad = 0d0 ; Prec = 0d0
                        call compute_pah_charge_equilibrium(ii, csn, csn, csn, csn, ng, Np, E, 3d7, &
                             Tlist(c), nelist(b), f_chg)
                        call compute_pah_peh_equilibrium(ii, csn, csn, csn, csn, ng, Np, E, Erad, 3d7, &
                             Tlist(c), nelist(b), f_peh, Pabs, Pinj, Prad, Prec)
                        write(unit, fmt) '# PAHCHG bin ', ii, ' N ', Nlist(a), ' ne ', nelist(b), ' T ', Tlist(c), &
                             ' chg ', f_chg, ' peh ', f_peh, ' Pinj/Pabs ', Pinj / max(sum(Pabs), tiny(1d0))
                    end do
                end do
            end do
            deallocate(f_chg, f_peh)
        end do
    end subroutine pah_charge_consistency
#endif

end subroutine run_dust_solver_test
