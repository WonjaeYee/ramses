! Dust photophysics module for Dusty-PRISM
! For details, see Rodriguez Montero et al. (2025)
! By: Curro Rodriguez Montero (Original: 27 May 2025)

module dust_optics
    use hydro_parameters, only:ndust,ndchemtype,npah
    use constants
    use dust_commons
    use dust_utils

    contains
    subroutine init_dust_efficiency_tables(nGroups)
        ! Read dust and PAH optical properties from header-rich text files.
        ! Data lines are parsed after skipping blank/comment lines.
        !-------------------------------------------------------------------------
        use amr_commons,only:myid
        implicit none
        integer, intent(in) :: nGroups

        logical :: ok_dust,ok_pah
        logical :: ok_dust_all,ok_pah_all
        integer :: nwav
        integer :: i,j,k,isize,ios
        character(len=7) :: i_str
        character(len=20) :: dustlabel
        character(len=256),dimension(1:max(ndust_opt,1)) :: fDust
        character(len=256),dimension(1:npah ) :: fPAH
        character(len=512) :: line
        real(dp) :: wav_ref
        real(dp) :: wav_read,cabs_read,csca_read,crp_read
        real(dp) :: cs_to_grain   ! factor from the table's cross-sections to cm^2 per grain
        logical  :: per_gram
        real(dp) :: wav_neu,cabs_neu,csca_neu,crp_neu
        real(dp) :: wav_ion,cabs_ion,csca_ion,crp_ion

        ! Check first that all files are in the expected place.
        ok_dust_all = .true.
        ok_pah_all = .true.
        ! the optical bins (ndust_opt, dust_commons): the dust bins (NGSD=0), or each dust bin's 5 PL2M pseudo-bins
        ! (NGSD=1, RAMSES process 5: gsd_optics_DustBin_NN_Pk.txt in gsd_tables_dir, pyCALIMA gsd.export_ramses)
        do i=1,ndust_opt
#if NGSD > 0
            write(i_str, '(I2.2,A,I1)') opt_bin(i), '_P', opt_k(i)
            write(fDust(i),'(a,a,a,a)')trim(gsd_tables_dir),'gsd_optics_DustBin_',trim(i_str),'.txt'
#else
            write(i_str, '(I2.2)') i
            write(fDust(i),'(a,a,a,a)')trim(dust_tables_dir),'averaged_cross_section_DustBin_',trim(i_str),'.txt'
#endif
            inquire(file=fDust(i),exist=ok_dust)
            ok_dust_all = ok_dust_all .and. ok_dust
        end do
        if (.not. ok_dust_all) then
            if(myid.eq.1) then
                write(*,*)'ERROR in READ CROSS SECTION TABLES'
                do i = 1,ndust_opt
                    write(*,*)fDust(i)
                end do
                write(*,*)'Cannot access dust directory ',TRIM(dust_tables_dir)
                write(*,*)'Directory '//TRIM(dust_tables_dir)//' not found'
                write(*,*)'You need to set this correctly for' // &
                         ' dust_tables_dir in the namelist.'
            endif
            call clean_stop
        end if

        if (npah > 0) then
            do i=1,npah
                write(i_str, '(I2.2)') i
                write(fPAH(i),'(a,a,a,a)')trim(dust_tables_dir),'averaged_cross_section_PAHBin_',trim(i_str),'.txt'
                inquire(file=fPAH(i),exist=ok_pah)
                ok_pah_all = ok_pah_all .and. ok_pah
            end do
            if (.not. ok_pah_all) then
                if(myid.eq.1) then
                    write(*,*)'ERROR in READ CROSS SECTION TABLES'
                    do i = 1,npah
                        write(*,*)fPAH(i)
                    end do
                    write(*,*)'Cannot access dust directory ',TRIM(dust_tables_dir)
                    write(*,*)'Directory '//TRIM(dust_tables_dir)//' not found'
                    write(*,*)'You need to set this correctly for' // &
                             ' dust_tables_dir in the namelist.'
                end if
                call clean_stop
            end if
        end if

        ! Read dust optical properties (per optical bin; the per-gram tables to cm^2 per grain of its dust bin)
        do i = 1, ndust_opt
            write(dustlabel, '(A,I2.2)') 'DustBin_', i
            open(unit=20,file=fDust(i),status='old',form='formatted',action='read',iostat=ios)
            if (ios /= 0) then
                if (myid.eq.1) then
                    write(*,*) 'ERROR in READ CROSS SECTION TABLES'
                    write(*,*) 'Could not open file: ', trim(fDust(i))
                end if
                call clean_stop
            end if

            ! Units of the cross-sections, from the header: cm^2 per gram of dust (the pyCALIMA
            ! convention, "C_abs[cm^2/g_dust]"); older tables give cm^2 per grain ("C_abs[cm^2]").
            ! Internally CALIMA keeps cm^2 per grain (rates use rho_dust/mgrain), so per-gram tables
            ! are multiplied by the grain mass of the bin.
            call dust_table_units_per_gram(20, fDust(i), per_gram)
            cs_to_grain = 1d0
            if (per_gram) cs_to_grain = dustbins_props(opt_bin(i))%mgrain

            call read_next_data_line(20,line,ios)
            if (ios /= 0) then
                if (myid.eq.1) write(*,*) 'ERROR reading NWAV in file ', trim(fDust(i))
                call clean_stop
            end if
            read(line,*,iostat=ios) nwav
            if (ios /= 0) then
                if (myid.eq.1) write(*,*) 'ERROR parsing NWAV in file ', trim(fDust(i))
                call clean_stop
            end if

            if (allocated(dustopt_props(i)%cs_abs_tab%npts)) deallocate(dustopt_props(i)%cs_abs_tab%npts)
            allocate(dustopt_props(i)%cs_abs_tab%npts(1:1))
            dustopt_props(i)%cs_abs_tab%name = 'dust_crosssections_abs_'//trim(dustlabel)
            dustopt_props(i)%cs_abs_tab%ndim = 1
            dustopt_props(i)%cs_abs_tab%npts(1) = nwav
            if (allocated(dustopt_props(i)%cs_abs_tab%tab1d)) deallocate(dustopt_props(i)%cs_abs_tab%tab1d)
            allocate(dustopt_props(i)%cs_abs_tab%tab1d(1:nwav,1:2))

            if (allocated(dustopt_props(i)%cs_scat_tab%npts)) deallocate(dustopt_props(i)%cs_scat_tab%npts)
            allocate(dustopt_props(i)%cs_scat_tab%npts(1:1))
            dustopt_props(i)%cs_scat_tab%name = 'dust_crosssections_scat_'//trim(dustlabel)
            dustopt_props(i)%cs_scat_tab%ndim = 1
            dustopt_props(i)%cs_scat_tab%npts(1) = nwav
            if (allocated(dustopt_props(i)%cs_scat_tab%tab1d)) deallocate(dustopt_props(i)%cs_scat_tab%tab1d)
            allocate(dustopt_props(i)%cs_scat_tab%tab1d(1:nwav,1:2))

            if (allocated(dustopt_props(i)%cs_ext_tab%npts)) deallocate(dustopt_props(i)%cs_ext_tab%npts)
            allocate(dustopt_props(i)%cs_ext_tab%npts(1:1))
            dustopt_props(i)%cs_ext_tab%name = 'dust_crosssections_ext_'//trim(dustlabel)
            dustopt_props(i)%cs_ext_tab%ndim = 1
            dustopt_props(i)%cs_ext_tab%npts(1) = nwav
            if (allocated(dustopt_props(i)%cs_ext_tab%tab1d)) deallocate(dustopt_props(i)%cs_ext_tab%tab1d)
            allocate(dustopt_props(i)%cs_ext_tab%tab1d(1:nwav,1:2))

            ! ISRF-averaged cross sections: C_abs_ISRF C_sca_ISRF C_rp_ISRF.
            call read_next_data_line(20,line,ios)
            if (ios /= 0) then
                if (myid.eq.1) write(*,*) 'ERROR reading ISRF averages in file ', trim(fDust(i))
                call clean_stop
            end if
            read(line,*,iostat=ios) dustopt_props(i)%Pabs_isrf, dustopt_props(i)%Psc_isrf, dustopt_props(i)%Prp_isrf
            if (ios /= 0) then
                if (myid.eq.1) write(*,*) 'ERROR parsing ISRF averages in file ', trim(fDust(i))
                call clean_stop
            end if

            dustopt_props(i)%Pabs_isrf = dustopt_props(i)%Pabs_isrf * cs_to_grain * c_cgs * u_Mathis1983
            dustopt_props(i)%Psc_isrf  = dustopt_props(i)%Psc_isrf  * cs_to_grain * c_cgs * u_Mathis1983
            dustopt_props(i)%Prp_isrf  = dustopt_props(i)%Prp_isrf  * cs_to_grain * c_cgs * u_Mathis1983

            do k = 1, nwav
                call read_next_data_line(20,line,ios)
                if (ios /= 0) then
                    if (myid.eq.1) write(*,*) 'ERROR reading wavelength row ', k, ' in file ', trim(fDust(i))
                    call clean_stop
                end if
                read(line,*,iostat=ios) wav_read, cabs_read, csca_read, crp_read
                if (ios /= 0) then
                    if (myid.eq.1) write(*,*) 'ERROR parsing wavelength row ', k, ' in file ', trim(fDust(i))
                    call clean_stop
                end if
                dustopt_props(i)%cs_abs_tab%tab1d(k,1) = log10(wav_read)
                dustopt_props(i)%cs_scat_tab%tab1d(k,1) = log10(wav_read)
                dustopt_props(i)%cs_ext_tab%tab1d(k,1) = log10(wav_read)

                dustopt_props(i)%cs_abs_tab%tab1d(k,2) = log10(cabs_read * cs_to_grain)
                dustopt_props(i)%cs_scat_tab%tab1d(k,2) = log10(csca_read * cs_to_grain)
                dustopt_props(i)%cs_ext_tab%tab1d(k,2) = log10(crp_read * cs_to_grain)
            end do
            close(20)
            call dustopt_props(i)%cs_abs_tab%init()
            call dustopt_props(i)%cs_scat_tab%init()
            call dustopt_props(i)%cs_ext_tab%init()
        end do

        if (ndust>0) then
            allocate(group_csa_dust(1:ndust_opt,1:nGroups),&
                     group_css_dust(1:ndust_opt,1:nGroups),&
                     group_csr_dust(1:ndust_opt,1:nGroups))
            
            if (dust_pe_heating) then
                allocate(att_len_dust(1:ndust,1:nGroups))
                att_len_dust     = 0.d0
            end if

            if (dust_ratd) then
                allocate(group_csrat_dust(1:ndust,1:nGroups))
                group_csrat_dust = 0.d0
            end if

            allocate(sigca_dust(1:ndust_opt,1:nGroups),&
                     sigcs_dust(1:ndust_opt,1:nGroups),&
                     sigcr_dust(1:ndust_opt,1:nGroups))

            if (dust_ratd) then
                allocate(sigcrat_dust(1:ndust,1:nGroups))
                sigcrat_dust     = 0.d0
            end if
        end if

        if (npah > 0) then
            do isize=1,npah
                open(unit=12,file=fPAH(isize),status='old',form='formatted',action='read',iostat=ios)
                if (ios /= 0) then
                    if (myid.eq.1) then
                        write(*,*) 'ERROR in READ CROSS SECTION TABLES'
                        write(*,*) 'Could not open file: ', trim(fPAH(isize))
                    end if
                    call clean_stop
                end if

                call read_next_data_line(12,line,ios)
                if (ios /= 0) then
                    if (myid.eq.1) write(*,*) 'ERROR reading NWAV in file ', trim(fPAH(isize))
                    call clean_stop
                end if
                read(line,*,iostat=ios) nwav
                if (ios /= 0) then
                    if (myid.eq.1) write(*,*) 'ERROR parsing NWAV in file ', trim(fPAH(isize))
                    call clean_stop
                end if

                ! Allocate for neutral PAHs
                if (allocated(pahbins_props(isize)%cs_abs_tab_n%npts)) deallocate(pahbins_props(isize)%cs_abs_tab_n%npts)
                allocate(pahbins_props(isize)%cs_abs_tab_n%npts(1:1))
                pahbins_props(isize)%cs_abs_tab_n%name = 'pah_neutral_crosssections_abs_'//trim(fPAH(isize))
                pahbins_props(isize)%cs_abs_tab_n%ndim = 1
                pahbins_props(isize)%cs_abs_tab_n%npts(1) = nwav
                if (allocated(pahbins_props(isize)%cs_abs_tab_n%tab1d)) deallocate(pahbins_props(isize)%cs_abs_tab_n%tab1d)
                allocate(pahbins_props(isize)%cs_abs_tab_n%tab1d(1:nwav,1:2))

                if (allocated(pahbins_props(isize)%cs_scat_tab_n%npts)) deallocate(pahbins_props(isize)%cs_scat_tab_n%npts)
                allocate(pahbins_props(isize)%cs_scat_tab_n%npts(1:1))
                pahbins_props(isize)%cs_scat_tab_n%name = 'pah_neutral_crosssections_scat_'//trim(fPAH(isize))
                pahbins_props(isize)%cs_scat_tab_n%ndim = 1
                pahbins_props(isize)%cs_scat_tab_n%npts(1) = nwav
                if (allocated(pahbins_props(isize)%cs_scat_tab_n%tab1d)) deallocate(pahbins_props(isize)%cs_scat_tab_n%tab1d)
                allocate(pahbins_props(isize)%cs_scat_tab_n%tab1d(1:nwav,1:2))

                if (allocated(pahbins_props(isize)%cs_ext_tab_n%npts)) deallocate(pahbins_props(isize)%cs_ext_tab_n%npts)
                allocate(pahbins_props(isize)%cs_ext_tab_n%npts(1:1))
                pahbins_props(isize)%cs_ext_tab_n%name = 'pah_neutral_crosssections_ext_'//trim(fPAH(isize))
                pahbins_props(isize)%cs_ext_tab_n%ndim = 1
                pahbins_props(isize)%cs_ext_tab_n%npts(1) = nwav
                if (allocated(pahbins_props(isize)%cs_ext_tab_n%tab1d)) deallocate(pahbins_props(isize)%cs_ext_tab_n%tab1d)
                allocate(pahbins_props(isize)%cs_ext_tab_n%tab1d(1:nwav,1:2))

                ! Allocate for ionised PAHs
                if (allocated(pahbins_props(isize)%cs_abs_tab_i%npts)) deallocate(pahbins_props(isize)%cs_abs_tab_i%npts)
                allocate(pahbins_props(isize)%cs_abs_tab_i%npts(1:1))
                pahbins_props(isize)%cs_abs_tab_i%name = 'pah_ionised_crosssections_abs_'//trim(fPAH(isize))
                pahbins_props(isize)%cs_abs_tab_i%ndim = 1
                pahbins_props(isize)%cs_abs_tab_i%npts(1) = nwav
                if (allocated(pahbins_props(isize)%cs_abs_tab_i%tab1d)) deallocate(pahbins_props(isize)%cs_abs_tab_i%tab1d)
                allocate(pahbins_props(isize)%cs_abs_tab_i%tab1d(1:nwav,1:2))

                if (allocated(pahbins_props(isize)%cs_scat_tab_i%npts)) deallocate(pahbins_props(isize)%cs_scat_tab_i%npts)
                allocate(pahbins_props(isize)%cs_scat_tab_i%npts(1:1))
                pahbins_props(isize)%cs_scat_tab_i%name = 'pah_ionised_crosssections_scat_'//trim(fPAH(isize))
                pahbins_props(isize)%cs_scat_tab_i%ndim = 1
                pahbins_props(isize)%cs_scat_tab_i%npts(1) = nwav
                if (allocated(pahbins_props(isize)%cs_scat_tab_i%tab1d)) deallocate(pahbins_props(isize)%cs_scat_tab_i%tab1d)
                allocate(pahbins_props(isize)%cs_scat_tab_i%tab1d(1:nwav,1:2))

                if (allocated(pahbins_props(isize)%cs_ext_tab_i%npts)) deallocate(pahbins_props(isize)%cs_ext_tab_i%npts)
                allocate(pahbins_props(isize)%cs_ext_tab_i%npts(1:1))
                pahbins_props(isize)%cs_ext_tab_i%name = 'pah_ionised_crosssections_ext_'//trim(fPAH(isize))
                pahbins_props(isize)%cs_ext_tab_i%ndim = 1
                pahbins_props(isize)%cs_ext_tab_i%npts(1) = nwav
                if (allocated(pahbins_props(isize)%cs_ext_tab_i%tab1d)) deallocate(pahbins_props(isize)%cs_ext_tab_i%tab1d)
                allocate(pahbins_props(isize)%cs_ext_tab_i%tab1d(1:nwav,1:2))

                ! Read neutral ISRF averages and store in PAHBin (index 1).
                call read_next_data_line(12,line,ios)
                if (ios /= 0) then
                    if (myid.eq.1) write(*,*) 'ERROR reading neutral ISRF averages in file ', trim(fPAH(isize))
                    call clean_stop
                end if
                read(line,*,iostat=ios) cabs_neu, csca_neu, crp_neu
                if (ios /= 0) then
                    if (myid.eq.1) write(*,*) 'ERROR parsing neutral ISRF averages in file ', trim(fPAH(isize))
                    call clean_stop
                end if
                pahbins_props(isize)%Pabs_isrf(1) = cabs_neu * pi * pahbins_props(isize)%apah_cm**2d0 * c_cgs * u_Mathis1983
                pahbins_props(isize)%Psc_isrf(1) = csca_neu * pi * pahbins_props(isize)%apah_cm**2d0 * c_cgs * u_Mathis1983
                pahbins_props(isize)%Prp_isrf(1) = crp_neu * pi * pahbins_props(isize)%apah_cm**2d0 * c_cgs * u_Mathis1983

                ! Read ionised ISRF averages and store in PAHBin (index 2).
                call read_next_data_line(12,line,ios)
                if (ios /= 0) then
                    if (myid.eq.1) write(*,*) 'ERROR reading ionised ISRF averages in file ', trim(fPAH(isize))
                    call clean_stop
                end if
                read(line,*,iostat=ios) cabs_ion, csca_ion, crp_ion
                if (ios /= 0) then
                    if (myid.eq.1) write(*,*) 'ERROR parsing ionised ISRF averages in file ', trim(fPAH(isize))
                    call clean_stop
                end if
                pahbins_props(isize)%Pabs_isrf(2) = cabs_ion * pi * pahbins_props(isize)%apah_cm**2d0 * c_cgs * u_Mathis1983
                pahbins_props(isize)%Psc_isrf(2) = csca_ion * pi * pahbins_props(isize)%apah_cm**2d0 * c_cgs * u_Mathis1983
                pahbins_props(isize)%Prp_isrf(2) = crp_ion * pi * pahbins_props(isize)%apah_cm**2d0 * c_cgs * u_Mathis1983

                do j = 1, nwav
                    call read_next_data_line(12,line,ios)
                    if (ios /= 0) then
                        if (myid.eq.1) write(*,*) 'ERROR reading wavelength row ', j, ' in file ', trim(fPAH(isize))
                        call clean_stop
                    end if
                    call replace_pipe_with_space(line)
                    read(line,*,iostat=ios) wav_neu, cabs_neu, csca_neu, crp_neu, &
                                            wav_ion, cabs_ion, csca_ion, crp_ion
                    if (ios /= 0) then
                        if (myid.eq.1) write(*,*) 'ERROR parsing wavelength row ', j, ' in file ', trim(fPAH(isize))
                        call clean_stop
                    end if

                    wav_ref = wav_neu
                    if (abs(wav_ion-wav_ref) > 1d-10 * max(abs(wav_ref),1d0)) then
                        if (myid.eq.1) then
                            write(*,*) 'ERROR in READ CROSS SECTION TABLES'
                            write(*,*) 'PAH neutral/ion wavelength mismatch for bin ', isize
                        end if
                        call clean_stop
                    end if

                    pahbins_props(isize)%cs_abs_tab_n%tab1d(j,1) = log10(wav_neu)
                    pahbins_props(isize)%cs_scat_tab_n%tab1d(j,1) = log10(wav_neu)
                    pahbins_props(isize)%cs_ext_tab_n%tab1d(j,1) = log10(wav_neu)

                    pahbins_props(isize)%cs_abs_tab_n%tab1d(j,2) = log10(cabs_neu)
                    pahbins_props(isize)%cs_scat_tab_n%tab1d(j,2) = log10(csca_neu)
                    pahbins_props(isize)%cs_ext_tab_n%tab1d(j,2) = log10(crp_neu)

                    pahbins_props(isize)%cs_abs_tab_i%tab1d(j,1) = log10(wav_ion)
                    pahbins_props(isize)%cs_scat_tab_i%tab1d(j,1) = log10(wav_ion)
                    pahbins_props(isize)%cs_ext_tab_i%tab1d(j,1) = log10(wav_ion)

                    pahbins_props(isize)%cs_abs_tab_i%tab1d(j,2) = log10(cabs_ion)
                    pahbins_props(isize)%cs_scat_tab_i%tab1d(j,2) = log10(csca_ion)
                    pahbins_props(isize)%cs_ext_tab_i%tab1d(j,2) = log10(crp_ion)
                end do
                close(12)

                call pahbins_props(isize)%cs_abs_tab_n%init()
                call pahbins_props(isize)%cs_scat_tab_n%init()
                call pahbins_props(isize)%cs_ext_tab_n%init()

                call pahbins_props(isize)%cs_abs_tab_i%init()
                call pahbins_props(isize)%cs_scat_tab_i%init()
                call pahbins_props(isize)%cs_ext_tab_i%init()

            end do
        end if

        if (npah>0) then
            allocate(group_csa_pah(1:2*npah,1:nGroups),&
                     group_css_pah(1:2*npah,1:nGroups),&
                     group_csr_pah(1:2*npah,1:nGroups))
            allocate(sigca_pah(1:2*npah,1:nGroups),&
                     sigcs_pah(1:2*npah,1:nGroups),&
                     sigcr_pah(1:2*npah,1:nGroups))
        end if

    end subroutine init_dust_efficiency_tables

    subroutine dust_table_units_per_gram(iunit, fname, per_gram)
        ! Units of a grain cross-section table, from its "# Columns:" header line: .true. for cm^2
        ! per gram of dust ("[cm^2/g_dust]"), .false. for cm^2 per grain ("[cm^2]", older tables).
        ! Anything else stops the run. Leaves the file rewound.
        use amr_commons, only: myid
        implicit none
        integer, intent(in) :: iunit
        character(len=*), intent(in) :: fname
        logical, intent(out) :: per_gram
        character(len=512) :: hline
        integer :: ios
        logical :: found
        found = .false.; per_gram = .false.
        do
            read(iunit,'(A)',iostat=ios) hline
            if (ios /= 0) exit
            hline = adjustl(hline)
            if (len_trim(hline) > 0 .and. hline(1:1) /= '#') exit
            if (index(hline, 'Columns:') > 0 .and. index(hline, 'C_abs') > 0) then
                found = .true.
                if (index(hline, 'cm^2/g_dust') > 0) then
                    per_gram = .true.
                else if (index(hline, 'C_abs[cm^2]') > 0) then
                    per_gram = .false.
                    if (myid == 1) write(*,*) 'CALIMA: ', trim(fname), &
                         ': cross-sections per grain (an older table); per gram of dust is the convention'
                else
                    found = .false.
                end if
                exit
            end if
        end do
        rewind(iunit)
        if (.not. found) then
            if (myid == 1) write(*,*) 'CALIMA: no cross-section units ("# Columns: ... C_abs[cm^2/g_dust] ...") in ', trim(fname)
            call clean_stop
        end if
    end subroutine dust_table_units_per_gram

    subroutine init_dust_dielectric_tables
        use amr_commons,only:myid
        implicit none

        logical :: ok_per,ok_par,ok_iso
        integer :: i,j,istat,ntables
        integer, dimension(1:2) :: nwav
        real(dp) :: wav_read,val_read
        character(len=128) :: f_per,f_par,f_iso,dustlabel

        ! Read dielectric tables by dust bin and store them in dustbins_props(i)%Im_n.
        do i = 1, ndust
            write(dustlabel, '(A,I2.2)') 'DustBin_', i
            write(f_iso,'(a,a,a)') trim(dust_tables_dir), 'Im_n_', trim(dustlabel)
            write(f_per,'(a,a,a)') trim(dust_tables_dir), 'Im_n_', trim(dustlabel)//'_pe'
            write(f_par,'(a,a,a)') trim(dust_tables_dir), 'Im_n_', trim(dustlabel)//'_pa'

            inquire(file=f_per,exist=ok_per)
            inquire(file=f_par,exist=ok_par)
            inquire(file=f_iso,exist=ok_iso)

            if (ok_per .and. ok_par) then
                ntables = 2
            else if (ok_iso) then
                ntables = 1
            else
                if (myid.eq.1) then
                    write(*,*) 'ERROR in READ DIELECTRIC TABLES'
                    write(*,*) 'Missing dielectric table(s) for ', trim(dustlabel)
                    write(*,*) 'Expected either: ', trim(f_iso)
                    write(*,*) 'or both: ', trim(f_per), ' and ', trim(f_par)
                end if
                call clean_stop
            end if

            if (allocated(dustbins_props(i)%Im_n)) deallocate(dustbins_props(i)%Im_n)
            allocate(dustbins_props(i)%Im_n(1:ntables))

            if (ntables == 1) then
                open(unit=20,file=f_iso,status='old',action='read',iostat=istat)
                if (istat /= 0) then
                    if (myid.eq.1) write(*,*) 'Error opening file ', trim(f_iso)
                    call clean_stop
                end if
                do j = 1, 7
                    read(20,*) ! Skip header lines (assumed to be 7).
                end do
                read(20,'(i8)') nwav(1)

                if (allocated(dustbins_props(i)%Im_n(1)%npts)) deallocate(dustbins_props(i)%Im_n(1)%npts)
                allocate(dustbins_props(i)%Im_n(1)%npts(1:1))
                dustbins_props(i)%Im_n(1)%name = 'Im_n_'//trim(dustlabel)
                dustbins_props(i)%Im_n(1)%ndim = 1
                dustbins_props(i)%Im_n(1)%npts(1) = nwav(1)
                if (allocated(dustbins_props(i)%Im_n(1)%tab1d)) deallocate(dustbins_props(i)%Im_n(1)%tab1d)
                allocate(dustbins_props(i)%Im_n(1)%tab1d(1:nwav(1),1:2))

                do j=1,nwav(1)
                    read(20,*) wav_read,val_read
                    dustbins_props(i)%Im_n(1)%tab1d(j,1) = log10(wav_read)
                    dustbins_props(i)%Im_n(1)%tab1d(j,2) = log10(val_read)
                end do
                close(20)

                call dustbins_props(i)%Im_n(1)%init()

                dustbins_props(i)%Im_n(1)%initialised = .true.
                dustbins_props(i)%separate_refractive_index = .false.
            else
                open(unit=20,file=f_per,status='old',action='read',iostat=istat)
                if (istat /= 0) then
                    if (myid.eq.1) write(*,*) 'Error opening file ', trim(f_per)
                    call clean_stop
                end if
                do j = 1, 7
                    read(20,*) ! Skip header lines (assumed to be ).
                end do
                read(20,'(i8)') nwav(1)

                open(unit=21,file=f_par,status='old',action='read',iostat=istat)
                if (istat /= 0) then
                    if (myid.eq.1) write(*,*) 'Error opening file ', trim(f_par)
                    call clean_stop
                end if
                do j = 1, 7
                    read(21,*) ! Skip header lines (assumed to be 7).
                end do
                read(21,'(i8)') nwav(2)

                do j = 1, 2
                    if (allocated(dustbins_props(i)%Im_n(j)%npts)) deallocate(dustbins_props(i)%Im_n(j)%npts)
                    allocate(dustbins_props(i)%Im_n(j)%npts(1:1))
                    if (j == 1) then
                        dustbins_props(i)%Im_n(j)%name = 'Im_n_'//trim(dustlabel)//'_1'
                    else
                        dustbins_props(i)%Im_n(j)%name = 'Im_n_'//trim(dustlabel)//'_2'
                    end if
                    dustbins_props(i)%Im_n(j)%ndim = 1
                    dustbins_props(i)%Im_n(j)%npts(1) = nwav(j)
                    if (allocated(dustbins_props(i)%Im_n(j)%tab1d)) deallocate(dustbins_props(i)%Im_n(j)%tab1d)
                    allocate(dustbins_props(i)%Im_n(j)%tab1d(1:nwav(j),1:2))
                end do

                do j=1,nwav(1)
                    read(20,*) wav_read,val_read
                    dustbins_props(i)%Im_n(1)%tab1d(j,1) = log10(wav_read)
                    dustbins_props(i)%Im_n(1)%tab1d(j,2) = log10(val_read)
                end do
                close(20)
                
                call dustbins_props(i)%Im_n(1)%init()
                
                do j=1,nwav(2)
                    read(21,*) wav_read,val_read
                    dustbins_props(i)%Im_n(2)%tab1d(j,1) = log10(wav_read)
                    dustbins_props(i)%Im_n(2)%tab1d(j,2) = log10(val_read)
                end do
                close(21)

                call dustbins_props(i)%Im_n(2)%init()
                dustbins_props(i)%separate_refractive_index = .true.
            end if
        end do

    end subroutine init_dust_dielectric_tables

    function photon_attenuation_length(wav,Im_n_1,use_separate_refractive_index,Im_n_2) result(la)
        ! General photon attenuation length from dielectric properties.
        ! If separate_refractive_index is true, use anisotropic expression
        ! with Im_n_1 = Im_perp and Im_n_2 = Im_par (Eq. 15 WD01).
        ! Otherwise, use isotropic expression with Im_n_1 only (Eq. 14 WD01).
        ! wav --> photon wavelength in nm
        ! Im_n_1 --> imaginary refractive index (or perpendicular component)
        ! use_separate_refractive_index --> switch between anisotropic/isotropic methods
        ! Im_n_2 --> parallel component (required when separate_refractive_index=true)
        ! la <-- photon attenuation length in nm
        use amr_commons, only: myid
        implicit none
        real(dp), intent(in) :: wav, Im_n_1
        logical, intent(in) :: use_separate_refractive_index
        real(dp), intent(in), optional :: Im_n_2
        real(dp) :: la, inv_la, Im_n_par

        if (use_separate_refractive_index) then
            if (.not.present(Im_n_2)) then
                if (myid.eq.1) then
                    write(*,*) 'ERROR in photon_attenuation_length'
                    write(*,*) 'separate_refractive_index=.true. requires both dielectric tables (Im_n_1 and Im_n_2).'
                end if
                call clean_stop
            end if
            Im_n_par = Im_n_2
            inv_la = 4d0 * pi / wav * (2d0/3d0 * Im_n_1 + 1d0/3d0 * Im_n_par)
            la = 1d0 / inv_la
        else
            la = wav / (4d0 * pi * Im_n_1)
        end if
    end function photon_attenuation_length

    function getla_dustbin(lambda,isize)
        ! Compute the photon attenuation length for a dust bin using its
        ! dielectric table(s). If separate_refractive_index is true, use
        ! the graphite anisotropic expression, otherwise use the isotropic one.
        ! lambda --> radiation wavelength [angstrom]
        ! isize  --> index of dust bin
        ! getla_dustbin <-- attenuation length [cm]
        implicit none
        real(dp) :: getla_dustbin
        real(dp) :: lambda
        integer  :: isize
        real(dp) :: Im_n_iso, Im_n_per, Im_n_par
        real(dp) :: lambdasize_cm

        lambdasize_cm = lambda * 1d-8  ! convert from angstrom to cm
        if (dustbins_props(isize)%separate_refractive_index) then
            call dustbins_props(isize)%Im_n(1)%interpolate(log10(lambda), Im_n_per)
            call dustbins_props(isize)%Im_n(2)%interpolate(log10(lambda), Im_n_par)
            Im_n_per = exp(Im_n_per * ln10)
            Im_n_par = exp(Im_n_par * ln10)
            getla_dustbin = photon_attenuation_length(lambdasize_cm, Im_n_per, .true., Im_n_par)
        else
            call dustbins_props(isize)%Im_n(1)%interpolate(log10(lambda), Im_n_iso)
            Im_n_iso = exp(Im_n_iso * ln10)
            getla_dustbin = photon_attenuation_length(lambdasize_cm, Im_n_iso, .false.)
        end if
    end function getla_dustbin

    subroutine rosseland_mean(wavelength, cross_section, T, rosseland_cs)
        ! Compute the Rosseland mean of the cross-section
        ! wavelength     --> wavelength array [cm]
        ! cross_section  --> cross-section array [cm2]
        ! T              --> temperature [K]
        ! rosseland_cs   <-- Rosseland mean cross-section [cm2]
        implicit none
        ! Input arguments
        real(dp), intent(in) :: wavelength(:)       ! Wavelength array (cm)
        real(dp), intent(in) :: cross_section(:)    ! Cross-section array (cm^2)
        real(dp), intent(in) :: T                   ! Temperature (K)
        ! Output
        real(dp), intent(out) :: rosseland_cs       ! Rosseland mean cross-section (cm^2)
        ! Local variables
        integer :: i, n
        real(dp) :: planck_derivative_i, planck_derivative_ip1
        real(dp) :: weight_i, weight_ip1
        real(dp) :: numerator_integral, denominator_integral
        real(dp) :: delta_lambda

        n = size(wavelength)
        numerator_integral = 0.0d0
        denominator_integral = 0.0d0

        ! Trapezoidal integration
        do i = 1, n - 1
            delta_lambda = wavelength(i+1) - wavelength(i)

            ! Quick pre-check for the exponent at both wavelengths
            ! If both are deep in the Wien tail (exponent > 700), the weight is 0.
            if ((hplanck * c_cgs / (wavelength(i) * kB * T) > 700.0d0) .and. &
                (hplanck * c_cgs / (wavelength(i+1) * kB * T) > 700.0d0)) then
                cycle ! Skip this interval entirely, its contribution is 0
            end if

            ! Compute the Planck derivative at points i and i+1
            planck_derivative_i   = planck_function_derivative(wavelength(i), T)
            planck_derivative_ip1 = planck_function_derivative(wavelength(i+1), T)

            ! Compute weights for Rosseland mean
            weight_i   = planck_derivative_i / cross_section(i)
            weight_ip1 = planck_derivative_ip1 / cross_section(i+1)

            ! Add contributions using trapezoidal rule
            denominator_integral   = denominator_integral + 0.5d0 * delta_lambda * (weight_i + weight_ip1)
            numerator_integral = numerator_integral + 0.5d0 * delta_lambda * (planck_derivative_i + planck_derivative_ip1)
        end do

        rosseland_cs = numerator_integral / denominator_integral
    end subroutine rosseland_mean

    subroutine planck_mean(wavelength, cross_section, T, planck_cs)
        ! Compute the Planck mean of the cross-section
        ! wavelength     --> wavelength array [cm]
        ! cross_section  --> cross-section array [cm2]
        ! T              --> temperature [K]
        ! planck_cs      <-- Planck mean cross-section [cm2]
        implicit none
        ! Input arguments
        real(dp), intent(in) :: wavelength(:)       ! Wavelength array (cm)
        real(dp), intent(in) :: cross_section(:)    ! Cross-section array (cm^2)
        real(dp), intent(in) :: T                   ! Temperature (K)
        ! Output
        real(dp), intent(out) :: planck_cs          ! Planck mean cross-section (cm^2)
        ! Local variables
        integer :: i, n
        real(dp) :: planck_i, planck_ip1
        real(dp) :: weight_i, weight_ip1
        real(dp) :: numerator_integral, denominator_integral
        real(dp) :: delta_lambda

        n = size(wavelength)
        numerator_integral = 0.0d0
        denominator_integral = 0.0d0

        ! Trapezoidal integration
        do i = 1, n - 1
            delta_lambda = wavelength(i+1) - wavelength(i)

            ! Compute the Planck function at points i and i+1
            planck_i   = planck_function(wavelength(i), T)
            planck_ip1 = planck_function(wavelength(i+1), T)

            ! Compute weights for Planck mean
            weight_i   = planck_i * cross_section(i)
            weight_ip1 = planck_ip1 * cross_section(i+1)

            ! Add contributions using trapezoidal rule
            numerator_integral   = numerator_integral + 0.5d0 * delta_lambda * (weight_i + weight_ip1)
            denominator_integral = denominator_integral + 0.5d0 * delta_lambda * (planck_i + planck_ip1)
        end do

        planck_cs = numerator_integral / denominator_integral
    end subroutine planck_mean

    subroutine planck_mean_derivative(wavelength, cross_section, T, dplanck_cs_dT)
        ! Compute temperature derivative of the Planck-mean cross section
        ! wavelength     --> wavelength array [cm]
        ! cross_section  --> cross-section array [cm2]
        ! T              --> temperature [K]
        ! dplanck_cs_dT  <-- d<sigma>_Planck/dT [cm2/K]
        implicit none
        real(dp), intent(in) :: wavelength(:)
        real(dp), intent(in) :: cross_section(:)
        real(dp), intent(in) :: T
        real(dp), intent(out) :: dplanck_cs_dT

        integer :: i, n
        real(dp) :: B_i, B_ip1, dB_i, dB_ip1
        real(dp) :: num, den, dnum, dden, delta_lambda

        n = size(wavelength)
        num = 0d0
        den = 0d0
        dnum = 0d0
        dden = 0d0

        do i = 1, n - 1
            delta_lambda = wavelength(i+1) - wavelength(i)

            B_i = planck_function(wavelength(i), T)
            B_ip1 = planck_function(wavelength(i+1), T)
            dB_i = planck_function_derivative(wavelength(i), T)
            dB_ip1 = planck_function_derivative(wavelength(i+1), T)

            num = num + 0.5d0 * delta_lambda * (B_i * cross_section(i) + B_ip1 * cross_section(i+1))
            den = den + 0.5d0 * delta_lambda * (B_i + B_ip1)
            dnum = dnum + 0.5d0 * delta_lambda * (dB_i * cross_section(i) + dB_ip1 * cross_section(i+1))
            dden = dden + 0.5d0 * delta_lambda * (dB_i + dB_ip1)
        end do

        if (den <= tiny(1d0)) then
            dplanck_cs_dT = 0d0
        else
            dplanck_cs_dT = (dnum * den - num * dden) / (den**2d0)
        end if
    end subroutine planck_mean_derivative
    
    subroutine init_dust_mean_cross_sections(sed_dir_in)

        use amr_commons,only:myid
        implicit none
        character(len=*), intent(in) :: sed_dir_in
        character(len=256) :: sed_dir_loc,dustlabel,pahlabel
        real(dp) :: log_Tmin, log_Tmax, log_step, T_val
        real(dp) :: dplanck_abs_dT, P_emit, dP_emit_dT
        real(dp) :: logP_min, logP_max, logP_step, logP_k, logT_k, x0, x1, y0, y1, weight
        integer :: i,j,k, nbins, kk, idx
        character(len=7) :: i_str
        real(dp), dimension(:), allocatable :: wav_tmp, cabs_tmp, csca_tmp, cext_tmp

        ! 1. Pre-compute temperature grid parameters
        log_Tmin = 0d0
        log_Tmax = log10(Td_max)
        nbins = 1000
        log_step = (log_Tmax - log_Tmin) / (dble(nbins) - 1.d0)

        ! 2. Loop over the optical bins and compute mean cross-sections directly
        do i = 1, ndust_opt
            k = dustopt_props(i)%cs_abs_tab%npts(1)
            write(dustlabel, '(A,I2.2)') 'DustBin_', i

            ! Convert tables momentarily back to linear space and transform wavelength to cm
            allocate(wav_tmp(1:k), cabs_tmp(1:k), csca_tmp(1:k), cext_tmp(1:k))
            do kk = 1, k
                wav_tmp(kk) = exp(dustopt_props(i)%cs_abs_tab%tab1d(kk,1) * ln10) * 1.0d-8 ! cm
                cabs_tmp(kk) = exp(dustopt_props(i)%cs_abs_tab%tab1d(kk,2) * ln10)
            end do

            ! 2.a Allocate and initialize Rosseland mean table
            if (allocated(dustopt_props(i)%Rosseland_tab%npts)) deallocate(dustopt_props(i)%Rosseland_tab%npts)
            allocate(dustopt_props(i)%Rosseland_tab%npts(1:1))
            dustopt_props(i)%Rosseland_tab%name = 'rosseland_mean_'//trim(dustlabel)
            dustopt_props(i)%Rosseland_tab%ndim = 1
            dustopt_props(i)%Rosseland_tab%npts(1) = nbins
            if (allocated(dustopt_props(i)%Rosseland_tab%tab1d)) deallocate(dustopt_props(i)%Rosseland_tab%tab1d)
            allocate(dustopt_props(i)%Rosseland_tab%tab1d(1:nbins,1:2))

            ! 2.b Allocate and initialize Planck mean table
            if (allocated(dustopt_props(i)%Planck_tab%npts)) deallocate(dustopt_props(i)%Planck_tab%npts)
            allocate(dustopt_props(i)%Planck_tab%npts(1:1))
            dustopt_props(i)%Planck_tab%name = 'planck_mean_'//trim(dustlabel)
            dustopt_props(i)%Planck_tab%ndim = 1
            dustopt_props(i)%Planck_tab%npts(1) = nbins
            if (allocated(dustopt_props(i)%Planck_tab%tab1d)) deallocate(dustopt_props(i)%Planck_tab%tab1d)
            allocate(dustopt_props(i)%Planck_tab%tab1d(1:nbins,1:2))

            ! 2.c Allocate and initialize Planck power table (for temperature equilibrium in log-log space)
            if (allocated(dustopt_props(i)%Planck_power_tab%npts)) deallocate(dustopt_props(i)%Planck_power_tab%npts)
            allocate(dustopt_props(i)%Planck_power_tab%npts(1:1))
            dustopt_props(i)%Planck_power_tab%name = 'planck_power_'//trim(dustlabel)
            dustopt_props(i)%Planck_power_tab%ndim = 1
            dustopt_props(i)%Planck_power_tab%npts(1) = nbins
            if (allocated(dustopt_props(i)%Planck_power_tab%tab1d)) deallocate(dustopt_props(i)%Planck_power_tab%tab1d)
            allocate(dustopt_props(i)%Planck_power_tab%tab1d(1:nbins,1:2))

            ! 2.c.2 Allocate and initialize Tdust_tab table (for inverse lookup of temperature in log-log space)
            if (allocated(dustopt_props(i)%Tdust_tab%npts)) deallocate(dustopt_props(i)%Tdust_tab%npts)
            allocate(dustopt_props(i)%Tdust_tab%npts(1:1))
            dustopt_props(i)%Tdust_tab%name = 'tdust_tab_'//trim(dustlabel)
            dustopt_props(i)%Tdust_tab%ndim = 1
            dustopt_props(i)%Tdust_tab%npts(1) = nbins
            if (allocated(dustopt_props(i)%Tdust_tab%tab1d)) deallocate(dustopt_props(i)%Tdust_tab%tab1d)
            allocate(dustopt_props(i)%Tdust_tab%tab1d(1:nbins,1:2))

            ! 2.d Allocate and initialize Planck derivative table (dP_emit/dT)
            if (allocated(dustopt_props(i)%Planckderiv_tab%npts)) deallocate(dustopt_props(i)%Planckderiv_tab%npts)
            allocate(dustopt_props(i)%Planckderiv_tab%npts(1:1))
            dustopt_props(i)%Planckderiv_tab%name = 'planck_deriv_'//trim(dustlabel)
            dustopt_props(i)%Planckderiv_tab%ndim = 1
            dustopt_props(i)%Planckderiv_tab%npts(1) = nbins
            if (allocated(dustopt_props(i)%Planckderiv_tab%tab1d)) deallocate(dustopt_props(i)%Planckderiv_tab%tab1d)
            allocate(dustopt_props(i)%Planckderiv_tab%tab1d(1:nbins,1:2))

            ! 2.e Compute all mean cross-sections and store directly in dustbin tables
            do j = 1, nbins
                T_val = 10**(log_Tmin + log_step * (j - 1))

                ! Store temperature in linear space (for Rosseland and Planck tables)
                dustopt_props(i)%Rosseland_tab%tab1d(j,1) = log10(T_val)
                dustopt_props(i)%Planck_tab%tab1d(j,1) = log10(T_val)

                ! Compute and store Rosseland means
                call rosseland_mean(wav_tmp, cabs_tmp, &
                                    T_val, dustopt_props(i)%Rosseland_tab%tab1d(j,2))

                ! Compute and store Planck means
                call planck_mean(wav_tmp, cabs_tmp, &
                                 T_val, dustopt_props(i)%Planck_tab%tab1d(j,2))

                ! Store temperature in log-space (for Planck power table)
                dustopt_props(i)%Planck_power_tab%tab1d(j,1) = log10(max(T_val, tiny(1d0)))
                dustopt_props(i)%Planckderiv_tab%tab1d(j,1) = dustopt_props(i)%Planck_power_tab%tab1d(j,1)

                ! Compute and store Planck power for temperature equilibrium
                ! P_emit(T) = 4*sb*<Cabs>_Planck(T)*T^4, stored in log-space
                P_emit = 4d0 * sb * dustopt_props(i)%Planck_tab%tab1d(j,2) * T_val**4d0
                dustopt_props(i)%Planck_power_tab%tab1d(j,2) = log10(max(P_emit, tiny(1d0)))

                ! Analytic derivative of P_emit(T) using dB/dT in planck_function_derivative
                call planck_mean_derivative(wav_tmp, cabs_tmp, &
                                            T_val, dplanck_abs_dT)
                dP_emit_dT = 4d0 * sb * (dplanck_abs_dT * T_val**4d0 + 4d0 * dustopt_props(i)%Planck_tab%tab1d(j,2) * T_val**3d0)
                dustopt_props(i)%Planckderiv_tab%tab1d(j,2) = log10(max(dP_emit_dT, tiny(1d0)))
            end do
            deallocate(wav_tmp, cabs_tmp, csca_tmp, cext_tmp)

            ! Resample Tdust_tab to make it equally spaced in log10(P_emit)
            logP_min = dustopt_props(i)%Planck_power_tab%tab1d(1, 2)
            logP_max = dustopt_props(i)%Planck_power_tab%tab1d(nbins, 2)
            logP_step = (logP_max - logP_min) / dble(nbins - 1)
            
            idx = 1
            do k = 1, nbins
                logP_k = logP_min + logP_step * (k - 1)
                ! Find the interval in the original Planck_power_tab
                do while (idx < nbins - 1 .and. dustopt_props(i)%Planck_power_tab%tab1d(idx+1, 2) < logP_k)
                    idx = idx + 1
                end do
                ! Linear interpolation
                x0 = dustopt_props(i)%Planck_power_tab%tab1d(idx, 2)
                x1 = dustopt_props(i)%Planck_power_tab%tab1d(idx+1, 2)
                y0 = dustopt_props(i)%Planck_power_tab%tab1d(idx, 1)
                y1 = dustopt_props(i)%Planck_power_tab%tab1d(idx+1, 1)
                
                if (x1 > x0) then
                    weight = (logP_k - x0) / (x1 - x0)
                    logT_k = y0 + weight * (y1 - y0)
                else
                    logT_k = y0
                end if
                
                dustopt_props(i)%Tdust_tab%tab1d(k, 1) = logP_k
                dustopt_props(i)%Tdust_tab%tab1d(k, 2) = logT_k
            end do

            call dustopt_props(i)%Rosseland_tab%init()
            call dustopt_props(i)%Planck_tab%init()
            call dustopt_props(i)%Planck_power_tab%init()
            call dustopt_props(i)%Planckderiv_tab%init()
            call dustopt_props(i)%Tdust_tab%init()
            ! dust_emission_with_deriv takes both Planck tables in one cell of their common axis
            if (any(dustopt_props(i)%Planckderiv_tab%tab1d(:,1) /= dustopt_props(i)%Planck_power_tab%tab1d(:,1)) .or. &
                (dustopt_props(i)%Planckderiv_tab%inv_dx(1) /= dustopt_props(i)%Planck_power_tab%inv_dx(1)) .or. &
                (dustopt_props(i)%Planckderiv_tab%eqw .neqv. dustopt_props(i)%Planck_power_tab%eqw)) then
                write(*,*) 'ERROR: the Planck power and derivative tables are not on one axis, bin ', i
                call clean_stop
            end if
        end do

        ! 2.f Same mean cross sections for the PAH bins, per charge state.
        ! Needed for the IR photon group: group_cs*_pah are weighted over the
        ! group band by the source blackbody (rtz_source_temperature) or the stellar SED, the
        ! wrong spectral weight for IR radiation in near-LTE with the grains.
        do i = 1, npah
            write(pahlabel, '(A,I2.2)') 'PAHBin_', i
            call build_pah_mean_tabs(pahbins_props(i)%cs_abs_tab_n,            &
                                     pahbins_props(i)%Rosseland_tab_n,         &
                                     pahbins_props(i)%Planck_tab_n,            &
                                     trim(pahlabel)//'_n', nbins, log_Tmin, log_step)
            call build_pah_mean_tabs(pahbins_props(i)%cs_abs_tab_i,            &
                                     pahbins_props(i)%Rosseland_tab_i,         &
                                     pahbins_props(i)%Planck_tab_i,            &
                                     trim(pahlabel)//'_i', nbins, log_Tmin, log_step)
        end do

        ! get_IR_mean_cross_sections takes all the mean cross-section tables in one cell of their common axis
        call check_mean_tab_axes()

        ! 3. Write the tables to files for verification
        if (myid==1) then
            ! Resolve SED directory: prefer provided argument, then envvar
            if (trim(sed_dir_in).eq.'') then
                call get_environment_variable('RAMSES_SED_DIR', sed_dir_loc)
            else
                sed_dir_loc = trim(sed_dir_in)
            end if
            if (trim(sed_dir_loc).eq.'') then
                sed_dir_loc = './SEDtables'
            end if

            ! Create subdirectory for dust tables (per optical bin)
            do i = 1, ndust_opt
                write(i_str, '(I2.2)') i  ! convert i to string without leading spaces
                open(unit=20+i,file=trim(sed_dir_loc)//'/rosseland_mean_DustBin_'//trim(i_str)//'.list',status='unknown')
                open(unit=30+i,file=trim(sed_dir_loc)//'/planck_mean_DustBin_'// trim(i_str)//'.list',status='unknown')
                open(unit=40+i,file=trim(sed_dir_loc)//'/planck_power_DustBin_'// trim(i_str)//'.list',status='unknown')
                open(unit=50+i,file=trim(sed_dir_loc)//'/planck_deriv_DustBin_'// trim(i_str)//'.list',status='unknown')
                open(unit=60+i,file=trim(sed_dir_loc)//'/tdust_tab_DustBin_'// trim(i_str)//'.list',status='unknown')
                do j = 1, nbins
                    write(20+i,'(2e14.6)') dustopt_props(i)%Rosseland_tab%tab1d(j,1), dustopt_props(i)%Rosseland_tab%tab1d(j,2)
                    write(30+i,'(2e14.6)') dustopt_props(i)%Planck_tab%tab1d(j,1), dustopt_props(i)%Planck_tab%tab1d(j,2)
                    write(40+i,'(2e14.6)') dustopt_props(i)%Planck_power_tab%tab1d(j,1), dustopt_props(i)%Planck_power_tab%tab1d(j,2)
                    write(50+i,'(2e14.6)') dustopt_props(i)%Planckderiv_tab%tab1d(j,1), dustopt_props(i)%Planckderiv_tab%tab1d(j,2)
                    write(60+i,'(2e14.6)') dustopt_props(i)%Tdust_tab%tab1d(j,1), dustopt_props(i)%Tdust_tab%tab1d(j,2)
                end do
                close(20+i)
                close(30+i)
                close(40+i)
                close(50+i)
                close(60+i)
            end do

            ! Same dump for the PAH mean cross sections, per charge state
            do i = 1, npah
                write(i_str, '(I2.2)') i
                open(unit=100+i,file=trim(sed_dir_loc)//'/rosseland_mean_PAHBin_'//trim(i_str)//'_n.list',status='unknown')
                open(unit=110+i,file=trim(sed_dir_loc)//'/planck_mean_PAHBin_'//   trim(i_str)//'_n.list',status='unknown')
                open(unit=120+i,file=trim(sed_dir_loc)//'/rosseland_mean_PAHBin_'//trim(i_str)//'_i.list',status='unknown')
                open(unit=130+i,file=trim(sed_dir_loc)//'/planck_mean_PAHBin_'//   trim(i_str)//'_i.list',status='unknown')
                do j = 1, nbins
                    write(100+i,'(2e14.6)') pahbins_props(i)%Rosseland_tab_n%tab1d(j,1), pahbins_props(i)%Rosseland_tab_n%tab1d(j,2)
                    write(110+i,'(2e14.6)') pahbins_props(i)%Planck_tab_n%tab1d(j,1),    pahbins_props(i)%Planck_tab_n%tab1d(j,2)
                    write(120+i,'(2e14.6)') pahbins_props(i)%Rosseland_tab_i%tab1d(j,1), pahbins_props(i)%Rosseland_tab_i%tab1d(j,2)
                    write(130+i,'(2e14.6)') pahbins_props(i)%Planck_tab_i%tab1d(j,1),    pahbins_props(i)%Planck_tab_i%tab1d(j,2)
                end do
                close(100+i)
                close(110+i)
                close(120+i)
                close(130+i)
            end do
        end if
    contains

        subroutine check_mean_tab_axes()
            integer :: k
            if (ndust == 0 .and. npah == 0) return
            do k = 1, ndust_opt
                call check_one(dustopt_props(k)%Rosseland_tab)
                call check_one(dustopt_props(k)%Planck_tab)
            end do
            do k = 1, npah
                call check_one(pahbins_props(k)%Rosseland_tab_n)
                call check_one(pahbins_props(k)%Rosseland_tab_i)
                call check_one(pahbins_props(k)%Planck_tab_n)
                call check_one(pahbins_props(k)%Planck_tab_i)
            end do
        end subroutine check_mean_tab_axes

        subroutine check_one(tab)
            ! tab on the axis of the reference table of get_IR_mean_cross_sections (dust bin 1's Planck mean,
            ! else PAH bin 1's neutral Planck mean)
            type(DustTable), intent(in) :: tab
            if (ndust > 0) then
                call check_pair(tab, dustopt_props(1)%Planck_tab)
            else
                call check_pair(tab, pahbins_props(1)%Planck_tab_n)
            end if
        end subroutine check_one

        subroutine check_pair(tab, ref)
            type(DustTable), intent(in) :: tab, ref
            if (tab%npts(1) /= ref%npts(1) .or. tab%ndim /= 1 .or. (tab%eqw .neqv. ref%eqw)) then
                write(*,*) 'ERROR: mean cross-section table not on the common axis: ', trim(tab%name)
                call clean_stop
            end if
            if (any(tab%tab1d(:,1) /= ref%tab1d(:,1)) .or. tab%inv_dx(1) /= ref%inv_dx(1)) then
                write(*,*) 'ERROR: mean cross-section table not on the common axis: ', trim(tab%name)
                call clean_stop
            end if
        end subroutine check_pair
    end subroutine init_dust_mean_cross_sections

    pure subroutine ir_eqw_cell(tab, x, i, t, side)
        ! The cell of x in the equally spaced 1D table tab as interpolate1D_eqw finds it (locate_eqw):
        ! side -1, x at or below the first node; +1, at or above the last; 0, in cell i at weight t
        type(DustTable), intent(in) :: tab
        real(dp), intent(in) :: x
        integer, intent(out) :: i, side
        real(dp), intent(out) :: t
        integer :: n
        n = tab%npts(1)
        i = 1
        t = 0d0
        side = 0
        if (x <= tab%tab1d(1,1)) then
            side = -1
        else if (x >= tab%tab1d(n,1)) then
            side = 1
        else
            i = int((x - tab%tab1d(1,1)) * tab%inv_dx(1)) + 1
            if (i < 1) i = 1
            if (i >= n) i = n - 1
            t = (x - tab%tab1d(i,1)) * tab%inv_dx(1)
        end if
    end subroutine ir_eqw_cell

    pure real(dp) function ir_eqw_val(tab, i, t, side)
        ! The value of the 1D table tab in the cell of ir_eqw_cell (that of interpolate1D_eqw)
        type(DustTable), intent(in) :: tab
        integer, intent(in) :: i, side
        real(dp), intent(in) :: t
        if (side < 0) then
            ir_eqw_val = tab%tab1d(1,2)
        else if (side > 0) then
            ir_eqw_val = tab%tab1d(tab%npts(1),2)
        else
            ir_eqw_val = (1.0d0 - t) * tab%tab1d(i,2) + t * tab%tab1d(i+1,2)
        end if
    end function ir_eqw_val

    subroutine get_IR_mean_cross_sections(E_IR_code_cgs, f_c,                &
                                         sig_R_dust, sig_P_dust,             &
                                         sig_R_pah, sig_P_pah, T_rad)
        ! Per-bin Rosseland (flux) and Planck (absorption) mean cross sections
        ! [cm^2] for the IR photon group, evaluated at the local radiation
        ! temperature. This is CALIMA's equivalent of RAMSES-RT's is_kIR_T
        ! (Rosdahl & Teyssier 2015 eq. 79), but taken from the real grain
        ! optical constants instead of a kappa ~ T_rad^2 power law.
        !
        ! E_IR_code_cgs -> IR radiation energy density [erg/cm^3] as carried by
        !                  the code, i.e. inflated by 1/f_c in the streaming
        !                  limit (RT15 eqs. 2-4, 8).
        ! f_c           -> rt_c_fraction, the reduced light speed fraction.
        !
        ! T_rad follows rtz_cooling_module: T_rad = (E_IR*f_c/a_r)^(1/4), the
        ! f_c undoing the reduced-light-speed inflation. Unlike RT15 we do not
        ! add the sum over non-IR groups weighted by kappa_i/kappa_IR: that term
        ! stands in for UV/optical energy awaiting reprocessing, which CALIMA
        ! feeds into the IR group explicitly through dust thermal emission, so
        ! including it here would double count. We also omit RT15's
        ! exp(-T_rad/1000K) sublimation cutoff, since CALIMA sublimates grains
        ! explicitly and the dust density itself already drops.
        implicit none
        real(dp), intent(in)  :: E_IR_code_cgs, f_c
        real(dp), dimension(:), intent(out) :: sig_R_dust, sig_P_dust ! (1:ndust_opt), per optical bin
        real(dp), dimension(:), intent(out) :: sig_R_pah,  sig_P_pah  ! (1:2*npah)
        real(dp), intent(out) :: T_rad

        real(dp) :: logT, w
        integer  :: k, idx_n, idx_i, ic, side
        logical  :: one_cell

        ! Clamp to the tabulated range [1 K, Td_max]; the tables are built on
        ! log_Tmin = 0 (i.e. 1 K) up to log10(Td_max).
        T_rad = (max(E_IR_code_cgs, 0.0_dp) * f_c / a_r)**0.25_dp
        T_rad = min(max(T_rad, 1.0_dp), Td_max)
        logT  = log10(T_rad)

        ! one cell of the tables' common axis (checked at init), as each interpolation finds it
        one_cell = .false.
        if (ndust > 0) then
            one_cell = dustopt_props(1)%Planck_tab%eqw
            if (one_cell) call ir_eqw_cell(dustopt_props(1)%Planck_tab, logT, ic, w, side)
        else if (npah > 0) then
            one_cell = pahbins_props(1)%Planck_tab_n%eqw
            if (one_cell) call ir_eqw_cell(pahbins_props(1)%Planck_tab_n, logT, ic, w, side)
        end if
        if (one_cell) then
            do k = 1, ndust_opt
                sig_R_dust(k) = ir_eqw_val(dustopt_props(k)%Rosseland_tab, ic, w, side)
                sig_P_dust(k) = ir_eqw_val(dustopt_props(k)%Planck_tab, ic, w, side)
            end do
            do k = 1, npah
                idx_n = 2*(k-1) + 1
                idx_i = 2*(k-1) + 2
                sig_R_pah(idx_n) = ir_eqw_val(pahbins_props(k)%Rosseland_tab_n, ic, w, side)
                sig_R_pah(idx_i) = ir_eqw_val(pahbins_props(k)%Rosseland_tab_i, ic, w, side)
                sig_P_pah(idx_n) = ir_eqw_val(pahbins_props(k)%Planck_tab_n, ic, w, side)
                sig_P_pah(idx_i) = ir_eqw_val(pahbins_props(k)%Planck_tab_i, ic, w, side)
            end do
            return
        end if

        do k = 1, ndust_opt
            call dustopt_props(k)%Rosseland_tab%interpolate(logT, sig_R_dust(k))
            call dustopt_props(k)%Planck_tab%interpolate(logT, sig_P_dust(k))
        end do

        ! PAHs are returned per charge state, interlaced exactly as
        ! group_cs*_pah / dust_helper%cs*_pah are laid out (neutral then ion
        ! for each bin), so callers such as rad_pah_rate can apply their own
        ! charge mixing. Taking the mean per charge state and mixing afterwards
        ! is an approximation for the Rosseland (harmonic) mean, but PAHs are
        ! far smaller than IR wavelengths so their IR opacity is a small
        ! correction.
        do k = 1, npah
            idx_n = 2*(k-1) + 1
            idx_i = 2*(k-1) + 2
            call pahbins_props(k)%Rosseland_tab_n%interpolate(logT, sig_R_pah(idx_n))
            call pahbins_props(k)%Rosseland_tab_i%interpolate(logT, sig_R_pah(idx_i))
            call pahbins_props(k)%Planck_tab_n%interpolate(logT, sig_P_pah(idx_n))
            call pahbins_props(k)%Planck_tab_i%interpolate(logT, sig_P_pah(idx_i))
        end do
    end subroutine get_IR_mean_cross_sections

    subroutine alloc_mean_tab(tab, tabname, nbins)
        ! Allocate a 1D (log10 T -> mean cross section) table.
        implicit none
        type(DustTable), intent(inout) :: tab
        character(len=*), intent(in)   :: tabname
        integer, intent(in)            :: nbins

        if (allocated(tab%npts))  deallocate(tab%npts)
        allocate(tab%npts(1:1))
        tab%name = tabname
        tab%ndim = 1
        tab%npts(1) = nbins
        if (allocated(tab%tab1d)) deallocate(tab%tab1d)
        allocate(tab%tab1d(1:nbins,1:2))
    end subroutine alloc_mean_tab

    subroutine build_pah_mean_tabs(cs_tab, ross_tab, planck_tab, tablabel, &
                                   nbins, log_Tmin, log_step)
        ! Build Rosseland- and Planck-mean cross-section tables for one PAH
        ! charge state from its wavelength-resolved absorption table, on the
        ! same log10(T) grid used for the dust bins.
        !
        ! Cross sections are carried through in whatever units cs_tab uses, so
        ! the result is consistent with group_cs*_pah, which is built from the
        ! same tables with no geometric factor applied.
        implicit none
        type(DustTable), intent(in)    :: cs_tab
        type(DustTable), intent(inout) :: ross_tab, planck_tab
        character(len=*), intent(in)   :: tablabel
        integer, intent(in)            :: nbins
        real(dp), intent(in)           :: log_Tmin, log_step

        real(dp), dimension(:), allocatable :: wav_tmp, cs_tmp
        real(dp) :: T_val
        integer  :: j, kk, k

        k = cs_tab%npts(1)
        allocate(wav_tmp(1:k), cs_tmp(1:k))
        do kk = 1, k
            wav_tmp(kk) = exp(cs_tab%tab1d(kk,1) * ln10) * 1.0d-8 ! Angstrom -> cm
            cs_tmp(kk)  = exp(cs_tab%tab1d(kk,2) * ln10)
        end do

        call alloc_mean_tab(ross_tab,   'rosseland_mean_'//trim(tablabel), nbins)
        call alloc_mean_tab(planck_tab, 'planck_mean_'//trim(tablabel),    nbins)

        do j = 1, nbins
            T_val = 10**(log_Tmin + log_step * (j - 1))
            ross_tab%tab1d(j,1)   = log10(T_val)
            planck_tab%tab1d(j,1) = log10(T_val)
            call rosseland_mean(wav_tmp, cs_tmp, T_val, ross_tab%tab1d(j,2))
            call planck_mean   (wav_tmp, cs_tmp, T_val, planck_tab%tab1d(j,2))
        end do
        deallocate(wav_tmp, cs_tmp)

        call ross_tab%init()
        call planck_tab%init()
    end subroutine build_pah_mean_tabs

    subroutine initialize_cross_sections_from_blackbody_dust_pah(T, group_L0, group_L1, nGroups)
        ! This subroutine initializes per-group dust and PAH cross-sections
        ! using a blackbody spectrum at temperature T, following the same strategy
        ! as initialize_cross_sections_from_blackbody for gas/ions.
        ! For each RT group, a blackbody spectrum is generated and per-bin 
        ! cross-sections are integrated over the group's energy range [L0, L1].
        !
        ! T         --> reference temperature for blackbody [K]
        ! group_L0  --> lower energy bound of each RT group [eV] (nGroups)
        ! group_L1  --> upper energy bound of each RT group [eV] (nGroups)
        ! nGroups   --> number of RT groups
        !
        ! Populates:
        !   group_csa_dust(nGroups, ndust) - absorption cross-section per group
        !   group_css_dust(nGroups, ndust) - scattering cross-section per group
        !   group_csr_dust(nGroups, ndust) - rad-pressure cross-section per group
        !   group_csrat_dust(nGroups, ndust) - RAT cross-section per group
        !   att_len_dust(nGroups, ndust)   - photon attenuation length per group
        !   group_csa_pah(nGroups, npah)   - PAH absorption cross-section per group
        !   group_css_pah(nGroups, npah)   - PAH scattering cross-section per group
        !   group_csr_pah(nGroups, npah)   - PAH rad-pressure cross-section per group
        !
        use constants, only: c_cgs, hplanck, eV2erg
        implicit none

        real(kind=8), intent(in) :: T
        real(kind=8), intent(in) :: group_L0(nGroups), group_L1(nGroups)
        integer, intent(in) :: nGroups

        real(kind=8) :: lambda_min, lambda_max, delta_lambda
        real(kind=8) :: lambda(1000), f(1000)
        real(kind=8) :: norm, result
        integer :: ip, ii, isize, idx_n, idx_i

        ! Allocate group arrays if not already done
        if (.not. allocated(group_csa_dust)) allocate(group_csa_dust(ndust_opt, nGroups))
        if (.not. allocated(group_css_dust)) allocate(group_css_dust(ndust_opt, nGroups))
        if (.not. allocated(group_csr_dust)) allocate(group_csr_dust(ndust_opt, nGroups))
        if (dust_pe_heating) then
            if (.not. allocated(att_len_dust)) allocate(att_len_dust(ndust, nGroups))
        end if
        ! RAT cross-sections per group/dust-bin
        if (dust_ratd) then
            if (.not. allocated(group_csrat_dust)) allocate(group_csrat_dust(ndust, nGroups))
        end if

        if (npah > 0) then
            ! PAH group arrays store neutral and ion interlaced: (2*npah, nGroups)
            if (.not. allocated(group_csa_pah)) allocate(group_csa_pah(2*npah, nGroups))
            if (.not. allocated(group_css_pah)) allocate(group_css_pah(2*npah, nGroups))
            if (.not. allocated(group_csr_pah)) allocate(group_csr_pah(2*npah, nGroups))
        end if

        ! Initialize to zero
        group_csa_dust = 0.d0
        group_css_dust = 0.d0
        group_csr_dust = 0.d0
        if (dust_pe_heating) att_len_dust = 0.d0
        if (dust_ratd) group_csrat_dust = 0.d0
        if (npah > 0) then
            group_csa_pah = 0.d0
            group_css_pah = 0.d0
            group_csr_pah = 0.d0
        end if
        ! Loop over groups
        do ip = 1, nGroups
            ! Skip non-SED groups (where L0 <= 0 or L1 <= 0 or L0 >= L1)
            if (group_L0(ip) <= 0.d0 .or. group_L1(ip) <= 0.d0 .or. &
                group_L0(ip) >= group_L1(ip)) cycle

            ! Convert group energy bounds [eV] to wavelengths [cm]
            ! lambda [cm] = hc / E [eV] -> hc / E
            lambda_max = (hplanck * c_cgs / (group_L0(ip) * eV2erg))  ! [cm]
            lambda_min = (hplanck * c_cgs / (group_L1(ip) * eV2erg))  ! [cm]
            delta_lambda = (lambda_max - lambda_min) / 999.d0

            ! Fill wavelength grid lambda (in cm) and blackbody spectrum Y
            do ii = 1, 1000
                lambda(ii) = lambda_min + (delta_lambda * (dble(ii) - 1.d0))
                f(ii) = planck_function(lambda(ii), T)
            end do

            ! Compute normalization factor: photon-number-weighted integral ∫ f*λ dλ
            ! consistent with getSEDcsn / initialize_cross_sections_from_blackbody
            norm = integrate_spectrum_lambda(lambda, f, 1000)

            ! Process each optical bin
            do isize = 1, ndust_opt
                ! Absorption cross-section: integral of f*lambda*sigma_abs over wavelength
                result = integrate_dust_absorption(lambda, f, 1000, dustopt_props(isize)%cs_abs_tab)
                group_csa_dust(isize, ip) = result / norm
                
                ! Scattering cross-section: integral of f*lambda*sigma_scat over wavelength
                result = integrate_dust_scattering(lambda, f, 1000, dustopt_props(isize)%cs_scat_tab)
                group_css_dust(isize, ip) = result / norm
                
                ! Radiation pressure cross-section: integral of f*lambda*sigma_rp over wavelength
                result = integrate_dust_radpressure(lambda, f, 1000, dustopt_props(isize)%cs_ext_tab)
                group_csr_dust(isize, ip) = result / norm
#if NGSD > 0
            end do
            ! ... and each dust bin (the attenuation length and RAT: per dust bin)
            do isize = 1, ndust
#endif

                ! Attenuation length: integral of f*lambda*la over wavelength
                if (dust_pe_heating) then
                    if (dustbins_props(isize)%separate_refractive_index) then
                        result = integrate_dust_attenuationlength(lambda, f, 1000, isize, &
                                    dustbins_props(isize)%Im_n(1), dustbins_props(isize)%Im_n(2))
                    else
                        result = integrate_dust_attenuationlength(lambda, f, 1000, isize, &
                                    dustbins_props(isize)%Im_n(1))
                    end if
                    att_len_dust(isize, ip) = result / norm
                end if
                
                ! RAT cross-section: use helper trapezoidal integrator
                if (dust_ratd) then
                    result = integrate_dust_RAT(lambda, f, 1000, isize)
                    group_csrat_dust(isize, ip) = result / norm
                end if
            end do
            ! Process each PAH bin
            if (npah > 0) then
                do isize = 1, npah
                    idx_n = 2*(isize-1) + 1  ! neutral index
                    idx_i = 2*(isize-1) + 2  ! ion index

                    ! Neutral PAHs
                    result = integrate_pah_absorption(lambda, f, 1000, pahbins_props(isize)%cs_abs_tab_n)
                    group_csa_pah(idx_n, ip) = result / norm

                    result = integrate_pah_scattering(lambda, f, 1000, pahbins_props(isize)%cs_scat_tab_n)
                    group_css_pah(idx_n, ip) = result / norm

                    result = integrate_pah_radpressure(lambda, f, 1000, pahbins_props(isize)%cs_ext_tab_n)
                    group_csr_pah(idx_n, ip) = result / norm

                    ! Ionised PAHs
                    result = integrate_pah_absorption(lambda, f, 1000, pahbins_props(isize)%cs_abs_tab_i)
                    group_csa_pah(idx_i, ip) = result / norm

                    result = integrate_pah_scattering(lambda, f, 1000, pahbins_props(isize)%cs_scat_tab_i)
                    group_css_pah(idx_i, ip) = result / norm

                    result = integrate_pah_radpressure(lambda, f, 1000, pahbins_props(isize)%cs_ext_tab_i)
                    group_csr_pah(idx_i, ip) = result / norm
                end do
            end if
        end do  ! end loop over groups
    end subroutine initialize_cross_sections_from_blackbody_dust_pah

    ! Helper integration functions
    function integrate_spectrum_simple(X, Y, N) result(integral)
        implicit none
        integer, intent(in) :: N
        real(kind=8), intent(in) :: X(N), Y(N)
        real(kind=8) :: integral
        integer :: i
        real(kind=8) :: y_i, y_ip1
        
        integral = 0.d0
        y_i = Y(1)
        do i = 1, N - 1
            y_ip1 = Y(i+1)
            integral = integral + 0.5d0 * (y_i + y_ip1) * (X(i+1) - X(i))
            y_i = y_ip1
        end do
    end function integrate_spectrum_simple

    function integrate_spectrum_lambda(X, Y, N) result(integral)
        ! Photon-number-weighted normalization: ∫ Y*λ dλ
        ! Matches the fLambda norm used by getSEDcsn in rt_spectra.f90
        implicit none
        integer, intent(in) :: N
        real(kind=8), intent(in) :: X(N), Y(N)
        real(kind=8) :: integral
        integer :: i
        real(kind=8) :: term_i, term_ip1

        integral = 0.d0
        term_i = Y(1)*X(1)
        do i = 1, N - 1
            term_ip1 = Y(i+1)*X(1+i)
            integral = integral + 0.5d0 * (term_i + term_ip1) * (X(i+1) - X(i))
            term_i = term_ip1
        end do
    end function integrate_spectrum_lambda

    function integrate_dust_absorption(X, Y, N, table) result(integral)
        implicit none
        integer, intent(in) :: N
        real(kind=8), intent(in) :: X(N), Y(N)
        type(DustTable), intent(in) :: table
        real(kind=8) :: integral, sigma_i, sigma_ip1
        real(kind=8) :: lwav, lcs
        integer :: i

        integral = 0.d0
        lwav = log10(X(1) * 1.0d8)
        call table%interpolate(lwav, lcs)
        sigma_i = exp(lcs * ln10)
        do i = 1, N - 1
            lwav = log10(X(i+1) * 1.0d8)
            call table%interpolate(lwav, lcs)
            sigma_ip1 = exp(lcs * ln10)
            integral = integral + 0.5d0 * (Y(i)*X(i)*sigma_i + Y(i+1)*X(i+1)*sigma_ip1) &
                                   * (X(i+1) - X(i))
            sigma_i = sigma_ip1
        end do
    end function integrate_dust_absorption

    function integrate_dust_scattering(X, Y, N, table) result(integral)
        implicit none
        integer, intent(in) :: N
        real(kind=8), intent(in) :: X(N), Y(N)
        type(DustTable), intent(in) :: table
        real(kind=8) :: integral, sigma_i, sigma_ip1
        real(kind=8) :: lwav, lcs
        integer :: i

        integral = 0.d0
        lwav = log10(X(1) * 1.0d8)
        call table%interpolate(lwav, lcs)
        sigma_i = exp(lcs * ln10)
        do i = 1, N - 1
            lwav = log10(X(i+1) * 1.0d8)
            call table%interpolate(lwav, lcs)
            sigma_ip1 = exp(lcs * ln10)
            integral = integral + 0.5d0 * (Y(i)*X(i)*sigma_i + Y(i+1)*X(i+1)*sigma_ip1) &
                                   * (X(i+1) - X(i))
            sigma_i = sigma_ip1
        end do
    end function integrate_dust_scattering

    function integrate_dust_radpressure(X, Y, N, table) result(integral)
        implicit none
        integer, intent(in) :: N
        real(kind=8), intent(in) :: X(N), Y(N)
        type(DustTable), intent(in) :: table
        real(kind=8) :: integral, sigma_i, sigma_ip1
        real(kind=8) :: lwav, lcs
        integer :: i

        integral = 0.d0
        lwav = log10(X(1) * 1.0d8)
        call table%interpolate(lwav, lcs)
        sigma_i = exp(lcs * ln10)
        do i = 1, N - 1
            lwav = log10(X(i+1) * 1.0d8)
            call table%interpolate(lwav, lcs)
            sigma_ip1 = exp(lcs * ln10)
            integral = integral + 0.5d0 * (Y(i)*X(i)*sigma_i + Y(i+1)*X(i+1)*sigma_ip1) &
                                   * (X(i+1) - X(i))
            sigma_i = sigma_ip1
        end do
    end function integrate_dust_radpressure

    function integrate_dust_attenuationlength(X, Y, N, isize, im_table1, im_table2) result(integral)
        implicit none
        integer, intent(in) :: N, isize
        real(kind=8), intent(in) :: X(N), Y(N)
        type(DustTable), intent(in) :: im_table1
        type(DustTable), intent(in), optional :: im_table2
        real(kind=8) :: integral, la_i, la_ip1
        integer :: i
        real(dp) :: im_per, im_par, im_iso

        integral = 0.d0

        ! For X(1)
        if (dustbins_props(isize)%separate_refractive_index) then
            if (present(im_table2)) then
                call im_table1%interpolate(log10(X(1)*1d8), im_per)
                call im_table2%interpolate(log10(X(1)*1d8), im_par)
                la_i = photon_attenuation_length(X(1), exp(im_per * ln10), .true., exp(im_par * ln10))
            else
                write(*,*) 'ERROR: separate_refractive_index=.true. but im_table2 not passed!'
                call clean_stop
            end if
        else
            call im_table1%interpolate(log10(X(1)*1d8), im_iso)
            la_i = photon_attenuation_length(X(1), exp(im_iso * ln10), .false.)
        end if

        do i = 1, N - 1
            if (dustbins_props(isize)%separate_refractive_index) then
                call im_table1%interpolate(log10(X(i+1)*1d8), im_per)
                call im_table2%interpolate(log10(X(i+1)*1d8), im_par)
                la_ip1 = photon_attenuation_length(X(i+1), exp(im_per * ln10), .true., exp(im_par * ln10))
            else
                call im_table1%interpolate(log10(X(i+1)*1d8), im_iso)
                la_ip1 = photon_attenuation_length(X(i+1), exp(im_iso * ln10), .false.)
            end if

            if (la_i < huge(1.d0)) then
                integral = integral + 0.5d0 * (Y(i)*X(i)*la_i + Y(i+1)*X(i+1)*la_ip1) &
                                      * (X(i+1) - X(i))
            end if
            la_i = la_ip1
        end do
    end function integrate_dust_attenuationlength

    function integrate_dust_RAT(X, Y, N, isize) result(integral)
        implicit none
        integer, intent(in) :: N, isize
        real(kind=8), intent(in) :: X(N), Y(N)
        real(kind=8) :: integral, sigma_i, sigma_ip1
        integer :: i

        integral = 0.d0
        sigma_i = getRATCrosssection(X(1)*1d8, isize)
        do i = 1, N - 1
            sigma_ip1 = getRATCrosssection(X(i+1)*1d8, isize)
            integral = integral + 0.5d0 * (Y(i)*X(i)*sigma_i + Y(i+1)*X(i+1)*sigma_ip1) &
                                   * (X(i+1) - X(i))
            sigma_i = sigma_ip1
        end do
    end function integrate_dust_RAT

    function integrate_pah_absorption(X, Y, N, table) result(integral)
        implicit none
        integer, intent(in) :: N
        real(kind=8), intent(in) :: X(N), Y(N)
        type(DustTable), intent(in) :: table
        real(kind=8) :: integral, sigma_i, sigma_ip1
        real(kind=8) :: lwav, lcs
        integer :: i

        integral = 0.d0
        lwav = log10(X(1) * 1.0d8)
        call table%interpolate(lwav, lcs)
        sigma_i = exp(lcs * ln10)
        do i = 1, N - 1
            lwav = log10(X(i+1) * 1.0d8)
            call table%interpolate(lwav, lcs)
            sigma_ip1 = exp(lcs * ln10)
            integral = integral + 0.5d0 * (Y(i)*X(i)*sigma_i + Y(i+1)*X(i+1)*sigma_ip1) * (X(i+1) - X(i))
            sigma_i = sigma_ip1
        end do
    end function integrate_pah_absorption

    function integrate_pah_scattering(X, Y, N, table) result(integral)
        implicit none
        integer, intent(in) :: N
        real(kind=8), intent(in) :: X(N), Y(N)
        type(DustTable), intent(in) :: table
        real(kind=8) :: integral, sigma_i, sigma_ip1
        real(kind=8) :: lwav, lcs
        integer :: i

        integral = 0.d0
        lwav = log10(X(1) * 1.0d8)
        call table%interpolate(lwav, lcs)
        sigma_i = exp(lcs * ln10)
        do i = 1, N - 1
            lwav = log10(X(i+1) * 1.0d8)
            call table%interpolate(lwav, lcs)
            sigma_ip1 = exp(lcs * ln10)
            integral = integral + 0.5d0 * (Y(i)*X(i)*sigma_i + Y(i+1)*X(i+1)*sigma_ip1) * (X(i+1) - X(i))
            sigma_i = sigma_ip1
        end do
    end function integrate_pah_scattering

    function integrate_pah_radpressure(X, Y, N, table) result(integral)
        implicit none
        integer, intent(in) :: N
        real(kind=8), intent(in) :: X(N), Y(N)
        type(DustTable), intent(in) :: table
        real(kind=8) :: integral, sigma_i, sigma_ip1
        real(kind=8) :: lwav, lcs
        integer :: i

        integral = 0.d0
        lwav = log10(X(1) * 1.0d8)
        call table%interpolate(lwav, lcs)
        sigma_i = exp(lcs * ln10)
        do i = 1, N - 1
            lwav = log10(X(i+1) * 1.0d8)
            call table%interpolate(lwav, lcs)
            sigma_ip1 = exp(lcs * ln10)
            integral = integral + 0.5d0 * (Y(i)*X(i)*sigma_i + Y(i+1)*X(i+1)*sigma_ip1) * (X(i+1) - X(i))
            sigma_i = sigma_ip1
        end do
    end function integrate_pah_radpressure

    FUNCTION flaLambda_dust(lambda,f,species,ion)
        implicit none
        real(kind=8):: flaLambda_dust, lambda, f
        integer :: species, ion
        integer :: isize

        isize = species

        if (isize < 1 .or. isize > ndust) then
            flaLambda_dust = huge(1d0)
            return
        end if

        ! Use unified getla_dustbin for all grain types; it handles
        ! single- and double-refractive-index tables via
        ! dustbins_props(isize)%separate_refractive_index.
        flaLambda_dust = f * lambda * getla_dustbin(lambda,isize)
    END FUNCTION flaLambda_dust

    function getAbsCrosssection(lambda,isize)
        implicit none
        real(dp) :: getAbsCrosssection
        real(dp) :: lambda
        integer  :: isize
        real(dp) :: cs

        call dustopt_props(isize)%cs_abs_tab%interpolate(log10(lambda), cs)
        getAbsCrosssection = 10**cs
    end function getAbsCrosssection

    function getScCrosssection(lambda,isize)
        implicit none
        real(dp) :: getScCrosssection
        real(dp) :: lambda
        integer  :: isize
        real(dp) :: cs

        call dustopt_props(isize)%cs_scat_tab%interpolate(log10(lambda), cs)
        getScCrosssection = 10**cs
    end function getScCrosssection

    function getRpCrosssection(lambda,isize)
        implicit none
        real(dp) :: getRpCrosssection
        real(dp) :: lambda
        integer  :: isize
        real(dp) :: cs

        call dustopt_props(isize)%cs_ext_tab%interpolate(log10(lambda), cs)
        getRpCrosssection = 10**cs
    end function getRpCrosssection

    function getAbsCrosssection_pah_n(lambda,isize)
        implicit none
        real(dp) :: getAbsCrosssection_pah_n
        real(dp) :: lambda
        integer  :: isize
        real(dp) :: cs
        
        call pahbins_props(isize)%cs_abs_tab_n%interpolate(log10(lambda), cs)
        getAbsCrosssection_pah_n = 10**cs
    end function getAbsCrosssection_pah_n

    function getScCrosssection_pah_n(lambda,isize)
        implicit none
        real(dp) :: getScCrosssection_pah_n
        real(dp) :: lambda
        integer  :: isize
        real(dp) :: cs
        
        call pahbins_props(isize)%cs_scat_tab_n%interpolate(log10(lambda), cs)
        getScCrosssection_pah_n = 10**cs
    end function getScCrosssection_pah_n

    function getRpCrosssection_pah_n(lambda,isize)
        implicit none
        real(dp) :: getRpCrosssection_pah_n
        real(dp) :: lambda
        integer  :: isize
        real(dp) :: cs
        
        call pahbins_props(isize)%cs_ext_tab_n%interpolate(log10(lambda), cs)
        getRpCrosssection_pah_n = 10**cs
    end function getRpCrosssection_pah_n

    function getAbsCrosssection_pah_i(lambda,isize)
        implicit none
        real(dp) :: getAbsCrosssection_pah_i
        real(dp) :: lambda
        integer  :: isize
        real(dp) :: cs
        
        call pahbins_props(isize)%cs_abs_tab_i%interpolate(log10(lambda), cs)
        getAbsCrosssection_pah_i = 10**cs
    end function getAbsCrosssection_pah_i

    function getScCrosssection_pah_i(lambda,isize)
        implicit none
        real(dp) :: getScCrosssection_pah_i
        real(dp) :: lambda
        integer  :: isize
        real(dp) :: cs
        
        call pahbins_props(isize)%cs_scat_tab_i%interpolate(log10(lambda), cs)
        getScCrosssection_pah_i = 10**cs
    end function getScCrosssection_pah_i

    function getRpCrosssection_pah_i(lambda,isize)
        implicit none
        real(dp) :: getRpCrosssection_pah_i
        real(dp) :: lambda
        integer  :: isize
        real(dp) :: cs
        
        call pahbins_props(isize)%cs_ext_tab_i%interpolate(log10(lambda), cs)
        getRpCrosssection_pah_i = 10**cs
    end function getRpCrosssection_pah_i

    function getRATCrosssection(lambda,isize)
        ! Compute RAT (radiative torque) cross section.
        ! (https://iopscience.iop.org/article/10.3847/1538-4357/abb1b4)
        ! lambda --> radiation wavelength [angstrom]
        ! isize  --> integer of size PAH array
        ! getRATCrosssection <-- cross section [cm2]
        !-------------------------------------------------------------------------
        implicit none
        real(dp) :: getRATCrosssection
        real(dp) :: lambda,l2AA
        integer  :: isize

        real(dp) :: agrain,atrans

        agrain = dustbins_props(isize)%asize_cm
        l2AA   = lambda / 1d8 ! Wavelength from Angstrom to cm
        atrans = l2AA / 1.8d0

        ! These are the approximations suggested by the numerical calculations
        ! by Lazarian and Hoang (2007)
        if (agrain < atrans) then
            getRATCrosssection = 2.33d0 * (lambda / agrain)**(-3d0)
        else
            getRATCrosssection = 4d-1
        end if
        getRATCrosssection = pi * (agrain)**2 * getRATCrosssection
    end function getRATCrosssection

    FUNCTION fRATLambda_dust(lambda, f, species, ion)
        implicit none
        real(kind=8):: fRATLambda_dust, lambda, f
        integer :: species, ion
        integer :: isize

        isize = species
        fRATLambda_dust = f * lambda * getRATCrosssection(lambda,isize)
    END FUNCTION fRATLambda_dust

    FUNCTION fAbsLambda_pah(lambda, f, species, ion)
        implicit none
        real(kind=8):: fAbsLambda_pah, lambda, f
        integer :: species, ion
        integer :: isize

        isize = int(species/2) + mod(species,2)
        if (mod(species,2) .ne. 0) then
            ! Neutral PAHs are the first
            fAbsLambda_pah = f * lambda * getAbsCrosssection_pah_n(lambda,isize)
        else
            ! While ionised PAHs are the second
            fAbsLambda_pah = f * lambda * getAbsCrosssection_pah_i(lambda,isize)
        end if
    END FUNCTION fAbsLambda_pah

    FUNCTION fScLambda_pah(lambda, f, species, ion)
        implicit none
        real(kind=8):: fScLambda_pah, lambda, f
        integer :: species, ion
        integer :: isize

        isize = int(species/2) + mod(species,2)
        if (mod(species,2) .ne. 0) then
            ! Neutral PAHs are the first
            fScLambda_pah = f * lambda * getScCrosssection_pah_n(lambda,isize)
        else
            ! While ionised PAHs are the second
            fScLambda_pah = f * lambda * getScCrosssection_pah_i(lambda,isize)
        end if
    END FUNCTION fScLambda_pah

    FUNCTION fRpLambda_pah(lambda, f, species, ion)
        implicit none
        real(kind=8):: fRpLambda_pah, lambda, f
        integer :: species, ion
        integer :: isize

        isize = int(species/2) + mod(species,2)
        if (mod(species,2) .ne. 0) then
            ! Neutral PAHs are the first
            fRpLambda_pah = f * lambda * getRpCrosssection_pah_n(lambda,isize)
        else
            ! While ionised PAHs are the second
            fRpLambda_pah = f * lambda * getRpCrosssection_pah_i(lambda,isize)
        end if
    END FUNCTION fRpLambda_pah
    
    FUNCTION fAbsLambda_dust(lambda, f, species, ion)
        implicit none
        real(kind=8):: fAbsLambda_dust, lambda, f
        integer :: species, ion
        integer :: isize
        isize = species
        fAbsLambda_dust = f * lambda * getAbsCrosssection(lambda,isize)
    END FUNCTION fAbsLambda_dust

    FUNCTION fScLambda_dust(lambda, f, species, ion)
        implicit none
        real(kind=8):: fScLambda_dust, lambda, f
        integer :: species, ion
        integer :: isize
        isize = species
        fScLambda_dust = f * lambda * getScCrosssection(lambda,isize)
    END FUNCTION fScLambda_dust

    FUNCTION fRpLambda_dust(lambda, f, species, ion)
        implicit none
        real(kind=8):: fRpLambda_dust, lambda, f
        integer :: species, ion
        integer :: isize
        isize = species
        fRpLambda_dust = f * lambda * getRpCrosssection(lambda,isize)
    END FUNCTION fRpLambda_dust

    subroutine init_dust_band_cross_sections()
        ! Per bin, the dust and PAH effective attenuation cross-sections, C_abs + (1-g) C_sca (the
        ! radiation-pressure ones, as group_csr_*: forward-scattered light is not removed, the convention
        ! of Draine & Bertoldi 1996), averaged over the bands of the in-cell shielding (shield_band_E0/E1)
        ! with the photon spectrum of the Draine (1978) field,
        !   F(E) = 1.658e6 E - 2.152e5 E^2 + 6.919e3 E^3  [photons cm^-2 s^-1 sr^-1 eV^-1, E in eV].
        ! Unlike the group ones they do not depend on the RT groups, so the shielding uses the local
        ! grains whether or not a group covers the band.
        use constants, only: c_cgs, hplanck, eV2erg
        use amr_commons, only: myid
        implicit none
        integer, parameter :: nl = 1000
        real(kind=8) :: lambda(nl), f(nl), lmin, lmax, E, norm
        integer :: ib, ii, isize

        if (.not. allocated(band_csr_dust)) allocate(band_csr_dust(ndust_opt, nshield_band))
        band_csr_dust = 0d0
        if (npah > 0) then
            if (.not. allocated(band_csr_pah)) allocate(band_csr_pah(2*npah, nshield_band))
            band_csr_pah = 0d0
        end if
        do ib = 1, nshield_band
            lmax = hplanck * c_cgs / (shield_band_E0(ib) * eV2erg)   ! [cm]
            lmin = hplanck * c_cgs / (shield_band_E1(ib) * eV2erg)
            do ii = 1, nl
                lambda(ii) = lmin + (lmax - lmin) * dble(ii - 1) / dble(nl - 1)
                E = hplanck * c_cgs / (lambda(ii) * eV2erg)
                ! photons per unit wavelength, F(E) hc/lambda^2, as f*lambda (the integrators' weight)
                f(ii) = (1.658d6*E - 2.152d5*E**2 + 6.919d3*E**3) / lambda(ii)**3
            end do
            norm = integrate_spectrum_lambda(lambda, f, nl)
            do isize = 1, ndust_opt
                band_csr_dust(isize, ib) = integrate_dust_radpressure(lambda, f, nl, &
                                               dustopt_props(isize)%cs_ext_tab) / norm
            end do
            do isize = 1, npah
                band_csr_pah(2*isize-1, ib) = integrate_pah_radpressure(lambda, f, nl, &
                                                  pahbins_props(isize)%cs_ext_tab_n) / norm
                band_csr_pah(2*isize,   ib) = integrate_pah_radpressure(lambda, f, nl, &
                                                  pahbins_props(isize)%cs_ext_tab_i) / norm
            end do
        end do
        if (myid == 1) then
            write(*,'(A)') ' CALIMA in-cell shielding: band attenuation cross-sections per gram of grains '// &
                           '[cm^2/g] (FUV 5.6-13.6, LW 11.2-13.6, CO 11.09-13.6 eV)'
            do isize = 1, ndust_opt
                write(*,'(A,I3,3ES11.3)') '   dust bin', isize, band_csr_dust(isize,:) / dustbins_props(opt_bin(isize))%mgrain
            end do
            do isize = 1, npah
                write(*,'(A,I3,3ES11.3,A,3ES11.3)') '   PAH bin ', isize, &
                    band_csr_pah(2*isize-1,:) / pahbins_props(isize)%mpah, '   cation', &
                    band_csr_pah(2*isize,:) / pahbins_props(isize)%mpah
            end do
        end if
    end subroutine init_dust_band_cross_sections

end module dust_optics

module dust_radiation
    use constants
    use amr_parameters, only:aexp,ndim,dp
    use dust_commons
    use hydro_parameters, only:ndust,npah

    ! update_T_dust's solution of one bin (its lin output) and its first-order response to the gas
    ! temperature and to the recombination and photoelectric terms of the balance, from which
    ! serve_T_dust gives the cooling solver's T(1 +- 1e-5) calls without solving again
    type TdustLin
        real(dp) :: Tg = 0d0, Td = 0d0, coll = 0d0, Prad = 0d0, rec = 0d0, pe = 0d0, Z = 0d0
        real(dp) :: dH_dTg = 0d0      ! d coll / d T_gas at fixed T_dust (and charge)
        real(dp) :: dH_dZ = 0d0       ! d coll / d (grain charge) at fixed T_gas, T_dust (dust_coll_charge)
        real(dp) :: dH_dTd = 0d0      ! d coll / d T_dust (the slope of the solve)
        real(dp) :: dP_dTd = 0d0      ! d P_emit / d T_dust
        real(dp) :: dTd_df = 0d0      ! response of T_dust to the balance, -1/(dH_dTd - dP_dTd); 0: T_dust fixed
    end type TdustLin

    contains

    function rad_dust_rate(cross_sec,rho_dust)
        ! Obtain the total local interaction rate given by the dust densities
        ! and provided averaged cross sections for a particular radiation group
        ! Actually, given that signc_dust and all those arrays are updates and
        ! multiplied already by rt_c_cgs, the actuall units of the cross_sec is
        ! [cm3/s] which means that when this function is called it should not be
        ! multiplied again by rt_c_cgs!!
        ! cross_sec --> grain cross section array for all dust types [cm3/s]
        ! rho_dust  --> ndust dimension array holding dust density [g/cm3]
        ! rate      <-- interaction rate [1/s]
        !-------------------------------------------------------------------------
        implicit none
        real(dp) :: rad_dust_rate
        real(dp),dimension(1:ndust) :: cross_sec
        real(dp),dimension(1:ndust)   :: rho_dust
        integer :: i
        rad_dust_rate = 0D0
        do i=1,ndust
            rad_dust_rate = rad_dust_rate + cross_sec(i) * (rho_dust(i) / dustbins_props(i)%mgrain)
        end do
    end function rad_dust_rate

    subroutine dust_band_tau(rho_dust, rho_pah, f_ion_pah, dx, tau &
#if NGSD > 0
                             ,ko, to &
#endif
                             )
        ! The dust and PAH optical depths over dx in the bands of the in-cell shielding (nshield_band:
        ! SHB_FUV, SHB_LW, SHB_CO), from the local grains: sum over the bins of n sigma_band dx, the PAHs
        ! weighted by their ion fraction. Needs init_dust_band_cross_sections (the optical tables, read
        ! with RT); tau < 0 when they are not there, for the caller's MW fallback.
        ! rho_dust(ndust), rho_pah(npah) : grain mass densities  [g cm^-3]
        ! f_ion_pah(npah)                : fraction of each PAH bin in a cation state
        ! dx                             : shielding length  [cm]
        implicit none
        real(dp), intent(in)  :: rho_dust(:), rho_pah(:), f_ion_pah(:), dx
        real(dp), intent(out) :: tau(nshield_band)
#if NGSD > 0
        ! NGSD=1: the dust bins' pseudo-bin blends (dust_gsd_optics_state: the lower pseudo-bin's optical bin, the weight)
        integer, intent(in), optional :: ko(:)
        real(dp), intent(in), optional :: to(:)
#endif
        integer :: ib, i

        tau = -1d0
        if (.not. allocated(band_csr_dust)) return
        tau = 0d0
        do ib = 1, nshield_band
#if NGSD > 0
            if (present(ko) .and. present(to)) then
                do i = 1, ndust
                    tau(ib) = tau(ib) + ((1d0 - to(i)) * band_csr_dust(ko(i), ib) + to(i) * band_csr_dust(ko(i) + 1, ib)) &
                                        * rho_dust(i) / dustbins_props(i)%mgrain
                end do
            else
#endif
            do i = 1, ndust
                tau(ib) = tau(ib) + band_csr_dust(i, ib) * rho_dust(i) / dustbins_props(i)%mgrain
            end do
#if NGSD > 0
            end if
#endif
            do i = 1, npah
                tau(ib) = tau(ib) + ((1d0 - f_ion_pah(i)) * band_csr_pah(2*i-1, ib) &
                                    + f_ion_pah(i) * band_csr_pah(2*i, ib)) * rho_pah(i) / pahbins_props(i)%mpah
            end do
            tau(ib) = tau(ib) * dx
        end do
    end subroutine dust_band_tau

    function rad_pah_rate(cross_sec,rho_pah,fcharge_pahs)
        ! Obtain the total local interaction rate given by the PAH densities
        ! and provided averaged cross sections for a particular radiation group
        ! Actually, given that signc_dust and all those arrays are updates and
        ! multiplied already by rt_c_cgs, the actuall units of the cross_sec is
        ! [cm3/s] which means that when this function is called it should not be
        ! multiplied again by rt_c_cgs!!
        ! cross_sec --> PAH cross section array for all PAH types [cm3/s]
        ! rho_pah  --> npah dimension array holding PAH density [g/cm3]
        ! fcharge_pahs --> allocatable/assumed-shape array with the fraction
        !                 of each PAH charge state (column-wise per PAH bin)
        ! rate      <-- interaction rate [1/s]
        !-------------------------------------------------------------------------
        implicit none
        real(dp) :: rad_pah_rate
        real(dp),dimension(1:npah*2) :: cross_sec
        real(dp),dimension(1:npah)    :: rho_pah
        real(dp),dimension(:,:) :: fcharge_pahs
        real(dp) :: pah_ion_fraction
        integer :: i, cation_start, nstates
        rad_pah_rate = 0D0
        do i=1,npah
            nstates = pahbins_props(i)%ncharge_states
            cation_start = pahbins_props(i)%cation_start_idx
            if (cation_start <= nstates) then
                pah_ion_fraction = sum(fcharge_pahs(cation_start:nstates,i))
            else
                pah_ion_fraction = 0d0
            end if
            rad_pah_rate = rad_pah_rate + ((1d0-pah_ion_fraction)*cross_sec((i-1)*2+1) + &
                            & pah_ion_fraction * cross_sec((i-1)*2+2))* (rho_pah(i) / pahbins_props(i)%mpah)
        end do
    end function rad_pah_rate

    pure subroutine eqw_cell(tab, x, i, t, side)
        ! The cell of x in the equally spaced 1D table tab as interpolate1D_eqw finds it (locate_eqw):
        ! side -1, x at or below the first node; +1, at or above the last; 0, in cell i at weight t
        type(DustTable), intent(in) :: tab
        real(dp), intent(in) :: x
        integer, intent(out) :: i, side
        real(dp), intent(out) :: t
        integer :: n
        n = tab%npts(1)
        i = 1
        t = 0d0
        side = 0
        if (x <= tab%tab1d(1,1)) then
            side = -1
        else if (x >= tab%tab1d(n,1)) then
            side = 1
        else
            i = int((x - tab%tab1d(1,1)) * tab%inv_dx(1)) + 1
            if (i < 1) i = 1
            if (i >= n) i = n - 1
            t = (x - tab%tab1d(i,1)) * tab%inv_dx(1)
        end if
    end subroutine eqw_cell

    pure real(dp) function eqw_val(tab, i, t, side)
        ! The value of the 1D table tab in the cell of eqw_cell (that of interpolate1D_eqw)
        type(DustTable), intent(in) :: tab
        integer, intent(in) :: i, side
        real(dp), intent(in) :: t
        if (side < 0) then
            eqw_val = tab%tab1d(1,2)
        else if (side > 0) then
            eqw_val = tab%tab1d(tab%npts(1),2)
        else
            eqw_val = (1.0d0 - t) * tab%tab1d(i,2) + t * tab%tab1d(i+1,2)
        end if
    end function eqw_val

    subroutine get_Tdust_radiative_eq(j, P_rad, Tmin, T0)
        ! This subroutine computes the local dust temperature by solving the radiative
        ! equilibrium equation: P_abs = P_emit, where P_abs is the absorbed power by
        ! the dust grain and P_emit is the emitted power. Both are computed using Planck
        ! mean cross sections. The solution is obtained via interpolation in log-log space
        ! using the pre-computed Planck power tables.
        ! j     --> integer of dust bin
        ! P_rad --> absorbed power by the dust grain [erg/s]
        ! Tmin  --> minimum allowed dust temperature (e.g. CMB temp) [K]
        ! T0    <-- computed dust temperature [K]
        !-------------------------------------------------------------------------
        implicit none

        integer,intent(in) :: j
        real(dp),intent(in) :: P_rad, Tmin
        real(dp),intent(out) :: T0

        real(dp) :: logP, logT, w
        integer :: ic, side

        if (P_rad <= tiny(1d0)) then
            T0 = Tmin
            return
        end if

        logP = log10(P_rad)

        if (dustopt_props(j)%Tdust_tab%eqw .and. dustopt_props(j)%Tdust_tab%ndim == 1) then
            call eqw_cell(dustopt_props(j)%Tdust_tab, logP, ic, w, side)
            logT = eqw_val(dustopt_props(j)%Tdust_tab, ic, w, side)
        else
            call dustopt_props(j)%Tdust_tab%interpolate(logP, logT)
        end if

        T0 = exp(logT * ln10)
        T0 = max(T0, Tmin)
    end subroutine get_Tdust_radiative_eq

    subroutine solve_Tdust_fast(i_dust,P_abs,pre,coll_heat,recomb_heat,pe_heat,P_rad,T,Tmin,dHdT,H0_in,dPdT_out,have_dPdT,&
                                logT_in)
        ! This subroutine computes the local dust temperature by solving the full energy balance
        ! equation: P_rad + H_coll + recomb_heat = P_emit + pe_heat
        ! i_dust         --> integer of dust bin
        ! P_abs          --> absorbed power by the dust grain [erg/s]
        ! pre            --> the collisional heating of this bin in this gas (coll_heating_prepare)
        ! coll_heat      <-- heating rate from collisions with gas particles [erg/s]
        ! recomb_heat    --> heating rate from recombination of electrons on dust [erg/s]
        ! pe_heat        --> cooling rate from photoelectric effect [erg/s]
        ! P_rad          <-- emitted power by the dust grain [erg/s]
        ! T              <-- computed dust temperature [K]
        ! Tmin           --> minimum allowed dust temperature (e.g. CMB temp) [K]
        ! dHdT           <-- (optional) d H_coll / d T of the linearisation used [erg/s/K]
        !-------------------------------------------------------------------------
        use dust_cooling, only: CollHeatPre, coll_heating_eval
        use dust_commons, only: dust_log_tdust_solver_update
        implicit none

        integer,intent(in) :: i_dust
        real(dp),intent(in) :: P_abs,Tmin
        type(CollHeatPre),intent(in) :: pre
        real(dp),intent(inout) :: coll_heat,P_rad
        real(dp),intent(in) :: recomb_heat,pe_heat
        real(dp),intent(inout) :: T
        real(dp),intent(out),optional :: dHdT
        real(dp),intent(in),optional :: H0_in          ! H_coll at T, if the caller has it
        real(dp),intent(out),optional :: dPdT_out      ! with have_dPdT: d P_emit / dT at the returned T
        logical,intent(out),optional :: have_dPdT
        real(dp),intent(in),optional :: logT_in        ! log10 T of the start, if the caller has it
        real(dp) :: u, u_new                           ! log10 T, of the iterate and of the Newton point

        integer :: iter
        integer :: max_iter=100
        integer :: iter_used
        real(dp) :: H0, H1, H2, dH_dT
        real(dp) :: dP_dT
        real(dp) :: f, fprime
        real(dp) :: T0, eps, T_new, dT, true_dT_low

        T0 = T
        eps = 1d-2
        iter_used = 0
        if (present(have_dPdT)) have_dPdT = .false.

        ! =========================================================
        ! 1. Compute Hcoll and derivative once (if collisional cooling is enabled)
        ! =========================================================
        if (dust_coll_cooling) then
            dT = max(T0*eps,1e-6)
            H2 = coll_heating_eval(pre,T0+dT)
            H1 = coll_heating_eval(pre,max(T0-dT,Tmin))
            if (present(H0_in)) then
                H0 = H0_in
            else
                H0 = coll_heating_eval(pre,T0)
            end if
            true_dT_low = T0 - max(T0-dT, Tmin)
            dH_dT = (H2 - H1) / (dT + true_dT_low)
        else
            H0 = 0d0
            dH_dT = 0d0
        end if
        if (present(dHdT)) dHdT = dH_dT

        ! =========================================================
        ! 2. Newton iterations (with linearised approximation)
        ! =========================================================
        ! in u = log10 T (the tables' axis): no log10 per step
        if (present(logT_in)) then
            u = logT_in
        else
            u = log10(T)
        end if
        do iter = 1, max_iter
            iter_used = iter
            ! P_emit at T = 10**u, and for the step dP/dT from the slope of the interpolated log P
            call dust_emission_log(i_dust,u,T,P_rad,dP_dT,.true.)
            f = P_abs + H0 + dH_dT*(T - T0) + recomb_heat - P_rad - pe_heat
            fprime = dH_dT - dP_dT
            if (f .eq. 0d0) then
                if (present(dPdT_out) .and. present(have_dPdT)) then
                    ! the tabulated derivative at the root (lin_state)
                    call dust_emission_log(i_dust,u,T,P_rad,dPdT_out)
                    have_dPdT = .true.
                end if
                if (dust_coll_cooling) coll_heat = H0 + dH_dT*(T - T0)
                call dust_log_tdust_solver_update(i_dust, T, iter_used, .false.)
                return
            end if
            ! if (abs(fprime) < 1d-20) exit

            ! the Newton step in u: df/du = f' T ln10
            u_new = u - f/(fprime*T*ln10)
            T_new = exp(u_new*ln10)

            if (T_new < Tmin) then
                T = Tmin
                call dust_emission_power(i_dust, T, P_rad)
                if (dust_coll_cooling) coll_heat = H0 + dH_dT*(T - T0)
                call dust_log_tdust_solver_update(i_dust, T, iter_used, .false.)
                return
            end if

            if (abs(T_new - T)/T < 1d-3) then
                T = T_new
                if (present(dPdT_out) .and. present(have_dPdT)) then
                    ! P_rad at the root, and the tabulated derivative for the caller, at its log u_new
                    call dust_emission_log(i_dust, u_new, T, P_rad, dPdT_out)
                    have_dPdT = .true.
                else
                    call dust_emission_log(i_dust, u_new, T, P_rad)
                end if
                if (dust_coll_cooling) coll_heat = H0 + dH_dT*(T - T0)
                call dust_log_tdust_solver_update(i_dust, T, iter_used, .false.)
                return
            end if
            T = T_new
            u = u_new
        end do

        ! fallback (rare)
        call solve_Tdust_brent_fast(i_dust,P_abs,H0,dH_dT,T0,recomb_heat,pe_heat,P_rad,Tmin,Td_max,T)
        call dust_log_tdust_solver_update(i_dust, T, iter_used, .true.)

        ! Save the final collisional heating rate
        if (dust_coll_cooling) then
            coll_heat = H0 + dH_dT*(T - T0)
        else
            coll_heat = 0d0
        end if

    end subroutine solve_Tdust_fast

    subroutine dust_emission_with_deriv(j,T,P,dP_dT)
        ! This subroutine computes the Planck power emitted by a dust grain at a given
        ! temperature T, as well as its derivative with respect to T. Both are obtained
        ! via interpolation in log-log space using the pre-computed Planck power tables.
        ! j     --> integer of dust bin
        ! T     --> dust temperature [K]
        ! P     <-- emitted power [erg/s]
        ! dP_dT <-- derivative of emitted power with respect to T [erg/s/K]
        !-------------------------------------------------------------------------

        implicit none

        integer,intent(in) :: j
        real(dp),intent(in) :: T
        real(dp),intent(out) :: P,dP_dT

        real(dp) :: logT, logP, logdP_dT, w
        integer :: ic, side

        logT = log10(T)

        if (dustopt_props(j)%Planck_power_tab%eqw .and. dustopt_props(j)%Planck_power_tab%ndim == 1 .and. &
            dustopt_props(j)%Planckderiv_tab%ndim == 1) then
            ! logP and log dP/dT in the one cell of their common axis (checked at init)
            call eqw_cell(dustopt_props(j)%Planck_power_tab, logT, ic, w, side)
            logP = eqw_val(dustopt_props(j)%Planck_power_tab, ic, w, side)
            logdP_dT = eqw_val(dustopt_props(j)%Planckderiv_tab, ic, w, side)
        else
            ! logP
            call dustopt_props(j)%Planck_power_tab%interpolate(logT, logP)

            ! dP/dT
            call dustopt_props(j)%Planckderiv_tab%interpolate(logT, logdP_dT)
        end if

        P = exp(logP * ln10)
        dP_dT = exp(logdP_dT * ln10)

    end subroutine dust_emission_with_deriv

    subroutine dust_emission_power(j,T,P)
        ! Interpolate tabulated Planck emission power for one dust bin.
        ! j --> dust bin index
        ! T --> dust temperature [K]
        ! P <-- emitted power [erg/s]
        implicit none

        integer, intent(in) :: j
        real(dp), intent(in) :: T
        real(dp), intent(out) :: P

        real(dp) :: logT, logP, w
        integer :: ic, side

        logT = log10(max(T, tiny(1d0)))

        if (dustopt_props(j)%Planck_power_tab%eqw .and. dustopt_props(j)%Planck_power_tab%ndim == 1) then
            call eqw_cell(dustopt_props(j)%Planck_power_tab, logT, ic, w, side)
            logP = eqw_val(dustopt_props(j)%Planck_power_tab, ic, w, side)
        else
            call dustopt_props(j)%Planck_power_tab%interpolate(logT, logP)
        end if

        P = exp(logP * ln10)
    end subroutine dust_emission_power

    subroutine tdust_radeq_u(j, P_rad, Tmin, T0, u0)
        ! get_Tdust_radiative_eq (the same T0, bit for bit), and u0 = log10 T0 as the table gives it (log10(Tmin)
        ! where T0 is clamped to Tmin)
        implicit none
        integer,intent(in) :: j
        real(dp),intent(in) :: P_rad, Tmin
        real(dp),intent(out) :: T0, u0
        real(dp) :: logP, logT

        if (P_rad <= tiny(1d0)) then
            T0 = Tmin
            u0 = log10(Tmin)
            return
        end if
        logP = log10(P_rad)
        call dustopt_props(j)%Tdust_tab%interpolate(logP, logT)
        T0 = exp(logT * ln10)
        if (T0 < Tmin) then
            T0 = Tmin
            u0 = log10(Tmin)
        else
            u0 = logT
        end if
    end subroutine tdust_radeq_u

    subroutine dust_emission_log(j,u,T,P,dP_dT,slope)
        ! P_emit at T = 10**u from Planck_power_tab at u (no log10 of T) and, if asked, dP_emit/dT: slope true,
        ! P b / T with b the slope d log10 P / d log10 T of the interpolated table in the cell of u; false, the
        ! tabulated derivative (Planckderiv_tab, on the same axis: init_dust_mean_cross_sections copies it).
        ! At or beyond the end nodes (the tables clamped): the tabulated values. A table not equally spaced:
        ! dust_emission_with_deriv at T.
        implicit none
        integer, intent(in) :: j
        real(dp), intent(in) :: u, T
        real(dp), intent(out) :: P
        real(dp), intent(out), optional :: dP_dT
        logical, intent(in), optional :: slope
        real(dp) :: logP, logd, w, d
        integer :: n, i
        logical :: sl

        sl = .false.
        if (present(slope)) sl = slope
        associate(tp => dustopt_props(j)%Planck_power_tab, td => dustopt_props(j)%Planckderiv_tab)
        if (.not. (tp%eqw .and. tp%ndim == 1 .and. td%ndim == 1)) then
            call dust_emission_with_deriv(j, T, P, d)
            if (present(dP_dT)) dP_dT = d
            return
        end if
        n = tp%npts(1)
        if (u <= tp%tab1d(1,1) .or. u >= tp%tab1d(n,1)) then
            i = 1
            if (u >= tp%tab1d(n,1)) i = n
            P = exp(tp%tab1d(i,2) * ln10)
            if (present(dP_dT)) dP_dT = exp(td%tab1d(i,2) * ln10)
            return
        end if
        i = int((u - tp%tab1d(1,1)) * tp%inv_dx(1)) + 1
        if (i < 1) i = 1
        if (i >= n) i = n - 1
        w = (u - tp%tab1d(i,1)) * tp%inv_dx(1)
        logP = (1.0d0 - w) * tp%tab1d(i,2) + w * tp%tab1d(i+1,2)
        P = exp(logP * ln10)
        if (present(dP_dT)) then
            if (sl) then
                dP_dT = P * ((tp%tab1d(i+1,2) - tp%tab1d(i,2)) * tp%inv_dx(1)) / T
            else
                logd = (1.0d0 - w) * td%tab1d(i,2) + w * td%tab1d(i+1,2)
                dP_dT = exp(logd * ln10)
            end if
        end if
        end associate
    end subroutine dust_emission_log

    subroutine solve_Tdust_brent_fast(j,P_abs,H0,dH_dT,T0,recomb_heat,pe_heat,P_rad,Tmin,Tmax,T)
        ! This subroutine computes the local dust temperature by solving the full energy balance
        ! equation: P_rad + H_coll + recomb_heat = P_emit + pe_heat
        ! using the Brent's method for root finding. This is used as a fallback when the
        ! Newton method fails to converge, which can happen in some cases (e.g. very low T).
        ! j             --> integer of dust bin
        ! P_abs         --> absorbed power by the dust grain [erg/s]
        ! H0            --> collisional heating rate at T0 [erg/s]
        ! dH_dT         --> derivative of collisional heating rate with respect to T [erg/s/K]
        ! T0            --> reference temperature for collisional heating [K]
        ! recomb_heat   --> heating rate from recombination of electrons on dust [erg/s]
        ! pe_heat       --> cooling rate from photoelectric effect [erg/s]
        ! P_rad         <-- emitted power by the dust grain [erg/s]
        ! Tmin          --> minimum allowed dust temperature (e.g. CMB temp) [K]
        ! Tmax          --> maximum allowed dust temperature for root finding [K]
        ! T             <-- computed dust temperature [K]
        !-------------------------------------------------------------------------

        implicit none

        integer,intent(in) :: j
        real(dp),intent(in) :: P_abs,H0,dH_dT,T0,recomb_heat,pe_heat,Tmin,Tmax
        real(dp),intent(inout) :: T,P_rad

        integer :: iter
        real(dp) :: a,b,c,fa,fb,fc,P

        a = Tmin
        b = Tmax

        call dust_emission_power(j,a,P_rad)
        fa = P_abs + H0 + dH_dT*(a-T0) + recomb_heat - P_rad - pe_heat

        call dust_emission_power(j,b,P_rad)
        fb = P_abs + H0 + dH_dT*(b-T0) + recomb_heat - P_rad - pe_heat

        if (fa*fb > 0d0) then
            T = a
            return
        end if

        do iter = 1, 40

            c = 0.5d0*(a+b)

            call dust_emission_power(j,c,P_rad)
            fc = P_abs + H0 + dH_dT*(c-T0) + recomb_heat - P_rad - pe_heat

            ! converged in T (the Newton test, 1e-3), or on the root; an absolute |fc| < 1e-6 erg/s
            ! accepted any midpoint, as a grain radiates 1e-15-1e-10 erg/s
            if (fc == 0d0 .or. (b - a) < 1d-3*c) then
                T = c
                return
            end if

            if (fa*fc < 0d0) then
                b = c
                fb = fc
            else
                a = c
                fa = fc
            end if

        end do

        T = 0.5d0*(a+b)

    end subroutine solve_Tdust_brent_fast

    subroutine update_T_dust(G0_background,coll_heat,&
                            &recomb_heat,pe_heat,P_rad,T_dust,&
                            &ne,nElement,xelem_ions,&
                            &nH2,nCO,Tgas,dust_charge,&
                            &Erad,cs_abs,lin)
        ! This subroutine updates the local dust temperatures by considering
        ! the radiation field conditions. The balance between radiative
        ! heating and radiative cooling is only achieved for the larger grains
        ! which are in LTE. Actually, given that signc_dust and all those arrays 
        ! are updates and multiplied already by rt_c_cgs, the actuall units of 
        ! the cross_sec is [cm3/s].
        ! Additionnaly, this assumes that all absorption is in the UV-optical and
        ! the emission solely in the IR.
        ! NOTE: This computation is not valid for PAHs, as thermal fluctuations
        ! can be very large.
        ! G0_background --> Background G0 (in the case there is no RT)
        ! coll_heat     <-- collisional heating rate [erg/s]
        ! recomb_heat   --> heating rate from electron recombinations [erg/s]
        ! pe_heat       --> photoelectric cooling rate [erg/s]
        ! P_rad         <-- radiative emitted rate [erg/s]
        ! T_dust        <-- ndust length array with dust temperature [K]
        ! ne            --> electron density [cm^-3]
        ! nElement       --> array of elemental densities [cm^-3]
        ! xelem_ions     --> array of ionisation fractions for each element
        ! nH2            --> molecular hydrogen density [cm^-3]
        ! nCO            --> carbon monoxide density [cm^-3]
        ! Tgas           --> gas temperature [K]
        ! dust_charge    --> charge of the dust grains (in units of e)
        ! Erad          --> photon energy density of each group [erg/cm3] (dinfo%Erad)
        ! cs_abs        --> grain cross section array for dust types [cm3/s] (no PAHs)
        ! lin           <-- (optional) the solution and its first-order response (serve_T_dust)
        !-------------------------------------------------------------------------
        use amr_commons, only: myid
        use dust_cooling, only: CollHeatPre, coll_heating_prepare, coll_heating_eval, coll_heating_dTg, coll_heating_dZ, &
                                bh80_unit_flux, BH80At, coll_heating_eval_at, coll_heating_dTg_at
        implicit none
        real(dp),intent(in) :: G0_background
        real(dp),dimension(1:ndust),intent(inout) :: coll_heat,P_rad
        real(dp),dimension(1:ndust),intent(in) :: recomb_heat,pe_heat
        real(dp),dimension(1:ndust),intent(inout) :: T_dust
        real(dp),dimension(1:n_elements),intent(in) :: nElement
        real(dp),dimension(1:n_elements,1:n_elements),intent(in) :: xelem_ions
        real(dp),intent(in) :: ne,nH2,nCO,Tgas
        real(dp),dimension(1:ndust),intent(in) :: dust_charge
        real(dp),intent(in),optional :: Erad(:),cs_abs(:,:)
        type(TdustLin),dimension(1:ndust),intent(out),optional :: lin

        integer :: i,j
        real(dp) :: P_abs, Tmin, T0, H_coll_at_Tgas, T0_lin, dHdT, Pd, flux_bh80
        real(dp) :: dPd_fin            ! d P_emit / d T_dust at the root, from solve_Tdust_fast
        real(dp) :: u0                 ! log10 T0 of the start (tdust_radeq_u)
        logical :: have_dP, h0_known
        logical :: rt_field
        type(CollHeatPre) :: pre      ! the collisional heating of bin j at Tgas, at any T_dust
        type(BH80At) :: at0           ! its BH80 T_d factors at the start T0 (lin_state's d/dT_gas there)

        ! Limit dust temp minimum to CMB temp
        Tmin = 2.725d0 * (1.d0/aexp)
        rt_field = .false.
        if (present(Erad) .and. present(cs_abs)) rt_field = any(Erad /= 0d0)
        ! the BH80 flux of the species of unit accommodation: the same for every bin
        if (dust_coll_cooling) flux_bh80 = bh80_unit_flux(nElement,xelem_ions)

        do j = 1, ndust
            have_dP = .false.
            h0_known = .false.
            ! --- Radiative absorbed power ---
            P_abs = dustopt_props(j)%Pabs_isrf * (G0_background / 1.13d0) ! [erg/s]
            
            if (rt_field) then
                do i = 1, size(Erad)
                    P_abs = P_abs + Erad(i) * cs_abs(j,i) ! [erg/s]
                end do
            endif
            ! --- Initial guess: radiative equilibrium ---
            call tdust_radeq_u(j, P_abs, Tmin, T0, u0)
            ! --- Check collisional heating at Tgas ---
            ! If collisional heating dominates radiation, start closer to Tgas
            if (dust_coll_cooling) then
                call coll_heating_prepare(j,ne,nElement,xelem_ions,nH2,nCO,flux_bh80,Tgas,dust_charge(j),pre,deriv=present(lin))
                H_coll_at_Tgas = coll_heating_eval_at(pre,T0,at0)
                coll_heat(j) = H_coll_at_Tgas
                h0_known = .true.                ! H_coll at T0, unless the start moves
                if (H_coll_at_Tgas > P_abs) then
                    h0_known = .false.
                    ! Collisional heating dominates the initial guess
                    call tdust_radeq_u(j, H_coll_at_Tgas, Tmin, T0, u0)
                    ! H_coll at the new start (solve_Tdust_fast's H0), and its T_d factors for lin_state
                    H_coll_at_Tgas = coll_heating_eval_at(pre,T0,at0)
                    h0_known = .true.
                else if (abs(H_coll_at_Tgas) < 1d-4 * P_abs) then
                    ! Radiative heating is much larger than collisional.
                    ! At pure radiative equilibrium P_emit = P_abs; evaluate the
                    ! emission at the equilibrium temperature from the tabulated
                    ! Planck power so P_rad is consistent with T_dust.
                    T_dust(j) = max(T0, Tmin)
                    call dust_emission_log(j, u0, T_dust(j), P_rad(j))
                    if (present(lin)) then
                        ! T_dust does not respond; H_coll at this T0 moves with Tgas (and the charge)
                        call lin_state(T0, 0d0, .false.)
                    end if
                    cycle
                end if                
            else
                ! If we are not using collisional cooling, we set the collisional heating to zero
                coll_heat(j) = 0d0
            end if

            T0_lin = T0
            if (h0_known .and. present(lin)) then
                call solve_Tdust_fast(j,P_abs,pre,coll_heat(j),&
                                    recomb_heat(j),pe_heat(j),P_rad(j),T0,Tmin,dHdT, &
                                    H0_in=H_coll_at_Tgas,dPdT_out=dPd_fin,have_dPdT=have_dP,logT_in=u0)
            else if (h0_known) then
                call solve_Tdust_fast(j,P_abs,pre,coll_heat(j),&
                                    recomb_heat(j),pe_heat(j),P_rad(j),T0,Tmin,dHdT,H0_in=H_coll_at_Tgas,logT_in=u0)
            else if (present(lin)) then
                call solve_Tdust_fast(j,P_abs,pre,coll_heat(j),&
                                    recomb_heat(j),pe_heat(j),P_rad(j),T0,Tmin,dHdT, &
                                    dPdT_out=dPd_fin,have_dPdT=have_dP,logT_in=u0)
            else
                call solve_Tdust_fast(j,P_abs,pre,coll_heat(j),&
                                    recomb_heat(j),pe_heat(j),P_rad(j),T0,Tmin,dHdT,logT_in=u0)
            end if
            T_dust(j) = max(T0, Tmin)
            if (present(lin)) call lin_state(T0_lin, dHdT, T0 > Tmin)
        end do

    contains

        subroutine lin_state(Tx, slope, free)
            ! lin(j) of the solution of bin j: H_coll linearised about T_dust = Tx with the given
            ! slope; free: T_dust follows the balance (else fixed, at Tmin or radiative)
            real(dp), intent(in) :: Tx, slope
            logical, intent(in) :: free
            lin(j)%Tg = Tgas
            lin(j)%Td = T_dust(j)
            lin(j)%coll = coll_heat(j)
            lin(j)%Prad = P_rad(j)
            lin(j)%rec = recomb_heat(j)
            lin(j)%pe = pe_heat(j)
            lin(j)%Z = dust_charge(j)
            lin(j)%dH_dTg = 0d0
            lin(j)%dH_dZ = 0d0
            if (dust_coll_cooling) then
                ! analytic, from the slopes of the tables (pre prepared with deriv)
                lin(j)%dH_dTg = coll_heating_dTg_at(pre,Tx,at0)
                if (dust_coll_charge) lin(j)%dH_dZ = coll_heating_dZ(pre,Tx)
            end if
            lin(j)%dH_dTd = slope
            lin(j)%dP_dTd = 0d0
            lin(j)%dTd_df = 0d0
            if (free) then
                if (have_dP) then
                    lin(j)%dP_dTd = dPd_fin       ! solve_Tdust_fast's, at this T_dust
                else
                    call dust_emission_with_deriv(j, T_dust(j), Pd, lin(j)%dP_dTd)
                end if
                if (slope - lin(j)%dP_dTd /= 0d0) lin(j)%dTd_df = -1d0/(slope - lin(j)%dP_dTd)
            end if
        end subroutine lin_state

    end subroutine update_T_dust

    subroutine serve_T_dust(lin,Tgas,recomb_heat,pe_heat,dust_charge,coll_heat,P_rad,T_dust)
        ! update_T_dust to first order from its solution lin at a nearby gas temperature, with the
        ! same other inputs but the recombination and photoelectric terms and the grain charge (the
        ! cooling solver's T(1 +- 1e-5) calls): coll_heat, P_rad [erg/s per grain] and T_dust
        implicit none
        type(TdustLin),dimension(1:ndust),intent(in) :: lin
        real(dp),intent(in) :: Tgas
        real(dp),dimension(1:ndust),intent(in) :: recomb_heat,pe_heat,dust_charge
        real(dp),dimension(1:ndust),intent(out) :: coll_heat,P_rad,T_dust
        integer :: j
        real(dp) :: dTg, dTd, dH
        do j = 1, ndust
            dTg = Tgas - lin(j)%Tg
            dH = lin(j)%dH_dTg*dTg + lin(j)%dH_dZ*(dust_charge(j) - lin(j)%Z)
            dTd = lin(j)%dTd_df*(dH + (recomb_heat(j) - lin(j)%rec) - (pe_heat(j) - lin(j)%pe))
            T_dust(j) = lin(j)%Td + dTd
            coll_heat(j) = lin(j)%coll + dH + lin(j)%dH_dTd*dTd
            P_rad(j) = lin(j)%Prad + lin(j)%dP_dTd*dTd
        end do
    end subroutine serve_T_dust

    function get_dust_band_luminosity(j, T, mass, iband) result(lum)
        implicit none
        integer, intent(in) :: j, iband
        real(dp), intent(in) :: T, mass
        real(dp) :: lum
        real(dp) :: logT, logL

        if (T <= 0d0 .or. mass <= 0d0) then
            lum = 0d0
            return
        end if

        logT = log10(T)
        call dustbins_props(j)%IRemission_tab(iband)%interpolate(logT, logL)
        lum = (10d0**logL) * mass
    end function get_dust_band_luminosity

end module dust_radiation

module dust_radiative_torques

    use amr_parameters, only:ndim
    use dust_commons
    use cooling_module, only: kB, mH
    use hydro_parameters, only:ndust,ndchemtype,npah

    contains

    function total_radiative_torque(rad_anisotropy,Erad,group_eV,nGroups,local_c,csrat_dust)
        ! This function computes the local radiative torque caused
        ! by the different radiation bins on a particular dust grain
        ! based on the RAT model (see Hoang et al. 2020 for a review)
        ! Erad: photon energy density of each group [erg/cm3]; group_eV: their mean photon energies [eV]

        use constants, only:twopi,hplanck,c_cgs,eV2erg
        implicit none
        integer, intent(in) :: nGroups
        real(dp), dimension(1:nGroups) :: Erad,csrat_dust,group_eV,rad_anisotropy
        real(dp) :: local_c
        real(dp) :: total_radiative_torque

        integer  :: igroup,idim
        real(dp) :: lambda_mean,rad_density

        total_radiative_torque = 0d0

        do igroup = 1, nGroups
            if (Erad(igroup) .lt. 0d0) cycle

            ! 1. Compute mean wavelength [cm] of radiation bin
            lambda_mean = hplanck * c_cgs / (group_eV(igroup) * eV2erg)

            ! 2. The radiation energy density in [erg/cm^3]
            rad_density = Erad(igroup)

            ! 3. Get everything together into the formula of radiative torque [erg]
            !    (Eq. 13 in Hoang et al. (2021))
            total_radiative_torque = total_radiative_torque + csrat_dust(igroup) * &
                                    & rad_density * rad_anisotropy(igroup) * (lambda_mean / (local_c * twopi))
        end do
    end function total_radiative_torque

    function IR_damping_factor(U,nH,Tgas,Tdust)
        ! This function computes the damping factor (wrt the hydrogen gas damping)
        ! due to the negative torque casued by IR photons emitted carrying part of
        ! of the grain angular momentum.
        ! NOTE: The scaling relation here used is an approximation given by Eq. 30
        ! in Draine & Lazarian (1998) which assumes simple power laws for the absorption
        ! cross sections of dust grains as well as gas damping dominated by Hydrogen
        implicit none
        real(dp) :: U,nH,Tgas
        real(dp),dimension(1:ndust) :: Tdust
        real(dp),dimension(1:ndust) :: IR_damping_factor

        IR_damping_factor = 59d0 * (1d-3/asize) * U**(2d0/3d0) * (2d1/nH) * sqrt(1d2/Tgas) * (2d1/Tdust)**2d0

    end function IR_damping_factor

    function RAT_frequency(nH,Tk,local_mu,gamma_RAT,FIR)
        ! This function computes the equilibrium radiative torque frequency as defined
        ! in Lazarian & Hoang 2007; Hoang & Lazarian 2009; Hoang & Lazarian 2014
        implicit none
        real(dp) :: nH,Tk,local_mu
        real(dp),dimension(1:ndust) :: gamma_RAT,FIR
        real(dp),dimension(1:ndust) :: RAT_frequency
        real(dp),dimension(1:ndust) :: tau_gas
        real(dp) :: vth

        integer :: i
        ! See Appendix B1 of Draine & Lazarian (1998)
        vth = sqrt(2d0*kB*Tk/(local_mu*mH))
        do i = 1, ndust
            tau_gas(i) = dustbins_props(i)%tau_gas_0 / (nH * local_mu * vth)
        end do

        ! See Eq. 19 in Hoang et al. (2021)
        RAT_frequency = gamma_RAT * tau_gas / (1d0 + FIR)
    end function RAT_frequency
end module dust_radiative_torques

module dust_photoelectric_heating
    use amr_parameters, only:ndim
    use dust_commons
    use hydro_parameters, only:ndust
    use constants, only: pi, eV2erg, e2instatC, ln10
    use dust_utils
    use safe_math, only: safe_exp

    implicit none
    private   ! default
    public:: interpolate_dust_peh_rate, most_negative_allowed_charge


    contains


    function autoionisation_potential(a,use_separate_refractive_index) result(AIP)
        ! Autoionisation potential for dust grains
        ! Taken from Eq. 23 Weingartner & Draine (2001)
        ! a --> grain radius in cm
        ! use_separate_refractive_index --> .true. for anisotropic (graphite-like), .false. for isotropic (silicate-like)
        ! AIP <-- autoionisation potential in V

        implicit none
        ! Inputs
        real(dp), intent(in) :: a
        logical, intent(in) :: use_separate_refractive_index
        ! Output
        real(dp) :: AIP

        if (use_separate_refractive_index) then
            AIP = 3.9d0 + 1.2d7 * a + 2d-8 / a
        else
            AIP = 2.5d0 + 7d6 * a + 8d-8 / a
        end if

    end function autoionisation_potential

    function most_negative_allowed_charge(a,use_separate_refractive_index) result(Zmin)
        ! Most negative allowed charge for dust grains
        ! Taken from Eq. 24 Weingartner & Draine (2001)
        ! a --> grain radius in cm
        ! use_separate_refractive_index --> .true. for anisotropic (graphite-like), .false. for isotropic (silicate-like)
        ! Zmin <-- most negative allowed charge (in units of e)

        implicit none
        ! Inputs
        real(dp), intent(in) :: a
        logical, intent(in) :: use_separate_refractive_index
        ! Output
        real(dp) :: Zmin
        ! Local
        real(dp) :: U_aip

        U_aip = autoionisation_potential(a,use_separate_refractive_index)
        Zmin = aint(-U_aip / 14.4d-8 * a) + 1d0
    end function most_negative_allowed_charge

    subroutine interpolate_dust_peh_rate(i_dust,G0,ne,Tgas,Pinj,Prec)
        ! The dust photoelectric heating and net electron recombination cooling of bin i_dust in
        ! a uniform ISRF of G0 Habing: the WDB06 charge balance with H+ ions at n = n_e, from the
        ! uniform-ISRF tables (pyCALIMA charging_isrf_tables). The PE heating of WDB06isrf
        ! (WDB06rt computes its own)
        ! i_dust   --> index of the dust species
        ! G0       --> radiation field in Habing units
        ! ne       --> electron number density [cm^-3]
        ! Tgas     --> gas temperature in K
        ! Pinj     <-- photoelectric heating rate [erg/s]
        ! Prec     <-- recombination cooling rate [erg/s]
        use dust_charging, only: isrf_lookup, ISRF_ND
        implicit none

        ! Inputs
        integer, intent(in) :: i_dust
        real(dp), intent(in) :: G0,ne,Tgas
        ! Outputs
        real(dp), intent(out) :: Pinj,Prec

        ! Local
        real(dp) :: Zm, Zs, D(ISRF_ND)

        call isrf_lookup(i_dust, G0, Tgas, ne, Zm, Zs, Pinj, Prec, D)
    end subroutine interpolate_dust_peh_rate
    

end module dust_photoelectric_heating

module pah_photoelectric_heating

    use amr_parameters, only:ndim
    use dust_commons
    use constants, only: pi, eV2erg, e2instatC, ln10
    use dust_utils

    implicit none
    private   ! default
    public :: compute_pah_peh_equilibrium,interpolate_pah_peh_equilibrium
    public ::compute_pah_charge_equilibrium,interpolate_pah_charge_equilibrium
    public :: interpolate_pah_peh_all, interpolate_pah_charge_all

    ! ====== CONSTANTS ======
    ! Fitting parameters for the neutral PAH electron attachment
    ! obtained in the Carelli et al. (2013) experiment
    real(dp), parameter :: Carelli13_a = 2.74d-9, Carelli13_b = 0.11d0, Carelli13_c = -1.12d0

    ! Fraction of the energy that, after ionisation, goes into the kinetic energy of the electron
    ! Value estimated from the experiments with coronene by Bréchignac et al. (2014)
    real(dp), parameter :: partition_coeff = 0.46d0

    contains

    function ionisation_potential(Z, a) result(IP)
        ! This function computes the ionisation potential of a PAH
        ! molecule following the empiricial formalism of Weingartner and Draine (2001)
        ! with the updated parameters from Wenzel et al. (2020)
        ! Z --> charge of the PAH molecule (Z=-1 for anion PAHs)
        ! a --> size of the PAH molecule in cm
        ! IP <-- ionisation potential in eV
        implicit none
        integer, intent(in) :: Z
        real(dp), intent(in) :: a
        real(dp) :: IP

        if (Z == -1) then
            IP = 6.0d0
        else
            IP = 3.9d0 + e2instatC / a * ((Z + 0.5d0) + (Z + 2d0) * (3d-9 / a)) / eV2erg
        end if
    end function ionisation_potential

    function beta_factor(Nc) result(beta)
        ! Beta correction for the cation ionisation yield as obtained by
        ! Wenzel et al. (2020)
        ! Nc --> number of carbon atoms in the PAH molecule
        ! beta <-- correction factor
        implicit none
        integer, intent(in) :: Nc
        real(dp) :: beta

        if (Nc >= 32 .and. Nc < 50) then
            beta = 0.59d0 + 8.1d-3 * dble(Nc)
        else
            beta = 1.0d0
        end if
    end function beta_factor

    function ionisation_yield(Nc, Z, photon_energy, IP) result(Y)
        ! PAH molecule ionisation yields
        ! Nc --> number of carbon atoms in the PAH molecule
        ! Z  --> charge of the PAH molecule (Z=-1 for anion PAHs)
        ! photon_energy --> energy of the incident photon in eV
        ! IP --> ionisation potential in eV
        ! Y <-- ionisation yield
        implicit none
        integer, intent(in) :: Nc, Z
        real(dp), intent(in) :: photon_energy, IP
        real(dp) :: Y, beta

        select case (Z)
        case (-1)
            if (photon_energy < IP) then
                Y = 0.0d0
            else
                Y = 1.0d0
            end if

        case (0)
            if (photon_energy < IP) then
                Y = 0.0d0
            else if (photon_energy <= IP + 9.2d0) then
                Y = (photon_energy - IP) / 9.2d0
            else
                Y = 1.0d0
            end if

        case (1)
            if (photon_energy < IP) then
                Y = 0.0d0
            else if (photon_energy <= 11.3d0) then
                Y = 0.3d0 * (photon_energy - IP) / (11.3d0 - IP)
            else if (photon_energy < 12.9d0) then
                Y = 0.3d0
            else if (photon_energy < 15.0d0) then
                beta = beta_factor(Nc)
                Y = ((beta - 0.3d0) / 2.1d0) * (photon_energy - 12.9d0) + 0.3d0
            else
                Y = beta_factor(Nc)
            end if

        case (2)
            Y = 0.0d0

        case default
            Y = 0.0d0
        end select
    end function ionisation_yield

    function recombination_rate_Spitzer(Nc, Z, T) result(k_rec)
        ! Recombination rate following the Spitzer's formalism (Spitzer 2004) modified
        ! for cations by Verstraete et al. (1990) and extended to Z>0 by Berne et al. (2022)
        ! Nc --> number of carbon atoms in the PAH molecule
        ! Z  --> charge of the PAH molecule (does not apply for anions)
        ! T  --> gas temperature in Kelvin
        ! k_rec <-- recombination rate in [cm3/s]

        implicit none
        integer, intent(in) :: Nc, Z
        real(dp), intent(in) :: T
        real(dp) :: phi, k_rec

        phi = 1.85d5 / T / sqrt(dble(Nc))
        k_rec = 1.28d-10 * dble(Nc) * sqrt(T) * (1.0d0 + phi * (1.0d0 + dble(Z)))
    end function recombination_rate_Spitzer

    function recombination_rate_Tielens21(Nc, T) result(k_rec)
        ! Recombination rate following Eq. 8.106 in Tielens (2021), which assumes
        ! a correction factor the the planar geometry of the PAH.
        ! Nc --> number of carbon atoms in the PAH molecule
        ! T  --> gas temperature in Kelvin
        ! k_rec <-- recombination rate in [cm3/s]
        implicit none
        integer, intent(in) :: Nc
        real(dp), intent(in) :: T
        real(dp) :: k_rec

        k_rec = 1.3d-6 * sqrt(dble(Nc)) * sqrt(300.0d0 / T)
    end function recombination_rate_Tielens21

    function attachment_rate_Carelli13(T) result(k_att)
        ! Electron attachment rate to neutral PAH as obtained 
        ! experimentally for small PAHs in Carelli et al. (2013)
        ! T --> gas temperature in Kelvin
        ! k_att <-- attachment rate in [cm3/s]
        implicit none
        real(dp), intent(in) :: T
        real(dp) :: k_att
        
        k_att = Carelli13_a * (T / 300.0d0)**Carelli13_b * safe_exp(-Carelli13_c / T)
    end function attachment_rate_Carelli13

    function attachment_rate_Tielens05(Nc) result(k_att)
        ! Electron attachment rate to neutral PAHs as given
        ! by Tielens (2005)
        implicit none
        integer, intent(in) :: Nc
        real(dp) :: k_att
        real(dp), parameter :: s_e = 1.0d0

        k_att = 1.3d-7 * s_e * sqrt(dble(Nc))
    end function attachment_rate_Tielens05

    function ionisation_rate(IP,sigma_ion,Np,E) result(k_pe)
        ! This function computes the ionisation rate of a PAH molecule
        ! for a given photon energy E and the number density flux
        ! IP --> ionisation potential in eV
        ! sigma_ion --> ionisation cross section in cm3/s
        ! Np --> number density of photons in #/cm3
        ! E  --> photon energy in eV
        ! k_pe <-- ionisation rate in [1/s]
        implicit none
        real(dp), intent(in) :: IP, sigma_ion, Np, E
        real(dp) :: k_pe

        if (E.ge.IP) then
            ! If the photon energy is larger than the ionisation potential,
            ! we can compute the ionisation rate
            k_pe = sigma_ion * Np
        else
            ! If the photon energy is lower than the ionisation potential,
            ! the ionisation rate is zero
            k_pe = 0.0d0
        end if
    end function ionisation_rate

    function power_absorbed(sigma_abs,F_pe) result(P_abs)
        ! This function computes the power absorbed by a PAH molecule
        ! given the absorption cross section and the flux of photons
        ! sigma_abs --> absorption cross section in cm3/s
        ! F_pe --> flux of photons in erg/cm3
        ! P_abs <-- power absorbed in erg/s
        implicit none
        real(dp), intent(in) :: sigma_abs, F_pe
        real(dp) :: P_abs

        P_abs = sigma_abs * F_pe
    end function power_absorbed

    function power_injected(sigma_ion,IP,E,Np) result(P_inj)
        ! This function computes the power injected into the gas by the ionisation
        ! of a PAH molecule by a photon with energy E
        ! sigma_ion --> ionisation cross section in cm3/s
        ! IP --> ionisation potential in eV
        ! E  --> photon energy in eV
        ! Np --> number density of photons in #/cm3
        ! P_inj <-- power injected in erg/s
        implicit none
        real(dp), intent(in) :: sigma_ion, IP, E, Np
        real(dp) :: P_inj

        if (E.ge.IP) then
            P_inj = sigma_ion * Np * (E - IP) * eV2erg
        else
            P_inj = 0.0d0
        end if
    end function power_injected

    subroutine compute_pah_charge_equilibrium(i_pah,csa_anion,csa_neutral,&
                                              csa_cation,csa_dication,nGroups,&
                                              solid_angle,Np,E,local_c,Tgas,ne,fcharge_pahs)
        ! This subroutine computes only the equilibrium PAH charge distribution.
        ! It uses the same rate model as compute_pah_peh_equilibrium but skips
        ! absorbed/injected/radiative/recombination power calculations.
        ! i_pah         --> index of the PAH bin
        ! csa_anion     --> absorption cross section for anion PAHs in cm3/s
        ! csa_neutral   --> absorption cross section for neutral PAHs in cm3/s
        ! csa_cation    --> absorption cross section for cation PAHs in cm3/s
        ! csa_dication  --> absorption cross section for dication PAHs in cm3/s
        ! nGroups       --> number of energy groups
        ! solid_angle    --> solid angle subtended by the radiation field in each group in sr
        ! Np            --> number density of photons in #/cm3
        ! E             --> photon energy in eV
        ! local_c       --> local speed of light in cm/s
        ! Tgas          --> gas temperature in K
        ! ne            --> electron density in #/cm3
        ! fcharge_pahs  <-- charge distribution of PAHs
        implicit none
        integer, intent(in) :: i_pah,nGroups
        real(dp), intent(in) :: local_c, Tgas, ne
        real(dp), dimension(:), intent(in) :: Np, E, solid_angle
        real(dp), dimension(:), intent(in) :: csa_anion, csa_neutral, csa_cation, csa_dication
        real(dp), dimension(:), intent(out) :: fcharge_pahs

        integer :: i, Nc, nstates
        real(dp) :: a_pah, rad_ani
        real(dp) :: k_det, k_att, k_pe_0, k_pe_1, k_rec_1, k_rec_2
        real(dp) :: IP_anion, IP_neutral, IP_cation
        real(dp) :: f_anion, f_neutral, f_1, f_2, f_total
        real(dp) :: w_n, w_1, w_2
        real(dp) :: yield

        if (all(Np.eq.0d0)) return

        Nc = pahbins_props(i_pah)%nc
        a_pah = pahbins_props(i_pah)%apah_cm

        IP_anion = ionisation_potential(-1, a_pah)
        k_det = 0.0d0
        do i = 1, nGroups
            if (E(i) .gt. 13.6d0 .and. (.not.pah_pe_nolyman)) cycle
            yield = ionisation_yield(Nc,-1,E(i),IP_anion)
            k_det = k_det + ionisation_rate(IP_anion,solid_angle(i)*yield*csa_anion(i), &
                                            Np(i),E(i))
        end do

        if (trim(peh_attach_model).eq.'Berne') then
            k_att = attachment_rate_Carelli13(Tgas)
        else if (trim(peh_attach_model).eq.'Tielens') then
            k_att = attachment_rate_Tielens05(Nc)
        else
            write(*,*) 'Error: Unknown electron attachment model for PAHs!'
            stop
        end if

        IP_neutral = ionisation_potential(0, a_pah)
        k_pe_0 = 0.0d0
        do i = 1, nGroups
            if (E(i) .gt. 13.6d0 .and. (.not.pah_pe_nolyman)) cycle
            yield = ionisation_yield(Nc,0,E(i),IP_neutral)
            k_pe_0 = k_pe_0 + ionisation_rate(IP_neutral,solid_angle(i)*yield*csa_neutral(i), &
                                              Np(i),E(i))
        end do

        if (trim(peh_attach_model).eq.'Berne') then
            k_rec_1 = recombination_rate_Spitzer(Nc,0,Tgas)
        else if (trim(peh_attach_model).eq.'Tielens') then
            k_rec_1 = recombination_rate_Tielens21(Nc,Tgas)
        else
            write(*,*) 'Error: Unknown recombination model for PAHs!'
            stop
        end if

        if (trim(peh_attach_model).eq.'Berne') then
            k_rec_2 = recombination_rate_Spitzer(Nc,1,Tgas)
        else if (trim(peh_attach_model).eq.'Tielens') then
            k_rec_2 = recombination_rate_Tielens21(Nc,Tgas)
        else
            write(*,*) 'Error: Unknown recombination model for PAHs!'
            stop
        end if

        IP_cation = ionisation_potential(1, a_pah)
        k_pe_1 = 0.0d0
        do i = 1, nGroups
            if (E(i) .gt. 13.6d0 .and. (.not.pah_pe_nolyman)) cycle
            yield = ionisation_yield(Nc,1,E(i),IP_cation)
            k_pe_1 = k_pe_1 + ionisation_rate(IP_cation,solid_angle(i)*yield*csa_cation(i), &
                                              Np(i),E(i))
        end do

        if (k_det*k_pe_0*k_pe_1 .gt. 0d0) then
            f_anion = 1d0 / (1d0 + k_det / (k_att*ne) + &
                        k_det * k_pe_0 / (k_att*k_rec_1*ne**2d0) + &
                        k_det * k_pe_0 * k_pe_1 / (k_att*k_rec_1*k_rec_2*(ne*ne*ne)))

            f_neutral = 1d0 / (1d0 + k_att*ne / k_det + k_pe_0 / (k_rec_1*ne) + &
                            k_pe_0 * k_pe_1 / (k_rec_1*k_rec_2*ne**2d0))

            f_1 = 1d0 / (1d0 + k_rec_1*ne / k_pe_0 + k_pe_1 / (k_rec_2*ne) + &
                        k_att*k_rec_1*ne**2d0 / (k_det*k_pe_0))

            f_2 = 1d0 / (1d0 + k_rec_2*ne / k_pe_1 + k_rec_1*k_rec_2*ne**2d0 / (k_pe_0*k_pe_1) + &
                        k_att*k_rec_1*k_rec_2*(ne*ne*ne)/(k_det*k_pe_0*k_pe_1))
        else
            ! No (or too weak) photo-ionisation: the same equilibrium without 0/0 and x/0
            w_n = k_det / (k_att*ne)
            w_1 = w_n * k_pe_0 / (k_rec_1*ne)
            w_2 = w_1 * k_pe_1 / (k_rec_2*ne)
            f_anion = 1d0 / (1d0 + w_n + w_1 + w_2)
            f_neutral = w_n * f_anion
            f_1 = w_1 * f_anion
            f_2 = w_2 * f_anion
        end if

        f_total = f_anion + f_neutral + f_1 + f_2
        nstates = pahbins_props(i_pah)%ncharge_states
        fcharge_pahs(:) = 0d0
        fcharge_pahs(1) = f_anion / f_total
        fcharge_pahs(2) = f_neutral / f_total
        if (nstates >= 3) fcharge_pahs(3) = f_1 / f_total
        if (nstates >= 4) fcharge_pahs(4) = f_2 / f_total
    end subroutine compute_pah_charge_equilibrium

    subroutine compute_pah_peh_equilibrium(i_pah,csa_anion,csa_neutral,&
                                          csa_cation,csa_dication,nGroups,&
                                          solid_angle,Np,E,Erad,local_c,Tgas,ne,fcharge_pahs,&
                                          Pabs_pah,Pinj_pah,Prad_pah,Prec_pah)
        ! This subroutine computes the equilibrium charge distribution of PAHs
        ! based on the ionisation and recombination rates for the local
        ! conditions. From this, it determines the absorbed power and the
        ! injected power into the gas by the photo-electrons.
        ! i_pah          --> index of the PAH molecule in the array
        ! csa_anion      --> absorption cross section for anion PAHs in cm2
        ! csa_neutral    --> absorption cross section for neutral PAHs in cm2
        ! csa_cation     --> absorption cross section for cation PAHs in cm2
        ! csa_dication   --> absorption cross section for dication PAHs in cm2
        ! nGroups        --> number of radiation groups
        ! solid_angle    --> solid angle subtended by the radiation field in each group in sr
        ! Np             --> number density flux of photons in #/cm2/s
        ! E              --> photon energy in eV (for each group)
        ! Erad           --> photon energy density of each group in erg/cm3 (dinfo%Erad)
        ! Tgas           --> gas temperature in Kelvin
        ! ne             --> electron number density in cm-3
        ! fcharge_pahs   <-- allocatable/assumed-shape vector with the
        !                   fraction of PAH mass in each charge state
        ! Pabs_pah       <-- absorbed power by the PAH molecules in erg/s
        ! Pinj_pah       <-- injected power into the gas by the PAH molecules in erg/s
        ! Prad_pah       <-- radiative cooling power of the PAH molecules into IR in erg/s
        ! Prec_pah       <-- recombination cooling power of the PAH molecules in erg/s

        use constants, only: kB
        implicit none
        integer, intent(in) :: i_pah,nGroups
        real(dp), intent(in) :: local_c, Tgas, ne
        real(dp), dimension(1:nGroups), intent(in) :: Np, E, Erad, solid_angle
        real(dp), dimension(1:nGroups), intent(in) :: csa_anion, csa_neutral, csa_cation, csa_dication
        real(dp), dimension(:), intent(out) :: fcharge_pahs
        real(dp), dimension(1:nGroups), intent(inout) :: Pabs_pah
        real(dp), intent(inout) :: Pinj_pah, Prad_pah, Prec_pah

        integer :: i, Nc, nstates
        real(dp) :: a_pah, yield, F_pe, rad_ani
        real(dp) :: k_det, k_att, k_pe_0, k_pe_1, k_rec_1, k_rec_2
        real(dp) :: IP_anion, IP_neutral, IP_cation
        real(dp) :: f_anion, f_neutral, f_1, f_2, f_total
        real(dp) :: w_n, w_1, w_2
        real(dp) :: f_cat, f_dicat
        real(dp) :: Pinj_local, Prad_local, Prec_local
        real(dp),dimension(1:nGroups) :: Pabs_local
        real(dp),dimension(1:nGroups) :: yield_anion, yield_neutral, yield_cation

        if (all(Np.eq.0d0)) return

        ! 1. Get the PAH molecule details from per-bin properties
        Nc = pahbins_props(i_pah)%nc
        a_pah = pahbins_props(i_pah)%apah

        ! 2. Compute the electron detachment rate for the anion for each group
        IP_anion = ionisation_potential(-1, a_pah)
        k_det = 0.0d0
        do i = 1, nGroups
            if (E(i) .gt. 13.6d0 .and. (.not.pah_pe_nolyman)) cycle ! Ignore ionising photons
            yield_anion(i) = ionisation_yield(Nc,-1,E(i),IP_anion)
            k_det = k_det + ionisation_rate(IP_anion,solid_angle(i)*yield_anion(i)*csa_anion(i),&
                                            Np(i),E(i))
        end do

        ! 3. Compute the electron attachment rate for the neutral PAH
        if (trim(peh_attach_model).eq.'Berne') then
            k_att = attachment_rate_Carelli13(Tgas)
        else if (trim(peh_attach_model).eq.'Tielens') then
            k_att = attachment_rate_Tielens05(Nc)
        else
            write(*,*) 'Error: Unknown electron attachment model for PAHs!'
            stop
        end if

        ! 4. Ionisation rate for neutral PAH
        IP_neutral = ionisation_potential(0, a_pah)
        k_pe_0 = 0.0d0
        do i = 1, nGroups
            if (E(i) .gt. 13.6d0 .and. (.not.pah_pe_nolyman)) cycle ! Ignore ionising photons
            yield_neutral(i) = ionisation_yield(Nc,0,E(i),IP_neutral)
            k_pe_0 = k_pe_0 + ionisation_rate(IP_neutral,solid_angle(i)*yield_neutral(i)*csa_neutral(i),&
                                                Np(i),E(i))
        end do

        ! 5. Recombination rate for cation PAH
        if (trim(peh_attach_model).eq.'Berne') then
            k_rec_1 = recombination_rate_Spitzer(Nc,0,Tgas)
        else if (trim(peh_attach_model).eq.'Tielens') then
            k_rec_1 = recombination_rate_Tielens21(Nc,Tgas)
        else
            write(*,*) 'Error: Unknown recombination model for PAHs!'
            stop
        end if

        ! 6. Recombination rate for dication PAH
        if (trim(peh_attach_model).eq.'Berne') then
            k_rec_2 = recombination_rate_Spitzer(Nc,1,Tgas)
        else if (trim(peh_attach_model).eq.'Tielens') then
            k_rec_2 = recombination_rate_Tielens21(Nc,Tgas)
        else
            write(*,*) 'Error: Unknown recombination model for PAHs!'
            stop
        end if

        ! 7. Ionisation rate for cation PAH
        IP_cation = ionisation_potential(1, a_pah)
        k_pe_1 = 0.0d0
        do i = 1, nGroups
            if (E(i) .gt. 13.6d0 .and. (.not.pah_pe_nolyman)) cycle ! Ignore ionising photons
            yield_cation(i) = ionisation_yield(Nc,1,E(i),IP_cation)
            k_pe_1 = k_pe_1 + ionisation_rate(IP_cation,solid_angle(i)*yield_cation(i)*csa_cation(i),&
                                                Np(i),E(i))
        end do

        ! 8. Compute the equilibrium charge distribution
        if (k_det*k_pe_0*k_pe_1 .gt. 0d0) then
            f_anion = 1d0 / (1d0 + k_det / (k_att*ne) + &
                        k_det * k_pe_0 / (k_att*k_rec_1*ne**2d0) + &
                        k_det * k_pe_0 * k_pe_1 / (k_att*k_rec_1*k_rec_2*(ne*ne*ne)))

            f_neutral = 1d0 / (1d0 + k_att*ne / k_det + k_pe_0 / (k_rec_1*ne) + &
                            k_pe_0 * k_pe_1 / (k_rec_1*k_rec_2*ne**2d0))
        
            f_1 = 1d0 / (1d0 + k_rec_1*ne / k_pe_0 + k_pe_1 / (k_rec_2*ne) + &
                        k_att*k_rec_1*ne**2d0 / (k_det*k_pe_0))
        
            f_2 = 1d0 / (1d0 + k_rec_2*ne / k_pe_1 + k_rec_1*k_rec_2*ne**2d0 / (k_pe_0*k_pe_1) + &
                        k_att*k_rec_1*k_rec_2*(ne*ne*ne)/(k_det*k_pe_0*k_pe_1))
        else
            ! No (or too weak) photo-ionisation: the same equilibrium without 0/0 and x/0
            w_n = k_det / (k_att*ne)
            w_1 = w_n * k_pe_0 / (k_rec_1*ne)
            w_2 = w_1 * k_pe_1 / (k_rec_2*ne)
            f_anion = 1d0 / (1d0 + w_n + w_1 + w_2)
            f_neutral = w_n * f_anion
            f_1 = w_1 * f_anion
            f_2 = w_2 * f_anion
        end if

        ! 9. Normalise the fractions
        f_total = f_anion + f_neutral + f_1 + f_2
        nstates = pahbins_props(i_pah)%ncharge_states
        fcharge_pahs(:) = 0d0
        fcharge_pahs(1) = f_anion / f_total
        fcharge_pahs(2) = f_neutral / f_total
        if (nstates >= 3) fcharge_pahs(3) = f_1 / f_total
        if (nstates >= 4) fcharge_pahs(4) = f_2 / f_total
        f_cat = 0d0
        f_dicat = 0d0
        if (nstates >= 3) f_cat = fcharge_pahs(3)
        if (nstates >= 4) f_dicat = fcharge_pahs(4)

        ! 10. Compute the absorbed power by the PAH molecule
        Pabs_local(:) = 0d0
        do i = 1, nGroups
            if (E(i) .gt. 13.6d0 .and. (.not.pah_pe_nolyman)) cycle ! Ignore ionising photons
            F_pe = Erad(i) ! [erg/cm3]
            Pabs_local(i) = Pabs_local(i) + power_absorbed(solid_angle(i)*csa_anion(i), F_pe) * fcharge_pahs(1)
            Pabs_local(i) = Pabs_local(i) + power_absorbed(solid_angle(i)*csa_neutral(i), F_pe) * fcharge_pahs(2)
            Pabs_local(i) = Pabs_local(i) + power_absorbed(solid_angle(i)*csa_cation(i), F_pe) * f_cat
            Pabs_local(i) = Pabs_local(i) + power_absorbed(solid_angle(i)*csa_dication(i), F_pe) * f_dicat
            Pabs_pah(i) = Pabs_pah(i) + Pabs_local(i) ! [erg/s]
        end do

        ! 11. Compute the injected power into the gas by photo-electrons
        Pinj_local = 0.0d0
        do i = 1, nGroups
            if (E(i) .gt. 13.6d0 .and. (.not.pah_pe_nolyman)) cycle ! Ignore ionising photons
            Pinj_local = Pinj_local + power_injected(solid_angle(i)*yield_anion(i)*csa_anion(i),&
                                                 IP_anion, E(i), Np(i)) * fcharge_pahs(1)
            Pinj_local = Pinj_local + partition_coeff * power_injected(solid_angle(i)*yield_neutral(i)*csa_neutral(i),&
                                                                    IP_neutral, E(i), Np(i)) * fcharge_pahs(2)
            Pinj_local = Pinj_local + partition_coeff * power_injected(solid_angle(i)*yield_cation(i)*csa_cation(i),&
                                                                    IP_cation, E(i), Np(i)) * f_cat
        end do
        Pinj_pah = Pinj_pah + Pinj_local ! [erg/s]

        ! 12. Compute the radiative cooling power of the PAH molecule
        Prad_pah = Prad_pah + max(sum(Pabs_local) - Pinj_local,0d0)

        ! 13. Compute the recombination cooling power of the PAH molecule
        Prec_local = k_att * fcharge_pahs(2) + &
                   k_rec_1 * f_cat + &
                   k_rec_2 * f_dicat
        Prec_pah = Prec_pah + Prec_local * ne * (1.5d0 * kB * Tgas) ! Convert to erg/s

    end subroutine compute_pah_peh_equilibrium

    pure subroutine pah_eqw_cell(tab, x, i, t, side)
        ! The cell of x in the equally spaced 1D table tab as interpolate1D_eqw finds it (locate_eqw):
        ! side -1, x at or below the first node; +1, at or above the last; 0, in cell i at weight t
        type(DustTable), intent(in) :: tab
        real(dp), intent(in) :: x
        integer, intent(out) :: i, side
        real(dp), intent(out) :: t
        integer :: n
        n = tab%npts(1)
        i = 1
        t = 0d0
        side = 0
        if (x <= tab%tab1d(1,1)) then
            side = -1
        else if (x >= tab%tab1d(n,1)) then
            side = 1
        else
            i = int((x - tab%tab1d(1,1)) * tab%inv_dx(1)) + 1
            if (i < 1) i = 1
            if (i >= n) i = n - 1
            t = (x - tab%tab1d(i,1)) * tab%inv_dx(1)
        end if
    end subroutine pah_eqw_cell

    pure real(dp) function pah_eqw_val(tab, i, t, side)
        ! The value of the 1D table tab in the cell of pah_eqw_cell (that of interpolate1D_eqw)
        type(DustTable), intent(in) :: tab
        integer, intent(in) :: i, side
        real(dp), intent(in) :: t
        if (side < 0) then
            pah_eqw_val = tab%tab1d(1,2)
        else if (side > 0) then
            pah_eqw_val = tab%tab1d(tab%npts(1),2)
        else
            pah_eqw_val = (1.0d0 - t) * tab%tab1d(i,2) + t * tab%tab1d(i+1,2)
        end if
    end function pah_eqw_val

    subroutine interpolate_pah_charge_all(npah_in,G0,ne,Tgas,fcharge_pahs)
        ! interpolate_pah_charge_equilibrium of the PAH bins 1..npah_in at one (G0, ne, Tgas): log10 gamma once
        implicit none
        integer, intent(in) :: npah_in
        real(dp), intent(in) :: G0, ne, Tgas
        real(dp), dimension(:,:), intent(out) :: fcharge_pahs
        real(dp) :: gamma, lg
        integer :: ii
        gamma = max(G0,1d-6) * sqrt(Tgas) / max(ne,1d-20)
        lg = log10(gamma)
        do ii = 1, npah_in
            call interpolate_pah_charge_equilibrium(ii,G0,ne,Tgas,fcharge_pahs(:,ii),lgam_in=lg)
        end do
    end subroutine interpolate_pah_charge_all

    subroutine interpolate_pah_peh_all(npah_in,G0,ne,Tgas,fcharge_pahs,Pabs_pah,Pinj_pah,Prad_pah,Prec_pah)
        ! interpolate_pah_peh_equilibrium of the PAH bins 1..npah_in at one (G0, ne, Tgas): log10 gamma and
        ! (peh_attach_model Berne) the electron attachment rate once
        implicit none
        integer, intent(in) :: npah_in
        real(dp), intent(in) :: G0, ne, Tgas
        real(dp), dimension(:,:), intent(out) :: fcharge_pahs
        real(dp), dimension(:), intent(out) :: Pabs_pah, Pinj_pah, Prad_pah, Prec_pah
        real(dp) :: gamma, lg, katt
        integer :: ii
        gamma = max(G0,1d-6) * sqrt(Tgas) / max(ne,1d-20)
        lg = log10(gamma)
        if (trim(peh_attach_model).eq.'Berne') then
            katt = attachment_rate_Carelli13(Tgas)
            do ii = 1, npah_in
                call interpolate_pah_peh_equilibrium(ii,G0,ne,Tgas,fcharge_pahs(:,ii),Pabs_pah(ii),Pinj_pah(ii), &
                                                     Prad_pah(ii),Prec_pah(ii),lgam_in=lg,katt_in=katt)
            end do
        else
            do ii = 1, npah_in
                call interpolate_pah_peh_equilibrium(ii,G0,ne,Tgas,fcharge_pahs(:,ii),Pabs_pah(ii),Pinj_pah(ii), &
                                                     Prad_pah(ii),Prec_pah(ii),lgam_in=lg)
            end do
        end if
    end subroutine interpolate_pah_peh_all

    subroutine interpolate_pah_charge_equilibrium(i_pah,G0,ne,Tgas,fcharge_pahs,lgam_in)

        ! This subroutine interpolates only the equilibrium PAH charge
        ! distribution for a given PAH molecule based on local G0, ne and Tgas.
        ! lgam_in (optional): log10 gamma of these G0, ne, Tgas, computed as here (interpolate_pah_charge_all)
        use amr_commons, only: myid
        implicit none
        integer, intent(in) :: i_pah
        real(dp), intent(in) :: G0, ne, Tgas
        real(dp), dimension(:), intent(out) :: fcharge_pahs
        real(dp), intent(in), optional :: lgam_in

        integer :: nstates, nstates_interp, istate, idx_gamma, ic, side
        real(dp) :: gamma, f_total, lg, w

        if (present(lgam_in)) then
            lg = lgam_in
        else
            gamma = max(G0,1d-6) * sqrt(Tgas) / max(ne,1d-20) ! Avoid division by zero or very small numbers
            lg = log10(gamma)
        end if
        nstates = pahbins_props(i_pah)%ncharge_states
        nstates_interp = min(nstates, 4)
        fcharge_pahs(:) = 0d0
        if (.not. allocated(pahbins_props(i_pah)%fcharge_tab)) then
            if (myid == 1) write(*,*) 'Error: PAH fcharge tables not allocated for PAH bin ', i_pah
            call clean_stop
        end if
        idx_gamma = -1
        do istate = 1, nstates_interp
            if (.not. pahbins_props(i_pah)%fcharge_tab(istate)%initialised) then
                if (myid == 1) write(*,*) 'Error: PAH fcharge table not initialised for PAH bin ', i_pah, ', state ', istate
                call clean_stop
            end if
        end do
        if (pahbins_props(i_pah)%fcharge_tab(1)%eqw .and. pahbins_props(i_pah)%fcharge_tab(1)%ndim == 1) then
            ! the tables share one axis (init_pah_peh_tables): one cell, as the hinted calls find it
            call pah_eqw_cell(pahbins_props(i_pah)%fcharge_tab(1), lg, ic, w, side)
            do istate = 1, nstates_interp
                fcharge_pahs(istate) = pah_eqw_val(pahbins_props(i_pah)%fcharge_tab(istate), ic, w, side)
            end do
        else
            do istate = 1, nstates_interp
                call pahbins_props(i_pah)%fcharge_tab(istate)%interpolate(lg, fcharge_pahs(istate), idx_gamma)
            end do
        end if
        f_total = sum(fcharge_pahs(:))
        if (f_total > 0d0) fcharge_pahs(:) = fcharge_pahs(:) / f_total
    end subroutine interpolate_pah_charge_equilibrium

    subroutine interpolate_pah_peh_equilibrium(i_pah,G0,ne,Tgas,&
                                                fcharge_pahs,Pabs_pah,&
                                                Pinj_pah,Prad_pah,Prec_pah,lgam_in,katt_in)

        ! This subroutine interpolates the PAH photoelectric heating equilibrium
        ! conditions for a given PAH molecule based on the local G0, ne and Tgas.
        ! i_pah          --> index of the PAH molecule in the array
        ! G0             --> local G0 value (Habing units)
        ! ne             --> electron number density in cm-3
        ! Tgas           --> gas temperature in Kelvin
        ! fcharge_pahs   <-- allocatable/assumed-shape array with the fraction of PAH
        !                     mass in each charge state
        ! Pabs_pah       <-- absorbed power by the PAH [erg/s]
        ! Pinj_pah       <-- injected power into the gas [erg/s]
        ! Prad_pah       <-- radiative cooling power of the PAH [erg/s]
        ! Prec_pah       <-- recombination cooling power of the PAH [erg/s]
        ! lgam_in, katt_in (optional): log10 gamma and the attachment rate of these G0, ne, Tgas, computed as
        !                     here (interpolate_pah_peh_all)
        use amr_commons, only: myid
        use constants, only: kB
        implicit none
        integer, intent(in) :: i_pah
        real(dp), intent(in) :: G0, ne, Tgas
        real(dp), dimension(:), intent(out) :: fcharge_pahs
        real(dp), intent(out),optional :: Pabs_pah, Pinj_pah, Prad_pah, Prec_pah
        real(dp), intent(in), optional :: lgam_in, katt_in

        integer :: Nc, nstates, nstates_interp, istate, idx_gamma, idx_gamma_fcharge, ic, side
        real(dp) :: eff,gamma,f_total,lg,w
        real(dp) :: k_att, k_rec_1, k_rec_2
        real(dp) :: f_cat, f_dicat
        logical :: one_cell, berne

        ! 1. Get the interpolated value for the PAH PE efficiency
        if (present(lgam_in)) then
            lg = lgam_in
        else
            gamma = max(G0,1d-6) * sqrt(Tgas) / max(ne,1d-20) ! Avoid division by zero or very small numbers
            lg = log10(gamma)
        end if
        if ((.not. pahbins_props(i_pah)%peh_eff_tab%initialised) .or. &
            (.not. pahbins_props(i_pah)%peh_pabs_tab%initialised)) then
            if (myid == 1) write(*,*) 'Error: PAH PEH tables not initialised for PAH bin ', i_pah
            call clean_stop
        end if
        ! the bin's tables share one axis (init_pah_peh_tables): one cell, as the hinted calls find it
        one_cell = pahbins_props(i_pah)%peh_eff_tab%eqw .and. pahbins_props(i_pah)%peh_eff_tab%ndim == 1
        ic = 1
        w = 0d0
        side = 0
        if (one_cell) call pah_eqw_cell(pahbins_props(i_pah)%peh_eff_tab, lg, ic, w, side)

        idx_gamma = -1
        if (one_cell) then
            eff = pah_eqw_val(pahbins_props(i_pah)%peh_eff_tab, ic, w, side)
        else
            call pahbins_props(i_pah)%peh_eff_tab%interpolate(lg, eff, idx_gamma)
        end if
        eff = exp(eff * ln10) ! Convert back to linear scale

        ! 2. Get the interpolated value for the PAH absorption power (almost independent of gamma)
        if (one_cell) then
            Pabs_pah = pah_eqw_val(pahbins_props(i_pah)%peh_pabs_tab, ic, w, side)
        else
            call pahbins_props(i_pah)%peh_pabs_tab%interpolate(lg, Pabs_pah, idx_gamma)
        end if
        ! Scale by the value of G0 and the number density of PAHs
        ! NOTE: Convert G0 to the Mathis ISRF by dividing by 1.13 (see Mathis et al. 1983)
        if (present(Pabs_pah)) then
            Pabs_pah = exp(Pabs_pah * ln10) * (G0 / 1.13d0) ! [erg/s]
        end if
        ! 3. Get the injected power into the gas by the PAH molecules
        if (present(Pinj_pah)) then
            Pinj_pah = eff * Pabs_pah ! [erg/s]
        end if

        ! 4. The radiative cooling power of the PAH molecules
        !    is just the absorbed power minus the injected power
        if (present(Prad_pah)) then
            Prad_pah = max(Pabs_pah - Pinj_pah, 0d0) ! [erg/s]
        end if

        ! 6. Get the interpolated value for the PAH charges
        nstates = pahbins_props(i_pah)%ncharge_states
        nstates_interp = min(nstates,4)
        fcharge_pahs(:) = 0d0
        if (.not. allocated(pahbins_props(i_pah)%fcharge_tab)) then
            if (myid == 1) write(*,*) 'Error: PAH fcharge tables not allocated for PAH bin ', i_pah
            call clean_stop
        end if
        idx_gamma_fcharge = -1
        do istate = 1, nstates_interp
            if (.not. pahbins_props(i_pah)%fcharge_tab(istate)%initialised) then
                if (myid == 1) write(*,*) 'Error: PAH fcharge table not initialised for PAH bin ', i_pah, ', state ', istate
                call clean_stop
            end if
            if (one_cell) then
                fcharge_pahs(istate) = pah_eqw_val(pahbins_props(i_pah)%fcharge_tab(istate), ic, w, side)
            else
                call pahbins_props(i_pah)%fcharge_tab(istate)%interpolate(lg, fcharge_pahs(istate), idx_gamma_fcharge)
            end if
        end do
        f_total = sum(fcharge_pahs(:))
        if (f_total > 0d0) fcharge_pahs(:) = fcharge_pahs(:) / f_total
        f_cat = 0d0
        f_dicat = 0d0
        if (nstates >= 3) f_cat = fcharge_pahs(3)
        if (nstates >= 4) f_dicat = fcharge_pahs(4)
        
        ! 7. Compute the recombination cooling power of the PAH molecules
        if (present(Prec_pah)) then
            Nc = pahbins_props(i_pah)%nc
            ! the model, compared once
            berne = trim(peh_attach_model).eq.'Berne'
            if (.not. berne .and. trim(peh_attach_model).ne.'Tielens') then
                write(*,*) 'Error: Unknown electron attachment model for PAHs!'
                stop
            end if
            if (berne) then
                if (present(katt_in)) then
                    k_att = katt_in
                else
                    k_att = attachment_rate_Carelli13(Tgas)
                end if
                k_rec_1 = recombination_rate_Spitzer(Nc,0,Tgas)
                k_rec_2 = recombination_rate_Spitzer(Nc,1,Tgas)
            else
                k_att = attachment_rate_Tielens05(Nc)
                k_rec_1 = recombination_rate_Tielens21(Nc,Tgas)
                k_rec_2 = recombination_rate_Tielens21(Nc,Tgas)
            end if
            Prec_pah = k_att * fcharge_pahs(2) + &
                    k_rec_1 * f_cat + &
                    k_rec_2 * f_dicat
            Prec_pah = Prec_pah * ne * (1.5d0 * kB * Tgas)! [erg/s]
        end if
    end subroutine interpolate_pah_peh_equilibrium
    
end module pah_photoelectric_heating