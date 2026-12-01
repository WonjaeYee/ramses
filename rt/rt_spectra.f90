! These are modules for reading, integrating and interpolating RT-relevant
! values from spectral tables, specifically SED (spectral energy
! distrbution) tables for stellar particle sources, as functions of age
! and metallicity, and UV-spectrum tables, as functions of redshift.
! The modules are:
! spectrum_integrator_module
!    For dealing with the integration of spectra in general
! SED_module
!    For dealing with the SED data
! UV_module
!    For dealing with the UV data
!_________________________________________________________________________

!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
! Module for integrating a wavelength-dependent spectrum
!_________________________________________________________________________
!
MODULE spectrum_integrator_module
!_________________________________________________________________________
  use amr_parameters,only:dp
#ifdef RTZ
  use cross_sections_module, only: getCrosssection_rtz
#endif
  implicit none

  PUBLIC integrateSpectrum, f1, fLambda, fdivLambda, fSig, fSigLambda,   &
         fSigdivLambda, trapz1
#ifdef RTZ
  PUBLIC fLambda_dust, fSigLambda_dust
#endif

  PRIVATE   ! default

#ifdef RTZ
  logical :: bare_gr_s_dust_loaded = .false.
  ! The zubko2004_bare_gr_s_cross_sections.dat shipped in data_dir has 1000
  ! wavelengths (its header says so, and 1046 lines - 46 of header = 1000).
  ! At 400 the table was truncated at 2491 A, so getCrosssection_BARE_GR_S_DUST
  ! clamped every redder query to the 2491 A value -- ~25x too much absorption
  ! at 2 um.  Ionizing groups were unaffected; IR/optical dust heating and
  ! radiation pressure were not.
  integer, parameter :: bare_gr_s_nwav = 1000
  real(kind=8), dimension(bare_gr_s_nwav) :: bare_gr_s_wav
  real(kind=8), dimension(bare_gr_s_nwav) :: bare_gr_s_cabs
  real(kind=8), dimension(bare_gr_s_nwav) :: bare_gr_s_csca
  real(kind=8), dimension(bare_gr_s_nwav) :: bare_gr_s_csrp
  real(kind=8), dimension(bare_gr_s_nwav) :: bare_gr_s_log_wav
  real(kind=8), dimension(bare_gr_s_nwav) :: bare_gr_s_log_cabs
  real(kind=8), dimension(bare_gr_s_nwav) :: bare_gr_s_log_csca
  real(kind=8), dimension(bare_gr_s_nwav) :: bare_gr_s_log_csrp
#endif

CONTAINS

!*************************************************************************
FUNCTION integrateSpectrum(X, Y, N, e0, e1, species, ion, func)

! Integrate spectral weighted function in energy interval [e0,e1]
! X      => Wavelengths [angstrom]
! Y      => Spectral luminosity per angstrom at wavelenghts [XX A-1]
! N      => Length of X and Y
! e0,e1  => Integrated interval [eV]
! species=> ion species, used as an argument in fx
! func   => Function which is integrated (of X, Y, species)
!-------------------------------------------------------------------------
  use amr_commons,only:myid
  use constants,only:c_cgs, eV2erg, hplanck
  real(kind=8):: integrateSpectrum, X(N), Y(N), e0, e1
  integer :: N, species, ion
  interface
     real(kind=8) function func(wavelength,intensity,species,ion)
       use amr_parameters,only:dp
       real(kind=8)::wavelength,intensity
       integer::species, ion
     end function func
  end interface!----------------------------------------------------------
  real(kind=8),dimension(:),allocatable:: xx, yy, f
  real(dp):: la0, la1
  integer :: i
  !logical,optional::doPrint
!-------------------------------------------------------------------------
  integrateSpectrum=0.
  if(N .le. 2) RETURN
  ! Convert energy interval to wavelength interval
  la0 = X(1) ; la1 = X(N)
  if(e1.gt.0) la0 = max(la0, 1d8 * hplanck * c_cgs / e1 / eV2erg)
  if(e0.gt.0) la1 = min(la1, 1d8 * hplanck * c_cgs / e0 / eV2erg)
  if(la0 .ge. la1) then
     if(myid==1) print*,'The energy limits do not overlap with SED range, so stopping'
     call clean_stop
  endif
  ! If we get here, the [la0, la1] inverval is completely within X
  allocate(xx(N)) ; allocate(yy(N)) ; allocate(f(N))
  xx =  la0   ;   yy =  0.   ;   f = 0.
  i=2
  do while ( i.lt.N .and. X(i).le.la0 )
     i = i+1                      !              Below wavelength interval
  enddo                           !   X(i) is now the first entry .gt. la0
  ! Interpolate to value at la0
  yy(i-1) = Y(i-1) + (xx(i-1)-X(i-1))*(Y(i)-Y(i-1))/(X(i)-X(i-1))
  f(i-1)  = func(xx(i-1), yy(i-1), species, ion)
  do while ( i.lt.N .and. X(i).le.la1 )              ! Now within interval
     xx(i) = X(i) ; yy(i) = Y(i) ; f(i) = func(xx(i),yy(i),species,ion)
     i = i+1
  enddo                          ! i=N or X(i) is the first entry .gt. la1
  xx(i:) = la1                   !             Interpolate to value at la1
  yy(i) = Y(i-1) + (xx(i)-X(i-1))*(Y(i)-Y(i-1))/(X(i)-X(i-1))
  f(i)  = func(xx(i),yy(i),species,ion)

  !if(present(doPrint)) then
  !   if(doprint) then
  !      write(*,*) e0,e1,la0,la1,N
  !      write(*,*) '***************'
  !      do i=1,N
  !         write(*,*) xx(i),f(i),yy(i)
  !      end do
  !      stop
  !   endif
  !endif

  integrateSpectrum = trapz1(xx,f,i)
  deallocate(xx) ; deallocate(yy) ; deallocate(f)

END FUNCTION integrateSpectrum

!*************************************************************************
! FUNCTIONS FOR USE WITH integrateSpectrum:
! lambda  => wavelengths in Angstrom
! f       => function of wavelength (a spectrum in some units)
! species => 1=HI, 2=HeI or 3=HeII
!_________________________________________________________________________
FUNCTION f1(lambda, f, species, ion)
  real(kind=8) :: f1, lambda, f
  integer :: species, ion
  f1 = f
END FUNCTION f1

FUNCTION fLambda(lambda, f, species, ion)
  real(kind=8):: fLambda, lambda, f
  integer :: species, ion
  fLambda = f * lambda
END FUNCTION fLambda

FUNCTION fdivLambda(lambda, f, species, ion)
  real(kind=8):: fdivlambda, lambda, f
  integer :: species, ion
  fdivLambda = f / lambda
END FUNCTION fdivLambda

FUNCTION fSig(lambda, f, species, ion)
  real(kind=8):: fSig, lambda, f
  integer :: species, ion
#ifdef RTZ
  fSig = f * getCrosssection_rtz(lambda, species, ion)
#else
  fSig = f * getCrosssection(lambda, species)
#endif
END FUNCTION fSig

FUNCTION fSigLambda(lambda, f, species, ion)
  real(kind=8):: fSigLambda, lambda, f
  integer :: species, ion
#ifdef RTZ
  fSigLambda = f * lambda * getCrosssection_rtz(lambda, species, ion)
#else
  fSigLambda = f * lambda * getCrosssection(lambda, species)
#endif
END FUNCTION fSigLambda

FUNCTION fSigdivLambda(lambda, f, species, ion)
  real(kind=8):: fSigdivLambda, lambda, f
  integer :: species, ion
#ifdef RTZ
  fSigdivLambda = f / lambda * getCrosssection_rtz(lambda, species, ion)
#else
  fSigdivLambda = f / lambda * getCrosssection(lambda, species)
#endif
END FUNCTION fSigdivLambda

#ifdef RTZ
FUNCTION fLambda_dust(lambda, f, species, ion)
  real(kind=8):: fLambda_dust, lambda, f
  integer :: species, ion
  fLambda_dust = f * lambda
END FUNCTION fLambda_dust

FUNCTION fSigLambda_dust(lambda, f, species, ion)
  real(kind=8):: fSigLambda_dust, lambda, f
  integer :: species, ion
  fSigLambda_dust = f * lambda * getCrosssection_BARE_GR_S_DUST(lambda,species)
END FUNCTION fSigLambda_dust
#endif
!_________________________________________________________________________

!*************************************************************************
FUNCTION trapz1(X,Y,N,cum)

! Integrates function Y(X) along the whole interval 1..N, using a very
! simple staircase method and returns the result.
! Optionally, the culumative integral is returned in the cum argument.
!-------------------------------------------------------------------------
  integer :: N,i
  real(kind=8):: trapz1
  real(kind=8):: X(N),Y(N)
  real(kind=8),optional::cum(N)
  real(kind=8),allocatable::cumInt(:)
!-------------------------------------------------------------------------
  trapz1=0.
  if (N.le.1) RETURN
  allocate(cumInt(N))
  cumInt(:)=0d0
  do i=2,N
     cumInt(i)= cumInt(i-1) + abs(X(i)-X(i-1)) * (Y(i)+Y(i-1)) / 2d0
  end do
  trapz1 = cumInt(N)
  if(present(cum)) cum=cumInt
  deallocate(cumInt)
END FUNCTION trapz1

!*************************************************************************
#ifndef RTZ
FUNCTION getCrosssection(lambda, species)

! Gives an atom-photon cross-section of given species at given wavelength,
! as given by Hui and Gnedin (1997) for HI and He, and Abel97 for H2.
! lambda  => Wavelength in angstrom
! species => ixHI (H2), ixHII (HI), ixHeII (HeI) or ixHeIII (HeII)
! returns :  photoionization or photodissociation cross-section in cm^2
!------------------------------------------------------------------------
  use rt_parameters,only:ionEvs, ixHI, ixHII, ixHeII, ixHeIII
  use constants,only:c_cgs, eV2erg, hplanck
  real(kind=8)      :: lambda, getCrosssection
  integer           :: species
  real(kind=8)      :: E0=1., cs0=0., P=1., ya=1., yw=0., y0=0., y1=1.
  real(kind=8)      :: E, x, y
!------------------------------------------------------------------------
  E = hplanck * c_cgs/(lambda*1d-8) / eV2erg         ! photon energy in eV
  if ( E .lt. ionEvs(species) ) then            ! below ionization energy
     getCrosssection=0.
     RETURN
  endif
  if(species .eq. ixHI) then ! H2 ionization cs, Abel1997 eqn A24
    getCrosssection = 0.
    if(E .ge. 11.2  .and. E .lt. 13.6) getCrosssection=2.1d-19!Sternberg2014
    if(E .ge. 15.42 .and. E .lt. 16.5) getCrosssection=6.2e-18*E-9.4e-17
    if(E .ge. 16.5  .and. E .lt. 17.7) getCrosssection=1.4e-18*E-1.48e-17
    if(E .ge. 17.7) getCrosssection=2.5e-14*E**(-2.71)
    RETURN
  endif
  if(species .eq. ixHII) then ! HI
     E0 = 4.298d-1 ; cs0 = 5.475d-14  ; P  = 2.963
     ya = 32.88    ; yw  = 0          ; y0 = 0         ; y1 = 0
  endif
  if(species .eq. ixHeII) then ! HeI
     E0 = 1.361d1  ; cs0 = 9.492d-16  ; P  = 3.188
     ya = 1.469    ; yw  = 2.039      ; y0 = 0.4434    ; y1 = 2.136
  endif
  if(species .eq. ixHeIII) then ! HeII
     E0 = 1.720    ; cs0 = 1.369d-14  ; P  = 2.963
     ya = 32.88    ; yw  = 0          ; y0 = 0         ; y1 = 0
  endif
  x = E/E0 - y0
  y = sqrt(x**2+y1**2)

  getCrosssection = &
       cs0 * ((x-1.)**2 + yw**2) * y**(0.5*P-5.5)/(1.+sqrt(y/ya))**P
END FUNCTION getCrosssection
#endif

#ifdef RTZ
SUBROUTINE load_bare_gr_s_dust()
  use amr_commons, only: myid
  use hydro_parameters, only: data_dir
  implicit none
  integer :: i, ierr
  logical :: file_exists
  character(len=512) :: filepath

  filepath = trim(data_dir) // '/zubko2004_bare_gr_s_cross_sections.dat'
  inquire(file=trim(filepath), exist=file_exists)
  if (.not. file_exists) then
     filepath = trim(data_dir) // 'zubko2004_bare_gr_s_cross_sections.dat'
     inquire(file=trim(filepath), exist=file_exists)
  endif
  if (.not. file_exists) then
     filepath = 'zubko2004_bare_gr_s_cross_sections.dat'
     inquire(file=trim(filepath), exist=file_exists)
  endif
  if (.not. file_exists) then
     filepath = '../zubko2004_bare_gr_s_cross_sections.dat'
     inquire(file=trim(filepath), exist=file_exists)
  endif
  if (.not. file_exists) then
     if (myid == 1) then
        write(*,*) "ERROR: zubko2004_bare_gr_s_cross_sections.dat not found!"
        write(*,*) "Tried:"
        write(*,*) "  " // trim(data_dir) // "/zubko2004_bare_gr_s_cross_sections.dat"
        write(*,*) "  ./zubko2004_bare_gr_s_cross_sections.dat"
        write(*,*) "  ../zubko2004_bare_gr_s_cross_sections.dat"
     endif
     call clean_stop
  endif

  open(unit=10, file=trim(filepath), status='old', form='formatted', iostat=ierr)
  if (ierr /= 0) then
     if (myid == 1) write(*,*) "ERROR: Could not open " // trim(filepath)
     call clean_stop
  endif

  ! Skip header (46 lines)
  do i = 1, 46
     read(10, *, iostat=ierr)
     if (ierr /= 0) then
        if (myid == 1) write(*,*) "ERROR: Error reading header of " // trim(filepath)
        close(10)
        call clean_stop
     endif
  end do

  ! Read data
  do i = 1, bare_gr_s_nwav
     read(10, *, iostat=ierr) bare_gr_s_wav(i), bare_gr_s_cabs(i), bare_gr_s_csca(i), bare_gr_s_csrp(i)
     if (ierr /= 0) then
        if (myid == 1) write(*,*) "ERROR: Error reading line", i + 46, " of " // trim(filepath)
        close(10)
        call clean_stop
     endif
  end do

  close(10)

  ! Precompute logs
  do i = 1, bare_gr_s_nwav
     bare_gr_s_log_wav(i) = log10(bare_gr_s_wav(i))
     if (bare_gr_s_cabs(i) > 0.d0) then
        bare_gr_s_log_cabs(i) = log10(bare_gr_s_cabs(i))
     else
        bare_gr_s_log_cabs(i) = -50.d0
     endif
     if (bare_gr_s_csca(i) > 0.d0) then
        bare_gr_s_log_csca(i) = log10(bare_gr_s_csca(i))
     else
        bare_gr_s_log_csca(i) = -50.d0
     endif
     if (bare_gr_s_csrp(i) > 0.d0) then
        bare_gr_s_log_csrp(i) = log10(bare_gr_s_csrp(i))
     else
        bare_gr_s_log_csrp(i) = -50.d0
     endif
  end do

  bare_gr_s_dust_loaded = .true.
END SUBROUTINE load_bare_gr_s_dust

FUNCTION getCrosssection_BARE_GR_S_DUST(lambda,species)
  ! Reads and interpolates the effective dust cross sections
  ! for the BARE-GR-S model from zubko2004_bare_gr_s_cross_sections.dat.
  ! species = 1 or other value => Absorption cross section (C_abs)
  ! species = 2 => Radiation-pressure scattering cross section ((1-g)*C_sca)
  ! species = 3 => Radiation-pressure total cross section (C_abs + (1-g)*C_sca)
  ! lambda is assumed to be in angstroms
  ! Returns the cross section in cm^2 / H
  implicit none
  real(kind=8)      :: lambda, getCrosssection_BARE_GR_S_DUST
  integer           :: species
  integer           :: low, high, mid, k, opt
  real(kind=8)      :: t, log_val

  if (.not. bare_gr_s_dust_loaded) then
     call load_bare_gr_s_dust()
  endif

  opt = species
  if (opt /= 2 .and. opt /= 3) opt = 1

  if (lambda <= bare_gr_s_wav(1)) then
     if (opt == 1) then
        getCrosssection_BARE_GR_S_DUST = bare_gr_s_cabs(1)
     else if (opt == 2) then
        getCrosssection_BARE_GR_S_DUST = bare_gr_s_csca(1)
     else
        getCrosssection_BARE_GR_S_DUST = bare_gr_s_csrp(1)
     endif
  else if (lambda >= bare_gr_s_wav(bare_gr_s_nwav)) then
     if (opt == 1) then
        getCrosssection_BARE_GR_S_DUST = bare_gr_s_cabs(bare_gr_s_nwav)
     else if (opt == 2) then
        getCrosssection_BARE_GR_S_DUST = bare_gr_s_csca(bare_gr_s_nwav)
     else
        getCrosssection_BARE_GR_S_DUST = bare_gr_s_csrp(bare_gr_s_nwav)
     endif
  else
     low = 1
     high = bare_gr_s_nwav
     do while (high - low > 1)
        mid = (low + high) / 2
        if (bare_gr_s_wav(mid) <= lambda) then
           low = mid
        else
           high = mid
        endif
     end do
     k = low
     t = (log10(lambda) - bare_gr_s_log_wav(k)) / (bare_gr_s_log_wav(k+1) - bare_gr_s_log_wav(k))
     if (opt == 1) then
        log_val = bare_gr_s_log_cabs(k) + t * (bare_gr_s_log_cabs(k+1) - bare_gr_s_log_cabs(k))
     else if (opt == 2) then
        log_val = bare_gr_s_log_csca(k) + t * (bare_gr_s_log_csca(k+1) - bare_gr_s_log_csca(k))
     else
        log_val = bare_gr_s_log_csrp(k) + t * (bare_gr_s_log_csrp(k+1) - bare_gr_s_log_csrp(k))
     endif
     getCrosssection_BARE_GR_S_DUST = 10.d0**log_val
  endif

END FUNCTION getCrosssection_BARE_GR_S_DUST
#endif

END MODULE spectrum_integrator_module

!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
! Module for Stellar Energy Distribution table.
!_________________________________________________________________________
!
MODULE SED_module
!_________________________________________________________________________
  use amr_parameters,only:dp
  use rt_parameters,only:nGroups
#ifdef CALIMA
  use dust_commons,only:group_csa_dust,group_css_dust,group_csr_dust,group_csrat_dust, &
                      group_csa_pah, group_css_pah, group_csr_pah, att_len_dust
  use dust_optics,only:flaLambda_dust,fRATLambda_dust,fAbsLambda_dust, &
                      fScLambda_dust,fRpLambda_dust,fAbsLambda_pah, &
                      fScLambda_pah,fRpLambda_pah
#endif
  implicit none

  PUBLIC nSEDgroups                                                      &
      , init_SED_table, inp_SED_table, update_SED_group_props            &
      , update_star_RT_feedback, star_RT_feedback
#ifdef CALIMA
   PUBLIC getSEDla_dust, getSEDcsa_dust, getSEDcss_dust, getSEDcsr_dust  &
   , getSEDcsrat_dust, getSEDcsa_pah, getSEDcss_pah, getSEDcsr_pah
#endif
#ifdef RTZ
  PUBLIC initialize_cross_sections_from_blackbody &
        ,initialize_group_energies_from_blackbody
#ifdef INDIVIDUAL_SINK_STARS
  PUBLIC init_popIII_table, interpolate_popIII_table, get_popIII_temp_from_mass
  ! the Pop III photon table is built when the first Pop III sink needs it (sink_rt_feedback)
  logical, PUBLIC :: popIII_table_ready=.false.
  PUBLIC init_popII_stellar_properties, init_popII_table, interpolate_popII_table
  PUBLIC interpolate_popII_age
#endif
#endif
  PRIVATE   ! default

  ! Light properties for different spectral energy distributions----------
  integer::nSEDgroups=nGroups         ! Default: All groups are SED groups
  integer::SED_nA, SED_nZ=8           ! Number of age bins and Z bins
  ! Age and z logarithmic intervals and lowest values:
  real(dp),parameter::SED_dlgA=0.02d0
  real(dp)::SED_dlgZ
  real(dp)::SED_lgA0, SED_lgZ0
  real(dp),allocatable,dimension(:)::SED_ages,SED_zeds![Gyr],[m_met/m_gas]
  ! SED_table: iAges, imetallicities, igroups, properties
  !                                         (Lum, Lum-acc, egy, csn, cse).
  ! Lum is photons per sec per solar mass (eV per sec per solar mass in
  ! the case of SED_isEgy=true). Lum-acc is accumulated lum.
  real(dp),pointer,contiguous,dimension(:,:,:,:)::SED_table=>null()   ! node-shared with shared_tables
#ifdef RTZ
  real(dp),allocatable,dimension(:,:,:,:)::SED_table_dust
#endif
  ! ----------------------------------------------------------------------

#ifdef INDIVIDUAL_SINK_STARS
  ! Tables of Pop III star data from https://iopscience.iop.org/article/10.3847/1538-3881/ac9b43/pdf
  ! For now we assume a simply black body with a small H and He atmosphere
  real(dp), dimension(1:59):: larkin_mass = (/ &
      1.000, 1.124, 1.264, 1.421, 1.597, 1.796, 2.019, &
      2.270, 2.551, 2.868, 3.225, 3.625, 4.075, 4.582, &
      5.151, 5.790, 6.510, 7.318, 8.227, 9.249, 10.398, &
      11.690, 13.141, 14.774, 16.609, 18.672, 20.991, 23.598, &
      26.529, 29.825, 33.529, 37.694, 42.376, 47.639, 53.557, &
      60.209, 67.688, 76.095, 85.547, 96.172, 108.118, 121.547, &
      136.645, 153.617, 172.698, 194.149, 218.264, 245.375, 275.853, &
      310.117, 348.637, 391.941, 440.624, 495.354, 556.881, 626.052, &
      703.814, 791.234, 820.200 /)
  real(dp), dimension(1:59):: larkin_temp = (/ &
      7180, 8047, 9000, 10045, 11189, 12437, 13796, 15273, 16873, 18602, &
      20466, 22472, 24623, 26924, 29381, 31996, 34772, 37712, 40817, 44087, &
      47521, 51118, 54874, 58785, 62432, 65238, 68031, 70799, 73528, 76205, &
      78819, 81355, 83800, 86143, 88369, 90467, 92425, 94232, 95878, 97352, &
      98647, 99754, 100666, 101379, 102000, 102624, 103253, 103885, 104521, &
      105160, 105804, 106452, 107103, 107759, 108419, 109082, 109750, 110422, & 
      110629 /)
  real(dp), dimension(1:59):: larkin_llum = (/ &
      0.267, 0.485, 0.700, 0.911, 1.118, 1.322, 1.523, 1.719, 1.912, 2.102, &
      2.288, 2.471, 2.650, 2.825, 2.997, 3.165, 3.330, 3.491, 3.648, 3.802, &
      3.953, 4.100, 4.243, 4.383, 4.519, 4.652, 4.781, 4.906, 5.028, 5.147, &
      5.261, 5.373, 5.480, 5.584, 5.685, 5.782, 5.875, 5.965, 6.052, 6.134, &
      6.214, 6.289, 6.361, 6.430, 6.497, 6.563, 6.630, 6.697, 6.764, 6.831, &
      6.898, 6.964, 7.031, 7.098, 7.165, 7.232, 7.299, 7.365, 7.386 /)
  real(dp), dimension(1:59,1:NGROUPS):: larkin_nphot

  ! Tables for Pop II stars
  ! For now this is a very simple approximation where we interpolate the 
  ! zero-age-main-sequence models from MIST to get a log L and a Teff
  ! for each star and then we assume a modified blackbody spectrum
  real(dp), dimension(1:55):: mist_mass = (/ &
      4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0, 13.0, 14.0, 15.0, 16.0, &
      17.0, 18.0, 19.0, 20.0, 22.0, 24.0, 26.0, 28.0, 30.0, 32.0, 34.0, 36.0, &
      38.0, 40.0, 45.0, 50.0, 55.0, 60.0, 65.0, 70.0, 75.0, 80.0, 85.0, 90.0, &
      95.0, 100.0, 105.0, 110.0, 115.0, 120.0, 125.0, 130.0, 135.0, 140.0,    &
      145.0, 150.0, 175.0, 200.0, 225.0, 250.0, 275.0, 300.0 /)
  real(dp), dimension(1:15):: mist_fe_over_h = (/ &
      -4.0, -3.5, -3.0, -2.5, -2.0, -1.75, -1.5, -1.25, -1.0, -0.75, -0.5, &
      -0.25, 0.0, 0.25, 0.5 /)
  real(dp), dimension(1:15,1:55,4):: mist_stellar_props
  real(dp), dimension(1:15,1:55,1:NGROUPS):: mist_nphot

#endif

CONTAINS

!*************************************************************************
SUBROUTINE init_SED_table()

! Initiate SED properties table, which gives photon luminosities,
! integrated luminosities, average photon cross sections and energies of
! each photon group as a function of stellar population age and
! metallicity.  The SED is read from a directory specified by sed_dir.
!-------------------------------------------------------------------------
  use amr_commons,only:myid,ncpu
  use rt_parameters
  use spectrum_integrator_module
#ifdef RTZ
  use rtz_module
#endif
#ifdef CALIMA
  use dust_commons
#endif
  use constants,only:c_cgs, eV2erg, hplanck
  use mpi_mod
  use node_shared, only: node_reader, node_alloc_r8_4, node_publish
#ifndef WITHOUTMPI
  use amr_commons,only:IOGROUPSIZE
  real(kind=8),allocatable::tbl2(:,:,:)
  integer::dummy_io,info2,ierr
#endif
  ! Temporary SSP/SED parameters (read from SED files):
  integer:: nAges, nzs, nLs              ! # of bins of age, z, wavelength
  real(kind=8),allocatable::ages(:), Zs(:), Ls(:), rebAges(:)
  real(kind=8),allocatable::SEDs(:,:,:)           ! SEDs f(lambda,age,met)
  real(kind=8),allocatable::tbl(:,:,:), reb_tbl(:,:,:)
  integer::i,ia,iz,ip,ii,dum
  character(len=128)::fZs, fAges, fSEDs                        ! Filenames
  logical::ok,okAge,okZ
  real(kind=8)::dlgA, pL0, pL1, tmp
  integer::nv=3+2*nIons  ! # vars in SED table: L,Lacc,egy,nions*(csn,egy)
  integer,parameter::tag=1132
  ! counter is assigned in the non-RTZ branch too (the #else at ~:706) and in
  ! the #ifdef CALIMA block below, so it cannot live inside #ifdef RTZ: an
  ! RTZ=0 build failed with "Symbol 'counter' has no IMPLICIT type".
  integer::counter
#ifdef RTZ
  integer::jj
  real(kind=8),allocatable::tbl_dust(:,:,:), tbl2_dust(:,:,:), reb_tbl_dust(:,:,:)
#endif
#ifdef RTZ
  ! L, Lacc, egy, then csn, cse of each ionisation stage (n_ions-1 per element) and of H2,
  ! as filled below
  nv=3
  do i=1,n_elements
     if (elements(i)%atomic_number.gt.0) then 
        nv = nv + 2 * (elements(i)%n_ions - 1)
     end if
  end do
  if (elements(1)%atomic_number.gt.0 .and. isH2_rtz) nv = nv + 2
#endif
#ifdef CALIMA
   if (ndust > 0) then
      nv = nv + 3 * ndust_opt                  ! the optical bins' csa, css, csr (dust_commons)
      if (dust_ratd) nv = nv + ndust
      if (dust_pe_heating) nv = nv + ndust
   end if
   if (npah > 0) then
      nv = nv + 6 * npah
   endif
#endif
!-------------------------------------------------------------------------
  if(myid==1) &
        write(*,*) 'Stars are photon emitting, so initializing SED table'
  if(SED_DIR.eq.'')call get_environment_variable('RAMSES_SED_DIR',SED_DIR)
  inquire(FILE=TRIM(sed_dir)//'/all_seds.dat', exist=ok)
  if(.not. ok)then
     if(myid.eq.1) then
        write(*,*)'Cannot access SED directory ',TRIM(sed_dir)
        write(*,*)'Directory '//TRIM(sed_dir)//' not found'
        write(*,*)'You need to set the RAMSES_SED_DIR envvar' // &
                  ' to the correct path, or use the namelist.'
     endif
     call clean_stop
  end if
  write(fZs,'(a,a)')   trim(sed_dir),"/metallicity_bins.dat"
  write(fAges,'(a,a)') trim(sed_dir),"/age_bins.dat"
  write(fSEDs,'(a,a)') trim(sed_dir),"/all_seds.dat"
  inquire(file=fZs, exist=okZ)
  inquire(file=fAges, exist=okAge)
  inquire(file=fSEDs, exist=ok)
  if(.not. ok .or. .not. okAge .or. .not. okZ) then
     if(myid.eq.1) then
        write(*,*) 'Cannot read SED files...'
        write(*,*) 'Check if SED-directory contains the files ',  &
                   'metallicity_bins.dat, age_bins.dat, all_seds.dat'
     endif
     call clean_stop
  end if

  ! Wait for the token
#ifndef WITHOUTMPI
  if(IOGROUPSIZE>0) then
     if (mod(myid-1,IOGROUPSIZE)/=0) then
        call MPI_RECV(dummy_io,1,MPI_INTEGER,myid-1-1,tag,&
             & MPI_COMM_WORLD,MPI_STATUS_IGNORE,info2)
     end if
  endif
#endif

  ! READ METALLICITY BINS-------------------------------------------------
  open(unit=10,file=fZs,status='old',form='formatted')
  read(10,'(i8)') nzs
  allocate(zs(nzs))
  do i = 1, nzs
     read(10,'(e14.6)') zs(i)
  end do
  close(10)
  if(nzs.eq.1)is_SED_single_Z=.true.
  ! READ AGE BINS---------------------------------------------------------
  open(unit=10,file=fAges,status='old',form='formatted')
  read(10,'(i8)') nAges
  allocate(ages(nAges))
  do i = 1, nAges
     read(10,'(e14.6)') ages(i)
  end do
  close(10)
  if(nAges.lt.2)then
      if(myid==1) print*,'WARNING! Only one age bin found - check if interpolated values make sense'
  endif
  ages = ages*1.e-9                       !         Convert from yr to Gyr
  if(ages(1) .ne. 0.) ages(1) = 0.
  ! READ SEDS-------------------------------------------------------------
  open(unit=10,file=fSEDs,status='old',form='unformatted')
  read(10) nLs, dum
  allocate(Ls(nLs))
  read(10) Ls(:)
  allocate(SEDs(nLs,nAges,nzs))
  do iz = 1, nzs
     do ia = 1, nAges
        read(10) SEDs(:,ia,iz)
     end do
  end do
  close(10)

  ! Do not interpolate and update SEDs if single metallicity and age
  if(nZs.eq.1 .and. nAges<3)then
     SED_nZ=1
     sedprops_update=-1
  end if

  ! Send the token
#ifndef WITHOUTMPI
  if(IOGROUPSIZE>0) then
     if(mod(myid,IOGROUPSIZE)/=0 .and.(myid.lt.ncpu))then
        dummy_io=1
        call MPI_SEND(dummy_io,1,MPI_INTEGER,myid-1+1,tag, &
             & MPI_COMM_WORLD,info2)
     end if
  endif
#endif

  ! Perform SED integration of luminosity, csn and egy per (age,Z) bin----
  allocate(tbl(nAges,nZs,nv))
#ifdef RTZ
  ! Dust table
  allocate(tbl_dust(nAges,nZs,3))
#endif
  do ip = 1,nSEDgroups                                ! Loop photon groups
     tbl=0.
#ifdef RTZ
     tbl_dust=0.
#endif
     pL0 = groupL0(ip) ; pL1 = groupL1(ip)! eV interval of photon group ip
     do iz = 1, nzs                                     ! Loop metallicity
     do ia = myid,nAges,ncpu                                ! Loop age
        tbl(ia,iz,1) = getSEDLuminosity(Ls,SEDs(:,ia,iz),nLs,pL0,pL1)
        tbl(ia,iz,3) = getSEDEgy(Ls,SEDs(:,ia,iz),nLs,pL0,pL1)
#ifdef RTZ
        counter = 1
        do ii=1, n_elements ! Loop over elements
           ! Cross sections for atomic species
           if (elements(ii)%atomic_number.gt.0) then 
              do jj=1,elements(ii)%n_ions-1 !loop over ionization states
                 tbl(ia,iz,3+counter) = getSEDcsn(Ls,SEDs(:,ia,iz),nLs,pL0,pL1,ii,jj)
                 counter = counter + 1
                 tbl(ia,iz,3+counter) = getSEDcse(Ls,SEDs(:,ia,iz),nLs,pL0,pL1,ii,jj)
                 counter = counter + 1
              end do
           end if
        end do
        
        ! Deal with molecules separately (3+counter, as the atoms above and as read back in
        ! update_SED_group_props and the zero-age branch)
        if (elements(1)%atomic_number.gt.0 .and. isH2_rtz) then
           tbl(ia,iz,3+counter) = getSEDcsn(Ls,SEDs(:,ia,iz),nLs,pL0,pL1,1,3)
           counter = counter + 1
           tbl(ia,iz,3+counter) = getSEDcse(Ls,SEDs(:,ia,iz),nLs,pL0,pL1,1,3)
           counter = counter + 1
        end if
#else
        counter = 1
        do ii = 1,nIonsUsed                                ! Loop species
           tbl(ia,iz,2+ii*2) = getSEDcsn(Ls,SEDs(:,ia,iz),nLs,pL0,pL1,ii,1)
           tbl(ia,iz,3+ii*2) = getSEDcse(Ls,SEDs(:,ia,iz),nLs,pL0,pL1,ii,1)
        end do ! End species loop
        counter = 1 + 2*nIons   ! the CALIMA columns follow the 2*nIons of nv
#endif
#ifdef CALIMA
         counter = counter + 3
         if (ndust > 0) then
            do ii = 1, ndust_opt
               tbl(ia,iz,counter+3*(ii-1)) = getSEDcsa_dust(Ls,SEDs(:,ia,iz),nLs,pL0,pL1,ii,1)
               tbl(ia,iz,counter+3*(ii-1)+1) = getSEDcss_dust(Ls,SEDs(:,ia,iz),nLs,pL0,pL1,ii,1)
               tbl(ia,iz,counter+3*(ii-1)+2) = getSEDcsr_dust(Ls,SEDs(:,ia,iz),nLs,pL0,pL1,ii,1)
            end do
            counter = counter + 3*ndust_opt
         end if
         if (dust_ratd .and. ndust > 0) then
            do ii = 1, ndust
               tbl(ia,iz,counter+ii-1) = getSEDcsrat_dust(Ls,SEDs(:,ia,iz),nLs,pL0,pL1,ii,1)
            end do
            counter = counter + ndust
         end if
         if (dust_pe_heating .and. ndust > 0) then
            do ii = 1, ndust
               tbl(ia,iz,counter+ii-1) = getSEDla_dust(Ls,SEDs(:,ia,iz),nLs,pL0,pL1,ii,1)
            end do
            counter = counter + ndust
         end if
         if (npah > 0) then
            ! Store both charge states for each PAH size: neutral (odd) and ionized (even),
            ! in the order the readers expect: csa n, i; css n, i; csr n, i.
            do ii = 1, npah
               tbl(ia,iz,counter+6*(ii-1)) = getSEDcsa_pah(Ls,SEDs(:,ia,iz),nLs,pL0,pL1,2*ii-1,1)
               tbl(ia,iz,counter+6*(ii-1)+1) = getSEDcsa_pah(Ls,SEDs(:,ia,iz),nLs,pL0,pL1,2*ii,2)
               tbl(ia,iz,counter+6*(ii-1)+2) = getSEDcss_pah(Ls,SEDs(:,ia,iz),nLs,pL0,pL1,2*ii-1,1)
               tbl(ia,iz,counter+6*(ii-1)+3) = getSEDcss_pah(Ls,SEDs(:,ia,iz),nLs,pL0,pL1,2*ii,2)
               tbl(ia,iz,counter+6*(ii-1)+4) = getSEDcsr_pah(Ls,SEDs(:,ia,iz),nLs,pL0,pL1,2*ii-1,1)
               tbl(ia,iz,counter+6*(ii-1)+5) = getSEDcsr_pah(Ls,SEDs(:,ia,iz),nLs,pL0,pL1,2*ii,2)
            end do
            counter = counter + 6*npah
         end if
#endif

#ifdef RTZ
         ! Now deal with dust
         tbl_dust(ia,iz,1)   = getSEDcsn_dust(Ls,SEDs(:,ia,iz),nLs,pL0,pL1,1,0)
         tbl_dust(ia,iz,2)   = getSEDcsn_dust(Ls,SEDs(:,ia,iz),nLs,pL0,pL1,2,0)
         tbl_dust(ia,iz,3)   = getSEDcsn_dust(Ls,SEDs(:,ia,iz),nLs,pL0,pL1,3,0)
#endif

     end do ! End age loop
     end do ! End Z loop

#ifndef WITHOUTMPI
     allocate(tbl2(nAges,nzs,nv))
     call MPI_ALLREDUCE(tbl,tbl2,nAges*nzs*nv,&
          MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
     tbl = tbl2
     deallocate(tbl2)

#ifdef RTZ
     allocate(tbl2_dust(nAges,nzs,3))
     call MPI_ALLREDUCE(tbl_dust,tbl2_dust,nAges*nzs*3,&
          MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
     tbl_dust = tbl2_dust
     deallocate(tbl2_dust)
#endif

#endif

     ! Now the SED properties are in tbl...just need to rebin it, to get !
     ! even log-intervals between bins for fast interpolation.           !
     dlgA = SED_dlgA ; SED_dlgZ = -SED_nz
     call rebin_log(dlgA, SED_dlgZ                                       &
          , tbl(2:nAges,:,:), nAges-1, nZs, ages(2:nAges), zs, nv        &
          , reb_tbl, SED_nA, SED_nZ, rebAges, SED_Zeds)

#ifdef RTZ
     call rebin_log(dlgA, SED_dlgZ                                  &
          , tbl_dust(2:nAges,:,:), nAges-1, nZs, ages(2:nAges), zs, 3   &
          , reb_tbl_dust, SED_nA, SED_nZ, rebAges, SED_Zeds)
#endif

     SED_nA=SED_nA+1                              ! Make room for zero age
     ! every rank has the table (the reduction above); with shared_tables node rank 0 keeps the node's copy
     if(ip .eq. 1) call node_alloc_r8_4(SED_table, SED_nA, SED_nZ, nSEDgroups, nv)
     if(node_reader()) then
     SED_table(1, :,ip,:) = reb_tbl(1,:,:)            ! Zero age properties
     SED_table(1, :,ip,2) = 0.                        !  Lacc=0 at zero age
     SED_table(2:,:,ip,:) = reb_tbl
     end if
     deallocate(reb_tbl)

     if(ip .eq. 1) then
        SED_lgZ0 = log10(SED_Zeds(1))                  ! Interpolation intervals
        SED_lgA0 = log10(rebAges(1))
        allocate(SED_ages(SED_nA))
#ifdef RTZ
        allocate(SED_table_dust(SED_nA, SED_nZ, nSEDgroups, 3))
#endif
        SED_ages(1)=0d0 ; SED_ages(2:)=rebAges ;    ! Must have zero initial age
     end if

     ! Integrate the cumulative luminosities:
     if(node_reader()) then
     SED_table(:,:,ip,2)=0d0
     do iz = 1, SED_nZ ! Loop metallicity
        tmp = trapz1( SED_ages, SED_table(:,iz,ip,1), SED_nA, SED_table(:,iz,ip,2) )
        SED_table(:,iz,ip,2) = SED_table(:,iz,ip,2) * Gyr2sec
     end do
     end if

#ifdef RTZ
     SED_table_dust(1, :,ip,:) = reb_tbl_dust(1,:,:)                   ! Zero age properties
     SED_table_dust(2:,:,ip,:) = reb_tbl_dust     
     deallocate(reb_tbl_dust)
#endif

  end do ! End photon group loop

  call node_publish()   ! the node's shared SED_table is filled
  deallocate(SEDs) ; deallocate(tbl)
  deallocate(ages) ; deallocate(rebAges)
  deallocate(zs)
  deallocate(Ls)
#ifdef RTZ
  deallocate(tbl_dust)
#endif

  if (myid==1) call write_SEDtable
#ifdef RTZ
  if (myid==1) call write_SEDtable_dust
#endif

END SUBROUTINE init_SED_table

!*************************************************************************
SUBROUTINE update_SED_group_props()

! Compute and assign to all SED photon groups an average of the
! quantities group_csn and group_egy from all the star particles in the
! simulation, weighted by the luminosity of the particles.
! If there are no stars, we assign the SED properties of zero-age,
! zero-metallicity stellar populations.
!-------------------------------------------------------------------------
  use amr_commons
  use pm_parameters
  use pm_commons
  use rt_parameters
  use mpi_mod
#ifdef RTZ
  use rtz_module, only: elements, n_elements
#endif
#ifdef CALIMA
  use dust_commons, only: ndust, npah, dust_ratd, dust_pe_heating, ndust_opt
#endif
#ifndef WITHOUTMPI
  integer::info
#endif
  integer :: i, ip, ii, jj, counter
  real(dp),save,allocatable,dimension(:)::  L_star
#ifdef RTZ
  real(dp),save,allocatable,dimension(:,:,:) :: csn_star, cse_star
  real(dp),save,allocatable,dimension(:,:,:) :: sum_csn_cpu, sum_csn_all
  real(dp),save,allocatable,dimension(:,:,:) :: sum_cse_cpu, sum_cse_all
#else
  real(dp),save,allocatable,dimension(:,:) :: csn_star, cse_star
  real(dp),save,allocatable,dimension(:,:) :: sum_csn_cpu, sum_csn_all
  real(dp),save,allocatable,dimension(:,:) :: sum_cse_cpu, sum_cse_all
#endif
  real(dp),save,allocatable,dimension(:)::  egy_star
  real(dp),save,allocatable,dimension(:)::  sum_L_cpu,sum_L_all
  real(dp),save,allocatable,dimension(:)::sum_egy_cpu,sum_egy_all
  real(dp):: mass, age, Z, t_sne_Gyr
#ifdef RTZ
  real(dp),save,allocatable,dimension(:,:)::csn_star_dust
  real(dp),save,allocatable,dimension(:,:)::sum_csn_cpu_dust,sum_csn_all_dust
#endif
#ifdef CALIMA
  real(dp),save,allocatable,dimension(:,:) :: dust_csa_star, dust_css_star, dust_csr_star
  real(dp),save,allocatable,dimension(:,:) :: sum_dust_csa_cpu, sum_dust_csa_all
  real(dp),save,allocatable,dimension(:,:) :: sum_dust_css_cpu, sum_dust_css_all
  real(dp),save,allocatable,dimension(:,:) :: sum_dust_csr_cpu, sum_dust_csr_all
  real(dp),save,allocatable,dimension(:,:) :: dust_csrat_star, sum_dust_csrat_cpu, sum_dust_csrat_all
  real(dp),save,allocatable,dimension(:,:) :: dust_la_star, sum_dust_la_cpu, sum_dust_la_all
  real(dp),save,allocatable,dimension(:,:) :: pah_csa_star, pah_css_star, pah_csr_star
  real(dp),save,allocatable,dimension(:,:) :: sum_pah_csa_cpu, sum_pah_csa_all
  real(dp),save,allocatable,dimension(:,:) :: sum_pah_css_cpu, sum_pah_css_all
  real(dp),save,allocatable,dimension(:,:) :: sum_pah_csr_cpu, sum_pah_csr_all
#endif
!-------------------------------------------------------------------------
  if(.not. allocated(L_star)) then
     allocate(L_star(nSEDgroups))
     allocate(egy_star(nSEDgroups))
#ifdef RTZ
     allocate(csn_star(nSEDgroups,27,27))
     allocate(cse_star(nSEDgroups,27,27))
#else
     allocate(csn_star(nSEDgroups,nIons))
     allocate(cse_star(nSEDgroups,nIons))
#endif
     allocate(sum_L_cpu(nSEDgroups))
     allocate(sum_L_all(nSEDgroups))
     allocate(sum_egy_cpu(nSEDgroups))
     allocate(sum_egy_all(nSEDgroups))
#ifdef RTZ
     allocate(sum_csn_cpu(nSEDgroups,27,27))
     allocate(sum_csn_all(nSEDgroups,27,27))
     allocate(sum_cse_cpu(nSEDgroups,27,27))
     allocate(sum_cse_all(nSEDgroups,27,27))
#else
     allocate(sum_csn_cpu(nSEDgroups,nIons))
     allocate(sum_csn_all(nSEDgroups,nIons))
     allocate(sum_cse_cpu(nSEDgroups,nIons))
     allocate(sum_cse_all(nSEDgroups,nIons))
#endif
#ifdef CALIMA
     if (ndust > 0) then
        allocate(dust_csa_star(nSEDgroups,ndust_opt))
        allocate(dust_css_star(nSEDgroups,ndust_opt))
        allocate(dust_csr_star(nSEDgroups,ndust_opt))
        allocate(sum_dust_csa_cpu(nSEDgroups,ndust_opt))
        allocate(sum_dust_csa_all(nSEDgroups,ndust_opt))
        allocate(sum_dust_css_cpu(nSEDgroups,ndust_opt))
        allocate(sum_dust_css_all(nSEDgroups,ndust_opt))
        allocate(sum_dust_csr_cpu(nSEDgroups,ndust_opt))
        allocate(sum_dust_csr_all(nSEDgroups,ndust_opt))
        if (dust_ratd) then
           allocate(dust_csrat_star(nSEDgroups,ndust))
           allocate(sum_dust_csrat_cpu(nSEDgroups,ndust))
           allocate(sum_dust_csrat_all(nSEDgroups,ndust))
        endif
        if (dust_pe_heating) then
           allocate(dust_la_star(nSEDgroups,ndust))
           allocate(sum_dust_la_cpu(nSEDgroups,ndust))
           allocate(sum_dust_la_all(nSEDgroups,ndust))
        endif
     endif
     if (npah > 0) then
        allocate(pah_csa_star(nSEDgroups,2*npah))
        allocate(pah_css_star(nSEDgroups,2*npah))
        allocate(pah_csr_star(nSEDgroups,2*npah))
        allocate(sum_pah_csa_cpu(nSEDgroups,2*npah))
        allocate(sum_pah_csa_all(nSEDgroups,2*npah))
        allocate(sum_pah_css_cpu(nSEDgroups,2*npah))
        allocate(sum_pah_css_all(nSEDgroups,2*npah))
        allocate(sum_pah_csr_cpu(nSEDgroups,2*npah))
        allocate(sum_pah_csr_all(nSEDgroups,2*npah))
     endif
#endif

#ifdef RTZ
     allocate(csn_star_dust(nSEDgroups,3))
     allocate(sum_csn_cpu_dust(nSEDgroups,3))
     allocate(sum_csn_all_dust(nSEDgroups,3))
#endif
  endif
  sum_L_cpu   = 0d0 ! Accumulated luminosity, avg cross sections and
  sum_egy_cpu = 0d0 ! photon energies for all stars belonging to
  sum_csn_cpu = 0d0 ! 'this' cpu
  sum_cse_cpu = 0d0
#ifdef CALIMA
  if (ndust > 0) then
     sum_dust_csa_cpu = 0d0
     sum_dust_css_cpu = 0d0
     sum_dust_csr_cpu = 0d0
     if (dust_ratd) sum_dust_csrat_cpu = 0d0
     if (dust_pe_heating) sum_dust_la_cpu = 0d0
  endif
  if (npah > 0) then
     sum_pah_csa_cpu = 0d0
     sum_pah_css_cpu = 0d0
     sum_pah_csr_cpu = 0d0
  endif
#endif
#ifdef RTZ
  csn_star_dust = 0.d0
  sum_csn_all_dust = 0.d0
  sum_csn_cpu_dust = 0.d0 ! 'this' cpu
#endif
  t_sne_Gyr = t_sne / 1d3
  do i=1,npartmax
     if(levelp(i).le.0 .or. .NOT.is_star(typep(i)))                       &
        cycle ! not a star
     ! particle exists and is a star
     mass = mp(i)
     call getAgeGyr(tp(i), age)                         !     age = [Gyrs]
     ! second condition below is for kinetic SN feedback
     if(age.gt.t_sne_Gyr .or. (eta_sn.gt.0.0 .and. f_w.gt.0.0)) then
        ! Account for stellar mass loss - SED uses initial population mass
        mass = mass / (1d0-eta_sn)
     endif
     if(metal) then
        Z = max(zp(i), 10d-5)                          ! [m_metals/m_tot]
     else
        Z = max(z_ave*0.02, 10d-5)                     ! [m_metals/m_tot]
     endif
     call inp_SED_table(age, Z, 1, .false., L_star)     !  [# s-1 M_sun-1]
     call inp_SED_table(age, Z, 3, .true., egy_star(:)) !             [eV]

#ifdef RTZ
     call inp_SED_table_dust(age, Z, 1, .false., csn_star_dust(:,1))! [cm^2]
     call inp_SED_table_dust(age, Z, 2, .false., csn_star_dust(:,2))! [cm^2]
     call inp_SED_table_dust(age, Z, 3, .false., csn_star_dust(:,3))! [cm^2]
#endif

#ifdef RTZ
     counter = 1
     do ii=1, n_elements ! Loop over elements
     ! Cross sections for atomic species
        if (elements(ii)%atomic_number.gt.0) then 
           do jj=1,elements(ii)%n_ions-1 !loop over ionization states
              call inp_SED_table(age, Z, 3+counter, .true., csn_star(1:nGroups,ii,jj))! [cm^2]
              counter = counter + 1
              call inp_SED_table(age, Z, 3+counter, .true., cse_star(1:nGroups,ii,jj))! [cm^2]
              counter = counter + 1
           end do
        end if
     end do

     ! Deal with molecules separately
     if (elements(1)%atomic_number.gt.0 .and. isH2_rtz) then
        call inp_SED_table(age, Z, 3+counter, .true., csn_star(1:nGroups,1,3))! [cm^2]
        counter = counter + 1
        call inp_SED_table(age, Z, 3+counter, .true., cse_star(1:nGroups,1,3))! [cm^2]
        counter = counter + 1
     end if
     counter = counter + 2   ! the last gas column: the CALIMA ones follow (init_SED_table)
#else
     counter = 3 + 2*nIons   ! the last gas column: the CALIMA ones follow (init_SED_table)
     do ii=1,nIons
        call inp_SED_table(age, Z, 2+2*ii, .true., csn_star(:,ii))! [cm^2]
        call inp_SED_table(age, Z, 3+2*ii, .true., cse_star(:,ii))! [cm^2]
     end do
#endif

#ifdef CALIMA
     if (ndust > 0) then
        do ii=1,ndust_opt
           call inp_SED_table(age, Z, counter+3*(ii-1)+1, .true., dust_csa_star(:,ii))
           call inp_SED_table(age, Z, counter+3*(ii-1)+2, .true., dust_css_star(:,ii))
           call inp_SED_table(age, Z, counter+3*(ii-1)+3, .true., dust_csr_star(:,ii))
        end do
        counter = counter + 3*ndust_opt
        if (dust_ratd) then
           do ii=1,ndust
              call inp_SED_table(age, Z, counter+ii, .true., dust_csrat_star(:,ii))
           end do
           counter = counter + ndust
        endif
        if (dust_pe_heating) then
           do ii=1,ndust
              call inp_SED_table(age, Z, counter+ii, .true., dust_la_star(:,ii))
           end do
           counter = counter + ndust
        endif
     endif
     if (npah > 0) then
        do ii=1,npah
           call inp_SED_table(age, Z, counter+6*(ii-1)+1, .true., pah_csa_star(:,2*(ii-1)+1))
           call inp_SED_table(age, Z, counter+6*(ii-1)+2, .true., pah_csa_star(:,2*(ii-1)+2))
           call inp_SED_table(age, Z, counter+6*(ii-1)+3, .true., pah_css_star(:,2*(ii-1)+1))
           call inp_SED_table(age, Z, counter+6*(ii-1)+4, .true., pah_css_star(:,2*(ii-1)+2))
           call inp_SED_table(age, Z, counter+6*(ii-1)+5, .true., pah_csr_star(:,2*(ii-1)+1))
           call inp_SED_table(age, Z, counter+6*(ii-1)+6, .true., pah_csr_star(:,2*(ii-1)+2))
        end do
     endif
#endif

     do ip=1,nSEDgroups
        L_star(ip) = L_star(ip) * mass             !       [# photons s-1]
        sum_L_cpu(ip)    =   sum_L_cpu(ip)   + L_star(ip)
        sum_egy_cpu(ip) =  sum_egy_cpu(ip)   + L_star(ip) * egy_star(ip)
#ifdef RTZ
        sum_csn_cpu(ip,1:27,1:27) = sum_csn_cpu(ip,1:27,1:27) + L_star(ip) * csn_star(ip,1:27,1:27)
        sum_cse_cpu(ip,1:27,1:27) = sum_cse_cpu(ip,1:27,1:27) + L_star(ip) * cse_star(ip,1:27,1:27)
#else
        sum_csn_cpu(ip,:)= sum_csn_cpu(ip,:) + L_star(ip) * csn_star(ip,:)
        sum_cse_cpu(ip,:)= sum_cse_cpu(ip,:) + L_star(ip) * cse_star(ip,:)
#endif
#ifdef CALIMA
        if (ndust > 0) then
           sum_dust_csa_cpu(ip,:) = sum_dust_csa_cpu(ip,:) + L_star(ip) * dust_csa_star(ip,:)
           sum_dust_css_cpu(ip,:) = sum_dust_css_cpu(ip,:) + L_star(ip) * dust_css_star(ip,:)
           sum_dust_csr_cpu(ip,:) = sum_dust_csr_cpu(ip,:) + L_star(ip) * dust_csr_star(ip,:)
           if (dust_ratd) sum_dust_csrat_cpu(ip,:) = sum_dust_csrat_cpu(ip,:) + L_star(ip) * dust_csrat_star(ip,:)
           if (dust_pe_heating) sum_dust_la_cpu(ip,:) = sum_dust_la_cpu(ip,:) + L_star(ip) * dust_la_star(ip,:)
        endif
        if (npah > 0) then
           sum_pah_csa_cpu(ip,:) = sum_pah_csa_cpu(ip,:) + L_star(ip) * pah_csa_star(ip,:)
           sum_pah_css_cpu(ip,:) = sum_pah_css_cpu(ip,:) + L_star(ip) * pah_css_star(ip,:)
           sum_pah_csr_cpu(ip,:) = sum_pah_csr_cpu(ip,:) + L_star(ip) * pah_csr_star(ip,:)
        endif
#endif
#ifdef RTZ
        sum_csn_cpu_dust(ip,:)= sum_csn_cpu_dust(ip,:) + L_star(ip) * csn_star_dust(ip,:)
#endif
     end do

  end do

  ! Sum up for all cpus
#ifdef WITHOUTMPI
  sum_L_all   = sum_L_cpu
  sum_egy_all = sum_egy_cpu
  sum_csn_all = sum_csn_cpu
  sum_cse_all = sum_cse_cpu
#ifdef RTZ
  sum_csn_all_dust = sum_csn_cpu_dust
#endif
#ifdef CALIMA
  if (ndust > 0) then
     sum_dust_csa_all = sum_dust_csa_cpu
     sum_dust_css_all = sum_dust_css_cpu
     sum_dust_csr_all = sum_dust_csr_cpu
     if (dust_ratd) sum_dust_csrat_all = sum_dust_csrat_cpu
     if (dust_pe_heating) sum_dust_la_all = sum_dust_la_cpu
  endif
  if (npah > 0) then
     sum_pah_csa_all = sum_pah_csa_cpu
     sum_pah_css_all = sum_pah_css_cpu
     sum_pah_csr_all = sum_pah_csr_cpu
  endif
#endif
#else
  call MPI_ALLREDUCE(sum_L_cpu,   sum_L_all,   nSEDgroups,               &
                     MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
  call MPI_ALLREDUCE(sum_egy_cpu, sum_egy_all, nSEDgroups,               &
                     MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
#ifdef RTZ
  call MPI_ALLREDUCE(sum_csn_cpu, sum_csn_all, nSEDgroups*27*27,         &
                     MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
  call MPI_ALLREDUCE(sum_cse_cpu, sum_cse_all, nSEDgroups*27*27,         &
                     MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
#else
  call MPI_ALLREDUCE(sum_csn_cpu, sum_csn_all, nSEDgroups*nIons,         &
                     MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
  call MPI_ALLREDUCE(sum_cse_cpu, sum_cse_all, nSEDgroups*nIons,         &
                     MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
#endif
#ifdef CALIMA
  if (ndust > 0) then
     call MPI_ALLREDUCE(sum_dust_csa_cpu, sum_dust_csa_all, nSEDgroups*ndust_opt, &
                        MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
     call MPI_ALLREDUCE(sum_dust_css_cpu, sum_dust_css_all, nSEDgroups*ndust_opt, &
                        MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
     call MPI_ALLREDUCE(sum_dust_csr_cpu, sum_dust_csr_all, nSEDgroups*ndust_opt, &
                        MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
     if (dust_ratd) then
        call MPI_ALLREDUCE(sum_dust_csrat_cpu, sum_dust_csrat_all, nSEDgroups*ndust, &
                           MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
     endif
     if (dust_pe_heating) then
        call MPI_ALLREDUCE(sum_dust_la_cpu, sum_dust_la_all, nSEDgroups*ndust, &
                           MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
     endif
  endif
  if (npah > 0) then
     call MPI_ALLREDUCE(sum_pah_csa_cpu, sum_pah_csa_all, nSEDgroups*npah*2, &
                        MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
     call MPI_ALLREDUCE(sum_pah_css_cpu, sum_pah_css_all, nSEDgroups*npah*2, &
                        MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
     call MPI_ALLREDUCE(sum_pah_csr_cpu, sum_pah_csr_all, nSEDgroups*npah*2, &
                        MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
  endif
#endif
#ifdef RTZ
  call MPI_ALLREDUCE(sum_csn_cpu_dust, sum_csn_all_dust, nSEDgroups*3,   &
                     MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
#endif
#endif

  ! ...and take averages weighted by luminosities
  do ip=1,nSEDgroups
     ! No update for non-SED groups (L0>L1):
     if(groupL0(ip).ne. 0d0 .and. groupL1(ip) .ne. 0d0 .and. &
          (groupL0(ip) .ge. groupL1(ip)) ) cycle
     if(sum_L_all(ip) .gt. 0.) then
        group_egy(ip)   = sum_egy_all(ip)   / sum_L_all(ip)
#ifdef RTZ
        group_csn(ip,1:27,1:27) = sum_csn_all(ip,1:27,1:27) / sum_L_all(ip)
        group_cse(ip,1:27,1:27) = sum_cse_all(ip,1:27,1:27) / sum_L_all(ip)
        group_csn_dust(ip,:) = sum_csn_all_dust(ip,:) / sum_L_all(ip)
#ifdef CALIMA
        if (ndust > 0) then
           group_csa_dust(:,ip) = sum_dust_csa_all(ip,:) / sum_L_all(ip)
           group_css_dust(:,ip) = sum_dust_css_all(ip,:) / sum_L_all(ip)
           group_csr_dust(:,ip) = sum_dust_csr_all(ip,:) / sum_L_all(ip)
           if (dust_ratd) group_csrat_dust(:,ip) = sum_dust_csrat_all(ip,:) / sum_L_all(ip)
           if (dust_pe_heating) att_len_dust(:,ip) = sum_dust_la_all(ip,:) / sum_L_all(ip)
        endif
        if (npah > 0) then
           group_csa_pah(:,ip) = sum_pah_csa_all(ip,:) / sum_L_all(ip)
           group_css_pah(:,ip) = sum_pah_css_all(ip,:) / sum_L_all(ip)
           group_csr_pah(:,ip) = sum_pah_csr_all(ip,:) / sum_L_all(ip)
        endif
#endif
#else
        group_csn(ip,:) = sum_csn_all(ip,:) / sum_L_all(ip)
        group_cse(ip,:) = sum_cse_all(ip,:) / sum_L_all(ip)
#ifdef CALIMA
        if (ndust > 0) then
           group_csa_dust(:,ip) = sum_dust_csa_all(ip,:) / sum_L_all(ip)
           group_css_dust(:,ip) = sum_dust_css_all(ip,:) / sum_L_all(ip)
           group_csr_dust(:,ip) = sum_dust_csr_all(ip,:) / sum_L_all(ip)
           if (dust_ratd) group_csrat_dust(:,ip) = sum_dust_csrat_all(ip,:) / sum_L_all(ip)
           if (dust_pe_heating) att_len_dust(:,ip) = sum_dust_la_all(ip,:) / sum_L_all(ip)
        endif
        if (npah > 0) then
           group_csa_pah(:,ip) = sum_pah_csa_all(ip,:) / sum_L_all(ip)
           group_css_pah(:,ip) = sum_pah_css_all(ip,:) / sum_L_all(ip)
           group_csr_pah(:,ip) = sum_pah_csr_all(ip,:) / sum_L_all(ip)
        endif
#endif
#endif
     else ! no stars -> assign zero-age zero-metallicity props
        group_egy(ip)       = SED_table(1,1,ip,3)
#ifdef RTZ
        group_csn_dust(ip,:) = SED_table_dust(1,1,ip,  :)
        counter = 1
        do ii=1, n_elements ! Loop over elements
        ! Cross sections for atomic species
           if (elements(ii)%atomic_number.gt.0) then 
              do jj=1,elements(ii)%n_ions-1 !loop over ionization states
                 group_csn(ip,ii,jj) = SED_table(1,1,ip,3+counter)
                 counter = counter + 1
                 group_cse(ip,ii,jj) = SED_table(1,1,ip,3+counter)
                 counter = counter + 1
              end do
           end if
        end do

        ! Deal with molecules separately
        if (elements(1)%atomic_number.gt.0 .and. isH2_rtz) then
           group_csn(ip,1,3) = SED_table(1,1,ip,3+counter)
           counter = counter + 1
           group_cse(ip,1,3) = SED_table(1,1,ip,3+counter)
           counter = counter + 1
        end if
        counter = counter + 2   ! the last gas column: the CALIMA ones follow (init_SED_table)

#ifdef CALIMA
     if (ndust > 0) then
        do ii=1,ndust_opt
           group_csa_dust(ii,ip) = SED_table(1,1,ip,counter+3*(ii-1)+1)
           group_css_dust(ii,ip) = SED_table(1,1,ip,counter+3*(ii-1)+2)
           group_csr_dust(ii,ip) = SED_table(1,1,ip,counter+3*(ii-1)+3)
        end do
        counter = counter + 3*ndust_opt
        if (dust_ratd) then
           do ii=1,ndust
              group_csrat_dust(ii,ip) = SED_table(1,1,ip,counter+ii)
           end do
           counter = counter + ndust
        endif
        if (dust_pe_heating) then
           do ii=1,ndust
              att_len_dust(ii,ip) = SED_table(1,1,ip,counter+ii)
           end do
           counter = counter + ndust
        endif
     endif
     if (npah > 0) then
        do ii=1,npah
           group_csa_pah(2*(ii-1)+1,ip) = SED_table(1,1,ip,counter+6*(ii-1)+1)
           group_csa_pah(2*(ii-1)+2,ip) = SED_table(1,1,ip,counter+6*(ii-1)+2)
           group_css_pah(2*(ii-1)+1,ip) = SED_table(1,1,ip,counter+6*(ii-1)+3)
           group_css_pah(2*(ii-1)+2,ip) = SED_table(1,1,ip,counter+6*(ii-1)+4)
           group_csr_pah(2*(ii-1)+1,ip) = SED_table(1,1,ip,counter+6*(ii-1)+5)
           group_csr_pah(2*(ii-1)+2,ip) = SED_table(1,1,ip,counter+6*(ii-1)+6)
        end do
     endif
#endif
#else
     do ii=1,nIonsUsed
        group_csn(ip,ii) = SED_table(1,1,ip,2+2*ii)
        group_cse(ip,ii) = SED_table(1,1,ip,3+2*ii)
     enddo
     counter = 3 + 2*nIons   ! the last gas column: the CALIMA ones follow (init_SED_table)

#ifdef CALIMA
     if (ndust > 0) then
        do ii=1,ndust_opt
           group_csa_dust(ii,ip) = SED_table(1,1,ip,counter+3*(ii-1)+1)
           group_css_dust(ii,ip) = SED_table(1,1,ip,counter+3*(ii-1)+2)
           group_csr_dust(ii,ip) = SED_table(1,1,ip,counter+3*(ii-1)+3)
        end do
        counter = counter + 3*ndust_opt
        if (dust_ratd) then
           do ii=1,ndust
              group_csrat_dust(ii,ip) = SED_table(1,1,ip,counter+ii)
           end do
           counter = counter + ndust
        endif
        if (dust_pe_heating) then
           do ii=1,ndust
              att_len_dust(ii,ip) = SED_table(1,1,ip,counter+ii)
           end do
           counter = counter + ndust
        endif
     endif
     if (npah > 0) then
        do ii=1,npah
           group_csa_pah(2*(ii-1)+1,ip) = SED_table(1,1,ip,counter+6*(ii-1)+1)
           group_csa_pah(2*(ii-1)+2,ip) = SED_table(1,1,ip,counter+6*(ii-1)+2)
           group_css_pah(2*(ii-1)+1,ip) = SED_table(1,1,ip,counter+6*(ii-1)+3)
           group_css_pah(2*(ii-1)+2,ip) = SED_table(1,1,ip,counter+6*(ii-1)+4)
           group_csr_pah(2*(ii-1)+1,ip) = SED_table(1,1,ip,counter+6*(ii-1)+5)
           group_csr_pah(2*(ii-1)+2,ip) = SED_table(1,1,ip,counter+6*(ii-1)+6)
        end do
     endif
#endif
#endif
     endif
  end do
  do i=levelmin,nlevelmax
#ifdef RTZ
     call rtz_updateRTgroups_CoolConstants(i)
#else
     call updateRTgroups_CoolConstants(i)
#endif
  enddo
  if(myid==1) write(*,*) &
                    'SED Photon groups updated through stellar polling'
  !call write_group_props(.true.,6)

END SUBROUTINE update_SED_group_props

!*************************************************************************
SUBROUTINE update_star_RT_feedback(ilevel)

! Turn on RT advection if needed.
! Update photon group properties from stellar populations.
!-------------------------------------------------------------------------
  use amr_parameters
  use amr_commons
  use rt_parameters
  use pm_commons
  integer::ilevel
  logical,save::groupProps_init=.false.
!-------------------------------------------------------------------------
  if(rt_star.and. nstar_tot .gt. 0) then
     if(.not.rt_advect) then ! Turn on RT advection due to newborn stars:
        if(myid==1) write(*,*) '*****************************************'
        if(myid==1) write(*,*) 'Stellar RT turned on at a=',aexp
        if(myid==1) write(*,*) '*****************************************'
        rt_advect=.true.
     endif
     ! Set group props from stellar populations:
     if(sedprops_update .gt. 0 .and. .not.groupProps_init) then
        call update_SED_group_props
        groupProps_init=.true.
     else if(sedprops_update .gt. 0 .and. ilevel==levelmin &
          .and. mod(nstep_coarse,sedprops_update)==0) then
        call update_SED_group_props
     endif
  endif
END SUBROUTINE update_star_RT_feedback

!*************************************************************************
SUBROUTINE star_RT_feedback(ilevel, dt)

! This routine adds photons from radiating stars to appropriate cells in
! the  hydro grid.
! ilegel =>  grid level in which to perform the feedback
! ti     =>  initial time for the timestep (code units)
! dt     =>  real timestep length in code units
!-------------------------------------------------------------------------
  use pm_commons
  use amr_commons
  use rt_parameters
  integer::  ilevel
  real(dp):: dt
  integer::  igrid, jgrid, ipart, jpart, next_part
  integer::  ig, ip, npart1, npart2, icpu
  integer,dimension(1:nvector),save:: ind_grid, ind_part, ind_grid_part
!-------------------------------------------------------------------------
#if NGROUPS > 0
  if(.not.rt_advect)RETURN
  if(nstar_tot .le. 0 ) return
  if(numbtot(1,ilevel)==0)return ! number of grids in the level
  if(verbose)write(*,111)ilevel
  ! Gather star particles only.
  ! Loop over cpus
  do icpu=1,ncpu
     igrid=headl(icpu,ilevel) ! grid index
     ig=0                     ! index of grid with stars (in ind_grid)
     ip=0                     ! index of star particle   (in ind_part)
     ! Loop over grids
     do jgrid=1,numbl(icpu,ilevel)
        npart1=numbp(igrid)   ! Number of particles in the grid
        npart2=0              ! number of selected (i.e. star) particles

        ! Count star particles in the grid
        if(npart1 > 0)then
          ipart = headp(igrid)        ! particle index
           ! Loop over particles
           do jpart = 1, npart1
              ! Save next particle       <--- Very important !!!
              next_part = nextp(ipart)
              ! Select only star particles
              if(is_star(typep(ipart))) then
                 npart2 = npart2+1     ! only stars
              endif
              ipart = next_part        ! Go to next particle
           end do
        endif

        ! Gather star particles within the grid
        if(npart2 > 0)then
           ig = ig+1
           ind_grid(ig) = igrid
           ipart = headp(igrid)
           ! Loop over particles
           do jpart = 1, npart1
              ! Save next particle      <--- Very important !!!
              next_part = nextp(ipart)
              ! Select only star particles
              if(is_star(typep(ipart))) then
                 if(ig==0)then
                    ig=1
                    ind_grid(ig)=igrid
                 end if
                 ip = ip+1
                 ind_part(ip) = ipart
                 ind_grid_part(ip) = ig ! points to grid a star is in
              endif
              if(ip == nvector)then
                 call star_RT_vsweep( &
                      ind_grid,ind_part,ind_grid_part,ig,ip,dt,ilevel)
                 ip = 0
                 ig = 0
              end if
              ipart = next_part  ! Go to next particle
           end do
           ! End loop over particles
        end if
        igrid = next(igrid)   ! Go to next grid
     end do
     ! End loop over grids
     if(ip > 0) then
        call star_RT_vsweep( &
             ind_grid,ind_part,ind_grid_part,ig,ip,dt,ilevel)
     endif
  end do
  ! End loop over cpus

#ifndef RTZ
  if(heat_unresolved_HII.gt.0) &
       call heat_unresolved_HII_regions(ilevel,dtnew(ilevel))
#endif

111 format('   Entering star_rt_feedback for level ',I2)
#endif
END SUBROUTINE star_RT_feedback

!*************************************************************************
!*************************************************************************
! START PRIVATE SUBROUTINES AND FUNCTIONS*********************************

!*************************************************************************
FUNCTION getSEDLuminosity(X, Y, N, e0, e1)

! Compute and return luminosity in energy interval (e0,e1) [eV]
! in SED Y(X). Assumes X is in Angstroms and Y in Lo/Angstroms/Msun.
! (Lo=[Lo_sun], Lo_sun=[erg s-1]. total solar luminosity is
! Lo_sun=10^33.58 erg/s)
! returns: Photon luminosity in, [# s-1 Msun-1],
!                             or [eV s-1 Msun-1] if SED_isEgy=true
!-------------------------------------------------------------------------
  use rt_parameters,only:SED_isEgy
  use spectrum_integrator_module
  use constants,only:L_sun, c_cgs, hplanck, eV2erg
  real(kind=8):: getSEDLuminosity, X(n), Y(n), e0, e1
  integer :: N, species
  integer :: ion = 1                 ! irrelevant but must be included
  real(kind=8),parameter :: const=1.0e-8/hplanck/c_cgs
  ! const is a div by ph energy => ph count.  1e-8 is a conversion into
  ! cgs, since wly=[angstrom] h=[erg s-1], c=[cm s-1]
!-------------------------------------------------------------------------
  species          = 1                   ! irrelevant but must be included
  if(.not. SED_isEgy) then               !  Photon number per sec per Msun
     getSEDLuminosity = const &
          * integrateSpectrum(X, Y, N, e0, e1, species, ion, fLambda)
     getSEDLuminosity = getSEDLuminosity*L_sun ! Scale by solar luminosity
  else                             ! SED_isEgy=true -> eV per sec per Msun
     getSEDLuminosity = integrateSpectrum(X, Y, N, e0, e1, species, ion, f1)
     ! Scale by solar lum and convert to eV (bc group energies are in eV)
     getSEDLuminosity = getSEDLuminosity/eV2erg*L_sun
  endif
END FUNCTION getSEDLuminosity

!*************************************************************************
FUNCTION getSEDEgy(X, Y, N, e0, e1)

! Compute average energy, in eV, in energy interval (e0,e1) [eV] in SED
! Y(X). Assumes X is in Angstroms and Y is energy weight per angstrom
! (not photon count).
!-------------------------------------------------------------------------
  use constants,only:c_cgs, eV2erg, hplanck
  use spectrum_integrator_module
  real(dp):: getSEDEgy, X(N), Y(N), e0, e1, norm
  integer :: N,species
  integer :: ion = 1                 ! irrelevant but must be included
  real(dp),parameter :: const=1d8*hplanck*c_cgs/eV2erg! energy conversion
!-------------------------------------------------------------------------
  species      = 1                       ! irrelevant but must be included
  norm         = integrateSpectrum(X, Y, N, e0, e1, species, ion, fLambda)
  getSEDEgy    = const * &
                 integrateSpectrum(X, Y, N, e0, e1, species, ion, f1) / norm
END FUNCTION getSEDEgy

!*************************************************************************
FUNCTION getSEDcsn(X, Y, N, e0, e1, species, ion)

! Compute and return average photoionization
! cross-section, in cm^2, for a given energy interval (e0,e1) [eV] in
! SED Y(X). Assumes X is in Angstroms and that Y is energy weight per
! angstrom (not photon #).
! Species is a code for the ion in question: 1=HI, 2=HeI, 3=HeIII
!-------------------------------------------------------------------------
  use spectrum_integrator_module
  use rt_parameters,only:ionEVs
  real(kind=8):: getSEDcsn, X(N), Y(N), e0, e1, norm
  integer :: N, species, ion
!-------------------------------------------------------------------------
#ifdef RTZ
  if(e1 .gt. 0. .and. e1 .le. ionEvs(species, ion)) then
#else
  if(e1 .gt. 0. .and. e1 .le. ionEvs(species)) then
#endif
     getSEDcsn=0. ; RETURN    ! [e0,e1] below ionization energy of species
  endif
  norm     = integrateSpectrum(X, Y, N, e0, e1, species, ion, fLambda)
  getSEDcsn= integrateSpectrum(X, Y, N, e0, e1, species, ion, fSigLambda)/norm
END FUNCTION getSEDcsn

!************************************************************************
FUNCTION getSEDcse(X, Y, N, e0, e1, species, ion)

! Compute and return average energy weighted photoionization
! cross-section, in cm^2, for a given energy interval (e0,e1) [eV] in
! SED Y(X). Assumes X is in Angstroms and that Y is energy weight per
! angstrom (not photon #).
! Species is a code for the ion in question: 1=HI, 2=HeI, 3=HeIII
!-------------------------------------------------------------------------
  use spectrum_integrator_module
  use rt_parameters,only:ionEVs
  real(dp):: getSEDcse, X(N), Y(N), e0, e1, norm
  integer :: N, species, ion
!-------------------------------------------------------------------------
#ifdef RTZ
  if(e1 .gt. 0. .and. e1 .le. ionEvs(species, ion)) then
#else
  if(e1 .gt. 0. .and. e1 .le. ionEvs(species)) then
#endif
     getSEDcse=0. ; RETURN    ! [e0,e1] below ionization energy of species
  endif
  norm      = integrateSpectrum(X, Y, N, e0, e1, species, ion, f1)
  getSEDcse = integrateSpectrum(X, Y, N, e0, e1, species, ion, fSig) / norm
END FUNCTION getSEDcse

#ifdef CALIMA
!************************************************************************
FUNCTION getSEDla_dust(X, Y, N, e0, e1, species, ion)
! Compute the SED-averaged photon attenuation length for dust grains
! in [cm], for a given energy interval (e0,e1) [eV] in SED Y(X). Assumes X
! is in Angstroms and that Y is energy weight per angstrom (not photon #
! Species is just the idust bin for which we're computing the attenuation
! length.
!-------------------------------------------------------------------------
  use spectrum_integrator_module
  use rt_parameters,only:ionEVs
  real(dp):: getSEDla_dust, X(N), Y(N), e0, e1, norm
  integer :: N, species, ion
!-------------------------------------------------------------------------
  norm      = integrateSpectrum(X, Y, N, e0, e1, species, ion, fLambda)
  getSEDla_dust = integrateSpectrum(X, Y, N, e0, e1, species, ion, flaLambda_dust) / norm
END FUNCTION getSEDla_dust
!************************************************************************
FUNCTION getSEDcsa_dust(X, Y, N, e0, e1, species, ion)
! Compute the SED-averaged absorption cross-section for dust grains
! in [cm^2], for a given energy interval (e0,e1) [eV] in SED Y(X). Assumes X
! is in Angstroms and that Y is energy weight per angstrom (not photon #
! Species is just the idust bin for which we're computing the attenuation
! length.
!-------------------------------------------------------------------------
  use spectrum_integrator_module
  use rt_parameters,only:ionEVs
  real(dp):: getSEDcsa_dust, X(N), Y(N), e0, e1, norm
  integer :: N, species, ion
!-------------------------------------------------------------------------
  norm      = integrateSpectrum(X, Y, N, e0, e1, species, ion, fLambda)
  getSEDcsa_dust = integrateSpectrum(X, Y, N, e0, e1, species, ion, fAbsLambda_dust) / norm
END FUNCTION getSEDcsa_dust
!************************************************************************
FUNCTION getSEDcss_dust(X, Y, N, e0, e1, species, ion)
! Compute the SED-averaged scattering cross-section for dust grains
! in [cm^2], for a given energy interval (e0,e1) [eV] in SED Y(X). Assumes X
! is in Angstroms and that Y is energy weight per angstrom (not photon #
! Species is just the idust bin for which we're computing the attenuation
! length.
!-------------------------------------------------------------------------
  use spectrum_integrator_module
  use rt_parameters,only:ionEVs
  real(dp):: getSEDcss_dust, X(N), Y(N), e0, e1, norm
  integer :: N, species, ion
!-------------------------------------------------------------------------
  norm      = integrateSpectrum(X, Y, N, e0, e1, species, ion, fLambda)
  getSEDcss_dust = integrateSpectrum(X, Y, N, e0, e1, species, ion, fScLambda_dust) / norm
END FUNCTION getSEDcss_dust
!************************************************************************
FUNCTION getSEDcsr_dust(X, Y, N, e0, e1, species, ion)
! Compute the SED-averaged rad-pressure cross-section for dust grains
! in [cm^2], for a given energy interval (e0,e1) [eV] in SED Y(X). Assumes X
! is in Angstroms and that Y is energy weight per angstrom (not photon #
! Species is just the idust bin for which we're computing the attenuation
! length.
!-------------------------------------------------------------------------
  use spectrum_integrator_module
  use rt_parameters,only:ionEVs
  real(dp):: getSEDcsr_dust, X(N), Y(N), e0, e1, norm
  integer :: N, species, ion
!-------------------------------------------------------------------------
  norm      = integrateSpectrum(X, Y, N, e0, e1, species, ion, fLambda)
  getSEDcsr_dust = integrateSpectrum(X, Y, N, e0, e1, species, ion, fRpLambda_dust) / norm
END FUNCTION getSEDcsr_dust

!************************************************************************
FUNCTION getSEDcsrat_dust(X, Y, N, e0, e1, species, ion)
! Compute the SED-averaged RAT cross-section for dust grains
! in [cm^2], for a given energy interval (e0,e1) [eV] in SED Y(X). Assumes X
! is in Angstroms and that Y is energy weight per angstrom (not photon #).
! Species is just the dust bin index.
!-------------------------------------------------------------------------
   use spectrum_integrator_module
   real(dp):: getSEDcsrat_dust, X(N), Y(N), e0, e1, norm
   integer :: N, species, ion
!-------------------------------------------------------------------------
   norm         = integrateSpectrum(X, Y, N, e0, e1, species, ion, fLambda)
   getSEDcsrat_dust = integrateSpectrum(X, Y, N, e0, e1, species, ion, fRATLambda_dust) / norm
END FUNCTION getSEDcsrat_dust

!************************************************************************
FUNCTION getSEDcsa_pah(X, Y, N, e0, e1, species, ion)
! Compute the SED-averaged absorption cross-section for PAHs
! in [cm^2], for a given energy interval (e0,e1) [eV] in SED Y(X). Assumes X
! is in Angstroms and that Y is energy weight per angstrom (not photon #).
! Species follows the PAH charge-state indexing used in fAbsLambda_pah.
!-------------------------------------------------------------------------
   use spectrum_integrator_module
   use rt_parameters,only:ionEVs
   real(dp):: getSEDcsa_pah, X(N), Y(N), e0, e1, norm
   integer :: N, species, ion
!-------------------------------------------------------------------------
   norm      = integrateSpectrum(X, Y, N, e0, e1, species, ion, fLambda)
   getSEDcsa_pah = integrateSpectrum(X, Y, N, e0, e1, species, ion, fAbsLambda_pah) / norm
END FUNCTION getSEDcsa_pah

!************************************************************************
FUNCTION getSEDcss_pah(X, Y, N, e0, e1, species, ion)
! Compute the SED-averaged scattering cross-section for PAHs
! in [cm^2], for a given energy interval (e0,e1) [eV] in SED Y(X). Assumes X
! is in Angstroms and that Y is energy weight per angstrom (not photon #).
! Species follows the PAH charge-state indexing used in fScLambda_pah.
!-------------------------------------------------------------------------
   use spectrum_integrator_module
   use rt_parameters,only:ionEVs
   real(dp):: getSEDcss_pah, X(N), Y(N), e0, e1, norm
   integer :: N, species, ion
!-------------------------------------------------------------------------
   norm      = integrateSpectrum(X, Y, N, e0, e1, species, ion, fLambda)
   getSEDcss_pah = integrateSpectrum(X, Y, N, e0, e1, species, ion, fScLambda_pah) / norm
END FUNCTION getSEDcss_pah

!************************************************************************
FUNCTION getSEDcsr_pah(X, Y, N, e0, e1, species, ion)
! Compute the SED-averaged rad-pressure cross-section for PAHs
! in [cm^2], for a given energy interval (e0,e1) [eV] in SED Y(X). Assumes X
! is in Angstroms and that Y is energy weight per angstrom (not photon #).
! Species follows the PAH charge-state indexing used in fRpLambda_pah.
!-------------------------------------------------------------------------
   use spectrum_integrator_module
   use rt_parameters,only:ionEVs
   real(dp):: getSEDcsr_pah, X(N), Y(N), e0, e1, norm
   integer :: N, species, ion
!-------------------------------------------------------------------------
   norm      = integrateSpectrum(X, Y, N, e0, e1, species, ion, fLambda)
   getSEDcsr_pah = integrateSpectrum(X, Y, N, e0, e1, species, ion, fRpLambda_pah) / norm
END FUNCTION getSEDcsr_pah

#endif

#ifdef RTZ
FUNCTION getSEDcsn_dust(X, Y, N, e0, e1, species, ion)
   ! Compute and return average effective absorption cross section for dust
   ! in cm^2 H^-1, for a given energy interval (e0,e1) [eV] in
   ! SED Y(X). Assumes X is in Angstroms and that Y is energy weight per
   ! angstrom (not photon #).
   ! Species is a dummy variable here as we only have one cross section at the
   ! moment
!-------------------------------------------------------------------------
   use spectrum_integrator_module
   use rt_parameters,only:ionEVs
   real(kind=8):: getSEDcsn_dust, X(N), Y(N), e0, e1, norm
   integer :: N, species, ion
!-------------------------------------------------------------------------
   norm     = integrateSpectrum(X, Y, N, e0, e1, species, ion, fLambda_dust)
   getSEDcsn_dust= integrateSpectrum(X, Y, N, e0, e1, species, ion, fSigLambda_dust)/norm
END FUNCTION getSEDcsn_dust
#endif

!*************************************************************************
SUBROUTINE rebin_log(xint_log, yint_log,                                 &
               data,       nx,       ny,     x,     y,     nz,           &
               new_data, new_nx, new_ny, new_x, new_y      )

! Rebin the given 2d data into constant logarithmic intervals, using
! linear interpolation.
! xint_log,  => x and y intervals in the rebinned data. If negative,
! yint_log      these values represent the new number of bins.
! data       => The 2d data to be rebinned
! nx,ny      => Number of points in x and y in the original data
! nz         => Number of values in the data
! x,y        => x and y values for the data
! new_data  <=  The rebinned 2d data
! new_nx,ny <=  Number of points in x and y in the rebinned data
! new_x,y   <=  x and y point values for the rebinned data
!-------------------------------------------------------------------------
  real(kind=8):: xint_log, yint_log
  integer,intent(in):: nx, ny, nz
  integer::new_nx, new_ny
  real(kind=8),intent(in):: x(nx),y(ny)
  real(kind=8),intent(in):: data(nx,ny,nz)
  real(kind=8),dimension(:,:,:),allocatable:: new_data
  real(dp),dimension(:),allocatable:: new_x, new_lgx, new_y, new_lgy
  real(kind=8):: dx0, dx1, dy0, dy1, x_step, y_step
  real(kind=8):: x0lg, x1lg, y0lg, y1lg
  integer :: i, j, ix, iy, ix1, iy1
!-------------------------------------------------------------------------
  if(allocated(new_x)) deallocate(new_x)
  if(allocated(new_y)) deallocate(new_y)
  if(allocated(new_data)) deallocate(new_data)

  ! Find dimensions of the new_data and initialize it
  x0lg = log10(x(1));   x1lg = log10(x(nx))
  y0lg = log10(y(1));   y1lg = log10(y(ny))

  if(xint_log .lt. 0 .and. nx .gt. 1) then
     new_nx=int(-xint_log)                        ! xint represents wanted
     xint_log = (x1lg-x0lg)/(new_nx-1)            !     number of new bins
  else
     new_nx =int((x1lg-x0lg)/xint_log) + 1
  endif
  allocate(new_x(new_nx)) ; allocate(new_lgx(new_nx))
  do i = 0, new_nx-1                              !  initialize the x-axis
     new_lgx(i+1) = x0lg + i*xint_log
  end do
  new_x=10d0**new_lgx

  if(yint_log .lt. 0 .and. ny .gt. 1) then        ! yint represents wanted
     new_ny=int(-yint_log)                        !     number of new bins
     yint_log = (y1lg-y0lg)/(new_ny-1)
  else
     new_ny = int((y1lg-y0lg)/yint_log) + 1
  endif
  allocate(new_y(new_ny)) ; allocate(new_lgy(new_ny))
  do j = 0, new_ny-1                              !      ...and the y-axis
     new_lgy(j+1) = y0lg + j*yint_log
  end do
  new_y=10d0**new_lgy

  ! Initialize new_data and find values for each point in it
  allocate(new_data(new_nx, new_ny, nz))
  do j = 1, new_ny
     call locate(y, ny, new_y(j), iy)
     ! y(iy) <= new_y(j) <= y(iy+1)
     ! iy is lower bound, so it can be zero but not larger than ny
     if(iy < 1) iy=1
     if (iy < ny) then
        iy1  = iy + 1
        y_step = y(iy1) - y(iy)
        dy0  = max(new_y(j) - y(iy),    0.0d0)  / y_step
        dy1  = min(y(iy1)   - new_y(j), y_step) / y_step
     else
        iy1  = iy
        dy0  = 0.0d0 ;  dy1  = 1.0d0
     end if

     do i = 1, new_nx
        call locate(x, nx, new_x(i), ix)
        if(ix < 1) ix=1
        if (ix < nx) then
           ix1  = ix+1
           x_step = x(ix1)-x(ix)
           dx0  = max(new_x(i) - x(ix),    0.0d0)  / x_step
           dx1  = min(x(ix1)   - new_x(i), x_step) / x_step
        else
           ix1  = ix
           dx0  = 0.0d0 ;  dx1  = 1.0d0
        end if

        if (abs(dx0+dx1-1.0d0) .gt. 1.0d-6 .or.                          &
                                         abs(dy0+dy1-1.0d0) > 1.0d-6) then
           write(*,*) 'Screwed up the rebin interpolation ... '
           write(*,*) dx0+dx1,dy0+dy1
           call clean_stop
        end if

        new_data(i,j,:) =                                                &
             dx0 * dy0 * data(ix1,iy1,:) + dx1 * dy0 * data(ix, iy1,:) + &
             dx0 * dy1 * data(ix1,iy, :) + dx1 * dy1 * data(ix, iy, :)
     end do
  end do

  deallocate(new_lgx)
  deallocate(new_lgy)

END SUBROUTINE rebin_log

!*************************************************************************
SUBROUTINE write_SEDtable()

! Write the SED properties to a file (this is just in debugging, to check
! if the SEDs are being read correctly).
! Photon group properties: age [Gyr], metal mass fraction,
! luminosity [photons s-1 Msun-1], cumulative luminosity [photons Msun-1],
! group energy [ergs], csn_HX [cm2], cse_HX [cm2], where HX=H2, HI, HeI,
! and HeII; H2 and He are optional
!-------------------------------------------------------------------------
  use rt_parameters,only: nIons
#ifdef RTZ
  use rt_parameters,only: isH2_rtz
  use rtz_module, only: n_elements, elements
#endif
#ifdef CALIMA
  use hydro_parameters, only: ndust, npah, ndust_opt
  use dust_commons, only: dust_ratd, dust_pe_heating
#endif
  character(len=128)::filename
  integer::ip, i, j, k, nv, counter
!-------------------------------------------------------------------------

#ifdef RTZ
  ! the gas columns of init_SED_table: nv csn, cse pairs after L, Lacc, egy
  nv = 0
  do i=1,n_elements
     if (elements(i)%atomic_number.gt.0) then 
        nv = nv + 2 * (elements(i)%n_ions - 1)
     end if
  end do
  if (elements(1)%atomic_number.gt.0 .and. isH2_rtz) nv = nv + 2
#endif
  do ip=1,nSEDgroups
     write(filename,'(A, I1, A)') './SEDtables/SEDtable', ip, '.list'
     open(10, file=filename, status='unknown')
     write(10,*) SED_nA, SED_nZ

     do j = 1,SED_nz
        do i = 1,SED_nA
           write(10,900,advance='no')                                    &
                 SED_ages(i)        ,    SED_zeds(j)        ,            &
                 SED_table(i,j,ip,1),    SED_table(i,j,ip,2),            &
                 SED_table(i,j,ip,3)

#ifdef RTZ
           do k=1,(nv/2)-1
              write(10,901,advance='no') SED_table(i,j,ip,2+2*k), SED_table(i,j,ip,3+2*k)
           end do
           write(10,901) SED_table(i,j,ip,2+2*(nv/2)), SED_table(i,j,ip,3+2*(nv/2))
           counter = 3 + nv  ! the last gas column
#else
           if(nIons .gt. 1) then
             do k = 1,nIons-1
                 write(10,901,advance='no')                              &
                       SED_table(i,j,ip,2+2*k), SED_table(i,j,ip,3+2*k)
              enddo
           endif
           write(10,901)                                                 &
                 SED_table(i,j,ip,2+2*nIons), SED_table(i,j,ip,3+2*nIons)
           counter = 3 + 2*nIons  ! the last gas column
#endif
#ifdef CALIMA
           ! Export dust and PAH properties using counter calculated above
           if (ndust > 0) then
             do k=1,ndust_opt
                 write(10,901,advance='no')                              &
                       SED_table(i,j,ip,counter+3*(k-1)+1), &
                       SED_table(i,j,ip,counter+3*(k-1)+2), &
                       SED_table(i,j,ip,counter+3*(k-1)+3)
             end do
             counter = counter + 3*ndust_opt
             if (dust_ratd) then
                 write(10,901) SED_table(i,j,ip,counter+1)
                 counter = counter + ndust
             end if
             if (dust_pe_heating) then
                 write(10,901) SED_table(i,j,ip,counter+1)
                 counter = counter + ndust
             end if
           end if
           if (npah > 0) then
             do k=1,npah
                 write(10,901,advance='no')                              &
                       SED_table(i,j,ip,counter+6*(k-1)+1), &
                       SED_table(i,j,ip,counter+6*(k-1)+2), &
                       SED_table(i,j,ip,counter+6*(k-1)+3), &
                       SED_table(i,j,ip,counter+6*(k-1)+4), &
                       SED_table(i,j,ip,counter+6*(k-1)+5), &
                       SED_table(i,j,ip,counter+6*(k-1)+6)
             end do
           end if
#endif
        end do
     end do
     close(10)
  end do
900 format (ES15.4, ES15.4, ES15.4, ES15.4, f15.4)
901 format (ES15.4, ES15.4)

END SUBROUTINE write_SEDtable
!*************************************************************************
#ifdef RTZ
SUBROUTINE write_SEDtable_dust()

! Write the SED properties to a file (this is just in debugging, to check
! if the SEDs are being read correctly).
!-------------------------------------------------------------------------
  character(len=128)::filename
  integer::ip, i, j
!-------------------------------------------------------------------------
  do ip=1,nSEDgroups
     write(filename,'(A, I1, A)') './SEDtables/SEDtable_dust', ip, '.list'
     open(10, file=filename, status='unknown')
     write(10,*) SED_nA, SED_nZ

     do j = 1,SED_nz
        do i = 1,SED_nA
           write(10,900)                                                 &
                 SED_ages(i)        ,    SED_zeds(j)        ,            &
                 SED_table_dust(i,j,ip,1), SED_table_dust(i,j,ip,2), SED_table_dust(i,j,ip,3)
        end do
     end do
     close(10)
  end do
900 format (ES15.4, ES15.4, ES15.4, ES15.4, ES15.4)

END SUBROUTINE write_SEDtable_dust
#endif
!*************************************************************************
SUBROUTINE inp_SED_table(age, Z, nProp, same, ret)

! Compute SED property by interpolation from table.
! input/output:
! age   => Star population age [Gyrs]
! Z     => Star population metallicity [m_metals/m_tot]
! nprop => Number of property to fetch
!          1=log(photon # intensity [# Msun-1 s-1]),
!          2=log(cumulative photon # intensity [# Msun-1]),
!          3=avg_egy, 2+2*iIon=avg_csn, 3+2*iIon=avg_cse
! same  => If true then assume same age and Z as used in last call.
!          In this case the interpolation indexes can be recycled.
! ret   => The interpolated values of the sed property for every photon
!          group
!-------------------------------------------------------------------------
  use amr_commons
  use rt_parameters
  real(dp), intent(in):: age, Z
  real(dp):: lgAge, lgZ
  integer:: nProp
  logical:: same
  real(dp),dimension(:):: ret
  integer,save:: ia, iz
  real(dp),save:: da, da0, da1, dz, dz0, dz1
!-------------------------------------------------------------------------
  ! ia, iz: lower indexes: 0<ia<sed_nA etc.
  ! da0, da1, dz0, dz1: proportional distances from edges:
  ! 0<=da0<=1, 0<=da1<=1 etc.
  if(.not. same) then
     if(age.le.0d0) then
        lgAge=-4d0
     else
        lgAge = log10(age)
     endif
     lgZ=log10(Z)
     ia = min(max(floor((lgAge-SED_lgA0)/SED_dlgA ) + 2, 1  ),  SED_nA-1 )
     da = SED_ages(ia+1)-SED_ages(ia)
     da0= min( max(   (age-SED_ages(ia)) /da,       0. ), 1.          )
     da1= min( max(  (SED_ages(ia+1)-age)/da,       0. ), 1.          )

     if(is_SED_single_Z)then
        iz = 1
        dz0= 0.0d0
        dz1= 1.0d0
     else
        iz = min(max(floor((lgZ-SED_lgZ0)/SED_dlgZ ) + 1,   1  ),  SED_nZ-1 )
        dz = sed_Zeds(iz+1)-SED_Zeds(iz)
        dz0= min( max(   (Z-SED_zeds(iz)) /dz,         0. ),  1.         )
        dz1= min( max(  (SED_Zeds(iz+1)-Z)/dz,         0. ),  1.         )
     endif

     if (abs(da0+da1-1.0d0) > 1.0d-5 .or. abs(dz0+dz1-1.0d0) > 1.0d-5) then
        write(*,*) 'Screwed up the sed interpolation ... '
        write(*,*) da0+da1,dz0+dz1
        call clean_stop
     end if
  endif

  ret = da0 * dz0 * SED_table(ia+1, iz+1, :, nProp) + &
        da1 * dz0 * SED_table(ia,   iz+1, :, nProp) + &
        da0 * dz1 * SED_table(ia+1, iz,   :, nProp) + &
        da1 * dz1 * SED_table(ia,   iz,   :, nProp)

END SUBROUTINE inp_SED_table
!*************************************************************************
#ifdef RTZ
SUBROUTINE inp_SED_table_dust(age, Z, nProp, same, ret)

! Compute SED property by interpolation from table.
! input/output:
! age   => Star population age [Gyrs]
! Z     => Star population metallicity [m_metals/m_tot]
! nprop => Number of property to fetch
!          1=log(photon # intensity [# Msun-1 s-1]),
!          2=log(cumulative photon # intensity [# Msun-1]),
!          3=avg_egy, 2+2*iIon=avg_csn, 3+2*iIon=avg_cse
! same  => If true then assume same age and Z as used in last call.
!          In this case the interpolation indexes can be recycled.
! ret   => The interpolated values of the sed property for every photon
!          group
!-------------------------------------------------------------------------
  use amr_commons
  use rt_parameters
  real(dp), intent(in):: age, Z
  real(dp):: lgAge, lgZ
  integer:: nProp
  logical:: same
  real(dp),dimension(:):: ret
  integer,save:: ia, iz
  real(dp),save:: da, da0, da1, dz, dz0, dz1
!-------------------------------------------------------------------------
  ! ia, iz: lower indexes: 0<ia<sed_nA etc.
  ! da0, da1, dz0, dz1: proportional distances from edges:
  ! 0<=da0<=1, 0<=da1<=1 etc.
  if(.not. same) then
     if(age.le.0d0) then
        lgAge=-4d0
     else
        lgAge = log10(age)
     endif
     lgZ=log10(Z)
     ia = min(max(floor((lgAge-SED_lgA0)/SED_dlgA ) + 2, 1  ),  SED_nA-1 )
     da = SED_ages(ia+1)-SED_ages(ia)
     da0= min( max(   (age-SED_ages(ia)) /da,       0. ), 1.          )
     da1= min( max(  (SED_ages(ia+1)-age)/da,       0. ), 1.          )

     iz = min(max(floor((lgZ-SED_lgZ0)/SED_dlgZ ) + 1,   1  ),  SED_nZ-1 )
     dz = sed_Zeds(iz+1)-SED_Zeds(iz)
     dz0= min( max(   (Z-SED_zeds(iz)) /dz,         0. ),  1.         )
     dz1= min( max(  (SED_Zeds(iz+1)-Z)/dz,         0. ),  1.         )

     if (abs(da0+da1-1.0d0) > 1.0d-5 .or. abs(dz0+dz1-1.0d0) > 1.0d-5) then
        write(*,*) 'Screwed up the sed interpolation dust... '
        write(*,*) da0+da1,dz0+dz1
        call clean_stop
     end if
  endif

  ret = da0 * dz0 * SED_table_dust(ia+1, iz+1, :, nProp) + &
        da1 * dz0 * SED_table_dust(ia,   iz+1, :, nProp) + &
        da0 * dz1 * SED_table_dust(ia+1, iz,   :, nProp) + &
        da1 * dz1 * SED_table_dust(ia,   iz,   :, nProp)

END SUBROUTINE inp_SED_table_dust
#endif
!*************************************************************************
SUBROUTINE getNPhotonsEmitted(age1_Gyr, dt_Gyr, Z, ret)

! Compute number of photons emitted by a stellar particle per solar mass
! over a timestep.
! input/output:
! age1_Gyr => Star population age [Gyrs] at timestep end
! dt_gyr   => Timestep length in Gyr
! Z        => Star population metallicity [m_metals/m_tot]
! ret      => # of photons emitted per solar mass over timestep
!-------------------------------------------------------------------------
  use rt_parameters
  real(dp),intent(in):: age1_Gyr, dt_Gyr, Z
  real(dp),dimension(nSEDgroups):: ret, Lc0, Lc1
!-------------------------------------------------------------------------
  ! Lc0 = cumulative emitted photons at the start of the timestep
  call inp_SED_table(age1_Gyr-dt_Gyr, Z, 2, .false., Lc0)
  ! Lc1 = cumulative emitted photons at the end of the timestep
  call inp_SED_table(age1_Gyr, Z, 2, .false., Lc1)
  ret = max(Lc1-Lc0,0.)
  if(SED_isEgy) then ! Integrate correct energy rather than # of photons
     ! Divide emitted energy by group energy -> Photon count
     ret = ret / group_egy(1:nSEDgroups)
  endif
END SUBROUTINE getNPhotonsEmitted

#ifdef RTZ
FUNCTION blackbody(T, lambda) result(B_lam)
  ! Blackbody function B_lam
  ! Harley addition so that it is easier to make default
  ! cross sections 
  ! T --> temeprature [K]
  ! lambda --> wavelengths [A] 
  use safe_math, only: safe_exp
  use constants, only: c_cgs, hplanck, kB
  implicit none
  real(kind=8), intent(in):: T, lambda
  real(kind=8):: B_lam
  real(kind=8):: lambda_cm

  ! convert lambda in A to cm
  lambda_cm = 1.d-8 * lambda

  ! now compute B_lam
  B_lam = 2.d0 * hplanck * c_cgs * c_cgs / (lambda_cm**5.d0)
  B_lam = B_lam * (1.d0 / (safe_exp(hplanck * c_cgs / (lambda_cm * kB * T)) - 1.d0))

END FUNCTION blackbody

FUNCTION bb_lambda_min(L0, L1, T) result(lambda_min)
  ! Shortest wavelength [A] of a group's blackbody integration grid.  L1 = 0
  ! marks an unbounded top group (rt_init: "Upper bound=infinity"), for which
  ! hc/L1 is a division by zero; the grid then ends at L0 + 50 kT instead,
  ! where the Wien tail is below ~1e-17 of its value at L0.
  use constants, only: c_cgs, hplanck, kB, eV2erg
  implicit none
  real(kind=8), intent(in):: L0, L1, T
  real(kind=8):: lambda_min, E1

  E1 = L1
  if (L1 .eq. 0d0) E1 = L0 + 50d0 * kB * T / eV2erg
  lambda_min = (hplanck * c_cgs / (E1*eV2erg)) * 1d8 ! [A]

END FUNCTION bb_lambda_min

#ifdef RTZ
SUBROUTINE initialize_cross_sections_from_blackbody(T, group_L0, group_L1, group_csn, group_cse, group_csn_dust, isH2_rtz)
#else
SUBROUTINE initialize_cross_sections_from_blackbody(T, group_L0, group_L1, group_csn, group_cse, isH2_rtz)
#endif
  ! This subroutine initializes the cross sections of 
  ! each species to be consistent with a blackbody of
  ! a given temperature
  use constants, only: c_cgs, hplanck, eV2erg
  use rt_parameters, only: nGroups
  use rtz_module, only: elements, n_elements
  implicit none
  real(kind=8), intent(in):: T
  logical, intent(in):: isH2_rtz
  real(kind=8), intent(inout):: group_csn(nGroups,1:27,1:27), group_cse(nGroups,1:27,1:27)
#ifdef RTZ
  real(kind=8), intent(inout):: group_csn_dust(nGroups,3)
#endif
  real(kind=8), intent(in):: group_L0(nGroups), group_L1(nGroups)
  real(kind=8):: lambda_min, lambda_max, delta_lambda, tmp
  real(kind=8):: X(1000), Y(1000)
  integer:: ip, ii, jj

  ! Loop over groups
  do ip = 1, nGroups
     ! No update for non-SED groups (L0>L1):
     if(group_L0(ip).ne. 0d0 .and. group_L1(ip) .ne. 0d0 .and. &
          &  (group_L0(ip) .ge. group_L1(ip)) ) cycle

     ! Fill out the X and Y arrays for integration
     lambda_max = (hplanck * c_cgs / (group_L0(ip)*eV2erg)) * 1d8 ! [A]
     lambda_min = bb_lambda_min(group_L0(ip), group_L1(ip), T) ! [A]
     delta_lambda = (lambda_max - lambda_min) / 999.d0

     ! Initialize X and Y arrays and fill them out
     X = 0.d0
     Y = 0.d0
     do ii=1, 1000
        X(ii) = lambda_min + (delta_lambda * (real(ii,kind=8)-1.d0))
        Y(ii) = blackbody(T, X(ii))
     end do

     ! Loop over elements
     do ii=1, n_elements 
        ! Check if we actually use the element
        if (elements(ii)%atomic_number.gt.0) then 
           ! Loop over ionization states
           do jj=1,elements(ii)%n_ions-1 !loop over ionization states
              ! Only fill entries the rt_groups namelist left at zero: the
              ! blackbody is a default, not an override.
              if (group_csn(ip,ii,jj) .eq. 0d0) &
                   & group_csn(ip,ii,jj) = getSEDcsn(X, Y, 1000, group_L0(ip), group_L1(ip), ii, jj)
              if (group_cse(ip,ii,jj) .eq. 0d0) &
                   & group_cse(ip,ii,jj) = getSEDcse(X, Y, 1000, group_L0(ip), group_L1(ip), ii, jj)
           end do ! End loop over ionization states
        end if
     end do ! End loop over elements

     ! Deal with molecules separately
     if (elements(1)%atomic_number.gt.0 .and. isH2_rtz) then
        if (group_csn(ip,1,3) .eq. 0d0) &
             & group_csn(ip,1,3) = getSEDcsn(X, Y, 1000, group_L0(ip), group_L1(ip), 1, 3)
        if (group_cse(ip,1,3) .eq. 0d0) &
             & group_cse(ip,1,3) = getSEDcse(X, Y, 1000, group_L0(ip), group_L1(ip), 1, 3)
     end if

#ifdef RTZ
     do ii=1,3
        if (group_csn_dust(ip,ii) .eq. 0d0) &
             & group_csn_dust(ip,ii) = getSEDcsn_dust(X, Y, 1000, group_L0(ip), group_L1(ip), ii, 0)
     end do
#endif

  end do ! End loop over groups

END SUBROUTINE initialize_cross_sections_from_blackbody

SUBROUTINE initialize_group_energies_from_blackbody(T, group_L0, group_L1, group_egy)
  ! This subroutine initializes the cross sections of 
  ! each species to be consistent with a blackbody of
  ! a given temperature
  use constants, only: c_cgs, hplanck, eV2erg
  use rt_parameters, only: nGroups
  use rtz_module, only: elements, n_elements
  implicit none
  real(kind=8), intent(in):: T
  real(kind=8), intent(in):: group_L0(nGroups), group_L1(nGroups)
  real(kind=8), intent(inout):: group_egy(nGroups)
  real(kind=8):: lambda_min, lambda_max, delta_lambda
  real(kind=8):: X(1000), Y(1000)
  integer:: ip, ii

  ! Loop over groups
  do ip = 1, nGroups
     ! No update for non-SED groups (L0>L1):
     if(group_L0(ip).ne. 0d0 .and. group_L1(ip) .ne. 0d0 .and. &
          &  (group_L0(ip) .ge. group_L1(ip)) ) cycle

     ! Fill out the X and Y arrays for integration
     lambda_max = (hplanck * c_cgs / (group_L0(ip)*eV2erg)) * 1d8 ! [A]
     lambda_min = bb_lambda_min(group_L0(ip), group_L1(ip), T) ! [A]
     delta_lambda = (lambda_max - lambda_min) / 1000.0

     ! Initialize X and Y arrays and fill them out
     X = 0.d0
     Y = 0.d0
     do ii=1, 1000
        X(ii) = lambda_min + (delta_lambda * (real(ii,kind=8)-1.d0))
        Y(ii) = blackbody(T, X(ii))
     end do

     ! Only fill groups the rt_groups namelist left at zero
     if (group_egy(ip) .eq. 0d0) &
          & group_egy(ip) = getSEDEgy(X, Y, 1000, group_L0(ip), group_L1(ip))

  end do

END SUBROUTINE initialize_group_energies_from_blackbody

#ifdef INDIVIDUAL_SINK_STARS
SUBROUTINE init_popII_stellar_properties()
  use amr_commons, only: myid
  use hydro_parameters, only: data_dir
  implicit none

  if (myid.eq.1) write(*,*) "Loading in Pop. II stellar data"

  ! Harley formatted this in python so we should be able to simply read it in as a 3D array
  open(unit=10, file=trim(data_dir)//'/popII_data/mist_stellar_props.bin', access='stream', form='unformatted', status='old', action='read')
  read(10) mist_stellar_props
  close(10)

END SUBROUTINE init_popII_stellar_properties

SUBROUTINE init_popII_table(group_L0, group_L1)
! Initializes pop III data in terms of photons/s emitted by each group
  use amr_commons, only: myid
  use rt_parameters, only: nGroups
  use spectrum_integrator_module
  use constants, only: c_cgs, eV2erg, sb, pi, hplanck, L_sun
  implicit none
  real(dp), intent(in):: group_L0(nGroups), group_L1(nGroups)
  real(dp):: X(100000), Y(100000)
  integer:: i, j, ii, ip
  real(dp):: lambda_max, lambda_min, delta_lambda
  real(dp):: rescale_factor, atmosphere_scale

  if (myid.eq.1) write(*,*) "Initializing Pop. II radiation fields"

  ! If we integrate the planck function over all frequencies, we
  ! get sigma T^4 / pi. So we need to rescale our integrals 
  ! by this value divided by the luminosity of the star
  do i=1,15 ! Loop over metallicity
     do j=1,55 ! Loop over stellar mass
        rescale_factor = (10.d0**mist_stellar_props(i,j,3) * L_sun) / (sb * ((10.d0**mist_stellar_props(i,j,2))**4.d0) / pi)

        ! Loop over groups
        do ip = 1, nGroups

           ! No update for non-SED groups (L0>L1):
          if(group_L0(ip).ne. 0d0 .and. group_L1(ip) .ne. 0d0 .and. &
                &  (group_L0(ip) .ge. group_L1(ip)) ) cycle

           ! Fill out the X and Y arrays for integration
           lambda_max = (hplanck * c_cgs / (group_L0(ip)*eV2erg)) * 1d8 ! [A]
           lambda_min = bb_lambda_min(group_L0(ip), group_L1(ip), 10.d0**mist_stellar_props(i,j,2)) ! [A]
           delta_lambda = (lambda_max - lambda_min) / 100000.0

           ! Initialize X and Y arrays and fill them out
           X = 0.d0
           Y = 0.d0
           do ii=1, 100000
              atmosphere_scale = 1.0
              X(ii) = lambda_min + (delta_lambda * (real(ii,kind=dp)-1.d0))
              if (X(ii).lt.912.d0) atmosphere_scale = 0.75d0
              if (X(ii).lt.228.d0) atmosphere_scale = 0.25d0
              Y(ii) = atmosphere_scale * blackbody((10.d0**mist_stellar_props(i,j,2)), X(ii)) / (hplanck * c_cgs / (X(ii)*1e-8)) ! Convert to photon number
              X(ii) = X(ii) * 1.d-8
           end do

           ! Integrate to get the number of photons
           mist_nphot(i,j,ip) = trapz1(X,Y,100000) * rescale_factor

        end do ! End loop over groups
     end do ! End loop over stellar masses
  end do ! End loop over metallicity

END SUBROUTINE init_popII_table

SUBROUTINE init_popIII_table(group_L0, group_L1)
! Initializes pop III data in terms of photons/s emitted by each group
  use amr_commons, only: myid
  use rt_parameters, only: nGroups
  use spectrum_integrator_module
  use constants, only: c_cgs, eV2erg, sb, pi, hplanck, L_sun
  implicit none
  real(dp), intent(in):: group_L0(nGroups), group_L1(nGroups)
  real(dp):: X(100000), Y(100000)
  integer:: i, ii, ip
  real(dp):: lambda_max, lambda_min, delta_lambda
  real(dp):: rescale_factor, atmosphere_scale

  if (myid.eq.1) write(*,*) "Initializing Pop. III radiation fields"

  ! If we integrate the planck function over all frequencies, we
  ! get sigma T^4 / pi. So we need to rescale our integrals 
  ! by this value divided by the luminosity of the star
  do i=1,59
     rescale_factor = (10.d0**larkin_llum(i) * L_sun) / (sb * (larkin_temp(i)**4.d0) / pi)

     ! Loop over groups
     do ip = 1, nGroups

        ! No update for non-SED groups (L0>L1):
        if(group_L0(ip).ne. 0d0 .and. group_L1(ip) .ne. 0d0 .and. &
             &  (group_L0(ip) .ge. group_L1(ip)) ) cycle

        ! Fill out the X and Y arrays for integration
        lambda_max = (hplanck * c_cgs / (group_L0(ip)*eV2erg)) * 1d8 ! [A]
        lambda_min = bb_lambda_min(group_L0(ip), group_L1(ip), larkin_temp(i)) ! [A]
        delta_lambda = (lambda_max - lambda_min) / 100000.0

        ! Initialize X and Y arrays and fill them out
        X = 0.d0
        Y = 0.d0
        do ii=1, 100000
           atmosphere_scale = 1.0
           X(ii) = lambda_min + (delta_lambda * (real(ii,kind=dp)-1.d0))
           if (X(ii).lt.912.d0) atmosphere_scale = 0.75d0
           if (X(ii).lt.228.d0) atmosphere_scale = 0.25d0
           Y(ii) = atmosphere_scale * blackbody(larkin_temp(i), X(ii)) / (hplanck * c_cgs / (X(ii)*1e-8)) ! Convert to photon number
           X(ii) = X(ii) * 1.d-8
        end do

        ! Integrate to get the number of photons
        larkin_nphot(i,ip) = trapz1(X,Y,100000) * rescale_factor

     end do

  end do
  popIII_table_ready = .true.
END SUBROUTINE init_popIII_table

FUNCTION get_popIII_temp_from_mass(mass) result(T)
  ! Return the surface temperature of the Pop III star
  ! given its mass
  implicit none
  real(dp), intent(in):: mass
  real(dp):: T
  real(dp):: frac_low, frac_high
  integer:: idx, i

  ! No extrapolation
  if (mass.lt.larkin_mass(1)) then
     T = larkin_temp(1)
     return
  end if

  if (mass.ge.larkin_mass(59)) then
     T = larkin_temp(59)
     return
  end if

  ! 1D interpolation
  idx = 1
  do i=1,58
     if (mass.ge.larkin_mass(i) .and. mass.lt.larkin_mass(i+1)) then
        idx = i
     end if
  end do

  frac_high = (mass - larkin_mass(idx)) / (larkin_mass(idx+1) - larkin_mass(idx))
  frac_low = 1.d0 - frac_high

  T = (frac_low * larkin_temp(idx)) + (frac_high * larkin_temp(idx+1))

END FUNCTION get_popIII_temp_from_mass

FUNCTION interpolate_popII_age(mass) result(main_sequence_lifetime)
  ! Fit to the main sequence age of a star for all metallicities in MIST
  ! A 6th degree polynomial works very well
  implicit none
  real(dp), intent(in):: mass
  real(dp):: main_sequence_lifetime
  real(dp):: log_mass

  ! Initialize
  main_sequence_lifetime = 0.d0

  ! No extrapolation
  log_mass = LOG10(MIN(MAX(mass,0.1d0),300.d0))

  main_sequence_lifetime = main_sequence_lifetime + (-0.01238189d0 * (log_mass**6.d0)) 
  main_sequence_lifetime = main_sequence_lifetime + (0.11748747d0 * (log_mass**5.d0)) 
  main_sequence_lifetime = main_sequence_lifetime + (-0.44017475d0 * (log_mass**4.d0))
  main_sequence_lifetime = main_sequence_lifetime + (0.6436884d0 * (log_mass**3.d0))
  main_sequence_lifetime = main_sequence_lifetime + (0.50033302d0 * (log_mass**2.d0))
  main_sequence_lifetime = main_sequence_lifetime + (-3.21486962d0 * log_mass) + 9.80173894d0

  ! Convert to Myr
  main_sequence_lifetime = (10.d0**main_sequence_lifetime) / 1.d6

END FUNCTION interpolate_popII_age

FUNCTION interpolate_popII_table(log_fe_over_h,mass,ig) result(nphot_per_second)
  ! Function to get the number of photons emitted by a Pop II star
  ! of a given metallicity and mass
  implicit none
  real(dp), intent(in):: log_fe_over_h,mass
  integer, intent(in):: ig
  real(dp):: nphot_per_second
  real(dp):: met_loc, mass_loc, tx, ty
  real(dp):: f11, f21, f12, f22
  integer:: idx_met, idx_mass, i

  ! Initialize
  nphot_per_second = 0.d0

  ! No emission from low mass stars...sorry
  if (mass.lt.mist_mass(1)) then
     nphot_per_second = 0.d0
     return
  end if

  ! No extrapolation for metallicity
  met_loc = MIN(MAX(log_fe_over_h,mist_fe_over_h(1)),mist_fe_over_h(15))

  ! No extrapolation for mass
  mass_loc = MIN(mass,mist_mass(55))

  ! Get the relevent indices in the mass and metallicity arrays
  idx_met = 1
  do i=1,14
     if (met_loc.ge.mist_fe_over_h(i) .and. met_loc.le.mist_fe_over_h(i+1)) then
        idx_met = i
     end if
  end do

  idx_mass = 1
  do i=1,54
     if (mass_loc.ge.mist_mass(i) .and. mass_loc.le.mist_mass(i+1)) then
        idx_mass = i
     end if
  end do

  ! Get function values at corners
  f11 = mist_nphot(idx_met,   idx_mass, ig)
  f21 = mist_nphot(idx_met+1, idx_mass, ig)
  f12 = mist_nphot(idx_met,   idx_mass+1, ig)
  f22 = mist_nphot(idx_met+1, idx_mass+1, ig)

  ! Normalize distances
  tx = (met_loc - mist_fe_over_h(idx_met)) / (mist_fe_over_h(idx_met+1) - mist_fe_over_h(idx_met))
  ty = (mass_loc - mist_mass(idx_mass)) / (mist_mass(idx_mass+1) - mist_mass(idx_mass))

  ! Bilinear interpolation formula
  nphot_per_second = (1.0d0 - tx)*(1.0d0 - ty)*f11 + tx*(1.0d0 - ty)*f21 + (1.0d0 - tx)*ty*f12 + tx*ty*f22

END FUNCTION interpolate_popII_table

FUNCTION interpolate_popIII_table(T,ig) result(nphot_per_second)
  ! Function to get the number of photons emitted by a Pop III star
  ! of a given blackbody temperature
  implicit none
  real(dp), intent(in):: T
  integer, intent(in):: ig
  real(dp):: nphot_per_second
  real(dp):: T_loc, frac_low, frac_high
  integer:: idx, i

  T_loc = T

  ! No extrapolation
  if (T_loc.lt.larkin_temp(1)) then
     nphot_per_second = larkin_nphot(1,ig)
     return
  end if

  if (T_loc.ge.larkin_temp(59)) then
     nphot_per_second = larkin_nphot(59,ig)
     return
  end if

  ! 1D interpolation
  idx = 1
  do i=1,58
     if (T_loc.ge.larkin_temp(i) .and. T_loc.lt.larkin_temp(i+1)) then
        idx = i
     end if
  end do

  frac_high = (T_loc - larkin_temp(idx)) / (larkin_temp(idx+1) - larkin_temp(idx))
  frac_low = 1.d0 - frac_high

  nphot_per_second = (frac_low * larkin_nphot(idx,ig)) + (frac_high * larkin_nphot(idx+1,ig))

END FUNCTION interpolate_popIII_table

#endif

#endif

#if NGROUPS > 0
!*************************************************************************
SUBROUTINE star_RT_vsweep(ind_grid,ind_part,ind_grid_part,ng,np,dt,ilevel)

! This routine is called by subroutine star_rt_feedback.
! Each star particle dumps a number of photons into the nearest grid cell
! using array rtunew.
! Radiation is injected into cells at level ilevel, but it is important
! to know that ilevel-1 cells may also get some radiation. This is due
! to star particles that have just crossed to a coarser level.
!
! ind_grid      =>  grid indexes in amr_commons (1 to ng)
! ind_part      =>  star indexes in pm_commons(1 to np)
! ind_grid_part =>  points from star to grid (ind_grid) it resides in
! ng            =>  number of grids
! np            =>  number of stars
! dt            =>  timestep length in code units
! ilevel        =>  amr level at which we're adding radiation
!-------------------------------------------------------------------------
  use amr_commons
  use pm_commons
  use rt_hydro_commons
  use rt_parameters
  integer::ng,np,ilevel
  integer,dimension(1:nvector)::ind_grid
  integer,dimension(1:nvector)::ind_grid_part,ind_part
  real(dp)::dt
  !-----------------------------------------------------------------------
  integer::i,j,idim,nx_loc,ip
  real(dp)::dx,dx_loc,scale,vol_loc
  ! Grid based arrays
  real(dp),dimension(1:nvector,1:ndim),save::x0
  integer ,dimension(1:nvector),save::ind_cell
  integer ,dimension(1:nvector,1:threetondim),save::nbors_father_cells
  ! Particle based arrays
  logical,dimension(1:nvector),save::ok
  real(dp),dimension(1:nvector,ngroups),save::part_NpInp
  real(dp),dimension(1:nvector,1:ndim),save::x
  integer ,dimension(1:nvector,3),save::id=0,igd=0,icd=0
  integer ,dimension(1:nvector),save::igrid,icell,indp,kg
  real(dp),dimension(1:3)::skip_loc
  ! units and temporary quantities
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v, scale_Np  &
       & , scale_Fp, age, z=0., scale_inp, scale_Nphot, dt_Gyr           &
       & , dt_loc_Gyr, scale_msun, mass, t_sne_Gyr
  real(dp),parameter::vol_factor=2**ndim   ! Vol factor for ilevel-1 cells
!-------------------------------------------------------------------------
  if(.not. metal) z = max(z_ave*0.02, 10d-5)![m_metals/m_tot]
  ! Conversion factor from user units to cgs units
  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  call rt_units(scale_Np, scale_Fp)
  dt_Gyr = dt*scale_t*sec2Gyr
  ! Mesh spacing in ilevel
  dx = 0.5D0**ilevel
  nx_loc = (icoarse_max - icoarse_min + 1)
  skip_loc = (/0.0d0,0.0d0,0.0d0/)
  if(ndim>0)skip_loc(1) = dble(icoarse_min)
  if(ndim>1)skip_loc(2) = dble(jcoarse_min)
  if(ndim>2)skip_loc(3) = dble(kcoarse_min)
  scale = boxlen/dble(nx_loc) ! usually scale == 1
  dx_loc = dx*scale
  vol_loc = dx_loc**ndim
  scale_inp = rt_esc_frac * scale_d / scale_np / vol_loc / M_sun
  scale_nPhot = vol_loc * scale_np * scale_l**ndim / 1d50
  scale_msun = scale_d * scale_l**ndim / M_sun
  t_sne_Gyr = t_sne / 1d3

  ! Lower left corners of 3x3x3 grid-cubes (with given grid in center)
  do idim = 1, ndim
     do i = 1, ng
        x0(i,idim) = xg(ind_grid(i),idim) - 3.0D0*dx
     end do
  end do

  ! Gather 27 neighboring father cells (should be present anytime !)
  do i=1,ng
     ind_cell(i) = father(ind_grid(i))
  end do
  call get3cubefather(&
          ind_cell, nbors_father_cells, ng, ilevel)
  ! now nbors_father_cells are a cube of 27 cells with ind_cell in the middle

  ! Rescale position of stars to positions within 3x3x3 cell supercube
  do idim = 1, ndim
     do j = 1, np
        x(j,idim) = xp(ind_part(j),idim)/scale + skip_loc(idim)
        x(j,idim) = x(j,idim) - x0(ind_grid_part(j),idim)
        x(j,idim) = x(j,idim)/dx
        ! so 0<x<2 is bottom cell, ...., 4<x<6 is top cell
     end do
  end do

  ! NGP at level ilevel
  do idim=1,ndim
     do j=1,np
        id(j,idim) = int(x(j,idim)) ! So id=0-5 is the cell (in the
     end do                         ! 3x3x3 supercube) containing the star
  end do

  ! Compute parent grids
  do idim = 1, ndim
     do j = 1, np
        igd(j,idim) = id(j,idim)/2 ! must be 0, 1 or 2
     end do
  end do
  do j = 1, np
     kg(j) = 1 + igd(j,1) + 3*igd(j,2) + 9*igd(j,3) ! 1 to 27
  end do
  do j = 1, np
     igrid(j) = son(nbors_father_cells(ind_grid_part(j),kg(j)))
     ! grid (not cell) containing the star
  end do

  ! Check if particles are entirely in level ilevel.
  ! This should always be the case in post-processing
  ok(1:np) = .true.
  do j = 1, np
     ok(j) = ok(j) .and. igrid(j) > 0
  end do ! if ok(j) is true then particle j's cell contains a grid.
  ! Otherwise it is a leaf, and we need to fill it with radiation.

  ! Compute parent cell position within it's grid
  do idim = 1, ndim
     do j = 1, np
        if( ok(j) ) then
           icd(j,idim) = id(j,idim) - 2*igd(j,idim) ! 0 or 1
        end if
     end do
  end do
  do j = 1, np
     if( ok(j) ) then
        icell(j) = 1 + icd(j,1) + 2*icd(j,2) + 4*icd(j,3) ! 1 to 8
     end if
  end do

  if(rt_nsubcycle .gt. 1) then
     ! Find all particles that have moved to a coarser level
     ! and assign their injection to the closest cell in
     ! the grid originally owning the particle.

     ! Compute parent cell position within ind_grid(ind_grid_part(j)):
     do idim = 1, ndim
        do j = 1, np
           if( .not. ok(j) ) then
              ! For each dim, if id=0,1,2 then icd=0,
              !               if id=3,4,5 then icd=1
              icd(j,idim) = id(j,idim)/3 ! 0 or 1
           end if
        end do
     end do
     do j = 1, np
        if( .not. ok(j) ) then
           icell(j) = 1 + icd(j,1) + 2*icd(j,2) + 4*icd(j,3) ! 1 to 8
           ! Use the original owner grid:
           igrid(j) = ind_grid(ind_grid_part(j))
           ok(j) = .true. ! So never injecting into coarser level
        end if
     end do
  endif

  ! Compute parent cell adress and particle radiation contribution
  do j = 1, np
     if(metal)z= max(zp(ind_part(j)), 10d-5)      !      [m_metals/m_tot]
     call getAgeGyr(tp(ind_part(j)), age)          !  End-of-dt age [Gyrs]
     ! Possibilities:     Born i) before dt, ii) within dt, iii) after dt:
     dt_loc_Gyr = max(min(dt_Gyr, age), 0.)
     call getNPhotonsEmitted(age,dt_loc_Gyr,z,part_NpInp(j,1:nSEDgroups))
     mass = mp(ind_part(j))
     if(age.gt.t_sne_Gyr) then
        ! Account for stellar mass loss - SED uses initial population mass
        mass = mass / (1d0-eta_sn)
     endif
     part_NpInp(j,:) = part_NpInp(j,:)*mass*scale_inp !#photons

     if(showSEDstats .and. nSEDgroups .gt. 0) then
        step_nPhot = step_nPhot+part_NpInp(j,1)*scale_nPhot
        step_nStar = step_nStar+dt_loc_Gyr*Gyr2sec/scale_t
        ! step_mStar = step_mStar+mass * scale_msun             &
        !      * dt_loc_Gyr * Gyr2sec / scale_t
        step_mStar = step_mStar+mp(ind_part(j)) * scale_msun             &
                                          * dt_loc_Gyr * Gyr2sec / scale_t
     endif

     if( ok(j) )then
        indp(j) = ncoarse + (icell(j)-1)*ngridmax + igrid(j)
     else
        indp(j) = nbors_father_cells(ind_grid_part(j),kg(j))
     end if
  end do
  ! Increase photon density in cell due to stellar radiation
  do j=1,np
     if( ok(j) ) then                                      !   ilevel cell
        do ip=1,nSEDgroups
           rtunew(indp(j),iGroups(ip)) &
                = rtunew(indp(j),iGroups(ip))+part_NpInp(j,ip)
        end do
     else                                                  ! ilevel-1 cell
        do ip=1,nSEDgroups
           rtunew(indp(j),iGroups(ip)) = rtunew(indp(j),iGroups(ip))     &
                + part_NpInp(j,ip) / vol_factor
        end do
     endif
  end do

END SUBROUTINE star_RT_vsweep
#endif
END MODULE SED_module

#ifndef RTZ
!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
! Module for UV table of redshift dependent photon fluxes, cross sections
! and photon energies, per photon group. This is mainly useful for
! calculating heating rates due to the homogeneous UV background in the
! cooling-module, and for  radiative transfer of the UV background, where
! we then assign intensities, average cross sections and energies to UV
! photon groups.
!
! There are two tables of UV properties:
! UV_rates_table: Integrated ionization and heating rates for a
!                 homogeneous UV background.
! UV_groups_table: UV properties integrated over each photon group
!                 wavelength interval: photon flux, average energy,
!                 average cross section, energy weighted cross section.
!_________________________________________________________________________
!
MODULE UV_module
!_________________________________________________________________________
  use amr_parameters,only:dp
  use spectrum_integrator_module
  use rt_parameters,only:nIons, nIonsUsed, ionEVs, nGroups
  use constants,only:pi, c_cgs, eV2erg, hplanck

  implicit none

  PUBLIC nUVgroups, iUVvars_cool, UV_fluxes_cgs, init_UV_background      &
       , inp_UV_rates_table, inp_UV_groups_table, UV_minz, UV_maxz       &
       , update_UVsrc, iUVgroups

  PRIVATE   ! default

  ! UV properties for different redshifts---------------------------------
  integer::UV_nz
  real(dp),allocatable,dimension(:)::UV_zeds
  ! Redshift interval
  real(dp)::UV_minz, UV_maxz
  ! Table of integrated ionization and heating rates per ion species
  ! (UV_nz, nIons, 2):(z, nIon, ionization rate [# s-1]: Hrate [erg s-1])
  real(dp),allocatable,dimension(:,:,:)::UV_rates_table
  ! rt_n_UVsrc vectors of redshift dependent fluxes for UV background
  real(dp),allocatable::UV_fluxes_cgs(:)    !                    [#/cm2/s]
  integer::nUVgroups=0                      !        # of UV photon groups
  ! UV group indexes among nGroup groups,
  ! UV Np indexes among solve_cooling vars:
  integer,allocatable::iUVgroups(:),iUVvars_cool(:)
  ! Table of photon group props (UV_nz, nUVgroups, 1+2*nIons):
  !(z, group, flux [#/cm2/s]: nIons*csn [cm-2]: nIons*egy [eV])
  real(dp),allocatable,dimension(:,:,:)::UV_groups_table
  ! The tables do not have constant redshift intervals, so we need to
  ! first locate the correct interval when doing interpolation.
  ! ----------------------------------------------------------------------

CONTAINS

!*************************************************************************
SUBROUTINE init_UV_background()
! Initiate UV props table, which gives photon fluxes and average photon
! cross sections and energies of each photon group as a function of z.
! The data is read from a file specified by uv_file containing:
! a) number of redshifts
! b) redshifts (increasing order)
! c) number of wavelengths
! d) wavelengths (increasing order) [Angstrom]
! e) fluxes per (redshift,wavelength) [photons cm-2 s-1 A-1 sr-1]
!-------------------------------------------------------------------------
  use amr_commons,only:myid,ncpu
  use rt_parameters
  use SED_module
  use mpi_mod
#ifndef WITHOUTMPI
  use amr_commons,only:IOGROUPSIZE
  real(kind=8),allocatable  :: tbl2(:,:)
  integer::dummy_io,info2,ierr
#endif
  integer:: nLs                                 ! # of bins of wavelength
  real(kind=8),allocatable  :: Ls(:)            ! Wavelengths
  real(kind=8),allocatable  :: UV(:,:)          ! UV f(lambda,z)
  real(kind=8),allocatable  :: tbl(:,:)
  integer::i,iz,ip,ii
  logical::ok
  real(kind=8)::pL0,pL1
  integer,parameter::tag=1133
!-------------------------------------------------------------------------
  ! First check if there is any need for UV setup:
  if(rt_UVsrc_nHmax .le. 0d0 .and. .not. haardt_madau) return

  if(myid==1) print*,'Initializing UV background'

  ! Read UV spectra from file---------------------------------------------
  if(UV_FILE .eq. '') &
       call get_environment_variable('RAMSES_UV_FILE', UV_FILE)
  inquire(file=TRIM(uv_file), exist=ok)
  if(.not. ok)then
     if(myid.eq.1) then
        write(*,*)'Cannot access UV file ',TRIM(uv_file)
        write(*,*)'File '//TRIM(uv_file)//' not found'
        write(*,*)'You need to set the RAMSES_UV_FILE envvar' // &
                  ' to the correct path, or use the namelist var uv_file'
     endif
     call clean_stop
  end if

  ! Wait for the token
#ifndef WITHOUTMPI
  if(IOGROUPSIZE>0) then
     if (mod(myid-1,IOGROUPSIZE)/=0) then
        call MPI_RECV(dummy_io,1,MPI_INTEGER,myid-1-1,tag,&
             & MPI_COMM_WORLD,MPI_STATUS_IGNORE,info2)
     end if
  endif
#endif

  ! Read redshifts, wavelengths and spectra
  open(unit=10,file=TRIM(uv_file),status='old',form='unformatted')
  read(10) UV_nz ; allocate(UV_zeds(UV_nz)) ; read(10) UV_zeds(:)
  read(10) nLs   ; allocate(Ls(nLs))        ; read(10) Ls(:)
  allocate(UV(nLs,UV_nz))                   ; read(10) UV(:,:)
  close(10)

  ! Send the token
#ifndef WITHOUTMPI
  if(IOGROUPSIZE>0) then
     if(mod(myid,IOGROUPSIZE)/=0 .and.(myid.lt.ncpu))then
        dummy_io=1
        call MPI_SEND(dummy_io,1,MPI_INTEGER,myid-1+1,tag, &
             & MPI_COMM_WORLD,info2)
     end if
  endif
#endif


  ! Shift the highest z in the table (10) to reionization epoch,
  ! so that we start injecting at z_reion
  if(z_reion .gt. UV_zeds(UV_nz-1))  UV_zeds(UV_nz) = z_reion
  UV_minz = UV_zeds(1) ; UV_maxz=UV_zeds(UV_nz)

  ! Non-propagated UV background -----------------------------------------
  if(haardt_madau) then
     if(myid==1) print*,'The UV background is homogeneous'
     allocate(UV_rates_table(UV_nz, nIons, 2))
     allocate(tbl(UV_nz, 2))
     do ii = 1, nIonsUsed
        tbl=0.
        do iz = myid,UV_nz,ncpu
           tbl(iz,1)= getUV_Irate(Ls,UV(:,iz),nLs,ii)
           tbl(iz,2)= getUV_Hrate(Ls,UV(:,iz),nLs,ii)
        end do
#ifndef WITHOUTMPI
        allocate(tbl2(UV_nz,2))
        call MPI_ALLREDUCE(tbl, tbl2, UV_nz*2,  &
             MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, ierr)
        tbl = tbl2
        deallocate(tbl2)
#endif
        UV_rates_table(:,ii,:)=tbl
     end do
     deallocate(tbl)
     if (myid==1) call write_UVrates_table
  endif

  ! Note: Need to take special care of the highest redshift. Some UV     !
  !       spectra (read: Faucher-Giguere) have zero fluxes at the highest!
  !       redshift, and integrations of energies and cross sections of   !
  !       these fluxes results in a division by zero and NaNs.           !
  !       The approach taken is then to keep zero flux at the highest    !
  !       redshift but otherwise use the same values of energies and     !
  !       cross sections as the next-highest redshift.                   !

  ! Propagated UV background----------------------------------------------
  if(rt_UVsrc_nHmax .gt. 0d0) then ! UV propagation from diffuse cells--
     if(myid==1) print*,'The UV background is propagated'
     if(myid==1 .and. haardt_madau) then
          print*,'ATT: UV background is BOTH homogeneous and propagated'
          print*,'  You likely don''t want this duplicated background...'
       endif
     rt_isDiffuseUVsrc=.true.
     if(nUVgroups .eq. 0) nUVgroups = nGroups ! Default: All groups are UV
     nSEDgroups=nGroups-nUVgroups
     ! SED groups are the first nSEDgroups, UV groups the last nUVgroups
     allocate(iUVgroups(nUVgroups)) ; allocate(iUVvars_cool(nUVgroups))
     do i=1,nUVgroups                 !      Initialize UV group indexes
        iUVgroups(i) = nGroups-nUVgroups+i        ! UV groups among groups
        iUVvars_cool(i) = 4+iUVgroups(i) !UV Np's in vars in solve_cooling
     end do
     if(nUVgroups .gt. 0) then
        allocate(UV_fluxes_cgs(nUVgroups))             ; UV_fluxes_cgs=0.
     endif

     ! Initialize photon groups table-------------------------------------
     allocate(UV_groups_table(UV_nz, nUVgroups, 2+2*nIons))
     allocate(tbl(UV_nz, 2+2*nIons))
     do ip = 1,nUVgroups           !                    Loop photon groups
        tbl=0.
        pL0 = groupL0(nSEDgroups+ip) !  Energy interval of photon group ip
        pL1 = groupL1(nSEDgroups+ip) !
        do iz = myid,UV_nz,ncpu
           tbl(iz,1) =        getUVFlux(Ls,UV(:,iz),nLs,pL0,pL1)
           if(tbl(iz,1) .eq. 0d0) cycle     ! Can't integrate zero fluxes
           tbl(iz,2) =        getUVEgy(Ls,UV(:,iz),nLs,pL0,pL1)
           do ii = 1,nIonsUsed
              tbl(iz,1+ii*2)= getUVcsn( Ls,UV(:,iz),nLs,pL0,pL1,ii)
              tbl(iz,2+ii*2)= getUVcse( Ls,UV(:,iz),nLs,pL0,pL1,ii)
           end do
        end do
#ifndef WITHOUTMPI
        allocate(tbl2(UV_nz,2+2*nIons))
        call MPI_ALLREDUCE(tbl,tbl2,UV_nz*(2+2*nIons),&
             MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
        tbl = tbl2
        deallocate(tbl2)
#endif
        if(tbl(UV_nz,1) .eq. 0d0) &            !                Zero flux
             tbl(UV_nz,2:)=tbl(UV_nz-1,2:)
        UV_groups_table(:,ip,:)=tbl
     end do
     deallocate(tbl) ; deallocate(Ls) ; deallocate(UV)

     call update_UVsrc
     if (myid==1) call write_UVgroups_tables
  endif ! End propagated UV background

END SUBROUTINE init_UV_background

!*************************************************************************
SUBROUTINE inp_UV_rates_table(z, ret, z_damp)
! Compute UV heating and ionization rates by interpolation from table.
! z     => Redshift
! ret  <=  [nIons,2] interpolated values of all UV rates.
!          1=ionization rate [# s-1], 2=heating rate [erg s-1]
! z_damp=> Optional. If set and true, the UV rates are expoenentially
!          damped according to the difference z-z_reion (i.e. strong
!          damping if z > z_reion, and a gradual decrease in the damping
!          when z~z_reion).
!-------------------------------------------------------------------------
  use amr_parameters
  real(dp), intent(in):: z
  real(dp):: ret(nIons,2), dz0, dz1, zr_factor
  integer:: iz0, iz1
  logical, optional, intent (in) :: z_damp
!-------------------------------------------------------------------------
  ret=0. ; if(z .gt. UV_maxz) RETURN
  call inp_1d(UV_zeds, UV_nz, z, iz0, iz1, dz0, dz1)
  ret = dz0*UV_rates_table(iz1, :, :) + dz1*UV_rates_table(iz0, :, :)
  ret = max(0d0,ret)                         ! Only positive rates allowed
  if (present(z_damp)) then
     if (z_damp) then
        zr_factor = 20d0*(z/z_reion)**6d0
        ret = ret * 10d0**(-zr_factor )
     endif
  endif
END SUBROUTINE inp_UV_rates_table

!*************************************************************************
SUBROUTINE inp_UV_groups_table(z, ret, z_damp)
! Compute UV properties by interpolation from table.
! z    => Redshift
! ret <=  [nGroups,1+2*nIons) interpolated values of all UV properties.
!         1=ph. flux [#/cm2/s], 2*i=group_csn[cm-2], 1+2*i=group_egy [eV]
! z_damp=> Optional. If set and true, the UV rates are expoenentially
!          damped according to the difference z-z_reion (i.e. strong
!          damping if z > z_reion, and a gradual decrease in the damping
!          when z~z_reion).
!-------------------------------------------------------------------------
  use amr_parameters
  real(dp), intent(in):: z
  real(dp):: ret(nUVgroups,2+2*nIons), dz0, dz1, zr_factor
  integer:: iz0, iz1
  logical, optional, intent (in) :: z_damp
!-------------------------------------------------------------------------
  ret=0. ; if(z .gt. UV_maxz) RETURN
  call inp_1d(UV_zeds, UV_nz, z, iz0, iz1, dz0, dz1)
  ret = dz0 * UV_groups_table(iz1, :, :) + dz1 * UV_groups_table(iz0, :,:)
  if (present(z_damp)) then
     if (z_damp) then
        ! Weaker damping than in the non-RT UV case:
        zr_factor = 2d0*(z/z_reion)**6d0
        ret = ret * exp(-zr_factor )
     endif
  endif
END SUBROUTINE inp_UV_groups_table

!*************************************************************************
SUBROUTINE update_UVsrc

! Update UV background source properties. So as not to do too much of
! this, this should only be done every coarse timestep.
!-------------------------------------------------------------------------
  use rt_parameters
  use SED_module
  use amr_commons,only:levelmin,myid,aexp
  implicit none
  integer::i
  real(dp),allocatable,save::UVprops(:,:) !Each group: flux, egy, csn, cse
  real(dp)::scale_Np, scale_Fp, redshift
!-------------------------------------------------------------------------
  if(.not.rt_isDiffuseUVsrc) return
  if(nUVgroups.le.0) then
     if(myid==1) write(*,*) 'No groups dedicated to the UV background!'
     RETURN
  endif
  if(.not. allocated(UVprops)) allocate(UVprops(nUVgroups,2+2*nIons))
  call rt_units(scale_Np, scale_Fp)

  redshift=1./aexp-1.

  ! Turn on RT after z=UV_maxz:
  if(redshift.le.UV_maxz .and. .not. rt_advect) then
     if(myid==1) then
        write(*,*) '*****************************************************'
        write(*,*) 'Turned on RT advection and the UV background'
        write(*,*) '*****************************************************'
     endif
     rt_advect=.true.
  endif

  if(redshift .gt. UV_maxz) return ! UV background not turned on yet

  call inp_UV_groups_table(redshift, UVprops, .true.)
  UV_fluxes_cgs(:)      = UVprops(:,1)
  group_egy(iUVgroups)  = UVprops(:,2)
  do i=1,nIonsUsed
     group_csn(iUVgroups,i)  = UVprops(:,1+2*i)
     group_cse(iUVgroups,i)  = UVprops(:,2+2*i)
  enddo

  do i=levelmin,nlevelmax
     call updateRTgroups_CoolConstants(i)
  enddo

  if(myid==1) then
     write(*,*) 'Updated UV fluxes [# cm-2 s-1] to'
     write(*,900) UV_fluxes_cgs
     call write_group_props(.true.,6)
  endif

900 format (20f16.6)
END SUBROUTINE update_UVsrc

!*************************************************************************
! START PRIVATE SUBROUTINES AND FUNCTIONS*********************************

!*************************************************************************
FUNCTION getUV_Irate(X, Y, N, species)
! Compute and return photoionization rate per ion, given the UV background
! Y(X). Assumes X is in Angstroms and Y in [# cm-2 s-1 sr-1 A-1].
! returns: Photoionization rate in # s-1
!-------------------------------------------------------------------------
  real(kind=8):: getUV_Irate, X(N), Y(N)
  integer :: N, species
!-------------------------------------------------------------------------
  getUV_Irate = 4*pi *  &
           integrateSpectrum(X,Y,N,dble(ionEvs(species)),X(N),species,1,fsig)
END FUNCTION getUV_Irate

!*************************************************************************
FUNCTION getUV_Hrate(X, Y, N, species)
! Compute and return heating rate per ion, given the UV background
! Y(X). Assumes X is in Angstroms and Y in [# cm-2 s-1 sr-1 A-1].
! returns: Heating rate in erg s-1
!-------------------------------------------------------------------------
  real(kind=8):: getUV_Hrate, X(N), Y(N), e0
  integer :: N, species
  real(kind=8),parameter :: const1=4*pi*1d8*hplanck*c_cgs
  real(kind=8),parameter :: const2=4*pi*eV2erg
!-------------------------------------------------------------------------
  e0=ionEvs(species)
  getUV_Hrate = &
        const1*integrateSpectrum(X,Y,N, e0, X(N), species, 1, fsigDivLambda)&
       -const2*ionEvs(species) *                                         &
               integrateSpectrum(X,Y,N, e0, X(N), species, 1, fsig)
END FUNCTION getUV_Hrate

!*************************************************************************
FUNCTION getUVFlux(X, Y, N, e0, e1)
! Compute and return UV photon flux in energy interval (e0,e1) [eV]
! in UV spectrum Y(X). Assumes X is in [A] and Y in # cm-2 s-1 sr-1 A-1.
! returns: Photon flux in # cm-2 s-1
!-------------------------------------------------------------------------
  real(kind=8):: getUVflux, X(N), Y(N), e0, e1
  integer :: N, species
!-------------------------------------------------------------------------
  species          = 1                   ! irrelevant but must be included
  getUVflux = 4*pi*integrateSpectrum(X, Y, N, e0, e1, species, 1, f1)
END FUNCTION getUVflux

!*************************************************************************
FUNCTION getUVEgy(X, Y, N, e0, e1)
! Compute average photon energy, in eV, in energy interval (e0,e1) [eV] in
! UV spectrum Y(X). Assumes X is in [A] and Y is # cm-2 s-1 sr-1 A-1.
!-------------------------------------------------------------------------
  real(dp):: getUVEgy, X(N), Y(N), e0, e1, norm
  integer :: N,species
  real(dp),parameter :: const=1d8*hplanck*c_cgs/eV2erg    ! unit conversion
!-------------------------------------------------------------------------
  species      = 1                       ! irrelevant but must be included
  norm         = integrateSpectrum(X, Y, N, e0, e1, species, 1, f1)
  getUVEgy  = const * &
            integrateSpectrum(X, Y, N, e0, e1, species, 1, fdivLambda) / norm
END FUNCTION getUVEgy

!*************************************************************************
FUNCTION getUVcsn(X, Y, N, e0, e1, species)
! Compute and return average photoionization cross-section [cm2] for given
! energy interval (e0,e1) [eV] in UV spectrum Y. Assumes X is in Angstroms
! and and Y is # cm-2 s-1 sr-1 A-1.
! Species is a code for the ion in question: 1=HI, 2=HeI, 3=HeIII
!-------------------------------------------------------------------------
  real(kind=8):: getUVcsn, X(N), Y(N), e0, e1, norm
  integer :: N, species
!-------------------------------------------------------------------------
  if(e1 .gt. 0. .and. e1 .le. ionEvs(species)) then
     getUVcsn=0. ; RETURN    ! [e0,e1] below ionization energy of species
  endif
  norm     = integrateSpectrum(X, Y, N, e0, e1, species, 1, f1)
  getUVcsn = integrateSpectrum(X, Y, N, e0, e1, species, 1, fSig)/norm
END FUNCTION getUVcsn

!************************************************************************
FUNCTION getUVcse(X, Y, N, e0, e1, species)
! Compute average energy weighted photoionization cross-section [cm2] for
! given energy interval (e0,e1) [eV] in UV spectrum Y. Assumes X is in
! Angstroms and that Y is energy intensity per angstrom.
! Species is a code for the ion in question: 1=HI, 2=HeI, 3=HeIII
!-------------------------------------------------------------------------
  real(dp):: getUVcse, X(N), Y(N), e0, e1, norm
  integer :: N, species
!-------------------------------------------------------------------------
  if(e1 .gt. 0. .and. e1 .le. ionEvs(species)) then
     getUVcse=0. ; RETURN    ! [e0,e1] below ionization energy of species
  endif
  norm     = integrateSpectrum(X, Y, N, e0, e1, species, 1, fdivLambda)
  getUVcse = integrateSpectrum(X, Y, N, e0, e1, species, 1, fSigdivLambda)  &
           / norm
END FUNCTION getUVcse

!*************************************************************************
SUBROUTINE write_UVrates_table()
! Write the UV rates to a file (this is just in
! debugging, to check if the UV spectra are being read correctly).
!-------------------------------------------------------------------------
  character(len=128)::filename
  integer::i
!-------------------------------------------------------------------------
  write(filename,'(A, I1, A)') 'UVrates.list'
  open(10, file=filename, status='unknown')
  write(10,*) UV_nz

  do i = 1,UV_nz
     write(10,900) UV_zeds(i), UV_rates_table(i,:,:)
  end do
  close(10)
900 format (f21.6, 20(1pe21.6))
END SUBROUTINE write_UVrates_table

!*************************************************************************
SUBROUTINE write_UVgroups_tables()

! Write the UV photon group properties to files (this is just in
! debugging, to check if the UV spectra are being read correctly).
!-------------------------------------------------------------------------
  character(len=128)::filename
  integer::ip, i
!-------------------------------------------------------------------------
  do ip=1,nUVgroups
     write(filename,'(A, I1, A)') 'UVtable', ip, '.list'
     open(10, file=filename, status='unknown')
     write(10,*) UV_nz

     do i = 1,UV_nz
        write(10,901)                                                    &
                UV_zeds(i)           ,                                   &
                UV_groups_table(i,ip,1), UV_groups_table(i,ip,2),        &
                UV_groups_table(i,ip,3), UV_groups_table(i,ip,4),        &
                UV_groups_table(i,ip,5), UV_groups_table(i,ip,6),        &
                UV_groups_table(i,ip,7), UV_groups_table(i,ip,8)
     end do
     close(10)
  end do
901 format (f21.6,   f21.6,   f21.6,   1pe21.6, &
          & 1pe21.6, 1pe21.6, 1pe21.6, 1pe21.6, 1pe21.6  )
END SUBROUTINE write_UVgroups_tables

END MODULE UV_module
#endif

!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
!XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX

!*************************************************************************
SUBROUTINE locate(xx,n,x,j)
! Locates position j of a value x in an ordered array xx of n elements
! After: xx(j) <= x <= xx(j+1) (assuming increasing order)
! j is lower bound, so it can be zero but not larger than n
!-------------------------------------------------------------------------
  use amr_commons,only:dp
  integer ::  n,j,jl,ju,jm
  real(dp)::  xx(n),x
!-------------------------------------------------------------------------
  jl = 0
  ju = n+1
  do while (ju-jl > 1)
     jm = (ju+jl)/2
     if ((xx(n) > xx(1)) .eqv. (x > xx(jm))) then
        jl = jm
     else
        ju = jm
     endif
  enddo
  j = jl
END SUBROUTINE locate

!*************************************************************************
SUBROUTINE inp_1d(xax,nx,x,ix0,ix1,dx0,dx1)
! Compute variables by interpolation from table with non-equal intervals.
! xax      => Axis of x-values in table
! nx       => Length of x-axis
! x        => x-value to interpolate to
! ix0,ix1 <=  Lower and upper boundaries of x in xax
! dx0,dx1 <=  Weights of ix0 and ix1 indexes
!-------------------------------------------------------------------------
  use amr_commons,only:dp
  integer:: nx, ix0, ix1
  real(dp), intent(in)::xax(nx), x
  real(dp):: x_step, dx0, dx1
!-------------------------------------------------------------------------
  call locate(xax, nx, x, ix0)
  if(ix0 < 1) ix0=1
  if (ix0 < nx) then
     ix1  = ix0+1
     x_step = xax(ix1) - xax(ix0)
     dx0  = max(           x - xax(ix0), 0.0d0 ) / x_step
     dx1  = min(xax(ix1) - x           , x_step) / x_step
  else
     ix1  = ix0
     dx0  = 0.0d0 ;  dx1  = 1.0d0
  end if

  if (abs(dx0+dx1-1.0d0) .gt. 1.0d-5) then
     write(*,*) 'Screwed up the 1d interpolation ... '
     write(*,*) dx0+dx1
     call clean_stop
  end if
  !ret = dx0 * table(ix1, :) + dx1 * table(ix0, :)

END SUBROUTINE inp_1d
