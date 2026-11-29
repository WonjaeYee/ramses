!################################################################
!################################################################
! rtz_co_cooling.f90: CO line cooling with line trapping and the CMB, from a table of non-LTE solutions
! (rtz_co_cooling_model = 'nlte_table'; the default 'koyama00' keeps CO_cooling_koyama_00).
!
! Net cooling per CO molecule [erg s^-1]:
!
!     L = Q(T, n_H, f, Ntil; T_cmb) * D,     D = exp(-E1/T) - exp(-E1/T_cmb),     E1 = 5.48 K (J = 1 -> 0)
!
! Q comes from escape-probability solves of the CO level populations (v = 0, J <= 40 and v = 1, J <= 22, so the
! 4.7 um band and its opacity are in it), with collisions of H, ortho- and para-H2 and He and absorption and
! stimulated emission of the CMB (utils/py/rtz/co_cooling/make_co_cooling_table.py). D carries the Boltzmann
! factor of the first level and the zero at T = T_cmb: L is exactly 0 there and negative (CMB heating) below.
! The axes: log T (1-5000 K), log n_H, f = 2 n(H2)/n_H, log Ntil with Ntil = N(CO)/b [cm^-2 (km/s)^-1], and one
! slice per CMB temperature (every 0.1 dex from 2.725 K).
!
! Column and line width (rtz_cool_step): N(CO) = n_CO dx_SS_H2, the column of the CO and H2 self-shielding
! (min(Jeans length, cell); the cell if dx_SS_H2 is not set), and b^2 = b_th^2 + b_turb^2, b_th^2 = 2 kT/m_CO,
! b_turb^2 = rtz_co_bturb^2 + (rtz_co_bturb_sigma sigma dx_SS_H2/dx)^2 with sigma the cell's velocity spread
! (cmp_sigma_turb, CALIMA builds; rtz_co_bturb_sigma = 1/3 gives Ntil = n_CO/|dv/ds| at the cell scale).
!
! Interpolation (validated against the direct solves: p99 ~4% over molecular-cloud and warm high-z gas, z = 0-30):
!   * T_cmb: the working slice, linear in log T_cmb of log Q, with the exact D at that T_cmb; built at the start for
!     the cooling's aexp and, in cosmological runs, rebuilt once per coarse step (co_update_redshift, amr_step).
!     z < 0 (non-cosmological runs with aexp > 1) is taken as z = 0;
!   * (log T, log n_H, log Ntil): multilinear in log Q; f: linear in Q between the two f nodes;
!   * outside the axes: T held; n_H below the first node Q ~ n_H (sub-critical), above the last held (LTE);
!     Ntil below the first node held (thin), above the last continued with the last slope (thick).
!
! Cost: the call at T (co_rate_central) also returns dL/dT analytically (including b_th(T) in Ntil), so
! all_cooling's calls at T (1 +- 1e-5) for the semi-implicit dC/dT take L(T_c) + (T - T_c) dL/dT (TIndepHeat).
!
! Storage (node-shared with shared_tables, like the other RTZ tables: node rank 0 reads and fills, the node's ranks
! map the same memory):
!   * the working slice, real(4) (0.66 MB);
!   * cosmological runs only: the slices from the start's T_cmb down to 2.725 K as int16 (0.33 MB each, <= 7 MB
!     for z <= 99), which the per-coarse-step rebuild interpolates; non-cosmological runs read the one or two slices
!     around their T_cmb at the start and keep nothing else.
! The file (data_dir/rtz_co_table_file, utils/py/rtz/co_cooling/make_co_cooling_table.py) is unformatted stream:
!   character(16) 'RTZ_CO_TABLE_V2 ', int32 nTc, nT, nn, nf, nNt, nmeta, real(8) E1, qmin, qstep,
!   real(8) T_cmb(nTc) (ascending), logT(nT), logn_H(nn), f(nf), logNtil(nNt), character(nmeta) metadata,
!   int16 k(nT, nn, nf, nNt, nTc) (T fastest), log10 Q = qmin + qstep (k + 32768).
!################################################################
!################################################################
module rtz_co_cooling
  use amr_parameters, only: dp
  implicit none
  private
  public :: init_co_cooling, co_update_redshift, co_rate_central
  logical, public, protected :: co_nlte = .false.       ! rtz_co_cooling_model = 'nlte_table' is on

  real(dp), parameter :: TCMB0 = 2.725d0
  real(dp), parameter :: LN10 = 2.302585092994046d0
  real(dp), parameter :: BTH2_PER_K = 2.d0*1.380649d-16/(28.010d0*1.66053907d-24)/1.d10   ! b_th^2 [km^2 s^-2] per K

  integer :: nTc = 0, nT, nn, nf, nNt, nkeep = 0
  real(dp) :: E1, qmin, qstep, lt0, idlt, ln0, dln, idln, lNt0, dlNt, idlNt
  real(dp), allocatable :: lTc_ax(:), f_ax(:)
  integer(kind=2), pointer, contiguous :: iq(:,:,:,:,:) => null()    ! cosmological runs: the slices 1..nkeep
  real(kind=4), pointer, contiguous :: lq(:,:,:,:) => null()          ! the working slice (log10 Q at tcmb_now)
  real(dp) :: tcmb_now = -1d0, exp_tcmb = 0d0

contains

  !----------------------------------------------------------------------------------------------------------
  SUBROUTINE init_co_cooling()
    ! After the namelists, on every rank: read the table for 'nlte_table' (node rank 0 with shared_tables, else every
    ! rank) and build the working slice at the cooling's T_cmb
    use amr_commons, only: myid, aexp, aexp_ini, cosmo, haardt_madau
    use hydro_parameters, only: data_dir
    use rt_parameters, only: rtz_co_cooling_model, rtz_co_table_file, rtz_co_bturb_sigma, isCO_rtz
    use node_shared, only: node_reader, node_bcast_i, node_bcast_r8, node_publish
#ifdef CALIMA
    use dust_commons, only: comp_sigma_turb
#endif
    implicit none
    character(len=16) :: magic
    character(len=512) :: fname
    character(len=4096) :: meta
    integer :: u, ios, ibuf(7), nmeta, j, nr
    integer(kind=8) :: slice_bytes, pos_data
    real(dp), allocatable :: rbuf(:), lt_ax(:), ln_ax(:), lNt_ax(:), tc_ax(:)
    integer(kind=2), allocatable :: tmp(:,:,:,:,:)
    real(dp) :: a_cool, tc

    select case (trim(rtz_co_cooling_model))
    case ('koyama00')
       return
    case ('nlte_table')
       co_nlte = .true.
    case default
       if (myid == 1) write(*,*) 'Error: rtz_co_cooling_model = '//trim(rtz_co_cooling_model)// &
            ' (koyama00 or nlte_table)'
       call clean_stop
    end select
    if (.not. isCO_rtz) then
       if (myid == 1) write(*,*) 'Error: rtz_co_cooling_model = nlte_table needs CO (isCO_rtz)'
       call clean_stop
    end if
#ifdef CALIMA
    if (rtz_co_bturb_sigma > 0d0) comp_sigma_turb = .true.      ! the cell's velocity spread for the line width
#else
    if (rtz_co_bturb_sigma > 0d0 .and. myid == 1) write(*,*) 'rtz_co_cooling: no cell velocity spread without '// &
         'CALIMA (cmp_sigma_turb): the line width is b_th and rtz_co_bturb only'
#endif

    ! header
    fname = trim(data_dir)//'/'//trim(rtz_co_table_file)
    ibuf = 0 ; ios = 0 ; meta = ''
    if (node_reader()) then
       open(newunit=u, file=trim(fname), access='stream', form='unformatted', status='old', action='read', iostat=ios)
       if (ios == 0) read(u, iostat=ios) magic
       if (ios == 0 .and. magic /= 'RTZ_CO_TABLE_V2 ') ios = -99
       if (ios == 0) read(u, iostat=ios) ibuf(1:6)
    end if
    ibuf(7) = ios
    call node_bcast_i(ibuf, 7)
    if (ibuf(7) /= 0) then
       if (myid == 1) write(*,*) 'Error: cannot read the CO cooling table '//trim(fname)//' (format RTZ_CO_TABLE_V2, '// &
            'made by utils/py/rtz/co_cooling/make_co_cooling_table.py; it belongs in the RTZ data directory)'
       call clean_stop
    end if
    nTc = ibuf(1) ; nT = ibuf(2) ; nn = ibuf(3) ; nf = ibuf(4) ; nNt = ibuf(5) ; nmeta = ibuf(6)
    allocate(rbuf(3 + nTc + nT + nn + nf + nNt))
    if (node_reader()) then
       read(u, iostat=ios) rbuf
       if (ios == 0) read(u, iostat=ios) meta(1:min(nmeta, len(meta)))
       inquire(u, pos=pos_data)
       pos_data = pos_data + max(nmeta - len(meta), 0)          ! the start of the int16 data
    end if
    call node_bcast_r8(rbuf, size(rbuf))
    E1 = rbuf(1) ; qmin = rbuf(2) ; qstep = rbuf(3)
    allocate(tc_ax(nTc), lt_ax(nT), ln_ax(nn), f_ax(nf), lNt_ax(nNt), lTc_ax(nTc))
    j = 3
    tc_ax = rbuf(j+1:j+nTc) ; j = j + nTc
    lt_ax = rbuf(j+1:j+nT) ; j = j + nT
    ln_ax = rbuf(j+1:j+nn) ; j = j + nn
    f_ax = rbuf(j+1:j+nf) ; j = j + nf
    lNt_ax = rbuf(j+1:j+nNt)
    lTc_ax = log10(tc_ax)
    call uniform_axis(lt_ax, lt0, idlt, 'log T')
    call uniform_axis(ln_ax, ln0, idln, 'log n_H')
    call uniform_axis(lNt_ax, lNt0, idlNt, 'log Ntil')
    dln = 1d0/idln ; dlNt = 1d0/idlNt
    slice_bytes = 2_8*nT*nn*nf*nNt

    ! the T_cmb of the cooling's aexp (cooling_fine: aexp_ini when it selects the UVB redshift of a
    ! non-cosmological run)
    a_cool = aexp
    if (.not. cosmo .and. haardt_madau .and. aexp_ini <= 1.) a_cool = aexp_ini
    tc = tcmb_of(a_cool)

    ! the slices to read: cosmological runs keep 1..nkeep (T_cmb ascends: up to the first at or above the start's),
    ! non-cosmological runs only the one or two around their T_cmb, for the working slice
    j = bracket(tc)
    if (cosmo) then
       nkeep = min(j + 1, nTc)
       call alloc_i2_5(iq, nT, nn, nf, nNt, nkeep)
    end if
    call alloc_r4_4(lq, nT, nn, nf, nNt)
    ios = 0
    if (node_reader()) then
       if (cosmo) then
          read(u, pos=pos_data, iostat=ios) iq
          if (ios == 0) call build_slice(iq, 1, tc)
       else
          nr = min(2, nTc - j + 1)
          allocate(tmp(nT, nn, nf, nNt, nr))
          read(u, pos=pos_data + (j - 1)*slice_bytes, iostat=ios) tmp
          if (ios == 0) call build_slice(tmp, j, tc)
          deallocate(tmp)
       end if
       close(u)
    end if
    ibuf(1) = ios
    call node_bcast_i(ibuf, 1)
    if (ibuf(1) /= 0) then
       if (myid == 1) write(*,*) 'Error: the CO cooling table '//trim(fname)//' is shorter than its header says'
       call clean_stop
    end if
    call node_publish()
    call set_tcmb(tc)
    if (myid == 1) then
       write(*,'(A)') ' CO cooling: non-LTE table '//trim(fname)
       write(*,'(A,I0,A,F7.2,A,F7.2,A,I0,A,I0,A,I0,A,I0,A)') '   ', nTc, ' T_cmb slices (', tc_ax(1), '-', &
            tc_ax(nTc), ' K), ', nT, ' T x ', nn, ' n_H x ', nf, ' f x ', nNt, ' Ntil'
       write(*,'(A,F7.3,A,I0,A,F6.2,A)') '   T_cmb now ', tc, ' K; slices kept ', nkeep, ' (', &
            (nkeep*slice_bytes + 2*slice_bytes)/1d6, ' MB with the working slice, per node with shared_tables)'
       if (nmeta > 0) write(*,'(A)') '   '//trim(meta(1:min(nmeta, 300)))
    end if
  END SUBROUTINE init_co_cooling

  pure function tcmb_of(a) result(tc)
    ! T_cmb [K] at the expansion factor a; a > 1 (z < 0: non-cosmological runs with aexp > 1) is taken as z = 0
    real(dp), intent(in) :: a
    real(dp) :: tc
    tc = TCMB0/min(a, 1d0)
  end function tcmb_of

  integer function bracket(tc)
    ! the slice j with log T_cmb(j) <= log tc < log T_cmb(j+1) (1 below the first, nTc - 1 above the last)
    real(dp), intent(in) :: tc
    real(dp) :: x
    x = log10(tc)
    bracket = 1
    do while (bracket < nTc - 1 .and. lTc_ax(min(bracket + 1, nTc)) <= x)
       bracket = bracket + 1
    end do
    if (nTc == 1) bracket = 1
  end function bracket

  subroutine build_slice(src, j0, tc)
    ! lq = log10 Q at tc, linear in log T_cmb between the bracketing slices of src (whose first slice is the
    ! table's j0); held beyond the table's first and last slices
    integer(kind=2), intent(in) :: src(:,:,:,:,:)
    integer, intent(in) :: j0
    real(dp), intent(in) :: tc
    integer :: j, ja, jb
    real(dp) :: x, w
    x = log10(tc)
    j = bracket(tc)
    if (nTc == 1 .or. x <= lTc_ax(1)) then
       w = 0d0
    else if (x >= lTc_ax(nTc)) then
       w = 1d0
    else
       w = (x - lTc_ax(j))/(lTc_ax(j+1) - lTc_ax(j))
    end if
    ja = j - j0 + 1
    jb = min(ja + 1, size(src, 5))
    lq = real(qmin + qstep*((1d0 - w)*(real(src(:,:,:,:,ja), dp) + 32768d0) &
                          + w*(real(src(:,:,:,:,jb), dp) + 32768d0)), kind=4)
  end subroutine build_slice

  subroutine set_tcmb(tc)
    real(dp), intent(in) :: tc
    tcmb_now = tc
    exp_tcmb = exp(-E1/min(max(tc, 10d0**lTc_ax(1)), 10d0**lTc_ax(nTc)))
  end subroutine set_tcmb

  subroutine alloc_r4_4(a, n1, n2, n3, n4)
    use node_shared, only: node_tables, node_shared_alloc
    use iso_c_binding, only: c_f_pointer
    real(kind=4), pointer, contiguous :: a(:,:,:,:)
    integer, intent(in) :: n1, n2, n3, n4
    if (node_tables()) then
       call c_f_pointer(node_shared_alloc(4_8*n1*n2*n3*n4), a, (/n1, n2, n3, n4/))
    else
       allocate(a(n1, n2, n3, n4))
    end if
  end subroutine alloc_r4_4

  subroutine alloc_i2_5(a, n1, n2, n3, n4, n5)
    use node_shared, only: node_tables, node_shared_alloc
    use iso_c_binding, only: c_f_pointer
    integer(kind=2), pointer, contiguous :: a(:,:,:,:,:)
    integer, intent(in) :: n1, n2, n3, n4, n5
    if (node_tables()) then
       call c_f_pointer(node_shared_alloc(2_8*n1*n2*n3*n4*n5), a, (/n1, n2, n3, n4, n5/))
    else
       allocate(a(n1, n2, n3, n4, n5))
    end if
  end subroutine alloc_i2_5

  subroutine uniform_axis(ax, x0, idx, name)
    use amr_commons, only: myid
    real(dp), intent(in) :: ax(:)
    real(dp), intent(out) :: x0, idx
    character(len=*), intent(in) :: name
    real(dp) :: d
    integer :: i
    x0 = ax(1) ; d = ax(2) - ax(1) ; idx = 1d0/d
    do i = 2, size(ax)
       if (abs(ax(i) - ax(i-1) - d) > 1d-6*abs(d)) then
          if (myid == 1) write(*,*) 'Error: the CO cooling table axis '//name//' is not uniform'
          call clean_stop
       end if
    end do
  end subroutine uniform_axis

  !----------------------------------------------------------------------------------------------------------
  SUBROUTINE co_update_redshift(a)
    ! Cosmological runs, once per coarse step (amr_step, at levelmin), on every rank: the working slice at
    ! T_cmb(a) when it has moved by more than 1e-6. Collective on the node with shared_tables: a barrier first, so
    ! that no rank still reads the old slice, then node rank 0 rebuilds it and publishes
    use node_shared, only: node_reader, node_tables, node_comm, node_publish
    use mpi_mod
    implicit none
    real(dp), intent(in) :: a
    real(dp) :: tc
#ifndef WITHOUTMPI
    integer :: ierr
#endif
    if (.not. co_nlte .or. nkeep == 0) return
    tc = tcmb_of(a)
    if (abs(tc/tcmb_now - 1d0) < 1d-6) return
#ifndef WITHOUTMPI
    if (node_tables()) call MPI_BARRIER(node_comm, ierr)
#endif
    if (node_reader()) call build_slice(iq, 1, tc)
    call node_publish()
    call set_tcmb(tc)
  END SUBROUTINE co_update_redshift

  pure subroutine upos(x, x0, idx, n, i, w, ext)
    ! index and weight on a uniform axis; ext = the distance beyond its ends in nodes (negative below)
    real(dp), intent(in) :: x, x0, idx
    integer, intent(in) :: n
    integer, intent(out) :: i
    real(dp), intent(out) :: w, ext
    real(dp) :: p
    p = (x - x0)*idx
    ext = 0d0
    if (p <= 0d0) then
       i = 1 ; w = 0d0 ; ext = p
    else if (p >= dble(n - 1)) then
       i = n - 1 ; w = 1d0 ; ext = p - dble(n - 1)
    else
       i = int(p) + 1 ; w = p - dble(i - 1)
    end if
  end subroutine upos

  !----------------------------------------------------------------------------------------------------------
  SUBROUTINE co_rate_central(T, nH, f, NCO_col, bturb2, rate, drate)
    ! Net cooling per CO molecule [erg s^-1] (< 0 below T_cmb) and its derivative in T at fixed n_H, f, N(CO)
    ! and b_turb. T [K], nH [cm^-3], f = 2 n(H2)/n_H, NCO_col = N(CO) [cm^-2], bturb2 = b_turb^2 [km^2 s^-2]
    implicit none
    real(dp), intent(in) :: T, nH, f, NCO_col, bturb2
    real(dp), intent(out) :: rate, drate
    integer :: it, in, iNt, jf, bf
    real(dp) :: wt, wn, wNt, wf, extt, extn, extNt, b2, lntil, dlnN_dlnT
    real(dp) :: a00, a01, a10, a11, l0, l1, s, sNt, Q, dQ, eT, D
    real(dp) :: Qv(0:1), sv(0:1), lqv(0:1)

    b2 = BTH2_PER_K*T + bturb2
    lntil = log10(max(NCO_col, 1d-30)/sqrt(b2))
    dlnN_dlnT = -0.5d0*BTH2_PER_K*T/b2
    call upos(log10(T), lt0, idlt, nT, it, wt, extt)
    call upos(log10(nH), ln0, idln, nn, in, wn, extn)
    call upos(lntil, lNt0, idlNt, nNt, iNt, wNt, extNt)
    if (f <= f_ax(1)) then
       jf = 1 ; wf = 0d0
    else if (f >= f_ax(nf)) then
       jf = nf - 1 ; wf = 1d0
    else
       jf = 1
       do while (f_ax(jf+1) < f)
          jf = jf + 1
       end do
       wf = (f - f_ax(jf))/(f_ax(jf+1) - f_ax(jf))
    end if
    do bf = 0, 1
       if ((bf == 0 .and. wf == 1d0) .or. (bf == 1 .and. wf == 0d0)) then
          Qv(bf) = 0d0 ; sv(bf) = 0d0                ! this f node has no weight
          cycle
       end if
       ! bilinear in (log n_H, log Ntil) at the two T nodes, then linear in log T
       a00 = lq(it  , in  , jf+bf, iNt)*(1d0-wNt) + lq(it  , in  , jf+bf, iNt+1)*wNt
       a01 = lq(it  , in+1, jf+bf, iNt)*(1d0-wNt) + lq(it  , in+1, jf+bf, iNt+1)*wNt
       a10 = lq(it+1, in  , jf+bf, iNt)*(1d0-wNt) + lq(it+1, in  , jf+bf, iNt+1)*wNt
       a11 = lq(it+1, in+1, jf+bf, iNt)*(1d0-wNt) + lq(it+1, in+1, jf+bf, iNt+1)*wNt
       l0 = a00*(1d0-wn) + a01*wn
       l1 = a10*(1d0-wn) + a11*wn
       s = (l1 - l0)*idlt                           ! d log Q / d log T
       sNt = ((lq(it,in,jf+bf,iNt+1) - lq(it,in,jf+bf,iNt))*(1d0-wn) &
            + (lq(it,in+1,jf+bf,iNt+1) - lq(it,in+1,jf+bf,iNt))*wn)*idlNt   ! d log Q / d log Ntil
       lqv(bf) = l0 + wt*(l1 - l0) + min(extn, 0d0)*dln + max(extNt, 0d0)*dlNt*sNt
       if (extt /= 0d0) s = 0d0                     ! T held beyond the axis
       if (extNt < 0d0) sNt = 0d0                   ! thin side: held
       Qv(bf) = exp(LN10*lqv(bf))
       sv(bf) = s + sNt*dlnN_dlnT                   ! total d log Q / d log T (b_th(T) in Ntil)
    end do
    Q = (1d0-wf)*Qv(0) + wf*Qv(1)
    dQ = ((1d0-wf)*Qv(0)*sv(0) + wf*Qv(1)*sv(1))/T  ! d log10 Q / d log10 T = d ln Q / d ln T
    eT = exp(-E1/T)
    D = eT - exp_tcmb
    rate = Q*D
    drate = dQ*D + Q*eT*E1/(T*T)
  END SUBROUTINE co_rate_central

end module rtz_co_cooling
