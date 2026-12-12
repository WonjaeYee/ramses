MODULE rt_flux_module

  use rt_parameters
  implicit none

  private   ! default

  public read_hll_eigenvalues, cmp_rt_faces

CONTAINS

!************************************************************************
SUBROUTINE read_hll_eigenvalues()

! Read M1 eigenvalues for hll method from file 'hll_evals.list'
! into              in the 3*4 flux tensor
!------------------------------------------------------------------------
  use amr_commons,only:myid
  use rt_parameters,only:hll_evals_file
  use mpi_mod
#ifndef WITHOUTMPI
  use amr_commons,only:IOGROUPSIZE,ncpu
  integer::dummy_io,info2
#endif
  integer::i,j,ii,jj
  real(dp)::dummy
  logical::ok
  integer,parameter::tag=1128

!------------------------------------------------------------------------
  if(myid==1) write(*,*) 'Reading HLL eigenvalues from file'
  if(hll_evals_file.eq.'') &
          call get_environment_variable('RAMSES_HLLFILE', hll_evals_file)
  inquire(file=TRIM(hll_evals_file), exist=ok)
  if(.not. ok)then
     if(myid.eq.1) then
        write(*,*)'Cannot read hll eigenvalues file...'
        write(*,*)'File '//TRIM(hll_evals_file)//' not found'
        write(*,*)'You need to set the RAMSES_HLLFILE envvar' // &
                  ' to the correct path, or use the namelist.'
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


  open(unit=10,file=TRIM(hll_evals_file),status='old',form='formatted')
  read(10,*)i
  !write(*,*)i
  allocate(lambda1(0:100,0:100)) ; allocate(lambda4(0:100,0:100))
  do i=0,100
     do j=0,100
        read(10,*)ii,jj,lambda1(ii,jj),dummy,dummy,lambda4(ii,jj)
     end do
  end do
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


END SUBROUTINE read_hll_eigenvalues

!************************************************************************
SUBROUTINE cmp_eigenvals(uin, iP0, ngrid, lmin, lmax, ilevel)

!  Compute Jacobian eigenvalues for given vector of sub-grids.
!
!  inputs/outputs
!  uin         => input cell states
!  ngrid       => number of sub-grids of 3^ndim cells
!  lmin       <=  return minimum cell eigenvalues
!  lmax       <=  return maximum cell eigenvalues
!
!  other vars
!  iu1,iu2     |first and last index of input array,
!  ju1,ju2     |cell centered,
!  ku1,ku2     |including buffer cells.
!------------------------------------------------------------------------
  real(dp), dimension(nvector, iu1:iu2, ju1:ju2, ku1:ku2, nrtvar),      &
                                                          intent(in)::uin
  real(dp),dimension(nvector,iu1:iu2,ju1:ju2,ku1:ku2,ndim)::  lmin, lmax
  integer,intent(in)::iP0, ngrid!----------------------------------------
  real(dp), dimension(ndim)::f, costheta
  real(dp)::ff, np
  integer::i, j, k, n, id, nedge, ilevel
!------------------------------------------------------------------------
  do k=kfrt1,kf2                                !
  do j=jfrt1,jf2                                !  Loop each cell in grid
  do i=ifrt1,if2                                !

     nedge=0                ! Check if we're at a corner and if so, cycle
     if(mod(i,3).eq.0) nedge=nedge+1
     if(ndim.gt.1 .and. mod(j,3).eq.0) nedge=nedge+1
     if(ndim.gt.2 .and. mod(k,3).eq.0) nedge=nedge+1
     if(nedge.ge.2) cycle

  do n=1,ngrid                                     ! Loop buffer of grids
     ! calculate eigenvals
     np = uin(n, i, j, k, iP0)              !              Photon density
     f =  uin(n, i, j, k, iP0+1:iP0+nDim)   !   Ph fluxes, all directions
     ff=sqrt(sum(f(:)**2))                  !              Flux magnitude

     if(ff.gt.0.)then
        costheta=f/ff
     else
        costheta=0d0
     endif
     if(np>0d0)then
        ff=ff/rt_c(ilevel)/np
     else
        ff=0.0d0
     endif
     ff=max(min(ff,1d0),0d0)
     do id=1, ndim
        costheta(id)=max(min(costheta(id),1d0),-1d0)
     end do
     do id=1, ndim
        call inp_eigenvals(ff,costheta(id), lmin(n, i, j, k, id),&
             lmax(n, i, j, k, id))
     end do
  end do
  end do
  end do
  end do

END SUBROUTINE cmp_eigenvals

!************************************************************************
SUBROUTINE inp_eigenvals(ff, omega, lmin, lmax)

! Compute eigenvalues by interpolation from table
! input/output:
! ff        => photon flux magnitude in cell
! omega     => angle of flux with cell face in question
! lmin     <=  Smallest eigenvalue in cell for given direction
! lmax      => Biggest eigenvalue in cell for given direction
!------------------------------------------------------------------------
 use amr_commons
 use constants, only:pi
 real(dp), intent(in):: ff,omega
 real(dp):: lmin, lmax
 real(dp)::theta,dd1,dd2,de1,de2,lff,ltt
 integer::ii,jj
!------------------------------------------------------------------------
 theta=ACOS(omega)
 lff=ff*100.
 ltt=theta/pi*100.

 ii  = MIN(int(lff),99)
 jj  = MIN(int(ltt),99)
 dd1 = lff-float(ii)
 dd2 = ltt-float(jj)
 de1 = 1.0-dd1
 de2 = 1.0-dd2

 lmin=0.0
 lmin=lmin+de1*de2*lambda1(ii,jj)
 lmin=lmin+dd1*de2*lambda1(ii+1,jj)
 lmin=lmin+de1*dd2*lambda1(ii,jj+1)
 lmin=lmin+dd1*dd2*lambda1(ii+1,jj+1)

 lmax=0.0
 lmax=lmax+de1*de2*lambda4(ii,jj)
 lmax=lmax+dd1*de2*lambda4(ii+1,jj)
 lmax=lmax+de1*dd2*lambda4(ii,jj+1)
 lmax=lmax+dd1*dd2*lambda4(ii+1,jj+1)

END SUBROUTINE inp_eigenvals

!************************************************************************
subroutine cmp_flux_tensors(uin, iP0, nGrid, F, ilevel)

! Compute central fluxes for a photon group, for each cell in a vector
! of grids.
! The flux tensor is a three by four tensor (2*3 and 1*2 in 1D and 2D,
! respectively) where the first column is photon flux (x,y,z) and
! the other three columns compose the Eddington tensor (see Aubert &
! Teyssier '08), times c^2.
! input/output:
! uin       => RT variables of all cells in a vector of grids
!              (photon energy densities and photon fluxes).
! iP0       => Starting index of photon group among the RT variables.
! ngrid     => Number of 'valid' grids in uin.
! F        <=  Group flux tensors for all the cells.
!------------------------------------------------------------------------
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nrtvar)::uin
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nDim+1,1:ndim)::F
  integer::iP0, nGrid!---------------------------------------------------
  real(dp),dimension(1:ndim)::pflux, u
  real(dp)::Np, Np_c_sq, pflux_sq, chi, iterm, oterm
  integer::i, j, k, p, q, n, nedge, ilevel
!------------------------------------------------------------------------
  ! Loop 4X4X4 cells in grid. All go from 0 to 3, out of 6X6X6 cells.
  ! We only need to calculate tensors for those cells which have faces to
  ! the 2X2X2 center cells, so by skipping the 'corners' we are reduced
  ! to half of the 4X4X4 cells.

  do k = kfrt1, kf2
  do j = jfrt1, jf2
  do i = ifrt1, if2

     nedge=0                 ! Check if we're at a corner and if so, cycle
     if(mod(i,3).eq.0) nedge=nedge+1
     if(ndim.gt.1 .and. mod(j,3).eq.0) nedge=nedge+1
     if(ndim.gt.2 .and. mod(k,3).eq.0) nedge=nedge+1
     if(nedge.ge.2) cycle

     do n=1,ngrid                        !        Also loop over all grids

        Np =   uin(n, i, j, k, iP0)      !          Photon density in cell
        pflux= uin(n, i, j, k, iP0+1:iP0+ndim)  !       Photon flux vector
        if(Np .lt. 0d0) then
          write(*,*)'negative photon density in cmp_eddington. -EXITING-'
          call clean_stop
        endif
        F(n,i,j,k,1,1:nDim)= pflux            !   First col is photon flux
        ! Rest is Eddington tensor...initalize it to zero
        F(n,i,j,k,2:ndim+1,1:nDim) = 0d0
        Np_c_sq = Np * rt_c2(ilevel) * Np
        if(Np_c_sq .eq. 0d0) cycle            !Zero density => no pressure

        pflux_sq = sum(pflux**2)              !  Sq. photon flux magnitude
        u(:) = 0d0                            !           Flux unit vector
        if(pflux_sq .gt. 0d0) u(:) = pflux/sqrt(pflux_sq)
        pflux_sq = pflux_sq/Np_c_sq           !      Reduced flux, squared
        chi = max(4d0-3d0*pflux_sq, 0d0)      !           Eddington factor
        chi = (3d0+ 4d0*pflux_sq)/(5d0 + 2d0*sqrt(chi))

        iterm = (1d0-chi)/2d0                 !    Identity term in tensor
        oterm = (3d0*chi-1d0)/2d0             !         Outer product term
        do p = 1, ndim
           do q = 1, ndim
              F(n,i,j,k,p+1,q) = oterm * u(p) * u(q)
           enddo
           F(n,i,j,k,p+1,p) = F(n,i,j,k,p+1,p) + iterm
        enddo
        F(n, i, j, k, 2:ndim+1, 1:ndim) =                                &
             F(n, i, j, k, 2:ndim+1, 1:ndim) * rt_c2(ilevel) * Np
  enddo
  enddo
  enddo
  enddo

end subroutine cmp_flux_tensors

!************************************************************************
FUNCTION cmp_face(fdn, fup, udn, uup, lminus, lplus, ilevel)

! Compute intercell fluxes for all (four) RT variables, using the
! Harten-Lax-van Leer method (see eq. 30 in Aubert&Teyssier(2008).
! fdn    => flux function in the cell downwards from the border
! fup    => flux function in the cell upwards from the border
! udn    => state (photon density and flux downwards from the border
! uup    => state (photon density and flux upwards from the border
! lminus => minimum intercell eigenvalue
! lplus  => maximum intercell eigenvalue
! returns      flux vector for the given state variables, i.e. line nr dim
!              in the 3*4 flux function tensor
!------------------------------------------------------------------------
  real(dp),dimension(nDim+1)::fdn, fup, udn, uup, cmp_face
  real(dp)::lminus, lplus
  real(dp)::div
  integer::ilevel
!------------------------------------------------------------------------
  if(rt_use_hll) then
     div=lplus-lminus
     !if(div .le. 1d-20) then
     !   cmp_face=0d0
     !   print *,'eigenvalue problem: ',lminus,lplus
     !   return
     !endif
     cmp_face =                                                          &
          &   (lplus*fdn-lminus*fup+lplus*lminus*rt_c(ilevel)*(uup-udn)) &
          & / div
  else
     cmp_face = ( fdn + fup - rt_c(ilevel)*( uup-udn )) / 2d0
  endif
  return
END FUNCTION cmp_face


!************************************************************************
SUBROUTINE cmp_rt_faces(uin,iFlx,dx,dy,dz,dt,iP0,ngrid,ilevel)

!  Compute intercell fluxes for one photon group in all dimensions,
!  using the Eddington tensor with the M1 closure relation.
!  The intercell fluxes are the right-hand sides of the equations:
!      dN/dt = - nabla(F),
!      dF/dt = - nabla(c^2*P),
!  where N is photon density, F is photon flux, c the light speed and P
!  the Eddington pressure tensor. A flux at index i,j,k represents
!  flux across the lower faces of that cell, i.e. at i-1/2 etc.
!
!  inputs/outputs
!  uin         => input states
!  iFlx       <=  return fluxes in the 3 coord directions.
!  dx,dy,dz    => (dx,dy,dz)
!  dt          => time step
!  iP0         => Starting index, among the RT variables, of the group.
!  ngrid       => number of sub-grids
!  ilevel      => level being updated
!
!  other vars
!  iu1,iu2     |First and last index of input array,
!  ju1,ju2     |cell centered,
!  ku1,ku2     |including buffer cells (6x6x6).
!  if1,if2     |First and last index of output array,
!  jf1,jf2     |edge centered, for active
!  kf1,kf2     |cells only (3x3x3).
!------------------------------------------------------------------------
  use amr_parameters
  use amr_commons
  use const
  real(dp),dimension(nvector,iu1:iu2,ju1:ju2,ku1:ku2, 1:nrtvar)::     uin
  real(dp),dimension(nvector,if1:if2,jf1:jf2,kf1:kf2, 1:nrtvar, 1:ndim) &
       ::iFlx
  real(dp)::dx, dy, dz, dt
  integer ::iP0, iP1, nGrid, ilevel !------------------------------------
  real(dp),save, &                                     !   Central fluxes
           dimension(nvector,iu1:iu2,ju1:ju2,ku1:ku2, ndim+1, ndim)::cFlx
  real(dp),save, &                                     ! Cell eigenvalues
        dimension(nvector,iu1:iu2,ju1:ju2,ku1:ku2, ndim)::lmin=0.,lmax=0.
  ! Upwards and downwards fluxes and states of the group
  real(dp),dimension(nDim+1),save:: fdn, fup, udn, uup
  real(dp):: lminus, lplus                        ! Intercell eigenvalues
  real(dp)::dtdx
  integer ::i, j, k, n
!------------------------------------------------------------------------
  iP1=iP0+nDim                                ! end index of photon group

  if(rt_second_order) then
     call cmp_rt_faces_2nd(uin, iFlx, dx, dy, dz, dt, iP0, ngrid, ilevel)
     return
  endif

  ! compute flux tensors for all the cells
  call cmp_flux_tensors(uin, iP0, ngrid, cFlx, ilevel)    !  flux tensors

  if(rt_use_hll) &
       call cmp_eigenvals(uin, iP0, ngrid, lmin, lmax, ilevel)  ! eigenvs

  ! Solve for 1D flux in X direction
  !----------------------------------------------------------------------
  dtdx=dt/dx
  do i=if1,if2                                 !
  do j=jf1,jf2                                 !        each cell in grid
  do k=kf1,kf2                                 !
     if(ndim.gt.1 .and. j.eq.jf2) cycle
     if(ndim.gt.2 .and. k.eq.kf2) cycle
     do n=1,ngrid                              ! <- buffer of grids
           fdn = cFlx(n,  i-1, j, k, :, 1    )    !
           fup = cFlx(n,  i,   j, k, :, 1    )   !  upwards and downwards
           udn = uin( n,  i-1, j, k, iP0:iP1 )   !  conditions
           uup = uin( n,  i,   j, k, iP0:iP1 )    !
           lminus=MIN(lmin(n,i-1,j,k,1), lmin(n,i,j,k,1), 0d0)
           lplus =MAX(lmax(n,i-1,j,k,1), lmax(n,i,j,k,1), 0d0)
           iFlx(n, i, j, k, iP0:iP1, 1)=&
                cmp_face( fdn, fup, udn, uup, lminus, lplus, ilevel)*dtdx
      end do
  end do
  end do
  end do

  ! Solve for 1D flux in Y direction
  !----------------------------------------------------------------------
#if NDIM>1
  dtdx=dt/dy
  do i=if1,if2-1
  do j=jf1,jf2
  do k=kf1,kf2
     if(ndim.gt.2 .and. k.eq.kf2) cycle
     do n=1,ngrid
           fdn = cFlx(n,  i, j-1, k, :, 2    )
           fup = cFlx(n,  i, j,   k, :, 2    )
           udn = uin( n,  i, j-1, k, iP0:iP1 )
           uup = uin( n,  i, j,   k, iP0:iP1 )
           lminus=MIN(lmin(n,i,j-1,k,2), lmin(n,i,j,k,2), 0d0)
           lplus =MAX(lmax(n,i,j-1,k,2), lmax(n,i,j,k,2), 0d0)
           iFlx(n,i,j,k,iP0:iP1,2)=&
                cmp_face( fdn, fup, udn, uup, lminus, lplus, ilevel)*dtdx
     end do
  end do
  end do
  end do
#endif

  ! Solve for 1D flux in Z direction
  !----------------------------------------------------------------------
#if NDIM>2
  dtdx=dt/dz
  do i=if1,if2-1
  do j=jf1,jf2-1
  do k=kf1,kf2
     do n=1,ngrid
           fdn = cFlx(n,  i, j, k-1, :, 3    )
           fup = cFlx(n,  i, j, k,   :, 3    )
           udn = uin( n,  i, j, k-1, iP0:iP1 )
           uup = uin( n,  i, j, k,   iP0:iP1 )
           lminus=MIN(lmin(n,i,j,k-1,3), lmin(n,i,j,k,3), 0d0)
           lplus =MAX(lmax(n,i,j,k-1,3), lmax(n,i,j,k,3), 0d0)
           iFlx(n,i,j,k,iP0:iP1,3)=&
                cmp_face( fdn, fup, udn, uup, lminus, lplus, ilevel)*dtdx
      end do
  end do
  end do
  end do
#endif

end subroutine cmp_rt_faces

!************************************************************************
PURE REAL(dp) FUNCTION rt_tvd_slope(dl, dr, stype)
  real(dp), intent(in) :: dl, dr
  integer,  intent(in) :: stype
  real(dp) :: dcen, dlim, dsgn
  if (dl * dr <= 0.0d0) then
     rt_tvd_slope = 0.0d0
  else if (stype == 2) then
     ! Monotonized Central (MC)
     dcen = 0.5d0 * (dl + dr)
     dlim = 2.0d0 * min(abs(dl), abs(dr))
     dsgn = sign(1.0d0, dcen)
     rt_tvd_slope = dsgn * min(dlim, abs(dcen))
  else
     ! Minmod (default)
     if (dl > 0.0d0) then
        rt_tvd_slope = min(dl, dr)
     else
        rt_tvd_slope = max(dl, dr)
     endif
  endif
END FUNCTION rt_tvd_slope

!************************************************************************
PURE SUBROUTINE eval_m1_flux_all(u_st, c_lvl, c2_lvl, f_mat)
  ! Compute all ndim columns of the M1 flux tensor for a single state u_st(1:ndim+1)
  real(dp), intent(in)  :: u_st(1:ndim+1), c_lvl, c2_lvl
  real(dp), intent(out) :: f_mat(1:ndim+1, 1:ndim)
  real(dp) :: Np, Np_c_sq, pflux_sq, fmag, chi, iterm, oterm
  real(dp) :: pflux(1:ndim), udir(1:ndim)
  integer  :: p, q

  Np = u_st(1)
  pflux = u_st(2:ndim+1)
  f_mat(1, 1:ndim) = pflux
  f_mat(2:ndim+1, 1:ndim) = 0.0d0
  Np_c_sq = Np * c2_lvl * Np
  if (Np <= 0.0d0 .or. Np_c_sq <= 0.0d0) return

  pflux_sq = sum(pflux**2)
  if (pflux_sq > 0.0d0) then
     fmag = sqrt(pflux_sq)
     udir = pflux / fmag
  else
     udir = 0.0d0
  endif
  pflux_sq = min(1.0d0, pflux_sq / Np_c_sq)
  chi = max(4.0d0 - 3.0d0 * pflux_sq, 0.0d0)
  chi = (3.0d0 + 4.0d0 * pflux_sq) / (5.0d0 + 2.0d0 * sqrt(chi))
  iterm = 0.5d0 * (1.0d0 - chi)
  oterm = 0.5d0 * (3.0d0 * chi - 1.0d0)
  do p = 1, ndim
     do q = 1, ndim
        f_mat(p+1, q) = oterm * udir(p) * udir(q)
     enddo
     f_mat(p+1, p) = f_mat(p+1, p) + iterm
  enddo
  f_mat(2:ndim+1, 1:ndim) = f_mat(2:ndim+1, 1:ndim) * c2_lvl * Np
END SUBROUTINE eval_m1_flux_all

!************************************************************************
PURE SUBROUTINE eval_m1_flux_dir(u_st, dir, c_lvl, c2_lvl, f_col)
  ! Compute only column 'dir' of the M1 flux tensor for a single face state
  real(dp), intent(in)  :: u_st(1:ndim+1), c_lvl, c2_lvl
  integer,  intent(in)  :: dir
  real(dp), intent(out) :: f_col(1:ndim+1)
  real(dp) :: Np, Np_c_sq, pflux_sq, fmag, chi, iterm, oterm
  real(dp) :: pflux(1:ndim), udir(1:ndim)
  integer  :: p

  Np = u_st(1)
  pflux = u_st(2:ndim+1)
  f_col(1) = pflux(dir)
  f_col(2:ndim+1) = 0.0d0
  Np_c_sq = Np * c2_lvl * Np
  if (Np <= 0.0d0 .or. Np_c_sq <= 0.0d0) return

  pflux_sq = sum(pflux**2)
  if (pflux_sq > 0.0d0) then
     fmag = sqrt(pflux_sq)
     udir = pflux / fmag
  else
     udir = 0.0d0
  endif
  pflux_sq = min(1.0d0, pflux_sq / Np_c_sq)
  chi = max(4.0d0 - 3.0d0 * pflux_sq, 0.0d0)
  chi = (3.0d0 + 4.0d0 * pflux_sq) / (5.0d0 + 2.0d0 * sqrt(chi))
  iterm = 0.5d0 * (1.0d0 - chi)
  oterm = 0.5d0 * (3.0d0 * chi - 1.0d0)
  do p = 1, ndim
     f_col(p+1) = (oterm * udir(p) * udir(dir)) * c2_lvl * Np
  enddo
  f_col(dir+1) = f_col(dir+1) + iterm * c2_lvl * Np
END SUBROUTINE eval_m1_flux_dir

!************************************************************************
SUBROUTINE eval_hll_eigs_1(u_st, dir, c_lvl, lmin_out, lmax_out)
  ! Compute M1 HLL eigenvalues along direction 'dir' for a single face state
  real(dp), intent(in)  :: u_st(1:ndim+1), c_lvl
  integer,  intent(in)  :: dir
  real(dp), intent(out) :: lmin_out, lmax_out
  real(dp) :: np, ff, costh
  np = u_st(1)
  ff = sqrt(sum(u_st(2:ndim+1)**2))
  if (ff > 0.0d0) then
     costh = max(-1.0d0, min(1.0d0, u_st(1+dir) / ff))
  else
     costh = 0.0d0
  endif
  if (np > 0.0d0) then
     ff = max(0.0d0, min(1.0d0, ff / (c_lvl * np)))
  else
     ff = 0.0d0
  endif
  call inp_eigenvals(ff, costh, lmin_out, lmax_out)
END SUBROUTINE eval_hll_eigs_1

!************************************************************************
SUBROUTINE cmp_rt_faces_2nd(uin, iFlx, dx, dy, dz, dt, iP0, ngrid, ilevel)
  ! 2nd-order realizability-preserving MUSCL-Hancock RT advection in
  ! conservative (N, F) variables with radial realizability clamping at faces.
  ! For free-streaming beams (F = c*N*n_hat), dF = c*dN*n_hat so face states
  ! remain exactly on the cone |F| = c*N at full 2nd order, while avoiding
  ! cross-product slope artifacts near isotropic point sources (|f| -> 0).
  ! Fits strictly inside the 6^3 uloc stencil with exact oct-boundary &
  ! AMR coarse-fine conservation.
  use amr_parameters
  use amr_commons
  use const
  real(dp),dimension(nvector,iu1:iu2,ju1:ju2,ku1:ku2, 1:nrtvar), intent(in) :: uin
  real(dp),dimension(nvector,if1:if2,jf1:jf2,kf1:kf2, 1:nrtvar, 1:ndim), intent(inout) :: iFlx
  real(dp), intent(in) :: dx, dy, dz, dt
  integer,  intent(in) :: iP0, ngrid, ilevel

  real(dp),save,dimension(nvector,iu1:iu2,ju1:ju2,ku1:ku2, ndim+1) :: ucons, uhalf
  real(dp),save,dimension(nvector,iu1:iu2,ju1:ju2,ku1:ku2, ndim)   :: fvec_loc
  real(dp),save,dimension(nvector,iu1:iu2,ju1:ju2,ku1:ku2, ndim+1, ndim) :: du, cFlx
  real(dp) :: c_lvl, c2_lvl, dtdx, dtdy, dtdz, Np, fmag, cNp
  real(dp) :: dl, dr, df_loc(1:ndim+1), u_tmp(1:ndim+1)
  real(dp) :: dfx, dfy, dfz, vmin, vmax, dff, alpha_iso, u0_v, du_nb
  real(dp) :: div_f, w_2nd, d_lo, d_hi
  real(dp) :: udn(1:ndim+1), uup(1:ndim+1), fdn(1:ndim+1), fup(1:ndim+1)
  real(dp) :: lminL, lmaxL, lminR, lmaxR, lminus, lplus
  integer  :: iP1, i, j, k, n, iv, nedge, ig, jg, kg
  integer  :: ic1, ic2, jc1, jc2, kc1, kc2

  iP1    = iP0 + ndim
  c_lvl  = rt_c(ilevel)
  c2_lvl = rt_c2(ilevel)
  dtdx   = dt / dx
  dtdy   = dt / dy
  dtdz   = dt / dz

  ic1 = min(1, iu1+1); ic2 = max(1, iu2-1)
  jc1 = min(1, ju1+1); jc2 = max(1, ju2-1)
  kc1 = min(1, ku1+1); kc2 = max(1, ku2-1)

  ! 1. Enforce realizable conservative states over full 6^3 stencil and
  !    (if time-tracing) evaluate cell-centered M1 flux tensors cFlx.
  do k = ku1, ku2
  do j = ju1, ju2
  do i = iu1, iu2
     do n = 1, ngrid
        Np = max(uin(n, i, j, k, iP0), smallNp)
        u_tmp(1) = Np
        u_tmp(2:ndim+1) = uin(n, i, j, k, iP0+1:iP1)
        cNp = c_lvl * Np
        fmag = sqrt(sum(u_tmp(2:ndim+1)**2))
        if (fmag > cNp) u_tmp(2:ndim+1) = u_tmp(2:ndim+1) * (cNp / fmag)
        ucons(n, i, j, k, :) = u_tmp
        if (rt_divf_gate > 0.0d0) then
           fvec_loc(n, i, j, k, 1:ndim) = u_tmp(2:ndim+1) / cNp
        endif
        if (rt_time_trace) then
           call eval_m1_flux_all(u_tmp, c_lvl, c2_lvl, cFlx(n, i, j, k, :, :))
        endif
     end do
  end do
  end do
  end do

  ! 2. Compute TVD slopes du and half-step Hancock predictor uhalf on the 32
  !    active + face-adjacent cells (skipping edges/corners where nedge >= 2).
  do k = kc1, kc2
  do j = jc1, jc2
  do i = ic1, ic2
     nedge = 0
     if (mod(i, 3) == 0) nedge = nedge + 1
     if (ndim > 1 .and. mod(j, 3) == 0) nedge = nedge + 1
     if (ndim > 2 .and. mod(k, 3) == 0) nedge = nedge + 1
     if (nedge >= 2) cycle

     do n = 1, ngrid
        ! Source-proximity gate: smoothly drop to 1st-order GLF where div(f) is large
        ! (near 1-cell point sources), while staying full 2nd-order in beams/shadows (div(f) ~ 0).
        w_2nd = 1.0d0
        if (rt_divf_gate > 0.0d0) then
           div_f = 0.5d0 * (fvec_loc(n, i+1, j, k, 1) - fvec_loc(n, i-1, j, k, 1))
#if NDIM>1
           div_f = div_f + 0.5d0 * (fvec_loc(n, i, j+1, k, 2) - fvec_loc(n, i, j-1, k, 2))
#endif
#if NDIM>2
           div_f = div_f + 0.5d0 * (fvec_loc(n, i, j, k+1, 3) - fvec_loc(n, i, j, k-1, 3))
#endif
           ! Normalize by (ndim-1) so div_f = 1/r in cell units for radial fields in both 2D and 3D.
           ! With d_lo = 0.5*d_hi, default rt_divf_gate=0.25 restricts 1st-order to r<=4 cells
           ! (blending to full 2nd-order by r=8 cells) instead of extending out to ~53 cells in 3D.
           div_f = div_f / real(max(1, ndim-1), dp)
           d_hi = rt_divf_gate
           d_lo = 0.5d0 * rt_divf_gate
           if (div_f >= d_hi) then
              w_2nd = 0.0d0
           else if (div_f > d_lo) then
              w_2nd = (d_hi - div_f) / (d_hi - d_lo)
           endif
        endif

        if (w_2nd == 0.0d0) then
           du(n, i, j, k, :, :) = 0.0d0
           uhalf(n, i, j, k, :) = ucons(n, i, j, k, :)
           cycle
        endif

        if (rt_slope_type == 3) then
           ! Unsplit multidimensional isotropic limiter (Barth-Jespersen / RAMSES slope_type=3)
           ! Scales (dfx, dfy[, dfz]) by a single scalar alpha so gradient direction is never rotated toward grid axes.
           do iv = 1, ndim+1
              u0_v = ucons(n, i, j, k, iv)
              vmin = 0.0d0; vmax = 0.0d0
#if NDIM==1
              do ig = -1, 1
                 du_nb = ucons(n, i+ig, j, k, iv) - u0_v
                 vmin = min(vmin, du_nb); vmax = max(vmax, du_nb)
              end do
              dfx = 0.5d0 * (ucons(n, i+1, j, k, iv) - ucons(n, i-1, j, k, iv))
              dff = 0.5d0 * abs(dfx)
              if (dff > 0.0d0) then
                 alpha_iso = min(1.0d0, min(abs(vmin), abs(vmax)) / dff)
              else
                 alpha_iso = 0.0d0
              endif
              du(n, i, j, k, iv, 1) = alpha_iso * dfx
#elif NDIM==2
              do jg = -1, 1
                 do ig = -1, 1
                    du_nb = ucons(n, i+ig, j+jg, k, iv) - u0_v
                    vmin = min(vmin, du_nb); vmax = max(vmax, du_nb)
                 end do
              end do
              dfx = 0.5d0 * (ucons(n, i+1, j, k, iv) - ucons(n, i-1, j, k, iv))
              dfy = 0.5d0 * (ucons(n, i, j+1, k, iv) - ucons(n, i, j-1, k, iv))
              dff = 0.5d0 * (abs(dfx) + abs(dfy))
              if (dff > 0.0d0) then
                 alpha_iso = min(1.0d0, min(abs(vmin), abs(vmax)) / dff)
              else
                 alpha_iso = 0.0d0
              endif
              du(n, i, j, k, iv, 1) = alpha_iso * dfx
              du(n, i, j, k, iv, 2) = alpha_iso * dfy
#else
              do kg = -1, 1
                 do jg = -1, 1
                    do ig = -1, 1
                       du_nb = ucons(n, i+ig, j+jg, k+kg, iv) - u0_v
                       vmin = min(vmin, du_nb); vmax = max(vmax, du_nb)
                    end do
                 end do
              end do
              dfx = 0.5d0 * (ucons(n, i+1, j, k, iv) - ucons(n, i-1, j, k, iv))
              dfy = 0.5d0 * (ucons(n, i, j+1, k, iv) - ucons(n, i, j-1, k, iv))
              dfz = 0.5d0 * (ucons(n, i, j, k+1, iv) - ucons(n, i, j, k-1, iv))
              dff = 0.5d0 * (abs(dfx) + abs(dfy) + abs(dfz))
              if (dff > 0.0d0) then
                 alpha_iso = min(1.0d0, min(abs(vmin), abs(vmax)) / dff)
              else
                 alpha_iso = 0.0d0
              endif
              du(n, i, j, k, iv, 1) = alpha_iso * dfx
              du(n, i, j, k, iv, 2) = alpha_iso * dfy
              du(n, i, j, k, iv, 3) = alpha_iso * dfz
#endif
           end do
        else
           do iv = 1, ndim+1
              dl = ucons(n, i, j, k, iv) - ucons(n, i-1, j, k, iv)
              dr = ucons(n, i+1, j, k, iv) - ucons(n, i, j, k, iv)
              du(n, i, j, k, iv, 1) = rt_tvd_slope(dl, dr, rt_slope_type)
#if NDIM>1
              dl = ucons(n, i, j, k, iv) - ucons(n, i, j-1, k, iv)
              dr = ucons(n, i, j+1, k, iv) - ucons(n, i, j, k, iv)
              du(n, i, j, k, iv, 2) = rt_tvd_slope(dl, dr, rt_slope_type)
#endif
#if NDIM>2
              dl = ucons(n, i, j, k, iv) - ucons(n, i, j, k-1, iv)
              dr = ucons(n, i, j, k+1, iv) - ucons(n, i, j, k, iv)
              du(n, i, j, k, iv, 3) = rt_tvd_slope(dl, dr, rt_slope_type)
#endif
           end do
        endif

        if (w_2nd < 1.0d0) then
           du(n, i, j, k, :, :) = w_2nd * du(n, i, j, k, :, :)
        endif

        if (rt_time_trace) then
           do iv = 1, ndim+1
              dl = cFlx(n, i, j, k, iv, 1) - cFlx(n, i-1, j, k, iv, 1)
              dr = cFlx(n, i+1, j, k, iv, 1) - cFlx(n, i, j, k, iv, 1)
              df_loc(iv) = dtdx * rt_tvd_slope(dl, dr, rt_slope_type)
#if NDIM>1
              dl = cFlx(n, i, j, k, iv, 2) - cFlx(n, i, j-1, k, iv, 2)
              dr = cFlx(n, i, j+1, k, iv, 2) - cFlx(n, i, j, k, iv, 2)
              df_loc(iv) = df_loc(iv) + dtdy * rt_tvd_slope(dl, dr, rt_slope_type)
#endif
#if NDIM>2
              dl = cFlx(n, i, j, k, iv, 3) - cFlx(n, i, j, k-1, iv, 3)
              dr = cFlx(n, i, j, k+1, iv, 3) - cFlx(n, i, j, k, iv, 3)
              df_loc(iv) = df_loc(iv) + dtdz * rt_tvd_slope(dl, dr, rt_slope_type)
#endif
           end do
           u_tmp = ucons(n, i, j, k, :) - 0.5d0 * w_2nd * df_loc
           if (u_tmp(1) <= smallNp) then
              uhalf(n, i, j, k, :) = ucons(n, i, j, k, :)
           else
              cNp = c_lvl * u_tmp(1)
              fmag = sqrt(sum(u_tmp(2:ndim+1)**2))
              if (fmag > cNp) u_tmp(2:ndim+1) = u_tmp(2:ndim+1) * (cNp / fmag)
              uhalf(n, i, j, k, :) = u_tmp
           endif
        else
           uhalf(n, i, j, k, :) = ucons(n, i, j, k, :)
        endif
     end do
  end do
  end do
  end do

  ! 3. Solve for 1D intercell fluxes in X direction
  lminus = 0.0d0; lplus = 0.0d0
  do i = if1, if2
  do j = jf1, jf2
  do k = kf1, kf2
     if (ndim > 1 .and. j == jf2) cycle
     if (ndim > 2 .and. k == kf2) cycle
     do n = 1, ngrid
        udn = uhalf(n, i-1, j, k, :) + 0.5d0 * du(n, i-1, j, k, :, 1)
        udn(1) = max(smallNp, udn(1))
        cNp = c_lvl * udn(1); fmag = sqrt(sum(udn(2:ndim+1)**2))
        if (fmag > cNp) udn(2:ndim+1) = udn(2:ndim+1) * (cNp / fmag)

        uup = uhalf(n, i, j, k, :) - 0.5d0 * du(n, i, j, k, :, 1)
        uup(1) = max(smallNp, uup(1))
        cNp = c_lvl * uup(1); fmag = sqrt(sum(uup(2:ndim+1)**2))
        if (fmag > cNp) uup(2:ndim+1) = uup(2:ndim+1) * (cNp / fmag)

        call eval_m1_flux_dir(udn, 1, c_lvl, c2_lvl, fdn)
        call eval_m1_flux_dir(uup, 1, c_lvl, c2_lvl, fup)
        if (rt_use_hll) then
           call eval_hll_eigs_1(udn, 1, c_lvl, lminL, lmaxL)
           call eval_hll_eigs_1(uup, 1, c_lvl, lminR, lmaxR)
           lminus = min(lminL, lminR, 0.0d0)
           lplus  = max(lmaxL, lmaxR, 0.0d0)
        endif
        iFlx(n, i, j, k, iP0:iP1, 1) = cmp_face(fdn, fup, udn, uup, lminus, lplus, ilevel) * dtdx
     end do
  end do
  end do
  end do

#if NDIM>1
  ! 4. Solve for 1D intercell fluxes in Y direction
  do i = if1, if2-1
  do j = jf1, jf2
  do k = kf1, kf2
     if (ndim > 2 .and. k == kf2) cycle
     do n = 1, ngrid
        udn = uhalf(n, i, j-1, k, :) + 0.5d0 * du(n, i, j-1, k, :, 2)
        udn(1) = max(smallNp, udn(1))
        cNp = c_lvl * udn(1); fmag = sqrt(sum(udn(2:ndim+1)**2))
        if (fmag > cNp) udn(2:ndim+1) = udn(2:ndim+1) * (cNp / fmag)

        uup = uhalf(n, i, j, k, :) - 0.5d0 * du(n, i, j, k, :, 2)
        uup(1) = max(smallNp, uup(1))
        cNp = c_lvl * uup(1); fmag = sqrt(sum(uup(2:ndim+1)**2))
        if (fmag > cNp) uup(2:ndim+1) = uup(2:ndim+1) * (cNp / fmag)

        call eval_m1_flux_dir(udn, 2, c_lvl, c2_lvl, fdn)
        call eval_m1_flux_dir(uup, 2, c_lvl, c2_lvl, fup)
        if (rt_use_hll) then
           call eval_hll_eigs_1(udn, 2, c_lvl, lminL, lmaxL)
           call eval_hll_eigs_1(uup, 2, c_lvl, lminR, lmaxR)
           lminus = min(lminL, lminR, 0.0d0)
           lplus  = max(lmaxL, lmaxR, 0.0d0)
        endif
        iFlx(n, i, j, k, iP0:iP1, 2) = cmp_face(fdn, fup, udn, uup, lminus, lplus, ilevel) * dtdy
     end do
  end do
  end do
  end do
#endif

#if NDIM>2
  ! 5. Solve for 1D intercell fluxes in Z direction
  do i = if1, if2-1
  do j = jf1, jf2-1
  do k = kf1, kf2
     do n = 1, ngrid
        udn = uhalf(n, i, j, k-1, :) + 0.5d0 * du(n, i, j, k-1, :, 3)
        udn(1) = max(smallNp, udn(1))
        cNp = c_lvl * udn(1); fmag = sqrt(sum(udn(2:ndim+1)**2))
        if (fmag > cNp) udn(2:ndim+1) = udn(2:ndim+1) * (cNp / fmag)

        uup = uhalf(n, i, j, k, :) - 0.5d0 * du(n, i, j, k, :, 3)
        uup(1) = max(smallNp, uup(1))
        cNp = c_lvl * uup(1); fmag = sqrt(sum(uup(2:ndim+1)**2))
        if (fmag > cNp) uup(2:ndim+1) = uup(2:ndim+1) * (cNp / fmag)

        call eval_m1_flux_dir(udn, 3, c_lvl, c2_lvl, fdn)
        call eval_m1_flux_dir(uup, 3, c_lvl, c2_lvl, fup)
        if (rt_use_hll) then
           call eval_hll_eigs_1(udn, 3, c_lvl, lminL, lmaxL)
           call eval_hll_eigs_1(uup, 3, c_lvl, lminR, lmaxR)
           lminus = min(lminL, lminR, 0.0d0)
           lplus  = max(lmaxL, lmaxR, 0.0d0)
        endif
        iFlx(n, i, j, k, iP0:iP1, 3) = cmp_face(fdn, fup, udn, uup, lminus, lplus, ilevel) * dtdz
     end do
  end do
  end do
  end do
#endif

END SUBROUTINE cmp_rt_faces_2nd

END MODULE rt_flux_module
