! ---------------------------------------------------------------
!  UNSPLIT     Unsplit second order Godunov integrator for
!              polytropic gas dynamics using either
!              MUSCL-HANCOCK scheme or Collela's PLMDE scheme
!              with various slope limiters.
!
!  inputs/outputs
!  uin         => (const)  input state
!  gravin      => (const)  input gravitational acceleration
!  iu1,iu2     => (const)  first and last index of input array,
!  ju1,ju2     => (const)  cell centered,
!  ku1,ku2     => (const)  including buffer cells.
!  flux       <=  (modify) return fluxes in the 3 coord directions
!  if1,if2     => (const)  first and last index of output array,
!  jf1,jf2     => (const)  edge centered,
!  kf1,kf2     => (const)  for active cells only.
!  dx,dy,dz    => (const)  (dx,dy,dz)
!  dt          => (const)  time step
!  ngrid       => (const)  number of sub-grids
!  ndim        => (const)  number of dimensions
! ----------------------------------------------------------------
subroutine unsplit(uin,gravin,pin,flux,tmp,dx,dy,dz,dt,ngrid)
  use amr_parameters
  use const
  use hydro_parameters
#ifdef RTZ
  use hydro_commons, only: ps_active
#endif
  implicit none

  integer ::ngrid
  real(dp)::dx,dy,dz,dt

  ! Input states
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2)::pin
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar)::uin
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:ndim)::gravin

  ! Output fluxes
  real(dp),dimension(1:nvector,if1:if2,jf1:jf2,kf1:kf2,1:nvar,1:ndim)::flux
  real(dp),dimension(1:nvector,if1:if2,jf1:jf2,kf1:kf2,1:2   ,1:ndim)::tmp

  ! Primitive variables
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar),save::qin
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2       ),save::cin

  ! Slopes
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim),save::dq

  ! Left and right state arrays
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim),save::qm
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim),save::qp

  ! Intermediate fluxes
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar),save::fx
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:2   ),save::tx

  ! Velocity divergence
  real(dp),dimension(1:nvector,if1:if2,jf1:jf2,kf1:kf2)::divu

  ! Local scalar variables
  integer::i,j,k,l,ivar
  integer::ilo,ihi,jlo,jhi,klo,khi

  ilo=MIN(1,iu1+2); ihi=MAX(1,iu2-2)
  jlo=MIN(1,ju1+2); jhi=MAX(1,ju2-2)
  klo=MIN(1,ku1+2); khi=MAX(1,ku2-2)

  ! Translate to primitive variables, compute sound speeds
  call ctoprim(uin,qin,cin,gravin,dt,ngrid)

  ! Compute TVD slopes
  call uslope(qin,dq,dx,dt,ngrid)

  ! Optional characteristic-variable slope limiting
  if(char_limit)then
     call uslope_char(qin,cin,dq,ngrid)
  endif

  ! Compute 3D traced-states in all three directions
  if(scheme=='muscl')then
#if NDIM==1
     call trace1d(qin,dq,qm,qp,dx      ,dt,ngrid)
#endif
#if NDIM==2
     call trace2d(qin,dq,qm,qp,dx,dy   ,dt,ngrid)
#endif
#if NDIM==3
     call trace3d(qin,dq,qm,qp,dx,dy,dz,dt,ngrid)
#endif
  endif
  if(scheme=='plmde')then
#if NDIM==1
     call tracex  (qin,dq,cin,qm,qp,dx      ,dt,ngrid)
#endif
#if NDIM==2
     call tracexy (qin,dq,cin,qm,qp,dx,dy   ,dt,ngrid)
#endif
#if NDIM==3
     call tracexyz(qin,dq,cin,qm,qp,dx,dy,dz,dt,ngrid)
#endif
  endif

  ! Optional face-wise THINC-BVD (1D) or multidimensional THINC/QQ-BVD
  if(thinc_bvd)then
#if NDIM>1
     if(thinc_qq)then
        call apply_thinc_qq_bvd(qin,dq,qm,qp,dx,dy,dz,dt,ngrid)
     else
        call apply_thinc_bvd(qin,dq,qm,qp,dx,dy,dz,dt,ngrid)
     endif
#else
     call apply_thinc_bvd(qin,dq,qm,qp,dx,dy,dz,dt,ngrid)
#endif
  endif

#ifdef RTZ
  ! Consistent multi-fluid advection: the targets of the cells (CMA in cmpflxm)
  if(ps_active)call ps_cma_cell_targets(qin,ngrid)
#endif

  ! Solve for 1D flux in X direction
  call cmpflxm(qm,iu1+1,iu2+1,ju1  ,ju2  ,ku1  ,ku2  , &
       &       qp,iu1  ,iu2  ,ju1  ,ju2  ,ku1  ,ku2  , &
       &          if1  ,if2  ,jlo  ,jhi  ,klo  ,khi  , 2,3,4,fx,tx,ngrid)
  ! Save flux in output array
  do i=if1,if2
  do j=jlo,jhi
  do k=klo,khi
     do ivar=1,nvar
        do l=1,ngrid
           flux(l,i,j,k,ivar,1)=fx(l,i,j,k,ivar)*dt/dx
        end do
     end do
     do ivar=1,2
        do l=1,ngrid
           tmp (l,i,j,k,ivar,1)=tx(l,i,j,k,ivar)*dt/dx
        end do
     end do
  end do
  end do
  end do

  ! Solve for 1D flux in Y direction
#if NDIM>1
  call cmpflxm(qm,iu1  ,iu2  ,ju1+1,ju2+1,ku1  ,ku2  , &
       &       qp,iu1  ,iu2  ,ju1  ,ju2  ,ku1  ,ku2  , &
       &          ilo  ,ihi  ,jf1  ,jf2  ,klo  ,khi  , 3,2,4,fx,tx,ngrid)
  ! Save flux in output array
  do i=ilo,ihi
  do j=jf1,jf2
  do k=klo,khi
     do ivar=1,nvar
        do l=1,ngrid
           flux(l,i,j,k,ivar,2)=fx(l,i,j,k,ivar)*dt/dy
        end do
     end do
     do ivar=1,2
        do l=1,ngrid
           tmp (l,i,j,k,ivar,2)=tx(l,i,j,k,ivar)*dt/dy
        end do
     end do
  end do
  end do
  end do
#endif

  ! Solve for 1D flux in Z direction
#if NDIM>2
  call cmpflxm(qm,iu1  ,iu2  ,ju1  ,ju2  ,ku1+1,ku2+1, &
       &       qp,iu1  ,iu2  ,ju1  ,ju2  ,ku1  ,ku2  , &
       &          ilo  ,ihi  ,jlo  ,jhi  ,kf1  ,kf2  , 4,2,3,fx,tx,ngrid)
  ! Save flux in output array
  do i=ilo,ihi
  do j=jlo,jhi
  do k=kf1,kf2
     do ivar=1,nvar
        do l=1,ngrid
           flux(l,i,j,k,ivar,3)=fx(l,i,j,k,ivar)*dt/dz
        end do
     end do
     do ivar=1,2
        do l=1,ngrid
           tmp (l,i,j,k,ivar,3)=tx(l,i,j,k,ivar)*dt/dz
        end do
     end do
  end do
  end do
  end do
#endif

  if(difmag>0.0)then
    call cmpdivu(qin,divu,dx,dy,dz,ngrid)
    call consup(uin,flux,divu,dt,ngrid)
  endif

end subroutine unsplit
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine trace1d(q,dq,qm,qp,dx,dt,ngrid)
  use amr_parameters
  use hydro_parameters
  use const
  implicit none

  integer ::ngrid
  real(dp)::dx, dt

  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar)::q
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim)::dq
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim)::qm
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim)::qp

  ! Local variables
  integer ::i, j, k, l
  integer ::ilo,ihi,jlo,jhi,klo,khi
  integer ::ir, iu, ip
  real(dp)::dtdx
  real(dp)::r, u, p
  real(dp)::drx, dux, dpx
  real(dp)::sr0, su0, sp0
#if NENER>0
  integer::irad
  real(dp),dimension(1:nener)::e, dex, se0
#endif
#if NVAR > NHYDRO + NENER
  integer::n
  real(dp)::a, dax, sa0
#endif

  dtdx = dt/dx

  ilo=MIN(1,iu1+1); ihi=MAX(1,iu2-1)
  jlo=MIN(1,ju1+1); jhi=MAX(1,ju2-1)
  klo=MIN(1,ku1+1); khi=MAX(1,ku2-1)
  ir=1; iu=2; ip=3

  do k = klo, khi
     do j = jlo, jhi
        do i = ilo, ihi
           do l = 1, ngrid

              ! Cell centered values
              r   =  q(l,i,j,k,ir)
              u   =  q(l,i,j,k,iu)
              p   =  q(l,i,j,k,ip)
#if NENER>0
              do irad=1,nener
                 e(irad) = q(l,i,j,k,ip+irad)
              end do
#endif
              ! TVD slopes in X direction
              drx = dq(l,i,j,k,ir,1)
              dux = dq(l,i,j,k,iu,1)
              dpx = dq(l,i,j,k,ip,1)
#if NENER>0
              do irad=1,nener
                 dex(irad) = dq(l,i,j,k,ip+irad,1)
              end do
#endif

              ! Source terms (including transverse derivatives)
              sr0 = -u*drx - (dux)*r
              sp0 = -u*dpx - (dux)*gamma*p
              su0 = -u*dux - (dpx)/r
#if NENER>0
              do irad=1,nener
                 su0 = su0 - (dex(irad))/r
                 se0(irad) = -u*dex(irad) &
                      & - (dux)*gamma_rad(irad)*e(irad)
              end do
#endif

              ! Right state
              qp(l,i,j,k,ir,1) = r - half*drx + sr0*dtdx*half
              qp(l,i,j,k,iu,1) = u - half*dux + su0*dtdx*half
              qp(l,i,j,k,ip,1) = p - half*dpx + sp0*dtdx*half
!              qp(l,i,j,k,ir,1) = max(smallr, qp(l,i,j,k,ir,1))
              if(qp(l,i,j,k,ir,1)<smallr)qp(l,i,j,k,ir,1)=r
#if NENER>0
              do irad=1,nener
                 qp(l,i,j,k,ip+irad,1) = e(irad) - half*dex(irad) + se0(irad)*dtdx*half
              end do
#endif

              ! Left state
              qm(l,i,j,k,ir,1) = r + half*drx + sr0*dtdx*half
              qm(l,i,j,k,iu,1) = u + half*dux + su0*dtdx*half
              qm(l,i,j,k,ip,1) = p + half*dpx + sp0*dtdx*half
!              qm(l,i,j,k,ir,1) = max(smallr, qm(l,i,j,k,ir,1))
              if(qm(l,i,j,k,ir,1)<smallr)qm(l,i,j,k,ir,1)=r
#if NENER>0
              do irad=1,nener
                 qm(l,i,j,k,ip+irad,1) = e(irad) + half*dex(irad) + se0(irad)*dtdx*half
              end do
#endif

           end do
        end do
     end do
  end do

#if NVAR > NHYDRO + NENER
  ! Passive scalars
  do n = ndim+nener+3, nvar
     do k = klo, khi
        do j = jlo, jhi
           do i = ilo, ihi
              do l = 1, ngrid
                 a   = q(l,i,j,k,n)       ! Cell centered values
                 u   = q(l,i,j,k,iu)
                 dax = dq(l,i,j,k,n,1)    ! TVD slopes
                 sa0 = -u*dax             ! Source terms
                 qp(l,i,j,k,n,1) = a - half*dax + sa0*dtdx*half   ! Right state
                 qm(l,i,j,k,n,1) = a + half*dax + sa0*dtdx*half   ! Left state
              end do
           end do
        end do
     end do
  end do
#endif

end subroutine trace1d
!###########################################################
!###########################################################
!###########################################################
!###########################################################
#if NDIM>1
subroutine trace2d(q,dq,qm,qp,dx,dy,dt,ngrid)
  use amr_parameters
  use hydro_parameters
  use const
  implicit none

  integer ::ngrid
  real(dp)::dx, dy, dt

  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar)::q
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim)::dq
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim)::qm
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim)::qp

  ! declare local variables
  integer ::i, j, k, l
  integer ::ilo,ihi,jlo,jhi,klo,khi
  integer ::ir, iu, iv, ip
  real(dp)::dtdx, dtdy
  real(dp)::r, u, v, p
  real(dp)::drx, dux, dvx, dpx
  real(dp)::dry, duy, dvy, dpy
  real(dp)::sr0, su0, sv0, sp0
#if NENER>0
  integer ::irad
  real(dp),dimension(1:nener)::e, dex, dey, se0
#endif
#if NVAR > NHYDRO + NENER
  integer ::n
  real(dp)::a, dax, day, sa0
#endif

  dtdx = dt/dx
  dtdy = dt/dy
  ilo=MIN(1,iu1+1); ihi=MAX(1,iu2-1)
  jlo=MIN(1,ju1+1); jhi=MAX(1,ju2-1)
  klo=MIN(1,ku1+1); khi=MAX(1,ku2-1)
  ir=1; iu=2; iv=3; ip=4

  do k = klo, khi
     do j = jlo, jhi
        do i = ilo, ihi
           do l = 1, ngrid

              ! Cell centered values
              r   =  q(l,i,j,k,ir)
              u   =  q(l,i,j,k,iu)
              v   =  q(l,i,j,k,iv)
              p   =  q(l,i,j,k,ip)
#if NENER>0
              do irad=1,nener
                 e(irad) = q(l,i,j,k,ip+irad)
              end do
#endif

              ! TVD slopes in all directions
              drx = dq(l,i,j,k,ir,1)
              dux = dq(l,i,j,k,iu,1)
              dvx = dq(l,i,j,k,iv,1)
              dpx = dq(l,i,j,k,ip,1)
#if NENER>0
              do irad=1,nener
                 dex(irad) = dq(l,i,j,k,ip+irad,1)
              end do
#endif

              dry = dq(l,i,j,k,ir,2)
              duy = dq(l,i,j,k,iu,2)
              dvy = dq(l,i,j,k,iv,2)
              dpy = dq(l,i,j,k,ip,2)
#if NENER>0
              do irad=1,nener
                 dey(irad) = dq(l,i,j,k,ip+irad,2)
              end do
#endif

              ! source terms (with transverse derivatives)
              sr0 = -u*drx-v*dry - (dux+dvy)*r
              sp0 = -u*dpx-v*dpy - (dux+dvy)*gamma*p
              su0 = -u*dux-v*duy - (dpx    )/r
              sv0 = -u*dvx-v*dvy - (dpy    )/r
#if NENER>0
              do irad=1,nener
                 su0 = su0 - (dex(irad))/r
                 sv0 = sv0 - (dey(irad))/r
                 se0(irad) = -u*dex(irad)-v*dey(irad) &
                      & - (dux+dvy)*gamma_rad(irad)*e(irad)
              end do
#endif

              ! Right state at left interface
              qp(l,i,j,k,ir,1) = r - half*drx + sr0*dtdx*half
              qp(l,i,j,k,iu,1) = u - half*dux + su0*dtdx*half
              qp(l,i,j,k,iv,1) = v - half*dvx + sv0*dtdx*half
              qp(l,i,j,k,ip,1) = p - half*dpx + sp0*dtdx*half
!              qp(l,i,j,k,ir,1) = max(smallr, qp(l,i,j,k,ir,1))
              if(qp(l,i,j,k,ir,1)<smallr)qp(l,i,j,k,ir,1)=r
#if NENER>0
              do irad=1,nener
                 qp(l,i,j,k,ip+irad,1) = e(irad) - half*dex(irad) + se0(irad)*dtdx*half
              end do
#endif

              ! Left state at right interface
              qm(l,i,j,k,ir,1) = r + half*drx + sr0*dtdx*half
              qm(l,i,j,k,iu,1) = u + half*dux + su0*dtdx*half
              qm(l,i,j,k,iv,1) = v + half*dvx + sv0*dtdx*half
              qm(l,i,j,k,ip,1) = p + half*dpx + sp0*dtdx*half
!              qm(l,i,j,k,ir,1) = max(smallr, qm(l,i,j,k,ir,1))
              if(qm(l,i,j,k,ir,1)<smallr)qm(l,i,j,k,ir,1)=r
#if NENER>0
              do irad=1,nener
                 qm(l,i,j,k,ip+irad,1) = e(irad) + half*dex(irad) + se0(irad)*dtdx*half
              end do
#endif

              ! Top state at bottom interface
              qp(l,i,j,k,ir,2) = r - half*dry + sr0*dtdy*half
              qp(l,i,j,k,iu,2) = u - half*duy + su0*dtdy*half
              qp(l,i,j,k,iv,2) = v - half*dvy + sv0*dtdy*half
              qp(l,i,j,k,ip,2) = p - half*dpy + sp0*dtdy*half
!              qp(l,i,j,k,ir,2) = max(smallr, qp(l,i,j,k,ir,2))
              if(qp(l,i,j,k,ir,2)<smallr)qp(l,i,j,k,ir,2)=r
#if NENER>0
              do irad=1,nener
                 qp(l,i,j,k,ip+irad,2) = e(irad) - half*dey(irad) + se0(irad)*dtdy*half
              end do
#endif

              ! Bottom state at top interface
              qm(l,i,j,k,ir,2) = r + half*dry + sr0*dtdy*half
              qm(l,i,j,k,iu,2) = u + half*duy + su0*dtdy*half
              qm(l,i,j,k,iv,2) = v + half*dvy + sv0*dtdy*half
              qm(l,i,j,k,ip,2) = p + half*dpy + sp0*dtdy*half
!              qm(l,i,j,k,ir,2) = max(smallr, qm(l,i,j,k,ir,2))
              if(qm(l,i,j,k,ir,2)<smallr)qm(l,i,j,k,ir,2)=r
#if NENER>0
              do irad=1,nener
                 qm(l,i,j,k,ip+irad,2) = e(irad) + half*dey(irad) + se0(irad)*dtdy*half
              end do
#endif

           end do
        end do
     end do
  end do

#if NVAR > NHYDRO + NENER
  ! passive scalars
  do n = ndim+nener+3, nvar
     do k = klo, khi
        do j = jlo, jhi
           do i = ilo, ihi
              do l = 1, ngrid
                 a   = q(l,i,j,k,n)       ! Cell centered values
                 u   = q(l,i,j,k,iu)
                 v   = q(l,i,j,k,iv)
                 dax = dq(l,i,j,k,n,1)    ! TVD slopes
                 day = dq(l,i,j,k,n,2)
                 sa0 = -u*dax-v*day       ! Source terms
                 qp(l,i,j,k,n,1) = a - half*dax + sa0*dtdx*half   ! Right state
                 qm(l,i,j,k,n,1) = a + half*dax + sa0*dtdx*half   ! Left state
                 qp(l,i,j,k,n,2) = a - half*day + sa0*dtdy*half   ! Top state
                 qm(l,i,j,k,n,2) = a + half*day + sa0*dtdy*half   ! Bottom state
              end do
           end do
        end do
     end do
  end do
#endif

end subroutine trace2d
#endif
!###########################################################
!###########################################################
!###########################################################
!###########################################################
#if NDIM>2
subroutine trace3d(q,dq,qm,qp,dx,dy,dz,dt,ngrid)
  use amr_parameters
  use hydro_parameters
  use const
  implicit none

  integer ::ngrid
  real(dp)::dx, dy, dz, dt

  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar)::q
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim)::dq
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim)::qm
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim)::qp

  ! declare local variables
  integer ::i, j, k, l
  integer ::ilo,ihi,jlo,jhi,klo,khi
  integer ::ir, iu, iv, iw, ip
  real(dp)::dtdx, dtdy, dtdz
  real(dp)::r, u, v, w, p
  real(dp)::drx, dux, dvx, dwx, dpx
  real(dp)::dry, duy, dvy, dwy, dpy
  real(dp)::drz, duz, dvz, dwz, dpz
  real(dp)::sr0, su0, sv0, sw0, sp0
#if NENER>0
  integer ::irad
  real(dp),dimension(1:nener)::e, dex, dey, dez, se0
#endif
#if NVAR > NHYDRO + NENER
  integer ::n
  real(dp)::a, dax, day, daz, sa0
#endif

  dtdx = dt/dx
  dtdy = dt/dy
  dtdz = dt/dz
  ilo=MIN(1,iu1+1); ihi=MAX(1,iu2-1)
  jlo=MIN(1,ju1+1); jhi=MAX(1,ju2-1)
  klo=MIN(1,ku1+1); khi=MAX(1,ku2-1)
  ir=1; iu=2; iv=3; iw=4; ip=5

  do k = klo, khi
     do j = jlo, jhi
        do i = ilo, ihi
           do l = 1, ngrid

              ! Cell centered values
              r   =  q(l,i,j,k,ir)
              u   =  q(l,i,j,k,iu)
              v   =  q(l,i,j,k,iv)
              w   =  q(l,i,j,k,iw)
              p   =  q(l,i,j,k,ip)
#if NENER>0
              do irad=1,nener
                 e(irad) = q(l,i,j,k,ip+irad)
              end do
#endif

              ! TVD slopes in all 3 directions
              drx = dq(l,i,j,k,ir,1)
              dpx = dq(l,i,j,k,ip,1)
              dux = dq(l,i,j,k,iu,1)
              dvx = dq(l,i,j,k,iv,1)
              dwx = dq(l,i,j,k,iw,1)
#if NENER>0
              do irad=1,nener
                 dex(irad) = dq(l,i,j,k,ip+irad,1)
              end do
#endif

              dry = dq(l,i,j,k,ir,2)
              dpy = dq(l,i,j,k,ip,2)
              duy = dq(l,i,j,k,iu,2)
              dvy = dq(l,i,j,k,iv,2)
              dwy = dq(l,i,j,k,iw,2)
#if NENER>0
              do irad=1,nener
                 dey(irad) = dq(l,i,j,k,ip+irad,2)
              end do
#endif

              drz = dq(l,i,j,k,ir,3)
              dpz = dq(l,i,j,k,ip,3)
              duz = dq(l,i,j,k,iu,3)
              dvz = dq(l,i,j,k,iv,3)
              dwz = dq(l,i,j,k,iw,3)
#if NENER>0
              do irad=1,nener
                 dez(irad) = dq(l,i,j,k,ip+irad,3)
              end do
#endif

              ! Source terms (including transverse derivatives)
              sr0 = -u*drx-v*dry-w*drz - (dux+dvy+dwz)*r
              sp0 = -u*dpx-v*dpy-w*dpz - (dux+dvy+dwz)*gamma*p
              su0 = -u*dux-v*duy-w*duz - (dpx        )/r
              sv0 = -u*dvx-v*dvy-w*dvz - (dpy        )/r
              sw0 = -u*dwx-v*dwy-w*dwz - (dpz        )/r
#if NENER>0
              do irad=1,nener
                 su0 = su0 - (dex(irad))/r
                 sv0 = sv0 - (dey(irad))/r
                 sw0 = sw0 - (dez(irad))/r
                 se0(irad) = -u*dex(irad)-v*dey(irad)-w*dez(irad) &
                      & - (dux+dvy+dwz)*gamma_rad(irad)*e(irad)
              end do
#endif

              ! Right state at left interface
              qp(l,i,j,k,ir,1) = r - half*drx + sr0*dtdx*half
              qp(l,i,j,k,ip,1) = p - half*dpx + sp0*dtdx*half
              qp(l,i,j,k,iu,1) = u - half*dux + su0*dtdx*half
              qp(l,i,j,k,iv,1) = v - half*dvx + sv0*dtdx*half
              qp(l,i,j,k,iw,1) = w - half*dwx + sw0*dtdx*half
!              qp(l,i,j,k,ir,1) = max(smallr, qp(l,i,j,k,ir,1))
              if(qp(l,i,j,k,ir,1)<smallr)qp(l,i,j,k,ir,1)=r
#if NENER>0
              do irad=1,nener
                 qp(l,i,j,k,ip+irad,1) = e(irad) - half*dex(irad) + se0(irad)*dtdx*half
              end do
#endif

              ! Left state at left interface
              qm(l,i,j,k,ir,1) = r + half*drx + sr0*dtdx*half
              qm(l,i,j,k,ip,1) = p + half*dpx + sp0*dtdx*half
              qm(l,i,j,k,iu,1) = u + half*dux + su0*dtdx*half
              qm(l,i,j,k,iv,1) = v + half*dvx + sv0*dtdx*half
              qm(l,i,j,k,iw,1) = w + half*dwx + sw0*dtdx*half
!              qm(l,i,j,k,ir,1) = max(smallr, qm(l,i,j,k,ir,1))
              if(qm(l,i,j,k,ir,1)<smallr)qm(l,i,j,k,ir,1)=r
#if NENER>0
              do irad=1,nener
                 qm(l,i,j,k,ip+irad,1) = e(irad) + half*dex(irad) + se0(irad)*dtdx*half
              end do
#endif

              ! Top state at bottom interface
              qp(l,i,j,k,ir,2) = r - half*dry + sr0*dtdy*half
              qp(l,i,j,k,ip,2) = p - half*dpy + sp0*dtdy*half
              qp(l,i,j,k,iu,2) = u - half*duy + su0*dtdy*half
              qp(l,i,j,k,iv,2) = v - half*dvy + sv0*dtdy*half
              qp(l,i,j,k,iw,2) = w - half*dwy + sw0*dtdy*half
!              qp(l,i,j,k,ir,2) = max(smallr, qp(l,i,j,k,ir,2))
              if(qp(l,i,j,k,ir,2)<smallr)qp(l,i,j,k,ir,2)=r
#if NENER>0
              do irad=1,nener
                 qp(l,i,j,k,ip+irad,2) = e(irad) - half*dey(irad) + se0(irad)*dtdy*half
              end do
#endif

              ! Bottom state at top interface
              qm(l,i,j,k,ir,2) = r + half*dry + sr0*dtdy*half
              qm(l,i,j,k,ip,2) = p + half*dpy + sp0*dtdy*half
              qm(l,i,j,k,iu,2) = u + half*duy + su0*dtdy*half
              qm(l,i,j,k,iv,2) = v + half*dvy + sv0*dtdy*half
              qm(l,i,j,k,iw,2) = w + half*dwy + sw0*dtdy*half
!              qm(l,i,j,k,ir,2) = max(smallr, qm(l,i,j,k,ir,2))
              if(qm(l,i,j,k,ir,2)<smallr)qm(l,i,j,k,ir,2)=r
#if NENER>0
              do irad=1,nener
                 qm(l,i,j,k,ip+irad,2) = e(irad) + half*dey(irad) + se0(irad)*dtdy*half
              end do
#endif

              ! Back state at front interface
              qp(l,i,j,k,ir,3) = r - half*drz + sr0*dtdz*half
              qp(l,i,j,k,ip,3) = p - half*dpz + sp0*dtdz*half
              qp(l,i,j,k,iu,3) = u - half*duz + su0*dtdz*half
              qp(l,i,j,k,iv,3) = v - half*dvz + sv0*dtdz*half
              qp(l,i,j,k,iw,3) = w - half*dwz + sw0*dtdz*half
!              qp(l,i,j,k,ir,3) = max(smallr, qp(l,i,j,k,ir,3))
              if(qp(l,i,j,k,ir,3)<smallr)qp(l,i,j,k,ir,3)=r
#if NENER>0
              do irad=1,nener
                 qp(l,i,j,k,ip+irad,3) = e(irad) - half*dez(irad) + se0(irad)*dtdz*half
              end do
#endif

              ! Front state at back interface
              qm(l,i,j,k,ir,3) = r + half*drz + sr0*dtdz*half
              qm(l,i,j,k,ip,3) = p + half*dpz + sp0*dtdz*half
              qm(l,i,j,k,iu,3) = u + half*duz + su0*dtdz*half
              qm(l,i,j,k,iv,3) = v + half*dvz + sv0*dtdz*half
              qm(l,i,j,k,iw,3) = w + half*dwz + sw0*dtdz*half
!              qm(l,i,j,k,ir,3) = max(smallr, qm(l,i,j,k,ir,3))
              if(qm(l,i,j,k,ir,3)<smallr)qm(l,i,j,k,ir,3)=r
#if NENER>0
              do irad=1,nener
                 qm(l,i,j,k,ip+irad,3) = e(irad) + half*dez(irad) + se0(irad)*dtdz*half
              end do
#endif

           end do
        end do
     end do
  end do

#if NVAR > NHYDRO + NENER
  ! Passive scalars
  do n = ndim+nener+3, nvar
     do k = klo, khi
        do j = jlo, jhi
           do i = ilo, ihi
              do l = 1, ngrid
                 a   = q(l,i,j,k,n)       ! Cell centered values
                 u   = q(l,i,j,k,iu)
                 v   = q(l,i,j,k,iv)
                 w   = q(l,i,j,k,iw)
                 dax = dq(l,i,j,k,n,1)    ! TVD slopes
                 day = dq(l,i,j,k,n,2)
                 daz = dq(l,i,j,k,n,3)
                 sa0 = -u*dax-v*day-w*daz     ! Source terms
                 qp(l,i,j,k,n,1) = a - half*dax + sa0*dtdx*half  ! Right state
                 qm(l,i,j,k,n,1) = a + half*dax + sa0*dtdx*half  ! Left state
                 qp(l,i,j,k,n,2) = a - half*day + sa0*dtdy*half  ! Bottom state
                 qm(l,i,j,k,n,2) = a + half*day + sa0*dtdy*half  ! Upper state
                 qp(l,i,j,k,n,3) = a - half*daz + sa0*dtdz*half  ! Front state
                 qm(l,i,j,k,n,3) = a + half*daz + sa0*dtdz*half  ! Back state
              end do
           end do
        end do
     end do
  end do
#endif

end subroutine trace3d
#endif
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine cmpflxm(qm,im1,im2,jm1,jm2,km1,km2, &
     &             qp,ip1,ip2,jp1,jp2,kp1,kp2, &
     &                ilo,ihi,jlo,jhi,klo,khi, ln,lt1,lt2, &
     &            flx,tmp,ngrid)
  use amr_parameters
  use hydro_parameters
  use const
#ifdef RTZ
  use hydro_commons, only: ps_active,ps_ttop,ps_rch
#endif
  implicit none

  integer ::ngrid
  integer ::ln,lt1,lt2
  integer ::im1,im2,jm1,jm2,km1,km2
  integer ::ip1,ip2,jp1,jp2,kp1,kp2
  integer ::ilo,ihi,jlo,jhi,klo,khi
  real(dp),dimension(1:nvector,im1:im2,jm1:jm2,km1:km2,1:nvar,1:ndim)::qm
  real(dp),dimension(1:nvector,ip1:ip2,jp1:jp2,kp1:kp2,1:nvar,1:ndim)::qp
  real(dp),dimension(1:nvector,ip1:ip2,jp1:jp2,kp1:kp2,1:nvar)::flx
  real(dp),dimension(1:nvector,ip1:ip2,jp1:jp2,kp1:kp2,1:2)::tmp

  ! local variables
  integer ::i, j, k, l, xdim, i0, j0, k0
  real(dp)::entho
  real(dp),dimension(1:nvector,1:nvar),save::qleft,qright
  real(dp),dimension(1:nvector,1:nvar+1),save::fgdnv
#if NVAR > NHYDRO
  integer ::n
#endif

  entho=one/(gamma-one)
  xdim=ln-1
  i0=0; j0=0; k0=0                ! the cell of qleft is (i,j,k) minus this
  if(xdim==1)i0=1
  if(xdim==2)j0=1
  if(xdim==3)k0=1

  do k = klo, khi
     do j = jlo, jhi
        do i = ilo, ihi

           ! Mass density
           do l = 1, ngrid
              qleft (l,1) = qm(l,i,j,k,1,xdim)
              qright(l,1) = qp(l,i,j,k,1,xdim)
           end do

           ! Normal velocity
           do l = 1, ngrid
              qleft (l,2) = qm(l,i,j,k,ln,xdim)
              qright(l,2) = qp(l,i,j,k,ln,xdim)
           end do

           ! Pressure
           do l = 1, ngrid
              qleft (l,3) = qm(l,i,j,k,neul,xdim)
              qright(l,3) = qp(l,i,j,k,neul,xdim)
           end do

           ! Tangential velocity 1
#if NDIM>1
           do l = 1, ngrid
              qleft (l,4) = qm(l,i,j,k,lt1,xdim)
              qright(l,4) = qp(l,i,j,k,lt1,xdim)
           end do
#endif
           ! Tangential velocity 2
#if NDIM>2
           do l = 1, ngrid
              qleft (l,5) = qm(l,i,j,k,lt2,xdim)
              qright(l,5) = qp(l,i,j,k,lt2,xdim)
           end do
#endif
#if NVAR > NHYDRO
           ! Other advected quantities
           do n = nhydro+1, nvar
              do l = 1, ngrid
                 qleft (l,n) = qm(l,i,j,k,n,xdim)
                 qright(l,n) = qp(l,i,j,k,n,xdim)
              end do
           end do
#endif
#ifdef RTZ
           ! Consistent multi-fluid advection: the species fractions of both face states
           ! sum to their parent's (to their cell's own sums: qleft is the face of cell
           ! (i,j,k) - e_xdim, qright of cell (i,j,k)), so the species fluxes sum to the
           ! mass flux
           if(ps_active)then
              call ps_cma_target(qleft ,nvector,ngrid,ps_ttop(1,i-i0,j-j0,k-k0),ps_rch(1,1,i-i0,j-j0,k-k0))
              call ps_cma_target(qright,nvector,ngrid,ps_ttop(1,i,j,k),ps_rch(1,1,i,j,k))
           end if
#endif
           ! Solve Riemann problem
           if(riemann.eq.'acoustic')then
              call riemann_acoustic(qleft,qright,fgdnv,ngrid)
           else if (riemann.eq.'exact')then
              call riemann_approx  (qleft,qright,fgdnv,ngrid)
           else if (riemann.eq.'llf')then
              call riemann_llf     (qleft,qright,fgdnv,ngrid)
           else if (riemann.eq.'hllc')then
              call riemann_hllc    (qleft,qright,fgdnv,ngrid)
           else if (riemann.eq.'lhllc')then
              call riemann_lhllc   (qleft,qright,fgdnv,ngrid)
           else if (riemann.eq.'hll')then
              call riemann_hll     (qleft,qright,fgdnv,ngrid)
           else
              write(*,*)'unknown Riemann solver'
              stop
           end if

           ! Compute fluxes

           ! Mass density
           do l = 1, ngrid
              flx(l,i,j,k,1) = fgdnv(l,1)
           end do

           ! Normal momentum
           do l = 1, ngrid
              flx(l,i,j,k,ln) = fgdnv(l,2)
           end do

           ! Transverse momentum 1
#if NDIM>1
           do l = 1, ngrid
              flx(l,i,j,k,lt1) = fgdnv(l,4)
           end do
#endif
           ! Transverse momentum 2
#if NDIM>2
           do l = 1, ngrid
              flx(l,i,j,k,lt2) = fgdnv(l,5)
           end do
#endif
           ! Total energy
           do l = 1, ngrid
              flx(l,i,j,k,neul) = fgdnv(l,3)
           end do

#if NVAR > NHYDRO
           ! Other advected quantities
           do n = nhydro+1, nvar
              do l = 1, ngrid
                 flx(l,i,j,k,n) = fgdnv(l,n)
              end do
           end do
#endif

           ! Normal velocity
           do l = 1, ngrid
              tmp(l,i,j,k,1) = half*(qleft(l,2)+qright(l,2))
           end do
           ! Internal energy flux
           do l = 1,ngrid
              tmp(l,i,j,k,2) = fgdnv(l,nvar+1)
           end do

        end do
     end do
  end do

end subroutine cmpflxm
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine ctoprim(uin,q,c,gravin,dt,ngrid)
  use amr_parameters
  use hydro_parameters
  use const
#ifdef CALIMA
  ! dust_tva/ntva are only referenced from #ifdef CALIMA branches below, so
  ! this use must be guarded too -- otherwise a CALIMA=0 build fails with
  ! "Cannot open module file 'dust_commons.mod'".
  use dust_commons, only: dust_tva, ntva
#endif
  implicit none

  integer ::ngrid
  real(dp)::dt
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar)::uin
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:ndim)::gravin
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar)::q
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2)::c

  integer ::i, j, k, l
  real(dp)::eint, smalle, dtxhalf, oneoverrho
  real(dp)::eken, erad
#if NVAR > NHYDRO + NENER
  integer ::n
#endif
#if NENER>0
  integer ::irad
#endif
#ifdef CALIMA
  real(dp)::eps_total, rho_gas
  integer ::id
#endif

  smalle = smallc**2/gamma/(gamma-one)
  dtxhalf = dt*half

  ! Convert to primitive variable
  do k = ku1, ku2
     do j = ju1, ju2
        do i = iu1, iu2
           do l = 1, ngrid

              ! Compute density
              q(l,i,j,k,1) = max(uin(l,i,j,k,1),smallr)

              ! Compute velocities
              oneoverrho = one/q(l,i,j,k,1)
              q(l,i,j,k,2) = uin(l,i,j,k,2)*oneoverrho
#if NDIM>1
              q(l,i,j,k,3) = uin(l,i,j,k,3)*oneoverrho
#endif
#if NDIM>2
              q(l,i,j,k,4) = uin(l,i,j,k,4)*oneoverrho
#endif

              ! Compute specific kinetic energy
              eken = half*q(l,i,j,k,2)*q(l,i,j,k,2)
#if NDIM>1
              eken = eken + half*q(l,i,j,k,3)*q(l,i,j,k,3)
#endif
#if NDIM>2
              eken = eken + half*q(l,i,j,k,4)*q(l,i,j,k,4)
#endif
              ! Compute non-thermal pressure
              erad = zero
#if NENER>0
              do irad = 1,nener
                 q(l,i,j,k,nhydro+irad) = (gamma_rad(irad)-one)*uin(l,i,j,k,nhydro+irad)
                 erad = erad+uin(l,i,j,k,nhydro+irad)*oneoverrho
              enddo
#endif
              ! Compute thermal pressure
#ifndef CALIMA
              eint = MAX(uin(l,i,j,k,neul)*oneoverrho-eken-erad,smalle)
              q(l,i,j,k,neul) = (gamma-one)*q(l,i,j,k,1)*eint
#else
              if (dust_tva) then
                 eps_total = 0.0d0
                 do id = 1, ntva
                    eps_total = eps_total + uin(l,i,j,k,ipah+id-1)/q(l,i,j,k,1)
                 end do
                 eps_total = min(max(eps_total, 0.0_dp), 0.999_dp)
                 rho_gas = q(l,i,j,k,1)*(1.0d0-eps_total)
                 eint = MAX((uin(l,i,j,k,neul)*oneoverrho-eken-erad)*q(l,i,j,k,1)/max(rho_gas,smallr),smalle)
                 q(l,i,j,k,neul) = (gamma-one)*rho_gas*eint
              else
                 eint = MAX(uin(l,i,j,k,neul)*oneoverrho-eken-erad,smalle)
                 q(l,i,j,k,neul) = (gamma-one)*q(l,i,j,k,1)*eint
              end if
#endif

              ! Compute sound speed
              c(l,i,j,k)=gamma*q(l,i,j,k,neul)
#if NENER>0
              do irad=1,nener
                 c(l,i,j,k)=c(l,i,j,k)+gamma_rad(irad)*q(l,i,j,k,nhydro+irad)
              enddo
#endif
#ifndef CALIMA
              c(l,i,j,k)=sqrt(c(l,i,j,k)*oneoverrho)
#else
              if (dust_tva) then
                 c(l,i,j,k)=sqrt(c(l,i,j,k)/max(rho_gas,smallr))
              else
                 c(l,i,j,k)=sqrt(c(l,i,j,k)*oneoverrho)
              end if
#endif

              ! Gravity predictor step
              q(l,i,j,k,2) = q(l,i,j,k,2) + gravin(l,i,j,k,1)*dtxhalf
#if NDIM>1
              q(l,i,j,k,3) = q(l,i,j,k,3) + gravin(l,i,j,k,2)*dtxhalf
#endif
#if NDIM>2
              q(l,i,j,k,4) = q(l,i,j,k,4) + gravin(l,i,j,k,3)*dtxhalf
#endif

           end do
        end do
     end do
  end do

#if NVAR > NHYDRO + NENER
  ! Passive scalar
  do n = ndim+nener+3, nvar
     do k = ku1, ku2
        do j = ju1, ju2
           do i = iu1, iu2
              do l = 1, ngrid
                 oneoverrho = one/q(l,i,j,k,1)
                 q(l,i,j,k,n) = uin(l,i,j,k,n)*oneoverrho
              end do
           end do
        end do
     end do
  end do
#endif

end subroutine ctoprim
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine uslope(q,dq,dx,dt,ngrid)
  use amr_parameters
  use hydro_parameters
  use const
  implicit none

  integer::ngrid
  real(dp)::dx,dt
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar)::q
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim)::dq

  ! local arrays
  integer::i, j, k, l, n
  real(dp)::dsgn, dlim, dcen, dlft, drgt, slop
#if NDIM==2
  real(dp)::dfll,dflm,dflr,dfml,dfmm,dfmr,dfrl,dfrm,dfrr
#endif
#if NDIM==3
  real(dp)::dflll,dflml,dflrl,dfmll,dfmml,dfmrl,dfrll,dfrml,dfrrl
  real(dp)::dfllm,dflmm,dflrm,dfmlm,dfmmm,dfmrm,dfrlm,dfrmm,dfrrm
  real(dp)::dfllr,dflmr,dflrr,dfmlr,dfmmr,dfmrr,dfrlr,dfrmr,dfrrr
  real(dp)::dfz
#endif
#if NDIM>1
  real(dp)::vmin,vmax,dfx,dfy,dff
#endif
  integer::ilo,ihi,jlo,jhi,klo,khi

  ilo=MIN(1,iu1+1); ihi=MAX(1,iu2-1)
  jlo=MIN(1,ju1+1); jhi=MAX(1,ju2-1)
  klo=MIN(1,ku1+1); khi=MAX(1,ku2-1)

  if(slope_type==0)then
     dq=zero
     return
  end if

#if NDIM==1
  do n = 1, nvar
     do k = klo, khi
        do j = jlo, jhi
           do i = ilo, ihi
              if(slope_type==1.or.slope_type==2.or.slope_type==3)then  ! minmod or average
                 do l = 1, ngrid
                    dlft = MIN(slope_type,2)*(q(l,i  ,j,k,n) - q(l,i-1,j,k,n))
                    drgt = MIN(slope_type,2)*(q(l,i+1,j,k,n) - q(l,i  ,j,k,n))
                    dcen = half*(dlft+drgt)/MIN(slope_type,2)
                    dsgn = sign(one, dcen)
                    slop = min(abs(dlft),abs(drgt))
                    dlim = slop
                    if((dlft*drgt)<=zero)dlim=zero
                    dq(l,i,j,k,n,1) = dsgn*min(dlim,abs(dcen))
                 end do
              else if(slope_type==4)then ! superbee
                 do l = 1, ngrid
                    dcen = q(l,i,j,k,2)*dt/dx
                    dlft = two/(one+dcen)*(q(l,i,j,k,n)-q(l,i-1,j,k,n))
                    drgt = two/(one-dcen)*(q(l,i+1,j,k,n)-q(l,i,j,k,n))
                    dcen = half*(q(l,i+1,j,k,n)-q(l,i-1,j,k,n))
                    dsgn = sign(one, dlft)
                    slop = min(abs(dlft),abs(drgt))
                    dlim = slop
                    if((dlft*drgt)<=zero)dlim=zero
                    dq(l,i,j,k,n,1) = dsgn*dlim !min(dlim,abs(dcen))
                 end do
              else if(slope_type==5)then ! ultrabee
                 if(n==1)then
                    do l = 1, ngrid
                       dcen = q(l,i,j,k,2)*dt/dx
                       if(dcen>=0)then
                          dlft = two/(zero+dcen+1d-10)*(q(l,i,j,k,n)-q(l,i-1,j,k,n))
                          drgt = two/(one -dcen      )*(q(l,i+1,j,k,n)-q(l,i,j,k,n))
                       else
                          dlft = two/(one +dcen      )*(q(l,i,j,k,n)-q(l,i-1,j,k,n))
                          drgt = two/(zero-dcen+1d-10)*(q(l,i+1,j,k,n)-q(l,i,j,k,n))
                       endif
                       dsgn = sign(one, dlft)
                       slop = min(abs(dlft),abs(drgt))
                       dlim = slop
                       dcen = half*(q(l,i+1,j,k,n)-q(l,i-1,j,k,n))
                       if((dlft*drgt)<=zero)dlim=zero
                       dq(l,i,j,k,n,1) = dsgn*dlim !min(dlim,abs(dcen))
                    end do
                 else
                    do l = 1, ngrid
                       dq(l,i,j,k,n,1) = 0
                    end do
                 end if
              else if(slope_type==6)then ! unstable
                 if(n==1)then
                    do l = 1, ngrid
                       dlft = (q(l,i,j,k,n)-q(l,i-1,j,k,n))
                       drgt = (q(l,i+1,j,k,n)-q(l,i,j,k,n))
                       slop = 0.5d0*(dlft+drgt)
                       dlim = slop
                       dq(l,i,j,k,n,1) = dlim
                    end do
                 else
                    do l = 1, ngrid
                       dq(l,i,j,k,n,1) = 0
                    end do
                 end if
              else if(slope_type==7)then ! van Leer
                 do l = 1, ngrid
                    dlft = (q(l,i  ,j,k,n) - q(l,i-1,j,k,n))
                    drgt = (q(l,i+1,j,k,n) - q(l,i  ,j,k,n))
                    if((dlft*drgt)<=zero) then
                       dq(l,i,j,k,n,1)=zero
                    else
                       dq(l,i,j,k,n,1)=(2*dlft*drgt/(dlft+drgt))
                    end if
                 end do
              else if(slope_type==8)then ! generalized moncen/minmod parameterisation (van Leer 1979)
                 do l = 1, ngrid
                    dlft = (q(l,i  ,j,k,n) - q(l,i-1,j,k,n))
                    drgt = (q(l,i+1,j,k,n) - q(l,i  ,j,k,n))
                    dcen = half*(dlft+drgt)
                    dsgn = sign(one, dcen)
                    slop = min(slope_theta*abs(dlft),slope_theta*abs(drgt))
                    dlim = slop
                    if((dlft*drgt)<=zero)dlim=zero
                    dq(l,i,j,k,n,1) = dsgn*min(dlim,abs(dcen))
                 end do
              else if(slope_type==99)then ! average for main variables, no slope for passive scalar
                 if (n <= nhydro+nener) then
                    do l = 1, ngrid
                       dlft = (q(l,i  ,j,k,n) - q(l,i-1,j,k,n))
                       drgt = (q(l,i+1,j,k,n) - q(l,i  ,j,k,n))
                       dcen = half*(dlft+drgt)
                       dsgn = sign(one, dcen)
                       slop = min(abs(dlft),abs(drgt))
                       dlim = slop
                       if((dlft*drgt)<=zero)dlim=zero
                       dq(l,i,j,k,n,1) = dsgn*min(dlim,abs(dcen))
                    end do
                 else
                    dq(1:ngrid,i,j,k,n,1) = zero
                 end if
              else
                 write(*,*)'Unknown slope type',dx,dt
                 stop
              end if
           end do
        end do
     end do
  end do
#endif

#if NDIM==2
  if(slope_type==1.or.slope_type==2)then  ! minmod or average
     do n = 1, nvar
        do k = klo, khi
           do j = jlo, jhi
              do i = ilo, ihi
                 ! slopes in first coordinate direction
                 do l = 1, ngrid
                    dlft = slope_type*(q(l,i  ,j,k,n) - q(l,i-1,j,k,n))
                    drgt = slope_type*(q(l,i+1,j,k,n) - q(l,i  ,j,k,n))
                    dcen = half*(dlft+drgt)/slope_type
                    dsgn = sign(one, dcen)
                    slop = min(abs(dlft),abs(drgt))
                    dlim = slop
                    if((dlft*drgt)<=zero)dlim=zero
                    dq(l,i,j,k,n,1) = dsgn*min(dlim,abs(dcen))
                 end do
                 ! slopes in second coordinate direction
                 do l = 1, ngrid
                    dlft = slope_type*(q(l,i,j  ,k,n) - q(l,i,j-1,k,n))
                    drgt = slope_type*(q(l,i,j+1,k,n) - q(l,i,j  ,k,n))
                    dcen = half*(dlft+drgt)/slope_type
                    dsgn = sign(one,dcen)
                    slop = min(abs(dlft),abs(drgt))
                    dlim = slop
                    if((dlft*drgt)<=zero)dlim=zero
                    dq(l,i,j,k,n,2) = dsgn*min(dlim,abs(dcen))
                 end do
              end do
           end do
        end do
     end do
  else if(slope_type==3)then ! positivity preserving 2d unsplit slope
     do n = 1, nvar
        do k = klo, khi
           do j = jlo, jhi
              do i = ilo, ihi
                 do l = 1, ngrid
                    dfll = q(l,i-1,j-1,k,n)-q(l,i,j,k,n)
                    dflm = q(l,i-1,j  ,k,n)-q(l,i,j,k,n)
                    dflr = q(l,i-1,j+1,k,n)-q(l,i,j,k,n)
                    dfml = q(l,i  ,j-1,k,n)-q(l,i,j,k,n)
                    dfmm = q(l,i  ,j  ,k,n)-q(l,i,j,k,n)
                    dfmr = q(l,i  ,j+1,k,n)-q(l,i,j,k,n)
                    dfrl = q(l,i+1,j-1,k,n)-q(l,i,j,k,n)
                    dfrm = q(l,i+1,j  ,k,n)-q(l,i,j,k,n)
                    dfrr = q(l,i+1,j+1,k,n)-q(l,i,j,k,n)

                    vmin = min(dfll,dflm,dflr,dfml,dfmm,dfmr,dfrl,dfrm,dfrr)
                    vmax = max(dfll,dflm,dflr,dfml,dfmm,dfmr,dfrl,dfrm,dfrr)

                    dfx  = half*(q(l,i+1,j,k,n)-q(l,i-1,j,k,n))
                    dfy  = half*(q(l,i,j+1,k,n)-q(l,i,j-1,k,n))
                    dff  = half*(abs(dfx)+abs(dfy))

                    if(dff>zero)then
                       slop = min(one,min(abs(vmin),abs(vmax))/dff)
                    else
                       slop = one
                    endif

                    dlim = slop

                    dq(l,i,j,k,n,1) = dlim*dfx
                    dq(l,i,j,k,n,2) = dlim*dfy

                 end do
              end do
           end do
        end do
     end do
  else if(slope_type==7)then ! van Leer
     do n = 1, nvar
        do k = klo, khi
           do j = jlo, jhi
              do i = ilo, ihi
                 ! slopes in first coordinate direction
                 do l = 1, ngrid
                    dlft = (q(l,i  ,j,k,n) - q(l,i-1,j,k,n))
                    drgt = (q(l,i+1,j,k,n) - q(l,i  ,j,k,n))
                    if((dlft*drgt)<=zero) then
                       dq(l,i,j,k,n,1)=zero
                    else
                       dq(l,i,j,k,n,1)=(2*dlft*drgt/(dlft+drgt))
                       end if
                 end do
                 ! slopes in second coordinate direction
                 do l = 1, ngrid
                    dlft = (q(l,i,j  ,k,n) - q(l,i,j-1,k,n))
                    drgt = (q(l,i,j+1,k,n) - q(l,i,j  ,k,n))
                    if((dlft*drgt)<=zero) then
                       dq(l,i,j,k,n,2)=zero
                    else
                       dq(l,i,j,k,n,2)=(2*dlft*drgt/(dlft+drgt))
                    end if
                 end do
              end do
           end do
        end do
     end do
  else if(slope_type==8)then ! generalized moncen/minmod parameterisation (van Leer 1979)
     do n = 1, nvar
        do k = klo, khi
           do j = jlo, jhi
              do i = ilo, ihi
                 ! slopes in first coordinate direction
                 do l = 1, ngrid
                    dlft = (q(l,i  ,j,k,n) - q(l,i-1,j,k,n))
                    drgt = (q(l,i+1,j,k,n) - q(l,i  ,j,k,n))
                    dcen = half*(dlft+drgt)
                    dsgn = sign(one, dcen)
                    slop = min(slope_theta*abs(dlft),slope_theta*abs(drgt))
                    dlim = slop
                    if((dlft*drgt)<=zero)dlim=zero
                    dq(l,i,j,k,n,1) = dsgn*min(dlim,abs(dcen))
                 end do
                 ! slopes in second coordinate direction
                 do l = 1, ngrid
                    dlft = (q(l,i,j  ,k,n) - q(l,i,j-1,k,n))
                    drgt = (q(l,i,j+1,k,n) - q(l,i,j  ,k,n))
                    dcen = half*(dlft+drgt)
                    dsgn = sign(one,dcen)
                    slop = min(slope_theta*abs(dlft),slope_theta*abs(drgt))
                    dlim = slop
                    if((dlft*drgt)<=zero)dlim=zero
                    dq(l,i,j,k,n,2) = dsgn*min(dlim,abs(dcen))
                 end do
              end do
           end do
        end do
     end do
  else if(slope_type==99)then ! average for main variables, no slope for passive scalar
     dq = zero
     do n = 1, nhydro+nener
        do k = klo, khi
           do j = jlo, jhi
              do i = ilo, ihi
                 ! slopes in first coordinate direction
                 do l = 1, ngrid
                    dlft = q(l,i  ,j,k,n) - q(l,i-1,j,k,n)
                    drgt = q(l,i+1,j,k,n) - q(l,i  ,j,k,n)
                    dcen = half*(dlft+drgt)
                    dsgn = sign(one, dcen)
                    slop = min(abs(dlft),abs(drgt))
                    dlim = slop
                    if((dlft*drgt)<=zero)dlim=zero
                    dq(l,i,j,k,n,1) = dsgn*min(dlim,abs(dcen))
                 end do
                 ! slopes in second coordinate direction
                 do l = 1, ngrid
                    dlft = q(l,i,j  ,k,n) - q(l,i,j-1,k,n)
                    drgt = q(l,i,j+1,k,n) - q(l,i,j  ,k,n)
                    dcen = half*(dlft+drgt)
                    dsgn = sign(one,dcen)
                    slop = min(abs(dlft),abs(drgt))
                    dlim = slop
                    if((dlft*drgt)<=zero)dlim=zero
                    dq(l,i,j,k,n,2) = dsgn*min(dlim,abs(dcen))
                 end do
              end do
           end do
        end do
     end do
  else
     write(*,*)'Unknown slope type',dx,dt
     stop
  endif
#endif

#if NDIM==3
  if(slope_type==1)then  ! minmod
     do n = 1, nvar
        do k = klo, khi
           do j = jlo, jhi
              do i = ilo, ihi
                 ! slopes in first coordinate direction
                 do l = 1, ngrid
                    dlft = q(l,i  ,j,k,n) - q(l,i-1,j,k,n)
                    drgt = q(l,i+1,j,k,n) - q(l,i  ,j,k,n)
                    if((dlft*drgt)<=zero) then
                       dq(l,i,j,k,n,1) = zero
                    else if(dlft>0) then
                       dq(l,i,j,k,n,1) = min(dlft,drgt)
                    else
                       dq(l,i,j,k,n,1) = max(dlft,drgt)
                    end if
                 end do
                 ! slopes in second coordinate direction
                 do l = 1, ngrid
                    dlft = q(l,i,j  ,k,n) - q(l,i,j-1,k,n)
                    drgt = q(l,i,j+1,k,n) - q(l,i,j  ,k,n)
                    if((dlft*drgt)<=zero) then
                       dq(l,i,j,k,n,2) = zero
                    else if(dlft>0) then
                       dq(l,i,j,k,n,2) = min(dlft,drgt)
                    else
                       dq(l,i,j,k,n,2) = max(dlft,drgt)
                    end if
                 end do
                 ! slopes in third coordinate direction
                 do l = 1, ngrid
                    dlft = q(l,i,j,k  ,n) - q(l,i,j,k-1,n)
                    drgt = q(l,i,j,k+1,n) - q(l,i,j,k  ,n)
                    if((dlft*drgt)<=zero) then
                       dq(l,i,j,k,n,3) = zero
                    else if(dlft>0) then
                       dq(l,i,j,k,n,3) = min(dlft,drgt)
                    else
                       dq(l,i,j,k,n,3) = max(dlft,drgt)
                    end if
                 end do
              end do
           end do
        end do
     end do
  else if(slope_type==2)then ! moncen
     do n = 1, nvar
        do k = klo, khi
           do j = jlo, jhi
              do i = ilo, ihi
                 ! slopes in first coordinate direction
                 do l = 1, ngrid
                    dlft = slope_type*(q(l,i  ,j,k,n) - q(l,i-1,j,k,n))
                    drgt = slope_type*(q(l,i+1,j,k,n) - q(l,i  ,j,k,n))
                    dcen = half*(dlft+drgt)/slope_type
                    dsgn = sign(one, dcen)
                    slop = min(abs(dlft),abs(drgt))
                    dlim = slop
                    if((dlft*drgt)<=zero)dlim=zero
                    dq(l,i,j,k,n,1) = dsgn*min(dlim,abs(dcen))
                 end do
                 ! slopes in second coordinate direction
                 do l = 1, ngrid
                    dlft = slope_type*(q(l,i,j  ,k,n) - q(l,i,j-1,k,n))
                    drgt = slope_type*(q(l,i,j+1,k,n) - q(l,i,j  ,k,n))
                    dcen = half*(dlft+drgt)/slope_type
                    dsgn = sign(one,dcen)
                    slop = min(abs(dlft),abs(drgt))
                    dlim = slop
                    if((dlft*drgt)<=zero)dlim=zero
                    dq(l,i,j,k,n,2) = dsgn*min(dlim,abs(dcen))
                 end do
                 ! slopes in third coordinate direction
                 do l = 1, ngrid
                    dlft = slope_type*(q(l,i,j,k  ,n) - q(l,i,j,k-1,n))
                    drgt = slope_type*(q(l,i,j,k+1,n) - q(l,i,j,k  ,n))
                    dcen = half*(dlft+drgt)/slope_type
                    dsgn = sign(one,dcen)
                    slop = min(abs(dlft),abs(drgt))
                    dlim = slop
                    if((dlft*drgt)<=zero)dlim=zero
                    dq(l,i,j,k,n,3) = dsgn*min(dlim,abs(dcen))
                 end do
              end do
           end do
        end do
     end do
  else if(slope_type==3)then ! positivity preserving 3d unsplit slope
     do n = 1, nvar
        do k = klo, khi
           do j = jlo, jhi
              do i = ilo, ihi
                 do l = 1, ngrid
                    dflll = q(l,i-1,j-1,k-1,n)-q(l,i,j,k,n)
                    dflml = q(l,i-1,j  ,k-1,n)-q(l,i,j,k,n)
                    dflrl = q(l,i-1,j+1,k-1,n)-q(l,i,j,k,n)
                    dfmll = q(l,i  ,j-1,k-1,n)-q(l,i,j,k,n)
                    dfmml = q(l,i  ,j  ,k-1,n)-q(l,i,j,k,n)
                    dfmrl = q(l,i  ,j+1,k-1,n)-q(l,i,j,k,n)
                    dfrll = q(l,i+1,j-1,k-1,n)-q(l,i,j,k,n)
                    dfrml = q(l,i+1,j  ,k-1,n)-q(l,i,j,k,n)
                    dfrrl = q(l,i+1,j+1,k-1,n)-q(l,i,j,k,n)

                    dfllm = q(l,i-1,j-1,k  ,n)-q(l,i,j,k,n)
                    dflmm = q(l,i-1,j  ,k  ,n)-q(l,i,j,k,n)
                    dflrm = q(l,i-1,j+1,k  ,n)-q(l,i,j,k,n)
                    dfmlm = q(l,i  ,j-1,k  ,n)-q(l,i,j,k,n)
                    dfmmm = q(l,i  ,j  ,k  ,n)-q(l,i,j,k,n)
                    dfmrm = q(l,i  ,j+1,k  ,n)-q(l,i,j,k,n)
                    dfrlm = q(l,i+1,j-1,k  ,n)-q(l,i,j,k,n)
                    dfrmm = q(l,i+1,j  ,k  ,n)-q(l,i,j,k,n)
                    dfrrm = q(l,i+1,j+1,k  ,n)-q(l,i,j,k,n)

                    dfllr = q(l,i-1,j-1,k+1,n)-q(l,i,j,k,n)
                    dflmr = q(l,i-1,j  ,k+1,n)-q(l,i,j,k,n)
                    dflrr = q(l,i-1,j+1,k+1,n)-q(l,i,j,k,n)
                    dfmlr = q(l,i  ,j-1,k+1,n)-q(l,i,j,k,n)
                    dfmmr = q(l,i  ,j  ,k+1,n)-q(l,i,j,k,n)
                    dfmrr = q(l,i  ,j+1,k+1,n)-q(l,i,j,k,n)
                    dfrlr = q(l,i+1,j-1,k+1,n)-q(l,i,j,k,n)
                    dfrmr = q(l,i+1,j  ,k+1,n)-q(l,i,j,k,n)
                    dfrrr = q(l,i+1,j+1,k+1,n)-q(l,i,j,k,n)

                    vmin = min(dflll,dflml,dflrl,dfmll,dfmml,dfmrl,dfrll,dfrml,dfrrl, &
                         &     dfllm,dflmm,dflrm,dfmlm,dfmmm,dfmrm,dfrlm,dfrmm,dfrrm, &
                         &     dfllr,dflmr,dflrr,dfmlr,dfmmr,dfmrr,dfrlr,dfrmr,dfrrr)
                    vmax = max(dflll,dflml,dflrl,dfmll,dfmml,dfmrl,dfrll,dfrml,dfrrl, &
                         &     dfllm,dflmm,dflrm,dfmlm,dfmmm,dfmrm,dfrlm,dfrmm,dfrrm, &
                         &     dfllr,dflmr,dflrr,dfmlr,dfmmr,dfmrr,dfrlr,dfrmr,dfrrr)

                    dfx  = half*(q(l,i+1,j,k,n)-q(l,i-1,j,k,n))
                    dfy  = half*(q(l,i,j+1,k,n)-q(l,i,j-1,k,n))
                    dfz  = half*(q(l,i,j,k+1,n)-q(l,i,j,k-1,n))
                    dff  = half*(abs(dfx)+abs(dfy)+abs(dfz))

                    if(dff>zero)then
                       slop = min(one,min(abs(vmin),abs(vmax))/dff)
                    else
                       slop = one
                    endif

                    dlim = slop

                    dq(l,i,j,k,n,1) = dlim*dfx
                    dq(l,i,j,k,n,2) = dlim*dfy
                    dq(l,i,j,k,n,3) = dlim*dfz

                 end do
              end do
           end do
        end do
     end do
  else if(slope_type==7)then ! van Leer
     do n = 1, nvar
        do k = klo, khi
           do j = jlo, jhi
              do i = ilo, ihi
                 ! slopes in first coordinate direction
                 do l = 1, ngrid
                    dlft = (q(l,i  ,j,k,n) - q(l,i-1,j,k,n))
                    drgt = (q(l,i+1,j,k,n) - q(l,i  ,j,k,n))
                    if((dlft*drgt)<=zero) then
                       dq(l,i,j,k,n,1)=zero
                    else
                       dq(l,i,j,k,n,1)=(2*dlft*drgt/(dlft+drgt))
                    end if
                 end do
                 ! slopes in second coordinate direction
                 do l = 1, ngrid
                    dlft = (q(l,i,j  ,k,n) - q(l,i,j-1,k,n))
                    drgt = (q(l,i,j+1,k,n) - q(l,i,j  ,k,n))
                    if((dlft*drgt)<=zero) then
                       dq(l,i,j,k,n,2)=zero
                    else
                       dq(l,i,j,k,n,2)=(2*dlft*drgt/(dlft+drgt))
                    end if
                 end do
                 ! slopes in third coordinate direction
                 do l = 1, ngrid
                    dlft = (q(l,i,j,k  ,n) - q(l,i,j,k-1,n))
                    drgt = (q(l,i,j,k+1,n) - q(l,i,j,k  ,n))
                    if((dlft*drgt)<=zero) then
                       dq(l,i,j,k,n,3)=zero
                    else
                       dq(l,i,j,k,n,3)=(2*dlft*drgt/(dlft+drgt))
                    end if
                 end do
              end do
           end do
        end do
     end do
  else if(slope_type==8)then ! generalized moncen/minmod parameterisation (van Leer 1979)
     do n = 1, nvar
        do k = klo, khi
           do j = jlo, jhi
              do i = ilo, ihi
                 ! slopes in first coordinate direction
                 do l = 1, ngrid
                    dlft = (q(l,i  ,j,k,n) - q(l,i-1,j,k,n))
                    drgt = (q(l,i+1,j,k,n) - q(l,i  ,j,k,n))
                    dcen = half*(dlft+drgt)
                    dsgn = sign(one, dcen)
                    slop = min(slope_theta*abs(dlft),slope_theta*abs(drgt))
                    dlim = slop
                    if((dlft*drgt)<=zero)dlim=zero
                    dq(l,i,j,k,n,1) = dsgn*min(dlim,abs(dcen))
                 end do
                 ! slopes in second coordinate direction
                 do l = 1, ngrid
                    dlft = (q(l,i,j  ,k,n) - q(l,i,j-1,k,n))
                    drgt = (q(l,i,j+1,k,n) - q(l,i,j  ,k,n))
                    dcen = half*(dlft+drgt)
                    dsgn = sign(one,dcen)
                    slop = min(slope_theta*abs(dlft),slope_theta*abs(drgt))
                    dlim = slop
                    if((dlft*drgt)<=zero)dlim=zero
                    dq(l,i,j,k,n,2) = dsgn*min(dlim,abs(dcen))
                 end do
                 ! slopes in third coordinate direction
                 do l = 1, ngrid
                    dlft = (q(l,i,j,k  ,n) - q(l,i,j,k-1,n))
                    drgt = (q(l,i,j,k+1,n) - q(l,i,j,k  ,n))
                    dcen = half*(dlft+drgt)
                    dsgn = sign(one,dcen)
                    slop = min(slope_theta*abs(dlft),slope_theta*abs(drgt))
                    dlim = slop
                    if((dlft*drgt)<=zero)dlim=zero
                    dq(l,i,j,k,n,3) = dsgn*min(dlim,abs(dcen))
                 end do
              end do
           end do
        end do
     end do
  else if(slope_type==99)then ! average for main variables, no slope for passive scalar
     dq = zero
     do n = 1, nhydro+nener
        do k = klo, khi
           do j = jlo, jhi
              do i = ilo, ihi
                 ! slopes in first coordinate direction
                 do l = 1, ngrid
                    dlft = q(l,i  ,j,k,n) - q(l,i-1,j,k,n)
                    drgt = q(l,i+1,j,k,n) - q(l,i  ,j,k,n)
                    if((dlft*drgt)<=zero) then
                       dq(l,i,j,k,n,1) = zero
                    else if(dlft>0) then
                       dq(l,i,j,k,n,1) = min(dlft,drgt)
                    else
                       dq(l,i,j,k,n,1) = max(dlft,drgt)
                    end if
                 end do
                 ! slopes in second coordinate direction
                 do l = 1, ngrid
                    dlft = q(l,i,j  ,k,n) - q(l,i,j-1,k,n)
                    drgt = q(l,i,j+1,k,n) - q(l,i,j  ,k,n)
                    if((dlft*drgt)<=zero) then
                       dq(l,i,j,k,n,2) = zero
                    else if(dlft>0) then
                       dq(l,i,j,k,n,2) = min(dlft,drgt)
                    else
                       dq(l,i,j,k,n,2) = max(dlft,drgt)
                    end if
                 end do
                 ! slopes in third coordinate direction
                 do l = 1, ngrid
                    dlft = q(l,i,j,k  ,n) - q(l,i,j,k-1,n)
                    drgt = q(l,i,j,k+1,n) - q(l,i,j,k  ,n)
                    if((dlft*drgt)<=zero) then
                       dq(l,i,j,k,n,3) = zero
                    else if(dlft>0) then
                       dq(l,i,j,k,n,3) = min(dlft,drgt)
                    else
                       dq(l,i,j,k,n,3) = max(dlft,drgt)
                    end if
                 end do
              end do
           end do
        end do
     end do
  else
     write(*,*)'Unknown slope type',dx,dt
     stop
  endif
#endif

end subroutine uslope
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine uslope_char(q,c,dq,ngrid)
  use amr_parameters
  use hydro_parameters
  use const
  implicit none

  ! Characteristic-variable TVD slope limiting for the 1D Euler (+ NENER)
  ! eigenstructure along each coordinate direction. Tangential velocities and
  ! passive scalars are already linearly degenerate characteristic fields and
  ! keep their slopes from uslope.
  integer::ngrid
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar)::q
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2)::c
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim)::dq

  integer::i,j,k,l,idim,inorm
  integer::ilo,ihi,jlo,jhi,klo,khi
  integer::di,dj,dk
  real(dp)::r0,p0,c0,c2,rc2,inv_c,inv_rc2,inv_c2,smallp_floor
  real(dp)::drL,duL,dpL,dptotL,drR,duR,dpR,dptotR
  real(dp)::wmL,wmR,wpL,wpR,w0L,w0R
  real(dp)::wm,wp,w0,dptot,dq_r,dq_u,dq_p
  logical::pos_ok
#if NENER>0
  integer::irad
  real(dp),dimension(1:nener)::deL,deR,we,fac_e,dq_e
  real(dp)::weL,weR,sum_de
#endif

  if(slope_type==0)return

  smallp_floor = smallr * smallc**2 / gamma

  ilo=MIN(1,iu1+1); ihi=MAX(1,iu2-1)
  jlo=MIN(1,ju1+1); jhi=MAX(1,ju2-1)
  klo=MIN(1,ku1+1); khi=MAX(1,ku2-1)

  do idim = 1, ndim
     di = 0; dj = 0; dk = 0
     if(idim==1) di = 1
     if(idim==2) dj = 1
     if(idim==3) dk = 1
     inorm = 1 + idim

     do k = klo, khi
        do j = jlo, jhi
           do i = ilo, ihi
              do l = 1, ngrid
                 r0 = max(q(l,i,j,k,1), smallr)
                 p0 = max(q(l,i,j,k,neul), smallp_floor)
                 c0 = max(c(l,i,j,k),   smallc)
                 c2 = c0*c0
                 rc2 = r0*c2
                 inv_c   = one / c0
                 inv_c2  = one / c2
                 inv_rc2 = one / rc2

                 ! Left and right primitive differences
                 drL = q(l,i,j,k,1)     - q(l,i-di,j-dj,k-dk,1)
                 duL = q(l,i,j,k,inorm) - q(l,i-di,j-dj,k-dk,inorm)
                 dpL = q(l,i,j,k,neul)  - q(l,i-di,j-dj,k-dk,neul)

                 drR = q(l,i+di,j+dj,k+dk,1)     - q(l,i,j,k,1)
                 duR = q(l,i+di,j+dj,k+dk,inorm) - q(l,i,j,k,inorm)
                 dpR = q(l,i+di,j+dj,k+dk,neul)  - q(l,i,j,k,neul)

                 dptotL = dpL
                 dptotR = dpR
#if NENER>0
                 do irad = 1, nener
                    deL(irad) = q(l,i,j,k,nhydro+irad) - q(l,i-di,j-dj,k-dk,nhydro+irad)
                    deR(irad) = q(l,i+di,j+dj,k+dk,nhydro+irad) - q(l,i,j,k,nhydro+irad)
                    dptotL = dptotL + deL(irad)
                    dptotR = dptotR + deR(irad)
                 end do
#endif

                 ! Project onto left eigenvectors
                 wmL = half * (dptotL * inv_rc2 - duL * inv_c)
                 wmR = half * (dptotR * inv_rc2 - duR * inv_c)
                 wpL = half * (dptotL * inv_rc2 + duL * inv_c)
                 wpR = half * (dptotR * inv_rc2 + duR * inv_c)
                 w0L = drL - dptotL * inv_c2
                 w0R = drR - dptotR * inv_c2

                 ! Apply TVD limiter in characteristic space
                 wm = tvd_limit_val(wmL, wmR)
                 wp = tvd_limit_val(wpL, wpR)
                 w0 = tvd_limit_val(w0L, w0R)

                 ! Project back onto primitive variables with positivity guard
                 ! (falls back to component-wise TVD slopes from uslope if
                 ! characteristic reconstruction would violate positivity at
                 ! extreme density/pressure jumps).
                 dptot = rc2 * (wp + wm)
                 dq_r  = w0 + r0 * (wp + wm)
                 dq_u  = c0 * (wp - wm)
                 pos_ok = (r0 - half*abs(dq_r) > smallr)
#if NENER>0
                 sum_de = zero
                 do irad = 1, nener
                    fac_e(irad) = gamma_rad(irad) * q(l,i,j,k,nhydro+irad)
                    weL = deL(irad) - fac_e(irad) * inv_rc2 * dptotL
                    weR = deR(irad) - fac_e(irad) * inv_rc2 * dptotR
                    we(irad) = tvd_limit_val(weL, weR)
                    dq_e(irad) = we(irad) + fac_e(irad) * (wp + wm)
                    if(q(l,i,j,k,nhydro+irad) - half*abs(dq_e(irad)) < zero) pos_ok = .false.
                    sum_de = sum_de + dq_e(irad)
                 end do
                 dq_p = dptot - sum_de
#else
                 dq_p = dptot
#endif
                 if(p0 - half*abs(dq_p) <= smallp_floor) pos_ok = .false.

                 if(pos_ok)then
                    dq(l,i,j,k,1,    idim) = dq_r
                    dq(l,i,j,k,inorm,idim) = dq_u
                    dq(l,i,j,k,neul, idim) = dq_p
#if NENER>0
                    do irad = 1, nener
                       dq(l,i,j,k,nhydro+irad,idim) = dq_e(irad)
                    end do
#endif
                 endif
              end do
           end do
        end do
     end do
  end do

contains

  pure real(dp) function tvd_limit_val(dl, dr) result(res)
    real(dp),intent(in)::dl, dr
    real(dp)::dcen, dsgn, dlim
    if(dl*dr <= zero)then
       res = zero
    else if(slope_type == 1)then
       if(dl > zero)then
          res = min(dl, dr)
       else
          res = max(dl, dr)
       endif
    else if(slope_type == 2)then
       dcen = half * (dl + dr)
       dsgn = sign(one, dcen)
       dlim = min(two*abs(dl), two*abs(dr))
       res  = dsgn * min(dlim, abs(dcen))
    else if(slope_type == 7)then
       res = two * dl * dr / (dl + dr)
    else if(slope_type == 8)then
       dcen = half * (dl + dr)
       dsgn = sign(one, dcen)
       dlim = min(slope_theta*abs(dl), slope_theta*abs(dr))
       res  = dsgn * min(dlim, abs(dcen))
    else
       if(dl > zero)then
          res = min(dl, dr)
       else
          res = max(dl, dr)
       endif
    endif
  end function tvd_limit_val

end subroutine uslope_char
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine apply_thinc_bvd(q,dq,qm,qp,dx,dy,dz,dt,ngrid)
  use amr_parameters
  use hydro_parameters
  use const
  implicit none

  integer::ngrid
  real(dp)::dx,dy,dz,dt
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar)::q
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim)::dq
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim)::qm
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim)::qp

  ! Face-wise 2-stage THINC + BVD reconstruction (Xiao et al. 2005;
  ! Sun et al. 2016; Deng et al. 2018) with optional exact tanh half-step
  ! characteristic time shift (thinc_time_trace).
  ! Uses only the 4-cell stencil {L-1, L, R, R+1} around each active face so
  ! that neighboring octs evaluate identical face states across oct boundaries,
  ! preserving exact flux conservation within the 6x6x6 RAMSES stencil.
  integer::i,j,k,l,n,idim,inorm
  integer::ilo,ihi,jlo,jhi,klo,khi
  integer::i_lo,i_hi,j_lo,j_hi,k_lo,k_hi,di,dj,dk
  real(dp)::beta1,cosh_b1,tanh_b1,beta2,cosh_b2,tanh_b2
  real(dp)::dtdx_dir,smallp_floor
  real(dp)::qLm,qL0,qLp,qRm,qR0,qRp
  real(dp)::qL_muscl,qR_muscl,bv_best,bv_try
  real(dp)::qL_s1,qR_s1,qL_t1,qR_t1,qL_s2,qR_s2,qL_t2,qR_t2
  real(dp)::qL_fin,qR_fin,uL,uR,pL,pR,rL,rR,dp_rel,dr_rel,deltaL,deltaR
  real(dp)::restL,restR,newL,newR
  logical::use_stage2,use_tt,usedL1,usedR1,usedL2,usedR2,usedL_fin,usedR_fin,picked_thinc
  logical::scal_none,scal_dgate
  logical,dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2),save::dens_used

  ilo=MIN(1,iu1+2); ihi=MAX(1,iu2-2)
  jlo=MIN(1,ju1+2); jhi=MAX(1,ju2-2)
  klo=MIN(1,ku1+2); khi=MAX(1,ku2-2)

  beta1   = thinc_beta
  cosh_b1 = cosh(beta1)
  tanh_b1 = tanh(beta1)

  use_stage2 = (thinc_beta2 > zero)
  if(use_stage2)then
     beta2   = thinc_beta2
     cosh_b2 = cosh(beta2)
     tanh_b2 = tanh(beta2)
  else
     beta2   = beta1
     cosh_b2 = cosh_b1
     tanh_b2 = tanh_b1
  endif

  smallp_floor = smallr * smallc**2 / gamma
  scal_none  = (trim(thinc_scalars) == 'none')
  scal_dgate = (trim(thinc_scalars) == 'density_gate')

  do idim = 1, ndim
     di = 0; dj = 0; dk = 0
     if(idim == 1)then
        di = 1; dtdx_dir = dt / dx
        i_lo = if1; i_hi = if2; j_lo = jlo; j_hi = jhi; k_lo = klo; k_hi = khi
     else if(idim == 2)then
        dj = 1; dtdx_dir = dt / dy
        i_lo = ilo; i_hi = ihi; j_lo = jf1; j_hi = jf2; k_lo = klo; k_hi = khi
     else
        dk = 1; dtdx_dir = dt / dz
        i_lo = ilo; i_hi = ihi; j_lo = jlo; j_hi = jhi; k_lo = kf1; k_hi = kf2
     endif
     inorm = 1 + idim

     do n = 1, nvar
        if(thinc_only_contact .and. n > 1 .and. n <= neul) cycle
        if(scal_none .and. n > nhydro + nener) cycle
        ! Exact tanh advection shift only applies to contact-advected fields (rho, scalars, nener)
        use_tt = thinc_time_trace .and. (n == 1 .or. n > neul)
        do k = k_lo, k_hi
           do j = j_lo, j_hi
              do i = i_lo, i_hi
                 do l = 1, ngrid
                    if(n == 1) dens_used(l,i,j,k) = .false.
                    if(scal_dgate .and. n > nhydro + nener)then
                       if(.not. dens_used(l,i,j,k)) cycle
                    endif

                    ! Shared compressive shock sensor (P2) + isobaric contact gate (P3)
                    pL = q(l,i-di,j-dj,k-dk,neul)
                    pR = q(l,i   ,j   ,k   ,neul)
                    uL = q(l,i-di,j-dj,k-dk,inorm)
                    uR = q(l,i   ,j   ,k   ,inorm)
                    if(abs(pR - pL) > shock_pjump * min(pL, pR) .and. (uL - uR) > zero) cycle
                    if(thinc_contact_eps > zero)then
                       rL = max(q(l,i-di,j-dj,k-dk,1), smallr)
                       rR = max(q(l,i   ,j   ,k   ,1), smallr)
                       dp_rel = abs(pR - pL) / max(min(pL, pR), smallp_floor)
                       dr_rel = abs(rR - rL) / min(rL, rR)
                       if(dp_rel > thinc_contact_eps * dr_rel .and. dp_rel > 1.0d-6) cycle
                    endif

                    qLm = q(l,i-2*di,j-2*dj,k-2*dk,n)
                    qL0 = q(l,i-  di,j-  dj,k-  dk,n)
                    qLp = q(l,i     ,j     ,k     ,n)
                    qRm = qL0
                    qR0 = qLp
                    qRp = q(l,i+  di,j+  dj,k+  dk,n)

                    qL_muscl = qL0 + half*dq(l,i-di,j-dj,k-dk,n,idim)
                    qR_muscl = qR0 - half*dq(l,i   ,j   ,k   ,n,idim)

                    if(use_tt)then
                       ! P7: clamp 1D shift to upwind side so tanh stays inside [0,1]
                       deltaL = max(zero, min(one,  half * uL * dtdx_dir))
                       deltaR = min(zero, max(-one, half * uR * dtdx_dir))
                    else
                       deltaL = zero; deltaR = zero
                    endif

                    bv_best = abs(qR_muscl - qL_muscl)
                    picked_thinc = .false.
                    qL_fin = qL_muscl; qR_fin = qR_muscl
                    usedL_fin = .false.; usedR_fin = .false.

                    ! Stage 1: THINC with beta1
                    call thinc_eval_face(qLm,qL0,qLp,qL_muscl,beta1,cosh_b1,tanh_b1,.true. ,deltaL,qL_s1,qL_t1,usedL1)
                    call thinc_eval_face(qRm,qR0,qRp,qR_muscl,beta1,cosh_b1,tanh_b1,.false.,deltaR,qR_s1,qR_t1,usedR1)
                    bv_try = abs(qR_s1 - qL_s1)
                    if(bv_try < bv_best)then
                       bv_best = bv_try
                       picked_thinc = .true.
                       qL_fin = qL_t1; qR_fin = qR_t1
                       usedL_fin = usedL1; usedR_fin = usedR1
                    endif

                    ! Stage 2: sharper THINC with beta2 (if enabled)
                    if(use_stage2)then
                       call thinc_eval_face(qLm,qL0,qLp,qL_muscl,beta2,cosh_b2,tanh_b2,.true. ,deltaL,qL_s2,qL_t2,usedL2)
                       call thinc_eval_face(qRm,qR0,qRp,qR_muscl,beta2,cosh_b2,tanh_b2,.false.,deltaR,qR_s2,qR_t2,usedR2)
                       bv_try = abs(qR_s2 - qL_s2)
                       if(bv_try < bv_best)then
                          bv_best = bv_try
                          picked_thinc = .true.
                          qL_fin = qL_t2; qR_fin = qR_t2
                          usedL_fin = usedL2; usedR_fin = usedR2
                       endif
                    endif

                    if(picked_thinc)then
                       if(n == 1) dens_used(l,i,j,k) = .true.
                       ! Preserve transverse & compression predictor terms from trace*d.
                       ! When thinc_time_trace is enabled and THINC fired on a side,
                       ! swap out the linear normal-advection shift (-0.5*u*dq*dtdx)
                       ! for the exact monotone tanh shift already in qL_fin/qR_fin.
                       restL = qm(l,i-di,j-dj,k-dk,n,idim) - qL_muscl
                       restR = qp(l,i   ,j   ,k   ,n,idim) - qR_muscl
                       if(use_tt)then
                          if(usedL_fin) restL = restL + deltaL * dq(l,i-di,j-dj,k-dk,n,idim)
                          if(usedR_fin) restR = restR + deltaR * dq(l,i   ,j   ,k   ,n,idim)
                       endif
                       newL = qL_fin + restL
                       newR = qR_fin + restR

                       if(n == 1)then
                          if(newL < smallr) newL = qL0
                          if(newR < smallr) newR = qR0
                          qm(l,i-di,j-dj,k-dk,n,idim) = newL
                          qp(l,i   ,j   ,k   ,n,idim) = newR
                       else if(n == neul)then
                          if(newL >= smallp_floor .and. newR >= smallp_floor)then
                             qm(l,i-di,j-dj,k-dk,n,idim) = newL
                             qp(l,i   ,j   ,k   ,n,idim) = newR
                          endif
                       else
                          qm(l,i-di,j-dj,k-dk,n,idim) = newL
                          qp(l,i   ,j   ,k   ,n,idim) = newR
                       endif
                    endif
                 end do
              end do
           end do
        end do
     end do
  end do

contains

  pure subroutine thinc_eval_face(qm1,q0,qp1,q_fb,beta,cosh_b,tanh_b,is_right,delta,q_sp,q_sh,used)
    real(dp),intent(in)::qm1,q0,qp1,q_fb,beta,cosh_b,tanh_b,delta
    logical, intent(in)::is_right
    real(dp),intent(out)::q_sp,q_sh
    logical, intent(out)::used
    real(dp)::qmin,qmax,dq_mm,C,theta,B,A,Tshift,eps_flat
    real(dp),parameter::eps_c=1.0d-4

    q_sp = q_fb
    q_sh = q_fb
    used = .false.

    if((qp1 - q0)*(q0 - qm1) <= zero) return
    qmin  = min(qm1, qp1)
    qmax  = max(qm1, qp1)
    dq_mm = qmax - qmin
    eps_flat = 1.0d-12 * max(abs(qmin), abs(qmax), 1.0d-30)
    if(dq_mm <= eps_flat) return
    C = (q0 - qmin) / dq_mm
    if(C <= eps_c .or. C >= one - eps_c) return

    theta = sign(one, qp1 - qm1)
    B     = exp(theta * beta * (two*C - one))
    A     = (B / cosh_b - one) / tanh_b

    if(is_right)then
       q_sp = qmin + half*dq_mm*(one + theta*(tanh_b + A)/(one + A*tanh_b))
       if(delta /= zero)then
          Tshift = tanh(beta * (one - delta))
          q_sh   = qmin + half*dq_mm*(one + theta*(Tshift + A)/(one + A*Tshift))
       else
          q_sh   = q_sp
       endif
    else
       q_sp = qmin + half*dq_mm*(one + theta*A)
       if(delta /= zero)then
          Tshift = tanh(-beta * delta)
          q_sh   = qmin + half*dq_mm*(one + theta*(Tshift + A)/(one + A*Tshift))
       else
          q_sh   = q_sp
       endif
    endif

    q_sp = min(max(q_sp, qmin), qmax)
    q_sh = min(max(q_sh, qmin), qmax)
    used = .true.
  end subroutine thinc_eval_face

end subroutine apply_thinc_bvd
#if NDIM>1
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine apply_thinc_qq_bvd(q,dq,qm,qp,dx,dy,dz,dt,ngrid)
  use amr_parameters
  use hydro_parameters
  use const
  implicit none

  integer::ngrid
  real(dp)::dx,dy,dz,dt
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar)::q
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim)::dq
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim)::qm
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim)::qp

  ! Multidimensional THINC/QQ + BVD reconstruction (Xie & Xiao 2017, JCP 349).
  ! Fits a quadratic surface P(X) = n.X + 0.5 * X^T K_tan X over the 3^ndim
  ! neighborhood of each interface cell, solves the volume-average constraint
  ! via 2-point Gauss-Legendre quadrature + Newton-Raphson, and evaluates
  ! face-averaged states (with full multidimensional velocity shift when
  ! thinc_time_trace=.true.). Fits inside RAMSES's 6x6x6 stencil with exact
  ! oct-boundary flux conservation.
  integer::i,j,k,l,n,idim,inorm,it,ig,jg,kg
  integer::ilo,ihi,jlo,jhi,klo,khi
  integer::ic1,ic2,jc1,jc2,kc1,kc2
  integer::i_lo,i_hi,j_lo,j_hi,k_lo,k_hi,di,dj,dk
  real(dp)::beta,smallp_floor,dtdx,dtdy,dtdz
  real(dp)::qmin_c,qmax_c,dq_c,C_avg,gnorm,inv_g
  real(dp)::gx,gy,gz,nx_c,ny_c,nz_c
  real(dp)::hxx,hyy,hzz,hxy,hxz,hyz
  real(dp)::kxx_c,kyy_c,kzz_c,kxy_c,kxz_c,kyz_c
  real(dp)::txx,tyy,tzz,txy,txz,tyz,mxx,myy,mzz,mxy,mxz,myz,m_yx,m_zx,m_zy
  real(dp)::d_val,f_val,df_val,p_val,th_val,p_mean,s0,step_d
  real(dp)::pL,pR,rL,rR,dp_rel,dr_rel,uL,uR,qL_muscl,qR_muscl,qL_sp,qR_sp,qL_sh,qR_sh
  real(dp)::qL_sp1,qR_sp1,qL_sh1,qR_sh1,qL_sp2,qR_sp2,qL_sh2,qR_sh2,bv_best,bv_try
  real(dp)::dxL,dyL,dzL,dxR,dyR,dzR,restL,restR,newL,newR
  real(dp)::xf,yf,zf,w_vol,w_face,w_tmp,beta1,beta2,eps_flat_c
  real(dp)::sn(-1:1,-1:1,-1:1)
  real(dp),parameter::gp(2) = (/ -0.2886751345948129d0, +0.2886751345948129d0 /) ! +/- 1/(2*sqrt(3))
  real(dp),parameter::eps_c    = 1.0d-4
  real(dp),parameter::k_cap    = 2.0d0
  logical::use_tt,use_stage2,picked_qq,use_mw,conv_ok,scal_none,scal_dgate

  ! Per-cell cached THINC/QQ surface parameters over [iu1+1:iu2-1] = [0:3]
  logical ,dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2),save::is_if,r_is_if
  logical ,dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:ndim),save::dens_face_qq
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2),save::c_qmin,c_dq,c_d1,c_d2
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2),save::c_nx,c_ny,c_nz
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2),save::c_kxx,c_kyy,c_kzz,c_kxy,c_kxz,c_kyz
  ! Saved density (n=1) surface for mass-weighted passive-scalar quadrature (CMA-consistent)
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2),save::r_qmin,r_dq,r_d
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2),save::r_nx,r_ny,r_nz
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2),save::r_kxx,r_kyy,r_kzz,r_kxy,r_kxz,r_kyz

  ilo=MIN(1,iu1+2); ihi=MAX(1,iu2-2)
  jlo=MIN(1,ju1+2); jhi=MAX(1,ju2-2)
  klo=MIN(1,ku1+2); khi=MAX(1,ku2-2)

  ic1=MIN(1,iu1+1); ic2=MAX(1,iu2-1)
  jc1=MIN(1,ju1+1); jc2=MAX(1,ju2-1)
  kc1=MIN(1,ku1+1); kc2=MAX(1,ku2-1)

  beta1 = thinc_beta
  use_stage2 = (thinc_beta2 > zero)
  if(use_stage2)then
     beta2 = thinc_beta2
  else
     beta2 = beta1
  endif
  beta = beta2
  smallp_floor = smallr * smallc**2 / gamma
  scal_none  = (trim(thinc_scalars) == 'none')
  scal_dgate = (trim(thinc_scalars) == 'density_gate')
  dtdx = dt / dx
  dtdy = dt / dy
#if NDIM>2
  dtdz = dt / dz
  w_vol  = 0.125d0
  w_face = 0.25d0
#else
  dtdz = zero
  w_vol  = 0.25d0
  w_face = 0.5d0
#endif

  do n = 1, nvar
     if(thinc_only_contact .and. n > 1 .and. n <= neul) cycle
     if(scal_none .and. n > nhydro + nener) cycle
     use_tt = thinc_time_trace .and. (n == 1 .or. n > neul)
     use_mw = (n > nhydro + nener)

     !------------------------------------------------------------------
     ! Step 1: Fit quadratic surface & solve volume constraint per cell
     !         (only for interface cells where eps_c < C < 1 - eps_c)
     !------------------------------------------------------------------
     do k = kc1, kc2
        do j = jc1, jc2
           do i = ic1, ic2
              do l = 1, ngrid
                 is_if(l,i,j,k) = .false.
                 if(scal_dgate .and. use_mw)then
                    if(.not. r_is_if(l,i,j,k)) cycle
                 endif
                 qmin_c = q(l,i,j,k,n)
                 qmax_c = qmin_c
#if NDIM==2
                 do jg = -1, 1
                    do ig = -1, 1
                       qmin_c = min(qmin_c, q(l,i+ig,j+jg,k,n))
                       qmax_c = max(qmax_c, q(l,i+ig,j+jg,k,n))
                    end do
                 end do
#else
                 do kg = -1, 1
                    do jg = -1, 1
                       do ig = -1, 1
                          qmin_c = min(qmin_c, q(l,i+ig,j+jg,k+kg,n))
                          qmax_c = max(qmax_c, q(l,i+ig,j+jg,k+kg,n))
                       end do
                    end do
                 end do
#endif
                 dq_c = qmax_c - qmin_c
                 eps_flat_c = 1.0d-12 * max(abs(qmin_c), abs(qmax_c), 1.0d-30)
                 if(dq_c <= eps_flat_c) cycle
                 C_avg = (q(l,i,j,k,n) - qmin_c) / dq_c
                 if(C_avg <= eps_c .or. C_avg >= one - eps_c) cycle

                 sn = zero
#if NDIM==2
                 do jg = -1, 1
                    do ig = -1, 1
                       sn(ig,jg,0) = (q(l,i+ig,j+jg,k,n) - qmin_c) / dq_c
                    end do
                 end do
                 gx = 0.125d0*((sn(1,1,0)-sn(-1,1,0)) + two*(sn(1,0,0)-sn(-1,0,0)) + (sn(1,-1,0)-sn(-1,-1,0)))
                 gy = 0.125d0*((sn(1,1,0)-sn(1,-1,0)) + two*(sn(0,1,0)-sn(0,-1,0)) + (sn(-1,1,0)-sn(-1,-1,0)))
                 gz = zero
                 gnorm = sqrt(gx*gx + gy*gy)
                 if(gnorm <= 1.0d-12) cycle
                 inv_g = one / gnorm
                 nx_c = gx * inv_g; ny_c = gy * inv_g; nz_c = zero

                 s0  = sn(0,0,0)
                 hxx = (sn(1,0,0) - two*s0 + sn(-1,0,0)) * inv_g
                 hyy = (sn(0,1,0) - two*s0 + sn(0,-1,0)) * inv_g
                 hxy = 0.25d0*(sn(1,1,0) - sn(1,-1,0) - sn(-1,1,0) + sn(-1,-1,0)) * inv_g

                 txx = one - nx_c*nx_c; tyy = one - ny_c*ny_c; txy = -nx_c*ny_c
                 mxx = txx*hxx + txy*hxy; mxy = txx*hxy + txy*hyy
                 m_yx= txy*hxx + tyy*hxy; myy = txy*hxy + tyy*hyy
                 kxx_c = max(-k_cap, min(k_cap, mxx*txx + mxy*txy))
                 kyy_c = max(-k_cap, min(k_cap, m_yx*txy + myy*tyy))
                 kxy_c = max(-k_cap, min(k_cap, mxx*txy + mxy*tyy))
                 kzz_c = zero; kxz_c = zero; kyz_c = zero
#else
                 do kg = -1, 1
                    do jg = -1, 1
                       do ig = -1, 1
                          sn(ig,jg,kg) = (q(l,i+ig,j+jg,k+kg,n) - qmin_c) / dq_c
                       end do
                    end do
                 end do
                 gx = zero; gy = zero; gz = zero
                 do kg = -1, 1
                    do jg = -1, 1
                       w_tmp = one
                       if(jg == 0) w_tmp = w_tmp * two
                       if(kg == 0) w_tmp = w_tmp * two
                       gx = gx + w_tmp * (sn(1,jg,kg) - sn(-1,jg,kg))
                    end do
                 end do
                 do kg = -1, 1
                    do ig = -1, 1
                       w_tmp = one
                       if(ig == 0) w_tmp = w_tmp * two
                       if(kg == 0) w_tmp = w_tmp * two
                       gy = gy + w_tmp * (sn(ig,1,kg) - sn(ig,-1,kg))
                    end do
                 end do
                 do jg = -1, 1
                    do ig = -1, 1
                       w_tmp = one
                       if(ig == 0) w_tmp = w_tmp * two
                       if(jg == 0) w_tmp = w_tmp * two
                       gz = gz + w_tmp * (sn(ig,jg,1) - sn(ig,jg,-1))
                    end do
                 end do
                 gx = gx / 32.0d0; gy = gy / 32.0d0; gz = gz / 32.0d0
                 gnorm = sqrt(gx*gx + gy*gy + gz*gz)
                 if(gnorm <= 1.0d-12) cycle
                 inv_g = one / gnorm
                 nx_c = gx * inv_g; ny_c = gy * inv_g; nz_c = gz * inv_g

                 s0  = sn(0,0,0)
                 hxx = (sn(1,0,0) - two*s0 + sn(-1,0,0)) * inv_g
                 hyy = (sn(0,1,0) - two*s0 + sn(0,-1,0)) * inv_g
                 hzz = (sn(0,0,1) - two*s0 + sn(0,0,-1)) * inv_g
                 hxy = 0.25d0*(sn(1,1,0) - sn(1,-1,0) - sn(-1,1,0) + sn(-1,-1,0)) * inv_g
                 hxz = 0.25d0*(sn(1,0,1) - sn(1,0,-1) - sn(-1,0,1) + sn(-1,0,-1)) * inv_g
                 hyz = 0.25d0*(sn(0,1,1) - sn(0,1,-1) - sn(0,-1,1) + sn(0,-1,-1)) * inv_g

                 txx = one - nx_c*nx_c; tyy = one - ny_c*ny_c; tzz = one - nz_c*nz_c
                 txy = -nx_c*ny_c;      txz = -nx_c*nz_c;      tyz = -ny_c*nz_c
                 mxx = txx*hxx + txy*hxy + txz*hxz
                 mxy = txx*hxy + txy*hyy + txz*hyz
                 mxz = txx*hxz + txy*hyz + txz*hzz
                 m_yx= txy*hxx + tyy*hxy + tyz*hxz
                 myy = txy*hxy + tyy*hyy + tyz*hyz
                 myz = txy*hxz + tyy*hyz + tyz*hzz
                 m_zx= txz*hxx + tyz*hxy + tzz*hxz
                 m_zy= txz*hxy + tyz*hyy + tzz*hyz
                 mzz = txz*hxz + tyz*hyz + tzz*hzz

                 kxx_c = max(-k_cap, min(k_cap, mxx*txx + mxy*txy + mxz*txz))
                 kyy_c = max(-k_cap, min(k_cap, m_yx*txy + myy*tyy + myz*tyz))
                 kzz_c = max(-k_cap, min(k_cap, m_zx*txz + m_zy*tyz + mzz*tzz))
                 kxy_c = max(-k_cap, min(k_cap, mxx*txy + mxy*tyy + mxz*tyz))
                 kxz_c = max(-k_cap, min(k_cap, mxx*txz + mxy*tyz + mxz*tzz))
                 kyz_c = max(-k_cap, min(k_cap, m_yx*txz + myy*tyz + myz*tzz))
#endif

                 p_mean = (kxx_c + kyy_c + kzz_c) / 24.0d0

                 ! Solve volume constraint once per interface cell (P6: fallback if unconverged)
                 call solve_qq_d(beta, C_avg, p_mean, nx_c,ny_c,nz_c, kxx_c,kyy_c,kzz_c,kxy_c,kxz_c,kyz_c, d_val, conv_ok)
                 if(.not. conv_ok) cycle
                 c_d2(l,i,j,k) = d_val

                 is_if(l,i,j,k)  = .true.
                 c_qmin(l,i,j,k) = qmin_c
                 c_dq(l,i,j,k)   = dq_c
                 c_nx(l,i,j,k)   = nx_c
                 c_ny(l,i,j,k)   = ny_c
                 c_nz(l,i,j,k)   = nz_c
                 c_kxx(l,i,j,k)  = kxx_c
                 c_kyy(l,i,j,k)  = kyy_c
                 c_kzz(l,i,j,k)  = kzz_c
                 c_kxy(l,i,j,k)  = kxy_c
                 c_kxz(l,i,j,k)  = kxz_c
                 c_kyz(l,i,j,k)  = kyz_c
              end do
           end do
        end do
     end do

     ! Cache density surface (n=1) for mass-weighted passive-scalar quadrature
     if(n == 1)then
        do k = kc1, kc2
           do j = jc1, jc2
              do i = ic1, ic2
                 do l = 1, ngrid
                    r_is_if(l,i,j,k) = is_if(l,i,j,k)
                    if(is_if(l,i,j,k))then
                       r_qmin(l,i,j,k) = c_qmin(l,i,j,k)
                       r_dq(l,i,j,k)   = c_dq(l,i,j,k)
                       r_d(l,i,j,k)    = c_d2(l,i,j,k)
                       r_nx(l,i,j,k)   = c_nx(l,i,j,k)
                       r_ny(l,i,j,k)   = c_ny(l,i,j,k)
                       r_nz(l,i,j,k)   = c_nz(l,i,j,k)
                       r_kxx(l,i,j,k)  = c_kxx(l,i,j,k)
                       r_kyy(l,i,j,k)  = c_kyy(l,i,j,k)
                       r_kzz(l,i,j,k)  = c_kzz(l,i,j,k)
                       r_kxy(l,i,j,k)  = c_kxy(l,i,j,k)
                       r_kxz(l,i,j,k)  = c_kxz(l,i,j,k)
                       r_kyz(l,i,j,k)  = c_kyz(l,i,j,k)
                    endif
                 end do
              end do
           end do
        end do
     endif

     !------------------------------------------------------------------
     ! Step 2: Face-wise 2-stage BVD selection with upwind-only time
     !         shift and CMA-consistent mass-weighted scalar quadrature
     !------------------------------------------------------------------
     do idim = 1, ndim
        di = 0; dj = 0; dk = 0
        if(idim == 1)then
           di = 1; i_lo = if1; i_hi = if2; j_lo = jlo; j_hi = jhi; k_lo = klo; k_hi = khi
        else if(idim == 2)then
           dj = 1; i_lo = ilo; i_hi = ihi; j_lo = jf1; j_hi = jf2; k_lo = klo; k_hi = khi
        else
           dk = 1; i_lo = ilo; i_hi = ihi; j_lo = jlo; j_hi = jhi; k_lo = kf1; k_hi = kf2
        endif
        inorm = 1 + idim

        do k = k_lo, k_hi
           do j = j_lo, j_hi
              do i = i_lo, i_hi
                 do l = 1, ngrid
                    if(n == 1) dens_face_qq(l,i,j,k,idim) = .false.
                    if(scal_dgate .and. use_mw)then
                       if(.not. dens_face_qq(l,i,j,k,idim)) cycle
                    endif
                    if(.not.is_if(l,i-di,j-dj,k-dk) .and. .not.is_if(l,i,j,k)) cycle

                    ! Shared compressive shock sensor (P2) + isobaric contact gate (P3)
                    pL = q(l,i-di,j-dj,k-dk,neul)
                    pR = q(l,i   ,j   ,k   ,neul)
                    uL = q(l,i-di,j-dj,k-dk,inorm)
                    uR = q(l,i   ,j   ,k   ,inorm)
                    if(abs(pR - pL) > shock_pjump * min(pL, pR) .and. (uL - uR) > zero) cycle
                    if(thinc_contact_eps > zero)then
                       rL = max(q(l,i-di,j-dj,k-dk,1), smallr)
                       rR = max(q(l,i   ,j   ,k   ,1), smallr)
                       dp_rel = abs(pR - pL) / max(min(pL, pR), smallp_floor)
                       dr_rel = abs(rR - rL) / min(rL, rR)
                       if(dp_rel > thinc_contact_eps * dr_rel .and. dp_rel > 1.0d-6) cycle
                    endif

                    qL_muscl = q(l,i-di,j-dj,k-dk,n) + half*dq(l,i-di,j-dj,k-dk,n,idim)
                    qR_muscl = q(l,i   ,j   ,k   ,n) - half*dq(l,i   ,j   ,k   ,n,idim)

                    ! Full multidimensional shift (clamped inside [-0.5, +0.5]^ndim in eval_qq_face)
                    if(use_tt)then
                       dxL = half * q(l,i-di,j-dj,k-dk,2) * dtdx
                       dyL = half * q(l,i-di,j-dj,k-dk,3) * dtdy
                       dxR = half * q(l,i   ,j   ,k   ,2) * dtdx
                       dyR = half * q(l,i   ,j   ,k   ,3) * dtdy
#if NDIM>2
                       dzL = half * q(l,i-di,j-dj,k-dk,4) * dtdz
                       dzR = half * q(l,i   ,j   ,k   ,4) * dtdz
#else
                       dzL = zero; dzR = zero
#endif
                    else
                       dxL = zero; dyL = zero; dzL = zero
                       dxR = zero; dyR = zero; dzR = zero
                    endif

                    bv_best = abs(qR_muscl - qL_muscl)
                    picked_qq = .false.
                    qL_sh = qL_muscl; qR_sh = qR_muscl

                    if(is_if(l,i-di,j-dj,k-dk))then
                       call eval_qq_face(l,i-di,j-dj,k-dk, idim, +half, beta, c_d2(l,i-di,j-dj,k-dk), dxL,dyL,dzL, use_mw, qL_sp2,qL_sh2)
                    else
                       qL_sp2 = qL_muscl; qL_sh2 = qL_muscl
                    endif
                    if(is_if(l,i,j,k))then
                       call eval_qq_face(l,i,j,k, idim, -half, beta, c_d2(l,i,j,k), dxR,dyR,dzR, use_mw, qR_sp2,qR_sh2)
                    else
                       qR_sp2 = qR_muscl; qR_sh2 = qR_muscl
                    endif
                    bv_try = abs(qR_sp2 - qL_sp2)
                    if(bv_try < bv_best)then
                       picked_qq = .true.
                       if(n == 1) dens_face_qq(l,i,j,k,idim) = .true.
                       qL_sh = qL_sh2; qR_sh = qR_sh2
                    endif

                    if(picked_qq)then
                       restL = qm(l,i-di,j-dj,k-dk,n,idim) - qL_muscl
                       restR = qp(l,i   ,j   ,k   ,n,idim) - qR_muscl
                       if(use_tt)then
                          if(is_if(l,i-di,j-dj,k-dk))then
                             restL = restL + dxL*dq(l,i-di,j-dj,k-dk,n,1) + dyL*dq(l,i-di,j-dj,k-dk,n,2)
#if NDIM>2
                             restL = restL + dzL*dq(l,i-di,j-dj,k-dk,n,3)
#endif
                          endif
                          if(is_if(l,i,j,k))then
                             restR = restR + dxR*dq(l,i,j,k,n,1) + dyR*dq(l,i,j,k,n,2)
#if NDIM>2
                             restR = restR + dzR*dq(l,i,j,k,n,3)
#endif
                          endif
                       endif
                       newL = qL_sh + restL
                       newR = qR_sh + restR

                       if(n == 1)then
                          if(newL < smallr) newL = q(l,i-di,j-dj,k-dk,1)
                          if(newR < smallr) newR = q(l,i   ,j   ,k   ,1)
                          qm(l,i-di,j-dj,k-dk,n,idim) = newL
                          qp(l,i   ,j   ,k   ,n,idim) = newR
                       else if(n == neul)then
                          if(newL >= smallp_floor .and. newR >= smallp_floor)then
                             qm(l,i-di,j-dj,k-dk,n,idim) = newL
                             qp(l,i   ,j   ,k   ,n,idim) = newR
                          endif
                       else
                          qm(l,i-di,j-dj,k-dk,n,idim) = newL
                          qp(l,i   ,j   ,k   ,n,idim) = newR
                       endif
                    endif
                 end do
              end do
           end do
        end do
     end do
  end do

contains

  pure subroutine solve_qq_d(bb, C_t, p_m, nx0,ny0,nz0, kxx0,kyy0,kzz0,kxy0,kxz0,kyz0, d_out, conv_out)
    real(dp),intent(in)::bb,C_t,p_m,nx0,ny0,nz0,kxx0,kyy0,kzz0,kxy0,kxz0,kyz0
    real(dp),intent(out)::d_out
    logical, intent(out)::conv_out
    integer::iit,iig,jjg,kkg
    real(dp)::fv,dfv,pv,tv,xx,yy,zz,sd
    d_out = atanh(max(-0.9999d0, min(0.9999d0, two*C_t - one))) / bb - p_m
    fv = one
    do iit = 1, 6
       fv = zero; dfv = zero
#if NDIM==2
       do jjg = 1, 2
          yy = gp(jjg)
          do iig = 1, 2
             xx = gp(iig)
             pv = nx0*xx + ny0*yy + half*(kxx0*xx*xx + kyy0*yy*yy) + kxy0*xx*yy
             tv = tanh(bb * (pv + d_out))
             fv  = fv  + w_vol * half * (one + tv)
             dfv = dfv + w_vol * half * bb * (one - tv*tv)
          end do
       end do
#else
       do kkg = 1, 2
          zz = gp(kkg)
          do jjg = 1, 2
             yy = gp(jjg)
             do iig = 1, 2
                xx = gp(iig)
                pv = nx0*xx + ny0*yy + nz0*zz &
                     & + half*(kxx0*xx*xx + kyy0*yy*yy + kzz0*zz*zz) &
                     & + kxy0*xx*yy + kxz0*xx*zz + kyz0*yy*zz
                tv = tanh(bb * (pv + d_out))
                fv  = fv  + w_vol * half * (one + tv)
                dfv = dfv + w_vol * half * bb * (one - tv*tv)
             end do
          end do
       end do
#endif
       fv = fv - C_t
       if(abs(fv) < 1.0d-10 .or. dfv <= 1.0d-14) exit
       sd = max(-two, min(two, fv / dfv))
       d_out = d_out - sd
    end do
    conv_out = (abs(fv) <= 1.0d-8)
  end subroutine solve_qq_d

  subroutine eval_qq_face(ll,ii,jj,kk, dir, fpos, bb, dd0, sdx,sdy,sdz, do_mw, q_sp_out, q_sh_out)
    integer, intent(in)::ll,ii,jj,kk,dir
    real(dp),intent(in)::fpos,bb,dd0,sdx,sdy,sdz
    logical, intent(in)::do_mw
    real(dp),intent(out)::q_sp_out,q_sh_out
    integer::a1,a2
    real(dp)::sum_sp,sum_sh,wsum_sp,wsum_sh,x0,y0,z0,x1,y1,z1,p0,p1,pr0,pr1,val0,val1,wt0,wt1
    real(dp)::qm0,dq0,nx0,ny0,nz0,kxx0,kyy0,kzz0,kxy0,kxz0,kyz0
    logical::mw_active

    qm0  = c_qmin(ll,ii,jj,kk); dq0  = c_dq(ll,ii,jj,kk)
    nx0  = c_nx(ll,ii,jj,kk);   ny0  = c_ny(ll,ii,jj,kk);  nz0  = c_nz(ll,ii,jj,kk)
    kxx0 = c_kxx(ll,ii,jj,kk);  kyy0 = c_kyy(ll,ii,jj,kk); kzz0 = c_kzz(ll,ii,jj,kk)
    kxy0 = c_kxy(ll,ii,jj,kk);  kxz0 = c_kxz(ll,ii,jj,kk); kyz0 = c_kyz(ll,ii,jj,kk)
    mw_active = do_mw .and. r_is_if(ll,ii,jj,kk)

    sum_sp  = zero; sum_sh  = zero
    wsum_sp = zero; wsum_sh = zero
#if NDIM==2
    do a1 = 1, 2
       if(dir == 1)then
          x0 = fpos;   y0 = gp(a1); z0 = zero
       else
          x0 = gp(a1); y0 = fpos;   z0 = zero
       endif
       p0   = nx0*x0 + ny0*y0 + half*(kxx0*x0*x0 + kyy0*y0*y0) + kxy0*x0*y0
       val0 = qm0 + dq0 * half*(one + tanh(bb*(p0 + dd0)))
       if(mw_active)then
          pr0 = r_nx(ll,ii,jj,kk)*x0 + r_ny(ll,ii,jj,kk)*y0 &
               & + half*(r_kxx(ll,ii,jj,kk)*x0*x0 + r_kyy(ll,ii,jj,kk)*y0*y0) + r_kxy(ll,ii,jj,kk)*x0*y0
          wt0 = w_face * max(r_qmin(ll,ii,jj,kk) + r_dq(ll,ii,jj,kk)*half*(one + tanh(beta*(pr0 + r_d(ll,ii,jj,kk)))), smallr)
       else
          wt0 = w_face
       endif
       sum_sp  = sum_sp  + wt0 * val0
       wsum_sp = wsum_sp + wt0

       if(use_tt)then
          x1 = max(-half, min(half, x0 - sdx))
          y1 = max(-half, min(half, y0 - sdy))
          p1   = nx0*x1 + ny0*y1 + half*(kxx0*x1*x1 + kyy0*y1*y1) + kxy0*x1*y1
          val1 = qm0 + dq0 * half*(one + tanh(bb*(p1 + dd0)))
          if(mw_active)then
             pr1 = r_nx(ll,ii,jj,kk)*x1 + r_ny(ll,ii,jj,kk)*y1 &
                  & + half*(r_kxx(ll,ii,jj,kk)*x1*x1 + r_kyy(ll,ii,jj,kk)*y1*y1) + r_kxy(ll,ii,jj,kk)*x1*y1
             wt1 = w_face * max(r_qmin(ll,ii,jj,kk) + r_dq(ll,ii,jj,kk)*half*(one + tanh(beta*(pr1 + r_d(ll,ii,jj,kk)))), smallr)
          else
             wt1 = w_face
          endif
          sum_sh  = sum_sh  + wt1 * val1
          wsum_sh = wsum_sh + wt1
       endif
    end do
#else
    do a2 = 1, 2
       do a1 = 1, 2
          if(dir == 1)then
             x0 = fpos;   y0 = gp(a1); z0 = gp(a2)
          else if(dir == 2)then
             x0 = gp(a1); y0 = fpos;   z0 = gp(a2)
          else
             x0 = gp(a1); y0 = gp(a2); z0 = fpos
          endif
          p0 = nx0*x0 + ny0*y0 + nz0*z0 &
               & + half*(kxx0*x0*x0 + kyy0*y0*y0 + kzz0*z0*z0) &
               & + kxy0*x0*y0 + kxz0*x0*z0 + kyz0*y0*z0
          val0 = qm0 + dq0 * half*(one + tanh(bb*(p0 + dd0)))
          if(mw_active)then
             pr0 = r_nx(ll,ii,jj,kk)*x0 + r_ny(ll,ii,jj,kk)*y0 + r_nz(ll,ii,jj,kk)*z0 &
                  & + half*(r_kxx(ll,ii,jj,kk)*x0*x0 + r_kyy(ll,ii,jj,kk)*y0*y0 + r_kzz(ll,ii,jj,kk)*z0*z0) &
                  & + r_kxy(ll,ii,jj,kk)*x0*y0 + r_kxz(ll,ii,jj,kk)*x0*z0 + r_kyz(ll,ii,jj,kk)*y0*z0
             wt0 = w_face * max(r_qmin(ll,ii,jj,kk) + r_dq(ll,ii,jj,kk)*half*(one + tanh(beta*(pr0 + r_d(ll,ii,jj,kk)))), smallr)
          else
             wt0 = w_face
          endif
          sum_sp  = sum_sp  + wt0 * val0
          wsum_sp = wsum_sp + wt0

          if(use_tt)then
             x1 = max(-half, min(half, x0 - sdx))
             y1 = max(-half, min(half, y0 - sdy))
             z1 = max(-half, min(half, z0 - sdz))
             p1 = nx0*x1 + ny0*y1 + nz0*z1 &
                  & + half*(kxx0*x1*x1 + kyy0*y1*y1 + kzz0*z1*z1) &
                  & + kxy0*x1*y1 + kxz0*x1*z1 + kyz0*y1*z1
             val1 = qm0 + dq0 * half*(one + tanh(bb*(p1 + dd0)))
             if(mw_active)then
                pr1 = r_nx(ll,ii,jj,kk)*x1 + r_ny(ll,ii,jj,kk)*y1 + r_nz(ll,ii,jj,kk)*z1 &
                     & + half*(r_kxx(ll,ii,jj,kk)*x1*x1 + r_kyy(ll,ii,jj,kk)*y1*y1 + r_kzz(ll,ii,jj,kk)*z1*z1) &
                     & + r_kxy(ll,ii,jj,kk)*x1*y1 + r_kxz(ll,ii,jj,kk)*x1*z1 + r_kyz(ll,ii,jj,kk)*y1*z1
                wt1 = w_face * max(r_qmin(ll,ii,jj,kk) + r_dq(ll,ii,jj,kk)*half*(one + tanh(beta*(pr1 + r_d(ll,ii,jj,kk)))), smallr)
             else
                wt1 = w_face
             endif
             sum_sh  = sum_sh  + wt1 * val1
             wsum_sh = wsum_sh + wt1
          endif
       end do
    end do
#endif
    q_sp_out = sum_sp / wsum_sp
    if(use_tt)then
       q_sh_out = sum_sh / wsum_sh
    else
       q_sh_out = q_sp_out
    endif
  end subroutine eval_qq_face

end subroutine apply_thinc_qq_bvd
#endif
