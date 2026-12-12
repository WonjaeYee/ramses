! ---------------------------------------------------------------
!  MAG_UNSPLIT Unsplit second order Godunov integrator for
!              polytropic magnetized gas dynamics using
!              MUSCL-HANCOCK scheme
!              with various Riemann solvers and slope limiters.
!              The sheme follows closely the paper by
!              Londrillo & Del Zanna ApJ 2000, 530, 508,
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
!
!  uin = (\rho, \rho u, \rho v, \rho w, Etot, A, B, C)
!  the hydro variable are cell-centered
!  whereas the magnetic field B=(A,B,C) are face-centered.
!  Note that here we have 3 components for v and B whatever ndim.
!
!  This routine was written by Sebastien Fromang and Patrick Hennebelle
! ----------------------------------------------------------------
subroutine mag_unsplit(uin,gravin,flux,emfx,emfy,emfz,tmp,dx,dy,dz,dt,ngrid)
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
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar+3)::uin
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:ndim)::gravin

  ! Output fluxes
  real(dp),dimension(1:nvector,if1:if2,jf1:jf2,kf1:kf2,1:nvar,1:ndim)::flux
  real(dp),dimension(1:nvector,if1:if2,jf1:jf2,kf1:kf2,1:2   ,1:ndim)::tmp

  ! Output electromotive force
  REAL(dp),DIMENSION(1:nvector,1:3,1:3,1:3)::emfx
  REAL(dp),DIMENSION(1:nvector,1:3,1:3,1:3)::emfy
  REAL(dp),DIMENSION(1:nvector,1:3,1:3,1:3)::emfz

  ! Primitive variables
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar),save::qin
  real(dp),dimension(1:nvector,iu1:iu2+1,ju1:ju2+1,ku1:ku2+1,1:3),save::bf

  ! Cell-centered slopes
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim),save::dq

  ! Face-centered slopes
  REAL(dp),DIMENSION(1:nvector,iu1:iu2+1,ju1:ju2+1,ku1:ku2+1,1:3,1:ndim),save::dbf

  ! Face-averaged left and right state arrays
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim),save::qm
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim),save::qp

  ! Edge-averaged left-right and top-bottom state arrays
  REAL(dp),DIMENSION(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:3),save::qRT
  REAL(dp),DIMENSION(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:3),save::qRB
  REAL(dp),DIMENSION(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:3),save::qLT
  REAL(dp),DIMENSION(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:3),save::qLB

  ! Intermediate fluxes
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar),save::fx
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:2   ),save::tx
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2)       ,save::emf

  ! Local scalar variables
  integer::i,j,k,l,ivar
  integer::ilo,ihi,jlo,jhi,klo,khi

  ilo=MIN(1,iu1+2); ihi=MAX(1,iu2-2)
  jlo=MIN(1,ju1+2); jhi=MAX(1,ju2-2)
  klo=MIN(1,ku1+2); khi=MAX(1,ku2-2)

  ! Translate to primative variables, compute sound speeds
  call ctoprim(uin,qin,bf,gravin,dt,ngrid)

  ! Compute TVD slopes
  call uslope(qin,dq,bf,dbf,dx,dt,ngrid)

  ! Optional characteristic-variable slope limiting on (rho, u_n, P)
  if(char_limit)then
     call uslope_char_mhd(qin,dq,ngrid)
  endif

  ! Compute 3D traced-states in all three directions
#if NDIM==1
     call trace1d(qin   ,dq    ,qm,qp                ,dx      ,dt,ngrid)
#endif
#if NDIM==2
     call trace2d(qin,bf,dq,dbf,qm,qp,qRT,qRB,qLT,qLB,dx,dy   ,dt,ngrid)
#endif
#if NDIM==3
     call trace3d(qin,bf,dq,dbf,qm,qp,qRT,qRB,qLT,qLB,dx,dy,dz,dt,ngrid)
#endif

  ! Optional face-wise 1D THINC-BVD or multidimensional THINC/QQ-BVD (preserves CT div(B)=0)
  if(thinc_bvd)then
#if NDIM>1
     if(thinc_qq)then
        call apply_thinc_qq_bvd_mhd(qin,dq,qm,qp,dx,dy,dz,dt,ngrid)
     else
        call apply_thinc_bvd_mhd(qin,dq,qm,qp,dx,dy,dz,dt,ngrid)
     endif
#else
     call apply_thinc_bvd_mhd(qin,dq,qm,qp,dx,dy,dz,dt,ngrid)
#endif
  endif

#ifdef RTZ
  ! Consistent multi-fluid advection: the targets of the cells (CMA in cmpflxm)
  if(ps_active)call ps_cma_cell_targets(qin,ngrid)
#endif

  ! Solve for 1D flux in X direction
  call cmpflxm(qm,iu1+1,iu2+1,ju1  ,ju2  ,ku1  ,ku2  , &
       &       qp,iu1  ,iu2  ,ju1  ,ju2  ,ku1  ,ku2  , &
       &          if1  ,if2  ,jlo  ,jhi  ,klo  ,khi  , 2,3,4,6,7,8,fx,tx,ngrid)
  ! Save flux in output array
  do k=klo,khi
  do j=jlo,jhi
  do i=if1,if2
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
       &          ilo  ,ihi  ,jf1  ,jf2  ,klo  ,khi  , 3,2,4,7,6,8,fx,tx,ngrid)
  ! Save flux in output array
  do k=klo,khi
  do j=jf1,jf2
  do i=ilo,ihi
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
#if NDIM==3
  call cmpflxm(qm,iu1  ,iu2  ,ju1  ,ju2  ,ku1+1,ku2+1, &
       &       qp,iu1  ,iu2  ,ju1  ,ju2  ,ku1  ,ku2  , &
       &          ilo  ,ihi  ,jlo  ,jhi  ,kf1  ,kf2  , 4,2,3,8,6,7,fx,tx,ngrid)
  ! Save flux in output array
  do k=kf1,kf2
  do j=jlo,jhi
  do i=ilo,ihi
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

#if NDIM>1
  ! Solve for EMF in Z direction
  CALL cmp_mag_flx(qRT,iu1+1,iu2+1,ju1+1,ju2+1,ku1  ,ku2  , &
       &           qRB,iu1+1,iu2+1,ju1  ,ju2  ,ku1  ,ku2  , &
       &           qLT,iu1  ,iu2  ,ju1+1,ju2+1,ku1  ,ku2  , &
       &           qLB,iu1  ,iu2  ,ju1  ,ju2  ,ku1  ,ku2  , &
       &               if1  ,if2  ,jf1  ,jf2  ,klo  ,khi  , 2,3,4,6,7,8,emf,ngrid)
 ! Save vector in output array
  do k=klo,khi
  do j=jf1,jf2
  do i=if1,if2
     do l=1,ngrid
        emfz(l,i,j,k)=emf(l,i,j,k)*dt/dx
     end do
  end do
  end do
  end do
#if NDIM==2
  do k=2,2
  do j=jf1,jf2
  do i=if1,if2
     do l=1,ngrid
        emfz(l,i,j,k)=emf(l,i,j,k-1)*dt/dx
     end do
  end do
  end do
  end do
#endif
#endif

#if NDIM>2
  ! Solve for EMF in Y direction
  CALL cmp_mag_flx(qRT,iu1+1,iu2+1,ju1,ju2,ku1+1,ku2+1, &
       &           qLT,iu1  ,iu2  ,ju1,ju2,ku1+1,ku2+1, &
       &           qRB,iu1+1,iu2+1,ju1,ju2,ku1  ,ku2  , &
       &           qLB,iu1  ,iu2  ,ju1,ju2,ku1  ,ku2  , &
       &               if1  ,if2  ,jlo,jhi,kf1  ,kf2  , 4,2,3,8,6,7,emf,ngrid)
  ! Save vector in output array
  do k=kf1,kf2
  do j=jlo,jhi
  do i=if1,if2
     do l=1,ngrid
        emfy(l,i,j,k)=emf(l,i,j,k)*dt/dx
     end do
  end do
  end do
  end do
  ! Solve for EMF in X direction
  CALL cmp_mag_flx(qRT,iu1,iu2,ju1+1,ju2+1,ku1+1,ku2+1, &
       &           qRB,iu1,iu2,ju1+1,ju2+1,ku1  ,ku2  , &
       &           qLT,iu1,iu2,ju1  ,ju2  ,ku1+1,ku2+1, &
       &           qLB,iu1,iu2,ju1  ,ju2  ,ku1  ,ku2  , &
       &               ilo,ihi,jf1  ,jf2  ,kf1  ,kf2  , 3,4,2,7,8,6,emf,ngrid)
  ! Save vector in output array
  do k=kf1,kf2
  do j=jf1,jf2
  do i=ilo,ihi
     do l=1,ngrid
        emfx(l,i,j,k)=emf(l,i,j,k)*dt/dx
     end do
  end do
  end do
  end do
#endif

end subroutine mag_unsplit
!###########################################################
!###########################################################
!###########################################################
!###########################################################
#if NDIM==1
SUBROUTINE  trace1d(q,dq,qm,qp,dx,dt,ngrid)
  USE amr_parameters
  USE hydro_parameters
  USE const
  IMPLICIT NONE

  INTEGER ::ngrid
  REAL(dp)::dx,dt

  REAL(dp),DIMENSION(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar)::q
  REAL(dp),DIMENSION(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim)::dq
  REAL(dp),DIMENSION(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim)::qm
  REAL(dp),DIMENSION(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim)::qp

  ! declare local variables
  INTEGER ::i, j, k, l, n
#if NENER>0
  INTEGER ::irad
#endif
  INTEGER ::ilo,ihi,jlo,jhi,klo,khi
  INTEGER ::ir, iu, iv, iw, ip, iA, iB, iC
  REAL(dp)::dtdx
  REAL(dp)::r, u, v, w, p, A, B, C
  REAL(dp)::drx, dux, dvx, dwx, dpx, dAx, dBx, dCx
  REAL(dp)::sr0, su0=0, sv0=0, sw0=0, sp0, sA0, sB0, sC0
#if NENER>0
  real(dp),dimension(1:nener)::e, dex, se0
#endif

  dtdx = dt/dx

  ilo=MIN(1,iu1+1); ihi=MAX(1,iu2-1)
  jlo=MIN(1,ju1+1); jhi=MAX(1,ju2-1)
  klo=MIN(1,ku1+1); khi=MAX(1,ku2-1)
  ir = 1; iu = 2; iv = 3 ; iw = 4 ; ip = 5; iA = 6; iB = 7; iC = 8

  DO k = klo, khi
     DO j = jlo, jhi
        DO i = ilo, ihi
           DO l = 1, ngrid

              ! Cell centered values
              r = q(l,i,j,k,ir)
              u = q(l,i,j,k,iu)
              v = q(l,i,j,k,iv)
              w = q(l,i,j,k,iw)
              p = q(l,i,j,k,ip)
              A = q(l,i,j,k,iA)
              B = q(l,i,j,k,iB)
              C = q(l,i,j,k,iC)
#if NENER>0
              do irad=1,nener
                 e(irad) = q(l,i,j,k,iC+irad)
              end do
#endif

              ! TVD slopes in X direction
              drx = half*dq(l,i,j,k,ir,1)
              dux = half*dq(l,i,j,k,iu,1)
              dvx = half*dq(l,i,j,k,iv,1)
              dwx = half*dq(l,i,j,k,iw,1)
              dpx = half*dq(l,i,j,k,ip,1)
              dBx = half*dq(l,i,j,k,iB,1)
              dCx = half*dq(l,i,j,k,iC,1)
#if NENER>0
              do irad=1,nener
                 dex(irad) = half*dq(l,i,j,k,iC+irad,1)
              end do
#endif

              ! Source terms (including transverse derivatives)
              sr0 = -u*drx-r*dux
              if(ischeme.ne.1)then
              su0 = -u*dux-(dpx+B*dBx+C*dCx)/r
              sv0 = -u*dvx+(A*dBx)/r
              sw0 = -u*dwx+(A*dCx)/r
              endif
              sp0 = -u*dpx-gamma*p*dux
              sB0 = -u*dBx+A*dvx-B*dux
              sC0 = -u*dCx+A*dwx-C*dux
#if NENER>0
              do irad=1,nener
                 su0 = su0 - (dex(irad))/r
                 se0(irad) = -u*dex(irad) &
                      & - (dux)*gamma_rad(irad)*e(irad)
              end do
#endif

              ! Cell-centered predicted states
              r = r + sr0*dtdx
              u = u + su0*dtdx
              v = v + sv0*dtdx
              w = w + sw0*dtdx
              p = p + sp0*dtdx
              B = B + sB0*dtdx
              C = C + sC0*dtdx
#if NENER>0
              do irad=1,nener
                 e(irad)=e(irad)+se0(irad)*dtdx
              end do
#endif

              ! Right state at left interface
              qp(l,i,j,k,ir,1) = r - drx
              qp(l,i,j,k,iu,1) = u - dux
              qp(l,i,j,k,iv,1) = v - dvx
              qp(l,i,j,k,iw,1) = w - dwx
              qp(l,i,j,k,ip,1) = p - dpx
              qp(l,i,j,k,iA,1) = A
              qp(l,i,j,k,iB,1) = B - dBx
              qp(l,i,j,k,iC,1) = C - dCx
              if (qp(l,i,j,k,ir,1)<smallr) qp(l,i,j,k,ir,1)=r
#if NENER>0
              do irad=1,nener
                 qp(l,i,j,k,iC+irad,1) = e(irad) - dex(irad)
              end do
#endif

              ! Left state at right interface
              qm(l,i,j,k,ir,1) = r + drx
              qm(l,i,j,k,iu,1) = u + dux
              qm(l,i,j,k,iv,1) = v + dvx
              qm(l,i,j,k,iw,1) = w + dwx
              qm(l,i,j,k,ip,1) = p + dpx
              qm(l,i,j,k,iA,1) = A
              qm(l,i,j,k,iB,1) = B + dBx
              qm(l,i,j,k,iC,1) = C + dCx
              if (qm(l,i,j,k,ir,1)<smallr) qm(l,i,j,k,ir,1)=r
#if NENER>0
              do irad=1,nener
                 qm(l,i,j,k,iC+irad,1) = e(irad) + dex(irad)
              end do
#endif
           END DO
        END DO
     END DO
  END DO

  ! passive scalars
#if NVAR>NHYDRO+NENER
  DO n = 9+nener, nvar
     DO k = klo, khi
        DO j = jlo, jhi
           DO i = ilo, ihi
              DO l = 1, ngrid
                 a   = q(l,i,j,k,n )           ! Cell centered values
                 u   = q(l,i,j,k,iu)
                 dax = half * dq(l,i,j,k,n,1)  ! TVD slope
                 sa0 = -u*dax                  ! Source terms
                 a   = a + sa0*dtdx            ! Predicted state
                 qp(l,i,j,k,n,1) = a - dax     ! Right state
                 qm(l,i,j,k,n,1) = a + dax     ! Left state
              END DO
           END DO
        END DO
     END DO
  END DO
#endif

END SUBROUTINE trace1d
#endif
!###########################################################
!###########################################################
!###########################################################
!###########################################################
#if NDIM==2
SUBROUTINE trace2d(q,bf,dq,dbf,qm,qp,qRT,qRB,qLT,qLB,dx,dy,dt,ngrid)
  USE amr_parameters
  USE hydro_parameters
  USE const
  IMPLICIT NONE

  INTEGER ::ngrid
  REAL(dp)::dx, dy, dt

  REAL(dp),DIMENSION(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar)::q
  REAL(dp),DIMENSION(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim)::dq
  REAL(dp),DIMENSION(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim)::qm
  REAL(dp),DIMENSION(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim)::qp

  REAL(dp),DIMENSION(1:nvector,iu1:iu2+1,ju1:ju2+1,ku1:ku2+1,1:3)::bf
  REAL(dp),DIMENSION(1:nvector,iu1:iu2+1,ju1:ju2+1,ku1:ku2+1,1:3,1:ndim)::dbf

  REAL(dp),DIMENSION(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:3)::qRT
  REAL(dp),DIMENSION(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:3)::qRB
  REAL(dp),DIMENSION(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:3)::qLT
  REAL(dp),DIMENSION(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:3)::qLB

  ! Declare local variables
  REAL(dp),DIMENSION(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2),save::Ez
  INTEGER ::i, j, k, l
  INTEGER ::ilo,ihi,jlo,jhi,klo,khi
  INTEGER ::ir, iu, iv, iw, ip, iA, iB, iC
  REAL(dp)::dtdx, dtdy, smallp
  REAL(dp)::r, u, v, w, p, A, B, C
  REAL(dp)::ELL, ELR, ERL, ERR
  REAL(dp)::drx, dux, dvx, dwx, dpx, dBx, dCx
  REAL(dp)::dry, duy, dvy, dwy, dpy, dAy, dCy
  REAL(dp)::sr0, su0=0, sv0=0, sw0=0, sp0, sC0
  REAL(dp)::AL, AR, BL, BR
  REAL(dp)::dALy, dARy, dBLx, dBRx
  REAL(DP)::sAL0, sAR0, sBL0, sBR0
#if NENER>0
  INTEGER::irad
  REAL(dp),dimension(1:nener)::e, dex, dey, se0
#endif
#if NVAR>NHYDRO+NENER
  INTEGER::n
#endif

  dtdx = dt/dx
  dtdy = dt/dy
  smallp = smallr*smallc**2/gamma

  ilo=MIN(1,iu1+1); ihi=MAX(1,iu2-1)
  jlo=MIN(1,ju1+1); jhi=MAX(1,ju2-1)
  klo=MIN(1,ku1+1); khi=MAX(1,ku2-1)
  ir=1; iu=2; iv=3; iw=4; ip=5; ia=6; ib=7; ic=8

  DO k = klo, ku2
     DO j = jlo, ju2
        DO i = ilo, iu2
           DO l = 1, ngrid
              u = 0.25*(q(l,i-1,j-1,k,iu)+q(l,i-1,j,k,iu)+q(l,i,j-1,k,iu)+q(l,i,j,k,iu))
              v = 0.25*(q(l,i-1,j-1,k,iv)+q(l,i-1,j,k,iv)+q(l,i,j-1,k,iv)+q(l,i,j,k,iv))
              A = 0.5*(bf(l,i,j-1,k,1)+bf(l,i,j,k,1))
              B = 0.5*(bf(l,i-1,j,k,2)+bf(l,i,j,k,2))
              Ez(l,i,j,k)=u*B-v*A
           END DO
        END DO
     END DO
  END DO

  DO k = klo, khi
     DO j = jlo, jhi
        DO i = ilo, ihi
           DO l = 1, ngrid

              ! Cell centered values
              r =    q(l,i,j,k,ir)
              u =    q(l,i,j,k,iu)
              v =    q(l,i,j,k,iv)
              w =    q(l,i,j,k,iw)
              p =    q(l,i,j,k,ip)
              A =    q(l,i,j,k,iA)
              B =    q(l,i,j,k,iB)
              C =    q(l,i,j,k,iC)
#if NENER>0
              do irad=1,nener
                 e(irad) = q(l,i,j,k,iC+irad)
              end do
#endif

              ! Face centered variables
              AL =  bf(l,i  ,j  ,k,1)
              AR =  bf(l,i+1,j  ,k,1)
              BL =  bf(l,i  ,j  ,k,2)
              BR =  bf(l,i  ,j+1,k,2)

              ! Cell centered TVD slopes in X direction
              drx = half * dq(l,i,j,k,ir,1)
              dux = half * dq(l,i,j,k,iu,1)
              dvx = half * dq(l,i,j,k,iv,1)
              dwx = half * dq(l,i,j,k,iw,1)
              dpx = half * dq(l,i,j,k,ip,1)
              dBx = half * dq(l,i,j,k,iB,1)
              dCx = half * dq(l,i,j,k,iC,1)
#if NENER>0
              do irad=1,nener
                 dex(irad) = half*dq(l,i,j,k,iC+irad,1)
              end do
#endif

              ! Cell centered TVD slopes in Y direction
              dry = half * dq(l,i,j,k,ir,2)
              duy = half * dq(l,i,j,k,iu,2)
              dvy = half * dq(l,i,j,k,iv,2)
              dwy = half * dq(l,i,j,k,iw,2)
              dpy = half * dq(l,i,j,k,ip,2)
              dAy = half * dq(l,i,j,k,iA,2)
              dCy = half * dq(l,i,j,k,iC,2)
#if NENER>0
              do irad=1,nener
                 dey(irad) = half*dq(l,i,j,k,iC+irad,2)
              end do
#endif

              ! Face centered TVD slopes in transverse direction
              dALy = half * dbf(l,i  ,j  ,k,1,1)
              dARy = half * dbf(l,i+1,j  ,k,1,1)
              dBLx = half * dbf(l,i  ,j  ,k,2,1)
              dBRx = half * dbf(l,i  ,j+1,k,2,1)

              ! Edge centered electric field Ez = uB-vA
              ELL = Ez(l,i  ,j  ,k)
              ELR = Ez(l,i  ,j+1,k)
              ERL = Ez(l,i+1,j  ,k)
              ERR = Ez(l,i+1,j+1,k)

              ! Face-centered predicted states
              sAL0 = +(ELR-ELL)*dtdy*half
              sAR0 = +(ERR-ERL)*dtdy*half
              sBL0 = -(ERL-ELL)*dtdx*half
              sBR0 = -(ERR-ELR)*dtdx*half

              AL = AL + sAL0
              AR = AR + sAR0
              BL = BL + sBL0
              BR = BR + sBR0

              ! Source terms (including transverse derivatives)
              sr0 = (-u*drx-dux*r)*dtdx + (-v*dry-dvy*r)*dtdy
              if(ischeme.ne.1)then
              su0 = (-u*dux-(dpx+B*dBx+C*dCx)/r)*dtdx + (-v*duy+B*dAy/r)*dtdy
              sv0 = (-u*dvx+A*dBx/r)*dtdx + (-v*dvy-(dpy+A*dAy+C*dCy)/r)*dtdy
              sw0 = (-u*dwx+A*dCx/r)*dtdx + (-v*dwy+B*dCy/r)*dtdy
              endif
              sp0 = (-u*dpx-dux*gamma*p)*dtdx + (-v*dpy-dvy*gamma*p)*dtdy
              sC0 = (-u*dCx-C*dux+A*dwx)*dtdx + (-v*dCy-C*dvy+B*dwy)*dtdy
#if NENER>0
              do irad=1,nener
                 su0 = su0 - (dex(irad))/r*dtdx
                 sv0 = sv0 - (dey(irad))/r*dtdy
                 se0(irad) = -u*dex(irad)*dtdx-v*dey(irad)*dtdy &
                      & - (dux*dtdx+dvy*dtdy)*gamma_rad(irad)*e(irad)
              end do
#endif
              ! Cell-centered predicted states
              r = r + sr0
              u = u + su0
              v = v + sv0
              w = w + sw0
              p = p + sp0
              C = C + sC0
              A = 0.5*(AL+AR)
              B = 0.5*(BL+BR)
#if NENER>0
              do irad=1,nener
                 e(irad)=e(irad)+se0(irad)
              end do
#endif
              ! Face averaged right state at left interface
              qp(l,i,j,k,ir,1) = r - drx
              qp(l,i,j,k,iu,1) = u - dux
              qp(l,i,j,k,iv,1) = v - dvx
              qp(l,i,j,k,iw,1) = w - dwx
              qp(l,i,j,k,ip,1) = p - dpx
              qp(l,i,j,k,iA,1) = AL
              qp(l,i,j,k,iB,1) = B - dBx
              qp(l,i,j,k,iC,1) = C - dCx
              if (qp(l,i,j,k,ir,1)<smallr) qp(l,i,j,k,ir,1)=r
              qp(l,i,j,k,ip,1) = MAX(smallp, qp(l,i,j,k,ip,1))
#if NENER>0
              do irad=1,nener
                 qp(l,i,j,k,iC+irad,1) = e(irad) - dex(irad)
              end do
#endif
              ! Face averaged left state at right interface
              qm(l,i,j,k,ir,1) = r + drx
              qm(l,i,j,k,iu,1) = u + dux
              qm(l,i,j,k,iv,1) = v + dvx
              qm(l,i,j,k,iw,1) = w + dwx
              qm(l,i,j,k,ip,1) = p + dpx
              qm(l,i,j,k,iA,1) = AR
              qm(l,i,j,k,iB,1) = B + dBx
              qm(l,i,j,k,iC,1) = C + dCx
              if (qm(l,i,j,k,ir,1)<smallr) qm(l,i,j,k,ir,1)=r
              qm(l,i,j,k,ip,1) = MAX(smallp, qm(l,i,j,k,ip,1))
#if NENER>0
              do irad=1,nener
                 qm(l,i,j,k,iC+irad,1) = e(irad) + dex(irad)
              end do
#endif
              ! Face averaged top state at bottom interface
              qp(l,i,j,k,ir,2) = r - dry
              qp(l,i,j,k,iu,2) = u - duy
              qp(l,i,j,k,iv,2) = v - dvy
              qp(l,i,j,k,iw,2) = w - dwy
              qp(l,i,j,k,ip,2) = p - dpy
              qp(l,i,j,k,iA,2) = A - dAy
              qp(l,i,j,k,iB,2) = BL
              qp(l,i,j,k,iC,2) = C - dCy
              if (qp(l,i,j,k,ir,2)<smallr) qp(l,i,j,k,ir,2)=r
              qp(l,i,j,k,ip,2) = MAX(smallp, qp(l,i,j,k,ip,2))
#if NENER>0
              do irad=1,nener
                 qp(l,i,j,k,iC+irad,2) = e(irad) - dey(irad)
              end do
#endif
              ! Face averaged bottom state at top interface
              qm(l,i,j,k,ir,2) = r + dry
              qm(l,i,j,k,iu,2) = u + duy
              qm(l,i,j,k,iv,2) = v + dvy
              qm(l,i,j,k,iw,2) = w + dwy
              qm(l,i,j,k,ip,2) = p + dpy
              qm(l,i,j,k,iA,2) = A + dAy
              qm(l,i,j,k,iB,2) = BR
              qm(l,i,j,k,iC,2) = C + dCy
              if (qm(l,i,j,k,ir,2)<smallr) qm(l,i,j,k,ir,2)=r
              qm(l,i,j,k,ip,2) = MAX(smallp, qm(l,i,j,k,ip,2))
#if NENER>0
              do irad=1,nener
                 qm(l,i,j,k,iC+irad,2) = e(irad) + dey(irad)
              end do
#endif
              ! Edge averaged right-top corner state (RT->LL)
              qRT(l,i,j,k,ir,3) = r + (+drx+dry)
              qRT(l,i,j,k,iu,3) = u + (+dux+duy)
              qRT(l,i,j,k,iv,3) = v + (+dvx+dvy)
              qRT(l,i,j,k,iw,3) = w + (+dwx+dwy)
              qRT(l,i,j,k,ip,3) = p + (+dpx+dpy)
              qRT(l,i,j,k,iC,3) = C + (+dCx+dCy)
              qRT(l,i,j,k,iA,3) = AR+ (   +dARy)
              qRT(l,i,j,k,iB,3) = BR+ (+dBRx   )
              if (qRT(l,i,j,k,ir,3)<smallr) qRT(l,i,j,k,ir,3)=r
              qRT(l,i,j,k,ip,3) = MAX(smallp, qRT(l,i,j,k,ip,3))
#if NENER>0
              do irad=1,nener
                 qRT(l,i,j,k,iC+irad,3) = e(irad) + (+dex(irad)+dey(irad))
              end do
#endif
              ! Edge averaged right-bottom corner state (RB->LR)
              qRB(l,i,j,k,ir,3) = r + (+drx-dry)
              qRB(l,i,j,k,iu,3) = u + (+dux-duy)
              qRB(l,i,j,k,iv,3) = v + (+dvx-dvy)
              qRB(l,i,j,k,iw,3) = w + (+dwx-dwy)
              qRB(l,i,j,k,ip,3) = p + (+dpx-dpy)
              qRB(l,i,j,k,iC,3) = C + (+dCx-dCy)
              qRB(l,i,j,k,iA,3) = AR+ (   -dARy)
              qRB(l,i,j,k,iB,3) = BL+ (+dBLx   )
              if (qRB(l,i,j,k,ir,3)<smallr) qRB(l,i,j,k,ir,3)=r
              qRB(l,i,j,k,ip,3) = MAX(smallp, qRB(l,i,j,k,ip,3))
#if NENER>0
              do irad=1,nener
                 qRB(l,i,j,k,iC+irad,3) = e(irad) + (+dex(irad)-dey(irad))
              end do
#endif
              ! Edge averaged left-top corner state (LT->RL)
              qLT(l,i,j,k,ir,3) = r + (-drx+dry)
              qLT(l,i,j,k,iu,3) = u + (-dux+duy)
              qLT(l,i,j,k,iv,3) = v + (-dvx+dvy)
              qLT(l,i,j,k,iw,3) = w + (-dwx+dwy)
              qLT(l,i,j,k,ip,3) = p + (-dpx+dpy)
              qLT(l,i,j,k,iC,3) = C + (-dCx+dCy)
              qLT(l,i,j,k,iA,3) = AL+ (   +dALy)
              qLT(l,i,j,k,iB,3) = BR+ (-dBRx   )
              if (qLT(l,i,j,k,ir,3)<smallr) qLT(l,i,j,k,ir,3)=r
              qLT(l,i,j,k,ip,3) = MAX(smallp, qLT(l,i,j,k,ip,3))
#if NENER>0
              do irad=1,nener
                 qLT(l,i,j,k,iC+irad,3) = e(irad) + (-dex(irad)+dey(irad))
              end do
#endif
              ! Edge averaged left-bottom corner state (LB->RR)
              qLB(l,i,j,k,ir,3) = r + (-drx-dry)
              qLB(l,i,j,k,iu,3) = u + (-dux-duy)
              qLB(l,i,j,k,iv,3) = v + (-dvx-dvy)
              qLB(l,i,j,k,iw,3) = w + (-dwx-dwy)
              qLB(l,i,j,k,ip,3) = p + (-dpx-dpy)
              qLB(l,i,j,k,iC,3) = C + (-dCx-dCy)
              qLB(l,i,j,k,iA,3) = AL+ (   -dALy)
              qLB(l,i,j,k,iB,3) = BL+ (-dBLx   )
              if (qLB(l,i,j,k,ir,3)<smallr) qLB(l,i,j,k,ir,3)=r
              qLB(l,i,j,k,ip,3) = MAX(smallp, qLB(l,i,j,k,ip,3))
#if NENER>0
              do irad=1,nener
                 qLB(l,i,j,k,iC+irad,3) = e(irad) + (-dex(irad)-dey(irad))
              end do
#endif
           END DO
        END DO
     END DO
  END DO

#if NVAR>NHYDRO+NENER
  ! Passive scalars
  DO n = 9+nener, nvar
     DO k = klo, khi
        DO j = jlo, jhi
           DO i = ilo, ihi
              DO l = 1, ngrid
                 r   = q(l,i,j,k,n )              ! Cell centered values
                 u   = q(l,i,j,k,iu)
                 v   = q(l,i,j,k,iv)
                 drx = half * dq(l,i,j,k,n,1)     ! TVD slopes
                 dry = half * dq(l,i,j,k,n,2)
                 sr0 = -u*drx*dtdx -v*dry*dtdy    ! Source terms
                 r   = r + sr0                    ! Predicted state
                 qp(l,i,j,k,n,1) = r - drx        ! Right state
                 qm(l,i,j,k,n,1) = r + drx        ! Left state
                 qp(l,i,j,k,n,2) = r - dry        ! Top state
                 qm(l,i,j,k,n,2) = r + dry        ! Bottom state
              END DO
           END DO
        END DO
     END DO
  END DO
#endif

END SUBROUTINE trace2d
#endif
!###########################################################
!###########################################################
!###########################################################
!###########################################################
#if NDIM==3
SUBROUTINE trace3d(q,bf,dq,dbf,qm,qp,qRT,qRB,qLT,qLB,dx,dy,dz,dt,ngrid)
  USE amr_parameters
  USE hydro_parameters
  USE const
  IMPLICIT NONE

  INTEGER ::ngrid
  REAL(dp)::dx, dy, dz, dt

  REAL(dp),DIMENSION(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar)::q
  REAL(dp),DIMENSION(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim)::dq
  REAL(dp),DIMENSION(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim)::qm
  REAL(dp),DIMENSION(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim)::qp

  REAL(dp),DIMENSION(1:nvector,iu1:iu2+1,ju1:ju2+1,ku1:ku2+1,1:3)::bf
  REAL(dp),DIMENSION(1:nvector,iu1:iu2+1,ju1:ju2+1,ku1:ku2+1,1:3,1:ndim)::dbf

  REAL(dp),DIMENSION(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:3)::qRT
  REAL(dp),DIMENSION(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:3)::qRB
  REAL(dp),DIMENSION(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:3)::qLT
  REAL(dp),DIMENSION(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:3)::qLB

  ! Declare local variables
  REAL(dp),DIMENSION(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2),save::Ex
  REAL(dp),DIMENSION(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2),save::Ey
  REAL(dp),DIMENSION(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2),save::Ez

  INTEGER ::i, j, k, l
  INTEGER ::ilo,ihi,jlo,jhi,klo,khi
  INTEGER ::ir, iu, iv, iw, ip, iA, iB, iC
  REAL(dp)::dtdx, dtdy, dtdz, smallp
  REAL(dp)::r, u, v, w, p, A, B, C
  REAL(dp)::ELL, ELR, ERL, ERR
  REAL(dp)::FLL, FLR, FRL, FRR
  REAL(dp)::GLL, GLR, GRL, GRR
  REAL(dp)::drx, dux, dvx, dwx, dpx, dBx, dCx
  REAL(dp)::dry, duy, dvy, dwy, dpy, dAy, dCy
  REAL(dp)::drz, duz, dvz, dwz, dpz, dAz, dBz
  REAL(dp)::sr0, su0=0, sv0=0, sw0=0, sp0
  REAL(dp)::AL, AR, BL, BR, CL, CR
  REAL(dp)::dALy, dARy, dALz, dARz
  REAL(dp)::dBLx, dBRx, dBLz, dBRz
  REAL(dp)::dCLx, dCRx, dCLy, dCRy
  REAL(DP)::sAL0, sAR0, sBL0, sBR0, sCL0, sCR0
#if NENER>0
  real(dp),dimension(1:nener)::e, dex, dey, dez, se0
  integer ::irad
#endif
#if NVAR>NHYDRO+NENER
  integer ::n
#endif

  dtdx = dt/dx
  dtdy = dt/dy
  dtdz = dt/dz
  smallp = smallr*smallc**2/gamma

  ilo=MIN(1,iu1+1); ihi=MAX(1,iu2-1)
  jlo=MIN(1,ju1+1); jhi=MAX(1,ju2-1)
  klo=MIN(1,ku1+1); khi=MAX(1,ku2-1)
  ir=1; iu=2; iv=3; iw=4; ip=5; ia=6; ib=7; ic=8

  DO k = klo, ku2
     DO j = jlo, ju2
        DO i = ilo, iu2
           DO l = 1, ngrid
              v = 0.25*(q(l,i,j-1,k-1,iv)+q(l,i,j-1,k,iv)+q(l,i,j,k-1,iv)+q(l,i,j,k,iv))
              w = 0.25*(q(l,i,j-1,k-1,iw)+q(l,i,j-1,k,iw)+q(l,i,j,k-1,iw)+q(l,i,j,k,iw))
              B = 0.5*(bf(l,i,j,k-1,2)+bf(l,i,j,k,2))
              C = 0.5*(bf(l,i,j-1,k,3)+bf(l,i,j,k,3))
              Ex(l,i,j,k)=v*C-w*B

              u = 0.25*(q(l,i-1,j,k-1,iu)+q(l,i-1,j,k,iu)+q(l,i,j,k-1,iu)+q(l,i,j,k,iu))
              w = 0.25*(q(l,i-1,j,k-1,iw)+q(l,i-1,j,k,iw)+q(l,i,j,k-1,iw)+q(l,i,j,k,iw))
              A = 0.5*(bf(l,i,j,k-1,1)+bf(l,i,j,k,1))
              C = 0.5*(bf(l,i-1,j,k,3)+bf(l,i,j,k,3))
              Ey(l,i,j,k)=w*A-u*C

              u = 0.25*(q(l,i-1,j-1,k,iu)+q(l,i-1,j,k,iu)+q(l,i,j-1,k,iu)+q(l,i,j,k,iu))
              v = 0.25*(q(l,i-1,j-1,k,iv)+q(l,i-1,j,k,iv)+q(l,i,j-1,k,iv)+q(l,i,j,k,iv))
              A = 0.5*(bf(l,i,j-1,k,1)+bf(l,i,j,k,1))
              B = 0.5*(bf(l,i-1,j,k,2)+bf(l,i,j,k,2))
              Ez(l,i,j,k)=u*B-v*A
           END DO
        END DO
     END DO
  END DO

  DO k = klo, khi
     DO j = jlo, jhi
        DO i = ilo, ihi
           DO l = 1, ngrid

              ! Cell centered values
              r =    q(l,i,j,k,ir)
              u =    q(l,i,j,k,iu)
              v =    q(l,i,j,k,iv)
              w =    q(l,i,j,k,iw)
              p =    q(l,i,j,k,ip)
              A =    q(l,i,j,k,iA)
              B =    q(l,i,j,k,iB)
              C =    q(l,i,j,k,iC)
#if NENER>0
              do irad=1,nener
                 e(irad) = q(l,i,j,k,iC+irad)
              end do
#endif
              ! Face centered variables
              AL =  bf(l,i  ,j  ,k  ,1)
              AR =  bf(l,i+1,j  ,k  ,1)
              BL =  bf(l,i  ,j  ,k  ,2)
              BR =  bf(l,i  ,j+1,k  ,2)
              CL =  bf(l,i  ,j  ,k  ,3)
              CR =  bf(l,i  ,j  ,k+1,3)

              ! Cell centered TVD slopes in X, Y and Z directions
              drx = half * dq(l,i,j,k,ir,1)
              dux = half * dq(l,i,j,k,iu,1)
              dvx = half * dq(l,i,j,k,iv,1)
              dwx = half * dq(l,i,j,k,iw,1)
              dpx = half * dq(l,i,j,k,ip,1)
              dBx = half * dq(l,i,j,k,iB,1)
              dCx = half * dq(l,i,j,k,iC,1)
#if NENER>0
              do irad=1,nener
                 dex(irad) = half*dq(l,i,j,k,iC+irad,1)
              end do
#endif
              dry = half * dq(l,i,j,k,ir,2)
              duy = half * dq(l,i,j,k,iu,2)
              dvy = half * dq(l,i,j,k,iv,2)
              dwy = half * dq(l,i,j,k,iw,2)
              dpy = half * dq(l,i,j,k,ip,2)
              dAy = half * dq(l,i,j,k,iA,2)
              dCy = half * dq(l,i,j,k,iC,2)
#if NENER>0
              do irad=1,nener
                 dey(irad) = half*dq(l,i,j,k,iC+irad,2)
              end do
#endif
              drz = half * dq(l,i,j,k,ir,3)
              duz = half * dq(l,i,j,k,iu,3)
              dvz = half * dq(l,i,j,k,iv,3)
              dwz = half * dq(l,i,j,k,iw,3)
              dpz = half * dq(l,i,j,k,ip,3)
              dAz = half * dq(l,i,j,k,iA,3)
              dBz = half * dq(l,i,j,k,iB,3)
#if NENER>0
              do irad=1,nener
                 dez(irad) = half*dq(l,i,j,k,iC+irad,3)
              end do
#endif
              ! Face centered TVD slopes in transverse directions
              dALy = half * dbf(l,i  ,j  ,k  ,1,1)
              dARy = half * dbf(l,i+1,j  ,k  ,1,1)
              dALz = half * dbf(l,i  ,j  ,k  ,1,2)
              dARz = half * dbf(l,i+1,j  ,k  ,1,2)

              dBLx = half * dbf(l,i  ,j  ,k  ,2,1)
              dBRx = half * dbf(l,i  ,j+1,k  ,2,1)
              dBLz = half * dbf(l,i  ,j  ,k  ,2,2)
              dBRz = half * dbf(l,i  ,j+1,k  ,2,2)

              dCLx = half * dbf(l,i  ,j  ,k  ,3,1)
              dCRx = half * dbf(l,i  ,j  ,k+1,3,1)
              dCLy = half * dbf(l,i  ,j  ,k  ,3,2)
              dCRy = half * dbf(l,i  ,j  ,k+1,3,2)

              ! Edge centered electric field in X, Y and Z directions
              ELL = Ex(l,i,j  ,k  )
              ELR = Ex(l,i,j  ,k+1)
              ERL = Ex(l,i,j+1,k  )
              ERR = Ex(l,i,j+1,k+1)

              FLL = Ey(l,i  ,j,k  )
              FLR = Ey(l,i  ,j,k+1)
              FRL = Ey(l,i+1,j,k  )
              FRR = Ey(l,i+1,j,k+1)

              GLL = Ez(l,i  ,j  ,k)
              GLR = Ez(l,i  ,j+1,k)
              GRL = Ez(l,i+1,j  ,k)
              GRR = Ez(l,i+1,j+1,k)

              ! Face-centered predicted states
              sAL0 = +(GLR-GLL)*dtdy*half -(FLR-FLL)*dtdz*half
              sAR0 = +(GRR-GRL)*dtdy*half -(FRR-FRL)*dtdz*half
              sBL0 = -(GRL-GLL)*dtdx*half +(ELR-ELL)*dtdz*half
              sBR0 = -(GRR-GLR)*dtdx*half +(ERR-ERL)*dtdz*half
              sCL0 = +(FRL-FLL)*dtdx*half -(ERL-ELL)*dtdy*half
              sCR0 = +(FRR-FLR)*dtdx*half -(ERR-ELR)*dtdy*half

              AL = AL + sAL0
              AR = AR + sAR0
              BL = BL + sBL0
              BR = BR + sBR0
              CL = CL + sCL0
              CR = CR + sCR0

              ! Source terms (including transverse derivatives)
              sr0 = (-u*drx-dux*r)*dtdx + (-v*dry-dvy*r)*dtdy + (-w*drz-dwz*r)*dtdz
              if(ischeme.ne.1)then
              su0 = (-u*dux-(dpx+B*dBx+C*dCx)/r)*dtdx + (-v*duy+B*dAy/r)*dtdy + (-w*duz+C*dAz/r)*dtdz
              sv0 = (-u*dvx+A*dBx/r)*dtdx + (-v*dvy-(dpy+A*dAy+C*dCy)/r)*dtdy + (-w*dvz+C*dBz/r)*dtdz
              sw0 = (-u*dwx+A*dCx/r)*dtdx + (-v*dwy+B*dCy/r)*dtdy + (-w*dwz-(dpz+A*dAz+B*dBz)/r)*dtdz
              endif
              sp0 = (-u*dpx-dux*gamma*p)*dtdx + (-v*dpy-dvy*gamma*p)*dtdy + (-w*dpz-dwz*gamma*p)*dtdz
#if NENER>0
              do irad=1,nener
                 su0 = su0 - ((dex(irad))/r)*dtdx
                 sv0 = sv0 - ((dey(irad))/r)*dtdy
                 sw0 = sw0 - ((dez(irad))/r)*dtdz
                 se0(irad) = -u*dex(irad)*dtdx-v*dey(irad)*dtdy-w*dez(irad)*dtdz &
                      & - (dux*dtdx+dvy*dtdy+dwz*dtdz)*gamma_rad(irad)*e(irad)
              end do
#endif
              ! Cell-centered predicted states
              r = r + sr0
              u = u + su0
              v = v + sv0
              w = w + sw0
              p = p + sp0
              A = 0.5*(AL+AR)
              B = 0.5*(BL+BR)
              C = 0.5*(CL+CR)
#if NENER>0
              do irad=1,nener
                 e(irad)=e(irad)+se0(irad)
              end do
#endif
              ! Face averaged right state at left interface
              qp(l,i,j,k,ir,1) = r - drx
              qp(l,i,j,k,iu,1) = u - dux
              qp(l,i,j,k,iv,1) = v - dvx
              qp(l,i,j,k,iw,1) = w - dwx
              qp(l,i,j,k,ip,1) = p - dpx
              qp(l,i,j,k,iA,1) = AL
              qp(l,i,j,k,iB,1) = B - dBx
              qp(l,i,j,k,iC,1) = C - dCx
              if (qp(l,i,j,k,ir,1)<smallr) qp(l,i,j,k,ir,1)=r
              qp(l,i,j,k,ip,1) = MAX(smallp, qp(l,i,j,k,ip,1))
#if NENER>0
              do irad=1,nener
                 qp(l,i,j,k,iC+irad,1) = e(irad) - dex(irad)
              end do
#endif
              ! Face averaged left state at right interface
              qm(l,i,j,k,ir,1) = r + drx
              qm(l,i,j,k,iu,1) = u + dux
              qm(l,i,j,k,iv,1) = v + dvx
              qm(l,i,j,k,iw,1) = w + dwx
              qm(l,i,j,k,ip,1) = p + dpx
              qm(l,i,j,k,iA,1) = AR
              qm(l,i,j,k,iB,1) = B + dBx
              qm(l,i,j,k,iC,1) = C + dCx
              if (qm(l,i,j,k,ir,1)<smallr) qm(l,i,j,k,ir,1)=r
              qm(l,i,j,k,ip,1) = MAX(smallp, qm(l,i,j,k,ip,1))
#if NENER>0
              do irad=1,nener
                 qm(l,i,j,k,iC+irad,1) = e(irad) + dex(irad)
              end do
#endif
              ! Face averaged top state at bottom interface
              qp(l,i,j,k,ir,2) = r - dry
              qp(l,i,j,k,iu,2) = u - duy
              qp(l,i,j,k,iv,2) = v - dvy
              qp(l,i,j,k,iw,2) = w - dwy
              qp(l,i,j,k,ip,2) = p - dpy
              qp(l,i,j,k,iA,2) = A - dAy
              qp(l,i,j,k,iB,2) = BL
              qp(l,i,j,k,iC,2) = C - dCy
              if (qp(l,i,j,k,ir,2)<smallr) qp(l,i,j,k,ir,2)=r
              qp(l,i,j,k,ip,2) = MAX(smallp, qp(l,i,j,k,ip,2))
#if NENER>0
              do irad=1,nener
                 qp(l,i,j,k,iC+irad,2) = e(irad) - dey(irad)
              end do
#endif
              ! Face averaged bottom state at top interface
              qm(l,i,j,k,ir,2) = r + dry
              qm(l,i,j,k,iu,2) = u + duy
              qm(l,i,j,k,iv,2) = v + dvy
              qm(l,i,j,k,iw,2) = w + dwy
              qm(l,i,j,k,ip,2) = p + dpy
              qm(l,i,j,k,iA,2) = A + dAy
              qm(l,i,j,k,iB,2) = BR
              qm(l,i,j,k,iC,2) = C + dCy
              if (qm(l,i,j,k,ir,2)<smallr) qm(l,i,j,k,ir,2)=r
              qm(l,i,j,k,ip,2) = MAX(smallp, qm(l,i,j,k,ip,2))
#if NENER>0
              do irad=1,nener
                 qm(l,i,j,k,iC+irad,2) = e(irad) + dey(irad)
              end do
#endif
              ! Face averaged front state at back interface
              qp(l,i,j,k,ir,3) = r - drz
              qp(l,i,j,k,iu,3) = u - duz
              qp(l,i,j,k,iv,3) = v - dvz
              qp(l,i,j,k,iw,3) = w - dwz
              qp(l,i,j,k,ip,3) = p - dpz
              qp(l,i,j,k,iA,3) = A - dAz
              qp(l,i,j,k,iB,3) = B - dBz
              qp(l,i,j,k,iC,3) = CL
              if (qp(l,i,j,k,ir,3)<smallr) qp(l,i,j,k,ir,3)=r
              qp(l,i,j,k,ip,3) = MAX(smallp, qp(l,i,j,k,ip,3))
#if NENER>0
              do irad=1,nener
                 qp(l,i,j,k,iC+irad,3) = e(irad) - dez(irad)
              end do
#endif
              ! Face averaged back state at front interface
              qm(l,i,j,k,ir,3) = r + drz
              qm(l,i,j,k,iu,3) = u + duz
              qm(l,i,j,k,iv,3) = v + dvz
              qm(l,i,j,k,iw,3) = w + dwz
              qm(l,i,j,k,ip,3) = p + dpz
              qm(l,i,j,k,iA,3) = A + dAz
              qm(l,i,j,k,iB,3) = B + dBz
              qm(l,i,j,k,iC,3) = CR
              if (qm(l,i,j,k,ir,3)<smallr) qm(l,i,j,k,ir,3)=r
              qm(l,i,j,k,ip,3) = MAX(smallp, qm(l,i,j,k,ip,3))
#if NENER>0
              do irad=1,nener
                 qm(l,i,j,k,iC+irad,3) = e(irad) + dez(irad)
              end do
#endif
              ! X-edge averaged right-top corner state (RT->LL)
              qRT(l,i,j,k,ir,1) = r + (+dry+drz)
              qRT(l,i,j,k,iu,1) = u + (+duy+duz)
              qRT(l,i,j,k,iv,1) = v + (+dvy+dvz)
              qRT(l,i,j,k,iw,1) = w + (+dwy+dwz)
              qRT(l,i,j,k,ip,1) = p + (+dpy+dpz)
              qRT(l,i,j,k,iA,1) = A + (+dAy+dAz)
              qRT(l,i,j,k,iB,1) = BR+ (   +dBRz)
              qRT(l,i,j,k,iC,1) = CR+ (+dCRy   )
              if (qRT(l,i,j,k,ir,1)<smallr) qRT(l,i,j,k,ir,1)=r
              qRT(l,i,j,k,ip,1) = MAX(smallp, qRT(l,i,j,k,ip,1))
#if NENER>0
              do irad=1,nener
                 qRT(l,i,j,k,iC+irad,1) = e(irad) + (+dey(irad)+dez(irad))
              end do
#endif
              ! X-edge averaged right-bottom corner state (RB->LR)
              qRB(l,i,j,k,ir,1) = r + (+dry-drz)
              qRB(l,i,j,k,iu,1) = u + (+duy-duz)
              qRB(l,i,j,k,iv,1) = v + (+dvy-dvz)
              qRB(l,i,j,k,iw,1) = w + (+dwy-dwz)
              qRB(l,i,j,k,ip,1) = p + (+dpy-dpz)
              qRB(l,i,j,k,iA,1) = A + (+dAy-dAz)
              qRB(l,i,j,k,iB,1) = BR+ (   -dBRz)
              qRB(l,i,j,k,iC,1) = CL+ (+dCLy   )
              if (qRB(l,i,j,k,ir,1)<smallr) qRB(l,i,j,k,ir,1)=r
              qRB(l,i,j,k,ip,1) = MAX(smallp, qRB(l,i,j,k,ip,1))
#if NENER>0
              do irad=1,nener
                 qRB(l,i,j,k,iC+irad,1) = e(irad) + (+dey(irad)-dez(irad))
              end do
#endif
              ! X-edge averaged left-top corner state (LT->RL)
              qLT(l,i,j,k,ir,1) = r + (-dry+drz)
              qLT(l,i,j,k,iu,1) = u + (-duy+duz)
              qLT(l,i,j,k,iv,1) = v + (-dvy+dvz)
              qLT(l,i,j,k,iw,1) = w + (-dwy+dwz)
              qLT(l,i,j,k,ip,1) = p + (-dpy+dpz)
              qLT(l,i,j,k,iA,1) = A + (-dAy+dAz)
              qLT(l,i,j,k,iB,1) = BL+ (   +dBLz)
              qLT(l,i,j,k,iC,1) = CR+ (-dCRy   )
              if (qLT(l,i,j,k,ir,1)<smallr) qLT(l,i,j,k,ir,1)=r
              qLT(l,i,j,k,ip,1) = MAX(smallp, qLT(l,i,j,k,ip,1))
#if NENER>0
              do irad=1,nener
                 qLT(l,i,j,k,iC+irad,1) = e(irad) + (-dey(irad)+dez(irad))
              end do
#endif
              ! X-edge averaged left-bottom corner state (LB->RR)
              qLB(l,i,j,k,ir,1) = r + (-dry-drz)
              qLB(l,i,j,k,iu,1) = u + (-duy-duz)
              qLB(l,i,j,k,iv,1) = v + (-dvy-dvz)
              qLB(l,i,j,k,iw,1) = w + (-dwy-dwz)
              qLB(l,i,j,k,ip,1) = p + (-dpy-dpz)
              qLB(l,i,j,k,iA,1) = A + (-dAy-dAz)
              qLB(l,i,j,k,iB,1) = BL+ (   -dBLz)
              qLB(l,i,j,k,iC,1) = CL+ (-dCLy   )
              if (qLB(l,i,j,k,ir,1)<smallr) qLB(l,i,j,k,ir,1)=r
              qLB(l,i,j,k,ip,1) = MAX(smallp, qLB(l,i,j,k,ip,1))
#if NENER>0
              do irad=1,nener
                 qLB(l,i,j,k,iC+irad,1) = e(irad) + (-dey(irad)-dez(irad))
              end do
#endif
              ! Y-edge averaged right-top corner state (RT->LL)
              qRT(l,i,j,k,ir,2) = r + (+drx+drz)
              qRT(l,i,j,k,iu,2) = u + (+dux+duz)
              qRT(l,i,j,k,iv,2) = v + (+dvx+dvz)
              qRT(l,i,j,k,iw,2) = w + (+dwx+dwz)
              qRT(l,i,j,k,ip,2) = p + (+dpx+dpz)
              qRT(l,i,j,k,iA,2) = AR+ (   +dARz)
              qRT(l,i,j,k,iB,2) = B + (+dBx+dBz)
              qRT(l,i,j,k,iC,2) = CR+ (+dCRx   )
              if (qRT(l,i,j,k,ir,2)<smallr) qRT(l,i,j,k,ir,2)=r
              qRT(l,i,j,k,ip,2) = MAX(smallp, qRT(l,i,j,k,ip,2))
#if NENER>0
              do irad=1,nener
                 qRT(l,i,j,k,iC+irad,2) = e(irad) + (+dex(irad)+dez(irad))
              end do
#endif
              ! Y-edge averaged right-bottom corner state (RB->LR)
              qRB(l,i,j,k,ir,2) = r + (+drx-drz)
              qRB(l,i,j,k,iu,2) = u + (+dux-duz)
              qRB(l,i,j,k,iv,2) = v + (+dvx-dvz)
              qRB(l,i,j,k,iw,2) = w + (+dwx-dwz)
              qRB(l,i,j,k,ip,2) = p + (+dpx-dpz)
              qRB(l,i,j,k,iA,2) = AR+ (   -dARz)
              qRB(l,i,j,k,iB,2) = B + (+dBx-dBz)
              qRB(l,i,j,k,iC,2) = CL+ (+dCLx   )
              if (qRB(l,i,j,k,ir,2)<smallr) qRB(l,i,j,k,ir,2)=r
              qRB(l,i,j,k,ip,2) = MAX(smallp, qRB(l,i,j,k,ip,2))
#if NENER>0
              do irad=1,nener
                 qRB(l,i,j,k,iC+irad,2) = e(irad) + (+dex(irad)-dez(irad))
              end do
#endif
              ! Y-edge averaged left-top corner state (LT->RL)
              qLT(l,i,j,k,ir,2) = r + (-drx+drz)
              qLT(l,i,j,k,iu,2) = u + (-dux+duz)
              qLT(l,i,j,k,iv,2) = v + (-dvx+dvz)
              qLT(l,i,j,k,iw,2) = w + (-dwx+dwz)
              qLT(l,i,j,k,ip,2) = p + (-dpx+dpz)
              qLT(l,i,j,k,iA,2) = AL+ (   +dALz)
              qLT(l,i,j,k,iB,2) = B + (-dBx+dBz)
              qLT(l,i,j,k,iC,2) = CR+ (-dCRx   )
              if (qLT(l,i,j,k,ir,2)<smallr) qLT(l,i,j,k,ir,2)=r
              qLT(l,i,j,k,ip,2) = MAX(smallp, qLT(l,i,j,k,ip,2))
#if NENER>0
              do irad=1,nener
                 qLT(l,i,j,k,iC+irad,2) = e(irad) + (-dex(irad)+dez(irad))
              end do
#endif
              ! Y-edge averaged left-bottom corner state (LB->RR)
              qLB(l,i,j,k,ir,2) = r + (-drx-drz)
              qLB(l,i,j,k,iu,2) = u + (-dux-duz)
              qLB(l,i,j,k,iv,2) = v + (-dvx-dvz)
              qLB(l,i,j,k,iw,2) = w + (-dwx-dwz)
              qLB(l,i,j,k,ip,2) = p + (-dpx-dpz)
              qLB(l,i,j,k,iA,2) = AL+ (   -dALz)
              qLB(l,i,j,k,iB,2) = B + (-dBx-dBz)
              qLB(l,i,j,k,iC,2) = CL+ (-dCLx   )
              if (qLB(l,i,j,k,ir,2)<smallr) qLB(l,i,j,k,ir,2)=r
              qLB(l,i,j,k,ip,2) = MAX(smallp, qLB(l,i,j,k,ip,2))
#if NENER>0
              do irad=1,nener
                 qLB(l,i,j,k,iC+irad,2) = e(irad) + (-dex(irad)-dez(irad))
              end do
#endif
              ! Z-edge averaged right-top corner state (RT->LL)
              qRT(l,i,j,k,ir,3) = r + (+drx+dry)
              qRT(l,i,j,k,iu,3) = u + (+dux+duy)
              qRT(l,i,j,k,iv,3) = v + (+dvx+dvy)
              qRT(l,i,j,k,iw,3) = w + (+dwx+dwy)
              qRT(l,i,j,k,ip,3) = p + (+dpx+dpy)
              qRT(l,i,j,k,iA,3) = AR+ (   +dARy)
              qRT(l,i,j,k,iB,3) = BR+ (+dBRx   )
              qRT(l,i,j,k,iC,3) = C + (+dCx+dCy)
              if (qRT(l,i,j,k,ir,3)<smallr) qRT(l,i,j,k,ir,3)=r
              qRT(l,i,j,k,ip,3) = MAX(smallp, qRT(l,i,j,k,ip,3))
#if NENER>0
              do irad=1,nener
                 qRT(l,i,j,k,iC+irad,3) = e(irad) + (+dex(irad)+dey(irad))
              end do
#endif
              ! Z-edge averaged right-bottom corner state (RB->LR)
              qRB(l,i,j,k,ir,3) = r + (+drx-dry)
              qRB(l,i,j,k,iu,3) = u + (+dux-duy)
              qRB(l,i,j,k,iv,3) = v + (+dvx-dvy)
              qRB(l,i,j,k,iw,3) = w + (+dwx-dwy)
              qRB(l,i,j,k,ip,3) = p + (+dpx-dpy)
              qRB(l,i,j,k,iA,3) = AR+ (   -dARy)
              qRB(l,i,j,k,iB,3) = BL+ (+dBLx   )
              qRB(l,i,j,k,iC,3) = C + (+dCx-dCy)
              if (qRB(l,i,j,k,ir,3)<smallr) qRB(l,i,j,k,ir,3)=r
              qRB(l,i,j,k,ip,3) = MAX(smallp, qRB(l,i,j,k,ip,3))
#if NENER>0
              do irad=1,nener
                 qRB(l,i,j,k,iC+irad,3) = e(irad) + (+dex(irad)-dey(irad))
              end do
#endif
              ! Z-edge averaged left-top corner state (LT->RL)
              qLT(l,i,j,k,ir,3) = r + (-drx+dry)
              qLT(l,i,j,k,iu,3) = u + (-dux+duy)
              qLT(l,i,j,k,iv,3) = v + (-dvx+dvy)
              qLT(l,i,j,k,iw,3) = w + (-dwx+dwy)
              qLT(l,i,j,k,ip,3) = p + (-dpx+dpy)
              qLT(l,i,j,k,iA,3) = AL+ (   +dALy)
              qLT(l,i,j,k,iB,3) = BR+ (-dBRx   )
              qLT(l,i,j,k,iC,3) = C + (-dCx+dCy)
              if (qLT(l,i,j,k,ir,3)<smallr) qLT(l,i,j,k,ir,3)=r
              qLT(l,i,j,k,ip,3) = MAX(smallp, qLT(l,i,j,k,ip,3))
#if NENER>0
              do irad=1,nener
                 qLT(l,i,j,k,iC+irad,3) = e(irad) + (-dex(irad)+dey(irad))
              end do
#endif
              ! Z-edge averaged left-bottom corner state (LB->RR)
              qLB(l,i,j,k,ir,3) = r + (-drx-dry)
              qLB(l,i,j,k,iu,3) = u + (-dux-duy)
              qLB(l,i,j,k,iv,3) = v + (-dvx-dvy)
              qLB(l,i,j,k,iw,3) = w + (-dwx-dwy)
              qLB(l,i,j,k,ip,3) = p + (-dpx-dpy)
              qLB(l,i,j,k,iA,3) = AL+ (   -dALy)
              qLB(l,i,j,k,iB,3) = BL+ (-dBLx   )
              qLB(l,i,j,k,iC,3) = C + (-dCx-dCy)
              if (qLB(l,i,j,k,ir,3)<smallr) qLB(l,i,j,k,ir,3)=r
              qLB(l,i,j,k,ip,3) = MAX(smallp, qLB(l,i,j,k,ip,3))
#if NENER>0
              do irad=1,nener
                 qLB(l,i,j,k,iC+irad,3) = e(irad) + (-dex(irad)-dey(irad))
              end do
#endif
           END DO
        END DO
     END DO
  END DO

#if NVAR>NHYDRO+NENER
  ! Passive scalars
  DO n = 9+nener, nvar
     DO k = klo, khi
        DO j = jlo, jhi
           DO i = ilo, ihi
              DO l = 1, ngrid
                 r   = q(l,i,j,k,n )            ! Cell centered values
                 u   = q(l,i,j,k,iu)
                 v   = q(l,i,j,k,iv)
                 w   = q(l,i,j,k,iw)
                 drx = half * dq(l,i,j,k,n,1)   ! TVD slopes
                 dry = half * dq(l,i,j,k,n,2)
                 drz = half * dq(l,i,j,k,n,3)
                 sr0 = -u*drx*dtdx -v*dry*dtdy -w*drz*dtdz   ! Source terms
                 r   = r + sr0                  ! Predicted state
                 qp(l,i,j,k,n,1) = r - drx      ! Right state
                 qm(l,i,j,k,n,1) = r + drx      ! Left state
                 qp(l,i,j,k,n,2) = r - dry      ! Top state
                 qm(l,i,j,k,n,2) = r + dry      ! Bottom state
                 qp(l,i,j,k,n,3) = r - drz      ! Front state
                 qm(l,i,j,k,n,3) = r + drz      ! Back state
              END DO
           END DO
        END DO
     END DO
  END DO
#endif

END SUBROUTINE trace3d
#endif
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine cmpflxm(qm,im1,im2,jm1,jm2,km1,km2, &
     &             qp,ip1,ip2,jp1,jp2,kp1,kp2, &
     &                ilo,ihi,jlo,jhi,klo,khi, &
     &                ln ,lt1,lt2,bn ,bt1,bt2, flx,tmp,ngrid)
  use amr_parameters
  use hydro_parameters
  use const
#ifdef RTZ
  use hydro_commons, only: ps_active,ps_ttop,ps_rch
#endif
  implicit none

  integer ::ngrid
  integer ::ln,lt1,lt2,bn,bt1,bt2
  integer ::im1,im2,jm1,jm2,km1,km2
  integer ::ip1,ip2,jp1,jp2,kp1,kp2
  integer ::ilo,ihi,jlo,jhi,klo,khi
  real(dp),dimension(1:nvector,im1:im2,jm1:jm2,km1:km2,1:nvar,1:ndim)::qm
  real(dp),dimension(1:nvector,ip1:ip2,jp1:jp2,kp1:kp2,1:nvar,1:ndim)::qp
  real(dp),dimension(1:nvector,ip1:ip2,jp1:jp2,kp1:kp2,1:nvar)::flx
  real(dp),dimension(1:nvector,ip1:ip2,jp1:jp2,kp1:kp2,1:2)::tmp

  ! local variables
  integer ::i, j, k, l, xdim, i0, j0, k0
  real(dp),dimension(1:nvar)::qleft,qright
  real(dp),dimension(1:nvar+1)::fgdnv
  real(dp)::zero_flux, bn_mean, entho
  logical::check_switch_solver=.false.

#if NVAR>NHYDRO
  integer::n
#endif

  xdim=ln-1
  i0=0; j0=0; k0=0                ! the cell of qleft is (i,j,k) minus this
  if(xdim==1)i0=1
  if(xdim==2)j0=1
  if(xdim==3)k0=1
  entho=one/(gamma-one)

  do k = klo, khi
     do j = jlo, jhi
        do i = ilo, ihi
           do l = 1, ngrid

              ! Enforce continuity for normal magnetic field
              bn_mean = half*(qm(l,i,j,k,bn,xdim)+qp(l,i,j,k,bn,xdim))

              ! Left state
              qleft (1) = qm(l,i,j,k,1  ,xdim) ! Mass density
              qleft (2) = qm(l,i,j,k,5  ,xdim) ! Pressure
              qleft (3) = qm(l,i,j,k,ln ,xdim) ! Normal velocity
              qleft (4) = bn_mean              ! Normal magnetic field
              qleft (5) = qm(l,i,j,k,lt1,xdim) ! Tangential velocity 1
              qleft (6) = qm(l,i,j,k,bt1,xdim) ! Tangential magnetic field 1
              qleft (7) = qm(l,i,j,k,lt2,xdim) ! Tangential velocity 2
              qleft (8) = qm(l,i,j,k,bt2,xdim) ! Tangential magnetic field 2

              ! Right state
              qright(1) = qp(l,i,j,k,1  ,xdim) ! Mass density
              qright(2) = qp(l,i,j,k,5  ,xdim) ! Pressure
              qright(3) = qp(l,i,j,k,ln ,xdim) ! Normal velocity
              qright(4) = bn_mean              ! Normal magnetic field
              qright(5) = qp(l,i,j,k,lt1,xdim) ! Tangential velocity 1
              qright(6) = qp(l,i,j,k,bt1,xdim) ! Tangential magnetic field 1
              qright(7) = qp(l,i,j,k,lt2,xdim) ! Tangential velocity 2
              qright(8) = qp(l,i,j,k,bt2,xdim) ! Tangential magnetic field 2

              ! Other advected quantities
#if NVAR>NHYDRO
              do n = 9, nvar
                 qleft (n) = qm(l,i,j,k,n,xdim)
                 qright(n) = qp(l,i,j,k,n,xdim)
              end do
#ifdef RTZ
              ! Consistent multi-fluid advection (see hydro/umuscl.f90): qleft is the face
              ! of cell (i,j,k) - e_xdim, qright of cell (i,j,k)
              if(ps_active)then
                 call ps_cma_target(qleft ,1,1,ps_ttop(l,i-i0,j-j0,k-k0),ps_rch(1,l,i-i0,j-j0,k-k0))
                 call ps_cma_target(qright,1,1,ps_ttop(l,i,j,k),ps_rch(1,l,i,j,k))
              end if
#endif
#endif
              ! Solve 1D Riemann problem
              zero_flux = one
              IF(ischeme.NE.1)THEN
              if(allow_switch_solver .and. ((iriemann.eq.2).or.(iriemann.eq.3).or.(iriemann.eq.6)))then
                 ! check for high B**2/P
                 check_switch_solver = ( (qright(4)**2 + qright(6)**2 + qright(8)**2)/qright(2) .gt. switch_solv_B ) .or. &
                                     & ( (qleft(4)**2 + qleft(6)**2 + qleft(8)**2)/qleft(2)     .gt. switch_solv_B )
                 ! check for strong density discontinuities
                 check_switch_solver = check_switch_solver .or. &
                                     & ( qleft(1)/qright(1) .gt. switch_solv_dens ) .or. &
                                     & ( qright(1)/qleft(1) .gt. switch_solv_dens )
                 ! check for very small densities
                 check_switch_solver = check_switch_solver .or. &
                                     & ( MIN(qleft(1), qright(1)) .lt. switch_solv_min_dens )
              else
                 check_switch_solver = .false.
              endif
              SELECT CASE (iriemann)
              CASE (1)
                    CALL athena_roe    (qleft,qright,fgdnv,zero_flux)
              CASE (0)
                    CALL lax_friedrich (qleft,qright,fgdnv,zero_flux)
              CASE (2)
                 if(check_switch_solver)  then
                    CALL lax_friedrich (qleft,qright,fgdnv,zero_flux)
                 else
                    CALL hll           (qleft,qright,fgdnv)
                 endif
              CASE (3)
                 if(check_switch_solver)  then
                    CALL lax_friedrich (qleft,qright,fgdnv,zero_flux)
                 else
                    CALL hlld          (qleft,qright,fgdnv)
                 endif
              CASE (6)
                 if(check_switch_solver)  then
                    CALL lax_friedrich (qleft,qright,fgdnv,zero_flux)
                 else
                    CALL lhlld         (qleft,qright,fgdnv)
                 endif
              CASE (4)
                 CALL lax_friedrich    (qleft,qright,fgdnv,zero_flux)
              CASE (5)
                 CALL hydro_acoustic   (qleft,qright,fgdnv)
              CASE DEFAULT
                 write(*,*)'unknown riemann solver'
                 call clean_stop
              END SELECT
              ELSE
                 CALL upwind(qleft,qright,fgdnv,zero_flux)
              ENDIF

              ! Output fluxes
              flx(l,i,j,k,1  ) = fgdnv(1)  ! Mass density
              flx(l,i,j,k,5  ) = fgdnv(2)  ! Total energy
              flx(l,i,j,k,ln ) = fgdnv(3)  ! Normal momentum
              flx(l,i,j,k,bn ) = fgdnv(4)  ! Normal magnetic field
              flx(l,i,j,k,lt1) = fgdnv(5)  ! Transverse momentum 1
              flx(l,i,j,k,bt1) = fgdnv(6)  ! Transverse magnetic field 1
              flx(l,i,j,k,lt2) = fgdnv(7)  ! Transverse momentum 2
              flx(l,i,j,k,bt2) = fgdnv(8)  ! Transverse magnetic field 2

              ! Other advected quantities
#if NVAR>NHYDRO
              do n = 9, nvar
                 flx(l,i,j,k,n) = fgdnv(n)
              end do
#endif
              ! Normal velocity estimate
              tmp(l,i,j,k,1) = half*(qleft(3)+qright(3))
              ! Internal energy flux
              tmp(l,i,j,k,2) = fgdnv(nvar+1)

           end do
        end do
     end do
  end do

end subroutine cmpflxm
!###########################################################
!###########################################################
!###########################################################
!###########################################################
SUBROUTINE cmp_mag_flx(qRT,irt1,irt2,jrt1,jrt2,krt1,krt2, &
       &               qRB,irb1,irb2,jrb1,jrb2,krb1,krb2, &
       &               qLT,ilt1,ilt2,jlt1,jlt2,klt1,klt2, &
       &               qLB,ilb1,ilb2,jlb1,jlb2,klb1,klb2, &
       &                   ilo ,ihi ,jlo ,jhi ,klo ,khi , &
       &                   lp1 ,lp2 ,lor ,bp1 ,bp2 ,bor ,emf,ngrid)
  ! 2D Riemann solver to compute EMF at cell edges
  USE amr_parameters
  USE hydro_parameters
  USE const
  IMPLICIT NONE

  INTEGER ::ngrid
  ! indices of the 2 planar velocity lp1 and lp2 and the orthogonal one,
  ! lor and idem for the magnetic field
  INTEGER ::lp1,lp2,lor,bp1,bp2,bor
  INTEGER ::irt1,irt2,jrt1,jrt2,krt1,krt2
  INTEGER ::irb1,irb2,jrb1,jrb2,krb1,krb2
  INTEGER ::ilt1,ilt2,jlt1,jlt2,klt1,klt2
  INTEGER ::ilb1,ilb2,jlb1,jlb2,klb1,klb2
  INTEGER ::ilo,ihi,jlo,jhi,klo,khi
  REAL(dp),DIMENSION(1:nvector,irt1:irt2,jrt1:jrt2,krt1:krt2,1:nvar,1:3)::qRT
  REAL(dp),DIMENSION(1:nvector,irb1:irb2,jrb1:jrb2,krb1:krb2,1:nvar,1:3)::qRB
  REAL(dp),DIMENSION(1:nvector,ilt1:ilt2,jlt1:jlt2,klt1:klt2,1:nvar,1:3)::qLT
  REAL(dp),DIMENSION(1:nvector,ilb1:ilb2,jlb1:jlb2,klb1:klb2,1:nvar,1:3)::qLB

  REAL(dp),DIMENSION(1:nvector,ilb1:ilb2,jlb1:jlb2,klb1:klb2):: emf

  ! local variables
  INTEGER ::i, j, k, l, xdim
  REAL(dp),DIMENSION(1:nvector,1:nvar)::qLL,qRL,qLR,qRR
  REAL(dp),DIMENSION(1:nvar)::qleft,qright,qtmp
  REAL(dp),DIMENSION(1:nvar+1)::fmean_x,fmean_y
  REAL(dp) :: ELL,ERL,ELR,ERR,SL,SR,SB,ST,SAL,SAR,SAT,SAB
  REAL(dp) :: zero_flux,E
  REAL(dp) :: cLLx,cRLx,cLRx,cRRx,cLLy,cRLy,cLRy,cRRy
  REAL(dp) :: cfastLLx,cfastRLx,cfastLRx,cfastRRx,cfastLLy,cfastRLy,cfastLRy,cfastRRy
  REAL(dp) :: calfvenR,calfvenL,calfvenT,calfvenB
  REAL(dp) :: vLLx,vRLx,vLRx,vRRx,vLLy,vRLy,vLRy,vRRy
  REAL(dp) :: rLL,rLR,rRL,rRR,pLL,pLR,pRL,pRR,uLL,uLR,uRL,uRR,vLL,vLR,vRL,vRR
  REAL(dp) :: ALL,ALR,ARL,ARR,BLL,BLR,BRL,BRR,CLL,CLR,CRL,CRR
  REAL(dp) :: PtotLL,PtotLR,PtotRL,PtotRR,rcLLx,rcLRx,rcRLx,rcRRx,rcLLy,rcLRy,rcRLy,rcRRy
  REAL(dp) :: ustar,vstar,rstarLLx,rstarLRx,rstarRLx,rstarRRx,rstarLLy,rstarLRy,rstarRLy,rstarRRy
  REAL(dp) :: rstarLL,rstarLR,rstarRL,rstarRR,AstarLL,AstarLR,AstarRL,AstarRR,BstarLL,BstarLR,BstarRL,BstarRR
  REAL(dp) :: EstarLLx,EstarLRx,EstarRLx,EstarRRx,EstarLLy,EstarLRy,EstarRLy,EstarRRy,EstarLL,EstarLR,EstarRL,EstarRR
  REAL(dp) :: AstarT,AstarB,BstarR,BstarL
  REAL(dp) :: rmin,Smax

#if NENER>0
  INTEGER :: irad
#endif

  xdim = lor - 1

  DO k = klo, khi
     DO j = jlo, jhi
        DO i = ilo, ihi

           ! Density
           DO l = 1, ngrid
              qLL (l,1) = qRT(l,i,j,k,1,xdim)
              qRL (l,1) = qLT(l,i,j,k,1,xdim)
              qLR (l,1) = qRB(l,i,j,k,1,xdim)
              qRR (l,1) = qLB(l,i,j,k,1,xdim)
           END DO

           ! Pressure
           DO l = 1, ngrid
              qLL (l,2) = qRT(l,i,j,k,5,xdim)
              qRL (l,2) = qLT(l,i,j,k,5,xdim)
              qLR (l,2) = qRB(l,i,j,k,5,xdim)
              qRR (l,2) = qLB(l,i,j,k,5,xdim)
           END DO

           ! First parallel velocity
           DO l = 1, ngrid
              qLL (l,3) = qRT(l,i,j,k,lp1,xdim)
              qRL (l,3) = qLT(l,i,j,k,lp1,xdim)
              qLR (l,3) = qRB(l,i,j,k,lp1,xdim)
              qRR (l,3) = qLB(l,i,j,k,lp1,xdim)
           END DO

           ! Second parallel velocity
           DO l = 1, ngrid
              qLL (l,4) = qRT(l,i,j,k,lp2,xdim)
              qRL (l,4) = qLT(l,i,j,k,lp2,xdim)
              qLR (l,4) = qRB(l,i,j,k,lp2,xdim)
              qRR (l,4) = qLB(l,i,j,k,lp2,xdim)
           END DO

           ! First parallel magnetic field (enforce continuity)
           DO l = 1, ngrid
              qLL (l,6) = half*(qRT(l,i,j,k,bp1,xdim)+qLT(l,i,j,k,bp1,xdim))
              qRL (l,6) = half*(qRT(l,i,j,k,bp1,xdim)+qLT(l,i,j,k,bp1,xdim))
              qLR (l,6) = half*(qRB(l,i,j,k,bp1,xdim)+qLB(l,i,j,k,bp1,xdim))
              qRR (l,6) = half*(qRB(l,i,j,k,bp1,xdim)+qLB(l,i,j,k,bp1,xdim))
           END DO

           ! Second parallel magnetic field (enforce continuity)
           DO l = 1, ngrid
              qLL (l,7) = half*(qRT(l,i,j,k,bp2,xdim)+qRB(l,i,j,k,bp2,xdim))
              qRL (l,7) = half*(qLT(l,i,j,k,bp2,xdim)+qLB(l,i,j,k,bp2,xdim))
              qLR (l,7) = half*(qRT(l,i,j,k,bp2,xdim)+qRB(l,i,j,k,bp2,xdim))
              qRR (l,7) = half*(qLT(l,i,j,k,bp2,xdim)+qLB(l,i,j,k,bp2,xdim))
           END DO

           ! Orthogonal velocity
           DO l = 1, ngrid
              qLL (l,5) = qRT(l,i,j,k,lor,xdim)
              qRL (l,5) = qLT(l,i,j,k,lor,xdim)
              qLR (l,5) = qRB(l,i,j,k,lor,xdim)
              qRR (l,5) = qLB(l,i,j,k,lor,xdim)
           END DO

           ! Orthogonal magnetic Field
           DO l = 1, ngrid
              qLL (l,8) = qRT(l,i,j,k,bor,xdim)
              qRL (l,8) = qLT(l,i,j,k,bor,xdim)
              qLR (l,8) = qRB(l,i,j,k,bor,xdim)
              qRR (l,8) = qLB(l,i,j,k,bor,xdim)
           END DO

#if NENER>0
           ! Non-thermal energies
           do irad = 1,nener
              DO l = 1, ngrid
                 qLL (l,nhydro+irad) = qRT(l,i,j,k,nhydro+irad,xdim)
                 qRL (l,nhydro+irad) = qLT(l,i,j,k,nhydro+irad,xdim)
                 qLR (l,nhydro+irad) = qRB(l,i,j,k,nhydro+irad,xdim)
                 qRR (l,nhydro+irad) = qLB(l,i,j,k,nhydro+irad,xdim)
              END DO
           end do
#endif

           ! Compute final fluxes
            DO l = 1, ngrid

               ! vx*by - vy*bx at the four edge centers
               ELL = qLL(l,3)*qLL(l,7) - qLL(l,4)*qLL(l,6)
               ERL = qRL(l,3)*qRL(l,7) - qRL(l,4)*qRL(l,6)
               ELR = qLR(l,3)*qLR(l,7) - qLR(l,4)*qLR(l,6)
               ERR = qRR(l,3)*qRR(l,7) - qRR(l,4)*qRR(l,6)

               if(iriemann2d==5)then


                  rLL=qLL(l,1); pLL=qLL(l,2); uLL=qLL(l,3); vLL=qLL(l,4); ALL=qLL(l,6); BLL=qLL(l,7) ; CLL=qLL(l,8)
                  rLR=qLR(l,1); pLR=qLR(l,2); uLR=qLR(l,3); vLR=qLR(l,4); ALR=qLR(l,6); BLR=qLR(l,7) ; CLR=qLR(l,8)
                  rRL=qRL(l,1); pRL=qRL(l,2); uRL=qRL(l,3); vRL=qRL(l,4); ARL=qRL(l,6); BRL=qRL(l,7) ; CRL=qRL(l,8)
                  rRR=qRR(l,1); pRR=qRR(l,2); uRR=qRR(l,3); vRR=qRR(l,4); ARR=qRR(l,6); BRR=qRR(l,7) ; CRR=qRR(l,8)
                  rmin=MIN(rLL, rLR, rRL, rRR)

#if NENER>0
                  do irad = 1,nener
                     pLL = pLL + qLL(l,nhydro+irad)
                     pLR = pLR + qLR(l,nhydro+irad)
                     pRL = pRL + qRL(l,nhydro+irad)
                     pRR = pRR + qRR(l,nhydro+irad)
                  end do
#endif

                  ! Compute 4 fast magnetosonic velocity relative to x direction
                  qtmp(1)=qLL(l,1); qtmp(2)=qLL(l,2); qtmp(7)=qLL(l,5); qtmp(8)=qLL(l,8)
                  qtmp(3)=qLL(l,3); qtmp(4)=qLL(l,6); qtmp(5)=qLL(l,4); qtmp(6)=qLL(l,7)
#if NENER>0
                  do irad = 1,nener
                     qtmp(nhydro+irad) = qLL(l,nhydro+irad)
                  end do
#endif
                  call find_speed_fast(qtmp,cfastLLx)
                  qtmp(1)=qLR(l,1); qtmp(2)=qLR(l,2); qtmp(7)=qLR(l,5); qtmp(8)=qLR(l,8)
                  qtmp(3)=qLR(l,3); qtmp(4)=qLR(l,6); qtmp(5)=qLR(l,4); qtmp(6)=qLR(l,7)
#if NENER>0
                  do irad = 1,nener
                     qtmp(nhydro+irad) = qLR(l,nhydro+irad)
                  end do
#endif
                  call find_speed_fast(qtmp,cfastLRx)
                  qtmp(1)=qRL(l,1); qtmp(2)=qRL(l,2); qtmp(7)=qRL(l,5); qtmp(8)=qRL(l,8)
                  qtmp(3)=qRL(l,3); qtmp(4)=qRL(l,6); qtmp(5)=qRL(l,4); qtmp(6)=qRL(l,7)
#if NENER>0
                  do irad = 1,nener
                     qtmp(nhydro+irad) = qRL(l,nhydro+irad)
                  end do
#endif
                  call find_speed_fast(qtmp,cfastRLx)
                  qtmp(1)=qRR(l,1); qtmp(2)=qRR(l,2); qtmp(7)=qRR(l,5); qtmp(8)=qRR(l,8)
                  qtmp(3)=qRR(l,3); qtmp(4)=qRR(l,6); qtmp(5)=qRR(l,4); qtmp(6)=qRR(l,7)
#if NENER>0
                  do irad = 1,nener
                     qtmp(nhydro+irad) = qRR(l,nhydro+irad)
                  end do
#endif
                  call find_speed_fast(qtmp,cfastRRx)

                  ! Compute 4 fast magnetosonic velocity relative to y direction
                  qtmp(1)=qLL(l,1); qtmp(2)=qLL(l,2); qtmp(7)=qLL(l,5); qtmp(8)=qLL(l,8)
                  qtmp(3)=qLL(l,4); qtmp(4)=qLL(l,7); qtmp(5)=qLL(l,3); qtmp(6)=qLL(l,6)
#if NENER>0
                  do irad = 1,nener
                     qtmp(nhydro+irad) = qLL(l,nhydro+irad)
                  end do
#endif
                  call find_speed_fast(qtmp,cfastLLy)
                  qtmp(1)=qLR(l,1); qtmp(2)=qLR(l,2); qtmp(7)=qLR(l,5); qtmp(8)=qLR(l,8)
                  qtmp(3)=qLR(l,4); qtmp(4)=qLR(l,7); qtmp(5)=qLR(l,3); qtmp(6)=qLR(l,6)
#if NENER>0
                  do irad = 1,nener
                     qtmp(nhydro+irad) = qLR(l,nhydro+irad)
                  end do
#endif
                  call find_speed_fast(qtmp,cfastLRy)
                  qtmp(1)=qRL(l,1); qtmp(2)=qRL(l,2); qtmp(7)=qRL(l,5); qtmp(8)=qRL(l,8)
                  qtmp(3)=qRL(l,4); qtmp(4)=qRL(l,7); qtmp(5)=qRL(l,3); qtmp(6)=qRL(l,6)
#if NENER>0
                  do irad = 1,nener
                     qtmp(nhydro+irad) = qRL(l,nhydro+irad)
                  end do
#endif
                  call find_speed_fast(qtmp,cfastRLy)
                  qtmp(1)=qRR(l,1); qtmp(2)=qRR(l,2); qtmp(7)=qRR(l,5); qtmp(8)=qRR(l,8)
                  qtmp(3)=qRR(l,4); qtmp(4)=qRR(l,7); qtmp(5)=qRR(l,3); qtmp(6)=qRR(l,6)
#if NENER>0
                  do irad = 1,nener
                     qtmp(nhydro+irad) = qRR(l,nhydro+irad)
                  end do
#endif
                  call find_speed_fast(qtmp,cfastRRy)

                  SL=min(uLL,uLR,uRL,uRR)-max(cfastLLx,cfastLRx,cfastRLx,cfastRRx)
                  SR=max(uLL,uLR,uRL,uRR)+max(cfastLLx,cfastLRx,cfastRLx,cfastRRx)
                  SB=min(vLL,vLR,vRL,vRR)-max(cfastLLy,cfastLRy,cfastRLy,cfastRRy)
                  ST=max(vLL,vLR,vRL,vRR)+max(cfastLLy,cfastLRy,cfastRLy,cfastRRy)
                  Smax = max(abs(SR), abs(ST), abs(SL), abs(SB))

                  ELL=uLL*BLL-vLL*ALL
                  ELR=uLR*BLR-vLR*ALR
                  ERL=uRL*BRL-vRL*ARL
                  ERR=uRR*BRR-vRR*ARR

                  PtotLL=pLL+half*(ALL*ALL+BLL*BLL+CLL*CLL)
                  PtotLR=pLR+half*(ALR*ALR+BLR*BLR+CLR*CLR)
                  PtotRL=pRL+half*(ARL*ARL+BRL*BRL+CRL*CRL)
                  PtotRR=pRR+half*(ARR*ARR+BRR*BRR+CRR*CRR)

                  rcLLx=rLL*(uLL-SL); rcRLx=rRL*(SR-uRL)
                  rcLRx=rLR*(uLR-SL); rcRRx=rRR*(SR-uRR)
                  rcLLy=rLL*(vLL-SB); rcLRy=rLR*(ST-vLR)
                  rcRLy=rRL*(vRL-SB); rcRRy=rRR*(ST-vRR)

                  ustar=(rcLLx*uLL+rcLRx*uLR+rcRLx*uRL+rcRRx*uRR+(PtotLL-PtotRL+PtotLR-PtotRR))/(rcLLx+rcLRx+rcRLx+rcRRx)
                  vstar=(rcLLy*vLL+rcLRy*vLR+rcRLy*vRL+rcRRy*vRR+(PtotLL-PtotLR+PtotRL-PtotRR))/(rcLLy+rcLRy+rcRLy+rcRRy)

                  rstarLLx=rLL*(SL-uLL)/(SL-ustar); BstarLL=BLL*(SL-uLL)/(SL-ustar)
                  rstarLLy=rLL*(SB-vLL)/(SB-vstar); AstarLL=ALL*(SB-vLL)/(SB-vstar)
                  rstarLL =rLL*(SL-uLL)/(SL-ustar)*(SB-vLL)/(SB-vstar)
                  EstarLLx=ustar*BstarLL-vLL  *ALL
                  EstarLLy=uLL  *BLL    -vstar*AstarLL
                  EstarLL =ustar*BstarLL-vstar*AstarLL

                  rstarLRx=rLR*(SL-uLR)/(SL-ustar); BstarLR=BLR*(SL-uLR)/(SL-ustar)
                  rstarLRy=rLR*(ST-vLR)/(ST-vstar); AstarLR=ALR*(ST-vLR)/(ST-vstar)
                  rstarLR =rLR*(SL-uLR)/(SL-ustar)*(ST-vLR)/(ST-vstar)
                  EstarLRx=ustar*BstarLR-vLR  *ALR
                  EstarLRy=uLR  *BLR    -vstar*AstarLR
                  EstarLR =ustar*BstarLR-vstar*AstarLR

                  rstarRLx=rRL*(SR-uRL)/(SR-ustar); BstarRL=BRL*(SR-uRL)/(SR-ustar)
                  rstarRLy=rRL*(SB-vRL)/(SB-vstar); AstarRL=ARL*(SB-vRL)/(SB-vstar)
                  rstarRL =rRL*(SR-uRL)/(SR-ustar)*(SB-vRL)/(SB-vstar)
                  EstarRLx=ustar*BstarRL-vRL  *ARL
                  EstarRLy=uRL  *BRL    -vstar*AstarRL
                  EstarRL =ustar*BstarRL-vstar*AstarRL

                  rstarRRx=rRR*(SR-uRR)/(SR-ustar); BstarRR=BRR*(SR-uRR)/(SR-ustar)
                  rstarRRy=rRR*(ST-vRR)/(ST-vstar); AstarRR=ARR*(ST-vRR)/(ST-vstar)
                  rstarRR =rRR*(SR-uRR)/(SR-ustar)*(ST-vRR)/(ST-vstar)
                  EstarRRx=ustar*BstarRR-vRR  *ARR
                  EstarRRy=uRR  *BRR    -vstar*AstarRR
                  EstarRR =ustar*BstarRR-vstar*AstarRR

                  calfvenL=max(abs(ALR)/sqrt(rstarLRx),abs(AstarLR)/sqrt(rstarLR), &
                       &       abs(ALL)/sqrt(rstarLLx),abs(AstarLL)/sqrt(rstarLL),smallc)
                  calfvenR=max(abs(ARR)/sqrt(rstarRRx),abs(AstarRR)/sqrt(rstarRR), &
                       &       abs(ARL)/sqrt(rstarRLx),abs(AstarRL)/sqrt(rstarRL),smallc)
                  calfvenB=max(abs(BLL)/sqrt(rstarLLy),abs(BstarLL)/sqrt(rstarLL), &
                       &       abs(BRL)/sqrt(rstarRLy),abs(BstarRL)/sqrt(rstarRL),smallc)
                  calfvenT=max(abs(BLR)/sqrt(rstarLRy),abs(BstarLR)/sqrt(rstarLR), &
                       &       abs(BRR)/sqrt(rstarRRy),abs(BstarRR)/sqrt(rstarRR),smallc)
                  SAL=min(ustar-calfvenL,zero); SAR=max(ustar+calfvenR,zero)
                  SAB=min(vstar-calfvenB,zero); SAT=max(vstar+calfvenT,zero)
                  AstarT=(SAR*AstarRR-SAL*AstarLR)/(SAR-SAL); AstarB=(SAR*AstarRL-SAL*AstarLL)/(SAR-SAL)
                  BstarR=(SAT*BstarRR-SAB*BstarRL)/(SAT-SAB); BstarL=(SAT*BstarLR-SAB*BstarLL)/(SAT-SAB)

                  if(SB>0d0)then
                     if(SL>0d0)then
                     E=ELL
                     else if(SR<0d0)then
                     E=ERL
                     else
                     E=(SAR*EstarLLx-SAL*EstarRLx+SAR*SAL*(BRL-BLL))/(SAR-SAL)
                     endif
                  else if (ST<0d0)then
                     if(SL>0d0)then
                     E=ELR
                     else if(SR<0d0)then
                     E=ERR
                     else
                     E=(SAR*EstarLRx-SAL*EstarRRx+SAR*SAL*(BRR-BLR))/(SAR-SAL)
                     endif
                  else if(SL>0d0)then
                     E=(SAT*EstarLLy-SAB*EstarLRy-SAT*SAB*(ALR-ALL))/(SAT-SAB)
                  else if(SR<0d0)then
                     E=(SAT*EstarRLy-SAB*EstarRRy-SAT*SAB*(ARR-ARL))/(SAT-SAB)
                  else
                     E=(SAL*SAB*EstarRR-SAL*SAT*EstarRL-SAR*SAB*EstarLR+SAR*SAT*EstarLL)/(SAR-SAL)/(SAT-SAB) &
                          & -SAT*SAB/(SAT-SAB)*(AstarT-AstarB)+SAR*SAL/(SAR-SAL)*(BstarR-BstarL)
                  endif

                  if(allow_switch_solver2D .and. (rmin < switch_solv_min_dens)) then
                     ! switch to llf
                     emf(l,i,j,k) = forth*(ERR+ERL+ELR+ELL)+half*Smax*(qRR(l,6)-qLL(l,6))-half*Smax*(qRR(l,7)-qLL(l,7))
                  else
                     ! keep hlld (iriemann2d=5)
                     emf(l,i,j,k) = E
                  endif

               else if(iriemann2d==3)then

                  ! Compute 4 fast magnetosonic velocity relative to x direction
                  qtmp(1)=qLL(l,1); qtmp(2)=qLL(l,2); qtmp(7)=qLL(l,5); qtmp(8)=qLL(l,8)
                  qtmp(3)=qLL(l,3); qtmp(4)=qLL(l,6); qtmp(5)=qLL(l,4); qtmp(6)=qLL(l,7)
#if NENER>0
                  do irad = 1,nener
                     qtmp(nhydro+irad) = qLL(l,nhydro+irad)
                  end do
#endif
                  vLLx=qtmp(3); call find_speed_fast(qtmp,cLLx)
                  qtmp(1)=qLR(l,1); qtmp(2)=qLR(l,2); qtmp(7)=qLR(l,5); qtmp(8)=qLR(l,8)
                  qtmp(3)=qLR(l,3); qtmp(4)=qLR(l,6); qtmp(5)=qLR(l,4); qtmp(6)=qLR(l,7)
#if NENER>0
                  do irad = 1,nener
                     qtmp(nhydro+irad) = qLR(l,nhydro+irad)
                  end do
#endif
                  vLRx=qtmp(3); call find_speed_fast(qtmp,cLRx)
                  qtmp(1)=qRL(l,1); qtmp(2)=qRL(l,2); qtmp(7)=qRL(l,5); qtmp(8)=qRL(l,8)
                  qtmp(3)=qRL(l,3); qtmp(4)=qRL(l,6); qtmp(5)=qRL(l,4); qtmp(6)=qRL(l,7)
#if NENER>0
                  do irad = 1,nener
                     qtmp(nhydro+irad) = qRL(l,nhydro+irad)
                  end do
#endif
                  vRLx=qtmp(3); call find_speed_fast(qtmp,cRLx)
                  qtmp(1)=qRR(l,1); qtmp(2)=qRR(l,2); qtmp(7)=qRR(l,5); qtmp(8)=qRR(l,8)
                  qtmp(3)=qRR(l,3); qtmp(4)=qRR(l,6); qtmp(5)=qRR(l,4); qtmp(6)=qRR(l,7)
#if NENER>0
                  do irad = 1,nener
                     qtmp(nhydro+irad) = qRR(l,nhydro+irad)
                  end do
#endif
                  vRRx=qtmp(3); call find_speed_fast(qtmp,cRRx)

                  ! Compute 4 fast magnetosonic velocity relative to y direction
                  qtmp(1)=qLL(l,1); qtmp(2)=qLL(l,2); qtmp(7)=qLL(l,5); qtmp(8)=qLL(l,8)
                  qtmp(3)=qLL(l,4); qtmp(4)=qLL(l,7); qtmp(5)=qLL(l,3); qtmp(6)=qLL(l,6)
#if NENER>0
                  do irad = 1,nener
                     qtmp(nhydro+irad) = qLL(l,nhydro+irad)
                  end do
#endif
                  vLLy=qtmp(3); call find_speed_fast(qtmp,cLLy)
                  qtmp(1)=qLR(l,1); qtmp(2)=qLR(l,2); qtmp(7)=qLR(l,5); qtmp(8)=qLR(l,8)
                  qtmp(3)=qLR(l,4); qtmp(4)=qLR(l,7); qtmp(5)=qLR(l,3); qtmp(6)=qLR(l,6)
#if NENER>0
                  do irad = 1,nener
                     qtmp(nhydro+irad) = qLR(l,nhydro+irad)
                  end do
#endif
                  vLRy=qtmp(3); call find_speed_fast(qtmp,cLRy)
                  qtmp(1)=qRL(l,1); qtmp(2)=qRL(l,2); qtmp(7)=qRL(l,5); qtmp(8)=qRL(l,8)
                  qtmp(3)=qRL(l,4); qtmp(4)=qRL(l,7); qtmp(5)=qRL(l,3); qtmp(6)=qRL(l,6)
#if NENER>0
                  do irad = 1,nener
                     qtmp(nhydro+irad) = qRL(l,nhydro+irad)
                  end do
#endif
                  vRLy=qtmp(3); call find_speed_fast(qtmp,cRLy)
                  qtmp(1)=qRR(l,1); qtmp(2)=qRR(l,2); qtmp(7)=qRR(l,5); qtmp(8)=qRR(l,8)
                  qtmp(3)=qRR(l,4); qtmp(4)=qRR(l,7); qtmp(5)=qRR(l,3); qtmp(6)=qRR(l,6)
#if NENER>0
                  do irad = 1,nener
                     qtmp(nhydro+irad) = qRR(l,nhydro+irad)
                  end do
#endif
                  vRRy=qtmp(3); call find_speed_fast(qtmp,cRRy)

                  SL=min(min(vLLx,vLRx,VRLx,vRRx)-max(cLLx,cLRx,cRLx,cRRx),zero)
                  SR=max(max(vLLx,vLRx,VRLx,vRRx)+max(cLLx,cLRx,cRLx,cRRx),zero)
                  SB=min(min(vLLy,vLRy,VRLy,vRRy)-max(cLLy,cLRy,cRLy,cRRy),zero)
                  ST=max(max(vLLy,vLRy,VRLy,vRRy)+max(cLLy,cLRy,cRLy,cRRy),zero)

                  emf(l,i,j,k) = (SL*SB*ERR-SL*ST*ERL-SR*SB*ELR+SR*ST*ELL)/(SR-SL)/(ST-SB) &
                       -ST*SB/(ST-SB)*(qRR(l,6)-qLL(l,6)) &
                       +SR*SL/(SR-SL)*(qRR(l,7)-qLL(l,7))

               else if (iriemann2d==4)then

                  ! Compute 4 Alfven velocity relative to x direction
                  qtmp(1)=qLL(l,1); qtmp(2)=qLL(l,2); qtmp(7)=qLL(l,5); qtmp(8)=qLL(l,8)
                  qtmp(3)=qLL(l,3); qtmp(4)=qLL(l,6); qtmp(5)=qLL(l,4); qtmp(6)=qLL(l,7)
                  vLLx=qtmp(3); call find_speed_alfven(qtmp,cLLx)
                  qtmp(1)=qLR(l,1); qtmp(2)=qLR(l,2); qtmp(7)=qLR(l,5); qtmp(8)=qLR(l,8)
                  qtmp(3)=qLR(l,3); qtmp(4)=qLR(l,6); qtmp(5)=qLR(l,4); qtmp(6)=qLR(l,7)
                  vLRx=qtmp(3); call find_speed_alfven(qtmp,cLRx)
                  qtmp(1)=qRL(l,1); qtmp(2)=qRL(l,2); qtmp(7)=qRL(l,5); qtmp(8)=qRL(l,8)
                  qtmp(3)=qRL(l,3); qtmp(4)=qRL(l,6); qtmp(5)=qRL(l,4); qtmp(6)=qRL(l,7)
                  vRLx=qtmp(3); call find_speed_alfven(qtmp,cRLx)
                  qtmp(1)=qRR(l,1); qtmp(2)=qRR(l,2); qtmp(7)=qRR(l,5); qtmp(8)=qRR(l,8)
                  qtmp(3)=qRR(l,3); qtmp(4)=qRR(l,6); qtmp(5)=qRR(l,4); qtmp(6)=qRR(l,7)
                  vRRx=qtmp(3); call find_speed_alfven(qtmp,cRRx)

                  ! Compute 4 Alfven relative to y direction
                  qtmp(1)=qLL(l,1); qtmp(2)=qLL(l,2); qtmp(7)=qLL(l,5); qtmp(8)=qLL(l,8)
                  qtmp(3)=qLL(l,4); qtmp(4)=qLL(l,7); qtmp(5)=qLL(l,3); qtmp(6)=qLL(l,6)
                  vLLy=qtmp(3); call find_speed_alfven(qtmp,cLLy)
                  qtmp(1)=qLR(l,1); qtmp(2)=qLR(l,2); qtmp(7)=qLR(l,5); qtmp(8)=qLR(l,8)
                  qtmp(3)=qLR(l,4); qtmp(4)=qLR(l,7); qtmp(5)=qLR(l,3); qtmp(6)=qLR(l,6)
                  vLRy=qtmp(3); call find_speed_alfven(qtmp,cLRy)
                  qtmp(1)=qRL(l,1); qtmp(2)=qRL(l,2); qtmp(7)=qRL(l,5); qtmp(8)=qRL(l,8)
                  qtmp(3)=qRL(l,4); qtmp(4)=qRL(l,7); qtmp(5)=qRL(l,3); qtmp(6)=qRL(l,6)
                  vRLy=qtmp(3); call find_speed_alfven(qtmp,cRLy)
                  qtmp(1)=qRR(l,1); qtmp(2)=qRR(l,2); qtmp(7)=qRR(l,5); qtmp(8)=qRR(l,8)
                  qtmp(3)=qRR(l,4); qtmp(4)=qRR(l,7); qtmp(5)=qRR(l,3); qtmp(6)=qRR(l,6)
                  vRRy=qtmp(3); call find_speed_alfven(qtmp,cRRy)

                  SL=min(min(vLLx,vLRx,VRLx,vRRx)-max(cLLx,cLRx,cRLx,cRRx),zero)
                  SR=max(max(vLLx,vLRx,VRLx,vRRx)+max(cLLx,cLRx,cRLx,cRRx),zero)
                  SB=min(min(vLLy,vLRy,VRLy,vRRy)-max(cLLy,cLRy,cRLy,cRRy),zero)
                  ST=max(max(vLLy,vLRy,VRLy,vRRy)+max(cLLy,cLRy,cRLy,cRRy),zero)

                  emf(l,i,j,k) = (SL*SB*ERR-SL*ST*ERL-SR*SB*ELR+SR*ST*ELL)/(SR-SL)/(ST-SB) &
                       -ST*SB/(ST-SB)*(qRR(l,6)-qLL(l,6)) &
                       +SR*SL/(SR-SL)*(qRR(l,7)-qLL(l,7))

               else

                  ! find the average value of E
                  E = forth*(ELL+ERL+ELR+ERR)

                  ! call the first solver in the x direction
                  ! density
                  qleft (1) = half*(qLL(l,1)+qLR(l,1))
                  qright(1) = half*(qRR(l,1)+qRL(l,1))

                  ! pressure
                  qleft (2) = half*(qLL(l,2)+qLR(l,2))
                  qright(2) = half*(qRR(l,2)+qRL(l,2))

                  ! vt1 becomes normal velocity
                  qleft (3) = half*(qLL(l,3)+qLR(l,3))
                  qright(3) = half*(qRR(l,3)+qRL(l,3))

                  ! bt1 becomes normal magnetic field
                  qleft (4) = half*(qLL(l,6)+qLR(l,6))
                  qright(4) = half*(qRR(l,6)+qRL(l,6))

                  ! vt2 becomes transverse velocity field
                  qleft (5) = half*(qLL(l,4)+qLR(l,4))
                  qright(5) = half*(qRR(l,4)+qRL(l,4))

                  ! bt2 becomes transverse magnetic field
                  qleft (6) = half*(qLL(l,7)+qLR(l,7))
                  qright(6) = half*(qRR(l,7)+qRL(l,7))

                  ! velocity component perp. to the plane is now transverse
                  qleft (7) = half*(qLL(l,5)+qLR(l,5))
                  qright(7) = half*(qRR(l,5)+qRL(l,5))

                  ! magnetic field component perp. to the plane is now transverse
                  qleft (8) = half*(qLL(l,8)+qLR(l,8))
                  qright(8) = half*(qRR(l,8)+qRL(l,8))


#if NENER>0
                  !non-thermal energies
                  do irad = 1,nener
                     qleft (nhydro+irad) = half*(qLL(l,nhydro+irad)+qLR(l,nhydro+irad))
                     qright(nhydro+irad) = half*(qRR(l,nhydro+irad)+qRL(l,nhydro+irad))
                  end do
#endif

                  zero_flux = 0.0
                  SELECT CASE (iriemann2d)
                  CASE (1)
                     CALL athena_roe   (qleft,qright,fmean_x,zero_flux)
                  CASE (0)
                     CALL lax_friedrich(qleft,qright,fmean_x,zero_flux)
                  CASE (2)
                     CALL upwind       (qleft,qright,fmean_x,zero_flux)
                  CASE DEFAULT
                     write(*,*)'unknown 2D riemann solver'
                     call clean_stop
                  END SELECT

                  ! call the second solver in the y direction
                  ! density
                  qleft (1) = half*(qLL(l,1)+qRL(l,1))
                  qright(1) = half*(qRR(l,1)+qLR(l,1))

                  ! pressure
                  qleft (2) = half*(qLL(l,2)+qRL(l,2))
                  qright(2) = half*(qRR(l,2)+qLR(l,2))

                  ! vt2 becomes normal velocity
                  qleft (3) = half*(qLL(l,4)+qRL(l,4))
                  qright(3) = half*(qRR(l,4)+qLR(l,4))

                  ! bt2 becomes normal magnetic field
                  qleft (4) = half*(qLL(l,7)+qRL(l,7))
                  qright(4) = half*(qRR(l,7)+qLR(l,7))

                  ! vt1 becomes transverse velocity field
                  qleft (5) = half*(qLL(l,3)+qRL(l,3))
                  qright(5) = half*(qRR(l,3)+qLR(l,3))

                  ! bt1 becomes transverse magnetic field
                  qleft (6) = half*(qLL(l,6)+qRL(l,6))
                  qright(6) = half*(qRR(l,6)+qLR(l,6))

                  ! velocity component perp. to the plane is now transverse
                  qleft (7) = half*(qLL(l,5)+qRL(l,5))
                  qright(7) = half*(qRR(l,5)+qLR(l,5))

                  ! magnetic field component perp. to the plane is now transverse
                  qleft (8) = half*(qLL(l,8)+qRL(l,8))
                  qright(8) = half*(qRR(l,8)+qLR(l,8))

#if NENER>0
                  !non-thermal energies
                  do irad = 1,nener
                     qleft (nhydro+irad) = half*(qLL(l,nhydro+irad)+qRL(l,nhydro+irad))
                     qright(nhydro+irad) = half*(qRR(l,nhydro+irad)+qLR(l,nhydro+irad))
                  end do
#endif

                  zero_flux = 0.
                  SELECT CASE (iriemann2d)
                  CASE (1)
                     CALL athena_roe   (qleft,qright,fmean_y,zero_flux)
                  CASE (0)
                     CALL lax_friedrich(qleft,qright,fmean_y,zero_flux)
                  CASE (2)
                     CALL upwind       (qleft,qright,fmean_y,zero_flux)
                  CASE DEFAULT
                     write(*,*)'unknown 2D riemann solver'
                     call clean_stop
                  END SELECT

                  ! compute the final value of E including the 2D diffusive
                  ! terms that ensure stability
                  emf(l,i,j,k) = E + (fmean_x(6) - fmean_y(6))

               endif

            END DO
        END DO
     END DO
  END DO


END SUBROUTINE cmp_mag_flx
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine ctoprim(uin,q,bf,gravin,dt,ngrid)
  use amr_parameters
  use hydro_parameters
  use const
  implicit none

  integer ::ngrid
  real(dp)::dt
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar+3)::uin
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:ndim)::gravin
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar)::q
  real(dp),dimension(1:nvector,iu1:iu2+1,ju1:ju2+1,ku1:ku2+1,1:3)::bf

  integer ::i, j, k, l, idim
  real(dp)::eint, smalle, smallp, etot
  real(dp),dimension(1:nvector),save::eken,emag,erad

#if NENER>0
  integer::irad
#endif
#if NVAR>NHYDRO+NENER
  integer::n
#endif

  smalle = smallc**2/gamma/(gamma-one)
  smallp = smallr*smallc**2/gamma

  ! Store face centered magnetic field
  do k = ku1, ku2
     do j = ju1, ju2
        do i = iu1, iu2+1
           DO l = 1, ngrid
              if(i<=iu2)then
                 bf(l,i,j,k,1) = uin(l,i,j,k,6)
              else
                 bf(l,i,j,k,1) = uin(l,i-1,j,k,nvar+1)
              endif
           END DO
        end do
     end do
  end do
  do k = ku1, ku2
     do j = ju1, ju2+1
        do i = iu1, iu2
           DO l = 1, ngrid
              if(j<=ju2)then
                 bf(l,i,j,k,2) = uin(l,i,j,k,7)
              else
                 bf(l,i,j,k,2) = uin(l,i,j-1,k,nvar+2)
              endif
           END DO
        end do
     end do
  end do
  do k = ku1, ku2+1
     do j = ju1, ju2
        do i = iu1, iu2
           DO l = 1, ngrid
              if(k<=ku2)then
                 bf(l,i,j,k,3) = uin(l,i,j,k,8)
              else
                 bf(l,i,j,k,3) = uin(l,i,j,k-1,nvar+3)
              endif
           END DO
        end do
     end do
  end do

  ! Convert to primitive variable
  do k = ku1, ku2
     do j = ju1, ju2
        do i = iu1, iu2

           ! Compute density
           do l = 1, ngrid
              q(l,i,j,k,1) = max(uin(l,i,j,k,1),smallr)
           end do

           ! Debug
           if(debug)then
              do l = 1, ngrid
                 if(uin(l,i,j,k,1).le.smallr)then
                    write(*,*)'negative density'
                    write(*,*)uin(l,i,j,k,1)
                    stop
                 end if
              end do
           end if

           ! Compute velocities
           do l = 1, ngrid
              q(l,i,j,k,2) = uin(l,i,j,k,2)/q(l,i,j,k,1)
              q(l,i,j,k,3) = uin(l,i,j,k,3)/q(l,i,j,k,1)
              q(l,i,j,k,4) = uin(l,i,j,k,4)/q(l,i,j,k,1)
           end do

           ! Compute cell centered magnetic field
           DO l = 1, ngrid
              q(l,i,j,k,6) = (uin(l,i,j,k,6)+uin(l,i,j,k,nvar+1))*half
              q(l,i,j,k,7) = (uin(l,i,j,k,7)+uin(l,i,j,k,nvar+2))*half
              q(l,i,j,k,8) = (uin(l,i,j,k,8)+uin(l,i,j,k,nvar+3))*half
           END DO

           ! Compute specific kinetic energy and magnetic energy
           do l = 1, ngrid
              eken(l) = half*(q(l,i,j,k,2)**2+q(l,i,j,k,3)**2+q(l,i,j,k,4)**2)
              emag(l) = half*(q(l,i,j,k,6)**2+q(l,i,j,k,7)**2+q(l,i,j,k,8)**2)
           end do

           ! Compute non-thermal pressure
           erad = zero
#if NENER>0
           do irad = 1,nener
              do l = 1, ngrid
                 q(l,i,j,k,nhydro+irad) = (gamma_rad(irad)-one)*uin(l,i,j,k,nhydro+irad)
                 erad(l) = erad(l)+uin(l,i,j,k,nhydro+irad)
              end do
           enddo
#endif

           ! Compute thermal pressure through EOS
           do l = 1, ngrid
              etot = uin(l,i,j,k,5) - emag(l) -erad(l)
              eint = etot/q(l,i,j,k,1)-eken(l)
              q(l,i,j,k,5)=MAX((gamma-one)*q(l,i,j,k,1)*eint,smallp)
           end do

           ! Gravity predictor step
           do idim = 1, ndim
              do l = 1, ngrid
                 q(l,i,j,k,idim+1) = q(l,i,j,k,idim+1) + gravin(l,i,j,k,idim)*dt*half
              end do
           end do

        end do
     end do
  end do

  ! Passive scalar
#if NVAR>NHYDRO+NENER
  do n = 9+nener, nvar
     do k = ku1, ku2
        do j = ju1, ju2
           do i = iu1, iu2
              do l = 1, ngrid
                 q(l,i,j,k,n) = uin(l,i,j,k,n)/q(l,i,j,k,1)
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
subroutine uslope(q,dq,bf,dbf,dx,dt,ngrid)
  use amr_parameters
  use hydro_parameters
  use const
  implicit none

  integer::ngrid
  real(dp)::dx,dt
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar)::q
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim)::dq
  real(dp),dimension(1:nvector,iu1:iu2+1,ju1:ju2+1,ku1:ku2+1,1:3)::bf
  real(dp),dimension(1:nvector,iu1:iu2+1,ju1:ju2+1,ku1:ku2+1,1:3,1:ndim)::dbf

  ! local arrays
  integer::i, j, k, l, n
  real(dp)::dsgn, dlim, dcen, dlft, drgt, slop
  real(dp)::vmin,vmax,dff
  integer::ilo,ihi,jlo,jhi,klo,khi

#if NDIM==1
  real(dp)::dfx
#endif

#if NDIM==2
  real(dp)::dfx,dfy
  real(dp)::dfll,dflm,dflr,dfml,dfmm,dfmr,dfrl,dfrm,dfrr
#endif

#if NDIM==3
  real(dp)::dfx,dfy,dfz
  real(dp)::dflll,dflml,dflrl,dfmll,dfmml,dfmrl,dfrll,dfrml,dfrrl
  real(dp)::dfllm,dflmm,dflrm,dfmlm,dfmmm,dfmrm,dfrlm,dfrmm,dfrrm
  real(dp)::dfllr,dflmr,dflrr,dfmlr,dfmmr,dfmrr,dfrlr,dfrmr,dfrrr
#endif

  ilo=MIN(1,iu1+1); ihi=MAX(1,iu2-1)
  jlo=MIN(1,ju1+1); jhi=MAX(1,ju2-1)
  klo=MIN(1,ku1+1); khi=MAX(1,ku2-1)

#if NDIM==1
  if(slope_type==0)then
    dq=zero
  else if(slope_type==1.or.slope_type==2)then  ! minmod or average
    do n = 1, nvar
       do k = klo, khi
          do j = jlo, jhi
             do i = ilo, ihi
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
              end do
           end do
        end do
     end do
  else
     write(*,*)'Unknown slope type',dx,dt
     stop
  end if
#endif

#if NDIM==2
  if(slope_type==0)then
    dq=zero
  else if(slope_type==1.or.slope_type==2)then  ! minmod or average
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
  ! 1D transverse TVD slopes for face-centered magnetic fields
  ! Bx along direction Y
  if (slope_mag_type==0) then
    dbf=zero
  else if (slope_mag_type==1 .or. slope_mag_type==2) then
    do k = klo, khi
       do j = jlo, jhi
          do i = ilo, ihi+1 ! WARNING HERE
             do l = 1, ngrid
                dlft = slope_mag_type*(bf(l,i,j  ,k,1) - bf(l,i,j-1,k,1))
                drgt = slope_mag_type*(bf(l,i,j+1,k,1) - bf(l,i,j  ,k,1))
                dcen = half*(dlft+drgt)/slope_mag_type
                dsgn = sign(one, dcen)
                slop = min(abs(dlft),abs(drgt))
                dlim = slop
                if((dlft*drgt)<=zero)dlim=zero
                dbf(l,i,j,k,1,1) = dsgn*min(dlim,abs(dcen))
             end do
          enddo
       end do
    end do
    ! By along direction X
    do k = klo, khi
       do j = jlo, jhi+1 ! WARNING HERE
          do i = ilo, ihi
             do l = 1, ngrid
                dlft = slope_mag_type*(bf(l,i  ,j,k,2) - bf(l,i-1,j,k,2))
                drgt = slope_mag_type*(bf(l,i+1,j,k,2) - bf(l,i  ,j,k,2))
                dcen = half*(dlft+drgt)/slope_mag_type
                dsgn = sign(one, dcen)
                slop = min(abs(dlft),abs(drgt))
                dlim = slop
                if((dlft*drgt)<=zero)dlim=zero
                dbf(l,i,j,k,2,1) = dsgn*min(dlim,abs(dcen))
             end do
          enddo
       end do
    end do
  else
     write(*,*)'Unknown mag. slope type',dx,dt
     stop
  endif
#endif

#if NDIM==3
  if(slope_type==0)then
    dq=zero
  else if(slope_type==1.or.slope_type==2)then  ! minmod or average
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
                 ! slopes in third coordinate direction
                 do l = 1, ngrid
                    dlft = q(l,i,j,k  ,n) - q(l,i,j,k-1,n)
                    drgt = q(l,i,j,k+1,n) - q(l,i,j,k  ,n)
                    dcen = half*(dlft+drgt)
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
  else
     write(*,*)'Unknown slope type',dx,dt
     stop
  endif

  ! 2D transverse TVD slopes for face-centered magnetic fields
  if(slope_mag_type==0)then
    dbf=zero
  else if(slope_mag_type==1 .or. slope_mag_type==2)then  ! minmod or average
     ! Bx along direction Y and Z
     do k = klo, khi
        do j = jlo, jhi
           do i = ilo, ihi+1 ! WARNING HERE
              ! slopes in first coordinate direction
              do l = 1, ngrid
                 dlft = slope_mag_type*(bf(l,i,j  ,k,1) - bf(l,i,j-1,k,1))
                 drgt = slope_mag_type*(bf(l,i,j+1,k,1) - bf(l,i,j  ,k,1))
                 dcen = half*(dlft+drgt)/slope_mag_type
                 dsgn = sign(one, dcen)
                 slop = min(abs(dlft),abs(drgt))
                 dlim = slop
                 if((dlft*drgt)<=zero)dlim=zero
                 dbf(l,i,j,k,1,1) = dsgn*min(dlim,abs(dcen))
              end do
              ! slopes in second coordinate direction
              do l = 1, ngrid
                 dlft = slope_mag_type*(bf(l,i,j,k  ,1) - bf(l,i,j,k-1,1))
                 drgt = slope_mag_type*(bf(l,i,j,k+1,1) - bf(l,i,j,k  ,1))
                 dcen = half*(dlft+drgt)/slope_mag_type
                 dsgn = sign(one,dcen)
                 slop = min(abs(dlft),abs(drgt))
                 dlim = slop
                 if((dlft*drgt)<=zero)dlim=zero
                 dbf(l,i,j,k,1,2) = dsgn*min(dlim,abs(dcen))
              end do
           end do
        end do
     end do

     ! By along direction X and Z
     do k = klo, khi
        do j = jlo, jhi+1 ! WARNING HERE
           do i = ilo, ihi
              ! slopes in first coordinate direction
              do l = 1, ngrid
                 dlft = slope_mag_type*(bf(l,i  ,j,k,2) - bf(l,i-1,j,k,2))
                 drgt = slope_mag_type*(bf(l,i+1,j,k,2) - bf(l,i  ,j,k,2))
                 dcen = half*(dlft+drgt)/slope_mag_type
                 dsgn = sign(one, dcen)
                 slop = min(abs(dlft),abs(drgt))
                 dlim = slop
                 if((dlft*drgt)<=zero)dlim=zero
                 dbf(l,i,j,k,2,1) = dsgn*min(dlim,abs(dcen))
              end do
              ! slopes in second coordinate direction
              do l = 1, ngrid
                 dlft = slope_mag_type*(bf(l,i,j,k  ,2) - bf(l,i,j,k-1,2))
                 drgt = slope_mag_type*(bf(l,i,j,k+1,2) - bf(l,i,j,k  ,2))
                 dcen = half*(dlft+drgt)/slope_mag_type
                 dsgn = sign(one,dcen)
                 slop = min(abs(dlft),abs(drgt))
                 dlim = slop
                 if((dlft*drgt)<=zero)dlim=zero
                 dbf(l,i,j,k,2,2) = dsgn*min(dlim,abs(dcen))
              end do
           end do
        end do
     end do

     ! Bz along direction X and Y
     do k = klo, khi+1 ! WARNING HERE
        do j = jlo, jhi
           do i = ilo, ihi
              ! slopes in first coordinate direction
              do l = 1, ngrid
                 dlft = slope_mag_type*(bf(l,i  ,j,k,3) - bf(l,i-1,j,k,3))
                 drgt = slope_mag_type*(bf(l,i+1,j,k,3) - bf(l,i  ,j,k,3))
                 dcen = half*(dlft+drgt)/slope_mag_type
                 dsgn = sign(one, dcen)
                 slop = min(abs(dlft),abs(drgt))
                 dlim = slop
                 if((dlft*drgt)<=zero)dlim=zero
                 dbf(l,i,j,k,3,1) = dsgn*min(dlim,abs(dcen))
              end do
              ! slopes in second coordinate direction
              do l = 1, ngrid
                 dlft = slope_mag_type*(bf(l,i,j  ,k,3) - bf(l,i,j-1,k,3))
                 drgt = slope_mag_type*(bf(l,i,j+1,k,3) - bf(l,i,j  ,k,3))
                 dcen = half*(dlft+drgt)/slope_mag_type
                 dsgn = sign(one,dcen)
                 slop = min(abs(dlft),abs(drgt))
                 dlim = slop
                 if((dlft*drgt)<=zero)dlim=zero
                 dbf(l,i,j,k,3,2) = dsgn*min(dlim,abs(dcen))
              end do
           end do
        end do
     end do
  else if(slope_mag_type==7)then
     ! Bx along direction Y and Z
     do k = klo, khi
        do j = jlo, jhi
           do i = ilo, ihi+1 ! WARNING HERE
              ! slopes in first coordinate direction
              do l = 1, ngrid
                 dlft = bf(l,i,j  ,k,1) - bf(l,i,j-1,k,1)
                 drgt = bf(l,i,j+1,k,1) - bf(l,i,j  ,k,1)
                 if((dlft*drgt)<=zero) then
                    dbf(l,i,j,k,1,1) = zero
                 else
                    dbf(l,i,j,k,1,1) = 2*dlft*drgt/(dlft+drgt)
                 end if
              end do
              ! slopes in second coordinate direction
              do l = 1, ngrid
                 dlft = bf(l,i,j,k  ,1) - bf(l,i,j,k-1,1)
                 drgt = bf(l,i,j,k+1,1) - bf(l,i,j,k  ,1)
                 if((dlft*drgt)<=zero) then
                    dbf(l,i,j,k,1,2) = zero
                 else
                    dbf(l,i,j,k,1,2) = 2*dlft*drgt/(dlft+drgt)
                 end if
              end do
           end do
        end do
     end do

     ! By along direction X and Z
     do k = klo, khi
        do j = jlo, jhi+1 ! WARNING HERE
           do i = ilo, ihi
              ! slopes in first coordinate direction
              do l = 1, ngrid
                 dlft = bf(l,i  ,j,k,2) - bf(l,i-1,j,k,2)
                 drgt = bf(l,i+1,j,k,2) - bf(l,i  ,j,k,2)
                 if((dlft*drgt)<=zero) then
                    dbf(l,i,j,k,2,1) = zero
                 else
                    dbf(l,i,j,k,2,1) = 2*dlft*drgt/(dlft+drgt)
                 end if
              end do
              ! slopes in second coordinate direction
              do l = 1, ngrid
                 dlft = bf(l,i,j,k  ,2) - bf(l,i,j,k-1,2)
                 drgt = bf(l,i,j,k+1,2) - bf(l,i,j,k  ,2)
                 if((dlft*drgt)<=zero) then
                    dbf(l,i,j,k,2,2) = zero
                 else
                    dbf(l,i,j,k,2,2) = 2*dlft*drgt/(dlft+drgt)
                 end if
              end do
           end do
        end do
     end do

     ! Bz along direction X and Y
     do k = klo, khi+1 ! WARNING HERE
        do j = jlo, jhi
           do i = ilo, ihi
              ! slopes in first coordinate direction
              do l = 1, ngrid
                 dlft = bf(l,i  ,j,k,3) - bf(l,i-1,j,k,3)
                 drgt = bf(l,i+1,j,k,3) - bf(l,i  ,j,k,3)
                 if((dlft*drgt)<=zero) then
                    dbf(l,i,j,k,3,1) = zero
                 else
                    dbf(l,i,j,k,3,1) = 2*dlft*drgt/(dlft+drgt)
                 end if
              end do
              ! slopes in second coordinate direction
              do l = 1, ngrid
                 dlft = bf(l,i,j  ,k,3) - bf(l,i,j-1,k,3)
                 drgt = bf(l,i,j+1,k,3) - bf(l,i,j  ,k,3)
                 if((dlft*drgt)<=zero) then
                    dbf(l,i,j,k,3,2) = zero
                 else
                    dbf(l,i,j,k,3,2) = 2*dlft*drgt/(dlft+drgt)
                 end if
              end do
           end do
        end do
     end do
  else if(slope_mag_type==8)then
     ! Bx along direction Y and Z
     do k = klo, khi
        do j = jlo, jhi
           do i = ilo, ihi+1 ! WARNING HERE
              ! slopes in first coordinate direction
              do l = 1, ngrid
                 dlft = bf(l,i,j  ,k,1) - bf(l,i,j-1,k,1)
                 drgt = bf(l,i,j+1,k,1) - bf(l,i,j  ,k,1)
                 dcen = half*(dlft+drgt)
                 dsgn = sign(one, dcen)
                 slop = min(slope_theta*abs(dlft),slope_theta*abs(drgt))
                 dlim = slop
                 if((dlft*drgt)<=zero)dlim=zero
                 dbf(l,i,j,k,1,1) = dsgn*min(dlim,abs(dcen))
              end do
              ! slopes in second coordinate direction
              do l = 1, ngrid
                 dlft = bf(l,i,j,k  ,1) - bf(l,i,j,k-1,1)
                 drgt = bf(l,i,j,k+1,1) - bf(l,i,j,k  ,1)
                 dcen = half*(dlft+drgt)
                 dsgn = sign(one, dcen)
                 slop = min(slope_theta*abs(dlft),slope_theta*abs(drgt))
                 dlim = slop
                 if((dlft*drgt)<=zero)dlim=zero
                 dbf(l,i,j,k,1,2) = dsgn*min(dlim,abs(dcen))
              end do
           end do
        end do
     end do

     ! By along direction X and Z
     do k = klo, khi
        do j = jlo, jhi+1 ! WARNING HERE
           do i = ilo, ihi
              ! slopes in first coordinate direction
              do l = 1, ngrid
                 dlft = bf(l,i  ,j,k,2) - bf(l,i-1,j,k,2)
                 drgt = bf(l,i+1,j,k,2) - bf(l,i  ,j,k,2)
                 dcen = half*(dlft+drgt)
                 dsgn = sign(one, dcen)
                 slop = min(slope_theta*abs(dlft),slope_theta*abs(drgt))
                 dlim = slop
                 if((dlft*drgt)<=zero)dlim=zero
                 dbf(l,i,j,k,2,1) = dsgn*min(dlim,abs(dcen))
              end do
              ! slopes in second coordinate direction
              do l = 1, ngrid
                 dlft = bf(l,i,j,k  ,2) - bf(l,i,j,k-1,2)
                 drgt = bf(l,i,j,k+1,2) - bf(l,i,j,k  ,2)
                 dcen = half*(dlft+drgt)
                 dsgn = sign(one, dcen)
                 slop = min(slope_theta*abs(dlft),slope_theta*abs(drgt))
                 dlim = slop
                 if((dlft*drgt)<=zero)dlim=zero
                 dbf(l,i,j,k,2,2) = dsgn*min(dlim,abs(dcen))
              end do
           end do
        end do
     end do

     ! Bz along direction X and Y
     do k = klo, khi+1 ! WARNING HERE
        do j = jlo, jhi
           do i = ilo, ihi
              ! slopes in first coordinate direction
              do l = 1, ngrid
                 dlft = bf(l,i  ,j,k,3) - bf(l,i-1,j,k,3)
                 drgt = bf(l,i+1,j,k,3) - bf(l,i  ,j,k,3)
                 dcen = half*(dlft+drgt)
                 dsgn = sign(one, dcen)
                 slop = min(slope_theta*abs(dlft),slope_theta*abs(drgt))
                 dlim = slop
                 if((dlft*drgt)<=zero)dlim=zero
                 dbf(l,i,j,k,3,1) = dsgn*min(dlim,abs(dcen))
              end do
              ! slopes in second coordinate direction
              do l = 1, ngrid
                 dlft = bf(l,i,j  ,k,3) - bf(l,i,j-1,k,3)
                 drgt = bf(l,i,j+1,k,3) - bf(l,i,j  ,k,3)
                 dcen = half*(dlft+drgt)
                 dsgn = sign(one, dcen)
                 slop = min(slope_theta*abs(dlft),slope_theta*abs(drgt))
                 dlim = slop
                 if((dlft*drgt)<=zero)dlim=zero
                 dbf(l,i,j,k,3,2) = dsgn*min(dlim,abs(dcen))
              end do
           end do
        end do
     end do
  else
     write(*,*)'Unknown slope_mag_type'
     stop
  endif
#endif

end subroutine uslope
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine uslope_char_mhd(q,dq,ngrid)
  use amr_parameters
  use hydro_parameters
  use const
  implicit none

  ! Characteristic-variable TVD slope limiting on the fast-magnetosonic +
  ! entropy block (rho, u_n, P[, P_rad]) in MHD with positivity fallback to
  ! component-wise TVD slopes. Magnetic fields (6..8) and face slopes dbf are
  ! untouched so Constrained Transport div(B)=0 is preserved to machine precision.
  integer::ngrid
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar)::q
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:nvar,1:ndim)::dq

  integer::i,j,k,l,idim,inorm
  integer::ilo,ihi,jlo,jhi,klo,khi
  integer::di,dj,dk
  real(dp)::r0,p0,bx0,by0,bz0,b2,c2_s,c0,c2,rc2,inv_c,inv_rc2,inv_c2,smallp_floor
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
                 r0  = max(q(l,i,j,k,1), smallr)
                 p0  = max(q(l,i,j,k,5), r0*smallp_floor/smallr)
                 bx0 = q(l,i,j,k,6)
                 by0 = q(l,i,j,k,7)
                 bz0 = q(l,i,j,k,8)
                 b2  = bx0*bx0 + by0*by0 + bz0*bz0

                 c2_s = gamma * p0
#if NENER>0
                 do irad = 1, nener
                    c2_s = c2_s + gamma_rad(irad) * q(l,i,j,k,nhydro+irad)
                 end do
#endif
                 ! Fast magnetosonic upper bound speed sqrt((gamma*P + B^2)/rho)
                 c2 = max((c2_s + b2) / r0, smallc**2)
                 c0 = sqrt(c2)
                 rc2 = r0 * c2
                 inv_c   = one / c0
                 inv_c2  = one / c2
                 inv_rc2 = one / rc2

                 ! Left and right primitive differences
                 drL = q(l,i,j,k,1)     - q(l,i-di,j-dj,k-dk,1)
                 duL = q(l,i,j,k,inorm) - q(l,i-di,j-dj,k-dk,inorm)
                 dpL = q(l,i,j,k,5)     - q(l,i-di,j-dj,k-dk,5)

                 drR = q(l,i+di,j+dj,k+dk,1)     - q(l,i,j,k,1)
                 duR = q(l,i+di,j+dj,k+dk,inorm) - q(l,i,j,k,inorm)
                 dpR = q(l,i+di,j+dj,k+dk,5)     - q(l,i,j,k,5)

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

                 wmL = half * (dptotL * inv_rc2 - duL * inv_c)
                 wmR = half * (dptotR * inv_rc2 - duR * inv_c)
                 wpL = half * (dptotL * inv_rc2 + duL * inv_c)
                 wpR = half * (dptotR * inv_rc2 + duR * inv_c)
                 w0L = drL - dptotL * inv_c2
                 w0R = drR - dptotR * inv_c2

                 wm = tvd_limit_val_mhd(wmL, wmR)
                 wp = tvd_limit_val_mhd(wpL, wpR)
                 w0 = tvd_limit_val_mhd(w0L, w0R)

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
                    we(irad) = tvd_limit_val_mhd(weL, weR)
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
                    dq(l,i,j,k,5,    idim) = dq_p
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

  pure real(dp) function tvd_limit_val_mhd(dl, dr) result(res)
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
  end function tvd_limit_val_mhd

end subroutine uslope_char_mhd
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine apply_thinc_bvd_mhd(q,dq,qm,qp,dx,dy,dz,dt,ngrid)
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

  ! Face-wise 2-stage THINC + BVD reconstruction for MHD with exact tanh
  ! half-step characteristic time shift on contact-advected fields (density,
  ! non-thermal energies, passive scalars) and total-pressure shock sensor.
  ! Magnetic field components (6..8) and Constrained Transport EMFs are never
  ! modified, preserving div(B)=0 and exact oct-boundary flux conservation.
  integer::i,j,k,l,n,idim,inorm
  integer::ilo,ihi,jlo,jhi,klo,khi
  integer::i_lo,i_hi,j_lo,j_hi,k_lo,k_hi,di,dj,dk
  real(dp)::beta1,cosh_b1,tanh_b1,beta2,cosh_b2,tanh_b2
  real(dp)::dtdx_dir,smallp_floor
  real(dp)::qLm,qL0,qLp,qRm,qR0,qRp
  real(dp)::qL_muscl,qR_muscl,bv_best,bv_try
  real(dp)::qL_s1,qR_s1,qL_t1,qR_t1,qL_s2,qR_s2,qL_t2,qR_t2
  real(dp)::qL_fin,qR_fin,uL,uR,ptotL,ptotR,rL,rR,dp_rel,dr_rel,deltaL,deltaR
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
        ! Never modify magnetic field components (6..8)
        if(n >= 6 .and. n <= 8) cycle
        ! When thinc_only_contact=.true., skip velocities (2..4) and thermal pressure (5)
        if(thinc_only_contact .and. n > 1 .and. n <= 5) cycle
        if(scal_none .and. n > nhydro + nener) cycle
        use_tt = thinc_time_trace .and. (n == 1 .or. n > nhydro)

        do k = k_lo, k_hi
           do j = j_lo, j_hi
              do i = i_lo, i_hi
                 do l = 1, ngrid
                    if(n == 1) dens_used(l,i,j,k) = .false.
                    if(scal_dgate .and. n > nhydro + nener)then
                       if(.not. dens_used(l,i,j,k)) cycle
                    endif

                    ! Shared compressive total-pressure shock sensor (P2) + contact gate (P3)
                    ptotL = q(l,i-di,j-dj,k-dk,5) + half*( &
                         & q(l,i-di,j-dj,k-dk,6)**2 + q(l,i-di,j-dj,k-dk,7)**2 + q(l,i-di,j-dj,k-dk,8)**2)
                    ptotR = q(l,i   ,j   ,k   ,5) + half*( &
                         & q(l,i   ,j   ,k   ,6)**2 + q(l,i   ,j   ,k   ,7)**2 + q(l,i   ,j   ,k   ,8)**2)
                    uL = q(l,i-di,j-dj,k-dk,inorm)
                    uR = q(l,i   ,j   ,k   ,inorm)
                    if(abs(ptotR - ptotL) > shock_pjump * min(ptotL, ptotR) .and. (uL - uR) > zero) cycle
                    if(thinc_contact_eps > zero)then
                       rL = max(q(l,i-di,j-dj,k-dk,1), smallr)
                       rR = max(q(l,i   ,j   ,k   ,1), smallr)
                       dp_rel = abs(ptotR - ptotL) / max(min(ptotL, ptotR), smallp_floor)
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
                    call thinc_eval_face_mhd(qLm,qL0,qLp,qL_muscl,beta1,cosh_b1,tanh_b1,.true. ,deltaL,qL_s1,qL_t1,usedL1)
                    call thinc_eval_face_mhd(qRm,qR0,qRp,qR_muscl,beta1,cosh_b1,tanh_b1,.false.,deltaR,qR_s1,qR_t1,usedR1)
                    bv_try = abs(qR_s1 - qL_s1)
                    if(bv_try < bv_best)then
                       bv_best = bv_try
                       picked_thinc = .true.
                       qL_fin = qL_t1; qR_fin = qR_t1
                       usedL_fin = usedL1; usedR_fin = usedR1
                    endif

                    ! Stage 2: sharper THINC with beta2 (if enabled)
                    if(use_stage2)then
                       call thinc_eval_face_mhd(qLm,qL0,qLp,qL_muscl,beta2,cosh_b2,tanh_b2,.true. ,deltaL,qL_s2,qL_t2,usedL2)
                       call thinc_eval_face_mhd(qRm,qR0,qRp,qR_muscl,beta2,cosh_b2,tanh_b2,.false.,deltaR,qR_s2,qR_t2,usedR2)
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
                       else if(n == 5)then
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

  pure subroutine thinc_eval_face_mhd(qm1,q0,qp1,q_fb,beta,cosh_b,tanh_b,is_right,delta,q_sp,q_sh,used)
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
  end subroutine thinc_eval_face_mhd

end subroutine apply_thinc_bvd_mhd
#if NDIM>1
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine apply_thinc_qq_bvd_mhd(q,dq,qm,qp,dx,dy,dz,dt,ngrid)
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

  ! Multidimensional THINC/QQ + BVD reconstruction for MHD (Xie & Xiao 2017).
  ! Magnetic field components (6..8) and Constrained Transport EMFs are never
  ! modified, preserving div(B)=0 and exact oct-boundary flux conservation.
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
  real(dp)::ptotL,ptotR,rL,rR,dp_rel,dr_rel,uL,uR,qL_muscl,qR_muscl,qL_sp,qR_sp,qL_sh,qR_sh
  real(dp)::qL_sp1,qR_sp1,qL_sh1,qR_sh1,qL_sp2,qR_sp2,qL_sh2,qR_sh2,bv_best,bv_try
  real(dp)::dxL,dyL,dzL,dxR,dyR,dzR,restL,restR,newL,newR
  real(dp)::xf,yf,zf,w_vol,w_face,w_tmp,beta1,beta2,eps_flat_c
  real(dp)::sn(-1:1,-1:1,-1:1)
  real(dp),parameter::gp(2) = (/ -0.2886751345948129d0, +0.2886751345948129d0 /)
  real(dp),parameter::eps_c    = 1.0d-4
  real(dp),parameter::k_cap    = 2.0d0
  logical::use_tt,use_stage2,picked_qq,use_mw,conv_ok,scal_none,scal_dgate

  logical ,dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2),save::is_if,r_is_if
  logical ,dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:ndim),save::dens_face_qq
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2),save::c_qmin,c_dq,c_d1,c_d2
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2),save::c_nx,c_ny,c_nz
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2),save::c_kxx,c_kyy,c_kzz,c_kxy,c_kxz,c_kyz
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
     if(n >= 6 .and. n <= 8) cycle
     if(thinc_only_contact .and. n > 1 .and. n <= 5) cycle
     if(scal_none .and. n > nhydro + nener) cycle
     use_tt = thinc_time_trace .and. (n == 1 .or. n > nhydro)
     use_mw = (n > nhydro + nener)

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

                 call solve_qq_d_mhd(beta, C_avg, p_mean, nx_c,ny_c,nz_c, kxx_c,kyy_c,kzz_c,kxy_c,kxz_c,kyz_c, d_val, conv_ok)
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

                    ptotL = q(l,i-di,j-dj,k-dk,5) + half*( &
                         & q(l,i-di,j-dj,k-dk,6)**2 + q(l,i-di,j-dj,k-dk,7)**2 + q(l,i-di,j-dj,k-dk,8)**2)
                    ptotR = q(l,i   ,j   ,k   ,5) + half*( &
                         & q(l,i   ,j   ,k   ,6)**2 + q(l,i   ,j   ,k   ,7)**2 + q(l,i   ,j   ,k   ,8)**2)
                    uL = q(l,i-di,j-dj,k-dk,inorm)
                    uR = q(l,i   ,j   ,k   ,inorm)
                    if(abs(ptotR - ptotL) > shock_pjump * min(ptotL, ptotR) .and. (uL - uR) > zero) cycle
                    if(thinc_contact_eps > zero)then
                       rL = max(q(l,i-di,j-dj,k-dk,1), smallr)
                       rR = max(q(l,i   ,j   ,k   ,1), smallr)
                       dp_rel = abs(ptotR - ptotL) / max(min(ptotL, ptotR), smallp_floor)
                       dr_rel = abs(rR - rL) / min(rL, rR)
                       if(dp_rel > thinc_contact_eps * dr_rel .and. dp_rel > 1.0d-6) cycle
                    endif

                    qL_muscl = q(l,i-di,j-dj,k-dk,n) + half*dq(l,i-di,j-dj,k-dk,n,idim)
                    qR_muscl = q(l,i   ,j   ,k   ,n) - half*dq(l,i   ,j   ,k   ,n,idim)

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
                       call eval_qq_face_mhd(l,i-di,j-dj,k-dk, idim, +half, beta, c_d2(l,i-di,j-dj,k-dk), dxL,dyL,dzL, use_mw, qL_sp2,qL_sh2)
                    else
                       qL_sp2 = qL_muscl; qL_sh2 = qL_muscl
                    endif
                    if(is_if(l,i,j,k))then
                       call eval_qq_face_mhd(l,i,j,k, idim, -half, beta, c_d2(l,i,j,k), dxR,dyR,dzR, use_mw, qR_sp2,qR_sh2)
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
                       else if(n == 5)then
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

  pure subroutine solve_qq_d_mhd(bb, C_t, p_m, nx0,ny0,nz0, kxx0,kyy0,kzz0,kxy0,kxz0,kyz0, d_out, conv_out)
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
  end subroutine solve_qq_d_mhd

  subroutine eval_qq_face_mhd(ll,ii,jj,kk, dir, fpos, bb, dd0, sdx,sdy,sdz, do_mw, q_sp_out, q_sh_out)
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
  end subroutine eval_qq_face_mhd

end subroutine apply_thinc_qq_bvd_mhd
#endif
