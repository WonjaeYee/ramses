!================================================================
! Initial conditions for the sink_formation='cell' tests (tests/sink_cell).
! Replaces hydro/condinit.f90 (SOLVER=hydro only) through PATCH.
!
! condinit_kind='bonnor_ebert' : isothermal Bonnor-Ebert sphere, density
!     rho_c*exp(-psi(xi)) from the isothermal Lane-Emden equation
!     psi'' + 2 psi'/xi = exp(-psi), r = xi*a, a = c_s/sqrt(4 pi G rho_c),
!     truncated at xi_max, density multiplied by (1+be_perturb) inside.
! condinit_kind='sis' : singular isothermal sphere rho = A c_s^2/(2 pi G r^2) for
!     r_core < r < sis_radius, flat rho(r_core) inside r_core (default: the accretion
!     radius ir_cloud*dx at nlevelmax_sink). The rest of the mass inside r_core,
!     (4/3) A c_s^2 r_core/G, is a sink at the centre (ic_sink_indi, written by
!     make_ic_sink.py), so M(<r) = 2 A c_s^2 r/G exactly outside r_core. The flat core is
!     under-pressured and falls onto the sink, starting the inside-out collapse; a gas-only
!     SIS cannot be held in discrete balance at the grid scale and expands (measured).
!     Cells within 4 cells of the centre get the cell AVERAGE of rho (8^3 sub-samples).
! Outside the sphere: rho_edge/ambient_contrast. Pressure balance there is
! provided by the barotropic EOS patch (eos.f90, barotropic_eos_form='custom'):
! isothermal at T2_eos for rho >= rho_edge/sqrt(ambient_contrast), at
! ambient_contrast*T2_eos below (both phases at pressure rho_edge c_s^2 at their own density).
! condinit sets polytrope_rho (the EOS knee) to rho_edge and polytrope_index to
! ambient_contrast itself, and writes the
! IC parameters to sinktest_ic.txt for analyze.py.
! Code units with G=1 (RAMSES Poisson solver), c_s^2 = T2_eos/scale_T2.
! condinit_kind='region' keeps the standard region IC.
!================================================================
module sinktest_ic
  use amr_parameters, only: dp
  implicit none
  character(len=20)::sinktest_profile=''
  real(dp)::rho_c=30.d0          ! BE central density [code units]
  real(dp)::xi_max=6.451d0       ! BE truncation (critical: 6.451)
  real(dp)::be_perturb=0.1d0     ! BE: density enhancement factor-1 inside the sphere
  real(dp)::sis_A=1.d0           ! SIS: overdensity factor A (Shu 1977: A=1)
  real(dp)::sis_radius=0.1d0     ! SIS: truncation radius [code units]
  real(dp)::sis_rcore=0.d0       ! SIS: flat-core radius [code units]; 0 -> ir_cloud cells at nlevelmax_sink
  real(dp)::ambient_contrast=100.d0
  real(dp)::xc_sph=-1.d0,yc_sph=-1.d0,zc_sph=-1.d0 ! sphere centre [code units]; <0 -> box centre
  real(dp)::bb_rho0=1.d0          ! Boss-Bodenheimer: mean density [code units]
  real(dp)::bb_radius=1.d0        ! Boss-Bodenheimer: radius [code units]
  real(dp)::bb_omega=0.d0         ! Boss-Bodenheimer: solid-body angular velocity about z [1/code time]
  real(dp)::bb_amp=0.1d0          ! Boss-Bodenheimer: m=2 amplitude, rho = rho0 (1 + amp cos 2 phi)
  ! derived
  integer,parameter::ntab=200001
  real(dp),dimension(1:ntab)::xi_tab,psi_tab
  real(dp)::dxi_tab,cs2,a_len,r_sph,rho_edge,m_sph,m_sink0=0d0
  logical::ic_ready=.false.
contains
  subroutine sinktest_setup
    use amr_commons
    use hydro_parameters
    use pm_parameters, only: ir_cloud,nlevelmax_sink
    implicit none
    namelist/sinktest_params/sinktest_profile,rho_c,xi_max,be_perturb,sis_A,sis_radius,sis_rcore, &
         & ambient_contrast,xc_sph,yc_sph,zc_sph,bb_rho0,bb_radius,bb_omega,bb_amp
    real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
    real(dp)::h,x,y,z,k1y,k1z,k2y,k2z,k3y,k3z,k4y,k4z,dpsi,pi
    integer::i
    pi=acos(-1d0)
    open(1,file=trim(namelist_file))
    read(1,NML=sinktest_params,END=10)
10  close(1)
    call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
    cs2=T2_eos/scale_T2
    if(xc_sph<0d0)xc_sph=0.5d0*boxlen
    if(yc_sph<0d0)yc_sph=0.5d0*boxlen
    if(zc_sph<0d0)zc_sph=0.5d0*boxlen

    select case(trim(condinit_kind))
    case('bonnor_ebert')
       ! RK4 for y=psi, z=psi'; start at small xi with the series psi=xi^2/6-xi^4/120
       dxi_tab=xi_max*1.05d0/dble(ntab-1)
       h=dxi_tab
       xi_tab(1)=0d0; psi_tab(1)=0d0
       x=h; y=h**2/6d0-h**4/120d0; z=h/3d0-h**3/30d0
       xi_tab(2)=x; psi_tab(2)=y
       do i=3,ntab
          k1y=z;            k1z=exp(-y)-2d0*z/x
          k2y=z+0.5d0*h*k1z; k2z=exp(-(y+0.5d0*h*k1y))-2d0*(z+0.5d0*h*k1z)/(x+0.5d0*h)
          k3y=z+0.5d0*h*k2z; k3z=exp(-(y+0.5d0*h*k2y))-2d0*(z+0.5d0*h*k2z)/(x+0.5d0*h)
          k4y=z+h*k3z;       k4z=exp(-(y+h*k3y))-2d0*(z+h*k3z)/(x+h)
          y=y+h/6d0*(k1y+2d0*k2y+2d0*k3y+k4y)
          z=z+h/6d0*(k1z+2d0*k2z+2d0*k3z+k4z)
          x=x+h
          xi_tab(i)=x; psi_tab(i)=y
          if(abs(x-xi_max)<0.5d0*h)dpsi=z
       end do
       a_len=sqrt(cs2/(4d0*pi*rho_c))
       r_sph=xi_max*a_len
       rho_edge=rho_c*exp(-psi_at(xi_max))
       ! M = 4 pi rho_c a^3 xi^2 psi'(xi_max), times the perturbation
       m_sph=4d0*pi*rho_c*a_len**3*xi_max**2*dpsi*(1d0+be_perturb)
       rho_edge=rho_edge*(1d0+be_perturb)
    case('sis')
       r_sph=sis_radius
       if(sis_rcore<=0d0)sis_rcore=dble(ir_cloud)*boxlen*0.5d0**nlevelmax_sink
       rho_edge=sis_A*cs2/(2d0*pi*r_sph**2)
       ! total M(R) = 2 A c_s^2 R/G: gas 2 A c_s^2 (R - 2 rc/3), central sink (4/3) A c_s^2 rc
       m_sph=2d0*sis_A*cs2*r_sph
       m_sink0=4d0/3d0*sis_A*cs2*sis_rcore
       a_len=0d0
    case('boss_bodenheimer')
       ! Uniform rotating sphere with an m=2 perturbation (Boss & Bodenheimer 1979;
       ! Bate & Burkert 1997). The EOS knee is the mean density: the perturbed sphere
       ! (>= (1-amp) rho0) stays in the isothermal phase, the ambient in the hot one.
       r_sph=bb_radius
       rho_edge=bb_rho0
       m_sph=4d0/3d0*pi*bb_radius**3*bb_rho0
       a_len=0d0
    case default
       ic_ready=.true.
       return
    end select

    ! EOS knee (barotropic_eos_form='custom' in the patched eos.f90), in g/cm^3
    polytrope_rho=rho_edge*scale_d
    polytrope_rho_cu=rho_edge
    polytrope_index=ambient_contrast

    if(myid==1)then
       write(*,'(A)')' sink_cell IC: '//trim(condinit_kind)
       write(*,'(A,ES14.6)')'   c_s^2 [code]            = ',cs2
       write(*,'(A,ES14.6)')'   sphere radius [code]    = ',r_sph
       write(*,'(A,ES14.6)')'   sphere mass [code]      = ',m_sph
       write(*,'(A,ES14.6)')'   rho_edge [code]         = ',rho_edge
       write(*,'(A,ES14.6)')'   polytrope_rho set to    = ',polytrope_rho
       write(*,'(A,ES14.6)')'   polytrope_index set to  = ',polytrope_index
       write(*,'(A,ES14.6)')'   c_s^3/G [code mass/time]= ',cs2**1.5d0
       if(trim(condinit_kind)=='sis')write(*,'(A,ES14.6)')'   central sink mass needed= ',m_sink0
       if(trim(condinit_kind)=='boss_bodenheimer')then
          write(*,'(A,ES14.6)')'   t_ff(rho0) [code]       = ',sqrt(3d0*pi/(32d0*bb_rho0))
          write(*,'(A,ES14.6)')'   alpha = E_th/|E_grav|   = ',(1.5d0*m_sph*cs2)/(0.6d0*m_sph**2/bb_radius)
          write(*,'(A,ES14.6)')'   beta = E_rot/|E_grav|   = ',(0.2d0*m_sph*bb_radius**2*bb_omega**2)/(0.6d0*m_sph**2/bb_radius)
       end if
       if(trim(condinit_kind)=='bonnor_ebert')then
          write(*,'(A,ES14.6)')'   rho_c/rho_edge          = ',exp(psi_at(xi_max))
          write(*,'(A,ES14.6)')'   t_ff(rho_c) [code]      = ',sqrt(3d0*pi/(32d0*rho_c*(1d0+be_perturb)))
       end if
       open(11,file='sinktest_ic.txt')
       write(11,'(A)')'# key value  (code units, G=1)'
       write(11,'(A,1X,A)')'profile',trim(condinit_kind)
       write(11,'(A,1X,ES24.16)')'cs2',cs2
       write(11,'(A,1X,ES24.16)')'r_sph',r_sph
       write(11,'(A,1X,ES24.16)')'m_sph',m_sph
       write(11,'(A,1X,ES24.16)')'rho_edge',rho_edge
       write(11,'(A,1X,ES24.16)')'rho_c',rho_c
       write(11,'(A,1X,ES24.16)')'xi_max',xi_max
       write(11,'(A,1X,ES24.16)')'be_perturb',be_perturb
       write(11,'(A,1X,ES24.16)')'sis_A',sis_A
       write(11,'(A,1X,ES24.16)')'sis_rcore',sis_rcore
       write(11,'(A,1X,ES24.16)')'sis_msink0',m_sink0
       write(11,'(A,1X,ES24.16)')'ambient_contrast',ambient_contrast
       write(11,'(A,1X,3ES24.16)')'centre',xc_sph,yc_sph,zc_sph
       write(11,'(A,1X,ES24.16)')'boxlen',boxlen
       write(11,'(A,1X,I4)')'levelmax',nlevelmax
       close(11)
    end if
    ic_ready=.true.
  end subroutine sinktest_setup

  real(dp) function psi_at(xi)
    real(dp),intent(in)::xi
    integer::i
    real(dp)::w
    if(xi<=0d0)then
       psi_at=0d0
       return
    end if
    i=min(int(xi/dxi_tab)+1,ntab-1)
    w=(xi-xi_tab(i))/dxi_tab
    psi_at=(1d0-w)*psi_tab(i)+w*psi_tab(i+1)
  end function psi_at
  real(dp) function sis_cell_average(xcell,h)
    real(dp),dimension(1:3),intent(in)::xcell
    real(dp),intent(in)::h
    integer,parameter::ns=8
    integer::i,j,k
    real(dp)::rr,s,pi
    pi=acos(-1d0)
    s=0d0
    do k=1,ns
       do j=1,ns
          do i=1,ns
             rr=sqrt((xcell(1)+(dble(i)-0.5d0)/ns*h-0.5d0*h-xc_sph)**2 &
                  & +(xcell(2)+(dble(j)-0.5d0)/ns*h-0.5d0*h-yc_sph)**2 &
                  & +(xcell(3)+(dble(k)-0.5d0)/ns*h-0.5d0*h-zc_sph)**2)
             if(rr<=r_sph)then
                s=s+sis_A*cs2/(2d0*pi*max(rr,sis_rcore)**2)
             else
                s=s+rho_edge/ambient_contrast
             end if
          end do
       end do
    end do
    sis_cell_average=s/dble(ns**3)
  end function sis_cell_average
end module sinktest_ic
!================================================================
!================================================================
subroutine condinit(x,u,dx,nn)
  use amr_commons
  use hydro_parameters
  use sinktest_ic
  implicit none
  integer ::nn                            ! Number of cells
  real(dp)::dx                            ! Cell size
  real(dp),dimension(1:nvector,1:ndim)::x ! Cell center position.
  !----------------------------------------------------------------
  ! Hydro and MHD solvers. region_condinit is always called first, so the
  ! passive scalars (element mass fractions, ions, CO, dust/PAH), the magnetic
  ! field and the non-thermal energies come from the &INIT_PARAMS regions
  ! (var_region, A/B/C_region, prad_region); the sphere cases then overwrite
  ! density, velocity and pressure only. The conversion to conservative
  ! variables is copied from hydro/condinit.f90 and mhd/condinit.f90.
  !----------------------------------------------------------------
#ifdef SOLVERmhd
  real(dp),dimension(1:nvector,1:nvar+3)::u      ! Conservative variables
  real(dp),dimension(1:nvector,1:nvar+3),save::q ! Primitive variables
#else
  real(dp),dimension(1:nvector,1:nvar)::u
  real(dp),dimension(1:nvector,1:nvar),save::q
#endif
  integer::i,ivar
  real(dp)::r,pi,phi

  if(.not.ic_ready)call sinktest_setup
  pi=acos(-1d0)

  call region_condinit(x, q, dx, nn)

  select case (condinit_kind)
  case('boss_bodenheimer')
     do i=1,nn
        r=sqrt((x(i,1)-xc_sph)**2+(x(i,2)-yc_sph)**2+(x(i,3)-zc_sph)**2)
        if(r<=r_sph)then
           phi=atan2(x(i,2)-yc_sph,x(i,1)-xc_sph)
           q(i,1)=bb_rho0*(1d0+bb_amp*cos(2d0*phi))
           q(i,neul)=q(i,1)*cs2
           q(i,2)=-bb_omega*(x(i,2)-yc_sph)
           q(i,3)= bb_omega*(x(i,1)-xc_sph)
           q(i,4)=0d0
        else
           q(i,1)=rho_edge/ambient_contrast
           q(i,neul)=rho_edge*cs2
           q(i,2:4)=0d0
        end if
     end do
  case('bonnor_ebert','sis')
     do i=1,nn
        r=sqrt((x(i,1)-xc_sph)**2+(x(i,2)-yc_sph)**2+(x(i,3)-zc_sph)**2)
        if(r<=r_sph)then
           if(trim(condinit_kind)=='bonnor_ebert')then
              q(i,1)=rho_c*exp(-psi_at(r/a_len))*(1d0+be_perturb)
           else if(r<4d0*dx)then
              q(i,1)=sis_cell_average(x(i,1:3),dx)
           else
              q(i,1)=sis_A*cs2/(2d0*pi*max(r,sis_rcore)**2)
           end if
           q(i,neul)=q(i,1)*cs2
        else
           q(i,1)=rho_edge/ambient_contrast
           q(i,neul)=rho_edge*cs2
        end if
        q(i,2:4)=0d0
     end do
  case('region')
  case DEFAULT
     write(*,*)'sink_cell condinit: unknown condinit_kind ',trim(condinit_kind)
     call clean_stop
  end select

  ! Convert primitive to conservative variables
  u(1:nn,1)=q(1:nn,1)
  u(1:nn,2)=q(1:nn,1)*q(1:nn,2)
  u(1:nn,3)=q(1:nn,1)*q(1:nn,3)
  u(1:nn,4)=q(1:nn,1)*q(1:nn,4)
  u(1:nn,neul)=0.0d0
  u(1:nn,neul)=u(1:nn,neul)+0.5d0*q(1:nn,1)*q(1:nn,2)**2
  u(1:nn,neul)=u(1:nn,neul)+0.5d0*q(1:nn,1)*q(1:nn,3)**2
  u(1:nn,neul)=u(1:nn,neul)+0.5d0*q(1:nn,1)*q(1:nn,4)**2
  u(1:nn,neul)=u(1:nn,neul)+q(1:nn,neul)/(gamma-1.0d0)
#ifdef SOLVERmhd
  u(1:nn,neul)=u(1:nn,neul)+0.125d0*(q(1:nn,6)+q(1:nn,nvar+1))**2
  u(1:nn,neul)=u(1:nn,neul)+0.125d0*(q(1:nn,7)+q(1:nn,nvar+2))**2
  u(1:nn,neul)=u(1:nn,neul)+0.125d0*(q(1:nn,8)+q(1:nn,nvar+3))**2
  u(1:nn,6:8)=q(1:nn,6:8)
  u(1:nn,nvar+1:nvar+3)=q(1:nn,nvar+1:nvar+3)
#endif
#if NENER>0
  do ivar=1,nener
     u(1:nn,nhydro+ivar)=q(1:nn,nhydro+ivar)/(gamma_rad(ivar)-1.0d0)
     u(1:nn,neul)=u(1:nn,neul)+u(1:nn,nhydro+ivar)
  enddo
#endif
#if NVAR>NHYDRO+NENER
  do ivar=nhydro+1+nener,nvar
     u(1:nn,ivar)=q(1:nn,1)*q(1:nn,ivar)
  end do
#endif
end subroutine condinit

#ifdef SOLVERmhd
! velana: copied unchanged from mhd/condinit.f90, which this patch replaces in MHD builds
subroutine velana(x,v,dx,t,ncell)
  use amr_parameters
  use hydro_parameters
  implicit none
  integer ::ncell                         ! Size of input arrays
  real(dp)::dx                            ! Cell size
  real(dp)::t                             ! Current time
  real(dp),dimension(1:nvector,1:3)::v    ! Velocity field
  real(dp),dimension(1:nvector,1:ndim)::x ! Cell center position.
  !================================================================
  ! This routine computes the user defined velocity fields.
  ! x(i,1:ndim) are cell center position in [0,boxlen] (user units).
  ! v(i,1:3) is the imposed 3-velocity in user units.
  !================================================================
  integer::i
  real(dp)::xx,yy=0.,zz=0.,vx,vy,vz,aa,twopi
!!$  real(dp)::rr,tt,omega

  ! Add here, if you wish, some user-defined initial conditions
  aa=1.0+0.*t
  twopi=2d0*ACOS(-1d0)
  do i=1,ncell

     xx=x(i,1)+0.*dx
#if NDIM > 1
     yy=x(i,2)
#endif
#if NDIM > 2
     zz=x(i,3)
#endif
     ! ABC
     vx=aa*(cos(twopi*yy)+sin(twopi*zz))
     vy=aa*(sin(twopi*xx)+cos(twopi*zz))
     vz=aa*(cos(twopi*xx)+sin(twopi*yy))

!!$     ! 1D advection test
!!$     vx=1.0_dp
!!$     vy=0.0_dp
!!$     vz=0.0_dp

!!$     ! Ponomarenko
!!$     xx=xx-boxlen/2.0
!!$     yy=yy-boxlen/2.0
!!$     rr=sqrt(xx**2+yy**2)
!!$     if(yy>0)then
!!$        tt=acos(xx/rr)
!!$     else
!!$        tt=-acos(xx/rr)+twopi
!!$     endif
!!$     if(rr<1.0)then
!!$        omega=0.609711
!!$        vz=0.792624
!!$     else
!!$        omega=0.0
!!$        vz=0.0
!!$     endif
!!$     vx=-sin(tt)*rr*omega
!!$     vy=+cos(tt)*rr*omega

     v(i,1)=vx
#if NDIM > 1
     v(i,2)=vy
#endif
#if NDIM > 2
     v(i,3)=vz
#endif
  end do


end subroutine velana
#endif
