#if NDIM==3
!##############################################################################
!##############################################################################
!##############################################################################
!##############################################################################
subroutine sink_formation_fine(ilevel)
  use amr_commons
  use pm_commons
  use hydro_commons
  use poisson_commons, only: phi,f
  use sink_feedback_parameters, only: sn_feedback_sink
  use constants, only: pi, twopi, M_sun
  use mpi_mod
  implicit none
  integer, intent(in)::ilevel
  !----------------------------------------------------------------------------
  ! Per-cell sink formation (sink_formation='cell'), called every fine step at
  ! ilevel==nlevelmax_sink from amr_step, after set_uold/move_fine and before the
  ! uold ghost-zone update and merge_tree_fine of this level.
  !
  ! A leaf cell forms a sink when
  !   1. d > d_sink
  !   2. local density maximum (no face neighbour denser) and converging flow,
  !      div(rho v) <= 0 from the neighbours' momenta: the 'dencon' checks of
  !      patch/rt/stars-are-sinks/star_formation.f90
  !   3. the Jeans length (thermal, or with the cell-scale velocity dispersion,
  !      Federrath & Klessen 2012 eq. 36, if sf_jeans_turb) is < resolve_jeans_by*dx
  !   3b. (sink_virial_check) virial parameter < 1 and lap(rho) < 0, as sf_model=3 of
  !      pm/star_formation.f90
  !   2b. (sink_phimin, needs poisson) local minimum of the gravitational potential:
  !      phi of the cell below phi of its six face neighbours, phi from the Poisson
  !      solver (sinks enter through their clouds) plus -G m/sqrt(r^2+ssoft^2) for
  !      direct-force sinks (Federrath et al. 2010 potential-minimum check)
  !   3d. (sink_tidal, needs poisson) the tidal tensor dg_i/dx_j (g = f from the
  !      Poisson solver, central differences over the face neighbours, plus the
  !      softened point-mass term of direct-force sinks), symmetrised, has three
  !      negative eigenvalues: compressive along all axes (STARFORGE, Grudic et
  !      al. 2021, criterion v); near an existing sink its tide stretches the gas
  !   3c. (sink_conv3d) the symmetric part of the velocity-gradient tensor, from the
  !      same face velocities, is negative definite: converging along all three
  !      principal axes (rejects gas collapsing onto a filament or sheet)
  !   4. no accreting sink (INDIVIDUAL_SINK_STARS: abs(evolution_flag)==1) lies
  !      within sink_excl_racc*r_acc, r_acc = ir_cloud*dx_min
  ! Candidates from all ranks are gathered; every rank sorts the same list
  ! (density, then position) and accepts greedily with the same separation, so
  ! all ranks append the same sinks without further communication.
  !
  ! The newborn is then given the per-level state it would have had if it had
  ! existed since the start of each level's current step (the coarser levels are
  ! mid-step: their uold and f are still the start-of-step values):
  ! - cloud particles in the leaf grid that holds them, at that grid's level
  ! - weighted_*(isink,lev) and fsink_partial(isink,:,lev), levelmin..ilevel
  ! - sink_jump(isink,:,lev<ilevel) cancelling the pre-birth part of the level's
  !   cloud move; accrete_sink scales the first accretion by the lifetime fraction
  ! Each cloud is created by the rank owning the grid it is attached to; a
  ! creation count per cloud position is checked to be exactly 1 on every birth.
  !----------------------------------------------------------------------------
#ifndef WITHOUTMPI
  integer::info
#endif
  integer::nrec,ncand,ncand_tot,nnew,nsink_old,nmet
  integer::igrid,ngrid,ncache,i,ind,iskip,icell,ix,iy,iz,idim,ivel,ivar,isink,jsink,k,kc,icpu
  integer::il,ir,lev
  integer,dimension(1:nvector)::ind_grid
  integer,dimension(1:nvector)::cellvec
  integer,dimension(1:nvector,0:twondim)::nbr
  real(dp)::d,e,cs2,divv,sig2,vl,vr,dv,lamj,x_jeans,lapld,alpha_vir,rmin2,ssoft2
  real(dp),dimension(0:6)::phitot
  real(dp),dimension(1:3)::xnb
  integer::jn
  real(dp),dimension(1:3,1:3)::gradv,strain
  real(dp),dimension(1:3)::eig,eigt
  real(dp),dimension(1:3,1:3)::tidal
  real(dp)::r2s,gm
  integer,dimension(1:nvector,1:threetondim)::nbr27
  integer::i1,j1,k1,kk,jj,cc
  real(dp)::tff_c,vrel2,mtot,egrav,eth,ekin,emag_cv,ecell,rij2
  real(dp),dimension(1:3)::vcm
  real(dp),dimension(1:27)::mk
  real(dp),dimension(1:3,1:27)::vk,xk
  integer,dimension(1:nvector,1:threetondim)::nbr27b
  integer::i2,j2,k2,ii,jj2,kk2,nshell
  real(dp)::phi0
  real(dp),dimension(-2:2,-2:2,-2:2)::phi5
  logical,dimension(-2:2,-2:2,-2:2)::got5
  integer,parameter::ndiag=11
  integer::nrec0
  real(dp)::scale,dx,dx_loc,vol_loc,dx_min,r_acc,r_excl2,factG,d_thr,r_abs_c,r_excl2_c
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
  real(dp),dimension(1:3)::skip_loc,xpos,rel
  real(dp),dimension(1:twotondim,1:3)::xc
  logical,dimension(1:3)::period
  logical::blocked
  real(dp),allocatable,dimension(:,:)::cand,cand_all,tmp
  integer,allocatable,dimension(:)::order,accepted
  integer,dimension(1:ncpu)::counts,displs
#ifdef SOLVERmhd
  real(dp)::emag
#endif
#if NENER>0
  integer::irad
#endif
  logical,save::first_call=.true.
  integer,save::nborn_total=0

  if(ilevel/=nlevelmax_sink)return
  if(numbtot(1,ilevel)==0)return
  if(verbose)write(*,*)'  Entering sink_formation_fine for level ',ilevel

  if(first_call)then
     first_call=.false.
     if(sn_feedback_sink.and.myid==1)then
        write(*,*)'WARNING sink_formation_fine: sn_feedback_sink writes uold on all levels while finer'
        write(*,*)'  levels subcycle (make_sn_stellar). A newborn''s coarse-level accretion-zone averages'
        write(*,*)'  then see post-SN gas where the other sinks saw the start-of-step gas.'
     end if
  end if

  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  factG=1d0
  if(cosmo)factG=3d0/4d0/twopi*omega_m*aexp

  period(1)=(nx==1); period(2)=(ny==1); period(3)=(nz==1)
  skip_loc(1)=dble(icoarse_min); skip_loc(2)=dble(jcoarse_min); skip_loc(3)=dble(kcoarse_min)
  scale=boxlen/dble(icoarse_max-icoarse_min+1)
  dx=0.5d0**ilevel
  dx_loc=dx*scale
  vol_loc=dx_loc**ndim
  ! Accretion radius as in flag_formation_sites / create_cloud_from_sink
  dx_min=scale*0.5d0**nlevelmax_sink
  if(sink_constant_phys_radius)dx_min=dx_min/aexp
  r_acc=dble(ir_cloud)*dx_min
  ! With sink_absorb a newborn within its absorption radius of an older accreting sink would be
  ! absorbed at once (absorb_young_sinks), so formation is excluded out to that radius as well:
  ! sink_absorb_racc*r_acc, or (sink_absorb_rjeans>0) sink_absorb_rjeans Jeans lengths at the
  ! formation threshold density with the candidate cell's sound speed (set per cell below)
  r_excl2=(sink_excl_racc*r_acc)**2
  if(sink_absorb.and.sink_absorb_rjeans<=0d0)r_excl2=(max(sink_excl_racc,sink_absorb_racc)*r_acc)**2
  ssoft2=(sink_soft*dx_min)**2
  ! Density threshold, evaluated now (in cosmology scale_nH and scale_d depend on aexp, and
  ! read_sink_params converts n_sink/rho_sink into d_sink only for non-cosmo runs)
  if(n_sink>0d0)then
     d_thr=n_sink/scale_nH
  else if(rho_sink>0d0)then
     d_thr=rho_sink/scale_d
  else
     d_thr=d_sink
  end if

  do ind=1,twotondim
     iz=(ind-1)/4
     iy=(ind-1-4*iz)/2
     ix=(ind-1-2*iy-4*iz)
     xc(ind,1)=(dble(ix)-0.5d0)*dx
     xc(ind,2)=(dble(iy)-0.5d0)*dx
     xc(ind,3)=(dble(iz)-0.5d0)*dx
  end do

  ! set_uold has updated the active cells of this level, not their virtual copies:
  ! refresh what the neighbour stencil reads (density and momenta, plus energy)
  do ivar=1,neul
     call make_virtual_fine_dp(uold(1,ivar),ilevel)
  end do
  if(simple_boundary)call make_boundary_hydro(ilevel)

  ! Candidate record: x(3), v(3), d, owner rank, cell index, metallicity (INDI)
#ifdef INDIVIDUAL_SINK_STARS
  nmet=NMETALS
#else
  nmet=0
#endif
  nrec0=9+nmet
  nrec=nrec0+ndiag   ! + diagnostics: lamj/dx, alpha_vir, eigenvalues of the strain (3), div v, nearest sink [dx]
  allocate(cand(1:nrec,1:64))
  ncand=0

  !--------------------------------------------------------------
  ! Local candidates
  !--------------------------------------------------------------
  ncache=active(ilevel)%ngrid
  do igrid=1,ncache,nvector
     ngrid=min(nvector,ncache-igrid+1)
     do i=1,ngrid
        ind_grid(i)=active(ilevel)%igrid(igrid+i-1)
     end do
     do ind=1,twotondim
        iskip=ncoarse+(ind-1)*ngridmax
        do i=1,ngrid
           icell=iskip+ind_grid(i)
           if(son(icell)/=0)cycle

           ! 1. density threshold
           d=uold(icell,1)
           if(.not.(d>d_thr))cycle   ! also rejects NaN

           ! Isothermal sound speed squared from the thermal pressure, as in
           ! jeans_length_refine (hydro/hydro_flag.f90)
           e=uold(icell,neul)-0.5d0*(uold(icell,2)**2+uold(icell,3)**2+uold(icell,4)**2)/d
#ifdef SOLVERmhd
           emag=(uold(icell,6)+uold(icell,nvar+1))**2+(uold(icell,7)+uold(icell,nvar+2))**2 &
                & +(uold(icell,8)+uold(icell,nvar+3))**2
           e=e-emag/8d0
#endif
#if NENER>0
           do irad=0,nener-1
              e=e-uold(icell,inener+irad)
           end do
#endif
           cs2=max(e/d*(gamma-1d0),smallc**2)

           ! 2. local density maximum and converging flow, as the 'dencon' (Cen &
           ! Ostriker) branch of patch/rt/stars-are-sinks/star_formation.f90:
           ! no face neighbour denser than the cell, and div(rho v) <= 0 from the
           ! neighbours' momenta (by continuity, the density is not decreasing).
           ! Neighbours 2*idim-1 (left) and 2*idim (right); a missing neighbour at
           ! this level is replaced by the neighbouring father cell (getnborfather).
           cellvec(1)=icell
           call getnborfather(cellvec,nbr,1,ilevel)
           blocked=.false.
           do k=1,twondim
              if(uold(nbr(1,k),1)>d)blocked=.true.
           end do
           if(blocked)cycle

           ! 2b. local potential minimum
           if(sink_phimin.and.poisson)then
              xpos(1:3)=(xg(ind_grid(i),1:3)+xc(ind,1:3)-skip_loc(1:3))*scale
              phitot(0)=phi(icell)
              do k=1,twondim
                 phitot(k)=phi(nbr(1,k))
              end do
              do isink=1,nsink
                 if(.not.direct_force_sink(isink).or.msink(isink)<=0d0)cycle
                 do k=0,twondim
                    xnb=xpos
                    if(k>0)then
                       jn=(k+1)/2
                       xnb(jn)=xnb(jn)+merge(-dx_loc,dx_loc,mod(k,2)==1)
                    end if
                    call min_image(xnb-xsink(isink,1:3),rel,period)
                    phitot(k)=phitot(k)-factG*msink(isink)/sqrt(sum(rel**2)+ssoft2)
                 end do
              end do
              if(any(phitot(1:twondim)<phitot(0)))cycle
           end if
           divv=0d0
           do idim=1,3
              divv=divv+uold(nbr(1,2*idim),1+idim)-uold(nbr(1,2*idim-1),1+idim)
           end do
           if(divv>0d0)cycle
           ! Cell-scale velocity dispersion for the turbulent Jeans length:
           ! face velocity = (p_cell + p_nbor)/(d_cell + d_nbor), as in star_formation
           sig2=0d0
           do ivel=1,3
              do idim=1,3
                 il=nbr(1,2*idim-1)
                 ir=nbr(1,2*idim)
                 vr=(uold(ir,1+ivel)+uold(icell,1+ivel))/(uold(ir,1)+d)
                 vl=(uold(il,1+ivel)+uold(icell,1+ivel))/(uold(il,1)+d)
                 dv=vr-vl
                 sig2=sig2+dv**2
                 gradv(ivel,idim)=dv/dx_loc
              end do
           end do

           ! 3. unresolved Jeans length
           x_jeans=resolve_jeans_by*dx_loc
           if(sf_jeans_turb)then
              lamj=(pi*sig2+sqrt(36d0*pi*cs2*factG*d*dx_loc**2+(pi*sig2)**2))/(6d0*factG*d*dx_loc)
           else
              lamj=sqrt(pi*cs2/(factG*d))
           end if
           if(lamj>=x_jeans)cycle

           ! 3b. virial test: alpha = (|grad v|^2 - c_s^2 lap(rho)/rho)/(4 pi G rho) < 1 and
           ! lap(rho) < 0, using the standard centered second-difference Laplacian.
           if(sink_virial_check)then
              lapld=0d0
              do idim=1,3
                 lapld=lapld+uold(nbr(1,2*idim-1),1)-2d0*d+uold(nbr(1,2*idim),1)
              end do
              lapld=lapld/dx_loc**2
              alpha_vir=(sig2/dx_loc**2-cs2*lapld/d)/(4d0*pi*factG*d)
              if(alpha_vir>=1d0.or.lapld>=0d0)cycle
           else
              alpha_vir=0d0
           end if

           ! 3e. Gong & Ostriker (2013)-type checks on the 3^3 cube around the cell (cells from
           ! get3cubefather; a missing neighbour is its father cell, treated as a cell of this level).
           ! sink_cv_stencil: density maximum and potential minimum over the 26 neighbours and
           ! dv_i/dx_i < 0 along each Cartesian axis.
           ! sink_cv_energy: |E_grav| > 2 E_th and E_grav + E_th + E_kin + E_mag < 0, with
           !   E_th  = (3/2) sum P V            (P from the same internal energy as cs2)
           !   E_kin = (1/2) sum m |v - v_cm|^2 (v_cm of the cube)
           !   E_grav= -G sum_{i<j} m_i m_j / r_ij - 0.9411 G sum_i m_i^2 / dx (uniform-cube self-energy)
           ! The gas self-gravity of the cube only; existing sinks are not included.
           if(sink_cv_stencil.or.sink_cv_energy)then
              cellvec(1)=icell
              call get3cubefather(cellvec,nbr27,1,ilevel)
           end if
           if(sink_cv_stencil)then
              blocked=.false.
              do kk=1,27
                 if(kk==14)cycle
                 if(uold(nbr27(1,kk),1)>d)blocked=.true.
                 if(poisson)then
                    if(phi(nbr27(1,kk))<phi(icell))blocked=.true.
                 end if
              end do
              if(gradv(1,1)>=0d0.or.gradv(2,2)>=0d0.or.gradv(3,3)>=0d0)blocked=.true.
              if(blocked)cycle
           end if
           if(sink_cv_energy)then
              mtot=0d0; vcm=0d0; eth=0d0; emag_cv=0d0
              do k1=0,2
                 do j1=0,2
                    do i1=0,2
                       kk=1+i1+3*j1+9*k1
                       cc=nbr27(1,kk)
                       mk(kk)=uold(cc,1)*vol_loc
                       vk(1:3,kk)=uold(cc,2:4)/uold(cc,1)
                       xk(1,kk)=dble(i1-1)*dx_loc; xk(2,kk)=dble(j1-1)*dx_loc; xk(3,kk)=dble(k1-1)*dx_loc
                       mtot=mtot+mk(kk)
                       vcm=vcm+mk(kk)*vk(1:3,kk)
                       ecell=uold(cc,neul)-0.5d0*uold(cc,1)*sum(vk(1:3,kk)**2)
#ifdef SOLVERmhd
                       emag=(uold(cc,6)+uold(cc,nvar+1))**2+(uold(cc,7)+uold(cc,nvar+2))**2 &
                            & +(uold(cc,8)+uold(cc,nvar+3))**2
                       ecell=ecell-emag/8d0
                       emag_cv=emag_cv+emag/8d0*vol_loc
#endif
#if NENER>0
                       do irad=0,nener-1
                          ecell=ecell-uold(cc,inener+irad)
                       end do
#endif
                       eth=eth+1.5d0*max(ecell*(gamma-1d0),uold(cc,1)*smallc**2)*vol_loc
                    end do
                 end do
              end do
              vcm=vcm/mtot
              ekin=0d0; egrav=0d0
              do kk=1,27
                 ekin=ekin+0.5d0*mk(kk)*sum((vk(1:3,kk)-vcm)**2)
              end do
              if(sink_cv_phigrav.and.poisson)then
                 ! Gong & Ostriker (2013): E_grav = sum m (phi - phi0), phi from the Poisson
                 ! solver (all gas and cloud-deposited sinks), phi0 = mean phi over the 98 cells
                 ! of the 5^3 cube outside the 3^3 cube (from get3cubefather of each shell cell)
                 got5=.false.
                 do k1=0,2
                    do j1=0,2
                       do i1=0,2
                          kk=1+i1+3*j1+9*k1
                          if(kk==14)cycle
                          cellvec(1)=nbr27(1,kk)
                          call get3cubefather(cellvec,nbr27b,1,ilevel)
                          do k2=0,2
                             do j2=0,2
                                do i2=0,2
                                   ii=i1+i2-2; jj2=j1+j2-2; kk2=k1+k2-2
                                   if(max(abs(ii),abs(jj2),abs(kk2))<2)cycle
                                   phi5(ii,jj2,kk2)=phi(nbr27b(1,1+i2+3*j2+9*k2))
                                   got5(ii,jj2,kk2)=.true.
                                end do
                             end do
                          end do
                       end do
                    end do
                 end do
                 nshell=count(got5)
                 phi0=sum(phi5,mask=got5)/dble(max(nshell,1))
                 do kk=1,27
                    egrav=egrav+mk(kk)*(phi(nbr27(1,kk))-phi0)
                 end do
              else
                 do kk=1,27
                    egrav=egrav-0.9411d0*factG*mk(kk)**2/dx_loc
                    do jj=kk+1,27
                       rij2=sum((xk(1:3,kk)-xk(1:3,jj))**2)
                       egrav=egrav-factG*mk(kk)*mk(jj)/sqrt(rij2)
                    end do
                 end do
              end if
              if(abs(egrav)<=2d0*eth)cycle
              if(egrav+eth+ekin+emag_cv>=0d0)cycle
           end if

           ! 3c. converging along all three principal axes
           strain=0.5d0*(gradv+transpose(gradv))
           call sym3_eigenvalues(strain,eig)
           if(sink_conv3d.and.eig(3)>=0d0)cycle

           ! 3d. compressive tidal tensor
           eigt=0d0
           if(poisson)then
              do jn=1,3
                 do idim=1,3
                    tidal(jn,idim)=(f(nbr(1,2*idim),jn)-f(nbr(1,2*idim-1),jn))/(2d0*dx_loc)
                 end do
              end do
              if(any(direct_force_sink(1:nsink)))then
                 xpos(1:3)=(xg(ind_grid(i),1:3)+xc(ind,1:3)-skip_loc(1:3))*scale
                 do isink=1,nsink
                    if(.not.direct_force_sink(isink).or.msink(isink)<=0d0)cycle
                    call min_image(xpos(1:3)-xsink(isink,1:3),rel,period)
                    r2s=sum(rel**2)+ssoft2
                    gm=factG*msink(isink)
                    do jn=1,3
                       do idim=1,3
                          tidal(jn,idim)=tidal(jn,idim)+3d0*gm*rel(jn)*rel(idim)/r2s**2.5d0
                       end do
                       tidal(jn,jn)=tidal(jn,jn)-gm/r2s**1.5d0
                    end do
                 end do
              end if
              tidal=0.5d0*(tidal+transpose(tidal))
              call sym3_eigenvalues(tidal,eigt)
              if(sink_tidal.and.eigt(3)>=0d0)cycle
           end if

           ! 4. not within the exclusion radius of an accreting sink
           xpos(1:3)=(xg(ind_grid(i),1:3)+xc(ind,1:3)-skip_loc(1:3))*scale
           r_excl2_c=r_excl2
           r_abs_c=-1d0
           if(sink_absorb.and.sink_absorb_rjeans>0d0)then
              r_abs_c=sink_absorb_rjeans*sqrt(pi*cs2/(factG*d_thr))
              r_excl2_c=max(r_excl2,r_abs_c**2)
           end if
           blocked=.false.
           rmin2=huge(1d0)
           do isink=1,nsink
              if(msink(isink)<=0d0)cycle
              call min_image(xpos(1:3)-xsink(isink,1:3),rel,period)
              rmin2=min(rmin2,sum(rel**2))
#ifdef INDIVIDUAL_SINK_STARS
              if(abs(evolution_flag(isink))/=1)cycle
#endif
              if(sum(rel**2)<r_excl2_c)then
                 ! sink_excl_lamj>0: beyond sink_excl_rinner*r_acc the exclusion holds only while the
                 ! cell is Jeans-resolved; once its thermal Jeans length is below sink_excl_lamj cells
                 ! it may form anyway. Inside sink_excl_rinner*r_acc formation stays blocked (gas
                 ! there is the sink's to accrete; lifting it makes a newborn every step that is
                 ! absorbed at once, measured: 748 births, 682 absorbed, in the scaled BB test)
                 if(sink_excl_lamj<=0d0 .or. sqrt(pi*cs2/(factG*d))>=sink_excl_lamj*dx_loc &
                      & .or. sum(rel**2)<(sink_excl_rinner*r_acc)**2)then
                    blocked=.true.
                    exit
                 end if
              end if
           end do
           if(blocked)cycle

           ! 4b. (sink_tff_check) STARFORGE criterion vi (Grudic et al. 2021, eqs. 6-7): the
           ! cell's free-fall time sqrt(3 pi/(32 G d)) is shorter than the approach time
           ! r/|v_rel| and the two-body time sqrt(r^3/G(m_sink+m_cell)) for every sink
           if(sink_tff_check)then
              tff_c=sqrt(3d0*pi/(32d0*factG*d))
              do isink=1,nsink
                 if(msink(isink)<=0d0)cycle
                 call min_image(xpos(1:3)-xsink(isink,1:3),rel,period)
                 r2s=sum(rel**2)
                 vrel2=sum((uold(icell,2:4)/d-vsink(isink,1:3))**2)
                 if(tff_c**2*vrel2>=r2s)blocked=.true.
                 if(tff_c**2*factG*(msink(isink)+d*vol_loc)>=r2s*sqrt(r2s))blocked=.true.
                 if(blocked)exit
              end do
              if(blocked)cycle
           end if

           ! Store the candidate
           if(ncand==size(cand,2))then
              allocate(tmp(1:nrec,1:2*ncand))
              tmp(:,1:ncand)=cand(:,1:ncand)
              call move_alloc(tmp,cand)
           end if
           ncand=ncand+1
           cand(1:3,ncand)=xpos(1:3)
           cand(4:6,ncand)=uold(icell,2:4)/d
           cand(7,ncand)=d
           cand(8,ncand)=dble(myid)
           cand(9,ncand)=dble(icell)
#ifdef INDIVIDUAL_SINK_STARS
           cand(10:9+nmet,ncand)=uold(icell,imetal:imetal+nmet-1)/d
#endif
           cand(nrec0+1,ncand)=lamj/dx_loc
           cand(nrec0+2,ncand)=alpha_vir
           cand(nrec0+3:nrec0+5,ncand)=eig(1:3)
           cand(nrec0+6,ncand)=strain(1,1)+strain(2,2)+strain(3,3)
           cand(nrec0+7,ncand)=sqrt(rmin2)/dx_loc
           cand(nrec0+8:nrec0+10,ncand)=eigt(1:3)
           cand(nrec0+11,ncand)=r_abs_c    ! absorption radius (sink_absorb_rjeans), -1 if not used
        end do
     end do
  end do

  !--------------------------------------------------------------
  ! Gather all candidates on all ranks
  !--------------------------------------------------------------
#ifndef WITHOUTMPI
  call MPI_ALLGATHER(ncand,1,MPI_INTEGER,counts,1,MPI_INTEGER,MPI_COMM_WORLD,info)
#else
  counts(1)=ncand
#endif
  ncand_tot=sum(counts)
  if(ncand_tot==0)then
     deallocate(cand)
     return
  end if
  displs(1)=0
  do icpu=2,ncpu
     displs(icpu)=displs(icpu-1)+counts(icpu-1)
  end do
  allocate(cand_all(1:nrec,1:ncand_tot))
#ifndef WITHOUTMPI
  call MPI_ALLGATHERV(cand,ncand*nrec,MPI_DOUBLE_PRECISION,cand_all,counts*nrec,displs*nrec, &
       & MPI_DOUBLE_PRECISION,MPI_COMM_WORLD,info)
#else
  cand_all(:,1:ncand)=cand(:,1:ncand)
#endif
  deallocate(cand)

  !--------------------------------------------------------------
  ! Same selection on every rank: densest first (ties by position, so the
  ! result does not depend on the domain decomposition), greedy with the
  ! exclusion radius between newborns
  !--------------------------------------------------------------
  allocate(order(1:ncand_tot),accepted(1:ncand_tot))
  call sort_sink_candidates(cand_all,nrec,ncand_tot,order)
  nnew=0
  do k=1,ncand_tot
     kc=order(k)
     blocked=.false.
     do jsink=1,nnew
        call min_image(cand_all(1:3,kc)-cand_all(1:3,accepted(jsink)),rel,period)
        if(sum(rel**2)<max(r_excl2,cand_all(nrec0+11,kc)**2,cand_all(nrec0+11,accepted(jsink))**2))then
           blocked=.true.
           exit
        end if
     end do
     if(.not.blocked)then
        nnew=nnew+1
        accepted(nnew)=kc
     end if
  end do

  if(nsink+nnew>nsinkmax)then
     if(myid==1)write(*,*)'sink_formation_fine: global list of sink particles is too long'
     if(myid==1)write(*,*)'nsink, new sinks, nsinkmax:',nsink,nnew,nsinkmax
     if(myid==1)write(*,*)'Increase nsinkmax'
     call clean_stop
  end if

  !--------------------------------------------------------------
  ! Append the new sinks (identically on every rank) and take the seed
  ! mass from the host cell (owner rank only)
  !--------------------------------------------------------------
  nsink_old=nsink
  do k=1,nnew
     kc=accepted(k)
     isink=nsink_old+k
     call init_new_sink_slot(isink,cand_all(:,kc),nrec,vol_loc)
     r_absorb(isink)=cand_all(nrec0+11,kc)
     if(nint(cand_all(8,kc))==myid)call take_seed_mass(nint(cand_all(9,kc)))
  end do
  nsink=nsink_old+nnew
  nborn_total=nborn_total+nnew

  if(myid==1)then
     write(*,'(" Level = ",I3," sink_formation_fine: candidates=",I6," new sinks=",I6," total sinks=",I8)') &
          & ilevel,ncand_tot,nnew,nsink
     ! one line per newborn: position, d/d_thr, lamj/dx, alpha_vir (0 if not computed),
     ! strain eigenvalues l1<=l2<=l3 and div v in units of sqrt(4 pi G d), nearest sink [dx]
     do k=1,nnew
        kc=accepted(k)
        write(*,'("   newborn ",I7," x=",3ES13.5," d/dthr=",ES10.3," lamj/dx=",F7.3," alpha=",ES10.2,'// &
             & '" eig/sqrt(4piGd)=",3F8.3," divv=",F8.3," rsink/dx=",ES10.3," tidal/(4piGd)=",3F8.3)') &
             & nsink_old+k,cand_all(1:3,kc),cand_all(7,kc)/d_thr,cand_all(nrec0+1:nrec0+2,kc), &
             & cand_all(nrec0+3:nrec0+6,kc)/sqrt(4d0*pi*factG*cand_all(7,kc)),cand_all(nrec0+7,kc), &
             & cand_all(nrec0+8:nrec0+10,kc)/(4d0*pi*factG*cand_all(7,kc))
        if(cand_all(nrec0+11,kc)>0d0)write(*,'("     r_absorb/dx=",F8.3)')cand_all(nrec0+11,kc)/dx_loc
     end do
  end if

  !--------------------------------------------------------------
  ! Clouds of the newborns, and their per-level state
  !--------------------------------------------------------------
  call create_cloud_newborn(nsink_old+1,ilevel)

  do lev=levelmin,ilevel
     call collect_acczone_avg_newborn(lev,nsink_old+1)
     if(poisson)call sync_force_newborn(lev,nsink_old+1)
  end do
  ! Clouds attached at ilevel+1 (nlevelmax > nlevelmax_sink): their accretion-zone averages
  ! enter this step's coarse-level accretion rates through compute_accretion_rate, so set
  ! them now; their force is set by synchro_fine(ilevel+1) before the next update_sink.
  if(ilevel<nlevelmax)call collect_acczone_avg_newborn(ilevel+1,nsink_old+1)

  ! The clouds on a coarser level lev are moved by move_fine(lev) over the whole dtnew(lev),
  ! starting at t_level_start(lev); the newborn only exists from t. Remove the pre-birth part
  ! of that move; update_cloud applies sink_jump(.,.,levelp) at the next step of a level <= lev.
  do isink=nsink_old+1,nsink
     do lev=levelmin,ilevel-1
        sink_jump(isink,1:ndim,lev)=-vsink(isink,1:ndim)*(t-t_level_start(lev))
     end do
  end do

  deallocate(cand_all,order,accepted)

contains

  subroutine take_seed_mass(ic)
    ! Remove sink_seed_frac of the gas mass of cell ic (an active cell of this rank),
    ! keeping velocity, specific internal energy and mass fractions: the same
    ! arithmetic as make_sink_from_clump.
    integer,intent(in)::ic
    real(dp)::dd,uu,vv,ww,ee,delta_d
    real(dp),dimension(1:nvar)::zz
#ifdef SOLVERmhd
    real(dp)::bx1,bx2,by1,by2,bz1,bz2
#endif
#if NENER>0
    integer::jrad
#endif
    integer::jvar
    dd=max(uold(ic,1),smallr)
    uu=uold(ic,2)/dd
    vv=uold(ic,3)/dd
    ww=uold(ic,4)/dd
    ee=uold(ic,5)
#ifdef SOLVERmhd
    bx1=uold(ic,6); by1=uold(ic,7); bz1=uold(ic,8)
    bx2=uold(ic,nvar+1); by2=uold(ic,nvar+2); bz2=uold(ic,nvar+3)
    ee=ee-0.125d0*((bx1+bx2)**2+(by1+by2)**2+(bz1+bz2)**2)
#endif
    ee=ee-0.5d0*dd*(uu**2+vv**2+ww**2)
#if NENER>0
    do jrad=0,nener-1
       ee=ee-uold(ic,inener+jrad)
    end do
#endif
    ee=ee/dd
    do jvar=imetal,nvar
       zz(jvar)=uold(ic,jvar)/dd
    end do
    delta_d=dd*sink_seed_frac
    dd=dd-delta_d
    ee=ee*dd
#ifdef SOLVERmhd
    ee=ee+0.125d0*((bx1+bx2)**2+(by1+by2)**2+(bz1+bz2)**2)
#endif
    ee=ee+0.5d0*dd*(uu**2+vv**2+ww**2)
#if NENER>0
    do jrad=0,nener-1
       ee=ee+uold(ic,inener+jrad)
    end do
#endif
    uold(ic,1)=dd
    uold(ic,2)=dd*uu
    uold(ic,3)=dd*vv
    uold(ic,4)=dd*ww
    uold(ic,5)=ee
    do jvar=imetal,nvar
       uold(ic,jvar)=dd*zz(jvar)
    end do
  end subroutine take_seed_mass

end subroutine sink_formation_fine
!##############################################################################
!##############################################################################
!##############################################################################
!##############################################################################
subroutine min_image(r_in,r_out,period)
  use amr_commons, only: dp, boxlen
  implicit none
  real(dp),dimension(1:3),intent(in)::r_in
  real(dp),dimension(1:3),intent(out)::r_out
  logical,dimension(1:3),intent(in)::period
  integer::idim
  r_out=r_in
  do idim=1,3
     if(period(idim).and.r_out(idim)> boxlen*0.5d0)r_out(idim)=r_out(idim)-boxlen
     if(period(idim).and.r_out(idim)<-boxlen*0.5d0)r_out(idim)=r_out(idim)+boxlen
  end do
end subroutine min_image
!##############################################################################
!##############################################################################
!##############################################################################
!##############################################################################
subroutine sort_sink_candidates(c,nrec,n,order)
  use amr_commons, only: dp
  implicit none
  integer,intent(in)::nrec,n
  real(dp),dimension(1:nrec,1:n),intent(in)::c
  integer,dimension(1:n),intent(out)::order
  !----------------------------------------------------------------------------
  ! Heap sort of candidate indices: density descending, ties by x, y, z
  ! ascending. Depends only on the record values, not on their order in c.
  !----------------------------------------------------------------------------
  integer::i,root,child,last,tmp
  do i=1,n
     order(i)=i
  end do
  ! Build a heap whose root is the candidate that comes LAST
  do i=n/2,1,-1
     call sift(i,n)
  end do
  do last=n,2,-1
     tmp=order(1); order(1)=order(last); order(last)=tmp
     call sift(1,last-1)
  end do
contains
  logical function before(a,b)
    ! .true. if candidate a comes before candidate b
    integer,intent(in)::a,b
    if(c(7,a)/=c(7,b))then
       before=c(7,a)>c(7,b)
    else if(c(1,a)/=c(1,b))then
       before=c(1,a)<c(1,b)
    else if(c(2,a)/=c(2,b))then
       before=c(2,a)<c(2,b)
    else
       before=c(3,a)<c(3,b)
    end if
  end function before
  subroutine sift(start,nend)
    integer,intent(in)::start,nend
    root=start
    do while(2*root<=nend)
       child=2*root
       if(child<nend)then
          if(before(order(child),order(child+1)))child=child+1
       end if
       if(before(order(root),order(child)))then
          tmp=order(root); order(root)=order(child); order(child)=tmp
          root=child
       else
          return
       end if
    end do
  end subroutine sift
end subroutine sort_sink_candidates
!##############################################################################
!##############################################################################
!##############################################################################
!##############################################################################
subroutine init_new_sink_slot(isink,rec,nrec,vol_loc)
  use amr_commons
  use pm_commons
  use constants, only: M_sun
  implicit none
  integer,intent(in)::isink,nrec
  real(dp),dimension(1:nrec),intent(in)::rec
  real(dp),intent(in)::vol_loc
  !----------------------------------------------------------------------------
  ! Fill sink slot isink from a candidate record (x, v, d, rank, cell, Z),
  ! identically on every rank. Seed values as in make_sink_from_clump, with the
  ! seed fraction sink_seed_frac instead of 1d-10.
  !----------------------------------------------------------------------------
  real(dp)::mseed
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
#ifdef INDIVIDUAL_SINK_STARS
  integer::im
#endif

  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)

  mseed=sink_seed_frac*rec(7)*vol_loc

  nindsink=nindsink+1
  idsink(isink)=nindsink
  msink(isink)=mseed
  msmbh(isink)=mseed
  dmfsink(isink)=mseed
  delta_mass(isink)=mseed
  msum_overlap(isink)=mseed
  xsink(isink,1:ndim)=rec(1:3)
  vsink(isink,1:ndim)=rec(4:6)
  lsink(isink,1:ndim)=0d0
  if(use_proper_time)then
     tsink(isink)=texp
  else
     tsink(isink)=t
  end if
  t_birth(isink)=t
  new_born(isink)=.true.
  fsink(isink,1:ndim)=0d0
  fsink_partial(isink,1:ndim,levelmin:nlevelmax)=0d0
  sink_jump(isink,1:ndim,levelmin:nlevelmax)=0d0
  vsold(isink,1:ndim,levelmin:nlevelmax)=spread(rec(4:6),2,nlevelmax-levelmin+1)
  vsnew(isink,1:ndim,levelmin:nlevelmax)=spread(rec(4:6),2,nlevelmax-levelmin+1)
  weighted_density(isink,:)=0d0
  weighted_volume(isink,:)=0d0
  weighted_ethermal(isink,:)=0d0
  weighted_divergence(isink,:)=0d0
  weighted_momentum(isink,:,:)=0d0
  dMsink_overdt(isink)=0d0
  dMsmbh_overdt(isink)=0d0
  ok_blast_agn(isink)=.false.
  if(mass_sink_direct_force>=0d0)then
     direct_force_sink(isink)=(msink(isink)>=mass_sink_direct_force*M_sun/(scale_d*scale_l**ndim))
  else
     direct_force_sink(isink)=.false.
  end if

#ifdef INDIVIDUAL_SINK_STARS
  do im=1,NMETALS
     sink_metallicity(isink,im)=mseed*rec(9+im)
  end do
  evolution_flag(isink)=1
  main_sequence_time(isink)=0d0
  call draw_sink_final_mass(isink)
#endif

end subroutine init_new_sink_slot
!##############################################################################
!##############################################################################
!##############################################################################
!##############################################################################
#ifdef INDIVIDUAL_SINK_STARS
subroutine draw_sink_final_mass(isink)
  ! The IMF seed is the sink's id (idsink, from a global counter, never reused), not its slot:
  ! with mergers or absorption a freed slot would otherwise hand its draw to the next sink.
  ! Without mergers idsink equals the slot index, so the draws are unchanged.
  use amr_commons
  use pm_commons
  use imf_module
  use constants, only: M_sun
  implicit none
  integer,intent(in)::isink
  !----------------------------------------------------------------------------
  ! Final stellar mass from the IMF, Pop III below z_crit_pop3. Moved here from
  ! make_sink_from_clump unchanged, so both formation paths draw the same way.
  !----------------------------------------------------------------------------
  real(dp)::star_met
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v

  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  star_met = 12.d0 + LOG10((sink_metallicity(isink,5)+1.d-40)/(sink_metallicity(isink,1) * 15.9994d0))

  ! Use the metallicity to draw a final mass from the IMF
  if (star_met.lt.z_crit_pop3) then ! Pop III case
     msink_actual(isink) = sample_IMF_pop3(idsink(isink)) * M_sun / (scale_d*scale_l**ndim)
  else ! Pop II case
     ! If we return a negative number, than we set the sink mass to the group mass and the particle is degenerate
     msink_actual(isink) = sample_IMF_pop2(imf_m0,imf_m1,imf_m2,imf_a1,imf_a2,group_mass,lp_mass,idsink(isink)) * M_sun / (scale_d*scale_l**ndim)
     if (msink_actual(isink).lt.0.d0) then
        ! Flag the particles as degenerate
        evolution_flag(isink) = -1
        ! Set the sink mass to the lp_mass
        msink_actual(isink) = lp_mass * M_sun / (scale_d*scale_l**ndim)
     end if
  end if
end subroutine draw_sink_final_mass
#endif
!##############################################################################
!##############################################################################
!##############################################################################
!##############################################################################
subroutine create_cloud_newborn(ifirst,ilevel)
  use amr_commons
  use pm_commons
  use mpi_mod
  implicit none
  integer,intent(in)::ifirst,ilevel
  !----------------------------------------------------------------------------
  ! Cloud particles of sinks ifirst..nsink, on the lattice of create_cloud_from_sink.
  ! Each cloud goes into the grid that holds its position on the deepest level
  ! that is active right now: levels <= ilevel hold their leaf particles, levels
  ! > ilevel have been merged into ilevel+1 (merge_tree_fine(ilevel) has not run).
  ! It is created by the rank that owns that grid (cpu_map of the grid's father
  ! cell), not by cmp_cpumap of the position: kill_tree_fine/virtual_tree_fine,
  ! which would move a misplaced particle, have already run this step.
  ! A rank whose local tree lacks a finer son grid owned by another rank could also
  ! see itself as the owner of a coarser cell there, so every rank first claims the
  ! level it would attach each point at, and only the deepest claim creates it.
  ! Every in-box lattice point must be created on exactly one rank (checked).
  !----------------------------------------------------------------------------
#ifndef WITHOUTMPI
  integer::info
#endif
  integer::nnew,npt,ipt,isink,ii,jj,kk,jcap,igr,pos,nbad,lev,ncreated
  integer,dimension(1:nvector)::ind_grid,ind_cloud,cell,clev
  logical,dimension(1:nvector)::ok_true
  integer,allocatable,dimension(:)::cnt,cnt_all,clm,clm_all
  integer::k
  integer,dimension(1:MAXLEVEL)::nlev,nlev_all
  integer,allocatable,dimension(:)::nrank,nrank_all
  real(dp)::scale,dx_min,rmax,rmass,rr
  real(dp),dimension(1:3)::xrel
  real(dp),dimension(1:nvector,1:3)::xtest
  logical,dimension(1:3)::period
  logical::in_box
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
  real(dp)::mcloud

  nnew=nsink-ifirst+1
  if(nnew<=0)return
  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  ok_true=.true.
  period(1)=(nx==1); period(2)=(ny==1); period(3)=(nz==1)
  scale=boxlen/dble(icoarse_max-icoarse_min+1)
  dx_min=scale*0.5d0**nlevelmax_sink
  if(sink_constant_phys_radius)dx_min=dx_min/aexp
  rmax=dble(ir_cloud)*dx_min
  rmass=dble(ir_cloud_massive)*dx_min
  jcap=min(ilevel+1,nlevelmax)

  npt=(4*ir_cloud+1)**3
  allocate(cnt(1:npt*nnew),cnt_all(1:npt*nnew))
  allocate(clm(1:npt*nnew),clm_all(1:npt*nnew))
  allocate(nrank(1:nnew),nrank_all(1:nnew))
  cnt=0
  clm=0
  nlev=0
  nrank=0

  ! Pass 1: the level at which this rank would attach each point (0: not its grid)
  do isink=ifirst,nsink
     ipt=0
     do kk=-2*ir_cloud,2*ir_cloud
        xrel(3)=dble(kk)*dx_min/2
        do jj=-2*ir_cloud,2*ir_cloud
           xrel(2)=dble(jj)*dx_min/2
           do ii=-2*ir_cloud,2*ir_cloud
              xrel(1)=dble(ii)*dx_min/2
              ipt=ipt+1
              call lattice_point(isink,xrel,xtest(1,1:3),in_box)
              if(.not.in_box)cycle
              call get_cell_index(cell,clev,xtest,jcap,1)
              pos=(cell(1)-ncoarse-1)/ngridmax+1
              igr=cell(1)-ncoarse-(pos-1)*ngridmax
              if(cpu_map(father(igr))==myid)clm((isink-ifirst)*npt+ipt)=clev(1)
           end do
        end do
     end do
  end do
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(clm,clm_all,npt*nnew,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
#else
  clm_all=clm
#endif

  ! Pass 2: create where this rank holds the deepest claim
  do isink=ifirst,nsink
     ipt=0
     do kk=-2*ir_cloud,2*ir_cloud
        xrel(3)=dble(kk)*dx_min/2
        do jj=-2*ir_cloud,2*ir_cloud
           xrel(2)=dble(jj)*dx_min/2
           do ii=-2*ir_cloud,2*ir_cloud
              xrel(1)=dble(ii)*dx_min/2
              ipt=ipt+1
              call lattice_point(isink,xrel,xtest(1,1:3),in_box)
              if(.not.in_box)cycle

              ! Grid holding this position: deepest existing level <= jcap
              call get_cell_index(cell,clev,xtest,jcap,1)
              lev=clev(1)
              pos=(cell(1)-ncoarse-1)/ngridmax+1
              igr=cell(1)-ncoarse-(pos-1)*ngridmax
              k=(isink-ifirst)*npt+ipt
              if(clm(k)==0.or.clm(k)/=clm_all(k))cycle

              call remove_free(ind_cloud,1)
              ind_grid(1)=igr
              call add_list(ind_cloud,ind_grid,ok_true,1)
              idp(ind_cloud(1))=-isink
              typep(ind_cloud(1))%family=FAM_CLOUD
              typep(ind_cloud(1))%tag=0
              if(ii==0.and.jj==0.and.kk==0)typep(ind_cloud(1))%tag=1
              levelp(ind_cloud(1))=lev
              rr=sqrt(sum(xrel**2))
              mcloud=0d0
              if(rr<=rmass)then
                 if(mass_sink_direct_force>=0d0)then
                    if(msink(isink)<mass_sink_direct_force*M_sun_code())mcloud=msink(isink)/dble(ncloud_sink_massive)
                 else
                    mcloud=msink(isink)/dble(ncloud_sink_massive)
                 end if
              end if
              mp(ind_cloud(1))=mcloud
              xp(ind_cloud(1),1:3)=xtest(1,1:3)
              vp(ind_cloud(1),1:3)=vsink(isink,1:3)
              tp(ind_cloud(1))=tsink(isink)
              cnt((isink-ifirst)*npt+ipt)=1
              nlev(lev)=nlev(lev)+1
              nrank(isink-ifirst+1)=1
           end do
        end do
     end do
  end do

  ! Every lattice point inside the box created exactly once
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(cnt,cnt_all,npt*nnew,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
  call MPI_ALLREDUCE(nlev,nlev_all,MAXLEVEL,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
  call MPI_ALLREDUCE(nrank,nrank_all,nnew,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
#else
  cnt_all=cnt
  nlev_all=nlev
  nrank_all=nrank
#endif
  nbad=0
  ncreated=0
  do isink=ifirst,nsink
     ipt=0
     do kk=-2*ir_cloud,2*ir_cloud
        xrel(3)=dble(kk)*dx_min/2
        do jj=-2*ir_cloud,2*ir_cloud
           xrel(2)=dble(jj)*dx_min/2
           do ii=-2*ir_cloud,2*ir_cloud
              xrel(1)=dble(ii)*dx_min/2
              ipt=ipt+1
              call lattice_point(isink,xrel,xtest(1,1:3),in_box)
              ncreated=ncreated+cnt_all((isink-ifirst)*npt+ipt)
              if(in_box)then
                 if(cnt_all((isink-ifirst)*npt+ipt)/=1)then
                    nbad=nbad+1
                    if(myid==1.and.nbad<=10)write(*,'(" create_cloud_newborn: sink ",I8," point ",3I4,'// &
                         & '" created ",I3," times, x=",3ES14.6)')idsink(isink),ii,jj,kk, &
                         & cnt_all((isink-ifirst)*npt+ipt),xtest(1,1:3)
                 end if
              else if(cnt_all((isink-ifirst)*npt+ipt)/=0)then
                 nbad=nbad+1
              end if
           end do
        end do
     end do
  end do
  if(nbad>0)then
     if(myid==1)write(*,*)'create_cloud_newborn: cloud ownership invariant violated at ',nbad,' points'
     call clean_stop
  end if
  if(myid==1)then
     write(*,'("   newborn clouds: ",I8," (",I6," per sink, ncloud_sink=",I6,"); by level:")',advance='no') &
          & ncreated,ncreated/nnew,ncloud_sink
     do lev=1,MAXLEVEL
        if(nlev_all(lev)>0)write(*,'(" L",I2,"=",I6)',advance='no')lev,nlev_all(lev)
     end do
     write(*,'("; ranks creating clouds per sink:",20I3)')nrank_all(1:min(nnew,20))
  end if
  deallocate(cnt,cnt_all,clm,clm_all,nrank,nrank_all)

contains

  subroutine lattice_point(is,xr,xout,inb)
    ! Position of lattice point xr of sink is, exactly as in create_cloud_from_sink
    integer,intent(in)::is
    real(dp),dimension(1:3),intent(in)::xr
    real(dp),dimension(1:3),intent(out)::xout
    logical,intent(out)::inb
    integer::jd
    inb=.false.
    xout=0d0
    if(sqrt(sum(xr**2))>rmax)return
    inb=.true.
    xout(1:3)=xsink(is,1:3)+xr(1:3)
    do jd=1,3
       if(period(jd).and.xout(jd)>boxlen)xout(jd)=xout(jd)-boxlen
       if(period(jd).and.xout(jd)<0d0)   xout(jd)=xout(jd)+boxlen
       if(xout(jd)<0d0.or.xout(jd)>boxlen)inb=.false.
    end do
  end subroutine lattice_point

  real(dp) function M_sun_code()
    use constants, only: M_sun
    M_sun_code=M_sun/(scale_d*scale_l**3)
  end function M_sun_code

end subroutine create_cloud_newborn
!##############################################################################
!##############################################################################
!##############################################################################
!##############################################################################
subroutine collect_acczone_avg_newborn(ilevel,ifirst)
  use amr_commons
  use pm_commons
  use mpi_mod
  implicit none
  integer,intent(in)::ilevel,ifirst
  !----------------------------------------------------------------------------
  ! collect_acczone_avg restricted to the clouds of sinks ifirst..nsink: sets
  ! weighted_*(isink,ilevel) for those sinks only, from the current uold of
  ! ilevel (start-of-step values for a coarser level that is mid-step).
  ! Collective: every rank must call it.
  !----------------------------------------------------------------------------
#ifndef WITHOUTMPI
  integer::info
#endif
  integer::jgrid,igrid,ipart,jpart,ig,ip,npart1,isink,n
  integer,dimension(1:nvector)::ind_grid,ind_part,ind_grid_part
  logical::found

  wden=0d0; wvol=0d0; weth=0d0; wmom=0d0; wdiv=0d0
  ig=0
  ip=0
  do jgrid=1,active(ilevel)%ngrid
     igrid=active(ilevel)%igrid(jgrid)
     npart1=numbp(igrid)
     if(npart1==0)cycle
     found=.false.
     ipart=headp(igrid)
     do jpart=1,npart1
        if(is_cloud(typep(ipart)))then
           if(-idp(ipart)>=ifirst)then
              if(.not.found)then
                 found=.true.
                 ig=ig+1
                 ind_grid(ig)=igrid
              end if
              ip=ip+1
              ind_part(ip)=ipart
              ind_grid_part(ip)=ig
              if(ip==nvector)then
                 call collect_acczone_avg_np(ind_grid,ind_part,ind_grid_part,ig,ip,ilevel)
                 ip=0
                 ig=1
                 ind_grid(1)=igrid
              end if
           end if
        end if
        ipart=nextp(ipart)
     end do
     if(ip==0)ig=0
  end do
  if(ip>0)call collect_acczone_avg_np(ind_grid,ind_part,ind_grid_part,ig,ip,ilevel)

  n=nsink-ifirst+1
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(wden(ifirst),wden_new(ifirst),n,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
  call MPI_ALLREDUCE(wvol(ifirst),wvol_new(ifirst),n,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
  call MPI_ALLREDUCE(weth(ifirst),weth_new(ifirst),n,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
  call MPI_ALLREDUCE(wdiv(ifirst),wdiv_new(ifirst),n,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
  call MPI_ALLREDUCE(wmom,wmom_new,nsinkmax*ndim,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
#else
  wden_new=wden; wvol_new=wvol; weth_new=weth; wdiv_new=wdiv; wmom_new=wmom
#endif
  do isink=ifirst,nsink
     weighted_density(isink,ilevel)=wden_new(isink)
     weighted_volume(isink,ilevel)=wvol_new(isink)
     weighted_momentum(isink,ilevel,1:ndim)=wmom_new(isink,1:ndim)
     weighted_ethermal(isink,ilevel)=weth_new(isink)
     weighted_divergence(isink,ilevel)=wdiv_new(isink)
  end do
end subroutine collect_acczone_avg_newborn
!##############################################################################
!##############################################################################
!##############################################################################
!##############################################################################
subroutine sync_force_newborn(ilevel,ifirst)
  use amr_commons
  use pm_commons
  use mpi_mod
  implicit none
  integer,intent(in)::ilevel,ifirst
  !----------------------------------------------------------------------------
  ! The sink force of synchro_fine restricted to the clouds of sinks ifirst..nsink:
  ! sets fsink_partial(isink,:,ilevel) for those sinks from the current f of
  ! ilevel, without touching the particles (sync with sync_force_only).
  ! Collective: every rank must call it.
  !----------------------------------------------------------------------------
#ifndef WITHOUTMPI
  integer::info
#endif
  integer::jgrid,igrid,ipart,jpart,ig,ip,npart1,isink
  integer,dimension(1:nvector)::ind_grid,ind_part,ind_grid_part
  logical::found

  fsink_new=0d0
  sync_force_only=.true.
  ig=0
  ip=0
  do jgrid=1,active(ilevel)%ngrid
     igrid=active(ilevel)%igrid(jgrid)
     npart1=numbp(igrid)
     if(npart1==0)cycle
     found=.false.
     ipart=headp(igrid)
     do jpart=1,npart1
        if(is_cloud(typep(ipart)))then
           if(-idp(ipart)>=ifirst)then
              if(.not.found)then
                 found=.true.
                 ig=ig+1
                 ind_grid(ig)=igrid
              end if
              ip=ip+1
              ind_part(ip)=ipart
              ind_grid_part(ip)=ig
              if(ip==nvector)then
                 call sync(ind_grid,ind_part,ind_grid_part,ig,ip,ilevel)
                 ip=0
                 ig=1
                 ind_grid(1)=igrid
              end if
           end if
        end if
        ipart=nextp(ipart)
     end do
     if(ip==0)ig=0
  end do
  if(ip>0)call sync(ind_grid,ind_part,ind_grid_part,ig,ip,ilevel)
  sync_force_only=.false.

#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(fsink_new,fsink_all,nsinkmax*ndim,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
#else
  fsink_all=fsink_new
#endif
  do isink=ifirst,nsink
     if(.not.direct_force_sink(isink))fsink_partial(isink,1:ndim,ilevel)=fsink_all(isink,1:ndim)
  end do
end subroutine sync_force_newborn
!################################################################
!################################################################
subroutine sym3_eigenvalues(a,eig)
  use amr_parameters, only: dp
  implicit none
  ! Eigenvalues of a real symmetric 3x3 matrix, ascending (trigonometric
  ! closed form, Smith 1961)
  real(dp),dimension(1:3,1:3),intent(in)::a
  real(dp),dimension(1:3),intent(out)::eig
  real(dp)::p1,p2,p,q,r,phi,detb
  real(dp),dimension(1:3,1:3)::b
  real(dp),parameter::pi_loc=3.14159265358979323846d0
  integer::i
  p1=a(1,2)**2+a(1,3)**2+a(2,3)**2
  q=(a(1,1)+a(2,2)+a(3,3))/3d0
  if(p1==0d0)then
     eig(1:3)=(/a(1,1),a(2,2),a(3,3)/)
  else
     p2=(a(1,1)-q)**2+(a(2,2)-q)**2+(a(3,3)-q)**2+2d0*p1
     p=sqrt(p2/6d0)
     b=a
     do i=1,3
        b(i,i)=b(i,i)-q
     end do
     b=b/p
     detb=b(1,1)*(b(2,2)*b(3,3)-b(2,3)*b(3,2))-b(1,2)*(b(2,1)*b(3,3)-b(2,3)*b(3,1)) &
          & +b(1,3)*(b(2,1)*b(3,2)-b(2,2)*b(3,1))
     r=max(-1d0,min(1d0,detb/2d0))
     phi=acos(r)/3d0
     eig(3)=q+2d0*p*cos(phi)
     eig(1)=q+2d0*p*cos(phi+2d0*pi_loc/3d0)
     eig(2)=3d0*q-eig(1)-eig(3)
  end if
  ! sort ascending
  if(eig(1)>eig(2))call swp(eig(1),eig(2))
  if(eig(2)>eig(3))call swp(eig(2),eig(3))
  if(eig(1)>eig(2))call swp(eig(1),eig(2))
contains
  subroutine swp(x,y)
    real(dp)::x,y,t
    t=x; x=y; y=t
  end subroutine swp
end subroutine sym3_eigenvalues
!################################################################
!################################################################
subroutine absorb_young_sinks
  use amr_commons
  use pm_commons
  use sink_feedback_parameters, only: id_stellar, nstellar
  use constants, only: pi, twopi, M_sun
  implicit none
  !----------------------------------------------------------------------------
  ! Absorption of young sinks (sink_absorb=.true.), called from update_sink on
  ! every rank with the same (replicated) sink arrays, so every rank takes the
  ! same decisions. Sink j (jsink) is absorbed into sink i (isink) when
  !   1. j is young:        t - t_birth(j) < sink_absorb_tff * t_ff(d_thr), and
  !                         (INDIVIDUAL_SINK_STARS) pre-main-sequence, abs(evolution_flag(j))==1
  !                         t_ff = sqrt(3 pi/(32 G d_thr)), d_thr the formation threshold
  !   2. i formed earlier (t_birth(i) < t_birth(j), ties by index) and is accreting
  !      (INDIVIDUAL_SINK_STARS: abs(evolution_flag(i))==1)
  !   3. |x_i - x_j| < r_absorb(j): sink_absorb_rjeans Jeans lengths at the formation threshold
  !      with the sound speed of j's birth cell (set at birth), or, for sinks without it
  !      (sink_absorb_rjeans<=0, clump-mode or restarted sinks), sink_absorb_racc * r_acc,
  !      r_acc = ir_cloud*dx(nlevelmax_sink)
  !   4. (INDIVIDUAL_SINK_STARS) msink(i)+msink(j) <= msink_actual(i): i never exceeds
  !      its own drawn final mass; otherwise j is left alone
  ! Among the i satisfying 2-4 the earliest born is taken. Nothing about j except its
  ! birth time and position enters, in particular not its drawn final mass or its
  ! evolution state, so absorbed IMF draws are a value-independent subset.
  ! Mass and momentum are conserved; i keeps its position (moving it to the centre of
  ! mass could shift its clouds by up to half the absorption radius in one step, more
  ! than the particle tree allows), so the centre of mass moves by m_j r_ij/(m_i+m_j),
  ! printed as dx_com;
  ! j is left with msink=0 and is removed by clean_merged_sinks at the next coarse step
  ! (accrete_sink does not accrete onto msink<=0 sinks).
  !----------------------------------------------------------------------------
  integer::isink,jsink,ibest,lev,istellar
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v,scale_m
  real(dp)::factG,d_thr,t_abs,dx_min,r_abs2,rr,mcom,best_tb
  real(dp),dimension(1:3)::r_rel,xcom,vcom,lcom
  logical,dimension(1:3)::period
  logical::ok

  if(nsink<2)return
  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  scale_m=scale_d*scale_l**3
  factG=1d0
  if(cosmo)factG=3d0/4d0/twopi*omega_m*aexp
  if(n_sink>0d0)then
     d_thr=n_sink/scale_nH
  else if(rho_sink>0d0)then
     d_thr=rho_sink/scale_d
  else
     d_thr=d_sink
  end if
  if(d_thr<=0d0)return
  t_abs=sink_absorb_tff*sqrt(3d0*pi/(32d0*factG*d_thr))
  dx_min=boxlen/dble(icoarse_max-icoarse_min+1)*0.5d0**nlevelmax_sink
  if(sink_constant_phys_radius)dx_min=dx_min/aexp
  r_abs2=(sink_absorb_racc*dble(ir_cloud)*dx_min)**2
  period(1)=(nx==1); period(2)=(ny==1); period(3)=(nz==1)

  do jsink=1,nsink
     if(msink(jsink)<=0d0)cycle
     if(t-t_birth(jsink)>=t_abs)cycle
#ifdef INDIVIDUAL_SINK_STARS
     ! only pre-main-sequence sinks are absorbed. With final masses >= group_mass this never
     ! binds within t_absorb (a young sink cannot reach its drawn mass); if it does, the
     ! IMF independence argument fails, so it is reported
     if(abs(evolution_flag(jsink))/=1)then
        if(myid==1)write(*,'(" WARNING absorb_young_sinks: young sink ",I8," (age/t_abs=",F6.3,") is not '// &
             & 'pre-main-sequence (flag=",I3,"); not absorbed")')idsink(jsink),(t-t_birth(jsink))/t_abs,evolution_flag(jsink)
        cycle
     end if
#endif
     ibest=0; best_tb=huge(1d0)
     do isink=1,nsink
        if(isink==jsink.or.msink(isink)<=0d0)cycle
        ok=(t_birth(isink)<t_birth(jsink)).or.(t_birth(isink)==t_birth(jsink).and.isink<jsink)
        if(.not.ok)cycle
#ifdef INDIVIDUAL_SINK_STARS
        if(abs(evolution_flag(isink))/=1)cycle
        if(msink(isink)+msink(jsink)>msink_actual(isink))cycle
#endif
        call min_image(xsink(jsink,1:3)-xsink(isink,1:3),r_rel,period)
        rr=sum(r_rel**2)
        if(r_absorb(jsink)>0d0)then
           if(rr>=r_absorb(jsink)**2)cycle
        else
           if(rr>=r_abs2)cycle
        end if
        if(t_birth(isink)<best_tb.or.(t_birth(isink)==best_tb.and.isink<ibest))then
           ibest=isink; best_tb=t_birth(isink)
        end if
     end do
     if(ibest==0)cycle
     isink=ibest
     call min_image(xsink(jsink,1:3)-xsink(isink,1:3),r_rel,period)

     if(myid==1)then
#ifdef INDIVIDUAL_SINK_STARS
        write(*,'(" absorb_young_sinks: sink ",I8," (age/t_abs=",F6.3,", m=",ES10.3," Msun, flag=",I3,'// &
             & '", drawn m_final=",ES10.3," Msun) into sink ",I8," (m=",ES10.3," Msun) at r/r_acc=",F6.2)') &
             & idsink(jsink),(t-t_birth(jsink))/t_abs,msink(jsink)*scale_m/M_sun,evolution_flag(jsink), &
             & msink_actual(jsink)*scale_m/M_sun,idsink(isink),msink(isink)*scale_m/M_sun, &
             & sqrt(sum(r_rel**2))/(dble(ir_cloud)*dx_min)
        if(r_absorb(jsink)>0d0)write(*,'("   absorption radius r_absorb/r_acc=",F7.3)')r_absorb(jsink)/(dble(ir_cloud)*dx_min)
#else
        write(*,'(" absorb_young_sinks: sink ",I8," (age/t_abs=",F6.3,", m=",ES10.3," Msun) into sink ",I8,'// &
             & '" (m=",ES10.3," Msun) at r/r_acc=",F6.2)') &
             & idsink(jsink),(t-t_birth(jsink))/t_abs,msink(jsink)*scale_m/M_sun,idsink(isink), &
             & msink(isink)*scale_m/M_sun,sqrt(sum(r_rel**2))/(dble(ir_cloud)*dx_min)
#endif
     end if

     ! Mass and momentum; i keeps its position. i's spin gains the pair's orbital angular
     ! momentum in its centre-of-mass frame, mu r x (v_j - v_i) (= the lcom of the merging
     ! in update_sink), which is Galilean invariant
     mcom=msink(isink)+msink(jsink)
     xcom(1:3)=xsink(isink,1:3)
     vcom(1:3)=(msink(isink)*vsink(isink,1:3)+msink(jsink)*vsink(jsink,1:3))/mcom
     lcom(1:3)=msink(isink)*msink(jsink)/mcom*cross3(r_rel,vsink(jsink,1:3)-vsink(isink,1:3))
     if(myid==1)write(*,'("   absorbed: dx_com/dx_min=",F7.3)')msink(jsink)*sqrt(sum(r_rel**2))/mcom/dx_min
     msink(isink)=mcom
#ifdef INDIVIDUAL_SINK_STARS
     sink_metallicity(isink,:)=sink_metallicity(isink,:)+sink_metallicity(jsink,:)
#endif
     msmbh(isink)=msmbh(isink)+msmbh(jsink)
     dmfsink(isink)=dmfsink(isink)+dmfsink(jsink)
     delta_mass(isink)=delta_mass(isink)+delta_mass(jsink)
     xsink(isink,1:3)=xcom(1:3)
     vsink(isink,1:3)=vcom(1:3)
     lsink(isink,1:3)=lcom(1:3)+lsink(isink,1:3)+lsink(jsink,1:3)
     ! i keeps its idsink, t_birth, tsink and (INDIVIDUAL_SINK_STARS) drawn final mass,
     ! metallicity and evolution state

     ! Empty j; clean_merged_sinks removes it at the next coarse step
     msink(jsink)=0d0
     msmbh(jsink)=0d0
     dmfsink(jsink)=0d0
     delta_mass(jsink)=0d0
     msum_overlap(jsink)=0d0
     dMsink_overdt(jsink)=0d0
     dMsmbh_overdt(jsink)=0d0
#ifdef INDIVIDUAL_SINK_STARS
     ! no stellar feedback from the emptied slot until it is removed
     evolution_flag(jsink)=1
     sink_metallicity(jsink,:)=0d0
#endif
     if(stellar)then
        do istellar=1,nstellar
           if(id_stellar(istellar)==idsink(jsink))id_stellar(istellar)=idsink(isink)
        end do
     end if
  end do

contains
  function cross3(a,b) result(c)
    real(dp),dimension(1:3),intent(in)::a,b
    real(dp),dimension(1:3)::c
    c(1)=a(2)*b(3)-a(3)*b(2)
    c(2)=a(3)*b(1)-a(1)*b(3)
    c(3)=a(1)*b(2)-a(2)*b(1)
  end function cross3
end subroutine absorb_young_sinks
#endif
