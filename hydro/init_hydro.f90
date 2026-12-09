subroutine init_hydro
  use amr_commons
  use hydro_commons
#ifdef RT
  use rt_parameters,only: convert_birth_times
#endif
  use mpi_mod
#if NGSD > 0
  use dust_gsd, only: gsd_fill_number
#endif
  implicit none
#ifndef WITHOUTMPI
  integer::info,info2,dummy_io
#endif
  integer::ncell,ncache,iskip,igrid,i,ilevel,ind,ivar
  integer::nvar2,ilevel2,numbl2,ilun,ibound,istart
  integer::nnoadv_file,nvar_adv
  integer::ncpu2,ndim2,nlevelmax2,nboundary2
  integer ,dimension(:),allocatable::ind_grid
  real(dp),dimension(:),allocatable::xx
  real(dp)::gamma2
  character(LEN=80)::fileloc
  character(LEN=5)::nchar,ncharcpu
  integer,parameter::tag=1108
  integer::ivar_mapped,ivar_abs
#if NENER>0
  integer::irad
#endif

#ifdef RTZ_ONE_CELL_TEST
  real(dp),dimension(1:nvar)::reload_uold
#endif

  if(verbose)write(*,*)'Entering init_hydro'

  !------------------------------------------------------
  ! Allocate conservative, cell-centered variables arrays
  !------------------------------------------------------
  ncell=ncoarse+twotondim*ngridmax
  allocate(uold(1:ncell,1:nvar))
  allocate(unew(1:ncell,1:nvar))
  uold=0.0d0; unew=0.0d0
  if(MC_tracer) then
     allocate(fluxes(1:ncell,1:twondim))
     fluxes(1:ncell,1:twondim)=0.0d0
  end if
#if NVARNOADVECT>0
  allocate(unoadvect(1:ncell,1:nvarnoadvect))
  !TODO(code): we might want a different initial value per variable
  unoadvect=noadvect_init
  if(cost_measured>0d0.and.(cost_ivar<1.or.cost_ivar>nvarnoadvect))then
     if(myid==1)write(*,*)'cost_measured: cost_ivar must be in 1..NVARNOADVECT, it is',cost_ivar
     call clean_stop
  end if
  if(cost_measured>0d0.and.cost_cell_ratio_max<1d0)then
     if(myid==1)write(*,*)'cost_measured: cost_cell_ratio_max must be >= 1, it is',cost_cell_ratio_max
     call clean_stop
  end if
  if(cost_measured>0d0.and.noadvect_init>=0d0.and.myid==1) &
       & write(*,*)'Warning: cost_measured reads cells with noadvect_init >= 0 as measured'
#else
  if(cost_measured>0d0)then
     if(myid==1)write(*,*)'cost_measured needs a build with NVARNOADVECT >= 1'
     call clean_stop
  end if
#endif
  if(momentum_feedback>0)then
     allocate(pstarold(1:ncell))
     allocate(pstarnew(1:ncell))
     pstarold=0.0d0; pstarnew=0.0d0
  endif
  if(pressure_fix)then
     allocate(divu(1:ncell))
     allocate(enew(1:ncell))
     divu=0.0d0; enew=0.0d0
  end if
  if(strict_equilibrium>0)then
     allocate(rho_eq(1:ncell))
     allocate(p_eq(1:ncell))
     rho_eq=0.0d0; p_eq=0.0d0
  endif

  !--------------------------------
  ! For a restart, read hydro file
  !--------------------------------
  if(nrestart>0)then
     ilun=ncpu+myid+103
     call title(nrestart,nchar)

     if(IOGROUPSIZEREP>0)then
        call title(((myid-1)/IOGROUPSIZEREP)+1,ncharcpu)
        fileloc='output_'//TRIM(nchar)//'/group_'//TRIM(ncharcpu)//'/hydro_'//TRIM(nchar)//'.out'
     else
        fileloc='output_'//TRIM(nchar)//'/hydro_'//TRIM(nchar)//'.out'
     endif

     call title(myid,nchar)
     fileloc=TRIM(fileloc)//TRIM(nchar)

     ! Wait for the token
#ifndef WITHOUTMPI
     if(IOGROUPSIZE>0) then
        if (mod(myid-1,IOGROUPSIZE)/=0) then
           call MPI_RECV(dummy_io,1,MPI_INTEGER,myid-1-1,tag,&
                & MPI_COMM_WORLD,MPI_STATUS_IGNORE,info2)
        end if
     endif
#endif

     open(unit=ilun,file=fileloc,form='unformatted')
     read(ilun)ncpu2
     read(ilun)nvar2
     ! The non-advected scalars in the file: nvarnoadvect_og if set (>= 0); otherwise this build's
     ! number if the file has exactly that many variables beyond the advected ones, else none
     nvar_adv=nvar
     if(strict_equilibrium>0)nvar_adv=nvar+2
     if(nvarnoadvect_og>=0)then
        nnoadv_file=nvarnoadvect_og
     else if(nvarnoadvect>0.and.nvar2==nvar_adv+nvarnoadvect)then
        nnoadv_file=nvarnoadvect
     else
        nnoadv_file=0
     end if
     nvar2 = nvar2 - nnoadv_file
     if(strict_equilibrium>0)nvar2=nvar2-2
     read(ilun)ndim2
     read(ilun)nlevelmax2
     read(ilun)nboundary2
     read(ilun)gamma2
     if(myid==1)then
        write(*,*)'Restart - Non-thermal pressure / Passive scalar mapping'
        write(*,'(A50)')"__________________________________________________"
        do i=1,nvar2-nhydro
            if(remap_pscalar(i).gt.0) then
               write(*,'(A,I3,A,I3)') ' Restart var',i+nhydro,' loaded in var',remap_pscalar(i)
            else if(remap_pscalar(i).gt.-1)then
               write(*,'(A,I3,A)') ' Restart var',i+nhydro,' read but not loaded'
            else
               write(*,'(A,I3,A)') ' Restart var',i+nhydro,' not read'
            endif
        enddo
        write(*,'(A50)')"__________________________________________________"
     endif
#ifdef RT
     if((neq_chem.or.rt).and.nvar2.lt.nvar)then ! OK to add ionization fraction vars
        ! Convert birth times for RT postprocessing:
        if(rt.and.static) convert_birth_times=.true.
        if(myid==1) write(*,*)'File hydro.tmp is not compatible'
        if(myid==1) write(*,*)'Found nvar2  =',nvar2
        if(myid==1) write(*,*)'Expected=',nvar
        if(myid==1) write(*,*)'..so only reading first ',nvar2, &
                  'variables and setting the rest to zero'
     end if
     if((neq_chem.or.rt).and.nvar2.gt.nvar)then ! Not OK to drop variables
        if(myid==1) write(*,*)'File hydro.tmp is not compatible'
        if(myid==1) write(*,*)'Found   =',nvar2
        if(myid==1) write(*,*)'Expected=',nvar
        call clean_stop
     end if
#endif
     do ilevel=1,nlevelmax2
        do ibound=1,nboundary+ncpu
           if(ibound<=ncpu)then
              ncache=numbl(ibound,ilevel)
              istart=headl(ibound,ilevel)
           else
              ncache=numbb(ibound-ncpu,ilevel)
              istart=headb(ibound-ncpu,ilevel)
           end if
           read(ilun)ilevel2
           read(ilun)numbl2
           if(numbl2.ne.ncache)then
              write(*,*)'File hydro.tmp is not compatible'
              write(*,*)'Found   =',numbl2,' for level ',ilevel2
              write(*,*)'Expected=',ncache,' for level ',ilevel
           end if
           if(ncache>0)then
              allocate(ind_grid(1:ncache))
              allocate(xx(1:ncache))
              ! Loop over level grids
              igrid=istart
              do i=1,ncache
                 ind_grid(i)=igrid
                 igrid=next(igrid)
              end do
              ! Loop over cells
              do ind=1,twotondim
                 iskip=ncoarse+(ind-1)*ngridmax

                 ! Loop over conservative variables
                 ! Read density and velocities --> density and momenta
                 do ivar=1,neul-1
                    read(ilun)xx
                    if(ivar==1)then ! Read density
                       do i=1,ncache
                          uold(ind_grid(i)+iskip,1)=xx(i)
                       end do
                    else  ! Read velocity field
                       do i=1,ncache
                          uold(ind_grid(i)+iskip,ivar)=xx(i)*max(uold(ind_grid(i)+iskip,1),smallr)
                       end do
                    end if
                 end do

#if NENER>0
                 ! Read non-thermal pressures --> non-thermal energies
                 do ivar=nhydro+1,nhydro+nener
                    if(remap_pscalar(ivar-nhydro).gt.-1) read(ilun)xx
                    do i=1,ncache
                       if(remap_pscalar(ivar-nhydro).gt.0) then
                          uold(ind_grid(i)+iskip,remap_pscalar(ivar-nhydro))=xx(i)/(gamma_rad(ivar-nhydro)-1d0)
                       else if(remap_pscalar(ivar-nhydro).lt.0) then
                          uold(ind_grid(i)+iskip,abs(remap_pscalar(ivar-nhydro)))=0d0
                       endif
                    end do
                 end do
#endif
                 ! Read thermal pressure --> total fluid energy
                 read(ilun)xx
                 do i=1,ncache
                    xx(i)=xx(i)/(gamma-1d0)
                    if (uold(ind_grid(i)+iskip,1)>0.)then
                    xx(i)=xx(i)+0.5d0*uold(ind_grid(i)+iskip,2)**2/max(uold(ind_grid(i)+iskip,1),smallr)
#if NDIM>1
                    xx(i)=xx(i)+0.5d0*uold(ind_grid(i)+iskip,3)**2/max(uold(ind_grid(i)+iskip,1),smallr)
#endif
#if NDIM>2
                    xx(i)=xx(i)+0.5d0*uold(ind_grid(i)+iskip,4)**2/max(uold(ind_grid(i)+iskip,1),smallr)
#endif
#if NENER>0
                    do irad=1,nener
                       xx(i)=xx(i)+uold(ind_grid(i)+iskip,nhydro+irad)
                    end do
#endif
                 else
                    xx(i)=0
                 end if
                    uold(ind_grid(i)+iskip,neul)=xx(i)
                 end do
#if NVAR>NHYDRO+NENER
                 ! Read passive scalars
                 if(nvar2.eq.nvar)then
                    do ivar=nhydro+1+nener,nvar
                       ivar_mapped = remap_pscalar(ivar-nhydro)
                       if(ivar_mapped.gt.-1) read(ilun)xx
                       if(ivar_mapped.gt.0)then
                          do i=1,ncache
                             uold(ind_grid(i)+iskip,ivar_mapped)=xx(i)*max(uold(ind_grid(i)+iskip,1),smallr)
                          end do
                       else if(ivar_mapped.lt.0) then
                          ivar_abs = abs(ivar_mapped)
                          do i=1,ncache
                             uold(ind_grid(i)+iskip,ivar_abs)=0d0
                          end do
                       endif
                    end do
                 else if(nvar2.gt.nvar)then
                    do ivar=nhydro+1+nener,nvar
                       ivar_mapped = remap_pscalar(ivar-nhydro)
                       if(ivar_mapped.gt.-1) read(ilun)xx
                       if(ivar_mapped.gt.0)then
                          do i=1,ncache
                             uold(ind_grid(i)+iskip,ivar_mapped)=xx(i)*max(uold(ind_grid(i)+iskip,1),smallr)
                          end do
                       else if(ivar_mapped.lt.0) then
                          ivar_abs = abs(ivar_mapped)
                          do i=1,ncache
                             uold(ind_grid(i)+iskip,ivar_abs)=0d0
                          end do
                       endif
                    end do
                    do ivar=nvar+1,nvar2
                       read(ilun)xx
                    end do
                 else
                    do ivar=nhydro+1+nener,nvar2
                       ivar_mapped = remap_pscalar(ivar-nhydro)
                       if(ivar_mapped.gt.-1) read(ilun)xx
                       if(ivar_mapped.gt.0)then
                          do i=1,ncache
                             uold(ind_grid(i)+iskip,ivar_mapped)=xx(i)*max(uold(ind_grid(i)+iskip,1),smallr)
                          end do
                       else if(ivar_mapped.lt.0) then
                          ivar_abs = abs(ivar_mapped)
                          do i=1,ncache
                             uold(ind_grid(i)+iskip,ivar_abs)=0d0
                          end do
                       endif
                    end do
                 endif
#endif
                 ! Read the file's non-advected scalars; those beyond this build's are skipped
                 do ivar=1,nnoadv_file
                    read(ilun)xx
#if NVARNOADVECT>0
                    if(ivar<=nvarnoadvect)then
                       do i=1,ncache
                          unoadvect(ind_grid(i)+iskip,ivar)=xx(i)
                       end do
                    end if
#endif
                 end do
                 ! Read equilibrium density and pressure profiles
                 if(strict_equilibrium>0)then
                    read(ilun)xx
                    do i=1,ncache
                       rho_eq(ind_grid(i)+iskip)=xx(i)
                    end do
                    read(ilun)xx
                    do i=1,ncache
                       p_eq(ind_grid(i)+iskip)=xx(i)
                    end do
                 endif

              end do
              deallocate(ind_grid,xx)
           end if
        end do
     end do
     close(ilun)
#if NGSD > 0
     ! A GSD bin with mass and no number gets all its grains at the reference mass (dust_gsd): the
     ! output of a build without the numbers. Such a restart (NGSD 0 -> 1) needs remap_pscalar to put
     ! the file's passive scalars in this build's slots (the number slots ingsd.. come first, so they
     ! shift the ones after them); the number slots, mapped to nothing, read 0 and are filled here.
     call gsd_fill_number(uold, ncell, ncell)
#endif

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

#ifndef WITHOUTMPI
     if(debug)write(*,*)'hydro.tmp read for processor ',myid
     call MPI_BARRIER(MPI_COMM_WORLD,info)
#endif
     if(verbose)write(*,*)'HYDRO backup files read completed'
  end if

#ifdef RTZ_ONE_CELL_TEST
  ! manual read and set uold for debugging
  open(unit=1745, file='./reload_uold.txt', status='old', action='read')
  read(1745,*) reload_uold
  close(1745)

  do i=1,ncell
     do ivar=1,nvar
        uold(i,ivar) = reload_uold(ivar)
     end do
  end do

  if (myid==1) then
     write(*,*) "check after reading uold:"
     write(*,*) uold(1, 1:nvar)
  end if
#endif

end subroutine init_hydro
