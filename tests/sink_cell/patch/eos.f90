! Patched copy of hydro/eos.f90 for tests/sink_cell (only the 'custom' case differs)
subroutine barotropic_eos_temperature(density, temperature)
   use amr_parameters
   !--------------------------------------------------------------
   ! This routine selects the chosen EOS and calculates the
   ! temperature T[in Kelvin]/mu from the density[in H/cc]
   !--------------------------------------------------------------
   real(dp), intent(in) ::density
   real(dp), intent(out)::temperature
   real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
   real(dp)::rho_cgs

   call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)

   SELECT CASE (barotropic_eos_form)
   CASE ('isothermal')
      temperature = T2_eos
   CASE ('polytrope')
      temperature = T2_eos*((density/scale_nH)/polytrope_rho_cu)**(polytrope_index-1.0d0)
   CASE ('double_polytrope')
      ! to convert n to rho: rho = density/scale_nH*scale_d
      temperature = T2_eos * (1 + ((density/scale_nH)/polytrope_rho_cu)**(polytrope_index-1.0d0))
   CASE ('custom')
      ! tests/sink_cell, two isothermal phases (knee polytrope_rho_cu = the sphere's edge
      ! density rho_edge, polytrope_index = the temperature contrast C; both set by the
      ! patched condinit):
      !   rho >= rho_edge/sqrt(C) : T2_eos    (the sphere; P = rho_edge c_s^2 at its edge)
      !   rho <  rho_edge/sqrt(C) : C*T2_eos  (hot ambient at rho_edge/C; same pressure)
      ! The ambient stays isothermal under compression by up to sqrt(C), so it can sit in
      ! hydrostatic equilibrium around the sphere (an isobaric branch at the ambient
      ! density cannot: it has no pressure gradient and falls onto the sphere).
      if((density/scale_nH)>=polytrope_rho_cu/sqrt(polytrope_index))then
         temperature = T2_eos
      else
         temperature = T2_eos*polytrope_index
      endif
   CASE ('custom_poly')
      ! as 'custom', but the sphere phase stiffens as in Federrath et al. (2010) eq. 30-31
      ! (Boss-Bodenheimer test): P ~ rho^Gamma, Gamma = 1 below 2.5e-16 g/cm^3, 1.1 up to
      ! 5e-15 g/cm^3, 4/3 above; T continuous at the knees
      if((density/scale_nH)>=polytrope_rho_cu/sqrt(polytrope_index))then
         rho_cgs = density/scale_nH*scale_d
         if(rho_cgs<=2.5d-16)then
            temperature = T2_eos
         else if(rho_cgs<=5d-15)then
            temperature = T2_eos*(rho_cgs/2.5d-16)**0.1d0
         else
            temperature = T2_eos*(5d-15/2.5d-16)**0.1d0*(rho_cgs/5d-15)**(1d0/3d0)
         endif
      else
         temperature = T2_eos*polytrope_index
      endif
   CASE DEFAULT
     write(*,*)'unknown barotropic eos form'
     call clean_stop
   END SELECT

end subroutine barotropic_eos_temperature
