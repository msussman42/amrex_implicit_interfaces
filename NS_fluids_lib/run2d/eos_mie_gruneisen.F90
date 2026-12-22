      subroutine EOS_Mie_Gruneison_general(rho,internal_energy, &
        pressure,soundsqr)
      IMPLICIT NONE

      real(8), intent(in) :: rho,internal_energy
      real(8), intent(out) :: pressure
      real(8), intent(out) :: soundsqr
      real(8) :: rho0,T0,e0,p0_factor
      real(8) :: V0,V,Gamma0,c0,s
      real(8) :: eta
      real(8) :: mu
      real(8) :: rho0_c0_sq
      real(8) :: denom
      real(8) :: denom_sq
      real(8) :: denom_cu
      real(8) :: P_H
      real(8) :: dPH_dmu
      real(8) :: P
      real(8) :: dP_drho_e
      real(8) :: dP_de_rho
      real(8) :: c_sq
 
       !steel 
      rho0=7.850d0
      T0=293.0d0
      e0=477.0d4*T0
      Gamma0=1.16d0
      c0=4.570d+5
      if (1.eq.0) then !tungsten
       rho0=17.6d0
       e0=134.0d4*T0
       Gamma0=1.43d0
       c0=4.030d+5
      endif 

      if ((rho0.gt.0.0d0).and. &
          (rho.gt.0.0d0).and. &
          (T0.ge.0.0d0).and. &
          (internal_energy.ge.0.0d0).and. &
          (e0.ge.0.0d0)) then
       !do nothing
      else
       print *,"EOS_Mie_Gruneison invalid parms"
       print *,"rho0=",rho0
       print *,"rho=",rho
       print *,"T0=",T0
       print *,"internal_energy=",internal_energy
       print *,"e0=",e0
       stop
      endif

      V0=1.0d0/rho0
      V=1.0d0/rho
      if ((Gamma0.ge.1.0d0).and.(Gamma0.le.2.0d0).and.(c0.gt.0.0d0)) then
       !do nothing
      else
       print *,"Gamma0 or c0 invalid:",Gamma0,c0
       stop
      endif
      s=1.49d0

      if ((s.ge.1.2d0).and.(s.le.1.9d0)) then
       !do nothing
      else
       print *,"s invalid ",s
       stop
      endif

      eta=rho/rho0
      mu=eta-1.0d0
      rho0_c0_sq=rho0*c0*c0

      p0_factor=1.0D+6/(Gamma0*rho0*e0)

      if (mu.gt.0.0d0) then !rho>=rho0

       denom=1.0d0-(s-1.0d0)*mu
       if (denom.le.1.0D-12) then
        print *,"Compression exceeds Hugoniot asymptotic limit."
        stop
       endif
       denom_sq=denom*denom
       denom_cu=denom_sq*denom
        !mu=xi/(1-xi)
        !1+mu=1/(1-xi)
        !denom=(1-s xi)/(1-xi)
        !P_H=rho0 c0^2 xi/(1-s xi)^2
       P_H=(rho0_c0_sq*mu*(1.0d0+mu))/denom_sq
       dPH_dmu=rho0_c0_sq * (1.0d0 + (s + 1.0d0) * mu) / denom_cu
        !Arienti: 1-(G/2)(v0/v-1)=1-(G/2)(rho/rho0-1)=1-(G/2)mu
       P=P_H * (1.0d0 - 0.5d0 * Gamma0 * mu) + &
         rho0 * Gamma0 * internal_energy*p0_factor
       pressure=P

       if (pressure.gt.300.0d0) then
        !do nothing
       else if (pressure.le.300.0d0) then

         print *,"pressure invalid(a): ",pressure
         print *,"c0=",c0
         print *,"e0=",e0
         print *,"rho=",rho
         print *,"rho0=",rho0
         print *,"Gamma0=",Gamma0
         print *,"internal_energy=",internal_energy
         print *,"p0_factor=",p0_factor
         stop

       else
        print *,"pressure corrupt: ",pressure
        stop
       endif

       dP_drho_e = (dPH_dmu * (1.0d0 - 0.5d0 * Gamma0 * mu) -  &
                    0.5d0 * Gamma0 * P_H) / rho0
       dP_de_rho = rho0 * Gamma0 * p0_factor;

       c_sq = dP_drho_e + (P / (rho * rho)) * dP_de_rho

      else if (mu.le.0.0d0) then !rho<rho0

        ! rho0 c0^2 mu= rho0 c0^2 (rho/rho0 -1)=c0^2 (rho-rho0)
       P = rho0_c0_sq * mu + rho0 * Gamma0 * internal_energy*p0_factor;
       pressure=P

       if (pressure.gt.300.0d0) then
        !do nothing
       else if (pressure.le.300.0d0) then

        pressure=300.0d0

        if (pressure.gt.0.0d0) then
         !do nothing
        else if (pressure.le.0.0d0) then

         print *,"pressure invalid(b): ",pressure
         print *,"c0=",c0
         print *,"e0=",e0
         print *,"rho=",rho
         print *,"rho0=",rho0
         print *,"Gamma0=",Gamma0
         print *,"internal_energy=",internal_energy
         print *,"p0_factor=",p0_factor
         stop
        else
         print *,"pressure corrupt: ",pressure
         stop
        endif
       else
        print *,"pressure corrupt: ",pressure
        stop
       endif

       dP_drho_e = c0 * c0;
       dP_de_rho = rho0 * Gamma0 * p0_factor;

       c_sq = dP_drho_e + (P / (rho * rho)) * dP_de_rho;

      else
       print *,"mu invalid: ",mu
       stop
      endif 
      soundsqr=c_sq

      return
      end subroutine EOS_Mie_Gruneison_general
 
      program main
      IMPLICIT NONE
      external :: EOS_Mie_Gruneison_general
      real(8) :: rho,internal_energy
      real(8) :: pressure
      real(8) :: soundsqr
      real(8) :: rho0,T0,e0
      real(8) :: Gamma0,c0,s,p0
      real(8) :: den_floor,mu_cutoff,eta_cutoff,den_ceiling
      integer nplot,i
      real(8) :: delta_den,den,d_ceiling2

       !steel 
      p0=1.0D+6
      rho0=7.850d0
      T0=293.0d0
      e0=477.0d4*T0
      Gamma0=1.16d0
      c0=4.570d+5
      s=1.49d0
      if (1.eq.0) then !tungsten
       rho0=17.6d0
       e0=134.0d4*T0
       Gamma0=1.43d0
       c0=4.030d+5
      endif 
      den_floor=-p0/(c0*c0)+rho0
      mu_cutoff=0.75d0/(s-1.0d0)
      eta_cutoff=mu_cutoff+1.0d0
      den_ceiling=eta_cutoff*rho0
      mu_cutoff=0.75d0/(0.5*Gamma0);
      eta_cutoff=mu_cutoff+1.0;
      d_ceiling2=eta_cutoff*rho0;
      if (den_ceiling.gt.d_ceiling2) then
       den_ceiling=d_ceiling2
      endif

      print *,"den_floor ",den_floor
      print *,"den_ceiling ",den_ceiling
      nplot=1000
      delta_den=(den_ceiling-den_floor)/nplot
      do i=1,nplot
       den=den_floor+delta_den*(i-0.5d0)
       call EOS_Mie_Gruneison_general(den,e0, &
        pressure,soundsqr)
       print *,den,pressure,soundsqr
      enddo
 
      return
      end

