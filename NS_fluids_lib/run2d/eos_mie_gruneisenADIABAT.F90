
       !material type=36
      subroutine EOS_Mie_Gruneison_general(rho,internal_energy, &
        pressure,soundsqr)
      IMPLICIT NONE

      real(8), intent(in) :: rho,internal_energy
      real(8), intent(out) :: pressure
      real(8), intent(out) :: soundsqr
      real(8) :: rho0,T0,e0,p0_factor
      real(8) :: Gamma0,c0,s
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
      if (1.eq.1) then !tungsten
       rho0=17.6d0
       e0=134.0d4*T0
       Gamma0=1.43d0
       c0=4.030d+5
      endif 
      s=1.49d0

      if ((rho0.gt.0.0d0).and. &
          (rho.gt.0.0d0).and. &
          (T0.gt.0.0d0).and. &
          (internal_energy.ge.0.0d0).and. &
          (e0.gt.0.0d0)) then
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

      if ((Gamma0.ge.1.0d0).and.(Gamma0.le.2.0d0).and.(c0.gt.0.0d0)) then
       !do nothing
      else
       print *,"Gamma0 or c0 invalid:",Gamma0,c0
       stop
      endif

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
       P=P_H * (1.0d0 - 0.5d0 * Gamma0 * mu) + &
         rho0 * Gamma0 * internal_energy*p0_factor
       pressure=P

       dP_drho_e = (dPH_dmu * (1.0d0 - 0.5d0 * Gamma0 * mu) -  &
                    0.5d0 * Gamma0 * P_H) / rho0
       dP_de_rho = rho0 * Gamma0 * p0_factor

       c_sq = dP_drho_e + (P / (rho * rho)) * dP_de_rho

      else if (mu.le.0.0d0) then !rho<rho0

        ! rho0 c0^2 mu= rho0 c0^2 (rho/rho0 -1)=c0^2 (rho-rho0)
       P = rho0_c0_sq * mu + rho0 * Gamma0 * internal_energy*p0_factor
       pressure=P

       dP_drho_e = c0 * c0
       dP_de_rho = rho0 * Gamma0 * p0_factor

       c_sq = dP_drho_e + (P / (rho * rho)) * dP_de_rho

      else
       print *,"mu invalid: ",mu
       stop
      endif 
      soundsqr=c_sq

      return
      end subroutine EOS_Mie_Gruneison_general

      subroutine EOS_Mie_Gruneison_general_part1(rho, &
        pressure,soundsqr)
      IMPLICIT NONE

      real(8), intent(in) :: rho
      real(8), intent(out) :: pressure
      real(8), intent(out) :: soundsqr
      real(8) :: rho0
      real(8) :: Gamma0,c0,s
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
      real(8) :: c_sq


       !steel 
      rho0=7.850d0
      Gamma0=1.16d0
      c0=4.570d+5
      if (1.eq.1) then !tungsten
       rho0=17.6d0
       Gamma0=1.43d0
       c0=4.030d+5
      endif 
      s=1.49d0

      if ((rho0.gt.0.0d0).and. &
          (rho.gt.0.0d0)) then
       !do nothing
      else
       print *,"EOS_Mie_Gruneison part1  invalid parms"
       print *,"rho0=",rho0
       print *,"rho=",rho
       stop
      endif

      if ((Gamma0.ge.1.0d0).and.(Gamma0.le.2.0d0).and.(c0.gt.0.0d0)) then
       !do nothing
      else
       print *,"Gamma0 or c0 invalid:",Gamma0,c0
       stop
      endif

      if ((s.ge.1.2d0).and.(s.le.1.9d0)) then
       !do nothing
      else
       print *,"s invalid ",s
       stop
      endif

      eta=rho/rho0
      mu=eta-1.0d0
      rho0_c0_sq=rho0*c0*c0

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
       P=P_H * (1.0d0 - 0.5d0 * Gamma0 * mu) 
       pressure=P

       dP_drho_e = (dPH_dmu * (1.0d0 - 0.5d0 * Gamma0 * mu) -  &
                    0.5d0 * Gamma0 * P_H) / rho0

       c_sq = dP_drho_e 

      else if (mu.le.0.0d0) then !rho<rho0

        ! rho0 c0^2 mu= rho0 c0^2 (rho/rho0 -1)=c0^2 (rho-rho0)
       P = rho0_c0_sq * mu 
       pressure=P

       dP_drho_e = c0 * c0

       c_sq = dP_drho_e

      else
       print *,"mu invalid: ",mu
       stop
      endif 
      soundsqr=c_sq

      return
      end subroutine EOS_Mie_Gruneison_general_part1


       !material type=38
      subroutine EOS_Mie_Gruneison_generalADIABAT(rho,internal_energy, &
        pressure,soundsqr)
      IMPLICIT NONE
      external :: EOS_Mie_Gruneison_general_part1

      real(8), intent(in) :: rho,internal_energy
      real(8), intent(out) :: pressure
      real(8), intent(out) :: soundsqr
      real(8) :: rho0,T0,e0,p0_factor
      real(8) :: Gamma0,c0,s
      real(8) :: P
      real(8) :: c_sq
      real(8) :: alpha
      real(8) :: local_soundsqr
      real(8) :: local_pressure
      real(8) :: xlo,xhi,d_xi_d_rho,quad_sum,x,r
      real(8) :: quad_sum_test,quad_expect
      integer iquad
      integer, parameter :: nquad=10
      real(8) :: xquad(nquad)
      real(8) :: wquad(nquad)
      real(8) :: dataquad(nquad)

      xquad(1)=-0.9739065285171717d0 
      xquad(10)=0.9739065285171717d0 
      xquad(2)=-0.8650633666889845d0
      xquad(9)=0.8650633666889845d0
      xquad(3)=-0.6794095682990244d0
      xquad(8)=0.6794095682990244d0
      xquad(4)=-0.4333953941292472d0
      xquad(7)=0.4333953941292472d0
      xquad(5)=-0.1488743389816312d0
      xquad(6)=0.1488743389816312d0

      wquad(1)=0.0666713443086881d0
      wquad(10)=0.0666713443086881d0
      wquad(2)=0.1494513491505804d0
      wquad(9)=0.1494513491505804d0
      wquad(3)=0.2190863625159820d0
      wquad(8)=0.2190863625159820d0
      wquad(4)=0.2692667193099965d0
      wquad(7)=0.2692667193099965d0
      wquad(5)=0.2955242247147530d0
      wquad(6)=0.2955242247147530d0
     

       !steel 
      rho0=7.850d0
      T0=293.0d0
      e0=477.0d4*T0
      Gamma0=1.16d0
      c0=4.570d+5
      if (1.eq.1) then !tungsten
       rho0=17.6d0
       e0=134.0d4*T0
       Gamma0=1.43d0
       c0=4.030d+5
      endif 
      s=1.49d0

      if ((rho0.gt.0.0d0).and. &
          (rho.gt.0.0d0).and. &
          (T0.gt.0.0d0).and. &
          (internal_energy.ge.0.0d0).and. &
          (e0.gt.0.0d0)) then
       !do nothing
      else
       print *,"EOS_Mie_Gruneison ADIABAT invalid parms"
       print *,"rho0=",rho0
       print *,"rho=",rho
       print *,"T0=",T0
       print *,"internal_energy=",internal_energy
       print *,"e0=",e0
       stop
      endif

      if ((Gamma0.ge.1.0d0).and.(Gamma0.le.2.0d0).and.(c0.gt.0.0d0)) then
       !do nothing
      else
       print *,"Gamma0 or c0 invalid:",Gamma0,c0
       stop
      endif

      if ((s.ge.1.2d0).and.(s.le.1.9d0)) then
       !do nothing
      else
       print *,"s invalid ",s
       stop
      endif

      p0_factor=1.0D+6/(Gamma0*rho0*e0)
      alpha=rho0*Gamma0*p0_factor

      xhi=1.0d0-rho0/rho
      xlo=0.0d0
      d_xi_d_rho=rho0/(rho*rho)

      quad_sum=0.0d0
      quad_sum_test=0.0d0
      do iquad=1,nquad
       x=0.5d0*(xhi-xlo)*xquad(iquad)+0.5d0*(xhi+xlo)
        !rho0/r=1-x  r=rho0/(1-x)
       r=rho0/(1.0d0-x)
       call EOS_Mie_Gruneison_general_part1(r, &
        dataquad(iquad),local_soundsqr)
       quad_sum=quad_sum+0.5d0*(xhi-xlo)*wquad(iquad)* &
        dataquad(iquad)* &
        (alpha/rho0)*exp(alpha*(xhi-x)/rho0)
       quad_sum_test=quad_sum_test+wquad(iquad)*(xquad(iquad)**10)
      enddo

      quad_expect=2.0d0/11.0d0
      if (abs(quad_expect-quad_sum_test).le.1.0D-10*abs(quad_expect)) then
       !do nothing
      else
       print *,"quad_expect,quad_sum_test mismatch ", &
          quad_expect,quad_sum_test
       stop
      endif

      call EOS_Mie_Gruneison_general_part1(rho, &
        local_pressure,local_soundsqr)
      P=local_pressure+alpha*e0*exp((alpha/rho0)*xhi)+quad_sum
      pressure=P

      c_sq=local_soundsqr+ &
        alpha*(alpha/rho0)*e0*exp((alpha/rho0)*xhi)*d_xi_d_rho+ &
        (alpha/rho0)*quad_sum*d_xi_d_rho+ &
        (alpha/rho0)*local_pressure*d_xi_d_rho

      soundsqr=c_sq

      return
      end subroutine EOS_Mie_Gruneison_generalADIABAT

      program main
      IMPLICIT NONE
      external :: EOS_Mie_Gruneison_generalADIABAT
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
      if (1.eq.1) then !tungsten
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
       call EOS_Mie_Gruneison_generalADIABAT(den,e0, &
        pressure,soundsqr)
       print *,den,pressure,soundsqr
      enddo
 
      return
      end

