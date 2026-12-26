      subroutine growth_process(yn,ynp1,z)
      IMPLICIT NONE

      real(8), intent(in) :: yn 
      real(8), intent(in) :: z
      real(8), intent(out) :: ynp1 

! tanh(z)=(e^{z} - e^{-z})/(e^{z}+e^{-z})=sinh(z)/cosh(z)
! tanh'(z)=(cosh^{2}-sinh^{2})/cosh^{2}=1/cosh^{2}
! cosh^{2}-sinh^{2}=(e^{2z}+2+e^{-2z}-(e^{2z}-2+e^{-2z}))/4=1
      if (z.ge.0.0d0) then
       ynp1=yn*(1.0d0+tanh(z))
      else if (z.le.0.0d0) then
       ynp1=yn/(1.0d0-tanh(z))
      else
       print *,"z invalid ",z
       stop
      endif
      
      return
      end subroutine growth_process


      subroutine growth_process2(yn,ynp1,z)
      IMPLICIT NONE

      real(8), intent(in) :: yn 
      real(8), intent(in) :: z
      real(8), intent(out) :: ynp1 

      if (z.ge.0.0d0) then
       ynp1=yn*(1.0d0+z)
      else if (z.le.0.0d0) then
       ynp1=yn/(1.0d0-z)
      else
       print *,"z invalid ",z
       stop
      endif
      
      return
      end subroutine growth_process2

 
      program main
      IMPLICIT NONE
      external :: growth_process
      external :: growth_process2

! y'=lambda y
! y(t0)=y0
! y(t1)=y0 e^{\lambda(t1-t0)}
! y^{n+1}=y^{n} e^{\lambda dt}=y^{n}(1+\lambda dt+(\lambda dt)^{2}/2+\ldots)
! let z=lambda * dt
! case 1: e^{z}
! case 2: f(z)=(1+z) if z>0 and f(z)=1/(1-z) otherwise
! note: 1/(1-z)=1+z+z^2+\ldots if |z|<1
      integer nplot,i
      real(8) :: zlow,zhigh,yn,ynp1,z,ynp1alt

      nplot=500
      zlow=-2.0d0
      zhigh=2.0d0
      yn=1.0d0
      do i=0,nplot
       z=zlow+(zhigh-zlow)*i/nplot
       call growth_process(yn,ynp1,z) 
       call growth_process2(yn,ynp1alt,z) 
       print *,z,ynp1,ynp1alt,exp(z)
      enddo

      return
      end

