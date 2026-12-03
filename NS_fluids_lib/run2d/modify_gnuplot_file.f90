      PROGRAM time_average

      IMPLICIT NONE

      integer, PARAMETER :: firstline=0
      integer, PARAMETER :: lastline=84800
      integer, PARAMETER :: modify_type=1
      Real*8, PARAMETER :: x_increment=0.0d0
      Real*8, PARAMETER :: y_increment=-0.06d0
      Real*8 :: xdata,ydata,yplot
      Real*8 :: local_pi
      Real*8 :: base_vol,radblob,radcyl,vol_freeze,z_freeze
      integer :: i

      local_pi=4.0d0*atan(1.0d0)

      print *,"firstline=",firstline
      print *,"lastline=",lastline
      print *,"x_increment=",x_increment
      print *,"y_increment=",y_increment
      print *,"opening pos .... "
      open(unit=17, file= 'vol')
      print *,"opening pos_modify .... "
      open(unit=18, file= 'vol_modify')

      do i=1,firstline-1
       read(17,*) xdata,ydata
      enddo
      do i=1,lastline-firstline+1
       read(17,*) xdata,ydata
       if (modify_type.eq.0) then
        yplot=ydata+y_increment
       else if (modify_type.eq.1) then
        base_vol=0.00817965d0
        radblob=0.125d0
        radcyl=4.0d0*radblob
        vol_freeze=base_vol-ydata
        z_freeze=vol_freeze/(local_pi*radcyl*radcyl)
        yplot=z_freeze
       else
        print *,"modify_type invalid"
        stop
       endif
       write(18,*) xdata+x_increment,yplot
      enddo

      close(17)
      close(18)

      END PROGRAM
