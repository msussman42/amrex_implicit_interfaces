      PROGRAM time_average

      IMPLICIT NONE

      integer, PARAMETER :: firstline=0
      !one less than number of lines in the file
      integer, PARAMETER :: lastline=47549 
      integer, PARAMETER :: modify_type=2
      Real*8, PARAMETER :: x_increment=0.0d0
      Real*8, PARAMETER :: y_increment=-0.06d0
      Real*8 :: xdata,ydata,yplot
      Real*8 :: xdata_prev,ydata_prev
      Real*8 :: local_pi
      Real*8 :: base_vol,radblob,radcyl,vol_freeze
      integer :: i

      local_pi=4.0d0*atan(1.0d0)

      print *,"firstline=",firstline
      print *,"lastline=",lastline
      print *,"x_increment=",x_increment
      print *,"y_increment=",y_increment
      print *,"opening pos or vol or vol_ice .... "
      open(unit=17, file= 'vol_ice')
      print *,"opening pos_modify or vol_modify or vol_ice_modify.... "
      open(unit=18, file= 'vol_ice_modify')

      do i=1,firstline-1
       read(17,*) xdata,ydata
      enddo

      do i=1,lastline-firstline+1
       if (i.gt.1) then
        xdata_prev=xdata
        ydata_prev=ydata
       endif
       read(17,*) xdata,ydata
       if (i.eq.1) then
        xdata_prev=xdata
        ydata_prev=ydata
       endif
       if (modify_type.eq.0) then
        yplot=ydata+y_increment
       else if (modify_type.eq.1) then
        base_vol=0.00817965d0
        radblob=0.125d0
        radcyl=4.0d0*radblob
        vol_freeze=base_vol-ydata
        yplot=vol_freeze/(local_pi*radcyl*radcyl)
       else if (modify_type.eq.2) then
!       base_vol=0.0452339436
        base_vol=0.0452376626
        radblob=0.125d0
        radcyl=4.0d0*radblob
        vol_freeze=ydata-base_vol
        if (vol_freeze.lt.0.0d0) then
         vol_freeze=0.0
        endif
        yplot=vol_freeze/(local_pi*radcyl*radcyl)
       else
        print *,"modify_type invalid"
        stop
       endif
       write(18,*) xdata+x_increment,yplot
      enddo

      close(17)
      close(18)

      END PROGRAM
