c     ******************************************************************
      subroutine cournt(ns,rad,radm,vel,cs,dthfac,dt)
c     ******************************************************************
 
      implicit none
      include 'size.inc'
      
      real*8 rad(-2:nmax),radm(-2:nmax),vel(-2:nmax),cs(-2:nmax)
      integer i,ic,ns
      real*8 dtcc,dtest,lamb1,lamb3,dthfac,dt
 
      ic=0
      dtcc=0.0
 
      do i=0,ns-1
          lamb1 = (vel(i)-cs(i))/(1.d0-vel(i)*cs(i))
          lamb3 = (vel(i)+cs(i))/(1.d0+vel(i)*cs(i))
          dtest=dabs(lamb3-lamb1)/(radm(i+1)-radm(i))
          if (dtest.gt.dtcc) then
              ic=i
              dtcc=dtest
          end if
      enddo 
 
      dt = dthfac/dtcc

      return

      end
 
 
