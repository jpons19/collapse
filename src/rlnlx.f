c     ******************************************************************
      subroutine reclnl(n,rad,radm,u,um,up)
c     ******************************************************************
 
      implicit none
      include 'size.inc'
      
      integer i,n
      real*8 rad(-2:nmax),radm(-2:nmax),s(-2:nmax),ss(-2:nmax)
      real*8 u(-2:nmax),um(-2:nmax),up(-2:nmax)

      do i=-1,n
        ss(i) = (u(i+1)-u(i))/(rad(i+1)-rad(i))
      enddo
 
      s(-1) = 0.d0
      s(n+1) = 0.d0
 
      do i=0,n
        if (ss(i)*ss(i-1).gt.0.) then
          s(i) = min(dabs(ss(i)),dabs(ss(i-1)))/dabs(ss(i))*ss(i)
        else
          s(i) = 0.d0
        end if
      enddo

      do i=-1,n+1
        um(i) = u(i) + s(i)*(radm(i-1)-rad(i))
        up(i) = u(i) + s(i)*(radm(i)  -rad(i))
      enddo 
 
      return
      end
 
