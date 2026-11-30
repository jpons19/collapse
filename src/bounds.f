c     ******************************************************************
      subroutine bounds(n,rho,enie,vel,cye)
c     ******************************************************************
      implicit        none
      include 'size.inc'
      integer         i, n
      real*8 rho(-2:nmax),enie(-2:nmax),vel(-2:nmax),cye(-2:nmax)

c--------------------------------------------------------
c     boundary conditions 
c--------------------------------------------------------
 
      rho(0)  = rho(1)
      enie(0) = enie(1)
      vel(0)  = -vel(1)
      cye(0)  = cye(1)
      rho(-1) = rho(2)
      enie(-1)= enie(2)
      vel(-1) = -vel(2)
      cye(-1) = cye(2)
 
      rho(n+1)  = rho(n)
      enie(n+1) = enie(n)
      vel(n+1)  = vel(n)
      cye(n+1)  = cye(n)
      rho(n+2)  = rho(n)
      enie(n+2) = enie(n)
      vel(n+2)  = vel(n)
      cye(n+2)  = cye(n)

      return
      end

