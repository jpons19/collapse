c     ******************************************************************
      subroutine predic(ns,dt,rad,radm,ou,of,os,u)
c     ******************************************************************
 
      implicit none
      include 'size.inc'
      
      integer i,ns
      real*8 dt,radm(-2:nmax),ou(-2:nmax),of(-2:nmax),
     1       os(-2:nmax),u(-2:nmax),rad(-2:nmax),dvol
 
      do i=1,ns
        dvol = rad(i)**2*(radm(i)-radm(i-1))
        u(i) = ou(i) + dt*( (of(i-1)-of(i))/dvol + os(i) )
      enddo
 
      return
      end

c     ******************************************************************
      subroutine correc(ns,dt,rad,radm,ou,of,f,os,s,u)
c     ******************************************************************
 
      implicit        none
      include 'size.inc'
      
      integer         i,ns
      real*8 dt,radm(-2:nmax),ou(-2:nmax),of(-2:nmax),f(-2:nmax),
     1       os(-2:nmax),s(-2:nmax),u(-2:nmax),rad(-2:nmax),dvol
 
      do i=1,ns
        dvol = rad(i)**2*(radm(i)-radm(i-1))
        u(i) = ou(i) + 0.5*dt*( (of(i-1)+f(i-1)-of(i)-f(i))/dvol
     1        +  (os(i)+s(i)) )
      enddo

      return
      end
 

