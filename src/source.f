c     ******************************************************************
      subroutine source(n,rho,enie,p,sd,sm,st,sy)
c     ******************************************************************
 
      implicit none
      include 'size.inc'
      include 'grid.inc'
      integer         i,n
      real*8 rho(-2:nmax),enie(-2:nmax),p(-2:nmax)
      real*8 sd(-2:nmax),sy(-2:nmax),sm(-2:nmax),st(-2:nmax)
      real*8 pi
      parameter (pi = 3.141592653589793238d0)
      
      do i=1,n
        sd(i)=0.d0
        sy(i)=0.d0
        st(i)=0.d0
        sm(i) = -rho(i)*(1.d0+enie(i))*alpha1(i)*x1(i)*
     1          ( 8.d0*pi*rad(i)*p(i) + m(i)/rad(i)**2 ) +
     1          alpha1(i)*x1(i)*m(i)*p(i)/rad(i)**2 +
     1          2.d0*alpha1(i)*p(i)/x1(i)/rad(i)
      enddo 
 
      return
      end
 

