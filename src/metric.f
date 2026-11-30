c     ******************************************************************
      subroutine metric(n,rad,radm,dens,momen,tauld,vel,p,
     &                  m,mm,x,xm,alpha1,alpham,mb)
c     ******************************************************************

      implicit none
      include 'size.inc'
      
      doubleprecision pi
      parameter (pi = 3.141592653589793238d0)
      integer i,n
      doubleprecision rad(-2:nmax),radm(-2:nmax)
      doubleprecision dens(-2:nmax),momen(-2:nmax),tauld(-2:nmax),
     &                vel(-2:nmax),p(-2:nmax)
      doubleprecision m(-2:nmax),mm(-2:nmax),x(-2:nmax),xm(-2:nmax),
     &                alpha1(-2:nmax),alpham(-2:nmax),mb(-2:nmax)
      
      doubleprecision x1,x2,x3
      doubleprecision term1,term2,term3
      doubleprecision a,b,c,ca,cb,cc
      doubleprecision phi(-2:nmax),scale
      doubleprecision rmin,rmax,y(-2:nmax),yy(-2:nmax)

c     integrating mass *************************************************

      do 10 i=1,n
        y(i) = 4.d0*pi*rad(i)**2*(tauld(i)+dens(i))
   10 continue

      rmin = rad(1)
      rmax = rad(n)

      m(1) = 4.d0/3.d0*pi*rad(1)**3*(tauld(1)+dens(1))
      call avint(n,rad,y,rmin,rmax,m) 
      m(n+1)=m(n)

c     integrating  barionic mass ****************************************

      do 11 i=1,n
        y(i) = 4.d0*pi*rad(i)**2*dens(i)
   11 continue

      mb(1)=4.d0/3.d0*pi*rad(1)**3*dens(1)
      call avint(n,rad,y,rmin,rmax,mb)
      mb(n+1)=mb(n)

c     mass is interpolated to interfaces with parabolic precision ******

      mm(0) = 0.d0
      do 3 i=2,n
        if (i.eq.n) goto 15
        x1 = rad(i-1)
        x2 = rad(i)
        x3 = rad(i+1)
        term1 = m(i-1)/((x1-x2)*(x1-x3))
        term2 = m(i)/((x2-x1)*(x2-x3))
        term3 = m(i+1)/((x3-x1)*(x3-x2))
        a = term1+term2+term3
        b = -(x2+x3)*term1-(x1+x3)*term2-(x1+x2)*term3
        c = x2*x3*term1+x1*x3*term2+x1*x2*term3
        if (i.gt.2) goto 14
        ca = a
        cb = b
        cc = c
        goto 15
   14   ca = .5*(a+ca)
        cb = .5*(b+cb)
        cc = .5*(c+cc)
   15   mm(i-1) = ca*radm(i-1)**2 + cb*radm(i-1) + cc
        ca = a
        cb = b
        cc = c
    3 continue
      mm(n+1)=mm(n)

      x(1) = (1.d0-2.d0*m(1)/rad(1))**(-0.5)
      xm(0)=1.d-0
       do 30 i=2,n+1
         x(i) = (1.d0-2.d0*m(i)/rad(i))**(-0.5)
         xm(i-1) = (1.d0-2.d0*mm(i-1)/radm(i-1))**(-0.5)
   30 continue

c     integrating gravitational potential ******************************

      do 40 i=1,n
        yy(i) = x(i)**2*(m(i)/rad(i)**2 +
     &                   4.d0*pi*rad(i)*(momen(i)*vel(i)+p(i)))
   40 continue

      phi(1)=2.d0/3.d0*pi*rad(1)**2*(tauld(1)+dens(1))+
     &                 pi*rad(1)**2*(momen(1)*vel(1)+p(1))

      call avint(n,rad,yy,rmin,rmax,phi)

      scale = 1.d0/x(n)/dexp(phi(n))
      alpha1(1) = scale*dexp(phi(1))
      do 50 i=1,n
        alpha1(i) = scale*dexp(phi(i))
   50 continue

c     alpha coefficient of the metric is interpolated to interfaces ****
c     with parabolic precision *****************************************
      do 53 i=2,n
        if (i.eq.n) goto 65
        x1 = rad(i-1)
        x2 = rad(i)
        x3 = rad(i+1)
        term1 = alpha1(i-1)/((x1-x2)*(x1-x3))
        term2 = alpha1(i)/((x2-x1)*(x2-x3))
        term3 = alpha1(i+1)/((x3-x1)*(x3-x2))
        a = term1+term2+term3
        b = -(x2+x3)*term1-(x1+x3)*term2-(x1+x2)*term3
        c = x2*x3*term1+x1*x3*term2+x1*x2*term3
        if (i.gt.2) goto 64
        ca = a
        cb = b
        cc = c
        goto 65
   64   ca = .5*(a+ca)
        cb = .5*(b+cb)
        cc = .5*(c+cc)
   65   alpham(i-1) = ca*radm(i-1)**2 + cb*radm(i-1) + cc
        ca = a
        cb = b
        cc = c
   53 continue
      alpham(n)=alpha1(n)

      return
      end

 
c     ******************************************************************
       subroutine avint(n,x,y,xlo,xup,int)
c     ******************************************************************
c     this subroutine is adapted from the function avint listed in
c     davis and rabinowitz (methods of numerical integration;
c     academic press, 1984; p. 483), and computes an approximation
c     to the integral of y(x) in the interval (xlo,xup). y(x) is
c     fitted in each cell by a parabola.
 
      implicit        none
      include 'size.inc'
      
      integer         n
      doubleprecision x(-2:nmax),y(-2:nmax),int(-2:nmax)
      doubleprecision xlo,xup
 
      integer         jm
      doubleprecision syl,x1,x2,x3,term1,term2,term3
      doubleprecision a,b,c,ca,cb,cc
 
      syl = x(1)
 
      do 3 jm=2,n-1
        x1 = x(jm-1)
        x2 = x(jm)
        x3 = x(jm+1)
        term1 = y(jm-1)/((x1-x2)*(x1-x3))
        term2 = y(jm)/((x2-x1)*(x2-x3))
        term3 = y(jm+1)/((x3-x1)*(x3-x2))
        a = term1+term2+term3
        b = -(x2+x3)*term1-(x1+x3)*term2-(x1+x2)*term3
        c = x2*x3*term1+x1*x3*term2+x1*x2*term3
        if (jm.gt.2) goto 14
        ca = a
        cb = b
        cc = c
        goto 15
   14   ca = .5*(a+ca)
        cb = .5*(b+cb)
        cc = .5*(c+cc)
   15   int(jm) = int(jm-1) + ca*(x2**3-syl**3)/3.+
     1            cb*.5*(x2**2-syl**2) + cc*(x2-syl)
        ca = a
        cb = b
        cc = c
        syl = x2
    3 continue
 
      int(n) = int(n-1)+ ca*(xup**3-syl**3)/3. +
     1         cb*.5*(xup**2-syl**2) + cc*(xup-syl)
 
      return
      end
 
 

