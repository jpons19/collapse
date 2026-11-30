      program init
c     this program generates an initial model for collapse corresponding
c     to a stable white dwarf.

c     the program reads the file ssdata that contains about 200
c     points with the structure of the wd (obtained with the eos of
c     salpeter & zapolski) and generates the file p000000
c     suitable to be the initial model for collapse.

      implicit none

      integer i,j,nmax
      parameter (nmax=5000)
      doubleprecision kg
      parameter (kg=8.*3.14159265358979)

      integer n,ns
      integer  iter
      doubleprecision time
      doubleprecision rad(5000),radn(nmax),radm(nmax)
      doubleprecision cye(nmax),oye(nmax)
      doubleprecision dens(nmax),momen(nmax),tauld(nmax),p(nmax),
     &         rho(nmax),enie(nmax),vel(nmax),mass(nmax)

      double precision x1(10),y1(10),yp1,ypn,y2(10)

      double precision b1(200),c1(nmax),d1(nmax),derd,sderd

      integer index,nex,nvars
      doubleprecision drmin,twom,scale
      integer nn,nn1
      doubleprecision orad(nmax),orho(nmax),oenie(nmax),op(nmax),
     &         omass(nmax),ovel(nmax)
      double precision qq,fq,dfdq,qi

      real*8 utot,xg,cs,ye
      integer itfase

c     ******************************************************************
c     length unit in meters

c     ***********************************************************************
c     structure of the file ssdata.dat: rad,rho,u,p,mass
c     units: geometrized; length unit: km.
      open(50,file='ye.dat',status='old')
      open(51,file='velocity.dat',status='old')
      open(52,file='utot.dat',status='old')
      open(53,file='radius.dat',status='old')
      open(54,file='density.dat',status='old')
      open(55,file='mass.dat',status='old')
      open(56,file='pressure.dat',status='old')

      i=1

      read(50,*)oye(i)
      read(51,*)ovel(i)
      read(52,*)oenie(i)
      read(53,*)orad(i)
      read(54,*)orho(i)
      read(55,*)omass(i)
      read(56,*)op(i)

      i=2

      write (*,*) 'enter drmin (drmin = 0 ==> geometric grid) : '
      read (*,*) drmin

      if (drmin.ne.0.) then

1     continue

      read(50,*,end=100)oye(i)
      read(51,*)ovel(i)
      read(52,*)oenie(i)
      read(53,*)orad(i)
      read(54,*)orho(i)
      read(56,*)op(i)


          if (rad(i)-rad(i-1).lt.drmin) goto 1
          write (*,*) rad(i)
          i=i+1
          goto 1

c     eof encountered :
100   continue

      close(50)
      close(51)
      close(52)
      close(53)
      close(54)

      ns=i-1
      write (*,*) 'points from center to surface : ns = ',ns

      else

      write(*,*) 'enter ns :'
      read (*,*) nn
      nn1=2*nn
105   continue



      read(50,*,end=200)oye(i)
      read(51,*)ovel(i)
c      ovel(i)=0.d0
      read(52,*)oenie(i)
      read(53,*)orad(i)
      read(54,*)orho(i)
      read(55,*)omass(i)


      i=i+1
      goto 105
200   continue


      close(50)
      close(51)
      close(52)
      close(53)
      close(54)
      close(55)

      ns = i-1

       do i=1,ns
       orad(i)=orad(i)/1.d5
       end do


      qi=1.10341232372927d0
c      qi=1.000910151232372927d0
c      rad(2)=(orad(ns)-30.25d0)*(qi-1.d0)/(qi**nn1-qi)
       rad(2)=0.5d0
       do i=1,31
       radn(i)=0.5d0+(i-1)*1.d0
       radm(i)=1.d0+(i-1)*1.d0
       end do

c       radm(61)=30.25


c      write(*,*) 'enter rad(2) (in km.) :'
c      read (*,*) rad(2)

c     calculating q (the ratio of the geometric series)
c      qi = 1.5
202   continue
      fq = (orad(44)-30.5d0)*(1.-qi)+rad(2)*(qi**(nn1)-1.)
      dfdq = -(orad(44)-30.5d0)+(nn1)*rad(2)*qi**(nn1-1.)
      qq = qi-fq/dfdq
      if (abs(1.d0-qq/qi).gt.1.d-13) then
          qi = qq
          goto 202
      end if
c      radm(1)=rad(2)
c      write(*,*) rad(1)

      radn(32)=31.d0+0.5d0*qq
      radm(32)=radn(32)+0.5d0*qq**2

      do i=2,nn
      radn(i+31)=radm(i+31-1)+0.5*qq**(2*i-1)
      radm(i+31)=radn(i+31)+0.5*qq**(2*i)
      end do



      do i=1,nn+31
      write(*,*)i,radn(i)
      end do


C_--------------------------------------------------------------------

      cye(nn+31)=oye(44)
      vel(nn+31)=ovel(44)
      enie(nn+31)=oenie(44)
      rad(nn+31)=orad(44)
      rho(nn+31)=orho(44)
      mass(nn+31)=omass(44)

C_--------------------------------------------------------------------
c     interpolacion
C_--------------------------------------------------------------------

 
      call spline(44,orad,oye,B1,C1,D1)

      b1(1)=(oye(2)-oye(1))/(orad(2)-orad(1))
      b1(33)=(oye(34)-oye(33))/(orad(34)-orad(33))
      b1(34)=(oye(35)-oye(34))/(orad(35)-orad(34))
      b1(35)=(oye(36)-oye(35))/(orad(36)-orad(35))

      c1(1)=0.d0
      c1(33)=0.d0
      c1(34)=0.d0
      c1(35)=0.d0

      d1(1)=0.d0
      d1(33)=0.d0
      d1(34)=0.d0
      d1(35)=0.d0

      do i=1,nn+30
      call seval(44,radn(i),orad,oye,b1,c1,d1,cye(i),derd,sderd)
      end do


C_--------------------------------------------------------------------
C_--------------------------------------------------------------------

 
      call spline(44,orad,omass,B1,C1,D1)

      b1(1)=(omass(2)-omass(1))/(orad(2)-orad(1))
      b1(33)=(omass(34)-omass(33))/(orad(34)-orad(33))
      b1(34)=(omass(35)-omass(34))/(orad(35)-orad(34))
      b1(35)=(omass(36)-omass(35))/(orad(36)-orad(35))

      c1(1)=0.d0
      c1(33)=0.d0
      c1(34)=0.d0
      c1(35)=0.d0

      d1(1)=0.d0
      d1(33)=0.d0
      d1(34)=0.d0
      d1(35)=0.d0

      do i=1,nn+30
      call seval(44,radn(i),orad,omass,b1,c1,d1,mass(i),derd,sderd)
      end do

C_--------------------------------------------------------------------
C_--------------------------------------------------------------------
      call spline(44,orad,ovel,B1,C1,D1)


      b1(1)=(ovel(1)-0.d0)/(orad(1)-0.d0)
      b1(33)=(ovel(34)-ovel(33))/(orad(34)-orad(33))
      b1(34)=(ovel(35)-ovel(34))/(orad(35)-orad(34))
      b1(35)=(ovel(36)-ovel(35))/(orad(36)-orad(35))

      c1(1)=0.d0
      c1(33)=0.d0
      c1(34)=0.d0
      c1(35)=0.d0

      d1(1)=0.d0
      d1(33)=0.d0
      d1(34)=0.d0
      d1(35)=0.d0


      do i=1,nn+30
      call seval(44,radn(i),orad,ovel,b1,c1,d1,vel(i),derd,sderd)
      end do
 

C_--------------------------------------------------------------------
C_--------------------------------------------------------------------
      call spline(44,orad,oenie,B1,C1,D1)

c      b1(1)=(oenie(2)-oenie(1))/(orad(2)-orad(1))
      b1(33)=(oenie(34)-oenie(33))/(orad(34)-orad(33))
      b1(34)=(oenie(35)-oenie(34))/(orad(35)-orad(34))
      b1(35)=(oenie(36)-oenie(35))/(orad(36)-orad(35))

c      c1(1)=0.d0
      c1(33)=0.d0
      c1(34)=0.d0
      c1(35)=0.d0

c      d1(1)=0.d0
      d1(33)=0.d0
      d1(34)=0.d0
      d1(35)=0.d0


      do i=1,nn+30
      call seval(44,radn(i),orad,oenie,b1,c1,d1,enie(i),derd,sderd)
      end do
 
C_--------------------------------------------------------------------
C_--------------------------------------------------------------------
         
         
      call spline(44,orad,orho,B1,C1,D1)


c      b1(1)=(orho(2)-orho(1))/(orad(2)-orad(1))
      b1(33)=(orho(34)-orho(33))/(orad(34)-orad(33))
      b1(34)=(orho(35)-orho(34))/(orad(35)-orad(34))
      b1(35)=(orho(36)-orho(35))/(orad(36)-orad(35))

c      c1(1)=0.d0
      c1(33)=0.d0
      c1(34)=0.d0
      c1(35)=0.d0

c      d1(1)=0.d0
      d1(33)=0.d0
      d1(34)=0.d0
      d1(35)=0.d0


      do i=1,nn+30
      call seval(44,radn(i),orad,orho,b1,c1,d1,rho(i),derd,sderd)
      end do

C_--------------------------------------------------------------------
C_--------------------------------------------------------------------
        
      do i=1,nn+30
        p(i)=1.d-4*rho(i)
      enddo


C_--------------------------------------------------------------------
C_--------------------------------------------------------------------

46      ns = nn+31

      end if

C_--------------------------------------------------------------------
C_--------------------------------------------------------------------

c     adding schwarzschild exterior
      write (*,*) 'computing exterior...'
      write (*,*) 'enter number of exterior points:'
      read (*,*) nex
      n = ns+nex
      twom = 2.d0*mass(ns)
      do 250 i=ns+1,n
         radn(i) = radn(i-1) + (radn(i-1)-radn(i-2))*qq
         radm(i) = radm(i-1) + (radm(i-1)-radm(i-2))*qq
         rho(i)=0.d0
         enie(i)=0.d0
         dens(i)=0.d0
         vel(i)=0.d0
         mass(i)=mass(i-1)
250   continue


c     writing file
c      write (*,*) 'writing p000000...'
      open (1, file='sn00000.dat',form='formatted')

      iter=0
      time=0.d0
      write(1,*)ns,iter,time
      do 300 i=1,n
         dens(i)=rho(i)/1.d14*1.85d-4/2.7d0
         rho(i)=dens(i)
         vel(i)=-vel(i)/2.9979245d10
c	 vel(i)=0.d0
         momen(i)=vel(i)*rho(i)
         enie(i)=enie(i)/((939.5731d0+938.2796d0)/2.d0)
         tauld(i)=rho(i)*enie(i)+rho(i)*vel(i)**2/2.d0
         p(i) = 1.d-4*rho(i) !*8.256d-40

         write (1,997) radn(i),radm(i),max(0.d0,mass(i))
         write (1,999) rho(i), enie(i), p(i), vel(i), cye(i)
300   continue
997   format(4(1d13.6,1x))
998   format(4(1d13.6,1x))
999   format(6(1d13.6,1x))
899   format(2(1d13.6,1x))
c      close(1)



      open(60,file='nye.dat')
      open(61,file='nvelocity.dat')
      open(62,file='nutot.dat')
      open(63,file='nradius.dat')
      open(64,file='ndensity.dat')

      do i=1,n
      write(60,*)cye(i)
      write(61,*)vel(i)
      write(62,*)enie(i)
      write(63,*)radn(i)
      write(64,*)rho(i)
      end do


      close(60)
      close(61)
      close(62)
      close(63)
      close(64)

c     done
      write (*,*) 'bye boy'
      end
      
      
      
       
      subroutine spline(n,x,y,b,c,d)
      implicit none
      integer n
      double precision x(n),y(n),b(n),c(n),d(n)
c
c   calcula los coeficientes b,c,d para una interpolacion cubica
c     s(x) = y(i) + b(i)*(x-x(i)) + c(i)*(x-x(i))**2 + d(i)*(x-x(i))**3
c   para x entre x(i) y x(i+1)
c
      integer nm1,ib,i
      double precision t
c      print*,'calculo de splines   '
 
      nm1=n-1
      if (n.lt.2) return
      if (n.lt.3) go to 50
 
      d(1)=x(2)-x(1)
      c(2)=(y(2)-y(1))/d(1)
      do 10 i=2,nm1
         d(i)=x(i+1)-x(i)
         b(i)=2.*(d(i-1)+d(i))
         c(i+1)=(y(i+1)-y(i))/d(i)
         c(i)=c(i+1)-c(i)
   10 continue
 
      b(1)=-d(1)
      b(n)=-d(n-1)
      c(1)=0.
      c(n)=0.
      if (n.eq.3) goto 15
      c(1)=c(3)/(x(4)-x(2)) - c(2)/(x(3)-x(1))
      c(n)= c(n-1)/(x(n)-x(n-2)) - c(n-2)/(x(n-1)-x(n-3))
      c(1)=c(1)*d(1)**2/(x(4)-x(1))
      c(n)=-c(n)*d(n-1)**2/(x(n)-x(n-3))
 
   15 do 20 i=2,n
         t=d(i-1)/b(i-1)
         b(i)=b(i)-t*d(i-1)
         c(i)=c(i)-t*c(i-1)
   20 continue
 
      c(n)=c(n)/b(n)
      do 30 ib=1,nm1
         i=n-ib
         c(i)=(c(i)-d(i)*c(i+1))/b(i)
   30 continue
 
      b(n)=(y(n)-y(nm1))/d(nm1) + d(nm1)*(c(nm1)+2.*c(n))
      do 40 i=1,nm1
         b(i)=(y(i+1)-y(i))/d(i) -d(i)*(c(i+1)+2.*c(i))
         d(i)=(c(i+1)-c(i))/d(i)
         c(i)=3.*c(i)
   40 continue
      c(n)=3.*c(n)
      d(n)=d(n-1)
      return
 
   50 b(1)=(y(2)-y(1))/(x(2)-x(1))
      c(1)=0.
      d(1)=0.
      b(2)=b(1)
      c(2)=0.
      d(2)=0.
      return
      end
 
 
 
 
      subroutine seval(n,u,x,y,b,c,d,sval,spder,ssder)
      implicit none
      integer n
      double precision u,x(n),y(n),b(n),c(n),d(n),sval,spder,ssder
      integer i,j,k
      double precision dx,w,h,coef1,coef2
      data i/1/
      if (i.ge.n) i=1
      if (u.lt.x(i)) goto 10
      if (u.lt.x(i+1)) goto 30
 
*************  binary search  ************
   10 i=1
      j=n+1
   20 k=(i+j)/2
      if (u.lt.x(k)) j=k
      if (u.ge.x(k)) i=k
      if (j.gt.i+1) goto 20
 
************* evaluate spline and derivative **************
   30 dx=u-x(i)
      h=x(i+1)-x(i)
      w=dx/h
      coef1=w**2-1./3.
      coef2=(1.-w)**2-1./3.
      sval=y(i)+dx*(b(i)+dx*(c(i)+dx*d(i)))
      spder=(y(i+1)-y(i))/h+h*(c(i+1)*coef1-c(i)*coef2)
      ssder=2.*w*c(i+1)+2.*(1.-w)*c(i)
c      stder=2.*(c(i+1)-c(i))/h
      return
      end

      SUBROUTINE spline1(x,y,n,yp1,ypn,y2)
      INTEGER n,NMAX
      double precision yp1,ypn,x(500),y(500),y2(500)
      PARAMETER (NMAX=500)
      INTEGER i,k
      double precision p,qn,sig,un,u(NMAX)
      if (yp1.gt..99d30) then
        y2(1)=0.d0
        u(1)=0.d0
      else
        y2(1)=-0.5d0
        u(1)=(3.d0/(x(2)-x(1)))*((y(2)-y(1))/(x(2)-x(1))-yp1)
      endif
      do 11 i=2,n-1
        sig=(x(i)-x(i-1))/(x(i+1)-x(i-1))
        p=sig*y2(i-1)+2.d0
        y2(i)=(sig-1.d0)/p
        u(i)=(6.d0*((y(i+1)-y(i))/(x(i+
     *1)-x(i))-(y(i)-y(i-1))/(x(i)-x(i-1)))/(x(i+1)-x(i-1))-sig*
     *u(i-1))/p
11    continue
      if (ypn.gt..99d30) then
        qn=0.d0
        un=0.d0
      else
        qn=0.5d0
        un=(3.d0/(x(n)-x(n-1)))*(ypn-(y(n)-y(n-1))/(x(n)-x(n-1)))
      endif
      y2(n)=(un-qn*u(n-1))/(qn*y2(n-1)+1.d0)
      do 12 k=n-1,1,-1
        y2(k)=y2(k)*y2(k+1)+u(k)
12    continue
      return
      END
      SUBROUTINE splint(xa,ya,y2a,n,x,y)
      INTEGER n
      double precision x,y,xa(500),y2a(500),ya(500)
      INTEGER k,khi,klo
      double precision a,b,h
      klo=1
      khi=n
1     if (khi-klo.gt.1) then
        k=(khi+klo)/2.d0
        if(xa(k).gt.x)then
          khi=k
        else
          klo=k
        endif
      goto 1
      endif
      h=xa(khi)-xa(klo)
      if (h.eq.0.d0) pause 'bad xa input in splint'
      a=(xa(khi)-x)/h
      b=(x-xa(klo))/h
      y=a*ya(klo)+b*ya(khi)+((a**3-a)*y2a(klo)+(b**3-b)*y2a(khi))*(h**
     *2)/6.d0
      return
      END
