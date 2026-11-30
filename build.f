      implicit none
      integer  n, i, nmax, nnew,iter, jj
      parameter (nmax=6001, nnew=250)
      real*8 t1,yp1,ypn,y2(nmax),dx,alfa
      real*8 rad(nmax),radm(nmax),rho(nmax),eps(nmax),vel(nmax),
     1       m(nmax),ye(nmax),p(nmax)

      real*8 xrad(nnew),xradm(nnew),xm(nnew),xrho(nnew),
     1       xeps(nnew),xp(nnew),xvel(nnew),xye(nnew)


c      print*,'Has posat els valors correctes en r=0 ? '
c      print*,' rho, eps, p, yl '
c      read(*,*) rho(1),eps(1),p(1),ye(1)
      
      open (20,file='sn01000',status='old')

      write(*,*) 'number of points ?'
      read (*,*) n
      iter = 0
      t1 = 0.

      rad(1) = 0.d0
      m(1)   = 0.d0
      do i=1,n
        read(20,*) rad(i),radm(i),m(i)
        read(20,*) rho(i),eps(i),p(i),vel(i),ye(i)
      enddo

      PRINT*,'RADIO =',radm(n)

      close(20)
    
C
C        New initial model -- Spline interpolation
C

      jj = nnew/5
      dx = rad(n)/( jj*(1.d0+1.d0/dble(jj))**(nnew-jj) )
      print*,dx

      do i=1,jj
        xradm(i)=dble(i)*dx
        xvel(i)=0.d0
      enddo
      alfa = 1.d0+dx/xradm(jj)
      print*,alfa
      do i=jj+1,nnew
c        xrad(i)=(dble(i)-0.5d0)*dx
        xradm(i)=xradm(i-1)*alfa
        xvel(i)=0.d0
      enddo

      xrad(1)=0.5*xradm(1)
      do i=2,nnew
        xrad(i)=0.5*(xradm(i)+xradm(i-1))
      enddo

      CALL spline(rad,m,n,0.d0,0.d0,y2)
      do i=1,nnew
       CALL splint(rad,m,y2,n,xrad(i),xm(i))
      enddo

      CALL spline(rad,rho,n,0.d0,0.d0,y2)
      do i=1,nnew
       CALL splint(rad,rho,y2,n,xrad(i),xrho(i))
      enddo

      CALL spline(rad,eps,n,0.d0,0.d0,y2)
      do i=1,nnew
       CALL splint(rad,eps,y2,n,xrad(i),xeps(i))
      enddo

      CALL spline(rad,p,n,0.d0,0.d0,y2)
      do i=1,nnew
       CALL splint(rad,p,y2,n,xrad(i),xp(i))
      enddo

      CALL spline(rad,ye,n,0.d0,0.1d0,y2)
      do i=1,nnew
       CALL splint(rad,ye,y2,n,xrad(i),xye(i))
      enddo


c      open (21,file='ns00000') 
c 
c      write (21,*) nnew,nnew,iter,t1
c      do i=1,nnew
c         write(21,100) xrad(i),xradm(i),xm(i)
c         write(21,100) xrho(i),xeps(i),xp(i),xvel(i),xye(i)
c         print*,i,xrad(i),xradm(i)
c      enddo
c
c      close(21)
c  100 FORMAT (9d15.6)

CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      do i=1,nnew
         xrad(i)=1.d5*xrad(i)
      enddo

      open (25,file='pablo.ini') 
 
      write (25,'(1x,2i10)') nnew,4
      write (25,*) 
     
      do i=1,nnew
         write(25,330) xrad(i)
      enddo
      do i=1,4
         write(25,330) xrad(nnew)+i*(xrad(nnew)-xrad(nnew-1))
      enddo
      write (25,*) 

      write (25,330) 4.d0/3.d0
      write (25,*) 

      write (25,330) xp(1)*1.e-10/(xrho(1)*1.e-10)**(4.0/3.0)
      write (*,330) xp(1)/(xrho(1))**(4.0/3.0)
      write (25,*) 

      write (25,330) xm(nnew)*1.d5
      write (25,*) 

      do i=1,nnew
         write(25,330) xrho(i)*1.e-10, 0.d0, 1.d0, xeps(i), xye(i)
         write(25,330) xrho(i)*1.e-10, 0.d0, 1.d0, xeps(i), xye(i)
         write(25,330) xrho(i)*1.e-10, 0.d0, 1.d0, xeps(i), xye(i)
         write(25,330) xrho(i)*1.e-10, 0.d0, 1.d0, xeps(i), xye(i)
      enddo

      close(25)

  330 format(1x,6e30.20)
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC

      stop
      end

      SUBROUTINE splint(xa,ya,y2a,n,x,y)
      INTEGER n
      REAL*8 x,y,xa(n),y2a(n),ya(n)
      INTEGER k,khi,klo
      REAL*8 a,b,h
      klo=1
      khi=n
1     if (khi-klo.gt.1) then
        k=(khi+klo)/2
        if(xa(k).gt.x)then
          khi=k
        else
          klo=k
        endif
      goto 1
      endif
      h=xa(khi)-xa(klo)
      if (h.eq.0.) pause 'bad xa input in splint'
      a=(xa(khi)-x)/h
      b=(x-xa(klo))/h
      y=a*ya(klo)+b*ya(khi)+((a**3-a)*y2a(klo)+(b**3-b)*y2a(khi))*(h**
     *2)/6.
      return
      END


      SUBROUTINE spline(x,y,n,yp1,ypn,y2)
      INTEGER n,NMAX
      REAL*8 yp1,ypn,x(n),y(n),y2(n)
      PARAMETER (NMAX=6000)
      INTEGER i,k
      REAL*8 p,qn,sig,un,u(NMAX)
      if (yp1.gt..99e30) then
        y2(1)=0.
        u(1)=0.
      else
        y2(1)=-0.5
        u(1)=(3./(x(2)-x(1)))*((y(2)-y(1))/(x(2)-x(1))-yp1)
      endif
      do 11 i=2,n-1
        sig=(x(i)-x(i-1))/(x(i+1)-x(i-1))
        p=sig*y2(i-1)+2.
        y2(i)=(sig-1.)/p
        u(i)=(6.*((y(i+1)-y(i))/(x(i+
     *1)-x(i))-(y(i)-y(i-1))/(x(i)-x(i-1)))/(x(i+1)-x(i-1))-sig*
     *u(i-1))/p
11    continue
      if (ypn.gt..99e30) then
        qn=0.
        un=0.
      else
        qn=0.5
        un=(3./(x(n)-x(n-1)))*(ypn-(y(n)-y(n-1))/(x(n)-x(n-1)))
      endif
      y2(n)=(un-qn*u(n-1))/(qn*y2(n-1)+1.)
      do 12 k=n-1,1,-1
        y2(k)=y2(k)*y2(k+1)+u(k)
12    continue
      return
      END
 
 
 
