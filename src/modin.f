c     ******************************************************************
      subroutine modin(n,iter,t1,first,last,every)
c     ******************************************************************

      implicit none

      include 'size.inc'
      include 'grid.inc'

      integer         first,last,every,itfase
      integer         n, iter, i
      real*8 t1
 
      real*8 dens(-2:nmax),mom(-2:nmax),tau(-2:nmax),rye(-2:nmax)
      common /u/ dens,mom,tau,rye
 
      real*8 p(-2:nmax),rho(-2:nmax),eps(-2:nmax),vel(-2:nmax),
     1       cs(-2:nmax),g(-2:nmax),cye(-2:nmax),ynu(-2:nmax)
      common /v/p,rho,eps,vel,cs,g,cye,ynu
 
      character*50 pfile,filename
      
c     reading initial and last iterations ******************************
c     adapted from nostrum *********************************************

   30 write (*,*) 'enter first iteration:'
      read(*,*) first
      
      if (first.lt.0.or.first.ge.1000000)then
        write (*,*) 'iteration must be between 0 and 1e6. reenter:'
        goto 30
      end if
 
   40 write (*,*) 'enter last iteration:'
      read(*,*) last

      if (last.lt.first.or.last.ge.1000000) then
        write (*,*)'iteration must be between',first,'and 1e6. reenter:'
        goto 40
      end if
 
   50 write (*,*)'write every?'
      read (*,*) every

      if (every.gt.(last-first)) then
        write (*,*) 'iteration must be less than', last-first
        goto 50
      end if

      if (mod(last-first,every).ne.0) then
        write (*,*) '(l-f)/e must be integer. reenter:'
        goto 50
      end if
 
c      first iteration ******************************************
 
      filename = pfile(first)
      
      open (20,file=filename,status='old',err=905)
      read (20,*,err=906) n,iter,t1

      do i=1,n
        read(20,*) rad(i),radm(i),m(i)
        read(20,*) rho(i),eps(i),p(i),vel(i),cye(i)
c        cye(i)=cye(i)/1.1
c        rho(i)=rho(i)*1.2
c        vel(i)=0.d0
      enddo

      close(20)

      radm(0)=0.d0
      radm(-1)=-radm(1)
      radm(-2)=-radm(2)
      rad(0)=-rad(1)
      rad(-1)=-rad(2)
      rad(n+1)=rad(n)*(rad(n)/rad(n-1))
      radm(n+1)=radm(n)*(radm(n)/radm(n-1))
      rad(n+2)=rad(n+1)*(rad(n)/rad(n-1))
      radm(n+2)=radm(n+1)*(radm(n)/radm(n-1))

      do i=1,n
         ww(i)  = 1.d0/dsqrt(1.d0-vel(i)*vel(i))
         x1(i) = 1.d0/dsqrt(1.d0-2.d0*m(i)/rad(i))
         dens(i) = rho(i)*ww(i)*x1(i)
         mom(i)  = (rho(i)*(1.d0+eps(i))+p(i))*ww(i)*ww(i)*vel(i)
         tau(i)  = (rho(i)*(1.d0+eps(i))+p(i))*ww(i)*ww(i)-p(i)-dens(i) 
         rye(i)  = dens(i)*cye(i)
      enddo
 
      write (*,*)'Initial Model LOADED ' 
      
      return

  905 write (*,*) 'error: file ', filename, ' not found'
      stop
  906 write (*,*) 'error: unable to read file ',filename
      stop

      end
 

c     ******************************************************************
      character*(*) function pfile(iter)
c     ******************************************************************
c     adapted from nostrum
 
      implicit        none
      integer         iter
      character*5     aux
      integer         acum,power,tenp,it

      acum=0

      do 10 power=4,0,-1
          tenp=10**power
          it=iter/tenp-acum
          acum=(acum+it)*10
          aux(5-power:5-power)=char(48+it)
   10 continue

      pfile='sn'//aux

      return
      end
 
 
