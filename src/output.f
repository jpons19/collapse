c     ******************************************************************
      subroutine writer(t,n,iter)
c     ******************************************************************
 
      implicit none
      
      include 'size.inc'
      include 'neutrino.inc'
      include 'grid.inc'
      include 'eos.inc'
      
      integer i,j,k
      character*50 pfile,nufile,filename,nufilename
 
      integer n, iter
      real*8 t,sum,sumeq
 
      real*8 dens(-2:nmax),mom(-2:nmax),tau(-2:nmax),rye(-2:nmax)
      common /u/      dens,mom,tau,rye
 
      real*8 p(-2:nmax),rho(-2:nmax),enie(-2:nmax),vel(-2:nmax),
     1                cs(-2:nmax),g(-2:nmax),cye(-2:nmax),ynu(-2:nmax)
      common /v/      p,rho,enie,vel,cs,g,cye,ynu

      real*8 bryd(-2:nmax),detadu(-2:nmax),detady(-2:nmax)
      common/myvareos/bryd,detadu,detady
      real*8 ynueq(-2:nmax)
C
      
      write (*,10) iter,t/300.,rho(1)*1.35e18
   10 format('iter= ',i6,' ; t=',g10.5,' msc;  rho_c= ',g10.5,' g/cc')
     
      do j=1,n
      sum = 0.d0
      sumeq=0.d0
      do k=1,d2
         sum = sum + v1(j,k)*(yi(k+1)-yi(k))
         sumeq = sumeq + v1eq(j,k)*(yi(k+1)-yi(k))
      enddo
         ynu(j) = sum/ww(j)/x1(j)/bryd(j)/1.516d8
         ynueq(j) = sumeq/ww(j)/x1(j)/bryd(j)/1.516d8
      enddo

      filename=pfile(iter)
      nufilename=nufile(iter)
       
      open (3,form='formatted',file='q.dat',access='append')
      open (44,file=filename)
cc      open (45,file='ynueq.d',access='append')
cc      open (46,form='unformatted',file='neutrino.dat')
cc      open (47,file=nufilename)

      write (3,*) n,iter,t
      write (44,*) n,iter,t

      do i=1,n
        write (3,*) rad(i),m(i),alpha1(i),mb(i)
        write (3,*) dens(i), mom(i), tau(i)
        write (3,*) p(i),rho(i), enie(i), vel(i), cs(i),
     &              cye(i),tmatt(i),g(i),ynu(i)
        write (3,*) rrs(i),rxp(i),rxn(i),rxalfa(i),rxh(i),rra(i),rrx(i),
     &              rmun(i),rmup(i),rmua(i),rmue(i),
     &              rdpdn(i),rdpdt(i),rdudn(i),rdudt(i)
     
        write(44,300) rad(i),radm(i),m(i)
        write(44,300) rho(i),enie(i),p(i),vel(i),cye(i)
      enddo

cc      do i=1,181
cc        write(45,*) ynueq(i)
cc        write(46) (v1(i,k),k=1,d2)
cc      enddo
      
cc      write(47,*) ((u1(i,k),k=1,d2),i=1,181)
cc      write(47,*) ((u1eq(i,k),k=1,d2),i=1,181)
 
      close(3)
      close(44)
cc      close(45)
cc      close(46)
cc      close(47)

  300 format(5d16.8)   
      
      CALL SAVEEOS(iter)
 
      return
      end


