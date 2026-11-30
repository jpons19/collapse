      iMPLICIT NONE                                                     
      INTEGER NMAX,kk,kk1,kk2
      PARAMETER (NMAX=200)                                              
      INTEGER I,II,J,k                                                      
      INTEGER N, ITER(100)
      real*8 T(nmax,100)
      real*8 RAD(NMAX),MB(NMAX,100),MG(NMAX,100),ALPHA(NMAX,100)
      real*8 DENS(NMAX,100),MOMEN(NMAX),TAULD(NMAX,100)
      real*8 P(NMAX,100),RHO(NMAX,100),ye(nmax,100),
     &       ENIE(NMAX,100),VEL(NMAX,100),t_old(nmax,100),
     &       CS(NMAX,100),G(NMAX,100),z

      real*8 rrs(nmax,100),rxp(nmax,100),rxn(nmax,100),rxalfa(nmax,100),
     1  rxh(nmax,100),rra(nmax,100),rrx(nmax,100),rmun(nmax,100),
     1  rmup(nmax,100),rmua(nmax,100),rmue(nmax,100),rdpdn(nmax,100),
     1  rdpdt(nmax,100),rdudn(nmax,100),rdudt(nmax,100),ynu(nmax,100)

      character*50 filename
      
      kk1=1    
      write(*,*) ' Fitxer de dades ? ? ?  '    
      read(*,*) filename                                                   
      OPEN (3,FILE=filename,FORM='FORMATTED',STATUS='OLD')            
      
      DO J=1,100
      read (3,*,end=20) N,ITER(kk1),T(1,kk1)
      DO 70 I=1,N       
        read (3,*) rad(i),mg(i,kk1),alpha(i,kk1),mb(i,kk1)
        read (3,*) dens(i,kk1), momen(i), tauld(i,kk1)
        read (3,*) p(i,kk1),rho(i,kk1), enie(i,kk1), vel(i,kk1),
     &       cs(i,kk1),ye(i,kk1),t_old(i,kk1),g(i,kk1),ynu(i,kk1)

        read(3,*)rrs(i,kk1),rxp(i,kk1),rxn(i,kk1),rxalfa(i,kk1),
     &   rxh(i,kk1),rra(i,kk1),rrx(i,kk1),rmun(i,kk1),
     &   rmup(i,kk1),rmua(i,kk1),rmue(i,kk1),
     &   rdpdn(i,kk1),rdpdt(i,kk1),rdudn(i,kk1),rdudt(i,kk1)
        t(i,kk1)=t(1,kk1)
70    CONTINUE

      write(*,*)'hola',kk1,iter(kk1) 
      kk1=kk1+1

      end do

20    continue

      close(3)


      open(4,file='rad.d',form='formatted')
 
      do i=1,N
      write(4,*) (rad(i))
      end do
      
      close(4)
      
      open(4,file='temps.d',form='formatted')
      
      do i=1,kk1-1
         write(4,*) (t(1,i)/299.79245d+0/1000.)
      end do
      
      close(4)  
     

      open(4,file='tm.d',form='formatted')
      
      do k=1,kk1-1
      do i=1,N
      write(4,*) (t(i,k)/299.79245d+0/1000.)
      end do 
      end do
      
      close(4)  

      open(4,file='m.d',form='formatted')
      
      write(*,*)(kk1-1)
      do k=1,kk1-1
      do i=1,N 
      write(4,*)(mg(i,k)/1.4766d0) 
      end do
      end do
      
      close(4)  
      
      open(4,file='mn.d',form='formatted')
      
      write(*,*)(kk1-1)
      do k=1,kk1-1   
      do i=1,N 
      write(4,*)(mb(i,k)/1.4766d0) 
      end do
      end do
      
      close(4)  


       open(4,file='vel.d',form='formatted')
      
       do k=1,kk1-1
       do i=1,N
       write(4,*)(vel(i,k))
       end do
       end do

       close(4)

       close(4)
       open(4,file='cs.d',form='formatted')
      
       do k=1,kk1-1
       do i=1,N
       write(4,*)(cs(i,k))
       end do
       end do
       close(4)


       open(4,file='rho.d',form='formatted')
      
       do k=1,kk1-1
       do i=1,N
c       write(4,*)(dlog10((rho(i,k)*2.997924581d0**4/1.d3/((939.5731d0+
c     1          938.2796d0)/2.d0)/6.673d-8/1.602d0)+1.d-20))
c       write(4,*)rho(i,k)
       write(4,*) dlog10((rho(i,k)*2.997924581d0**2/6.673d-4))+14.d0
       end do
       end do

       close(4)

       open(4,file='eps.d',form='formatted')
      
       do k=1,kk1-1
       do i=1,N
       write(4,*)(enie(i,k))
       end do
       end do

       close(4)

       open(4,file='ye.d',form='formatted')
      
       do k=1,kk1-1
       do i=1,N
       write(4,*)(ye(i,k))
       end do
       end do

       close(4)       
       
       open(4,file='yn.d',form='formatted')
      
       do k=1,kk1-1
       do i=1,N
       write(4,*)(ynu(i,k))
       end do
       end do

       close(4)       
       

       open(4,file='told.d',form='formatted')
      
       do k=1,kk1-1
       do i=1,N
       write(4,*)(t_old(i,k))
       end do
       end do

       close(4)


       write(*,*)g(1,1)
       open(4,file='g.d',form='formatted')
      
       do k=1,kk1-1
       do i=1,N
       write(4,*)(g(i,k))
       end do
       end do

       close(4)

       open(4,file='p.d',form='formatted')
      
       do k=1,kk1-1
       do i=1,N
       write(4,*)(p(i,k))
       end do
       end do

       close(4)

       open(4,file='s.d',form='formatted')
      
       do k=1,kk1-1
       do i=1,N
       write(4,*)(rrs(i,k))
       end do
       end do

       close(4)

       open(4,file='xp.d',form='formatted')
      
       do k=1,kk1-1
       do i=1,N
       write(4,*)(rxp(i,k))
       end do
       end do

       close(4)

       open(4,file='xn.d',form='formatted')
      
       do k=1,kk1-1
       do i=1,N
       write(4,*)(rxn(i,k))
       end do
       end do

       close(4)

       open(4,file='xalfa.d',form='formatted')
      
       do k=1,kk1-1
       do i=1,N
       write(4,*)(rxalfa(i,k))
       end do
       end do

       close(4)

       open(4,file='xh.d',form='formatted')
      
       do k=1,kk1-1
       do i=1,N
       write(4,*)(rxh(i,k))
       end do
       end do

       close(4)

       open(4,file='a.d',form='formatted')
      
       do k=1,kk1-1
       do i=1,N
       write(4,*)(rra(i,k))
       end do
       end do

       close(4)

       open(4,file='z.d',form='formatted')
      
       do k=1,kk1-1
       do i=1,N
       z=rrx(i,k)*rra(i,k)
       write(4,*)(z)
       end do
       end do

       close(4)

       open(4,file='mun.d',form='formatted')
      
       do k=1,kk1-1
       do i=1,N
       write(4,*)(rmun(i,k))
       end do
       end do

       close(4)

       open(4,file='mup.d',form='formatted')
      
       do k=1,kk1-1
       do i=1,N
       write(4,*)(rmup(i,k))
       end do
       end do

       close(4)

       open(4,file='mua.d',form='formatted')
      
       do k=1,kk1-1
       do i=1,N
       write(4,*)(rmua(i,k))
       end do
       end do

       close(4)

       open(4,file='mue.d',form='formatted')
      
       do k=1,kk1-1
       do i=1,N
       write(4,*)(rmue(i,k))
       end do
       end do

       close(4)

       open(4,file='dpdn.d',form='formatted')
      
       do k=1,kk1-1
       do i=1,N
       write(4,*)(rdpdn(i,k))
       end do
       end do

       close(4)

       open(4,file='dpdt.d',form='formatted')
      
       do k=1,kk1-1
       do i=1,N
       write(4,*)(rdpdt(i,k))
       end do
       end do

       close(4)

       open(4,file='dudn.d',form='formatted')
      
       do k=1,kk1-1
       do i=1,N
       write(4,*)(rdudn(i,k))
       end do
       end do

       close(4)

       open(4,file='dudt.d',form='formatted')
      
       do k=1,kk1-1
       do i=1,N
       write(4,*)(rdudt(i,k))
       end do
       end do

       close(4)
      STOP
      END

