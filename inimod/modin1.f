c
        program prueba
          
        implicit none

        integer sf,i1,j1,k1

        double precision einic,pinic,deltp,tconv

        character*20 nom

        include 'eos_m4c.inc'

        double precision t_old,dens(200),dato

        integer nmax
        parameter(nmax=200)

        character*10 limnuc(nmax)

        double precision mass(nmax),zmass(nmax),radius(nmax),
     &                   density(nmax),temp(nmax),energy(nmax),
     &                   sdot(nmax),snuc(nmax),sburn(nmax),
     &                  abar(nmax),
     &                   lumin(nmax),velocity(nmax),entropy(nmax),
     &                   mixtime(nmax),eta(nmax),pressure(nmax),
     &                   stress(nmax),opacity(nmax),yed(nmax)
       double precision yeburn(nmax),dtburn(nmax),
     &                  nt1(nmax),h1(nmax),pn1(nmax),he3(nmax),
     &                  he4(nmax),c12(nmax),n14(nmax),o16(nmax),
     &                  ne20(nmax),mg24(nmax),si28(nmax),s32(nmax),
     &                  ar36(nmax),ca40(nmax),ti44(nmax),
     &                  cr48(nmax),fe52(nmax),fe54(nmax),ni56(nmax),
     &                  unomtot(nmax),zone,ener,eps,dp,dm,dr

        call loadmx()

         open(14,file='woosley15.da',status='old')
         open(15,file='vel15.da',status='old')
c         open(16,file='prov.dat',status='new')
c       datos de entrada


         do i=1,44

         read(14,311)mass(i),radius(i),temp(i),
     &               density(i),pressure(i),yed(i)
         read(15,*) velocity(i)
c         velocity(i) = 0.d0
 
          write(*,*)mass(i)

  
c         abar(k1)=abar(k1)*10.d0

         end do

311      format(6(e10.4,2x))       
312      format(e10.4)       


         open(17,file='mass.dat')

         do i=1,44
         write(17,*)mass(i)
         end do
 
         close(17)
        
         open(17,file='ye.dat')
 
c        do i=1,145
c        yed(i)=0.43d0
c        end do

         do i=1,44
         write(17,*)yed(i)
         end do
          
         close(17)
         
         open(17,file='radius.dat')
 
         do i=1,44
         write(17,*)radius(i)
         end do
          
         close(17)
         
         open(17,file='density.dat')
 
         do i=1,44
         write(17,*)density(i)
         end do
 
         close(17)
         
         
         open(17,file='temp.dat')
         
         do i=1,44
         write(17,*)temp(i)
         end do
         
         close(17)
         
        
         open(17,file='velocity.dat')
         
         do i=1,44
         write(17,*)velocity(i)
         end do
         
         close(17)
        
         
         open(17,file='pressure.dat')
         
         do i=1,44
         write(17,*)pressure(i)
         end do
         
         close(17)
        


         open(17,file='utot.dat')
         
         open(18,file='tempn.dat')
         
         open(19,file='entn.dat')
         
         open(20,file='abarn.dat')

         open(21,file='eps.dat')

cc       open(15,file='eos.dat')

       do i=1,44
        ye=yed(i)
        forflg=0   
        inpvar(2)=   1.55d-1
        inpvar(3)=   -1.5d+1
        inpvar(4)=    -1.d+1
        t_old=         0.1d+1
        sf=            1
        xprev=         0.d+0
        p_prev=        ye*(dens(1))
        iflag=1
        pinic=pressure(i)/1.602d33
        dens(1)=density(i)/1.d14*10.d0*2.997924581d0**2/1.602d0/939.d0

        brydns    =  dens(1)
        inpvar(1) =  1.d0

 33     call inveos(inpvar,t_old,ye,brydns,iflag,eosflg,
     1                  forflg,sf,xprev,p_prev)
  
        tconv=dabs((ptot-pinic)/pinic)
        if(tconv.lt.1.d-8)then
        write(*,*)(brydns/6.0627423d-2),inpvar(1),(t_old*1.16058d0),
     1            (ptot*1.602d-1),sf,eosflg

        write(17,*) utot

        write(18,*) (t_old*1.1605d0)

        write(19,*) stot

        write(20,*) a

        eps=inpvar(1)*brydns*1.602d+0/2.997924581d0**2/density(i)
     1                *1.d13

        write(21,*)eps

        else
        
        inpvar(1) = inpvar(1) + (pinic-ptot)/dpdt
        goto 33
        
        end if
        
        end do
        
        
cc        close(15)
        
        
        stop
        end

        include 'lseos_v2.6.f'
