      Program phoenix
c     this program solves the equations of relativistic hydrodynamics
c     in spherical symmetry by using modern shock-capturing methods.
c     coordinates are chosen via radial gauge and polar slicing (sch-
c     warzschild-type coordinates).
c     barionic mass is conserved
      implicit        none

      include 'size.inc'
      include 'grid.inc'
      include 'neutrino.inc'

      integer i1,j1,jmin,jmax, i, it
      real*8 dt, dthfac, t1
      integer n,iter,meth,icaptures
      real*8 vmin,vmax
 
      real*8 dens(-2:nmax),momen(-2:nmax),tauld(-2:nmax),rye(-2:nmax)
      common /u/ dens,momen,tauld,rye
 
      real*8 p(-2:nmax),rho(-2:nmax),enie(-2:nmax),vel(-2:nmax),
     1       cs(-2:nmax),g1(-2:nmax),cye(-2:nmax),ynu(-2:nmax)
      common /v/ p,rho,enie,vel,cs,g1,cye,ynu
 
      real*8 fd(-2:nmax),fm(-2:nmax),ft(-2:nmax),fy(-2:nmax)
      real*8 sd(-2:nmax),sm(-2:nmax),st(-2:nmax),sy(-2:nmax)

      integer         first,last,every,itfase
 
      real*8 op(-2:nmax),orye(-2:nmax),orho(-2:nmax),ovel(-2:nmax)
      real*8 drh(-2:nmax)
      real*8 odens(-2:nmax),omomen(-2:nmax),otauld(-2:nmax)
      real*8 ofd(-2:nmax),ofm(-2:nmax),oft(-2:nmax),ofy(-2:nmax)
      real*8 osd(-2:nmax),osm(-2:nmax),ost(-2:nmax),osy(-2:nmax)

      real*8 rhom(-2:nmax),rhop(-2:nmax),velm(-2:nmax),velp(-2:nmax),
     1       eniem(-2:nmax),eniep(-2:nmax),pm(-2:nmax),pp(-2:nmax),
     1       gm(-2:nmax),gp(-2:nmax),csm(-2:nmax),csp(-2:nmax),
     1       yem(-2:nmax),yep(-2:nmax)
 
      real*8 fnuw(0:d1+1,0:d2+1),ofnuw(0:d1+1,0:d2+1)
     1      ,ynum(0:d1+1,0:d2+1),ynup(0:d1+1,0:d2+1)
      
      real*8 xdpdrho(-2:nmax),xdpdy(-2:nmax),xdpdu(-2:nmax)
      common /derspm / xdpdrho,xdpdy,xdpdu

c     reading initial parameters ***************************************
c     dthfac   : fraction of courant time.
c     meth     : if 0 => explicit integration in time
c                else => predictor-corrector integration with meth loops

      open(unit=54,file='vel.d')
      open(unit=55,file='ynu.d')
      open(unit=56,file='ye.d')
      open(unit=57,file='enie.d')
      open(unit=58,file='rho.d')
      close(54)
      close(55)
      close(56)
      close(57)
      close(58)
 
      dthfac = 0.5
      meth = 2 

      CALL MODIN(n,iter,t1,first,last,every) 
    
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      CALL INITEOS(n)
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc      
      do i1=1,n
        CALL EOS(i1,enie(i1),rho(i1),p(i1),g1(i1),cs(i1),cye(i1),itfase)
      end do
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      CALL METRIC(n,rad,radm,dens,momen,tauld,vel,p,
     1                m,mm,x1,xm,alpha1,alpham,mb)

      write(*,*) 'captures ( 0--> NO , 1--> SI) ?'
      read(*,*) icaptures

      CALL MODINNU(first)

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc 
 
c     dt = 0 for the first loop ****************************************
      dt = 0
 
c     main loop ********************************************************
 
      do 900 i1= first, last

        iter=i1

C-------------------------------------------------------------------------
C-------  hydrodynamics  -------------------------------------------------
C-------------------------------------------------------------------------
c     copying new values into old values ******************************
 
        call rcopy(n+1,dens,odens)
        call rcopy(n+1,momen,omomen)
        call rcopy(n+1,tauld,otauld)
        call rcopy(n+1,rye,orye)
      
        call rcopy(n+1,rho,orho)
        call rcopy(n+1,p,op)
        call rcopy(n+1,vel,ovel)
        call rcopy(n+1,x1,ox1)
      
        call rcopy(n+1,fd,ofd)
        call rcopy(n+1,fm,ofm)
        call rcopy(n+1,ft,oft)
        call rcopy(n+1,fy,ofy)
 
        call rcopy(n+1,sd,osd)
        call rcopy(n+1,sm,osm)
        call rcopy(n+1,st,ost)
        call rcopy(n+1,sy,osy)
      
        call rcopynu(n+1,v1,ov1)
        call rcopynu(n+1,fnuw,ofnuw)
      
c     predictor step **************************************************
 
        call predic(n,dt,rad,radm,odens,ofd,osd,dens)
        call predic(n,dt,rad,radm,omomen,ofm,osm,momen)
        call predic(n,dt,rad,radm,otauld,oft,ost,tauld)
        call predic(n,dt,rad,radm,orye,ofy,osy,rye)
 
        call drho(n,dt,rho,orho,vel,drh)
        call predicnu(n,dt,rad,radm,ov1,ofnuw,v1,drh)
          
        call metric(n,rad,radm,dens,momen,tauld,vel,p,
     1                  m,mm,x1,xm,alpha1,alpham,mb)

        call getvf(n,op,dens,rye,momen,tauld,vel,rho,enie,p,cs,g1,cye)
      
c     corrector loop **************************************************
      
        do it = 1,meth
 
c     boundary conditions *********************************************
 
          call bounds(n,rho,enie,vel,cye) 

c     linear reconstruction of variables *******************************
 
          call reclnl(n,rad,radm,rho,rhom,rhop)
          call reclnl(n,rad,radm,vel,velm,velp)
          call reclnl(n,rad,radm,enie,eniem,eniep)
          do i=-1,n
             yem(i)=cye(i)
             yep(i)=cye(i)
          enddo

          call reclnlnu(n,rad,radm,ynw,ynum,ynup)
 
          do i=-1,n

            pm(i) = p(i) + xdpdrho(i)*(rhom(i)-rho(i)) 
     &       + xdpdy(i)*(yem(i)-cye(i)) + xdpdu(i)*(eniem(i)-enie(i))
            pp(i) = p(i) + xdpdrho(i)*(rhop(i)-rho(i)) 
     &       + xdpdy(i)*(yep(i)-cye(i)) + xdpdu(i)*(eniep(i)-enie(i))
            csm(i) = (cs(i) + cs(i-1))/2.d0
            csp(i) = (cs(i) + cs(i+1))/2.d0
        
cc              call eos(i,eniem(i),rhom(i),pm(i),gm(i),csm(i),yem(i))
cc
cc              call eos(i,eniep(i),rhop(i),pp(i),gp(i),csp(i),yep(i))
          enddo

          pm(1) = p(1)
          pp(1) = p(1)
          pp(0)= p(1)
          csm(1)= cs(1)
          csp(1)= cs(1)
          csp(0)=cs(1)
      
          pm(n) = p(n)
          pp(n) = p(n)
          pm(n+1)= p(n)
          csm(n)= cs(n)
          csp(n)= cs(n)
          csm(n+1)=cs(n)
      
c     numerical fluxes ************************************************
 
          call fluxes(n,rhop,rhom,velp,velm,eniep,eniem,pp,
     1      pm,csp,csm,fd,fm,ft)

          fd(n) = 0.d0
cc         fm(n) = 0.d0
          ft(n) = 0.d0
          fy(n) = 0.d0
          
          call getfy(n,yem,yep,fd,fy)
          call getfnu(n,ynum,ynup,fd,fnuw) 
 
c     sources **********************************************************

          call source(n,rho,enie,p,sd,sm,st,sy)

c     corrector step ***************************************************
      
          call correc(n,dt,rad,radm,odens,ofd,fd,osd,sd,dens)
          call correc(n,dt,rad,radm,omomen,ofm,fm,osm,sm,momen)
          call correc(n,dt,rad,radm,otauld,oft,ft,ost,st,tauld)
          call correc(n,dt,rad,radm,orye,ofy,fy,osy,sy,rye)

          call drho(n,dt,rho,orho,vel,drh)
          call correcnu(n,dt,rad,radm,ov1,ofnuw,fnuw,v1,drh)

c     obtaining physical variables *************************************

          call metric(n,rad,radm,dens,momen,tauld,vel,p,
     1                m,mm,x1,xm,alpha1,alpham,mb)

          call getvf(n,op,dens,rye,momen,tauld,vel,rho,enie,p,cs,g1,cye)

        enddo
 
C-------------------------------------------------------------------------
C-------  neutrino equations ---------------------------------------------
C-------------------------------------------------------------------------
        if (icaptures.eq.1) then
          CALL NUCAPTURES(n,dt,vel,p)
          call rcopy(n,p,op)
          call getvf(n,op,dens,rye,momen,tauld,vel,rho,enie,p,cs,g1,cye)
        endif
 
      t1    = t1 + dt

      vmin=1.
      vmax=-1.
      do 911 j1=1,n
          vmin=dmin1(vmin,vel(j1))
          if(vmin.eq.vel(j1)) jmin=j1
          vmax=dmax1(vmax,vel(j1))
          if(vmax.eq.vel(j1)) jmax=j1
  911 continue
 
      open(24,file='outputr.dat')
      if(mod(iter,10).eq.0)then
        write(*,912) iter, t1/300.,rho(1)*1.35e18,vmin,vmax,m(n)/1.4765
        write(24,912) iter, t1/300.,rho(1)*1.35e18,vmin,vmax,m(n)/1.4765
      end if
 912  format(1x,'it=',i6,' ; t=',f10.3,' ; rho_c=',e10.3,
     &         ' ; vmin=',d12.4,' ; vmax=',d12.4, ' ; mg=', f5.3)
 
      if(mod(i1-first,every).eq.0)  call writer(t1,n,iter)

      call cournt(n,rad,radm,vel,cs,dthfac,dt)

C-----------------------------------------------------------------------
C-------           Ygraph files
C-----------------------------------------------------------------------
      if(mod(i1,200).eq.0)then
      open(unit=54,file='vel.d',access='append')
      open(unit=55,file='ynu.d',access='append')
      open(unit=56,file='ye.d',access='append')
      open(unit=57,file='enie.d',access='append')
      open(unit=58,file='rho.d',access='append')
          write(54,*) '"Label = Velocity '
          write(54,800) '"Time = ', t1/3.d5
          write(55,*) '"Label = Ynu '
          write(55,800) '"Time = ', t1/3.d5
          write(56,*) '"Label = Ye '
          write(56,800) '"Time = ', t1/3.d5
          write(57,*) '"Label = Energy '
          write(57,800) '"Time = ', t1/3.d5
          write(58,*) '"Label = Density '
          write(58,800) '"Time = ', t1/3.d5
  800 format(A8, f7.4)
          do i=1,n
            write(54,*) rad(i), vel(i)
            write(55,*) m(i), ynu(i)
            write(56,*) m(i), cye(i)
            write(57,*) rad(i), enie(i)
            write(58,*) rad(i), log10(1.347e18*rho(i))
          enddo
          write(54,*)
          write(55,*)
          write(56,*)
          write(57,*)
          write(58,*)
      close(54)
      close(55)
      close(56)
      close(57)
      close(58)
      endif

ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

  900 continue
 
c     done *************************************************************
 
      stop
  901 write (*,*) 'error: file param not found'
      stop
  902 write (*,*) 'error: unable to read file param'
      stop
  910 write (*,*) 'error: wrong file iter or iter'
      write (*,*) 'iter. = ',first,' file iter=',iter
      stop

      end

c     ******************************************************************
      subroutine rcopy(n,u1,u2)
c     ******************************************************************
 
      implicit none
      include 'size.inc'
      
      real*8 u1(-2:nmax),u2(-2:nmax)
      integer i,n
 
      do  i=0,n
        u2(i) = u1(i)
      enddo
 
      return
      end
 
 
