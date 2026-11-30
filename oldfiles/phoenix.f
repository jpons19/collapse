      Program phoenix
c     this program solves the equations of relativistic hydrodynamics
c     in spherical symmetry by using modern shock-capturing methods.
c     coordinates are chosen via radial gauge and polar slicing (sch-
c     warzschild-type coordinates).
c     barionic mass is conserved
      implicit        none
      integer         nmax,itest,inew
      parameter       (nmax=2000)

      include         '/disc/users/pons/neweos/eos_m4c.inc'
      integer         sf,eosflgr(-2:nmax) 
      common/inpd/    iflag,forflg,inpvar,xprev,sf,eosflgr
      doubleprecision t_old(-2:nmax),t_oldm(-2:nmax),t_oldp(-2:nmax),p_prev1(-2:nmax)

      integer         i1,j1,jmin,jmax,irel,icoor,ievol,nfile
      doubleprecision dt,veli,ein
      integer         ieci
      common/iec/     ieci
      common/inic/    veli,ein



      double precision rrs(-2:nmax),rxp(-2:nmax),rxn(-2:nmax),rxalfa(-2:nmax),
     1      rxh(-2:nmax),rra(-2:nmax),rrx(-2:nmax),rmun(-2:nmax),rmup(-2:nmax),
     1 rmua(-2:nmax),rmue(-2:nmax),rdpdn(-2:nmax),rdpdt(-2:nmax),rdudn(-2:nmax),
     1 rdudt(-2:nmax),rdemudy(-2:nmax)
       common/vareos/rrs,rxp,rxn,rxalfa,rxh,rra,rrx,rmun,rmup,rmua,
     1                 rmue,rdpdn,rdpdt,rdudn,rdudt,rdemudy




      doubleprecision dthfac
      integer         evolm,bounh,meth
      doubleprecision parh(10),vmin,vmax,gam
      common /par/    dthfac,parh,evolm,bounh,meth,itest,inew,icoor
 
      integer         n, ns,iter,nc
      doubleprecision lenunit, t1
      common /iter/   t1,lenunit,n,nc,ns,iter
 
      doubleprecision rad(-2:nmax),radm(-2:nmax),x1(-2:nmax),
     1                xm(-2:nmax),alpha1(-2:nmax),peos(7),
     1                alpham(-2:nmax),m(-2:nmax),eto(-2:nmax),
     1                mm(-2:nmax),mdn(-2:nmax),mn(-2:nmax),
     1                dxdr(-2:nmax),dalphadr(-2:nmax)
      common /grid/   rad,radm,x1,xm,alpha1,alpham,m,mm,mdn,mn,eto,
     1                dxdr,dalphadr
 
      doubleprecision dens(-2:nmax),momen(-2:nmax),tauld(-2:nmax),rye(-2:nmax)
      common /u/      dens,momen,tauld,rye
 
      doubleprecision p(-2:nmax),rho(-2:nmax),enie(-2:nmax),
     1                vel(-2:nmax),enien(-2:nmax),
     1                cs(-2:nmax),dpdrh(-2:nmax),
     1                dpden(-2:nmax),g1(-2:nmax),cye(-2:nmax)
      common /v/      p,rho,enie,enien,vel,cs,dpdrh,dpden,g1,cye
 
      doubleprecision fd(-2:nmax),fm(-2:nmax),ft(-2:nmax),fy(-2:nmax)
      common /f/      fd,fm,ft,fy
 
      doubleprecision sd(-2:nmax),sm(-2:nmax),st(-2:nmax),sy(-2:nmax)
      common /s/       sd,sm,st,sy
 
      doubleprecision lamb1(-2:nmax),lamb2(-2:nmax),lamb3(-2:nmax)
      common /l/      lamb1,lamb2,lamb3
 
      doubleprecision delta,ee,dd
 
      doubleprecision dhsw(-2:nmax),ehsw(-2:nmax),vhsw(-2:nmax)
      common /hsw/    dhsw,ehsw,vhsw
 
      doubleprecision dhswib,ehswib,vhswib,densib,momenib,tauldib,velib,
     &                wib,rhoib,enieib,pib,gib,csib,dpdrhoib,dpdenieib
      common  /ib/    dhswib,ehswib,vhswib,densib,momenib,tauldib,velib,
     &                wib,rhoib,enieib,pib,gib,csib,dpdrhoib,dpdenieib
 
      doubleprecision dhswob,ehswob,vhswob,densob,momenob,tauldob,velob,
     &                wob,rhoob,enieob,pob,gob,csob,dpdrhoob,dpdenieob
      common  /ob/    dhswob,ehswob,vhswob,densob,momenob,tauldob,velob,
     &                wob,rhoob,enieob,pob,gob,csob,dpdrhoob,dpdenieob
 
      doubleprecision vela(-2:nmax),wa(-2:nmax),densa(-2:nmax),
     &                pa(-2:nmax),
     &                momena(-2:nmax),taulda(-2:nmax),rhoa(-2:nmax)
      common  /ana/   vela,wa,densa,pa,momena,taulda,rhoa
 
      doubleprecision radc,ucrit,rhocrit
      common /crit/   radc,ucrit,rhocrit

      doubleprecision k1
      common  /k/     k1

      doubleprecision c1,c3
      common  /mcons/ c1,c3
      doubleprecision u(-2:nmax),um(-2:nmax),rhom(-2:nmax),
     1                velam(-2:nmax),densam(-2:nmax),wam(-2:nmax),
     1                pam(-2:nmax),momenam(-2:nmax),tauldam(-2:nmax)

      integer         first,last,every,iana,iboun,iriob
 
      character*50    filename

      ieci=0

c     reading initial parameters ***************************************
c     dthfac   : fraction of courant time.
c     evolm    : if 0 => c     bounh    : boundary conditions for hydro variabl
c     meth     : if 0 => explicit integration in time
c                else => predictor-corrector integration with meth loops
c     parh(1)  : if 0.=> p=0 eos
c                if 1.=> polytrope
c                if 2.=> salpeter & zapolski eos
c     parh(2)  : gamma for polytrope eos
c     parh(3,4): parameters for salza eos
c     parh(5)  : bounce density for polytrope eos
c     parh(6)  : strength of bounce for polytrope eos
c     parh(7)  : without use
c     parh(8)  : parh(8)*dens(1) sets minimum value for density
c     parh(9,10): without use
 
      write (*,*) 'reading parameter file param'
      open(11,file='param22.dat',status='old',err=901)
      read(11,20,err=902) dthfac
      read(11,21,err=902) evolm
      read(11,21,err=902) bounh
      read(11,21,err=902) meth

      do 10 i1=1,10

          read(11,22,err=902) parh(i1)

 10   continue

      close(11)
 20   format (///40x,e15.7)
 21   format (40x,i1)
 22   format (40x,e15.7)
 
c     write(*,20) dthfac
c     write(*,21) evolm
c     write(*,21) bounh
c     write(*,21) meth
c     do 15 i=1,10
c       write(*,22) parh(i)
c15   continue
 
c     reading initial and last iterations ******************************
c     adapted from nostrum *********************************************
      write (*,*) 'enter first iteration:'
   30 read(*,*) first
      
      if (first.lt.0.or.first.ge.1000000)then

          write (*,*) 'iteration must be between 0 and 1e6. reenter:'
          goto 30
      end if
 
      write (*,*) 'enter last iteration:'
   40 read(*,*) last

      if (last.lt.first.or.last.ge.1000000) then
          write (*,*)'iteration must be between',first,'and 1e6. reenter:'
          goto 40
      end if
 
      write (*,*)'write every?'
   50 read (*,*) every

      if (every.gt.(last-first)) then
          write (*,*) 'iteration must be less than', last-first
          goto 50
      end if

      if (mod(last-first,every).ne.0) then
          write (*,*) '(l-f)/e must be integer. reenter:'
          goto 50
      end if
 
c      first iteration ******************************************
      nc=50
      itest=0
      veli=0.99999d+0
      inew=0
      ein=1.d-6
      irel=1
      icoor=3
      ievol=2
      iana=0
      iboun=1
      iriob=0
 
      if(first.eq.0)then
 
          if(itest.eq.0)then
 
          open (3,file='ne000000.dat',form='formatted',status='old',
     1          err=905)
          read (3,*,err=906) n,ns,lenunit,iter,t1

          do 60 i1=1,n
              read (3,fmt=202) rad(i1),x1(i1),alpha1(i1),radm(i1)
              read (3,fmt=200) dens(i1), momen(i1), tauld(i1),cye(i1)
              read (3,fmt=201) p(i1), rho(i1), enie(i1), vel(i1), m(i1), cs(i1)
c	      cye(i1)=0.4d0
c	      cye(i1)=cye(i1)/1.1d0
              rye(i1)=cye(i1)*rho(i1)
c             rye(i)=1.0d-5*rho(i)
 60       continue

 200      format(4(1d13.6,1x))
 202      format(4(1d13.6,1x))
 201      format(6(1d13.6,1x))
          write (*,*)'initial iteration: n=', n
          write (*,210) iter,ns,t1,alpha1(1)
 210      format(1x,' iter: ',i6, ' ns= ',i4,
     1           ' t= ',g12.7,' alpha(centre)= ',g12.7)
          close(3)
          nc=n
          radm(0)=0.d0

      elseif(itest.eq.1)then
 
          do i1=-1,nc+2
              radm(i1)=(i1)/dble(nc)+0.1d0/dble(nc)
          end do
 
c         radm(0)=1.d-1*radm(1)
 
c         if(itest.ne.0)then
 
          if(inew.eq.0)then

              parh(2)=4.d0/3.d0

          else

              parh(2)=5.d0/3.d0

          end if
 
c         end if
 
          gam=parh(2)
 
          do i1=0,nc+2

              rad(i1)=(radm(i1)+radm(i1-1))/2.d0
              rho(i1)=1.d0
              vel(i1)=-veli
 
              if(inew.eq.0)then

                  dens(i1)=rho(i1)/dsqrt(1.d0-vel(i1)**2)
                  enie(i1)=ein/dsqrt(1.d0-vel(i1)**2)
                  p(i1)=(gam-1.d0)*rho(i1)*enie(i1)
                  momen(i1) = rho(i1)*(1.d0+enie(i1)+p(i1)/rho(i1))/(1.d0-vel(i1)**2)*
     1                       vel(i1)
                  tauld(i1) = rho(i1)*(1.d0+enie(i1)+p(i1)/rho(i1))/(1.d0-vel(i1)**2)-
     1                       p(i1)-rho(i1)/dsqrt(1.d0-vel(i1)**2)

              else

                  dens(i1)=rho(i1)
                  enie(i1)=ein
                  p(i1)=(gam-1.d0)*rho(i1)*enie(i1)
                  momen(i1) = rho(i1)*vel(i1)
                  tauld(i1) = rho(i1)*vel(i1)**2/2.d0+rho(i1)*enie(i1)

              end if
 
          end do
 
 
      end if
 
      if((itest.eq.2).or.(itest.eq.3))then
 
          parh(2)=5.d0/3.d0
          gam=parh(2)

          peos(1)=parh(1)
          peos(2)=parh(2)
          peos(3)=parh(3)
          peos(4)=parh(4)
          peos(5)=parh(5)
          peos(6)=parh(6)
          peos(7)=parh(7)
 
          radm(0)=2.1d0
          xm(0)=1.d0/dsqrt(1.d0-2.d0/radm(0))
          alpham(0)=1.d0/xm(0)
          radm(nc)=20.d0
          xm(nc)=1.d0/dsqrt(1.d0-2.d0/radm(nc))
          alpham(nc)=1.d0/xm(nc)
 
      end if
 
      if(itest.eq.2)then
 
          print*, 'value of "e" (hsw paper: 6.938d-5)?'
          read*, ee
          print*, 'value of "d" (hsw paper: 0.195)?'
          read*, dd

      elseif(itest.eq.3)then

          print*, 'position of critical radius (black hole mass units)?'
          read*, radc
          print*, 'critical density (geometrized units)?'
          read*, rhocrit

      end if
 
      if((itest.eq.2).or.(itest.eq.3))then
 
          delta=(radm(nc)/radm(0))**(1.d0/nc)
 
          do i1=11,nc-1

              radm(i1)=radm(i1-1)*delta
              xm(i1)=1.d0/dsqrt(1.d0-2.d0/radm(i1))
              alpham(i1)=1.d0/xm(i1)

          end do
 
          do 13 i1=1,nc

              rad(i1) = (radm(i1-1)+radm(i1))/2.d0
              x1(i1) = 1.d0/dsqrt(1.d0-2.d0/rad(i1))
              alpha1(i1) = 1.d0/x1(i1)
              dxdr(i1) = -1.d0/rad(i1)**2/(1.d0-2.d0/rad(i1))**1.5
              dalphadr(i1) = 1.d0/rad(i1)**2/(1.d0-2.d0/rad(i1))**0.5

13        continue

      end if

      if(itest.eq.2)then

c       --- analitycal solution for dust accretion
c       --- (ee = "e" in the hsw paper, p.306)
c       --- (dd = "d" .......................)
c       --- (dhsw = "d" .....................)
c       --- (ehsw = "e" .....................)
c       --- (vhsw = "v" .....................)
 
          do 11 i1=1,nc
 
              dhsw(i1) = dd/(rad(i1)**2*((2.d0/rad(i1))*(1.d0-2.d0/rad(i1)))**.5)
              ehsw(i1) = ee/((dsqrt(2.d0/rad(i1))*rad(i1)**2)**gam*
     &                  (1.d0-2.d0/rad(i1))**0.5)
              vhsw(i1) = -dsqrt(2.d0/rad(i1))*(1.d0-2.d0/rad(i1))
              vela(i1) = x1(i1)/alpha1(i1)*vhsw(i1)
              wa(i1)   = 1.d0/dsqrt(1.d0-vela(i1)**2)
              densa(i1)= dhsw(i1)
              pa(i1)   = (gam-1.d0)*ehsw(i1)/wa(i1)
              momena(i1) = densa(i1)*(1.d0+gam*ehsw(i1)/densa(i1)/(gam-1.d0))*
     &                    wa(i1)*vela(i1)

              if(ievol.eq.2)then

                  densa(i1)= dhsw(i1)*x1(i1)

              end if

              taulda(i1) = momena(i1)/vela(i1)-pa(i1)-densa(i1)
 
11        continue

      elseif(itest.eq.3)then

          ucrit   = 1.d0/dsqrt(2.d0*radc)
          k1       = (ucrit**2/(1.d0-3.d0*ucrit**2))/
     &              (1.d0-(ucrit**2/(1.d0-3.d0*ucrit**2))/(gam-1.d0))/
     &              gam/rhocrit**(gam-1.d0)
          c1      = rhocrit*ucrit*radc**2
          c3      = (gam*k1*rhocrit**(gam-1.d0)/(gam-1.d0)+
     &              1.d0)**2*(1.d0-2.d0/radc+ucrit**2)

          call michel(nc,1,rad,u,vela,rhoa,densa,gam)

          do 15 i1=1,nc

              wa(i1)   = 1.d0/dsqrt(1.d0-vela(i1)**2)
              pa(i1)   = k1*rhoa(i1)**gam
              momena(i1) = densa(i1)*(1.d0+gam*pa(i1)/rhoa(i1)/(gam-1.d0))*
     &                    wa(i1)*vela(i1)

              dhsw(i1) = densa(i1)
              ehsw(i1) = densa(i1)*pa(i1)/rhoa(i1)/(gam-1.d0)
              vhsw(i1) = alpha1(i1)*vela(i1)/x1(i1)

              if(ievol.eq.2)then

                  densa(i1)=densa(i1)*x1(i1)

              end if

              taulda(i1) = momena(i1)/vela(i1)-pa(i1)-densa(i1)

15        continue

          call michel(nc,0,radm,um,velam,rhom,densam,gam)

          do 16 i1=0,nc

              wam(i1)   = 1.d0/dsqrt(1.d0-velam(i1)**2)
              pam(i1)   = k1*rhom(i1)**gam
              momenam(i1) = densam(i1)*(1.d0+gam*pam(i1)/rhom(i1)/
     &                     (gam-1.d0))*wam(i1)*velam(i1)
              tauldam(i1) = momenam(i1)/velam(i1)-pam(i1)-densam(i1)

16        continue

          end if
c       --- initial data
        
          if((itest.eq.2).or.(itest.eq.3))then

              if (iana.eq.0) then

                  do 23 i1=1,nc

                      vel(i1)  = 0.d0
                      dens(i1) = 0.d0
                      momen(i1)= 0.d0
                      tauld(i1)= 0.d0
                      p(i1)    = 0.d0

23                continue

              else

                  do 24 i1=1,nc
                      vel(i1)  = vela(i1)
                      dens(i1) = densa(i1)
                      momen(i1)= momena(i1)
                      tauld(i1)= taulda(i1)
                      p(i1)    = pa(i1)

24                continue

              end if

          end if

          if(itest.eq.2)then

              dhswib = dd/(radm(0)**2*((2.d0/radm(0))*(1.d0-2.d0/radm(0)))**.5)
              ehswib = ee/((dsqrt(2.d0/radm(0))*radm(0)**2)**gam*
     &                 (1.d0-2.d0/radm(0))**0.5)
              vhswib = -dsqrt(2.d0/radm(0))*(1.d0-2.d0/radm(0))
              velib = xm(0)/alpham(0)*vhswib
              wib = 1.d0/dsqrt(1.d0-velib**2)
              densib = dhswib
              rhoib = dhswib/wib
              enieib = ehswib/dhswib
 
              call eos(peos,enieib,rhoib,
     1                 pib,g1(1),csib,dpdrhoib,dpdenieib,inew,cye(1),t_old(1),p_prev1(1),1
     1                 ,rrs(1),rxp(1),rxn(1),rxalfa(1),rxh(1),rra(1),
     1                 rrx(1),rmun(1),rmup(1),rmua(1),rmue(1),
     1                 rdpdn(1),rdpdt(1),rdudn(1),rdudt(1),rdemudy(1))
              momenib = densib*(1.d0+gam*ehswib/densib/(gam-1.d0))*wib*velib

              if(ievol.eq.2)then

                  densib=densib*xm(0)

              end if

              tauldib = momenib/velib-pib-densib
              dhswob = dd/(radm(nc)**2*((2.d0/radm(nc))*
     1                 (1.d0-2.d0/radm(nc)))**.5)
              ehswob = ee/((dsqrt(2.d0/radm(nc))*radm(nc)**2)**gam*
     &                 (1.d0-2.d0/radm(nc))**0.5)
              vhswob = -dsqrt(2.d0/radm(nc))*(1.d0-2.d0/radm(nc))
              velob = xm(nc)/alpham(nc)*vhswob
              wob = 1.d0/dsqrt(1.d0-velob**2)
              densob = dhswob
              rhoob = dhswob/wob
              enieob = ehswob/dhswob
 
              call eos(peos,enieob,rhoob,
     &                 pob,g1(1),csob,dpdrhoob,dpdenieob,inew,cye(nc),t_old(nc),p_prev1(1),nc
     1                 ,rrs(nc),rxp(nc),rxn(nc),rxalfa(nc),rxh(nc),rra(nc),
     1                 rrx(nc),rmun(nc),rmup(nc),rmua(nc),rmue(nc),
     1                 rdpdn(nc),rdpdt(nc),rdudn(nc),rdudt(nc),rdemudy(nc))
              momenob = densob*(1.d0+gam*ehswob/densob/(gam-1.d0))*wob*velob

              if(ievol.eq.2)then

                  densob=densob*xm(nc)

              end if

              tauldob = momenob/velob-pob-densob

              elseif(itest.eq.3)then
        
              call michel1(1,radm(0),enieib,velib,rhoib,densib,gam)

              wib   = 1.d0/dsqrt(1.d0-velib**2)
              enieib= k1*rhoib**(gam-1.d0)/(gam-1.d0)

              call eos(peos,enieib,rhoib,
     1                 pib,g1(1),csib,dpdrhoib,dpdenieib,inew,cye(1),t_old(1),p_prev1(1),1
     1                 ,rrs(1),rxp(1),rxn(1),rxalfa(1),rxh(1),rra(1),
     1                 rrx(1),rmun(1),rmup(1),rmua(1),rmue(1),
     1                 rdpdn(1),rdpdt(1),rdudn(1),rdudt(1),rdemudy(1))

              momenib = densib*(1.d0+gam*pib/rhoib/(gam-1.d0))*wib*velib
              dhswib = densib
              ehswib = densib*pib/rhoib/(gam-1.d0)
              vhswib = alpham(0)*velib/xm(0)

              if(ievol.eq.2)then

                  densib=densib*xm(nc)

              end if

              tauldib = momenib/velib-pib-densib

              call michel1(1,radm(nc),enieob,velob,rhoob,densob,gam)

               wob   = 1.d0/dsqrt(1.d0-velob**2)
               enieob= k1*rhoob**(gam-1.d0)/(gam-1.d0)

               call eos(peos,enieob,rhoob,
     1                  pob,g1(1),csob,dpdrhoob,dpdenieob,inew,cye(nc),t_old(nc),p_prev1(1),nc
     1                 ,rrs(nc),rxp(nc),rxn(nc),rxalfa(nc),rxh(nc),rra(nc),
     1                 rrx(nc),rmun(nc),rmup(nc),rmua(nc),rmue(nc),
     1                 rdpdn(nc),rdpdt(nc),rdudn(nc),rdudt(nc),rdemudy(nc))

               momenob = densob*(1.d0+gam*pob/rhoob/(gam-1.d0))*wob*velob
               dhswob = densob
               ehswob = densob*pob/rhoob/(gam-1.d0)
               vhswob = alpham(nc)*velob/xm(nc)

               if(ievol.eq.2)then

                   densob=densob*xm(nc)

               end if

               tauldob = momenob/velob-pob-densob

               write(*,*)densob,velob,pob
        
          end if
 
      end if
 
      if(first.ne.0)then

      open (3,file='p000001.dat',form='formatted',
     1      status='old',err=905)
      read (3,*,err=906) n,ns,lenunit,iter,t1

      if (iter.ne.first) goto 910
 
          do 61 i1=1,n

              read (3,*) rad(i1),radm(i1),dens(i1),momen(i1),tauld(i1)
              read (3,*) enie(i1), vel(i1),rho(i1), m(i1), cs(i1),cye(i1)
              rye(i1)=cye(i1)*dens(i1)
c	      rho(i1)=dens(i1)
c	      write(*,*)cye(i1)
 61       continue

          close(3)
          write (*,*)'initial iteration: n=', n
          write (*,211) iter,ns,t1,alpha1(1)
  211     format(1x,' iter: ',i6, ' ns= ',i4,
     1           ' t= ',g12.7,' alpha(centre)= ',g12.7)

      end if
 
 
      open (3,form='formatted',file='qr3.dat')
 
      radm(-1)=-radm(1)
      radm(-2)=-radm(2)
      rad(0)=-rad(1)
      rad(-1)=-rad(2)
 
      if((itest.eq.0).and.(parh(1).eq.4))then
      
          forflg=0
          inpvar(2)=-1.55d-1
          inpvar(3)=-1.5d1
          inpvar(4)= -1.d1
          xprev=0.d0
          iflag=2

          rho(0)=rho(1)
	  rho(-1)=rho(2)

          call loadmx()

          do i1=-1,n

              t_old(i1)=0.1d1
              t_oldm(i1)=0.1d1
              t_oldp(i1)=0.1d1
              brydns=rho(i1)*2.997924581d0**4/1.d3/((939.5731d0+
     1               938.2796d0)/2.d0)/6.673d-8/1.602d0
              p_prev1(i1)=cye(i1)*brydns

          end do


          sf=1
      
      end if


      if((itest.eq.0).and.(inew.eq.1))then

          peos(1)=parh(1)
          peos(2)=parh(2)
          peos(3)=parh(3)
          peos(4)=parh(4)
          peos(5)=parh(5)
          peos(6)=parh(6)
          peos(7)=parh(7)
 
          do i1=1,n

              call eos(peos,enie(i1),rho(i1),
     &                 p(i1),g1(i1),cs(i1),dpdrh(i1),dpden(i1),inew,cye(i1),t_old(i1),p_prev1(i1),i1
     1                 ,rrs(i1),rxp(i1),rxn(i1),rxalfa(i1),rxh(i1),rra(i1),
     1                 rrx(i1),rmun(i1),rmup(i1),rmua(i1),rmue(i1),
     1                 rdpdn(i1),rdpdt(i1),rdudn(i1),rdudt(i1),rdemudy(i1))

              if(iter.eq.0)then

              tauld(i1)= rho(i1)*vel(i1)**2/2.d+0+rho(i1)*enie(i1)
               end if

c              cs(i1)=dsqrt(g1(i1)*(g1(i1)-1)*enie(i1))

          end do

      end if
 
      if((itest.eq.0).and.(ievol.eq.2))then

          call metric(inew,n,ns,rad,radm,dens,momen,tauld,vel,p,
     1                m,mm,x1,xm,alpha1,alpham,mdn,mn,eto)

          if(first.eq.0)then

              if(inew.eq.0)then

                  do i1=1,n

                      tauld(i1)=tauld(i1)+dens(i1)-dens(i1)*x1(i1)
                      dens(i1)=dens(i1)*x1(i1)
                      rye(i1)=rye(i1)*x1(i1)

                  end do

              else

                  do i1=1,n

                      tauld(i1)=rho(i1)*vel(i1)**2/2.d0+rho(i1)*enie(i1)-m(i1)/rad(i1)*rho(i1)

                  end do

              end if

          end if

      end if
 
 
c     dt = 0 for the first loop ****************************************
      dt = 0
      call rzero(nc+1,fd)
      call rzero(nc+1,fm)
      call rzero(nc+1,ft)
      call rzero(nc+1,fy)
      call rzero(nc+1,sd)
      call rzero(nc+1,sm)
      call rzero(nc+1,st)
      call rzero(nc+1,sy)
 
c     main loop ********************************************************
      nfile=0
 
      do 900 i1= first, last

      iter=i1

      call hydro(dt,irel,ievol,iboun,iriob,t_old,t_oldm,t_oldp,p_prev1)
 
      t1    = t1 + dt
      vmin=1.
      vmax=-1.
 
      if(itest.eq.0)then
 
          nc=ns
 
      end if
 
      do 911 j1=1,nc

          vmin=dmin1(vmin,vel(j1))

          if(vmin.eq.vel(j1)) jmin=j1
 
          vmax=dmax1(vmax,vel(j1))

          if(vmax.eq.vel(j1)) jmax=j1

  911 continue
 
      open(24,file='outputr.dat')
      if(mod(iter,1).eq.0)then
 
      write(*,912) iter, t1,
     *              rho(1),alpha1(1),vmin,vmax,
     *              jmin,jmax,ns
 
      write(24,912) iter, t1,
     *              rho(1),alpha1(1),vmin,vmax,
     *              jmin,jmax,ns
 
      write(27,912) iter, t1,
     *              rho(1),alpha1(1),vmin,vmax,
     *              jmin,jmax,ns
      end if
 
 912  format(1x,'it,t,dc,alc,vmi,vma,jmi,jma: ',
     *          i6,5(',',1pd11.4),3(',',i4))
 
 
 
 
      if((itest.eq.0).or.(itest.eq.1))then

          if((i1.ne.first).and.(mod(i1-first,every).eq.0))then

              call writer(itest,inew,icoor,nfile,t_old,eosflgr)

          end if

      elseif(itest.eq.2)then

          if(((t1.gt.9.95).and.(t1.lt.10.05)).or.
     &      ((t1.gt.19.95).and.(t1.lt.20.05)).or.
     &      ((t1.gt.39.95).and.(t1.lt.30.02)).or.
     &      ((t1.gt.39.95).and.(t1.lt.40.05)).or.
     &      ((t1.gt.59.95).and.(t1.lt.60.05)).or.
     &      ((t1.gt.79.95).and.(t1.lt.80.05)).or.
     &      ((t1.gt.89.95).and.(t1.lt.90.05)).or.
     &      ((t1.gt.179.95).and.(t1.lt.180.05))) then

              nfile=nfile+1

              call writer(itest,inew,icoor,nfile,t_old,eosflgr)

          end if

      elseif(itest.eq.3)then

          if(((t1.gt.9.95).and.(t1.lt.10.05)).or.
     &      ((t1.gt.19.95).and.(t1.lt.20.05)).or.
     &      ((t1.gt.39.95).and.(t1.lt.40.02)).or.
     &      ((t1.gt.59.95).and.(t1.lt.60.05)).or.
     &      ((t1.gt.159.95).and.(t1.lt.160.05)).or.
     &      ((t1.gt.239.95).and.(t1.lt.240.05)).or.
     &      ((t1.gt.319.95).and.(t1.lt.320.05)).or.
     &      ((t1.gt.359.95).and.(t1.lt.360.05)).or.
     &      ((t1.gt.719.95).and.(t1.lt.720.05))) then

          nfile=nfile+1

          call writer(itest,inew,icoor,nfile,t_old,eosflgr)

          end if

      end if

      if(itest.eq.0)then
 
          nc=ns
 
      end if
 
      call cournt(nc,rad,radm,lamb1,lamb3,dthfac,dt,itest)
  900 continue
 
c     done *************************************************************
 
      stop
  901 write (*,*) 'error: file param not found'
      stop
  902 write (*,*) 'error: unable to read file param'
      stop
  905 write (*,*) 'error: file ', filename, ' not found'
      stop
  906 write (*,*) 'error: unable to read file ',filename
      stop
  910 write (*,*) 'error: wrong file iter or iter'
      write (*,*) 'iter. = ',first,' file iter=',iter
      stop
      end
 
c     ******************************************************************
      character*(*) function pfile(iter)
c     ******************************************************************
c     adapted from nostrum
 
      implicit        none
      integer         iter
      character*6     aux
      integer         acum,power,tenp,it

      acum=0

      do 10 power=5,0,-1

          tenp=10**power
          it=iter/tenp-acum
          acum=(acum+it)*10
          aux(6-power:6-power)=char(48+it)

   10 continue

      pfile='p'//aux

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
      integer         nmax
      parameter       (nmax=2000)
      integer         n
      doubleprecision x(-2:nmax),y(-2:nmax),int(-2:nmax)
      doubleprecision xlo,xup
 
      integer         jm
      doubleprecision syl,x1,x2,x3,term1,term2,term3
      doubleprecision a,b,c,ca,cb,cc
 
c      int(1) = 0.d0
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
 
c     ******************************************************************
      subroutine correc(ns,dt,rad,radm,ou,of,f,os,s,u,itest,icoor,ievol)
c     ******************************************************************
 
      implicit        none
      integer         nmax,itest,icoor,ievol
      parameter       (nmax=2000)
      integer         ns
      doubleprecision dt,radm(-2:nmax),ou(-2:nmax),of(-2:nmax),
     1                f(-2:nmax),
     1                os(-2:nmax),s(-2:nmax),u(-2:nmax),rad(-2:nmax)
      integer         i
 
      if(icoor.eq.1)then
 
          do 10 i=1,ns

              u(i) = ou(i) + dt*(of(i-1)+f(i-1)-of(i)-f(i))/
     1               (radm(i)-radm(i-1))/2.d0 +
     1               dt*(os(i)+s(i))/2.d0

   10     continue
 
 
      else if(icoor.eq.2)then
 
          do 20 i=1,ns

              u(i) = ou(i) + dt/rad(i)*(of(i-1)+f(i-1)-of(i)-f(i))/
     1               (radm(i)-radm(i-1))/2.d0 +
     1               dt*(os(i)+s(i))/2.d0

   20     continue
 
      else
 
          do 30 i=1,ns

              u(i) = ou(i) + dt*(of(i-1)+f(i-1)-of(i)-f(i))/
     1               (radm(i)-radm(i-1))/2.d0/rad(i)**2 +
     1               dt*(os(i)+s(i))/2.d0

   30     continue

      end if
 
      return

      end
 
c     ******************************************************************
      subroutine cournt(ns,rad,radm,landa1,landa3,dthfac,dt,itest)
c     ******************************************************************
 
      implicit        none
      integer         nmax
      parameter       (nmax=2000)
      integer         ns
      doubleprecision radm(-2:nmax),landa1(-2:nmax),landa3(-2:nmax),
     1                dthfac,dt,rad(-2:nmax)
      integer         i,ic,itest
      doubleprecision dtcc,dtest
 
      ic=0
      dtcc=0.0
 
      do 10 i=0,ns-1

          dtest=dabs(landa3(i)-
     1          landa1(i+1))/(radm(i+1)-radm(i))

          if (dtest.gt.dtcc) then

              ic=i
              dtcc=dtest
          end if
   10 continue
 
      dt = dthfac/dtcc

      if((itest.eq.2).or.(itest.eq.3))then

          dt=dmin1(dt,1.d-1)

       end if

      return

      end
 
c     ******************************************************************
      subroutine eos(peos,u,rho,p,g,cs,dpdrh,dpdu,inew,ye,t_old,p_prev,ikk,
     1               stotr,xprotr,xnutr,xalfar,xhr,ar,xr,munr,mupr,mualfar,
     1               musuber,dpdnr,dpdtr,dudnr,dudtr,demudyr)
c     ******************************************************************
 
      implicit        none
      include         '/disc/users/pons/neweos/eos_m4c.inc'
      include         '/disc/users/pons/neweos/el_eos.inc'
      integer         sf,ikk
      integer         nmax
      parameter       (nmax=2000)
      integer         eosflgr(-2:nmax)
      common/inpd/    iflag,forflg,inpvar,xprev,sf,eosflgr

      double precision stotr,xprotr,xnutr,xalfar,xhr,ar,xr,munr,mupr,mualfar,
     1                  musuber,dpdnr,dpdtr,dudnr,dudtr,demudyr
      doubleprecision peos(7),u,rho,p,g2,cs,dpdrh,dpdu,g1,u1,ye1,t_old,tt1
      doubleprecision delt,inpv2,inpv3,inpv4,pprev1,ap1,xh1
      integer         sf1,flg1,iflg1
      doubleprecision iinpv2,iinpv3,iinpv4,ipprev1,gam_s1,ptot1,utot1,
     1                stot1,xprot1,xnut1,xalfa1,xpr1,mun1,mup1,mualfa1,
     1                musube1,dpdn1,dpdt1,dudn1,dudt1,demudy1
      doubleprecision zat,vmue,unitfac,xn,s,f, dsx,dfx,dpx,dd0x,d
      doubleprecision gam1
      doubleprecision rhob,sb
      doubleprecision cc,x1,x2,xb,rho1,rho2,dgdrho
      integer         inew,ik1

c     equacio d'estat tabulada *****************************************
c      write(*,*)ye
      if (peos(1).eq.3.) then

          if (rho.eq.0.d0) then

              p=0.
              cs     = 0.d0
              dpdrh = 0.d0
              dpdu   = 0.d0

          else

              call eosi(3,u,rho,p,g2,cs,dpdrh,dpdu,inew)

          end if

      end if



c     polytrope eos ****************************************************
      if (peos(1).eq.4.) then
        if (rho.eq.0.d0) then
          p      = 0.d0
          g2      = 0.d0
          cs     = 0.d0
        else
         ik1=0
         tt1=u*((939.5731d0+938.2796d0)/2.d0)
        brydns=rho*2.997924581d0**4/1.d3/((939.5731d0+
     1          938.2796d0)/2.d0)/6.673d-8/1.602d0
             INPVAR(2)=   1.55D-1
             INPVAR(3)=   -1.5D+1
             INPVAR(4)=    -1.D+1
             P_PREV=        YE*brydns
c         ye=0.35d0
         forflg=0
c         inpvar(1)=dmax1(t_old-2.d0,0.05d0)
         inpvar(1)=t_old
35        iflag=1
       delt=1.d-1
33       inpv2=inpvar(2)
       inpv3=inpvar(3)
       inpv4=inpvar(4)
       pprev1=p_prev
       CALL INVEOS(INPVAR,T_OLD,YE,BRYDNS,IFLAG,EOSFLG,
     1                  FORFLG,SF,XPREV,P_PREV)
       sf1=sf
       flg1=eosflg
c       write(*,*)tt1,utot,delt,inpvar(1),inpvar(2),
c     1            inpvar(3),inpvar(4),p_prev,eosflg,sf
c       write(*,*)(dabs((tt1-utot))/dabs(tt1))
c       write(*,*)eosflg,flg1,iflg1
       if((t_old.eq.0.15d0).and.(utot.gt.tt1))goto 54
       if((utot.gt.tt1).and.(ik1.eq.0))then
       inpvar(1)=dmax1(inpvar(1)-0.1d0,0.15d0)
c        ik1=1
       goto 35
       end if
       ik1=1
       if((eosflg.eq.4).and.(delt.lt.1.d-3))then
       if((dabs((tt1-utot))/dabs(tt1)).lt.1.d-4)then
       iflag=2
       goto 54
       end if
       else
       if((dabs((tt1-utot))/dabs(tt1)).lt.1.d-5)then
       iflag=2
       goto 54
       end if
       end if
       if(utot.lt.tt1)then
       inpvar(1)=inpvar(1)+delt
       iinpv2=inpv2
       iinpv3=inpv3
       iinpv4=inpv4
       ipprev1=pprev1
       iflg1=flg1
       if((eosflg.eq.4))then
        INPVAR(2)=   1.55D-1
        INPVAR(3)=   -1.5D+1
        INPVAR(4)=    -1.D+1
        P_PREV=        YE*brydns
        end if
       goto 33
       else
       delt=delt/1.d1 
       if(delt.lt.1.d-10)then 
       goto 34
       else
       inpvar(1)=inpvar(1)-1.d0*delt*1.d1
        INPVAR(2)=  iinpv2 
        INPVAR(3)= iinpv3 
        INPVAR(4)=  iinpv4
        p_prev=ipprev1
       if((eosflg.eq.4))then
        INPVAR(2)=   1.55D-1
        INPVAR(3)=   -1.5D+1
        INPVAR(4)=    -1.D+1
        P_PREV=        YE*brydns
        end if
       goto 33
       end if
       end if


34      if(iflg1.eq.4)then
        inpvar(1)=inpvar(1)-delt*1.d1
        INPVAR(2)=1.55d-1   
        INPVAR(3)= -1.5d+1 
        INPVAR(4)=-1.d+1 
        p_prev=ipprev1
        CALL INVEOS(INPVAR,T_OLD,YE,BRYDNS,IFLAG,EOSFLG,
     1                  FORFLG,SF,XPREV,P_PREV,utot,gam_s,
     1                  a,ptot,xh)
        if(xh.lt.1.d-10) a=0. 
         gam_s1=gam_s
         ptot1=ptot
         dpdn1=dpdn
         dpdt1=dpdt
         utot1=utot
         ap1=a
         xh1=xh
         stot1=stot
         xprot1=xprot
         xnut1=xnut
         xalfa1=xalfa
         xpr1=x
         mun1=mun
         mup1=muprot
         mualfa1=mualfa
         musube1=musube
         dudn1=dudn
         dudt1=dudt
         demudy1=demudy
        inpvar(1)=inpvar(1)+delt*1.d1
        INPVAR(2)=  1.55d-1 
        INPVAR(3)=   -1.5D+1
        INPVAR(4)=    -1.D+1
        p_prev=brydns*ye
        CALL INVEOS(INPVAR,T_OLD,YE,BRYDNS,IFLAG,EOSFLG,
     1                  FORFLG,SF,XPREV,P_PREV,utot,gam_s,
     1                  a,ptot,xh)

        if(xh.lt.1.d-10) a=0. 
        gam_s=gam_s1+(tt1-utot1)/(utot-utot1)*(gam_s-gam_s1)
        ptot=ptot1+(tt1-utot1)/(utot-utot1)*(ptot-ptot1)
        dpdt=dpdt1+(tt1-utot1)/(utot-utot1)*(dpdt-dpdt1)
        dpdn=dpdn1+(tt1-utot1)/(utot-utot1)*(dpdn-dpdn1)
        a=ap1+(tt1-utot1)/(utot-utot1)*(a-ap1)
        xh=xh1+(tt1-utot1)/(utot-utot1)*(xh-xh1)
        stot=stot1+(tt1-utot1)/(utot-utot1)*(stot-stot1)
        xprot=xprot1+(tt1-utot1)/(utot-utot1)*(xprot-xprot1)
        xnut=xnut1+(tt1-utot1)/(utot-utot1)*(xnut-xnut1)
        xalfa=xalfa1+(tt1-utot1)/(utot-utot1)*(xalfa-xalfa1)
        x=xpr1+(tt1-utot1)/(utot-utot1)*(x-xpr1)
        mun=mun1+(tt1-utot1)/(utot-utot1)*(mun-mun1)
        muprot=mup1+(tt1-utot1)/(utot-utot1)*(muprot-mup1)
        mualfa=mualfa1+(tt1-utot1)/(utot-utot1)*(mualfa-mualfa1)
        musube=musube1+(tt1-utot1)/(utot-utot1)*(musube-musube1)
        dudn=dudn1+(tt1-utot1)/(utot-utot1)*(dudn-dudn1)
        dudt=dudt1+(tt1-utot1)/(utot-utot1)*(dudt-dudt1)
        demudy=demudy1+(tt1-utot1)/(utot-utot1)*(demudy-demudy1)


        utot=tt1
        eosflg=5
        forflg=0
        iflag=2
        else if((iflg1.eq.flg1))then
        inpvar(1)=inpvar(1)-delt*1.d1
        INPVAR(2)=1.55d-1   
        INPVAR(3)= -1.5d+1 
        INPVAR(4)=-1.d+1 
        p_prev=ipprev1
        CALL INVEOS(INPVAR,T_OLD,YE,BRYDNS,IFLAG,EOSFLG,
     1                  FORFLG,SF,XPREV,P_PREV,utot,gam_s,
     1                  a,ptot,xh)
        if(xh.lt.1.d-10) a=0. 
         gam_s1=gam_s
         ptot1=ptot
         dpdn1=dpdn
         dpdt1=dpdt
         utot1=utot
         ap1=a
         xh1=xh
         stot1=stot
         xprot1=xprot
         xnut1=xnut
         xalfa1=xalfa
         xpr1=x
         mun1=mun
         mup1=muprot
         mualfa1=mualfa
         musube1=musube
         dudn1=dudn
         dudt1=dudt
         demudy1=demudy

        inpvar(1)=inpvar(1)+delt*1.d1
        INPVAR(2)=  1.55d-1 
        INPVAR(3)=   -1.5D+1
        INPVAR(4)=    -1.D+1
        p_prev=brydns*ye
        CALL INVEOS(INPVAR,T_OLD,YE,BRYDNS,IFLAG,EOSFLG,
     1                  FORFLG,SF,XPREV,P_PREV,utot,gam_s,
     1                  a,ptot,xh)

        if(xh.lt.1.d-10) a=0. 
        gam_s=gam_s1+(tt1-utot1)/(utot-utot1)*(gam_s-gam_s1)
        ptot=ptot1+(tt1-utot1)/(utot-utot1)*(ptot-ptot1)
        dpdn=dpdn1+(tt1-utot1)/(utot-utot1)*(dpdn-dpdn1)
        dpdt=dpdt1+(tt1-utot1)/(utot-utot1)*(dpdt-dpdt1)
        a=ap1+(tt1-utot1)/(utot-utot1)*(a-ap1)
        xh=xh1+(tt1-utot1)/(utot-utot1)*(xh-xh1)
        stot=stot1+(tt1-utot1)/(utot-utot1)*(stot-stot1)
        xprot=xprot1+(tt1-utot1)/(utot-utot1)*(xprot-xprot1)
        xnut=xnut1+(tt1-utot1)/(utot-utot1)*(xnut-xnut1)
        xalfa=xalfa1+(tt1-utot1)/(utot-utot1)*(xalfa-xalfa1)
        x=xpr1+(tt1-utot1)/(utot-utot1)*(x-xpr1)
        mun=mun1+(tt1-utot1)/(utot-utot1)*(mun-mun1)
        muprot=mup1+(tt1-utot1)/(utot-utot1)*(muprot-mup1)
        mualfa=mualfa1+(tt1-utot1)/(utot-utot1)*(mualfa-mualfa1)
        musube=musube1+(tt1-utot1)/(utot-utot1)*(musube-musube1)
        dudn=dudn1+(tt1-utot1)/(utot-utot1)*(dudn-dudn1)
        dudt=dudt1+(tt1-utot1)/(utot-utot1)*(dudt-dudt1)
        demudy=demudy1+(tt1-utot1)/(utot-utot1)*(demudy-demudy1)

        utot=tt1
        eosflg=5
        forflg=0
        iflag=2
        else if((iflg1.eq.2).and.(eosflg.eq.4))then
        inpvar(1)=inpvar(1)-delt*1.d1
        INPVAR(2)=1.55d-1   
        INPVAR(3)= -1.5d+1 
        INPVAR(4)=-1.d+1 
        p_prev=ipprev1
        CALL INVEOS(INPVAR,T_OLD,YE,BRYDNS,IFLAG,EOSFLG,
     1                  FORFLG,SF,XPREV,P_PREV,utot,gam_s,
     1                  a,ptot,xh)
        if(xh.lt.1.d-10) a=0. 
         gam_s1=gam_s
         ptot1=ptot
         dpdn1=dpdn
         dpdt1=dpdt
         utot1=utot
         ap1=a
         xh1=xh
         stot1=stot
         xprot1=xprot
         xnut1=xnut
         xalfa1=xalfa
         xpr1=x
         mun1=mun
         mup1=muprot
         mualfa1=mualfa
         musube1=musube
         dudn1=dudn
         dudt1=dudt
         demudy1=demudy

        inpvar(1)=inpvar(1)+delt*1.d1
        INPVAR(2)=  1.55d-1 
        INPVAR(3)=   -1.5D+1
        INPVAR(4)=    -1.D+1
        p_prev=brydns*ye
        CALL INVEOS(INPVAR,T_OLD,YE,BRYDNS,IFLAG,EOSFLG,
     1                  FORFLG,SF,XPREV,P_PREV,utot,gam_s,
     1                  a,ptot,xh)

        if(xh.lt.1.d-10) a=0. 
        gam_s=gam_s1+(tt1-utot1)/(utot-utot1)*(gam_s-gam_s1)
        ptot=ptot1+(tt1-utot1)/(utot-utot1)*(ptot-ptot1)
        dpdn=dpdn1+(tt1-utot1)/(utot-utot1)*(dpdn-dpdn1)
        dpdt=dpdt1+(tt1-utot1)/(utot-utot1)*(dpdt-dpdt1)
        a=ap1+(tt1-utot1)/(utot-utot1)*(a-ap1)
        xh=xh1+(tt1-utot1)/(utot-utot1)*(xh-xh1)
        stot=stot1+(tt1-utot1)/(utot-utot1)*(stot-stot1)
        xprot=xprot1+(tt1-utot1)/(utot-utot1)*(xprot-xprot1)
        xnut=xnut1+(tt1-utot1)/(utot-utot1)*(xnut-xnut1)
        xalfa=xalfa1+(tt1-utot1)/(utot-utot1)*(xalfa-xalfa1)
        x=xpr1+(tt1-utot1)/(utot-utot1)*(x-xpr1)
        mun=mun1+(tt1-utot1)/(utot-utot1)*(mun-mun1)
        muprot=mup1+(tt1-utot1)/(utot-utot1)*(muprot-mup1)
        mualfa=mualfa1+(tt1-utot1)/(utot-utot1)*(mualfa-mualfa1)
        musube=musube1+(tt1-utot1)/(utot-utot1)*(musube-musube1)
        dudn=dudn1+(tt1-utot1)/(utot-utot1)*(dudn-dudn1)
        dudt=dudt1+(tt1-utot1)/(utot-utot1)*(dudt-dudt1)
        demudy=demudy1+(tt1-utot1)/(utot-utot1)*(demudy-demudy1)

        utot=tt1
        eosflg=5
        forflg=0
        iflag=2
        else
        forflg=1
        eosflg=2
        INPVAR(2)=iinpv2   
        INPVAR(3)= iinpv3 
        INPVAR(4)= iinpv4
        p_prev=ipprev1
        CALL INVEOS(INPVAR,T_OLD,YE,BRYDNS,IFLAG,EOSFLG,
     1                  FORFLG,SF,XPREV,P_PREV,utot,gam_s,
     1                  a,ptot,xh)
        if(xh.lt.1.d-10) a=0. 
         gam_s1=gam_s
         ptot1=ptot
         dpdn1=dpdn
         dpdt1=dpdt
         utot1=utot
         ap1=a
         xh1=xh
         stot1=stot
         xprot1=xprot
         xnut1=xnut
         xalfa1=xalfa
         xpr1=x
         mun1=mun
         mup1=muprot
         mualfa1=mualfa
         musube1=musube
         dudn1=dudn
         dudt1=dudt
         demudy1=demudy

         forflg=1
            eosflg=3
        INPVAR(2)=  1.55d-1 
        INPVAR(3)=   -1.5D+1
        INPVAR(4)=    -1.D+1
        p_prev=brydns*ye
        CALL INVEOS(INPVAR,T_OLD,YE,BRYDNS,IFLAG,EOSFLG,
     1                  FORFLG,SF,XPREV,P_PREV,utot,gam_s,
     1                  a,ptot,xh)

        if(xh.lt.1.d-10) a=0. 
        gam_s=gam_s1+(tt1-utot1)/(utot-utot1)*(gam_s-gam_s1)
        ptot=ptot1+(tt1-utot1)/(utot-utot1)*(ptot-ptot1)
        dpdn=dpdn1+(tt1-utot1)/(utot-utot1)*(dpdn-dpdn1)
        dpdt=dpdt1+(tt1-utot1)/(utot-utot1)*(dpdt-dpdt1)
        a=ap1+(tt1-utot1)/(utot-utot1)*(a-ap1)
        xh=xh1+(tt1-utot1)/(utot-utot1)*(xh-xh1)
        stot=stot1+(tt1-utot1)/(utot-utot1)*(stot-stot1)
        xprot=xprot1+(tt1-utot1)/(utot-utot1)*(xprot-xprot1)
        xnut=xnut1+(tt1-utot1)/(utot-utot1)*(xnut-xnut1)
        xalfa=xalfa1+(tt1-utot1)/(utot-utot1)*(xalfa-xalfa1)
        x=xpr1+(tt1-utot1)/(utot-utot1)*(x-xpr1)
        mun=mun1+(tt1-utot1)/(utot-utot1)*(mun-mun1)
        muprot=mup1+(tt1-utot1)/(utot-utot1)*(muprot-mup1)
        mualfa=mualfa1+(tt1-utot1)/(utot-utot1)*(mualfa-mualfa1)
        musube=musube1+(tt1-utot1)/(utot-utot1)*(musube-musube1)
        dudn=dudn1+(tt1-utot1)/(utot-utot1)*(dudn-dudn1)
        dudt=dudt1+(tt1-utot1)/(utot-utot1)*(dudt-dudt1)
        demudy=demudy1+(tt1-utot1)/(utot-utot1)*(demudy-demudy1)

        utot=tt1
        eosflg=5
        forflg=0
        iflag=2
        end if

54        if(xh.lt.1.d-10) a=0.
         eosflgr(ikk)=eosflg
         p=ptot*6.673d-8*1.602d0/2.997924581d0**4*1.d3
         if((gam_s*ptot/brydns).lt.0)write(*,*)gam_s,sf,ikk,t_old
         dpdrh=dpdn/((939.5731d0+938.2796d0)/2.d0)
	 dpdu=t_old*dpdt**2/ptot/dudt*6.673d-8*1.602d0
     1        /2.997924581d0**4*1.d3*((939.5731d0+938.2796d0)/2.d0)
	 if(inew.eq.1)then
	 cs=dsqrt(gam_s*ptot/brydns/((939.5731d0+938.2796d0)/2.d0))
	 else
	 cs=dsqrt((dpdrh+p/rho**2*dpdu)/(1.+u+p/rho))
	 end if
         g=gam_s
         stotr=stot
	 xprotr=xprot
	 xnutr=xnut
	 xalfar=xalfa
	 xhr=xh
	 ar=a
	 xr=x
	 munr=mun
	 mupr=muprot
	 mualfar=mualfa
	 musuber=musube
	 dpdnr=dpdn
	 dpdtr=dpdt
	 dudnr=dudn
	 dudtr=dudt
	 demudyr=demudy

c        if(eosflg.ne.2)then 
c        write(*,*)eosflg
c        end if
         end if 
      end if
c     end polytropE eos ************************************************




c     salpeter & zapolski eos ******************************************

      if (peos(1).eq.2.) then

          zat=peos(3)
          vmue=peos(4)
          unitfac= 10000.*(10./(7.2301493*vmue))**(1./3.)

          if (rho.eq.0.d0) then

              p=0.
              cs     = 0.d0
              dpdrh = 0.d0
              dpdu   = 0.d0

          else

              xn = unitfac*(rho)**(1./3.)
              s = dsqrt(1.+xn**2)
              f = s*xn*(2.*xn**2-3.)+3.*dlog(xn+s)
              g1 = 8.*xn**3*(s-1.)-f
              d = (4.9589d0*g1-1.3576d-1*xn**4*(zat*zat)**(1./3.)-
     &            5.3095d-4*s*xn**3*zat**(4./3.))* 1.d-17          !units 10**-27
              u1=d/rho
              p = (4.9589d0*f-4.525325d-2*xn**4*(zat*zat)**(1./3.)-
     1            1.76987d-4*xn**5*zat**(4./3.)/s ) * 1.d-17
              dsx = xn/s
              dfx = s*(2.*xn**2-3.)+4.*s*xn**2+xn*dsx*(2.*xn**2-3.)+
     1          3.*(1.+dsx)/(xn+s)
              dpx = ( 4.9589d0*dfx-1.81013d-1*(zat*zat)**(1./3.)*xn**3+
     1            8.84935d-4*zat**(4./3.)*xn**4/s+1.7696d-4*zat**(4./3.)*
     1            xn**5*dsx/s**2 ) * 1.d-17
              dd0x = 3.*rho/xn
              dpdrh = dpx/dd0x
              dpdu   = 0.
              g2 = (rho/p)*dpdrh

              if(inew.eq.0)then

                  cs    = dsqrt(g2*p/(rho*(1.+u)+p))

              else

                  cs    = dsqrt(g2*p/(rho))

              end if

          end if

      end if

c     end salpeter and zapolski eos ************************************
 
c     polytrope eos ****************************************************

      if (peos(1).eq.1.) then

          if (rho.eq.0.d0) then

              p      = 0.
              g2      = 0.
              cs     = 0.d0
              dpdrh = 0.d0
              dpdu   = 0.d0

          else

              rhob   = peos(5)
              xb     = dlog10(rhob)
              sb     = peos(6)
              cc     = 1.0
              x2     = xb + cc*(dsqrt(1.+sb**2)-1.)/sb**2
              x1     = x2-cc
              rho1   = 10.**x1
              rho2   = 10.**x2

              if (rho.le.rho1) then

                  g2      = peos(2)
                  gam1   = g2-1.
                  dgdrho = 0.

              else if (rho.le.rho2) then

                  g2      = peos(2) + cc*dsqrt(1.+sb**2)/sb-
     1                     dsqrt(cc**2*(1.+sb**2)/sb**2-(dlog10(rho/rho1))**2)
                  gam1   = g2-1.
                  dgdrho = dlog10(2.718d0)*dlog10(rho/rho1)/rho/
     1                     dsqrt((sb**2+1.)*cc**2/sb**2-(dlog10(rho/rho1))**2)

              else if (rho.gt.rho2) then

                  g2      = peos(2)+sb*dlog10(rho/rhob)
                  gam1   = g2-1.
                  dgdrho = sb*dlog10(2.718d0)/rho

              end if
 
              dpdrh = (gam1+rho*dgdrho)*u
              dpdu   = gam1*rho
 
c             if (rho.le.rhob) then
c                 g      = peos(2)
c                 gam1   = g - 1.
c                 dpdrh = gam1*u
c                 dpdu   = gam1*rho
c             else
c                 g      = peos(2) + sb*dlog10(rho/rhob)
c                 gam1   = g - 1.
c                 dpdrh = gam1*u + sb*dlog10(2.718d0)*u
c                 dpdu   = gam1*rho
c             end if
 
              p  = gam1*rho*u

              if(inew.eq.0)then

                  cs = dsqrt((dpdrh+p/rho**2*dpdu)/(1.+u+p/rho))

              else

                  cs = dsqrt(g2*(g2-1)*u)

              end if
 
          end if

      end if

c     end polytrope eos ************************************************
 
 
c     p=0 eos **********************************************************

      if (peos(1).eq.0.) then

          p      = 0.d0
          g2      = 0.d0
          cs     = 0.d0
          dpdrh  = 0.d0
          dpdu   = 0.d0

      end if

c     end p=0 eos ******************************************************
 
      return

      end
 
c     ******************************************************************
      subroutine getden(ns,rho,vel,dens,x,k,inew,ievol)
c     ******************************************************************
 
      implicit        none
      integer         nmax,inew,ievol
      parameter       (nmax=2000)
      integer         ns
      doubleprecision rho(-2:nmax),vel(-2:nmax),dens(-2:nmax),
     1                x(-2:nmax)
      integer         i,k
 
      if(inew.eq.0)then

          do 10 i=0,ns

              dens(i) = rho(i)/dsqrt(1.d0-vel(i)**2)

   10     continue

          if(ievol.eq.2)then 

              do  i=1,ns

                  dens(i) = rho(i)/dsqrt(1.d0-vel(i)**2)*x(i-k)

              end do 

          end if

      else
 
          do i=0,ns
 
              dens(i)=rho(i)
 
          end do
 
      end if
 
      return

      end
 
c     ******************************************************************
      subroutine getfd(ns,densm,densp,velm,velp,q1,fd,itest,inew,icoor)
c     ******************************************************************
 
      implicit        none
      integer         nmax,itest,inew,icoor
      parameter       (nmax=2000)
      integer         ns
      doubleprecision densm(-2:nmax),densp(-2:nmax),
     1                velm(-2:nmax),velp(-2:nmax),
     1                q1(-2:nmax),fd(-2:nmax)
      integer         i
      doubleprecision rad(-2:nmax),radm(-2:nmax),x(-2:nmax),
     1                xm(-2:nmax),alpha(-2:nmax),
     1                alpham(-2:nmax),m(-2:nmax),eto(-2:nmax),
     1                mm(-2:nmax),mdn(-2:nmax),mn(-2:nmax),
     1                dxdr(-2:nmax),dalphadr(-2:nmax)
      common /grid/   rad,radm,x,xm,alpha,alpham,m,mm,mdn,mn,eto,
     1                dxdr,dalphadr
 
      if((icoor.eq.1).and.(itest.eq.1))then
 
          do 10 i=0,ns

              fd(i) = (densp(i)  *velp(i)  +
     1                densm(i+1)*velm(i+1)-q1(i))/2.d0
   10     continue

      elseif((icoor.eq.1).and.((itest.eq.2).or.(itest.eq.3)))then
 
          do 50 i=1,ns-1

              fd(i) = alpham(i)/xm(i)*(densp(i)  *velp(i)  +
     1                densm(i+1)*velm(i+1)-q1(i))/2.d0

   50     continue
 
 
      elseif((icoor.eq.3).and.((itest.eq.2).or.(itest.eq.3)))then
 
          do  i=1,ns-1

              fd(i) = alpham(i)/xm(i)*radm(i)**2*(densp(i)  *velp(i)  +
     1                           densm(i+1)*velm(i+1)-q1(i))/2.d0

          end do
 
      else if((itest.eq.0).and.(inew.eq.0))then
 
          do 40 i=0,ns

              fd(i) = alpham(i)/xm(i)*radm(i)**2*(densp(i)  *velp(i)  +
     1                           densm(i+1)*velm(i+1)-q1(i))/2.d0

 40       continue
 
      else if(icoor.eq.2)then
 
          do 20 i=0,ns

              fd(i) = radm(i)*(densp(i)  *velp(i)  +
     1                densm(i+1)*velm(i+1)-q1(i))/2.d0

   20     continue
 
      else if(icoor.eq.3)then
 
          do 30 i=0,ns

              fd(i) = (densp(i)  *velp(i)  +
     1                densm(i+1)*velm(i+1)-q1(i))/2.d0*radm(i)**2

   30     continue
 
      end if
 
      return

      end
 
c     ******************************************************************
      subroutine getfy(ns,yem,yep,fd,fy)
c     ******************************************************************

      implicit none
      integer nmax
      parameter (nmax=2000)
      integer ns
      doubleprecision yem(-2:nmax),yep(-2:nmax),
     &                fy(-2:nmax),fd(-2:nmax)
      integer i

      do 10 i=0,ns
        if(fd(i).gt.0.d0)then
           fy(i)=yep(i)*fd(i)
        else if(fd(i).lt.0.d0)then
           fy(i)=yem(i+1)*fd(i)
        else
           fy(i)=0.d0
        end if
10    continue

      return
      end
 
c     ******************************************************************
      subroutine getfm(ns,momenm,momenp,velm,velp,pm,pp,q2,
     1 fm,itest,inew,icoor)
c     ******************************************************************
 
      implicit        none
      integer         nmax,itest,inew
      parameter       (nmax=2000)
      integer         ns,icoor
      doubleprecision momenm(-2:nmax),momenp(-2:nmax),
     1                velm(-2:nmax),velp(-2:nmax),
     1                pm(-2:nmax),pp(-2:nmax),q2(-2:nmax),fm(-2:nmax)
      integer i
      doubleprecision rad(-2:nmax),radm(-2:nmax),
     1                x(-2:nmax),xm(-2:nmax),alpha(-2:nmax),
     1                alpham(-2:nmax),m(-2:nmax),eto(-2:nmax),
     1                mm(-2:nmax),mdn(-2:nmax),mn(-2:nmax),
     1                dxdr(-2:nmax),dalphadr(-2:nmax)
      common /grid/   rad,radm,x,xm,alpha,alpham,m,mm,mdn,mn,eto,
     1                dxdr,dalphadr
 
      if((icoor.eq.1).and.(itest.eq.1))then
 
          do 10 i=0,ns

              fm(i) = (momenp(i)
     1                *velp(i)  + pp(i)   +
     1                momenm(i+1)*velm(i+1)+ pm(i+1) -
     1                q2(i))/2.d0

   10     continue

      elseif((icoor.eq.1).and.((itest.eq.2).or.(itest.eq.3)))then

 
          do 60 i=1,ns-1

              fm(i) = alpham(i)/xm(i)*(momenp(i)
     1                *velp(i)  + pp(i)   +
     1                momenm(i+1)*velm(i+1)+ pm(i+1) -
     1                q2(i))/2.d0

   60     continue
 
      elseif((icoor.eq.3).and.((itest.eq.2).or.(itest.eq.3)))then
 
          do  i=1,ns-1

              fm(i) = alpham(i)/xm(i)*radm(i)**2*(momenp(i)
     1                *velp(i)  + pp(i)   +
     1                momenm(i+1)*velm(i+1)+ pm(i+1) -
     1                q2(i))/2.d0

          end do
 
      else if((itest.eq.0).and.(inew.eq.0))then
 
          do 40 i=0,ns

              fm(i) = alpham(i)/xm(i)*radm(i)**2*(momenp(i)
     1                *velp(i)  + pp(i)   +
     1                momenm(i+1)*velm(i+1)+ pm(i+1) -
     1                q2(i))/2.d0

 40       continue
 
      else if(icoor.eq.2)then
 
          do 20 i=0,ns

              fm(i) = radm(i)*(momenp(i)
     1                *velp(i)  + pp(i)   +
     1                momenm(i+1)*velm(i+1)+ pm(i+1) -
     1                q2(i))/2.d0

   20     continue
 
      else if(icoor.eq.3)then
 
          do 30 i=0,ns

              fm(i) = (momenp(i)
     1                *velp(i)  + pp(i)   +
     1                momenm(i+1)*velm(i+1)+ pm(i+1) -
     1                q2(i))/2.d0*radm(i)**2

   30     continue
 
      end if
 
      return

      end
 
c     ******************************************************************
      subroutine getft(ns,momenm,momenp,tauldm,tauldp,densm,densp,velm,
     1      velp,pm,pp,q3,ft,itest,inew,icoor)
c     ******************************************************************
 
      implicit        none
      integer         nmax,inew
      parameter       (nmax=2000)
      integer         ns,itest,icoor
      doubleprecision momenm(-2:nmax),momenp(-2:nmax),densm(-2:nmax),
     1                densp(-2:nmax),velm(-2:nmax),velp(-2:nmax),
     1                q3(-2:nmax),ft(-2:nmax),tauldm(-2:nmax),
     1                tauldp(-2:nmax),pp(-2:nmax),pm(-2:nmax)
      integer         i
      doubleprecision rad(-2:nmax),radm(-2:nmax),
     1                x(-2:nmax),xm(-2:nmax),alpha(-2:nmax),
     1                alpham(-2:nmax),m(-2:nmax),eto(-2:nmax),
     1                mm(-2:nmax),mdn(-2:nmax),mn(-2:nmax),
     1                dxdr(-2:nmax),dalphadr(-2:nmax)
      common /grid/   rad,radm,x,xm,alpha,alpham,m,mm,mdn,mn,eto,
     1                dxdr,dalphadr
 
      if((icoor.eq.1).and.(itest.eq.1))then
 
          do 10 i=0,ns

              ft(i) = (momenp(i)  -densp(i)
     1                *velp(i)  +
     1                momenm(i+1)-densm(i+1)*velm(i+1)-
     1                q3(i))/2.d0

10        continue

      elseif((icoor.eq.1).and.((itest.eq.2).or.(itest.eq.3)))then
 
          do 70 i=1,ns-1

              ft(i) = alpham(i)/xm(i)*(momenp(i)  -densp(i)
     1                *velp(i)  +
     1                momenm(i+1)-densm(i+1)*velm(i+1)-
     1                q3(i))/2.d0

 70       continue
 
      elseif((icoor.eq.3).and.((itest.eq.2).or.(itest.eq.3)))then
 
          do  i=1,ns-1

              ft(i) = alpham(i)/xm(i)*radm(i)**2*(momenp(i)  -densp(i)
     1                *velp(i)  +
     1                momenm(i+1)-densm(i+1)*velm(i+1)-
     1                q3(i))/2.d0

          end do 
      else if((itest.eq.0).and.(inew.eq.0))then
 
 
          do 50 i=0,ns

              ft(i) = alpham(i)/xm(i)*radm(i)**2*(momenp(i) -densp(i)
     1                *velp(i)+ momenm(i+1)-densm(i+1)*velm(i+1)-
     1                q3(i))/2.d0

 50       continue
 
      else if(icoor.eq.2)then
 
          do 30 i=0,ns

              ft(i) = radm(i)*(momenp(i)  -densp(i)
     1                *velp(i)  +
     1                momenm(i+1)-densm(i+1)*velm(i+1)-
     1                q3(i))/2.d0

 30       continue
 
      else if(icoor.eq.3)then
 
          do 40 i=0,ns

              ft(i) = ((tauldp(i) +pp(i))*velp(i)  +
     1                (tauldm(i+1)+pm(i+1))*velm(i+1)-
     1                q3(i))/2.d0*radm(i)**2

 40       continue
 
 
      end if
 
      return

      end
 
c     ******************************************************************
      subroutine getmom(ns,rho,vel,u,p,momen,inew,ievol)
c     ******************************************************************
 
      implicit        none
      integer         nmax
      parameter       (nmax=2000)
      integer         ns,inew,ievol
      doubleprecision rho(-2:nmax),vel(-2:nmax),
     1                u(-2:nmax),p(-2:nmax),momen(-2:nmax)
      integer         i
 
      if(inew.eq.0)then
 
          do 10 i=0,ns
 
              if (rho(i).gt.0.) then
 
                  momen(i) = rho(i)*(1.d0+u(i)+p(i)/rho(i))/(1.d0-vel(i)**2)*
     1                       vel(i)
 
              else
 
                  momen(i) = 0.d0
 
              end if
 
   10     continue
 
      else
 
          do i=0,ns
 
              if (rho(i).gt.0.) then
 
                  momen(i)=rho(i)*vel(i)
 
              else
 
                  momen(i)=0.d0
 
              end if
 
          end do
 
      end if
 
      return

      end
 
c     ******************************************************************
      subroutine getsd(n,dens,vel,p,sd,itest,inew,icoor,ievol)
c     ******************************************************************
 
      implicit        none
      integer         nmax,itest,inew,icoor,ievol
      parameter       (nmax = 2000)
      doubleprecision pi
      parameter       (pi = 3.141592653589793238d0)
      integer         n
      doubleprecision dens(-2:nmax),vel(-2:nmax),p(-2:nmax),sd(-2:nmax)
      integer         i
      doubleprecision rad(-2:nmax),radm(-2:nmax),x(-2:nmax),
     1                xm(-2:nmax),alpha(-2:nmax),
     1                alpham(-2:nmax),m(-2:nmax),eto(-2:nmax),
     1                mm(-2:nmax),mdn(-2:nmax),mn(-2:nmax),
     1                dxdr(-2:nmax),dalphadr(-2:nmax)
      common /grid/   rad,radm,x,xm,alpha,alpham,m,mm,mdn,mn,eto,
     1                dxdr,dalphadr
 
      if(itest.eq.1)then
 
          do 10 i=1,n

              sd(i) =0.d0

 10       continue
 
      elseif((itest.eq.2).or.(itest.eq.3))then
 
          if(ievol.eq.0)then

              do 20 i=1,n

                  sd(i) = -alpha(i)*dens(i)*vel(i)*(2.d0*x(i)+rad(i)*dxdr(i))/
     &                    x(i)**2/rad(i)

 20           continue

          else

              do i=1,n

                  sd(i)=0.d0

              end do

          end if
       
      else
 
          if(inew.eq.0)then

              if(ievol.eq.1)then

                  do i=1,n

                      sd(i) = alpha(i)*dens(i)*vel(i)*
     1                        (4.d0*pi*rad(i)*p(i)*x(i) +
     1                        x(i)*m(i)/rad(i)**2 )

                  end do

              else

                  do i=1,n

                      sd(i)=0.d0

                  end do

              end if
 
          else
 
              do i=1,n

                  sd(i)=0.d0

              end do
 
          end if
 
      end if

      return

      end
                 
c     ******************************************************************
      subroutine getsy(n,dens,vel,p,cye,told,sy,itest,inew,icoor,ievol)
c     ******************************************************************

      implicit        none
      integer         nmax,itest,inew,icoor,ievol
      parameter       (nmax = 2000)
      doubleprecision pi
      parameter       (pi = 3.141592653589793238d0)
      integer         n
      doubleprecision dens(-2:nmax),vel(-2:nmax),p(-2:nmax),sy(-2:nmax)
      integer         i
      doubleprecision rad(-2:nmax),radm(-2:nmax),x(-2:nmax),
     1                xm(-2:nmax),alpha(-2:nmax),told(-2:nmax),
     1                alpham(-2:nmax),m(-2:nmax),eto(-2:nmax),
     1                mm(-2:nmax),mdn(-2:nmax),mn(-2:nmax),rrr(-2:nmax),
     1                dxdr(-2:nmax),dalphadr(-2:nmax),cye(-2:nmax)
      common /grid/   rad,radm,x,xm,alpha,alpham,m,mm,mdn,mn,eto,
     1                dxdr,dalphadr

c      call dye(told,rrr)
c       write(27,*)rrr(1)

      if(itest.eq.1)then

          do 10 i=1,n

              sy(i) =0.d0

 10       continue

      elseif((itest.eq.2).or.(itest.eq.3))then

          if(ievol.eq.0)then

              do 20 i=1,n

                  sy(i) = -alpha(i)*dens(i)*vel(i)*(2.d0*x(i)+rad(i)*dxdr(i))/
     &                    x(i)**2/rad(i)

 20           continue

          else

              do i=1,n

                  sy(i)=0.d0

              end do

          end if

      else

          if(inew.eq.0)then

              if(ievol.eq.1)then

                  do i=1,n

                      sy(i) =alpha(i)*dens(i)*vel(i)*
     1                        (4.d0*pi*rad(i)*p(i)*x(i) +
     1                        x(i)*m(i)/rad(i)**2 )

                  end do

              else

                  do i=1,n
c                      write(27,*)rrr(i),i 
                      sy(i)=0.d0

                  end do

              end if

          else

              do i=1,n

                  sy(i)=0.d0

              end do

          end if

      end if

      return

      end
                 
c     ******************************************************************
      subroutine getsm(n,momen,vel,tauld,dens,p,sm,itest,inew,icoor,
     1                 ievol)
c     ******************************************************************
 
      implicit        none
      integer         nmax,itest,inew,icoor,ievol
      parameter       (nmax = 2000)
      doubleprecision pi
      parameter       (pi = 3.141592653589793238d0)
      integer         n
      doubleprecision momen(-2:nmax),vel(-2:nmax),
     1                tauld(-2:nmax),dens(-2:nmax),
     1                p(-2:nmax),sm(-2:nmax)
      integer         i
      doubleprecision rad(-2:nmax),radm(-2:nmax),
     1                x(-2:nmax),xm(-2:nmax),alpha(-2:nmax),
     1                alpham(-2:nmax),m(-2:nmax),eto(-2:nmax),
     1                mm(-2:nmax),mdn(-2:nmax),mn(-2:nmax),
     1                dxdr(-2:nmax),dalphadr(-2:nmax)
      common /grid/   rad,radm,x,xm,alpha,alpham,m,mm,mdn,mn,eto,
     1                dxdr,dalphadr
 
      if(itest.eq.0)then
 
          if(inew.eq.0)then
 
              do i=1,n

                  sm(i) = (momen(i)*vel(i)-tauld(i)-dens(i))*
     1                    (8.d0*pi*rad(i)*alpha(i)*x(i)*p(i) +
     1                    alpha(i)*x(i)*m(i)/rad(i)**2) +
     1                    alpha(i)*x(i)*m(i)*p(i)/rad(i)**2 +
     1                    2.d0*alpha(i)*p(i)/x(i)/rad(i)

              end do
 
          else
 
              do i=1,n

                  sm(i) =-dens(i)*m(i)/rad(i)**2+2.d0*p(i)/rad(i)

              end do
 
          end if
 
       elseif((icoor.eq.1).and.(itest.eq.1))then
 
           do 10 i=1,n

               sm(i) =   0.d0

 10        continue
 
       elseif((icoor.eq.1).and.((itest.eq.2).or.(itest.eq.3)))then

           if(ievol.eq.0)then

               do 30 i=1,n

                   sm(i) = -(tauld(i)+dens(i))*dalphadr(i)/x(i)-
     &             alpha(i)*(momen(i)*vel(i)+p(i))*dxdr(i)/x(i)**2-
     &             2.d0*alpha(i)*momen(i)*vel(i)/x(i)/rad(i)

30             continue
 
           else

               do  i=1,n

                   sm(i) = -(tauld(i)+dens(i))*dalphadr(i)/x(i)-
     &             alpha(i)*(momen(i)*vel(i)+p(i))*dxdr(i)/x(i)**2+
     &             2.d0*alpha(i)*p(i)/x(i)/rad(i)

               end do
           end if
       elseif(icoor.eq.2)then
 
           do 20 i=1,n

               sm(i) =   1.d0*p(i)/rad(i)

 20        continue
 
       elseif(icoor.eq.3)then
 
           do 40 i=1,n

           sm(i) =   2.d0*p(i)/rad(i)

 40        continue
 
      end if
 
      return

      end
 
c     ******************************************************************
      subroutine getst(n,momen,dens,p,vel,st,itest,inew,icoor,ievol)
c     ******************************************************************
 
      implicit        none
      integer         nmax,itest,inew,icoor,ievol
      parameter       (nmax = 2000)
      doubleprecision pi
      parameter       (pi = 3.141592653589793238d0)
      integer         n
      doubleprecision momen(-2:nmax),dens(-2:nmax),p(-2:nmax),
     1                vel(-2:nmax),st(-2:nmax)
      integer         i
      doubleprecision rad(-2:nmax),radm(-2:nmax),
     1                x(-2:nmax),xm(-2:nmax),alpha(-2:nmax),
     1                alpham(-2:nmax),m(-2:nmax),eto(-2:nmax),
     1                mm(-2:nmax),mdn(-2:nmax),mn(-2:nmax),
     1                dxdr(-2:nmax),dalphadr(-2:nmax)
      common /grid/   rad,radm,x,xm,alpha,alpham,m,mm,mdn,mn,eto,
     1                dxdr,dalphadr
 
      if (itest.eq.0)then
 
          if(inew.eq.0)then

              if(ievol.eq.1)then 

                  do i=1,n

                      st(i) = -4.d0*pi*alpha(i)*rad(i)*x(i)*dens(i)*vel(i)*p(i) -
     1                        alpha(i)*x(i)*m(i)*dens(i)*vel(i)/rad(i)**2

                  end do

              else

                  do i=1,n

                      st(i)=0.d0

                  end do 

              end if

          else

              if(ievol.eq.1)then

                  do i=1,n

                      st(i)= -dens(i)*vel(i)*m(i)/
     &                       rad(i)**2

                  end do

              else

                  do i=1,n

                      st(i)=0.d0 

                  end do

              end if

          end if
 
      elseif(itest.eq.1)then
 
          do i=1,n

              st(i)=0.d0

          end do
 
      elseif((itest.eq.2).or.(itest.eq.3))then

          if(ievol.eq.0)then

              do 30 i=1,n

                  st(i) = -momen(i)*dalphadr(i)/x(i)-
     &                    alpha(i)*(momen(i)-dens(i)*vel(i))/x(i)**2/rad(i)*
     &                    (2.d0*x(i)+rad(i)*dxdr(i))

30            continue

          else 

              do  i=1,n

                  st(i) =0.d0 

              end do

          end if 

      end if
 
      return

      end
 
c     ******************************************************************
      subroutine gettau(ns,rho,vel,u,p,tauld,x,mm,radm,k,inew,ievol)
c     ******************************************************************
 
      implicit        none
      integer         nmax,inew,ievol
      parameter       (nmax=2000)
      integer         ns
      doubleprecision rho(-2:nmax),vel(-2:nmax),u(-2:nmax),
     1                p(-2:nmax),tauld(-2:nmax),x(-2:nmax),
     1                mm(-2:nmax),radm(-2:nmax)
      integer         i,k
 
      if(inew.eq.0)then
 
          do 10 i=0,ns

              if (rho(i).gt.0.) then

                  tauld(i) = rho(i)*(1.d0+u(i)+p(i)/rho(i))/(1.d0-vel(i)**2)-
     1                       p(i)-rho(i)/dsqrt(1.d0-vel(i)**2)

                  if(ievol.eq.2)then

                      if(i.eq.0)goto 10

                      tauld(i) = rho(i)*(1.d0+u(i)+p(i)/rho(i))/(1.d0-vel(i)**2)-
     1                               p(i)-rho(i)/dsqrt(1.d0-vel(i)**2)*x(i-k)

                  end if

              else

                  tauld(i) = 0.d0

              end if
 
   10     continue
 
      else

          if(ievol.eq.1)then
 
              do i=0,ns
 
                  tauld(i)=rho(i)*(u(i)+vel(i)**2/2.d+0)
 
              end do
             
          elseif(ievol.eq.2)then

              do i=1,ns

                   if(radm(i-k).eq.0)goto 20 

                   tauld(i)=rho(i)*(u(i)+vel(i)**2/2.d+0-mm(i-k)/radm(i-k))

20            end do

          end if
 
      end if
 
      return

      end
 
c     ******************************************************************
      subroutine getvf(ns,op,r,rye,m,e,vel,rho,u,p,dpdrh,dpdu,cs,g,x1,ievol,cye,t_old,p_prev1)
c     ******************************************************************
 
      implicit        none
      integer         nmax,itest,inew,icoor,ievol
      parameter       (nmax=2000)
      integer         ns
      doubleprecision op(-2:nmax),r(-2:nmax),m(-2:nmax),e(-2:nmax),
     1                vel(-2:nmax),x(-2:nmax),x1(-2:nmax),rye(-2:nmax),
     1                rho(-2:nmax),u(-2:nmax),p(-2:nmax),dpdrh(-2:nmax),
     1                dpdu(-2:nmax),cs(-2:nmax),g(-2:nmax),cye(-2:nmax),t_old(-2:nmax),p_prev1(-2:nmax)
      integer         i
      doubleprecision vvel,ww,fp,dfdp,errp,tol
      doubleprecision rrho,uu,pp,ddpdrh,ddpdu,gg,ccs
      doubleprecision dthfac
      integer         evolm, bounh, meth,icr
      doubleprecision peos(7),parh(3)
      common /par/    dthfac,peos,parh,evolm,bounh,meth,itest,inew,icoor
 
      double precision rrs(-2:nmax),rxp(-2:nmax),rxn(-2:nmax),rxalfa(-2:nmax),
     1      rxh(-2:nmax),rra(-2:nmax),rrx(-2:nmax),rmun(-2:nmax),rmup(-2:nmax),
     1 rmua(-2:nmax),rmue(-2:nmax),rdpdn(-2:nmax),rdpdt(-2:nmax),rdudn(-2:nmax),
     1 rdudt(-2:nmax),rdemudy(-2:nmax)
       common/vareos/rrs,rxp,rxn,rxalfa,rxh,rra,rrx,rmun,rmup,rmua,
     1                 rmue,rdpdn,rdpdt,rdudn,rdudt,rdemudy
c     tolerance on the relative error for pressure**********************
      tol = 1.d-8
      icr=0

      if(ievol.eq.2)then

          do i=1,ns

              x(i)=x1(i)

          end do

      else

          do i=1,ns

              x(i)=1.d0

          end do

      end if

      if (peos(1).eq.0.d0) then

          do 3 i=1,ns

              vel(i) = m(i)/(e(i)+r(i))
              ww = 1.d0/dsqrt(1.d0-vel(i)**2)
              rho(i) = r(i)/ww
              u(i)  = (e(i)+r(i))/(r(i)*ww) - 1.d0
              p(i)=0.d0
              cs(i)=0.d0
              g(i)=0.d0
              dpdrh(i)=0.d0
              dpdu(i)=0.d0
              cye(i)=rye(i)/r(i)

    3     continue

      else

          do 10 i=1,ns

              icr=0

              if (r(i).eq.0.d0) then

                  vel(i) = 0.d0
                  rho(i) = 0.d0
                  u(i) = 0.d0
                  p(i) = 0.d0
                  dpdrh(i) = 0.d0
                  dpdu(i) = 0.d0
                  cs(i) = 0.d0
                  op(i) = 0.d0
                  cye(i)=0.d0

              else

                  if (m(i).eq.0.d0) then

                      vel(i) = 0.d0
                      rho(i) = r(i)/x(i)
                      u(i) = (e(i)+r(i)-r(i)/x(i))/rho(i)
                      cye(i)=rye(i)/r(i)

                     if(peos(1).ne.4)then

                         if(u(i).lt.1.d-8)then
c                         write(*,*)i
                             u(i)=1.d-8
c                          write(*,*)u(i),i
                         end if

                      end if

                      call eos(peos,u(i),rho(i),
     1                         p(i),g(i),cs(i),dpdrh(i),dpdu(i),inew,cye(i),t_old(i),p_prev1(i),i
     1                 ,rrs(i),rxp(i),rxn(i),rxalfa(i),rxh(i),rra(i),
     1                 rrx(i),rmun(i),rmup(i),rmua(i),rmue(i),
     1                 rdpdn(i),rdpdt(i),rdudn(i),rdudt(i),rdemudy(i))

                      op(i) = p(i)

                  else

    5             continue

                  if (op(i).eq.0.d0) op(i) = op(i-1)

                      vvel = m(i)/(e(i)+r(i)+op(i))

                      if (dabs(vvel).ge.1.d0) then

                          write(*,*) 'getvf: velocity in cell ', i,' greater
     1                                than 1.'
                          write(*,*) '       dens=', r(i)
                          write(*,*) '      momen=', m(i)
                          write(*,*) '      tauld=', e(i)
                          write(*,*) '       pres=', op(i)
                          vvel=0.99

                      end if

                      ww = 1.d0/dsqrt(1.d0-vvel**2)
                      rrho = r(i)/ww/x(i)
                      uu  = (e(i)+r(i)+op(i)*(1.d0-ww**2))/(r(i)/x(i)*ww) - 1.d0
                      cye(i)=rye(i)/r(i)

                     if(peos(1).ne.4)then

                         if(uu.lt.1.d-8)then
c                         write(*,*)uu,i
                             uu=1.d-8
                         end if

                     end if

                      call eos(peos,uu,rrho,pp,gg,ccs,ddpdrh,ddpdu,inew,cye(i),t_old(i),p_prev1(i),i
     1                 ,rrs(i),rxp(i),rxn(i),rxalfa(i),rxh(i),rra(i),
     1                 rrx(i),rmun(i),rmup(i),rmua(i),rmue(i),
     1                 rdpdn(i),rdpdt(i),rdudn(i),rdudt(i),rdemudy(i))

                      fp =  pp - op(i)
                      dfdp = ddpdrh * r(i)/x(i)*vvel**2*ww/(e(i)+r(i)+op(i)) +
     1                       ddpdu*op(i)*vvel**2*ww**3/(r(i)/x(i)*(e(i)+r(i)+op(i)))
     1                       - 1.d0

                      if (dfdp.ne.0.) then

                          p(i) = op(i)-fp/dfdp

                      else

                          write(*,*) 'getvf: problems with dfdp in cell: ',i
                          p(i) = pp

                      end if
    
                      if(op(i).ne.0.d0)then

                          errp = dabs(1.d0-p(i)/op(i))

                      else

                          errp=tol+1.d0

                      end if

                      if (errp.gt.tol) then

                          op(i) = p(i)
                          icr=icr+1
                          goto 5
                      else

                          vel(i) = m(i)/(e(i)+r(i)+p(i))
                          ww = 1.d0/dsqrt(1.d0-vel(i)**2)
                          rho(i) = r(i)/ww/x(i)
                          cye(i)=rye(i)/r(i)
                          u(i)  = (e(i)+r(i)+p(i)*(1.-ww**2))/(r(i)/x(i)*ww) - 1.d0
                          op(i) = p(i)

                      end if

                     if(peos(1).ne.4)then

                         if(u(i).lt.1.d-8)then
                             u(i)=1.d-8
c                             write(*,*)i
c                         u(i)=1.d-8
                         end if

                     end if

                      call eos(peos,u(i),rho(i),
     1                         p(i),g(i),cs(i),dpdrh(i),dpdu(i),inew,cye(i),t_old(i),p_prev1(i),i
     1                 ,rrs(i),rxp(i),rxn(i),rxalfa(i),rxh(i),rra(i),
     1                 rrx(i),rmun(i),rmup(i),rmua(i),rmue(i),
     1                 rdpdn(i),rdpdt(i),rdudn(i),rdudt(i),rdemudy(i))

                  end if

              end if

   10     continue

      end if
 
 
      return

      end
 
 
 
c     ******************************************************************
      subroutine hydro(dt,irel,ievol,iboun,iriob,t_old,t_oldm,t_oldp,p_prev1)
c     ******************************************************************
 
      implicit        none
      integer         nmax,irel,iboun,iriob
      parameter       (nmax=2000)

      doubleprecision t_oldm(-2:nmax),t_oldp(-2:nmax),t_old(-2:nmax),p_prev1(-2:nmax)

      doubleprecision dt,veli,ein
 
      common/inic/    veli,ein
 
      doubleprecision dens(-2:nmax),momen(-2:nmax),tauld(-2:nmax),rye(-2:nmax)
      common /u/      dens,momen,tauld,rye
 
      doubleprecision fd(-2:nmax),fm(-2:nmax),ft(-2:nmax),fy(-2:nmax)
      common /f/      fd,fm,ft,fy
 
      doubleprecision sd(-2:nmax),sm(-2:nmax),st(-2:nmax),sy(-2:nmax)
      common /s/      sd,sm,st,sy
 
      doubleprecision p(-2:nmax),rho(-2:nmax),enie(-2:nmax),
     1                vel(-2:nmax),enien(-2:nmax),
     1                cs(-2:nmax),dpdrh(-2:nmax),
     1                dpden(-2:nmax),g(-2:nmax),cye(-2:nmax)
      common /v/      p,rho,enie,enien,vel,cs,dpdrh,dpden,g,cye
 
      integer         evolm,bounh,meth,itest,inew,icoor,ievol
      doubleprecision dthfac,peos(7),parh(3)
      common /par/    dthfac,peos,parh,evolm,bounh,meth,itest,inew,icoor
 
      doubleprecision rad(-2:nmax),radm(-2:nmax),x(-2:nmax),
     1                xm(-2:nmax),alpha(-2:nmax),
     1                alpham(-2:nmax),m(-2:nmax),mm(-2:nmax),
     1                mdn(-2:nmax),mn(-2:nmax),eto(-2:nmax),
     1                dxdr(-2:nmax),dalphadr(-2:nmax)
      common /grid/   rad,radm,x,xm,alpha,alpham,m,mm,mdn,mn,eto,
     1                dxdr,dalphadr
 
      integer         n,ns,iter,iapprs,nc
      doubleprecision lenunit,t
      common /iter/   t,lenunit,n,nc,ns,iter
 
      doubleprecision lamb1(-2:nmax),lamb2(-2:nmax),lamb3(-2:nmax)
      common /l/      lamb1,lamb2,lamb3
 
      doubleprecision dhswib,ehswib,vhswib,densib,momenib,tauldib,velib,
     &                wib,rhoib,enieib,pib,gib,csib,dpdrhoib,dpdenieib
      common  /ib/    dhswib,ehswib,vhswib,densib,momenib,tauldib,velib,
     &                wib,rhoib,enieib,pib,gib,csib,dpdrhoib,dpdenieib
 
      doubleprecision dhswob,ehswob,vhswob,densob,momenob,tauldob,velob,
     &                wob,rhoob,enieob,pob,gob,csob,dpdrhoob,dpdenieob
      common  /ob/    dhswob,ehswob,vhswob,densob,momenob,tauldob,velob,
     &                wob,rhoob,enieob,pob,gob,csob,dpdrhoob,dpdenieob
 
      integer         i,it
      doubleprecision op(-2:nmax),orho(-2:nmax),oenie(-2:nmax),orye(-2:nmax),orye1(-2:nmax),ocye(-2:nmax)
      doubleprecision odens(-2:nmax),omomen(-2:nmax),otauld(-2:nmax)
      doubleprecision ofd(-2:nmax),ofm(-2:nmax),oft(-2:nmax),ofy(-2:nmax)
      doubleprecision osd(-2:nmax),osm(-2:nmax),ost(-2:nmax),osy(-2:nmax)
      doubleprecision srho(-2:nmax),senie(-2:nmax),svel(-2:nmax),sye(-2:nmax)
      doubleprecision rhom(-2:nmax),rhop(-2:nmax),velm(-2:nmax),
     1                velp(-2:nmax),
     1                eniem(-2:nmax),eniep(-2:nmax),pm(-2:nmax),
     1                pp(-2:nmax),
     1                gm(-2:nmax),gp(-2:nmax),csm(-2:nmax),csp(-2:nmax),
     1                dpdrhm(-2:nmax),dpdrhp(-2:nmax),dpdenm(-2:nmax),
     1                dpdenp(-2:nmax),yem(-2:nmax),yep(-2:nmax)
      doubleprecision densm(-2:nmax),densp(-2:nmax),momenm(-2:nmax),
     1                momenp(-2:nmax),tauldm(-2:nmax),tauldp(-2:nmax)
      doubleprecision q1(-2:nmax),q2(-2:nmax),q3(-2:nmax)
 
      double precision veltl(-2:nmax),veltr(-2:nmax),mtl(-2:nmax),
     1                 mtr(-2:nmax)

      double precision rrs(-2:nmax),rxp(-2:nmax),rxn(-2:nmax),rxalfa(-2:nmax),
     1      rxh(-2:nmax),rra(-2:nmax),rrx(-2:nmax),rmun(-2:nmax),rmup(-2:nmax),
     1 rmua(-2:nmax),rmue(-2:nmax),rdpdn(-2:nmax),rdpdt(-2:nmax),rdudn(-2:nmax),
     1 rdudt(-2:nmax),rdemudy(-2:nmax)
       common/vareos/rrs,rxp,rxn,rxalfa,rxh,rra,rrx,rmun,rmup,rmua,
     1                 rmue,rdpdn,rdpdt,rdudn,rdudt,rdemudy
c     copying new values into old values ******************************
 
      if(itest.eq.0)then
      nc=n
      end if
c      write(*,777)momen(ns),p(ns),rho(ns),tauld(ns),ft(ns),fd(ns),fm(ns),ft(ns-1),p(ns-1)
777   format(9(1pd11.4))

      call rcopy(nc+1,dens,odens)
      call rcopy(nc+1,momen,omomen)
      call rcopy(nc+1,tauld,otauld)
      call rcopy(nc+1,rye,orye)
 
      call rcopy(nc+1,rho,orho)
      call rcopy(nc+1,enie,oenie)
      call rcopy(nc+1,p,op)
      call rcopy(nc+1,cye,ocye)
 
      call rcopy(nc+1,fd,ofd)
      call rcopy(nc+1,fm,ofm)
      call rcopy(nc+1,ft,oft)
      call rcopy(nc+1,fy,ofy)
 
      call rcopy(nc+1,sd,osd)
      call rcopy(nc+1,sm,osm)
      call rcopy(nc+1,st,ost)
      call rcopy(nc+1,sy,osy)
 
c     predictor step **************************************************
 
      if(itest.eq.0)then
          nc=n-1
      end if
 
      if (meth.gt.0) then

          call predic(nc,dt,rad,radm,odens,ofd,osd,dens,itest,icoor,
     1                ievol)
        
          call predic(nc,dt,rad,radm,omomen,ofm,osm,momen,itest,icoor,
     1                ievol)
        
          call predic(nc,dt,rad,radm,otauld,oft,ost,tauld,itest,icoor,
     1                ievol)
      
          call predic(nc,dt,rad,radm,orye,ofy,osy,rye,itest,icoor,
     1                ievol)
      end if
        
      if((itest.eq.0).or.(itest.eq.2).or.(itest.eq.3))then
         
          if(itest.eq.0)nc=n
         
          call undflw(nc,ns,dens,momen,tauld,rye)
      
      end if
 
c     corrector loop **************************************************
      it = 0
 
   10 continue
 
c      write(*,777)momen(ns),p(ns),rho(ns),tauld(ns),ft(ns),fd(ns),fm(ns),ft(ns-1),p(ns-1)
c     obtaining physical variables ***********************************
 
c      if(meth.gt.0)then
 
      if(itest.eq.0)then
      
          call metric(inew,n,ns,rad,radm,dens,momen,tauld,vel,p,
     1                  m,mm,x,xm,alpha,alpham,mdn,mn,eto)
      
      end if
      
      if(itest.eq.0)nc=n
 
      if((itest.eq.0).and.(inew.eq.0))then
            
          call getvf(nc,op,dens,rye,momen,tauld,
     1               vel,rho,enie,p,dpdrh,dpden,cs,g,x,ievol,cye,t_old,p_prev1)
      
      else

          if(inew.eq.0)then
 
              call getvf(nc,op,dens,rye,momen,tauld,
     1                   vel,rho,enie,p,dpdrh,dpden,cs,g,x,ievol,cye,t_old,p_prev1)
c             call getvfis(nc,op,dens,momen,tauld,
c     1                    vel,rho,enie,p,dpdrh,dpden,cs,peos)
c      call getvfn(nc,op,dens,momen,tauld,
c     1           vel,rho,enie,enien,p,dpdrh,dpden,cs,g)
 
          else
 
              if(itest.eq.0)then

                  nc=n

              end if
 
              do i=1,nc

                  if(dens(i).ne.0)then

                      if(itest.eq.0)then

                          if (momen(i).eq.0.d0) then

                              vel(i) = 0.d0
                              rho(i)=dens(i)
                              cye(i)=rye(i)/dens(i)
 
                              if(ievol.eq.1)then

                                  enie(i) = tauld(i)/dens(i)

                              elseif(ievol.eq.2)then

                                  enie(i) = (tauld(i)+m(i)*dens(i)/rad(i))/dens(i)
 
                              end if
              
                              if(peos(1).ne.4)then
			      
			          if(enie(i).lt.0)write(*,*)'hola',i 
                              
                              end if

                              call eos(peos,enie(i),dens(i),
     &                                     p(i),g(i),cs(i),dpdrh(i),dpden(i),inew,cye(i),t_old(i),p_prev1(i),i
     1                 ,rrs(i),rxp(i),rxn(i),rxalfa(i),rxh(i),rra(i),
     1                 rrx(i),rmun(i),rmup(i),rmua(i),rmue(i),
     1                 rdpdn(i),rdpdt(i),rdudn(i),rdudt(i),rdemudy(i))

                
                          else
 
                              vel(i) = momen(i)/dens(i)
                              rho(i)=dens(i)
                              cye(i)=rye(i)/dens(i)
                
                              if(ievol.eq.1)then
                
                                  enie(i)  = (tauld(i)-dens(i)*vel(i)**2/2.d+0)/dens(i)
                 
                              elseif(ievol.eq.2)then

                                  enie(i)  = (tauld(i)-dens(i)*vel(i)**2/2.d+0+m(i)*dens(i)/rad(i))/dens(i)
                              end if

                              if(peos(1).ne.4)then

                                  if(enie(i).lt.0)then

                                      enie(i)=dabs(enie(i))
                                      write(*,*)'u menor que cero',i

                                  end if

                              end if

c                              if(enie(i).lt.0)write(*,*)'hola1',i 


                              call eos(peos,enie(i),dens(i),
     &                                 p(i),g(i),cs(i),dpdrh(i),dpden(i),inew,cye(i),t_old(i),p_prev1(i),i
     1                 ,rrs(i),rxp(i),rxn(i),rxalfa(i),rxh(i),rra(i),
     1                 rrx(i),rmun(i),rmup(i),rmua(i),rmue(i),
     1                 rdpdn(i),rdpdt(i),rdudn(i),rdudt(i),rdemudy(i))


                          end if

                      else

                          rho(i)=dens(i)
                          cye(i)=rye(i)/dens(i)
                          vel(i)=momen(i)/rho(i)
                          enie(i)=(tauld(i)-rho(i)*vel(i)**2/2.d+0)/rho(i)
                          p(i)=(peos(2)-1.d0)*rho(i)*enie(i)
                          dpdrh(i)=(peos(2)-1.d0)*enie(i)
                          dpden(i)=(peos(2)-1.d0)*rho(i)
                          cs(i)=dsqrt(peos(2)*(peos(2)-1.d0)*enie(i))

                      end if

                  else

                      vel(i)=0.d0
                      rho(i)=0.d0
                      enie(i)=0.d0
                      cye(i)=0.d0
                      p(i)=0.d0
                      cs(i)=0.d0

                      if(itest.eq.0)then

                          g(i)=0.d0

                      end if

                  end if
 
              end do

          end if

      end if

c      end if
c     boundary conditions *********************************************
c         center (cell 1) ccccccccccccccccccccccccccccccccccccccccccccc
 
c      if(itest.eq.0)then
c      call metric(inew,n,ns,rad,radm,dens,momen,tauld,vel,p,
c     1                  m,mm,x,xm,alpha,alpham,mdn,mn,eto)
c      end if
 
 
      rho(0)=rho(1)
      rho(-1)=rho(2)
      cye(0)=cye(1)
      cye(-1)=cye(2)

      if(itest.ne.2)then

          vel(0)=-vel(1)
          vel(-1)=-vel(2)

      else

          vel(0)=vel(1)
          vel(-1)=vel(2)

      end if

      enie(-1)=enie(2)
      enie(0)=enie(1)
 
      if(itest.eq.1)then
 
          if(icoor.eq.2)then
 
              rho(nc+1)=(1.d0+veli*t/rad(nc+1))
 
          else if(icoor.eq.3)then
 
              rho(nc+1)=(1.d0+veli*t/rad(nc+1))**2
 
          else if(icoor.eq.1)then
 
              rho(nc+1)=rho(nc)
 
          end if
 
      end if
 
      if(itest.eq.1)then
 
          vel(nc+1)=vel(nc)
 
          if(inew.eq.0)then
 
              enie(nc+1)=enie(nc)
 
          else
 
              enie(nc+1)=enie(nc)
 
          end if
 
      end if
 
c     slopes for linear accuracy ***************************************
      
      if(itest.eq.0)then

          nc=n-1

      end if
 
      call slope(nc,rho,rad,srho)
      call slope(nc,vel,rad,svel)
      call slope(nc,enie,rad,senie)
      call slope(nc,cye,rad,sye)
 
c     linear reconstruction of variables *******************************
 
      if(itest.eq.0)then

          nc=n-1

      end if
 
      call reclnl(nc,srho,rad,radm,rho,rhom,rhop)
      call reclnl(nc,svel,rad,radm,vel,velm,velp)
      call reclnl(nc,senie,rad,radm,enie,eniem,eniep)
      call reclnl(nc,sye,rad,radm,cye,yem,yep)
 
      if(itest.eq.0)then

          rhop(n) = rho(n)
          velp(n) = vel(n)
          eniep(n)= enie(n)
          yep(n)= cye(n)

c         rhop(ns) = rho(ns)
c         velp(ns) = vel(ns)
c         eniep(ns)= enie(ns)
c         yep(ns)= cye(ns)
          rhom(ns+1) = rhop(ns)
          velm(ns+1) = velp(ns)
          eniem(ns+1)= eniep(ns)
          yem(ns+1)= yep(ns)

          do 20 i=-1,n

              call eos(peos,eniem(i),rhom(i),pm(i),gm(i),csm(i),
     1                 dpdrhm(i),dpdenm(i),inew,yem(i),t_oldm(i),p_prev1(i),i
     1                 ,rrs(i),rxp(i),rxn(i),rxalfa(i),rxh(i),rra(i),
     1                 rrx(i),rmun(i),rmup(i),rmua(i),rmue(i),
     1                 rdpdn(i),rdpdt(i),rdudn(i),rdudt(i),rdemudy(i))

              call eos(peos,eniep(i),rhop(i),pp(i),gp(i),csp(i),
     1                 dpdrhp(i),dpdenp(i),inew,yep(i),t_oldp(i),p_prev1(i),i
     1                 ,rrs(i),rxp(i),rxn(i),rxalfa(i),rxh(i),rra(i),
     1                 rrx(i),rmun(i),rmup(i),rmua(i),rmue(i),
     1                 rdpdn(i),rdpdt(i),rdudn(i),rdudt(i),rdemudy(i))


 20       continue
 
      else
 
          do i=-1,nc+1

              pm(i)=(peos(2)-1.d0)*rhom(i)*eniem(i)
              pp(i)=(peos(2)-1.d0)*rhop(i)*eniep(i)
              dpdrhm(i)=(peos(2)-1.d0)*eniem(i)
              dpdrhp(i)=(peos(2)-1.d0)*eniep(i)
              dpdenm(i)=(peos(2)-1.d0)*rhom(i)
              dpdenp(i)=(peos(2)-1.d0)*rhop(i)

          end do
 
          if(inew.eq.0)then
 
              if((itest.eq.2).or.(itest.eq.3))then

                  nc=nc-1

              end if
 
              do i=-1,nc+1

                  if(pm(i).gt.0)then

                      csm(i)=dsqrt((dpdrhm(i)+pm(i)/rhom(i)**2*dpdenm(i))
     1                       /(1.+eniem(i)+pm(i)/rhom(i)))

                  end if

                  if(pp(i).gt.0)then

                      csp(i)=dsqrt((dpdrhp(i)+pp(i)/rhop(i)**2*dpdenp(i))
     1                       /(1.+eniep(i)+pp(i)/rhop(i)))

                  end if
 
              end do
 
              if((itest.eq.2).or.(itest.eq.3))then

                  nc=nc+1

              end if
 
          else
 
              do i=-1,nc+1
 
                  csm(i)=dsqrt(peos(2)*(peos(2)-1.d0)*eniem(i))
                  csp(i)=dsqrt(peos(2)*(peos(2)-1.d0)*eniep(i))
 
              end do
 
          end if
 
      end if
 
      if(itest.eq.0)then

          nc=n-1

      end if
 
      call getden(nc+1,rhom,velm,densm,xm,1,inew,ievol)
      call getden(nc+1,rhop,velp,densp,xm,0,inew,ievol)
      call getmom(nc+1,rhom,velm,eniem,pm,momenm,inew,ievol)
      call getmom(nc+1,rhop,velp,eniep,pp,momenp,inew,ievol)
      call gettau(nc+1,rhom,velm,eniem,pm,tauldm,xm,mm,radm,1,inew,ievol)
      call gettau(nc+1,rhop,velp,eniep,pp,tauldp,xm,mm,radm,0,inew,ievol)
 
      if((itest.eq.2).or.(itest.eq.3))then

          densp(nc)=0.d0
          momenp(nc)=0.d0
          tauldp(nc)=0.d0
          csp(nc)=0.d0
          pp(nc)=0.d0
          dpdenp(nc)=0.d0
          dpdrhp(nc)=0.d0

      end if
 
 
c     numerical fluxes ************************************************
 
 
      iapprs=1

      if(itest.eq.0)then

          nc=n

      end if

      do i=0,nc+1

          veltl(i)=0.d0
          veltr(i)=0.d0
          mtl(i)=0.d0
          mtr(i)=0.d0

      end do
 
      if((itest.eq.2).or.(itest.eq.3))then

          if (iboun.eq.0) then

              continue

          else if (iboun.eq.1) then

              rhoib = rho(1)
              velib = vel(1)
              enieib= enie(1)

          else if (iboun.eq.2) then

              if(rho(1).gt.1.d-4)then

                  call bndlnl(n,rad,rho,radm(0),rhoib)
                  call bndlnl(n,rad,vel,radm(0),velib)
                  call bndlnl(n,rad,enie,radm(0),enieib)

              end if

          else if (iboun.eq.3) then

              call bndqul(n,rad,rho,radm(0),rhoib)
              call bndqul(n,rad,vel,radm(0),velib)
              call bndqul(n,rad,enie,radm(0),enieib)

          else

              rhoib = rho(1)
              velib = -vel(1)
              enieib= enie(1)

          end if
 
          wib = 1.d0/dsqrt(1.d0-velib**2)
          densib = rhoib*wib

          call eos(peos,enieib,rhoib,pib,gm(1),csib,
     1               dpdrhoib,dpdenieib,inew,cye(1),t_old(1),p_prev1(1),1
     1                 ,rrs(1),rxp(1),rxn(1),rxalfa(1),rxh(1),rra(1),
     1                 rrx(1),rmun(1),rmup(1),rmua(1),rmue(1),
     1                 rdpdn(1),rdpdt(1),rdudn(1),rdudt(1),rdemudy(1))


          if (rhoib.ne.0) then

              momenib = densib*(1.d0+enieib+pib/rhoib)*wib*velib
              tauldib = momenib/velib-pib-densib

          else

              momenib = 0.d0
              tauldib = 0.d0

          end if

      end if

      if(itest.eq.0)then

          nc=n-1

      end if

c     write(*,*)rho(0),rhop(0),rhom(1)

      if(inew.eq.0)then
 
c     if((itest.eq.1).and.(irel.eq.1))then

          if((itest.eq.2).or.(itest.eq.3))then 

              call numvisa(nc,densp,densm,momenp,momenm,tauldp,
     1                     tauldm,rhop,rhom,velp,velm,eniep,eniem,yep,yem,pp,
     1                     pm,csp,csm,gp,gm,dpdrhp,dpdrhm,dpdenp,
     1                     dpdenm,fd,lamb1,lamb2,lamb3,q1,q2,q3,xm,peos,itest,inew,ievol,t_old,p_prev1)

          else

              call numvis(nc,densp,densm,momenp,momenm,tauldp,
     1                    tauldm,rhop,rhom,velp,velm,eniep,eniem,yep,yem,pp,
     1                    pm,csp,csm,gp,gm,dpdrhp,dpdrhm,dpdenp,
     1                    dpdenm,fd,lamb1,lamb2,lamb3,q1,q2,q3,xm,peos,itest,inew,ievol,t_old,p_prev1)

          end if

      else
 
          call numvisn(nc,ns,ievol,iter,momenp,momenm,tauldp,tauldm,rhop,
     1                 rhom,velp,velm,eniep,
     1                 eniem,pp,pm,csp,csm,gp,gm,
     1                 lamb1,lamb2,lamb3,q1,q2,q3,mm,radm,dpdrhp,dpdrhm,dpdenp,dpdenm)
 

      end if
 
 
 
c      call
c     numvis(200,densp,densm,momenp,momenm,tauldp,
c    &       tauldm,rhop,rhom,velp,velm,eniep,eniem,pp,
c    &       pm,csp,csm,gp,gm,dpdrhp,dpdrhm,dpdenp,
c    &       dpdenm,lamb1,lamb2,lamb3,q1,q2,q3,xm)
 
      if(itest.eq.0)then

          nc=n-1

      end if
 
      if((itest.eq.2).or.(itest.eq.3))then

          if(ievol.eq.0)then

              fd(0) = alpham(0)/xm(0)*(densib*velib+
     &                densm(1)*velm(1)-q1(0))/2.d0
              fm(0) = alpham(0)/xm(0)*(momenib*velib+pib+
     &                momenm(1)*velm(1)+pm(1)-q2(0))/2.d0
              ft(0) = alpham(0)/xm(0)*(momenib-densib*velib+
     &                momenm(1)-densm(1)*velm(1)-q3(0))/2.d0

          else

              fd(0) = alpham(0)/xm(0)*(densib*velib+
     &                densm(1)*velm(1)-q1(0))/2.*radm(0)**2
              fm(0) = alpham(0)/xm(0)*(momenib*velib+pib+
     &                momenm(1)*velm(1)+pm(1)-q2(0))/2.*radm(0)**2
              ft(0) = alpham(0)/xm(0)*(momenib-densib*velib+
     &                momenm(1)-densm(1)*velm(1)-q3(0))/2.*radm(0)**2

          end if

      end if
 
      call getfd(nc,densm,densp,velm,velp,q1,fd,itest,inew,icoor)
      call getfy(nc,yem,yep,fd,fy)
      call getfm(nc,momenm,momenp,velm,velp,pm,pp,q2,fm,itest,
     1           inew,icoor)
      call getft(nc,momenm,momenp,tauldm,tauldp,densm,densp,velm,velp,
     1           pm,pp,q3,ft,itest,inew,icoor)
 
      if((itest.eq.2).or.(itest.eq.3))then

          if (iriob.eq.1) then

              fd(nc) = alpham(nc)/xm(nc)*(densob*velob+
     &                 densp(nc)*velp(nc)-q1(nc))/2.d0
              fm(nc) = alpham(nc)/xm(nc)*(momenob*velob+pob+
     &                 momenp(nc)*velp(nc)+pp(nc)-q2(nc))/2.d0
              ft(nc) = alpham(nc)/xm(nc)*(momenob-densob*velob+
     &                 momenp(nc)-densp(nc)*velp(nc)-
     &                 q3(nc))/2.d0

          else

              fd(nc) = alpham(nc)/xm(nc)*densob*velob
              fm(nc) = alpham(nc)/xm(nc)*(momenob*velob+pob)
              ft(nc) = alpham(nc)/xm(nc)*(momenob-densob*velob)

          end if
 
          if(ievol.eq.2)then

              fd(nc)=fd(nc)*radm(nc)**2
              fm(nc)=fm(nc)*radm(nc)**2
              ft(nc)=ft(nc)*radm(nc)**2

          end if

      end if
 
c     sources **********************************************************

      if(itest.eq.0)then

          nc=n

      end if

      call getsd(nc,dens,vel,p,sd,itest,inew,icoor,ievol)
      call getsy(nc,rye,vel,p,cye,t_old,sy,itest,inew,icoor,ievol)
      call getsm(nc,momen,vel,tauld,dens,p,sm,itest,inew,icoor,ievol)
      call getst(nc,momen,dens,p,vel,st,itest,inew,icoor,ievol)

c      call dye(t_old)

c      write(*,*)sy(100)

      if(itest.eq.0)then
           
          fd(n) = 0.d0
          fm(n) = 0.d0
          ft(n) = 0.d0
          fy(n) = 0.d0
c          fd(ns) = 0.d0
c          fm(ns) = 0.d0
c          ft(ns) = 0.d0
c          fy(ns) = 0.d0

      end if

c     corrector step ***************************************************
      
      if (meth.gt.0) then

          if(itest.eq.0)then

              nc=n-1

          end if

          call correc(nc,dt,rad,radm,odens,ofd,fd,osd,sd,dens,itest,icoor,
     1                ievol)
          call correc(nc,dt,rad,radm,omomen,ofm,fm,osm,sm,momen,itest,icoor,
     1                ievol)
          call correc(nc,dt,rad,radm,otauld,oft,ft,ost,st,tauld,itest,icoor,
     1                ievol)
          call correc(nc,dt,rad,radm,orye,ofy,fy,osy,sy,rye,itest,icoor,
     1                ievol)

          do i=1,nc

	  orye1(i)=rye(i)

	  end do

          if(it.eq.(meth-1))then

	      call camye(ns,dt,rad,radm,orye1,rye,dens,t_old)

          end  if

          if((itest.eq.0).or.(itest.eq.2).or.(itest.eq.3))then

              if(itest.eq.0)nc=n

              call undflw(nc,ns,dens,momen,tauld,rye)

          end if

          it = it+1

          if (it.lt.meth) goto 10

      else

          call predic(nc,dt,rad,radm,odens,fd,sd,dens,itest,icoor,
     1                ievol)
          call predic(nc,dt,rad,radm,omomen,fm,sm,momen,itest,icoor,
     1                ievol)
          call predic(nc,dt,rad,radm,otauld,ft,st,tauld,itest,icoor,
     1                ievol)
          call predic(nc,dt,rad,radm,orye,fy,sy,rye,itest,icoor,
     1                ievol)

          do i=1,nc

	  orye(i)=rye(i)

	  end do

	  call camye(ns,dt,rad,radm,orye,rye,dens,t_old)
          
	  if((itest.eq.0).or.(itest.eq.2).or.(itest.eq.3))then

              if(itest.eq.0)nc=n

              call undflw(nc,ns,dens,momen,tauld,rye)

          end if


      end if
 
c     obtaining physical variables *************************************
 
      if(itest.eq.0)then

          call metric(inew,n,ns,rad,radm,dens,momen,tauld,vel,p,
     1                m,mm,x,xm,alpha,alpham,mdn,mn,eto)

      end if

      if((itest.eq.0).and.(inew.eq.0))then

          call getvf(n,op,dens,rye,momen,tauld,
     1               vel,rho,enie,p,dpdrh,dpden,cs,g,x,ievol,cye,t_old,p_prev1)

      else

          if(inew.eq.0)then
 
               call getvf(nc,op,dens,rye,momen,tauld,
     1                    vel,rho,enie,p,dpdrh,dpden,cs,g,x,ievol,cye,t_old,p_prev1)
c              call getvfis(nc,op,dens,momen,tauld,
c     1                     vel,rho,enie,p,dpdrh,dpden,cs,peos)
c              call getvfn(nc,op,dens,momen,tauld,
c     1                    vel,rho,enie,enien,p,dpdrh,dpden,cs,g,ievol)
 
          else
 
              if(itest.eq.0)then

                  nc=n

              end if
      
              do i=1,nc
                  
                  if(dens(i).ne.0)then
      
                      if(itest.eq.0)then
                              
                          if (momen(i).eq.0.d0) then
                                  
                              vel(i) = 0.d0
                              rho(i)=dens(i)
                              cye(i)=rye(i)/dens(i)

                              if(ievol.eq.1)then

                                  enie(i) = tauld(i)/dens(i)

                               elseif(ievol.eq.2)then
                                   
                                   enie(i) = (tauld(i)+m(i)*dens(i)/rad(i))/dens(i)

                               end if
                                  
                              call eos(peos,enie(i),dens(i),
     &                                 p(i),g(i),cs(i),dpdrh(i),dpden(i),inew,cye(i),t_old(i),p_prev1(i),i
     1                 ,rrs(i),rxp(i),rxn(i),rxalfa(i),rxh(i),rra(i),
     1                 rrx(i),rmun(i),rmup(i),rmua(i),rmue(i),
     1                 rdpdn(i),rdpdt(i),rdudn(i),rdudt(i),rdemudy(i))

                
                          else
 
                              vel(i) = momen(i)/dens(i)
                              rho(i)=dens(i)
                              cye(i)=rye(i)/dens(i)

                              if(ievol.eq.1)then

                                  enie(i)  = (tauld(i)-dens(i)*vel(i)**2/2.d+0)/dens(i)

                              elseif(ievol.eq.2)then

                                  enie(i)  = (tauld(i)-dens(i)*vel(i)**2/2.d+0+m(i)*dens(i)/rad(i))/dens(i)

                              end if
             
                              if(peos(1).ne.4)then

                                  if(enie(i).lt.0)then
              
                                      enie(i)=dabs(enie(i))
                                      write(*,*)'u menor que cero',i
                                  
                                  end if

			      end if
              
                              call eos(peos,enie(i),dens(i),
     &                                 p(i),g(i),cs(i),dpdrh(i),dpden(i),inew,cye(i),t_old(i),p_prev1(i),i
     1                 ,rrs(i),rxp(i),rxn(i),rxalfa(i),rxh(i),rra(i),
     1                 rrx(i),rmun(i),rmup(i),rmua(i),rmue(i),
     1                 rdpdn(i),rdpdt(i),rdudn(i),rdudt(i),rdemudy(i))
                          

                          end if
      
                      else
                          
                          rho(i)=dens(i)
                          cye(i)=rye(i)/dens(i)
                          vel(i)=momen(i)/rho(i)
                          enie(i)=(tauld(i)-rho(i)*vel(i)**2/2.d+0)/rho(i)
                          p(i)=(peos(2)-1.d0)*rho(i)*enie(i)
                          dpdrh(i)=(peos(2)-1.d0)*enie(i)
                          dpden(i)=(peos(2)-1.d0)*rho(i)
                          cs(i)=dsqrt(peos(2)*(peos(2)-1.d0)*enie(i))
                      
                      end if
      
                  else
                      
                      vel(i)=0.d0
                      rho(i)=0.d0
                      cye(i)=0.d0
                      enie(i)=0.d0
                      p(i)=0.d0
                      cs(i)=0.d0
      
                      if(itest.eq.0)then
                          
                          g(i)=0.d0
                  
                      end if
      
                  end if
 
              end do
 
          end if
 
      end if
 
      return
      
      end

 
c     ******************************************************************
      subroutine metric(inew,n,ns,rad,radm,dens,momen,tauld,vel,p,
     &                  m,mm,x,xm,alpha,alpham,mdn,mn,eto)
c     ******************************************************************

      implicit none
      integer nmax,inew
      parameter (nmax=2000)
      doubleprecision pi
      parameter (pi = 3.141592653589793238d0)
      integer n,ns
      doubleprecision rad(-2:nmax),radm(-2:nmax)
      doubleprecision dens(-2:nmax),momen(-2:nmax),tauld(-2:nmax),
     &                vel(-2:nmax),p(-2:nmax),mn(-2:nmax),
     &                mmn(-2:nmax),eto(-2:nmax)
      doubleprecision m(-2:nmax),mm(-2:nmax),x(-2:nmax),xm(-2:nmax),
     &                alpha(-2:nmax),alpham(-2:nmax),mdn(-2:nmax),
     &                etom(-2:nmax)
      integer i
      doubleprecision x1,x2,x3
      doubleprecision term1,term2,term3
      doubleprecision a,b,c,ca,cb,cc
      doubleprecision phi(-2:nmax),scale
      doubleprecision rmin,rmax,y(-2:nmax),yy(-2:nmax)

c     integrating mass *************************************************
c      tauld(ns+1)=tauld(ns)
c      dens(ns+1)=dens(ns)

      if(inew.eq.0)then

      do 10 i=1,n
        y(i) = 4.d0*pi*rad(i)**2*(tauld(i)+dens(i))
   10 continue

       else

             do  i=1,n
                   y(i) = 4.d0*pi*rad(i)**2*dens(i)
                         end do

       end if
      rmin = rad(1)
      rmax = rad(n)

      if(inew.eq.0)then

      m(1)=4.d0/3.d0*pi*rad(1)**3*(tauld(1)+dens(1))

      else

       m(1)=4.d0/3.d0*pi*rad(1)**3*dens(1)

       end if
      call avint(n,rad,y,rmin,rmax,m)
c     integrating  barionic mass

      mmn(1)=y(1)*radm(1)
      mn(1)=mmn(1)/2.d0

      do i=2,n
      mmn(i)=mmn(i-1)+y(i)*(radm(i)-radm(i-1))
      mn(i)=(mmn(i)+mmn(i-1))/2.d0
      end do

      do 11 i=1,n
        y(i) = 4.d0*pi*rad(i)**2*(dens(i))*x(i)
   11 continue

      if(inew.eq.0)then

      mmn(1)=y(1)*radm(1)
      mdn(1)=mmn(1)/2.d0
      do i=2,n
      mmn(i)=mmn(i-1)+y(i)*(radm(i)-radm(i-1))
      mdn(i)=(mmn(i)+mmn(i-1))/2.d0
      end do

      else

      do i=1,n
        yy(i)=4.d0*pi*rad(i)**2*(tauld(i)-dens(i)*m(i)/rad(i))
      end do

      etom(1)=yy(1)*radm(1)
      eto(1)=etom(1)/2.d0

      do i=2,n
      etom(i)=etom(i-1)+yy(i)*(radm(i)-radm(i-1))
      eto(i)=(etom(i)+etom(i-1))/2.d0
      end do

      end if

c     mass is interpolated to interfaces with parabolic precision ******
c     do 20 i=1,n-1
c       mm(i) = (m(i)+m(i+1))/2.d0
c20   continue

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

      mm(0)=0.d0

      if(inew.eq.0)then

      x(1) = (1.d0-2.d0*m(1)/rad(1))**(-0.5)
      xm(0)=1.d-0
       do 30 i=2,n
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

      scale = 1.d0/x(ns)/dexp(phi(ns))
      alpha(1) = scale*dexp(phi(1))
      do 50 i=1,n
        alpha(i) = scale*dexp(phi(i))
c       write(*,*)'alpha(',i,')= ',alpha(i)
c       alpham(i-1) = (alpha(i)+alpha(i-1))/2.d0
   50 continue

c     alpha coefficient of the metric is interpolated to interfaces ****
c     with parabolic precision *****************************************
      do 53 i=2,n
        if (i.eq.n) goto 65
        x1 = rad(i-1)
        x2 = rad(i)
        x3 = rad(i+1)
        term1 = alpha(i-1)/((x1-x2)*(x1-x3))
        term2 = alpha(i)/((x2-x1)*(x2-x3))
        term3 = alpha(i+1)/((x3-x1)*(x3-x2))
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

      end if 

      tauld(ns+1)=0.d0
      dens(ns+1)=0.d0
 
      return
      end

 
c     ******************************************************************
      subroutine predic(ns,dt,rad,radm,ou,of,os,u,itest,icoor,ievol)
c     ******************************************************************
 
      implicit none
      integer nmax,itest,icoor,ievol
      parameter (nmax=2000)
      integer ns
      doubleprecision dt,radm(-2:nmax),ou(-2:nmax),of(-2:nmax),
     1                os(-2:nmax),
     1                u(-2:nmax),rad(-2:nmax)
      integer     i
 
      if(icoor.eq.1)then
 
      do 10 i=1,ns
        u(i) = ou(i) + dt*(of(i-1)-of(i))/(radm(i)-radm(i-1))
     1                  + dt*os(i)
 10   continue
 
      else if(icoor.eq.2)then
 
      do 20 i=1,ns
        u(i) = ou(i) + dt/rad(i)*(of(i-1)-of(i))/(radm(i)-radm(i-1))
     1                  + dt*os(i)
 20   continue
 
      else
 
      do 30 i=1,ns
        u(i) = ou(i) + dt/rad(i)**2*(of(i-1)-of(i))/(radm(i)-radm(i-1))
     1                  + dt*os(i)
 30   continue
 
      end if
 
      return
      end
 
c     ******************************************************************
      subroutine rcopy(n,u1,u2)
c     ******************************************************************
 
      implicit none
      integer nmax
      parameter (nmax=2000)
      integer n
      doubleprecision u1(-2:nmax),u2(-2:nmax)
      integer i
 
c      do 10 i=1,n
      do 10 i=0,n
        u2(i) = u1(i)
 10   continue
 
      return
      end
 
c     ******************************************************************
      subroutine reclnl(ns,s,rad,radm,u,um,up)
c     ******************************************************************
 
      implicit none
      integer nmax
      parameter (nmax=2000)
      integer ns
      doubleprecision s(-2:nmax),rad(-2:nmax),radm(-2:nmax),
     1                u(-2:nmax),um(-2:nmax),up(-2:nmax)
      integer i
 
 
      do 10 i=-1,ns+1
        um(i) = u(i) + s(i)*(radm(i-1)-rad(i))
        up(i) = u(i) + s(i)*(radm(i)  -rad(i))
10    continue
 
 
      return
      end
 
c     ******************************************************************
      subroutine rzero(n,v)
c     ******************************************************************
 
      implicit none
      integer nmax
      parameter (nmax=2000)
      integer n
      doubleprecision v(-2:nmax)
      integer i
 
        do 10 i=-1,n
        v(i) = 0.d0
   10 continue
 
      return
      end
c     ******************************************************************
      subroutine slope(n,u,rad,s)
c     ******************************************************************
 
      implicit none
      integer nmax
      parameter (nmax=2000)
      integer n
      doubleprecision rad(-2:nmax),u(-2:nmax),s(-2:nmax)
      integer i
      doubleprecision ss(-2:nmax)
 
      do 10 i=-1,n
        ss(i) = (u(i+1)-u(i))/(rad(i+1)-rad(i))
   10 continue
 
      s(-1) = 0.d0
 
      do 20 i=0,n
        if (ss(i)*ss(i-1).gt.0.) then
          s(i) = min(dabs(ss(i)),dabs(ss(i-1)))/dabs(ss(i))*ss(i)
        else
          s(i) = 0.d0
        end if
   20 continue
 
c      s(n+1)=0.d0
c      s(n)=ss(n-1)
c      s(0)=0.d0
c      s(1)=0.d0
       s(n)=0.d0

c             s(n+1)=0.d0
c                s(n)=ss(n-1)
c                  s(0)=0.d0
c                  s(1)=0.d0

      return
      end
 
c     ******************************************************************
      subroutine undflw(n,ns,dens,momen,tauld,rye)
c     ******************************************************************
 
      implicit none
      integer nmax
      parameter (nmax=2000)
      integer i,n,ns,itest,inew,icoor
      doubleprecision dens(-2:nmax),momen(-2:nmax),tauld(-2:nmax),rye(-2:nmax)
      doubleprecision dthfac,densmin
      integer evolm, bounh, meth
      doubleprecision peos(7),densfac,parh(2)
      common /par/dthfac,peos,densfac,parh,evolm,bounh,
     1        meth,itest,inew,icoor
 
      if(itest.eq.0)then
      densmin=densfac*dens(1)
      elseif((itest.eq.2).or.(itest.eq.3))then
      densmin=1.d-12
      end if
 
      do 10 i=n,1,-1
c       if (dens(i).lt.densmin) then
c        if(dens(i).lt.1.0d-13)then
         if ((dens(i).lt.densfac*dens(1)).or.(dens(i).lt.1.d-11)) then
          dens(i)  = 0.d0
          momen(i) = 0.d0
          tauld(i) = 0.d0
          rye(i) = 0.d0
          ns = i-1
        end if
   10 continue
 
      return
      end
c     ******************************************************************
      subroutine writer(itest,inew,icoor,nfile,told,eosflgr)
c     ******************************************************************
 
      implicit none
      integer nmax
      parameter (nmax=2000)
      integer i,itest,inew,icoor
      character*50 pfile,filename
 
      double precision veli,ein,told(-2:nmax)
      integer eosflgr(-2:nmax) 
      common/inic/veli,ein
 
      integer n, ns, iter,nc
      doubleprecision lenunit, t
      common /iter/ t,lenunit,n,nc,ns,iter
 
      doubleprecision rad(-2:nmax),radm(-2:nmax),x(-2:nmax),
     1                xm(-2:nmax),alpha(-2:nmax),
     1                alpham(-2:nmax),m(-2:nmax),mm(-2:nmax),
     1                 mdn(-2:nmax),gam,mn(-2:nmax),eto(-2:nmax),
     1                 dxdr(-2:nmax),dalphadr(-2:nmax)
      common /grid/rad,radm,x,xm,alpha,alpham,m,mm,mdn,mn,eto,
     1             dxdr,dalphadr
 
      double precision ww,u1,u2,vel1,vel2,rho1,rho2,p1,p2,vs,xs
      double precision ua(-2:nmax),rhoa(-2:nmax)
 
      doubleprecision dens(-2:nmax),momen(-2:nmax),tauld(-2:nmax),rye(-2:nmax)
      common /u/      dens,momen,tauld,rye
 
      doubleprecision p(-2:nmax),rho(-2:nmax),enie(-2:nmax),
     1                    vel(-2:nmax),enien(-2:nmax),
     1                cs(-2:nmax),dpdrh(-2:nmax),dpden(-2:nmax),
     1                g(-2:nmax),cye(-2:nmax)
      common /v/      p,rho,enie,enien,vel,cs,dpdrh,dpden,g,cye
 
      double precision rrs(-2:nmax),rxp(-2:nmax),rxn(-2:nmax),rxalfa(-2:nmax),
     1      rxh(-2:nmax),rra(-2:nmax),rrx(-2:nmax),rmun(-2:nmax),rmup(-2:nmax),
     1 rmua(-2:nmax),rmue(-2:nmax),rdpdn(-2:nmax),rdpdt(-2:nmax),rdudn(-2:nmax),
     1 rdudt(-2:nmax),rdemudy(-2:nmax)
       common/vareos/rrs,rxp,rxn,rxalfa,rxh,rra,rrx,rmun,rmup,rmua,
     1                 rmue,rdpdn,rdpdt,rdudn,rdudt,rdemudy
        integer nfile
 
        doubleprecision dhsw(-2:nmax),ehsw(-2:nmax),vhsw(-2:nmax)
        common  /hsw/   dhsw,ehsw,vhsw
 
      doubleprecision vela(-2:nmax),wa(-2:nmax),
     &   densa(-2:nmax),pa(-2:nmax),
     &                  momena(-2:nmax),taulda(-2:nmax)
        common  /ana/   vela,wa,densa,pa,momena,taulda,rhoa
        doubleprecision vw(-2:nmax),dw(-2:nmax)
        doubleprecision ldw(-2:nmax),lp(-2:nmax)
        doubleprecision red(-2:nmax),rem(-2:nmax),ret(-2:nmax)
        double precision mrem,mret,mred
 
      write (*,10) iter,ns,t,alpha(1)
   10 format (1x,'iter: ',i6, ' ns= ',i4,
     1          ' t=',g12.7,' alpha(centre): ',g12.7)
      filename=pfile(iter)
 
       if((itest.eq.2).or.(itest.eq.3))then
       gam=5.d0/3.d0
 
      filename=pfile(nfile+10)
c        open(nfile+10,file=filename,status='new')
      filename=pfile(nfile+40)
        open(nfile+40,file=filename)
 
        write(3,*) t
        write(nfile+40,*) t

        mred=0.d0
        mrem=0.d0
        mret=0.d0

        do 11 i=2,nc
           vw(i) = vel(i)*alpha(i)/x(i)
           dw(i) = dens(i)
           if (dw(i).gt.0.) then
              ldw(i) = dlog10(dw(i))
           else
              ldw(i) = 0.
           end if
           if (p(i).gt.0.) then
              lp(i) = dlog10(p(i))
           else
              lp(i) = 0.
           end if
           write(3,*) rad(i),alpha(i),
     &                       vel(i),vela(i),momen(i),momena(i),dens(i),
     &                         densa(i),tauld(i),taulda(i),
     &                         p(i),pa(i)
 
           red(i) = (dens(i)-densa(i))/densa(i)
           rem(i) = (momen(i)-momena(i))/momena(i)
           ret(i) = (tauld(i)-taulda(i))/taulda(i)

           mred=mred+dabs(red(i))/(nc-1)
           mrem=mrem+dabs(rem(i))/(nc-1)
           mret=mret+dabs(ret(i))/(nc-1)
          write(nfile+40,200) red(i),rem(i),ret(i)
 
11         continue
          write(nfile+40,200) mred,mrem,mret
100     format(1x,11(1pd10.3,1x))
200     format(1x,3(1pd12.5,1x))
 
c        close (nfile+10)
        close (nfile+40)
 
 
       end if
 
       if(itest.eq.1)then
 
       if(inew.eq.0)then
       gam=4.d0/3.d0
       else
       gam=5.d0/3.d0
       end if
 
        if(inew.eq.0)then
        ww   = 1./sqrt(1.-veli**2)
        u1   = 0.d0
        u2   = ww - 1.
        else
        u1=0.d0
        u2=0.5d0
        end if
c       solution only available for rho1 = 1.
        rho1 = 1.
 
        if(inew.eq.0)then
        rho2 = ((gam+1.)/(gam-1.)+gam*u2/(gam-1.))*rho1
        write(*,*)u2,rho2
        else
        rho2=(gam+1.)/(gam-1.)
        ww=1.d0
        end if
 
        vel1 = -veli
        vel2 = 0.
        p1   = (gam-1.)*rho1*u1
        vs   = -vel1/(rho2/rho1/ww-1.)
        xs   = vs*t
        do 30 i = 1,nc
         if (rad(i).gt.xs) then
         ua(i)   = u1
         if(icoor.eq.1)then
         rhoa(i) = rho1
         else if(icoor.eq.2)then
         rhoa(i) = rho1*(1.+veli*t/rad(i))
         else if(icoor.eq.3)then
         rhoa(i) = rho1*(1.+veli*t/rad(i))**2
         end if
         vela(i) = vel1
         pa(i)   = p1
         else
         ua(i)   = u2
         if(icoor.eq.1)then
         rhoa(i) = rho2
         p2   = (gam-1.)*rhoa(i)*u2
         else if(icoor.eq.2)then
         rhoa(i) = rho2*((gam*ww+1.d0)/((gam-1.d0)*ww))
         p2   = (gam-1.)*rhoa(i)*u2
         else if(icoor.eq.3)then
         rhoa(i) = rho2*((gam*ww+1.d0)/((gam-1.d0)*ww))**2
         write(*,*)rho2,ww,rhoa(i)
         p2   = (gam-1.)*rhoa(i)*u2
         end if
         vela(i) = vel2
         pa(i)   = p2
         end if
30     continue
 
c     open (3,form='unformatted',status='new')
      write (3,*) nc,ns,lenunit,iter,t
 
      do 60 i=1,nc
        write (3,*) rad(i),radm(i)
        write (3,*) dens(i), momen(i), tauld(i)
        write (3,*) p(i),rho(i), enie(i), vel(i),
     1      cs(i)
        write (3,*) rhoa(i),ua(i),pa(i),vela(i)
   60 continue
 
      elseif(itest.eq.0)then
 
      if(inew.eq.0)then
 
      write (3,*) n,ns,lenunit,iter,t
 
      do 70 i=1,n
      write (3,*) rad(i),radm(i),x(i),alpha(i)
      write (3,*) dens(i), momen(i), tauld(i)
c      write (3,*) p(i),rho(i), enie(i), vel(i), m(i), cs(i),mdn(i)
c     1              ,mn(i)
      write (3,*) p(i),rho(i), enie(i), vel(i), m(i), cs(i),cye(i),told(i),eosflgr(i),g(i)
       write (3,*)rrs(i),rxp(i),rxn(i),rxalfa(i),rxh(i),rra(i),rrx(i),rmun(i),rmup(i),rmua(i),
     1                 rmue(i),rdpdn(i),rdpdt(i),rdudn(i),rdudt(i)
 70   continue
 
      else
            write (3,*) n,ns,lenunit,iter,t
 
 12    format (1x,'iter: ',i6, ' ns= ',i4,
     1          ' t=',g12.7)
           do 80 i=1,ns
           write (3,*) rad(i),radm(i),rho(i), momen(i), tauld(i)
           write (3,*) enie(i), vel(i), m(i), cs(i),
     1  p(i)/rho(i)**g(i),g(i),mn(i),eto(i),cye(i),told(i),eosflgr(i)
       write (3,*)rrs(i),rxp(i),rxn(i),rxalfa(i),rxh(i),rra(i),rrx(i),rmun(i),rmup(i),rmua(i),
     1                 rmue(i),rdpdn(i),rdpdt(i),rdudn(i),rdudt(i)
 80     continue
      end if
      end if
 
      return
      end

c     ******************************************************************
      subroutine numvisn(ns,ns1,ievol,iter,mp,mm,ep,em,rhop,rhom,velp,velm,up,
     1                  um,pp,pm,csp,csm,gp,gm,
     1                  landa1,landa2,landa3,q1,q2,q3,masam,radm,dpdrhp,dpdrhm,dpdup,dpdum)
c     ******************************************************************
      implicit        none
      integer         nmax,iter,ievol
      parameter       (nmax=2000)
      integer ns,ns1
      doubleprecision mp(-2:nmax),mm(-2:nmax),ep(-2:nmax),
     1                em(-2:nmax),pp(-2:nmax),pm(-2:nmax),rhop(-2:nmax),
     1                rhom(-2:nmax),velp(-2:nmax),velm(-2:nmax),
     1                up(-2:nmax),masam(-2:nmax),radm(-2:nmax),
     1                um(-2:nmax),csp(-2:nmax),csm(-2:nmax),
     1                gp(-2:nmax),gm(-2:nmax),dpdrhp(-2:nmax),dpdrhm(-2:nmax),
     1                dpdup(-2:nmax),dpdum(-2:nmax)
      doubleprecision landa1(-2:nmax),landa2(-2:nmax),landa3(-2:nmax)
      doubleprecision q1(-2:nmax),q2(-2:nmax),q3(-2:nmax)
      doubleprecision aa,bc(3,3,-2:nmax)
      integer         i,j,i1,k,l
      doubleprecision detrr
      doubleprecision rrinv(3,3,nmax),rr(3,3,-2:nmax),landa(3,-2:nmax)
      doubleprecision vel(-2:nmax),cs(-2:nmax),rho(-2:nmax),
     1                u(-2:nmax),p(-2:nmax),dpdrh(-2:nmax),dpdu(-2:nmax)
      doubleprecision deltr(-2:nmax),deltm(-2:nmax),delte(-2:nmax)
      doubleprecision deltp(-2:nmax),deltu(-2:nmax),deltv(-2:nmax)
      doubleprecision beta(3,-2:nmax)
 
c     mean values at interfaces ****************************************
      do 3 i=0,ns

          vel(i)=(velp(i) + velm(i+1))/2.d0
          p(i)      = (pp(i) + pm(i+1))/2.d0

          if (p(i).ne.0.) then

              cs(i)     = (csp(i) + csm(i+1))/2.d0
              rho(i)    = (rhop(i) + rhom(i+1))/2.d0
              u(i)      = (up(i) + um(i+1))/2.d0
              dpdrh(i)  = (dpdrhp(i)+dpdrhm(i+1))/2.d0
              dpdu(i)   = (dpdup(i)+dpdum(i+1))/2.d0
          end if

3     continue
 
c     eigenvalues *****************************************************

      do 5 i=0,ns

          if (p(i).ne.0) then

              landa(1,i) = vel(i)-cs(i)
              landa1(i)  = landa(1,i)
              landa(2,i) = vel(i)
              landa2(i)  = landa(2,i)
              landa(3,i) = vel(i)+cs(i)
              landa3(i)  = landa(3,i)

          end if

5     continue
 
 
 
c     eigenvectors *****************************************************

      do 55 i=1,ns
 
          if ((p(i).ne.0.).and.(rhop(i).ne.0.))then
              
              bc(1,1,i)=1.d0
              bc(1,2,i)=0.d0
              bc(1,3,i)=0.d0
              bc(2,1,i)=0.d0
              bc(2,2,i)=1.d0
              bc(2,3,i)=0.d0

              if(ievol.eq.1)then

                  bc(3,1,i)=0.d0

              elseif(ievol.eq.2)then

                  bc(3,1,i)=-masam(i)/radm(i)

              end if

              bc(3,2,i)=0.d0
              bc(3,3,i)=1.d0

              rr(1,1,i)= 1.d+0
              rr(2,1,i)= vel(i)-cs(i)
              rr(3,1,i)= p(i)/rho(i)+u(i)+vel(i)**2/2.d+0-vel(i)*cs(i)
              rr(1,2,i)= 1.d+0
              rr(2,2,i)= vel(i)
              rr(3,2,i)= u(i)+vel(i)**2/2.d+0-rho(i)*dpdrh(i)/dpdu(i)
              rr(1,3,i)= 1.d+0
              rr(2,3,i)= vel(i)+cs(i)
              rr(3,3,i)= p(i)/rho(i)+u(i)+vel(i)**2/2.d+0+vel(i)*cs(i)
          
              do j=1,3

                  do k=1,3

                      aa=0.d0

                      do l=1,3
                          
                          aa= aa + bc(j,l,i)*rr(l,k,i)

                      end do

                      rr(j,k,i) = aa

                  end do

              end do


          end if

55    continue
 
 
c     friedrich's variables ***********************************

      if(ievol.eq.2)goto 37

      do i1=0,ns
 
          if ((rhop(i1).ne.0.))then
 
              deltp(i1) = pm(i1+1) - pp(i1)
              deltv(i1) = velm(i1+1) - velp(i1)
              deltu(i1) = um(i1+1) - up(i1)
              deltr(i1) = rhom(i1+1) - rhop(i1)
              deltm(i1) = mm(i1+1) - mp(i1)
              delte(i1) = em(i1+1) - ep(i1)
 
              if (p(i1).ne.0.) then
 
                  beta(1,i1)=(deltp(i1)-rho(i1)*cs(i1)*deltv(i1))/
     1                       (2.d+0*cs(i1)**2)
                  beta(2,i1)=deltr(i1)-deltp(i1)/cs(i1)**2
                  beta(3,i1)=(deltp(i1)+rho(i1)*cs(i1)*deltv(i1))/
     1                       (2.d+0*cs(i1)**2)

              end if

          end if
 
      end do
 
      if(ievol.eq.1)goto 38

37    continue


      do 60 i=1,ns

      if ((p(i).eq.0).or.(rhop(i).eq.0.)) goto 60
        detrr = rr(1,1,i)*(rr(2,2,i)*rr(3,3,i)-
     &          rr(2,3,i)*rr(3,2,i))-
     &          rr(2,1,i)*(rr(1,2,i)*rr(3,3,i)-
     &          rr(1,3,i)*rr(3,2,i))+
     &          rr(3,1,i)*(rr(1,2,i)*rr(2,3,i)-
     &          rr(1,3,i)*rr(2,2,i))

        rrinv(1,1,i) = (rr(2,2,i)*rr(3,3,i)-rr(2,3,i)*rr(3,2,i))/detrr

        rrinv(1,2,i) = (rr(1,3,i)*rr(3,2,i)-rr(1,2,i)*rr(3,3,i))/detrr

        rrinv(1,3,i) = (rr(1,2,i)*rr(2,3,i)-rr(1,3,i)*rr(2,2,i))/detrr

        rrinv(2,1,i) = (rr(2,3,i)*rr(3,1,i)-rr(2,1,i)*rr(3,3,i))/detrr

        rrinv(2,2,i) = (rr(1,1,i)*rr(3,3,i)-rr(1,3,i)*rr(3,1,i))/detrr

        rrinv(2,3,i) = (rr(1,3,i)*rr(2,1,i)-rr(1,1,i)*rr(2,3,i))/detrr

        rrinv(3,1,i) = (rr(2,1,i)*rr(3,2,i)-rr(2,2,i)*rr(3,1,i))/detrr

        rrinv(3,2,i) = (rr(1,2,i)*rr(3,1,i)-rr(1,1,i)*rr(3,2,i))/detrr

        rrinv(3,3,i) = (rr(1,1,i)*rr(2,2,i)-rr(1,2,i)*rr(2,1,i))/detrr

   60 continue

c     friedrich's variables ********************************************

      do 80 i=1,ns1-1
      if ((rhop(i).eq.0.)) goto 80
        deltr(i) = rhom(i+1) - rhop(i)
        deltm(i) = mm(i+1) - mp(i)
        delte(i) = em(i+1) - ep(i)
        if (p(i).ne.0.) then
          do 70 j=1,3
            beta(j,i) = rrinv(j,1,i)*deltr(i)+
     &                  rrinv(j,2,i)*deltm(i)+
     &                  rrinv(j,3,i)*delte(i)
   70     continue
        end if
   80 continue



38    continue
 
c     numerical viscosity **********************************************

      do 100 i=0,ns

          if ((rhop(i).ne.0.)) then

              if (p(i).ne.0) then

                  q1(i) = dabs(landa(1,i))*beta(1,i)*rr(1,1,i)+
     1                    dabs(landa(2,i))*beta(2,i)*rr(1,2,i)+
     1                    dabs(landa(3,i))*beta(3,i)*rr(1,3,i)
 
                  q2(i) = dabs(landa(1,i))*beta(1,i)*rr(2,1,i)+
     1                    dabs(landa(2,i))*beta(2,i)*rr(2,2,i)+
     1                    dabs(landa(3,i))*beta(3,i)*rr(2,3,i)
 
                  q3(i) = dabs(landa(1,i))*beta(1,i)*rr(3,1,i)+
     1                    dabs(landa(2,i))*beta(2,i)*rr(3,2,i)+
     1                    dabs(landa(3,i))*beta(3,i)*rr(3,3,i)

              else

                  q1(i) = dabs(vel(i))*deltr(i)
                  q2(i) = dabs(vel(i))*deltm(i)
                  q3(i) = dabs(vel(i))*delte(i)

              end if

          else

              q1(i) = 0.d0
              q2(i) = 0.d0
              q3(i) = 0.d0

          end if

100   continue
 
      return

      end

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
        subroutine bndlnl(ns,rad,u,bradl,bul)
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
 
        implicit none
 
c       --- parameters
        integer         nmax,nmaxp
        parameter      (nmax = 2000,nmaxp=nmax+1)
 
c       --- arguments
        integer         ns
        doubleprecision rad(-2:nmax),u(-2:nmax),bradl,bul
 
c       --- internal variables
        doubleprecision a
 
c       ---
        a = (u(2)-u(1))/(rad(2)-rad(1))
 
        bul = u(1) + (bradl-rad(1))*a
 
        return
        end
 
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
        subroutine bndqul(ns,rad,u,bradl,bul)
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
 
        implicit none
 
c       --- parameters
        integer         nmax,nmaxp
        parameter      (nmax = 2000,nmaxp=nmax+1)
 
c       --- arguments
        integer         ns
        doubleprecision rad(-2:nmax),u(-2:nmax),bradl,bul
 
c       --- internal variables
        doubleprecision a,b,ab
 
c       ---
        a = (u(2)-u(1))/(rad(2)-rad(1))
 
        b = (u(3)-u(2))/(rad(3)-rad(2))
 
        ab= (b-a)/(rad(3)-rad(1))
 
        bul = u(1) + (bradl-rad(1))*(a+(bradl-rad(2))*ab)
 
        return
        end
 
 
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
        subroutine numvisa(ns,rp,rm,mp,mm,ep,em,rhop,rhom,velp,velm,up,
     &                    um,yep,yem,pp,pm,csp,csm,gp,gm,dpdrhop,dpdrhom,dpdup,
     &                    dpdum,fd,landa1,landa2,landa3,q1,q2,q3,x,
     &                    peos,itest,inew,ievol,t_old,p_prev1)
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
 
        implicit none
 
c       --- parameters
        integer         nmax,nmaxp
        parameter      (nmax = 2000,nmaxp=nmax+1)
 
c       --- arguments
        integer         ns
        double precision peos(7),t_old(-2:nmax),p_prev1(-2:nmax)
        integer itest,inew,ievol
        doubleprecision rp(-2:nmax),rm(-2:nmax),mp(-2:nmax),mm(-2:nmax)
     &                  ,ep(-2:nmax),x(-2:nmax),
     &          em(-2:nmax),pp(-2:nmax),pm(-2:nmax),rhop(-2:nmax),
     &          rhom(-2:nmax),velp(-2:nmax),velm(-2:nmax),up(-2:nmax),
     &          um(-2:nmax),csp(-2:nmax),csm(-2:nmax),gp(-2:nmax)
     &                  ,gm(-2:nmax),yem(-2:nmax),yep(-2:nmax),fd(-2:nmax),
     &          dpdrhop(-2:nmax),dpdrhom(-2:nmax),dpdup(-2:nmax),
     &    dpdum(-2:nmax)
        doubleprecision landa1(-2:nmax),landa2(-2:nmax),landa3(-2:nmax)
        doubleprecision q1(-2:nmax),q2(-2:nmax),q3(-2:nmax)
 
      doubleprecision dhswib,ehswib,vhswib,densib,momenib,tauldib,velib,
     &                  wib,rhoib,enieib,pib,gib,csib,dpdrhoib,dpdenieib
      common    /ib/ dhswib,ehswib,vhswib,densib,momenib,tauldib,velib,
     &                  wib,rhoib,enieib,pib,gib,csib,dpdrhoib,dpdenieib
 
      doubleprecision dhswob,ehswob,vhswob,densob,momenob,tauldob,velob,
     &          wob,rhoob,enieob,pob,gob,csob,dpdrhoob,dpdenieob
        common  /ob/ dhswob,ehswob,vhswob,densob,momenob,tauldob,velob,
     &                  wob,rhoob,enieob,pob,gob,csob,dpdrhoob,dpdenieob
 
        doubleprecision gammin
 
c       --- internal variables
        integer         i,j,k,l
        doubleprecision drdu(-2:nmax),drdrho(-2:nmax),drdvel(-2:nmax)
     &                  ,dmdu(-2:nmax),
     &                  dmdrho(-2:nmax),dmdvel(-2:nmax),dedu(-2:nmax)
     &                  ,dedrho(-2:nmax),
     &                  dedvel(-2:nmax)
      doubleprecision incvelr(-2:nmax),incvelm(-2:nmax),incvele(-2:nmax)
        doubleprecision incur(-2:nmax),incum(-2:nmax),incue(-2:nmax)
        doubleprecision dpdr(-2:nmax),dpdm(-2:nmax),dpde(-2:nmax)
        doubleprecision w(-2:nmax),detrr
      doubleprecision rrinv(3,3,-2:nmax),rr(3,3,-2:nmax),
     &                landa(3,-2:nmax),rr1(3,3,-2:nmax)
      doubleprecision vel(-2:nmax),cs(-2:nmax),rho(-2:nmax),u(-2:nmax)
     &                  ,p(-2:nmax),
     &                  dpdrho(-2:nmax),dpdu(-2:nmax)
        doubleprecision deltr(-2:nmax),deltm(-2:nmax),delte(-2:nmax)
        doubleprecision beta(3,-2:nmax)
        doubleprecision epsi1(-2:nmax),epsi2(-2:nmax),epsi3(-2:nmax)
        doubleprecision psi1(-2:nmax),psi2(-2:nmax),psi3(-2:nmax)
        doubleprecision lmax,bc(3,3,-2:nmax),aa
        doubleprecision cye(-2:nmax)
 
      double precision rrs(-2:nmax),rxp(-2:nmax),rxn(-2:nmax),rxalfa(-2:nmax),
     1      rxh(-2:nmax),rra(-2:nmax),rrx(-2:nmax),rmun(-2:nmax),rmup(-2:nmax),
     1 rmua(-2:nmax),rmue(-2:nmax),rdpdn(-2:nmax),rdpdt(-2:nmax),rdudn(-2:nmax),
     1 rdudt(-2:nmax),rdemudy(-2:nmax)
       common/vareos/rrs,rxp,rxn,rxalfa,rxh,rra,rrx,rmun,rmup,rmua,
     1                 rmue,rdpdn,rdpdt,rdudn,rdudt,rdemudy
        gammin=peos(2)
 
c       --- mean values at interfaces
        vel(0)    = (velib+velm(1))/2.d0
        cs(0)     = (csib+csm(1))/2.d0
        rho(0)    = (rhoib+rhom(1))/2.d0
        u(0)      = (enieib+um(1))/2.d0
        p(0)      = (pib+pm(1))/2.d0
        dpdrho(0) = (dpdrhoib+dpdrhom(1))/2.d0
        dpdu(0)   = (dpdenieib+dpdum(1))/2.d0
c       vel(0)    = (velm(1))
c       cs(0)     = (csm(1))
c       rho(0)    = (rhom(1))
c       u(0)      = (um(1))
c       p(0)      = (pm(1))
c       dpdrho(0) = (dpdrhom(1))
c       dpdu(0)   = (dpdum(1))
c       call eos(peos,u(0),rho(0),
c     1                 p(0),gammin,cs(0),dpdrho(0),dpdu(0),inew)
 
        do 3 i=1,ns-1
           vel(i)    = (velp(i) + velm(i+1))/2.d0
*          cs(i)     = (csp(i) + csm(i+1))/2.d0
           rho(i)    = (rhop(i) + rhom(i+1))/2.d0
           u(i)      = (up(i) + um(i+1))/2.d0
           if(fd(i).ge.0.d0)then
               cye(i)=yep(i)*fd(i)
           else
               cye(i)=yem(i+1)*fd(i)
           end if
*          p(i)      = (pp(i) + pm(i+1))/2.d0
*          dpdrho(i) = (dpdrhop(1-1) + dpdrhom(i+1))/2.d0
*          dpdu(i)   = (dpdup(i-1) + dpdum(i+1))/2.d0
       call eos(peos,u(i),rho(i),
     1                 p(i),gammin,cs(i),dpdrho(i),dpdu(i),inew,cye(i),t_old(i),p_prev1(i),i
     1                 ,rrs(i),rxp(i),rxn(i),rxalfa(i),rxh(i),rra(i),
     1                 rrx(i),rmun(i),rmup(i),rmua(i),rmue(i),
     1                 rdpdn(i),rdpdt(i),rdudn(i),rdudt(i),rdemudy(i))
 

3          continue
 
        vel(ns)    = (velob+vel(ns-1))/2.d0
        cs(ns)     = (csob+csp(ns))/2.d0
        rho(ns)    = (rhoob+rhop(ns))/2.d0
        u(ns)      = (enieob+up(ns))/2.d0
        p(ns)      = (pob+pp(ns))/2.d0
        dpdrho(ns) = (dpdrhoob+dpdrhop(ns))/2.d0
        dpdu(ns)   = (dpdenieob+dpdup(ns))/2.d0
 
c       --- eigenvalues
        do 5 i=0,ns
           landa(1,i) = (vel(i)-cs(i))/(1.-vel(i)*cs(i))
           landa1(i)  = landa(1,i)
           landa(2,i) = vel(i)
           landa2(i)  = landa(2,i)
           landa(3,i) = (vel(i)+cs(i))/(1.+vel(i)*cs(i))
           landa3(i)  = landa(3,i)
5          continue
 
c       --- lorentz factor
        do 20 i=0,ns
           w(i) = 1./dsqrt(1.-vel(i)**2)
20         continue
 
        do 25 i=0,ns
        if ((i.eq.0).and.((rhoib.eq.0.).or.(rhom(1).eq.0.))) goto 25
        if (((i.ne.0).and.(i.ne.ns)).and.
     &      ((rhop(i).eq.0.).or.(rhom(i+1).eq.0.))) goto 25
        if ((i.eq.ns).and.((rhop(ns).eq.0.).or.(rhoob.eq.0.))) goto 25
           if(vel(i).ne.0.) then
           drdrho(i) = w(i)
           drdu(i)   = 0.d0
           drdvel(i) = rho(i)*w(i)**3*vel(i)
 
           dmdrho(i) = w(i)**2*vel(i)*(1.d0+u(i)+dpdrho(i))
           dmdu(i)   = w(i)**2*vel(i)*(rho(i)+dpdu(i))
           dmdvel(i) = (rho(i)*(1.d0+u(i))+p(i))*w(i)**2*
     &                 (2.d0*w(i)**2-1.d0)
 
           dedrho(i) = (1.d0+u(i)+dpdrho(i))*w(i)**2-dpdrho(i)-w(i)
           dedu(i)   = w(i)**2*(rho(i)+vel(i)**2*dpdu(i))
           dedvel(i) = 2.d0*(rho(i)*(1.d0+u(i))+p(i))*w(i)**4*vel(i)-
     &                 rho(i)*w(i)**3*vel(i)
 
           incvelr(i) = (dmdrho(i)*dedu(i)-dmdu(i)*dedrho(i))/
     &                   (dmdu(i)*dedvel(i)-dmdvel(i)*dedu(i))
           incvelm(i) = (dedrho(i)*drdu(i)-dedu(i)*drdrho(i))/
     &                   (dedu(i)*drdvel(i)-dedvel(i)*drdu(i))
           incvele(i) = (drdrho(i)*dmdu(i)-drdu(i)*dmdrho(i))/
     &                   (drdu(i)*dmdvel(i)-drdvel(i)*dmdu(i))
 
           incur(i)   = (dmdrho(i)*dedvel(i)-dmdvel(i)*dedrho(i))/
     &                   (dmdvel(i)*dedu(i)-dmdu(i)*dedvel(i))
           incum(i)   = (dedrho(i)*drdvel(i)-dedvel(i)*drdrho(i))/
     &                   (dedvel(i)*drdu(i)-dedu(i)*drdvel(i))
           incue(i)   = (drdrho(i)*dmdvel(i)-drdvel(i)*dmdrho(i))/
     &                   (drdvel(i)*dmdu(i)-drdu(i)*dmdvel(i))
 
           dpdr(i) = (dpdrho(i)+dpdu(i)*incur(i))/
     &               (drdrho(i)+drdu(i)*incur(i)+drdvel(i)*incvelr(i))
           dpdm(i) = (dpdrho(i)+dpdu(i)*incum(i))/
     &               (dmdrho(i)+dmdu(i)*incum(i)+dmdvel(i)*incvelm(i))
           dpde(i) = (dpdrho(i)+dpdu(i)*incue(i))/
     &               (dedrho(i)+dedu(i)*incue(i)+dedvel(i)*incvele(i))
 
        else
 
           dpdr(i) = dpdrho(i)-u(i)*dpdu(i)/rho(i)
           dpdm(i) = 0.d0
           dpde(i) = dpdu(i)/rho(i)
 
        end if
 
25         continue
 
c       --- eigenvectors
        do 55 i=0,ns
        if ((i.eq.0).and.((rhoib.eq.0.).or.(rhom(1).eq.0.))) goto 55
        if (((i.ne.0).and.(i.ne.ns)).and.
     &      ((rhop(i).eq.0.).or.(rhom(i+1).eq.0.))) goto 55
        if ((i.eq.ns).and.((rhop(ns).eq.0.).or.(rhoob.eq.0.))) goto 55
        do 50 j=1,3
           if (j.eq.2.and.vel(i).eq.0.) then
           rr1(1,j,i) =  dpde(i)/(dpde(i)-dpdr(i))
           else
           rr1(1,j,i) = (landa(j,i)-vel(i)*
     &              (1.d0+dpde(i)+landa(j,i)*dpdm(i)))/
     &              ((landa(j,i)-vel(i))*
     &              (1.d0+u(i)+p(i)/rho(i))*w(i)-
     &              vel(i)*(dpde(i)-dpdr(i)))
           end if
           rr1(2,j,i) = landa(j,i)
           rr1(3,j,i) = 1.d0-rr1(1,j,i)
50         continue

           if(ievol.eq.2)then

           bc(1,1,i)=x(i)
           bc(1,2,i)=0.d0
           bc(1,3,i)=0.d0
           bc(2,1,i)=0.d0
           bc(2,2,i)=1.d0
           bc(2,3,i)=0.d0
           bc(3,1,i)=1.d0/x(i)-1.d0
           bc(3,2,i)=0.d0
           bc(3,3,i)=1.d0
            do j=1,3
            do k=1,3
            aa=0.d0
            do l=1,3
            aa= aa + bc(j,l,i)*rr1(l,k,i)
            end do
            rr(j,k,i) = aa
            end do
            end do

             else
             do j=1,3
                do k=1,3
                     aa=0.d0
                 do l=1,3
                  aa= aa + bc(j,l,i)*rr1(l,k,i)
                         end do
                     rr(j,k,i) =rr1(j,k,i) 
                 end do
                     end do
            end if

55      continue

 
c       --- inverting the eigenvector's matrix
 
        do 60 i=0,ns
        if ((i.eq.0).and.((rhoib.eq.0.).or.(rhom(1).eq.0.))) goto 60
        if (((i.ne.0).and.(i.ne.ns)).and.
     &      ((rhop(i).eq.0.).or.(rhom(i+1).eq.0.))) goto 60
        if ((i.eq.ns).and.((rhop(ns).eq.0.).or.(rhoob.eq.0.))) goto 60
           detrr = rr(1,1,i)*(rr(2,2,i)*rr(3,3,i)-
     &                        rr(2,3,i)*rr(3,2,i))-
     &             rr(2,1,i)*(rr(1,2,i)*rr(3,3,i)-
     &                        rr(1,3,i)*rr(3,2,i))+
     &             rr(3,1,i)*(rr(1,2,i)*rr(2,3,i)-
     &                        rr(1,3,i)*rr(2,2,i))
 
          rrinv(1,1,i) = (rr(2,2,i)*rr(3,3,i)-rr(2,3,i)*rr(3,2,i))/detrr
 
          rrinv(1,2,i) = (rr(1,3,i)*rr(3,2,i)-rr(1,2,i)*rr(3,3,i))/detrr
 
          rrinv(1,3,i) = (rr(1,2,i)*rr(2,3,i)-rr(1,3,i)*rr(2,2,i))/detrr
 
          rrinv(2,1,i) = (rr(2,3,i)*rr(3,1,i)-rr(2,1,i)*rr(3,3,i))/detrr
 
          rrinv(2,2,i) = (rr(1,1,i)*rr(3,3,i)-rr(1,3,i)*rr(3,1,i))/detrr
 
          rrinv(2,3,i) = (rr(1,3,i)*rr(2,1,i)-rr(1,1,i)*rr(2,3,i))/detrr
 
          rrinv(3,1,i) = (rr(2,1,i)*rr(3,2,i)-rr(2,2,i)*rr(3,1,i))/detrr
 
          rrinv(3,2,i) = (rr(1,2,i)*rr(3,1,i)-rr(1,1,i)*rr(3,2,i))/detrr
 
          rrinv(3,3,i) = (rr(1,1,i)*rr(2,2,i)-rr(1,2,i)*rr(2,1,i))/detrr
 
60      continue
 
c       --- friedrich's variables
 
        if ((rhoib.ne.0.).and.(rhom(1).ne.0.)) then
           deltr(0) = rm(1) - densib
           deltm(0) = mm(1) - momenib
           delte(0) = em(1) - tauldib
c          deltr(0) = rm(2) - rp(1)
c          deltm(0) = mm(2) - mp(1)
c          delte(0) = em(2) - ep(1)
           do 65 j=1,3
              beta(j,0) = rrinv(j,1,0)*deltr(0)+
     &                    rrinv(j,2,0)*deltm(0)+
     &                    rrinv(j,3,0)*delte(0)
65            continue
        end if
 
        do 80 i=1,ns-1
        if ((rhop(i).eq.0.).or.(rhom(i+1).eq.0.)) goto 80
           deltr(i) = rm(i+1) - rp(i)
           deltm(i) = mm(i+1) - mp(i)
           delte(i) = em(i+1) - ep(i)
           do 70 j=1,3
              beta(j,i) = rrinv(j,1,i)*deltr(i)+
     &                    rrinv(j,2,i)*deltm(i)+
     &                    rrinv(j,3,i)*delte(i)
70         continue
80      continue
 
        if ((rhop(ns).ne.0.).and.(rhoob.ne.0.)) then
           deltr(ns) = -rp(ns) + densob
           deltm(ns) = -mp(ns) + momenob
           delte(ns) = -ep(ns) + tauldob
           do 85 j=1,3
              beta(j,ns) = rrinv(j,1,ns)*deltr(ns)+
     &                       rrinv(j,2,ns)*deltm(ns)+
     &                       rrinv(j,3,ns)*delte(ns)
85            continue
        end if
c       ---
        do 90 i=0,ns
           lmax     = dmax1(landa1(i)-(velp(i)-csp(i))/
     &                (1.d0-velp(i)*csp(i)),(velm(i+1)-csm(i+1))/
     &                (1.d0-velm(i+1)*csm(i+1))-landa1(i))
           epsi1(i) = dmax1(0.d0,lmax)
 
           lmax     = dmax1(landa2(i)-velp(i),velm(i+1)-landa2(i))
           epsi2(i) = dmax1(0.d0,lmax)
 
           lmax     = dmax1(landa3(i)-(velp(i)+csp(i))/
     &                (1.d0+velp(i)*csp(i)),(velm(i+1)+csm(i+1))/
     &                (1.d0+velm(i+1)*csm(i+1))-landa3(i))
           epsi3(i) = dmax1(0.d0,lmax)
 
           psi1(i)  = dmax1(dabs(landa1(i)),epsi1(i))
           psi2(i)  = dmax1(dabs(landa2(i)),epsi2(i))
           psi3(i)  = dmax1(dabs(landa3(i)),epsi3(i))
90         continue
 
c       --- numerical viscosity
        do 100 i=0,ns
        if (((i.eq.0).and.(rhoib.ne.0.).and.(rhom(1).ne.0.)).or.
     &      ((i.ne.0).and.(i.ne.ns).and.(rhop(i).ne.0.).and.
     &                                    (rhom(i+1).ne.0.)).or.
     &      ((i.eq.ns).and.(rhop(ns).ne.0.).and.(rhoob.ne.0.))) then
           q1(i) = dabs(landa(1,i))*beta(1,i)*rr(1,1,i)+
     &             dabs(landa(2,i))*beta(2,i)*rr(1,2,i)+
     &             dabs(landa(3,i))*beta(3,i)*rr(1,3,i)
 
           q2(i) = dabs(landa(1,i))*beta(1,i)*rr(2,1,i)+
     &             dabs(landa(2,i))*beta(2,i)*rr(2,2,i)+
     &             dabs(landa(3,i))*beta(3,i)*rr(2,3,i)
 
           q3(i) = dabs(landa(1,i))*beta(1,i)*rr(3,1,i)+
     &             dabs(landa(2,i))*beta(2,i)*rr(3,2,i)+
     &             dabs(landa(3,i))*beta(3,i)*rr(3,3,i)
 
           q1(i) = psi1(i)*beta(1,i)*rr(1,1,i)+
     &             psi2(i)*beta(2,i)*rr(1,2,i)+
     &             psi3(i)*beta(3,i)*rr(1,3,i)
 
           q2(i) = psi1(i)*beta(1,i)*rr(2,1,i)+
     &             psi2(i)*beta(2,i)*rr(2,2,i)+
     &             psi3(i)*beta(3,i)*rr(2,3,i)
 
           q3(i) = psi1(i)*beta(1,i)*rr(3,1,i)+
     &             psi2(i)*beta(2,i)*rr(3,2,i)+
     &             psi3(i)*beta(3,i)*rr(3,3,i)
           else
           q1(i) = 0.d0
           q2(i) = 0.d0
           q3(i) = 0.d0
           end if
100        continue
 
 
c        write(*,*)q3(0),q3(1),q3(2),q3(3)
 
        return
        end
 
 
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
        subroutine michel(n,j,rad,u,v,rho,d,gamma)
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

        implicit none

        integer         nmax,nmaxp
        parameter      (nmax = 2000,nmaxp=nmax+1)

c       --- arguments
        integer         n,j
        doubleprecision rad(-2:nmax),u(-2:nmax),
     1  v(-2:nmax),rho(-2:nmax),d(-2:nmax)

c       --- common blocks
        doubleprecision k
        common  /k/     k

        doubleprecision gamma,hru,fu,dfdu

        doubleprecision c1,c3
        common  /mcons/ c1,c3

        doubleprecision rc,uc,rhoc
        common  /crit/  rc,uc,rhoc

c       --- internal variables
        integer         i,it,maxit
        doubleprecision tol
        doubleprecision cc1(-2:nmax),cc3(-2:nmax)
        doubleprecision x2
        doubleprecision ou(-2:nmax)
        tol = 1.d-12
        maxit = 100
        do 10 i=j,n
           if (rad(i).lt.rc) then
              ou(i) = uc+1.
           else
              ou(i) = 1.d-5
           end if
           it = 0
5          it = it + 1
          hru = gamma*k*(c1/ou(i)/rad(i)**2)**(gamma-1.d0)/(gamma-1.d0)
           fu  = (hru+1.d0)**2*(1.d0-2.d0/rad(i)+ou(i)**2)-c3
           dfdu= 2.d0*(hru+1)*((1.d0-gamma)*hru*(1.d0-2.d0/rad(i)+
     &           ou(i)**2)+ou(i)**2*(hru+1.d0))/ou(i)
           u(i) = dmax1(1.d-5,ou(i)-fu/dfdu)
           if (dabs((u(i)-ou(i))/u(i)).lt.tol) then
              x2 = 1.d0/(1.d0-2.d0/rad(i))
              v(i) = dsqrt(x2*u(i)**2/(1.d0+x2*u(i)**2))
              rho(i) = c1/u(i)/rad(i)**2
              d(i) = c1*dsqrt(x2)/v(i)/rad(i)**2
              v(i) = -v(i)                      ! accretion
              cc1(i) = rho(i)*u(i)*rad(i)**2
              cc3(i) = (gamma*k*rho(i)**(gamma-1.d0)/
     &                 (gamma-1.d0)+1.d0)**2*(1.d0-2.d0/rad(i)+u(i)**2)
              print*, 'c1(',i,') = ', cc1(i)
              print*, 'c3(',i,') = ', cc3(i)
           else
              if (it.lt.maxit) then
                 ou(i) = u(i)
                 goto 5
              else
                 v(i) = -1.d0
                 rho(i) = -1.d0
                 d(i) = -1.d0
              end if
           end if
10      continue
        return
        end
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
        subroutine michel1(n,rad,u,v,rho,d,gamma)
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

        implicit none

        integer         nmax,nmaxp
        parameter      (nmax = 2000,nmaxp=nmax+1)

c       --- arguments
        integer         n
        doubleprecision rad(1),u(1),v(1),rho(1),d(1)

c       --- common blocks
        doubleprecision k
        common  /k/     k

        doubleprecision gamma

        doubleprecision c1,c3
        common  /mcons/ c1,c3

        doubleprecision rc,uc,rhoc
        common  /crit/  rc,uc,rhoc

c       --- internal variables
        integer         i,it,maxit
        doubleprecision tol
        doubleprecision cc1(-2:nmax),cc3(-2:nmax)
        doubleprecision x2,hru,fu,dfdu
        doubleprecision ou(-2:nmax)
        tol = 1.d-12
        maxit = 100
        do 10 i=1,1
           if (rad(i).lt.rc) then
              ou(i) = uc+1.
           else
              ou(i) = 1.d-5
           end if
           it = 0
5          it = it + 1
           hru = gamma*k*(c1/ou(i)/rad(i)**2)**(gamma-1.d0)/(gamma-1.d0)
           fu  = (hru+1.d0)**2*(1.d0-2.d0/rad(i)+ou(i)**2)-c3
           dfdu= 2.d0*(hru+1)*((1.d0-gamma)*hru*(1.d0-2.d0/rad(i)+
     &           ou(i)**2)+ou(i)**2*(hru+1.d0))/ou(i)
           u(i) = dmax1(1.d-5,ou(i)-fu/dfdu)
           if (dabs((u(i)-ou(i))/u(i)).lt.tol) then
              x2 = 1.d0/(1.d0-2.d0/rad(i))
              v(i) = dsqrt(x2*u(i)**2/(1.d0+x2*u(i)**2))
              rho(i) = c1/u(i)/rad(i)**2
              d(i) = c1*dsqrt(x2)/v(i)/rad(i)**2
              v(i) = -v(i)                      ! accretion
              cc1(i) = rho(i)*u(i)*rad(i)**2
              cc3(i) = (gamma*k*rho(i)**(gamma-1.d0)/
     &                 (gamma-1.d0)+1.d0)**2*(1.d0-2.d0/rad(i)+u(i)**2)
              print*, 'c1(',i,') = ', cc1(i)
              print*, 'c3(',i,') = ', cc3(i)
           else
              if (it.lt.maxit) then
                 ou(i) = u(i)
                 goto 5
              else
                 v(i) = -1.d0
                 rho(i) = -1.d0
                 d(i) = -1.d0
              end if
           end if
10      continue
        return
        end


c     ******************************************************************
      subroutine numvis(ns,rp,rm,mp,mm,ep,em,rhop,rhom,velp,velm,up,
     1                  um,yep,yem,pp,pm,csp,csm,gp,gm,dpdrhp,dpdrhm,dpdup,
     1                  dpdum,fd,landa1,landa2,landa3,q1,q2,q3,x1,peos,
     1                   itest,inew,ievol,t_old,p_prev1)
c     ******************************************************************
      implicit none
      integer nmax,itest,inew,ievol
      parameter (nmax=2000)
      integer ns
      double precision rrs(-2:nmax),rxp(-2:nmax),rxn(-2:nmax),rxalfa(-2:nmax),
     1      rxh(-2:nmax),rra(-2:nmax),rrx(-2:nmax),rmun(-2:nmax),rmup(-2:nmax),
     1 rmua(-2:nmax),rmue(-2:nmax),rdpdn(-2:nmax),rdpdt(-2:nmax),rdudn(-2:nmax),
     1 rdudt(-2:nmax),rdemudy(-2:nmax)
       common/vareos/rrs,rxp,rxn,rxalfa,rxh,rra,rrx,rmun,rmup,rmua,
     1                 rmue,rdpdn,rdpdt,rdudn,rdudt,rdemudy
      doubleprecision rp(-2:nmax),rm(-2:nmax),mp(-2:nmax),t_old(-2:nmax),p_prev1(-2:nmax),
     1                mm(-2:nmax),ep(-2:nmax),yep(-2:nmax),yem(-2:nmax),fd(-2:nmax),
     1                em(-2:nmax),pp(-2:nmax),pm(-2:nmax),rhop(-2:nmax),
     1                rhom(-2:nmax),velp(-2:nmax),velm(-2:nmax),dpdu(-2:nmax),
     1                up(-2:nmax),x(-2:nmax),x1(-2:nmax),
     1                um(-2:nmax),csp(-2:nmax),csm(-2:nmax),
     1                gp(-2:nmax),gm(-2:nmax),g(-2:nmax),
     1                dpdrhp(-2:nmax),dpdrhm(-2:nmax),
     1                dpdup(-2:nmax),dpdum(-2:nmax),cye(-2:nmax)
      doubleprecision landa1(-2:nmax),landa2(-2:nmax),landa3(-2:nmax)
      doubleprecision q1(-2:nmax),q2(-2:nmax),q3(-2:nmax)
      integer i,j
      doubleprecision w(-2:nmax),detrr
      doubleprecision rrinv(3,3,-2:nmax),rr(3,3,-2:nmax),
     1                landa(3,-2:nmax),landal(3,-2:nmax),
     1                landar(3,-2:nmax), psi1(-2:nmax),
     1                 psi2(-2:nmax),psi3(-2:nmax),
     1                 scrch5(-2:nmax)
      doubleprecision vel(-2:nmax),cs(-2:nmax),rho(-2:nmax),
     1                u(-2:nmax),p(-2:nmax),
     1                dpdrh(-2:nmax)
      doubleprecision deltr(-2:nmax),deltm(-2:nmax),delte(-2:nmax)
      doubleprecision beta(3,-2:nmax),h(-2:nmax),gamma,peos(7)
c      write(*,*)rhop(0),rhom(1) 
c     mean values at interfaces ****************************************

      if(ievol.eq.2)then
            do i=0,ns
          x(i)=x1(i)
        end do
              else
            do i=0,ns
                  x(i)=1.d0
                end do
              end if

      do 3 i=0,ns
        vel(i)    = (velp(i) + velm(i+1))/2.d0
c        p(i)      = (pp(i) + pm(i+1))/2.d0
c        if (p(i).ne.0.) then
          w(i)      = 1./dsqrt(1.-vel(i)**2)
c          cs(i)     = (csp(i) + csm(i+1))/2.d0
          rho(i)    = (rhop(i) + rhom(i+1))/2.d0
          u(i)      = (up(i) + um(i+1))/2.d0
c          p(i)      = (pp(i) + pm(i+1))/2.d0
c          dpdrh(i)  = (dpdrhp(i) + dpdrhm(i+1))/2.d0
c          dpdu(i)   = (dpdup(i) + dpdum(i+1))/2.d0
c        end if
 3      continue
c     eigenvalues *****************************************************
          if(itest.ne.0)then
          gamma=peos(2)
          end if

c         write(*,*)gamma

          if(itest.eq.0)then
                    do i=0,ns
                    if(rho(i).ne.0)then
           if(fd(i).ge.0.d0)then
               cye(i)=yep(i)
           else
               cye(i)=yem(i+1)
            end if
c            write(*,*),'numvis',cye(i)
                    call eos(peos,u(i),rho(i),
     1                 p(i),g(i),cs(i),dpdrh(i),dpdu(i),inew,cye(i),t_old(i),p_prev1(i),i
     1                 ,rrs(i),rxp(i),rxn(i),rxalfa(i),rxh(i),rra(i),
     1                 rrx(i),rmun(i),rmup(i),rmua(i),rmue(i),
     1                 rdpdn(i),rdpdt(i),rdudn(i),rdudt(i),rdemudy(i))


        h(i)     = 1.d0 + u(i) + p(i)/rho(i)
                    end if
                    end do
           else
          do i=0,ns
            p(i)=(gamma-1.d0)*rho(i)*u(i)
              dpdrh(i)=(gamma-1.d0)*u(i)
        dpdu(i)=(gamma-1.d0)*rho(i)
          cs(i)=dsqrt((dpdrh(i)+p(i)/rho(i)**2*dpdu(i))
     1/(1.+u(i)+p(i)/rho(i)))
        h(i)     = 1.d0 + u(i) + p(i)/rho(i)
           end do
           end if




         do 5 i=0,ns
        if (p(i).ne.0) then
          landa(1,i) = (vel(i)-cs(i))/(1.-vel(i)*cs(i))
          landa1(i)  = landa(1,i)
          landa(2,i) = vel(i)
          landa2(i)  = landa(2,i)
          landa(3,i) = (vel(i)+cs(i))/(1.+vel(i)*cs(i))
          landa3(i)  = landa(3,i)
          landal(1,i) = (velp(i)-csp(i))/(1.-velp(i)*csp(i))
          landal(2,i) = velp(i)
          landal(3,i) = (velp(i)+csp(i))/(1.+velp(i)*csp(i))
          landar(1,i) = (velm(i+1)-csm(i+1))/(1.-velm(i+1)*csm(i+1))
          landar(2,i) = velm(i+1)
          landar(3,i) = (velm(i+1)+csm(i+1))/(1.+velm(i+1)*csm(i+1))
        end if
    5 continue
 
c     eigenvectors *****************************************************
      do 55 i=0,ns
      if ((p(i).eq.0).or.((rhop(i).eq.0.).or.(rhom(i+1).eq.0.))) goto 55
        do 50 j=1,3
            if(j.eq.2)then
            rr(1,j,i) =-x(i)*dpdu(i)/rho(i)/h(i)/w(i)/
     1      (cs(i)**2-dpdu(i)/rho(i))
            else
       rr(1,j,i) =x(i)*(1-landa(j,i)*vel(i))/h(i)/w(i)/(1.d0-vel(i)**2)
            end if
          rr(2,j,i) = landa(j,i)
          rr(3,j,i) = 1.d0-rr(1,j,i)
   50   continue
   55 continue
 
c     inverting the eigenvector's matrix********************************
      do 60 i=0,ns
      if ((p(i).eq.0).or.((rhop(i).eq.0.).or.(rhom(i+1).eq.0.))) goto 60
        detrr = rr(1,1,i)*(rr(2,2,i)*rr(3,3,i)-
     1          rr(2,3,i)*rr(3,2,i))-
     1          rr(2,1,i)*(rr(1,2,i)*rr(3,3,i)-
     1          rr(1,3,i)*rr(3,2,i))+
     1          rr(3,1,i)*(rr(1,2,i)*rr(2,3,i)-
     1          rr(1,3,i)*rr(2,2,i))
 
        rrinv(1,1,i) = (rr(2,2,i)*rr(3,3,i)-rr(2,3,i)*rr(3,2,i))/detrr
 
        rrinv(1,2,i) = (rr(1,3,i)*rr(3,2,i)-rr(1,2,i)*rr(3,3,i))/detrr
 
        rrinv(1,3,i) = (rr(1,2,i)*rr(2,3,i)-rr(1,3,i)*rr(2,2,i))/detrr
 
        rrinv(2,1,i) = (rr(2,3,i)*rr(3,1,i)-rr(2,1,i)*rr(3,3,i))/detrr
 
        rrinv(2,2,i) = (rr(1,1,i)*rr(3,3,i)-rr(1,3,i)*rr(3,1,i))/detrr
 
        rrinv(2,3,i) = (rr(1,3,i)*rr(2,1,i)-rr(1,1,i)*rr(2,3,i))/detrr
 
        rrinv(3,1,i) = (rr(2,1,i)*rr(3,2,i)-rr(2,2,i)*rr(3,1,i))/detrr
 
        rrinv(3,2,i) = (rr(1,2,i)*rr(3,1,i)-rr(1,1,i)*rr(3,2,i))/detrr
 
        rrinv(3,3,i) = (rr(1,1,i)*rr(2,2,i)-rr(1,2,i)*rr(2,1,i))/detrr
 
   60 continue
c     friedrich's variables ********************************************
      do 80 i=0,ns
      if ((rhop(i).eq.0.).or.(rhom(i+1).eq.0.)) goto 80
        deltr(i) = rm(i+1) - rp(i)
        deltm(i) = mm(i+1) - mp(i)
        delte(i) = em(i+1) - ep(i)
        if (p(i).ne.0.) then
          do 70 j=1,3
            beta(j,i) = rrinv(j,1,i)*deltr(i)+
     1                  rrinv(j,2,i)*deltm(i)+
     1                  rrinv(j,3,i)*delte(i)
   70     continue
        end if
   80 continue
 
c     numerical viscosity **********************************************
      do 100 i=0,ns
      if ((rhop(i).ne.0.).and.(rhom(i+1).ne.0.)) then
        if (p(i).ne.0) then
         scrch5(i) = dmax1(0.d0,landa(1,i)-landal(1,i))
         scrch5(i) = dmax1(scrch5(i),landar(1,i)-landa(1,i))
         scrch5(i)=0.d0
         psi1(i)   = dmax1(dabs(landa(1,i)),scrch5(i))
c         psi1(i)   = dmax1(dabs(lamb1l(i)),dabs(lamb1r(i)))

         scrch5(i) = dmax1(0.d0,landa(2,i)-landal(2,i))
         scrch5(i) = dmax1(scrch5(i),landar(2,i)-landa(2,i))
         scrch5(i)=0.d0
         psi2(i)   = dmax1(dabs(landa(2,i)),scrch5(i))
c         psi2(i)   = dmax1(dabs(lamb2l(i)),dabs(lamb2r(i)))

         scrch5(i) = dmax1(0.d0,landa(3,i)-landal(3,i))
         scrch5(i) = dmax1(scrch5(i),landar(3,i)-landa(3,i))
         scrch5(i)=0.d0
         psi3(i)   = dmax1(dabs(landa(3,i)),scrch5(i))
c         psi4(i)   = dmax1(dabs(lamb4l(i)),dabs(lamb4r(i)))
          q1(i) = psi1(i)*beta(1,i)*rr(1,1,i)+
     1            psi2(i)*beta(2,i)*rr(1,2,i)+
     1            psi3(i)*beta(3,i)*rr(1,3,i)
 
          q2(i) = psi1(i)*beta(1,i)*rr(2,1,i)+
     1            psi2(i)*beta(2,i)*rr(2,2,i)+
     1            psi3(i)*beta(3,i)*rr(2,3,i)
 
          q3(i) = psi1(i)*beta(1,i)*rr(3,1,i)+
     1            psi2(i)*beta(2,i)*rr(3,2,i)+
     1            psi3(i)*beta(3,i)*rr(3,3,i)
        else
          q1(i) = dabs(vel(i))*deltr(i)
          q2(i) = dabs(vel(i))*deltm(i)
          q3(i) = dabs(vel(i))*delte(i)
        end if
      else
        q1(i) = 0.d0
        q2(i) = 0.d0
        q3(i) = 0.d0
      end if
  100 continue
 
      return
      end

        SUBROUTINE EOSi(IEOS,enie1,rho,p,g,cs,dpdrh,dpden,inew)
        implicit none
        integer italla,nte,italla2,ieos,i,inew,il
        PARAMETER (ITALLA=154,NTE=1,ITALLA2=154)
        double precision rho,enie,p,g,cs,dpdrh,dpden,enie1

        double precision  TEMPt(NTE),RHOt(ITALLA),PRESt(ITALLA,NTE),
     1  DNBt(ITALLA,NTE),GAMt(ITALLA,NTE),DPRDt(ITALLA,NTE),
     1  DPRD0t(ITALLA,NTE),DPRTt(ITALLA,NTE),DPRT0t(ITALLA,NTE),eniet(italla,nte)
        COMMON/eosin/TEMPt,RHOt,eniet,PRESt,DNBt,GAMt,DPRDt,DPRD0t,DPRTt,DPRT0t
        integer ieci
        common/iec/ieci
        if(ieci.eq.0)then
c       ieos=3
        call eosr(ieos)
        ieci=1
        end if
 
        if(ieos.eq.3)then
        il=143
        dpden=0.d0
        end if


         if(rho.le.dnbt(1,1))then
         enie=eniet(1,1)
         g=gamt(1,1)
         p=prest(1,1)
         else if(rho.ge.dnbt(il,1))then
         enie=eniet(il,1)
         g=gamt(il,1)
         p=prest(il,1)
         else 
         do i=2,il
         if(rho.lt.dnbt(i,1))goto 10
         end do
10       enie=eniet(i-1,1)+(eniet(i,1)-eniet(i-1,1))/(dnbt(i,1)-dnbt(i-1,1))*(rho-dnbt(i-1,1))
         g=gamt(i-1,1)+(gamt(i,1)-gamt(i-1,1))/(dnbt(i,1)-dnbt(i-1,1))*(rho-dnbt(i-1,1))
         p=prest(i-1,1)+(prest(i,1)-prest(i-1,1))/(dnbt(i,1)-dnbt(i-1,1))*(rho-dnbt(i-1,1))
         if(p.lt.0)write(*,*)p,i,rho
           end if 
         dpdrh=g/rho*p
         if(inew.eq.0)then
           cs = dsqrt((dpdrh+p/rho**2*dpden)/(1.+enie1+p/rho))
             else
          cs = dsqrt(g*(g-1)*enie)
           end if

        RETURN
        END

        SUBROUTINE EOSr(IEOS)
        implicit none
        integer italla,nte,italla2,ieos,j,i
        PARAMETER (ITALLA=154,NTE=1,ITALLA2=154)


        double precision  TEMPt(NTE),RHOt(ITALLA),PRESt(ITALLA,NTE),
     1  DNBt(ITALLA,NTE),GAMt(ITALLA,NTE),DPRDt(ITALLA,NTE),eniet(italla,nte),
     1  DPRD0t(ITALLA,NTE),DPRTt(ITALLA,NTE),DPRT0t(ITALLA,NTE)
        COMMON/eosin/TEMPt,RHOt,eniet,PRESt,DNBt,GAMt,DPRDt,DPRD0t,DPRTt,DPRT0t 
        IF(IEOS.EQ.1) OPEN(12,FILE='LAMB.TAB')
        IF(IEOS.EQ.1) OPEN(13,FILE='LAMB1.TAB')
        IF(IEOS.EQ.2) OPEN(12,FILE='LAMJDA.TAB')
        IF(IEOS.EQ.2) OPEN(13,FILE='LAMJDA1.TAB')
        IF(IEOS.EQ.3) OPEN(12,FILE='/disc1/tmp/romero/tmp/eos/jda2.tab')
        IF(IEOS.EQ.3) OPEN(13,FILE='/disc1/tmp/romero/tmp/eos/jda21.tab')
        IF(IEOS.EQ.4) OPEN(12,FILE='WA.TAB')
        IF(IEOS.EQ.4) OPEN(13,FILE='WA1.TAB')
        IF(IEOS.EQ.5) OPEN(12,FILE='HSS.TAB')
        IF(IEOS.EQ.5) OPEN(13,FILE='HSS1.TAB')
        IF(IEOS.EQ.6) OPEN(12,FILE='HW1.TAB')
        IF(IEOS.EQ.6) OPEN(13,FILE='HW2.TAB')
        IF(IEOS.EQ.7) OPEN(12,FILE='JDA1.TAB')
        IF(IEOS.EQ.7) OPEN(13,FILE='JDA11.TAB')
        write(*,*)'hola'
        DO 1 J=1,NTE
        DO 2 I=1,ITALLA2
        READ(12,3) TEMPt(J),RHOt(I),PRESt(I,J),DNBt(I,J),GAMt(I,J)
        IF(GAMt(I,J).LE.0.)GAMt(I,J)=1.D-5
 3      FORMAT(5(1X,1PD14.6))
        READ(13,9) DPRDt(I,J),DPRD0t(I,J),DPRTt(I,J),DPRT0t(I,J)
 9      FORMAT(4(1X,1PD14.6))
 2      CONTINUE
 1      CONTINUE
        CLOSE(12)
        CLOSE(13)
        do i=1,italla
        dnbt(i,1)=dnbt(i,1)*1.674827d-4*1.d14*6.673d-8/2.997924581d10**2*1.d10
        rhot(i)=rhot(i)*1.d14*6.673d-8/2.997924581d10**2*1.d10
        prest(i,1)=prest(i,1)*1.d34*6.673d-8/2.997924581d10**4*1.d10
        eniet(i,1)=rhot(i)/dnbt(i,1)-1.d0
        end do
        RETURN
        END
        
        
      subroutine camye(ns,dt,rad,radm,ou,u,dens,told)
      implicit none
      integer nmax,i,ns
      parameter (nmax=2000)

      doubleprecision dt,radm(-2:nmax),ou(-2:nmax),told(-2:nmax),
     1                u(-2:nmax),rad(-2:nmax),dens(-2:nmax),
     1                rrr(-2:nmax),rrr1(-2:nmax)


      call dye1(told,rrr,rrr1)

      do 10 i=1,ns
      rrr1(i)=0.d0
c      rrr(i)=0.d0
      u(i) = ou(i) - (dt*rrr(i)/299.79245d+3*dens(i))/(1.+dt*rrr1(i)/299.79245d+3)

 10   continue

      return
      end
      
      
       subroutine dye1(t_old,rrr,rrr1)
       implicit none
       integer         nmax,i
	parameter       (nmax=2000)

       double precision rrs(-2:nmax),rxp(-2:nmax),rxn(-2:nmax),rxalfa(-2:nmax),
     1      rxh(-2:nmax),rra(-2:nmax),rrx(-2:nmax),rmun(-2:nmax),rmup(-2:nmax),
     1 rmua(-2:nmax),rmue(-2:nmax),rdpdn(-2:nmax),rdpdt(-2:nmax),rdudn(-2:nmax),
     1 rdudt(-2:nmax),rdemudy(-2:nmax)
       common/vareos/rrs,rxp,rxn,rxalfa,rxh,rra,rrx,rmun,rmup,rmua,
     1                 rmue,rdpdn,rdpdt,rdudn,rdudt,rdemudy

       double precision sn,rrr(-2:nmax),rrr1(-2:nmax),sn2

       double precision t_old(-2:nmax)

       double precision tm,etanu1,etae1

       double precision mun,muprot,muhat,xnut,xprot,x,xh,a

       common/nuc1r/mun,muprot,muhat,xnut,xprot,x,xh,a

       do i=1,181
       mun=rmun(i)
       muprot=rmup(i)
       muhat=rmun(i)-rmup(i)+1.2935d0
       xnut=rxn(i)
       xprot=rxp(i)
       x=rrx(i)
       xh=rxh(i)
       a=rra(i)

       tm=t_old(i)
       etanu1=0.d0
       etae1=(rmue(i)+0.511d0)/t_old(i)
        call sn1(sn,tm,etanu1,etae1)
	rrr(i)=sn
       etae1=(rmue(i)+0.511d0+1.d-3)/t_old(i)
        call sn1(sn2,tm,etanu1,etae1)
	rrr1(i)=((sn2-sn)/1.d-3)*rdemudy(i)
       write(27,*)rrr(i),i,rmue(i)
       end do
       return 
       end


CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC 
      subroutine sn1(sn,TM,ETANU,ETAE1)
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC       
      IMPLICIT NONE
C
      DOUBLE PRECISION TM,ETANU,ETAE1,NUCLEAR1(8),sn
      DOUBLE PRECISION MUHAT,DELTA,MUN,MUPROT,XNUT,XPROT,XH,X,A
      DOUBLE PRECISION ETAPN,FNUCLI
      DOUBLE PRECISION S4E,S4N,COEF1,COEF2,COEF3,FERMI4
      COMMON/nuc1r/NUCLEAR1
C
      MUN=NUCLEAR1(1)
      MUPROT=NUCLEAR1(2)
      MUHAT=NUCLEAR1(3)
      XNUT=NUCLEAR1(4)
      XPROT=NUCLEAR1(5)
      X=NUCLEAR1(6)
      XH=NUCLEAR1(7)
      A=NUCLEAR1(8)
      DELTA=ETAE1*TM-ETANU*TM-MUHAT
C      
      ETAPN=(XNUT-XPROT)/(DEXP((MUHAT-1.2935d0)/TM)-1.)
C
      IF ((XH.EQ.0.).OR.((X*A).LT.20.0).OR.((A-X*A).GT.40)) THEN
         FNUCLI=0.D0
      ELSE
         FNUCLI=DMIN1(A*X-20,8.0)*DMIN1(40.0-(A-X*A),6.0)/A
      ENDIF   
C
      S4E = FERMI4(ETAE1)
      S4N = FERMI4(ETANU)
C
      COEF1 = DEXP(-DELTA/TM)
      COEF2 = DEXP(ETANU-ETAE1)
      COEF3 = 3.357D-3*(5.54*ETAPN + 0.432*XH*FNUCLI)
C
      SN = COEF3*TM**5*(S4E-S4N)*(1.-COEF1)/(1.-COEF2)
C
      RETURN 
      END    



CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC  
      DOUBLE PRECISION FUNCTION FERMI3(X)
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC 
      IMPLICIT NONE
      DOUBLE PRECISION X
      DOUBLE PRECISION PI2,PI4
      PARAMETER (PI2=9.869604401D0,PI4=97.409091D0)
C
      FERMI3 = X**4/4. + PI2*X**2/2. + 7.*PI4/60.

      IF (X.LT.2.D0) FERMI3 = 6.*DEXP(X)/(1.D0+0.0559*DEXP(0.9069*X))

      RETURN 
      END      
C            
C
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC      
      DOUBLE PRECISION FUNCTION FERMI4(X)
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC 
      IMPLICIT NONE
      DOUBLE PRECISION X
      DOUBLE PRECISION PI2,PI4
      PARAMETER (PI2=9.869604401D0,PI4=97.409091D0)
C
      FERMI4 = (X**5/5.+2.*PI2*X**3/3.+7.*PI4*X/15.)

      IF (X.LT.2.D0) FERMI4 = 24.*DEXP(X)/(1.D0+0.0287*DEXP(0.9257*X))

      RETURN 
      END   
     
      
