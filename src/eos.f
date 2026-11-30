      SUBROUTINE EOS(j,u,rho,p,xg,cs,ye,itfase)
*************************************************************************
***   DEFINICIO DE VARIABLES
***     INPVAR(1): TEM, ENERGIA PER BARIO  O ENTROPIA PER BARIO (MEV)
***     INPVAR(2): DENSITAT DE NUMERO DE NUCLEONS EN NUCLIS(FM^-3)
***     INPVAR(3):
***     INPVAR(4):
***     TOLD: TEMPERATURA INICIAL  (MEV)
***     YE: FRACCIO D'ELECTRONS
***     YN: FRACCIO DE NEUTRINS
***     BRYDNS: DENSITAT DE NUMERO DE BARIONS  (FM^-3)
***     PPREV : FRACCIO DE PROTONS EXTERIOR
*************************************************************************
      IMPLICIT NONE
      INCLUDE 'eos_m4c.inc'
      INCLUDE 'el_eos.inc'
      INTEGER SF,itersu,oldeosflg,nsh,iter,itfase,kk
      DOUBLE PRECISION u,rho,p,xg,cs2,cs,t_old,convfac 
C
      include 'size.inc'
      include 'eos.inc'
      double precision bryd(-2:nmax),detadu(-2:nmax),detady(-2:nmax)
      common/myvareos/bryd,detadu,detady
C
      double precision rapid(5,-2:nmax),uinput,dtem,deint
      double precision xdpdrho(-2:nmax),xdpdy(-2:nmax),xdpdu(-2:nmax)
      common /derspm / xdpdrho,xdpdy,xdpdu
      double precision brymass,chunit
      parameter (brymass=939.d0,chunit=1.3234d-6)
      save rapid
*************************************************************************
C
      itfase=0
C
      brydns = rho/brymass/chunit

      if (brydns.lt.0.d-8) then
        p  = rho*u/3.d0
        xdpdrho(j) = u/3.d0
        xdpdy(j)   = 0.d0
        xdpdu(j)   = rho/3.d0
        xg = 4.d0/3.d0
        cs = dsqrt(xg*(xg-1.d0)*u)/(1.d0+xg*u)
        tmatt(j) = 1.d0
        return
      endif
C
C
C      
      uinput = u*brymass
      inpvar(2)=rapid(2,j)
      inpvar(3)=rapid(3,j)
      inpvar(4)=rapid(4,j)
      P_PREV=rapid(1,j)
      t_old = rapid(5,j)
      FORFLG=0
      iflag=1
      sf=1
      if (ye.gt.0.51) ye=0.51d0
      if (ye.lt.0.03) ye=0.03d0
      if ((ye.gt.0.51).or.(ye.lt.0.03)) print*,'Problemes amb Ye '
c
c
c
      inpvar(1) = t_old
      itersu = 0
      convfac=1.0d0
   33 continue
      oldeosflg = eosflg
      CALL INVEOS(INPVAR,T_OLD,YE,BRYDNS,IFLAG,EOSFLG,FORFLG,
     +   SF,XPREV,P_PREV)
      if (eosflg.ne.2.and.eosflg.ne.3) then
          print*,'eosflg =',eosflg,j
      endif
c
      if (sf.ne.1) write(*,*) 'SF = ',sf, 'en la celda', j
      if (sf.ne.1) write(*,*) brydns,ye,inpvar(1) 
      deint = uinput-utot
      dtem = deint/dudt
      
      if (itersu.ge.5) then
         if (oldeosflg.ne.eosflg) then
            write(*,*) ' T. Fase en ',j
            dtem = 0.d0
            itfase = 1
         endif 
      endif
      
      if (dabs(dtem/inpvar(1)).ge.1.d-4) then
         if(eosflg.ne.oldeosflg) then 
              convfac=0.5
         else
              convfac=1.0
         endif
         itersu = itersu + 1
         inpvar(1) = inpvar(1)+dtem*convfac
         
         
         if (itersu.gt.20) then
             print*,'Ojo !!!!  mas de 20 its en EOS '
             write(*,333)itersu,j,ye,brydns,uinput,utot,inpvar(1)
         endif
         if(itersu.lt.21) goto 33
      
      endif
c
 333  format(2i4,5d16.5)
c
      if(xh.lt.1.d-10) a=0.
      p=ptot*chunit 
   
      if(gam_s.lt.0) write(*,*)'EOS','gamma = ',gam_s,sf,j,t_old
      
      xg=gam_s
      rrs(j) = stot
      rxp(j) = xprot
      rxn(j) = xnut
      rxalfa(j)= xalfa
      rxh(j) = xh
      rra(j) = a
      rrx(j) = x
      rmun(j)= mun
      rmup(j)= muprot
      rmua(j)= mualfa
      rmue(j)= musube
      rdpdn(j)= dpdn
      rdpdt(j)= dpdt
      rdudn(j)= dudn
      rdudt(j)= dudt
      rdemudy(j)= demudy
      tmatt(j)= t_old
      bryd(j)= brydns
      detadu(j) = (demudt - (musube-muhat)/t_old)/dudt/t_old
      detady(j) = (demudy+((musube-muhat)/t_old-1.d0)*dudy/dudt)/t_old
c
      xdpdrho(j) = (dpdn - dpdt*dudn/dudt)/brymass
      xdpdy(j)   = (dpdy - dpdt*dudy/dudt)*chunit     
      xdpdu(j)   = (dpdt/dudt)*chunit*brymass 
      cs2=(xdpdrho(j)+p/rho**2*xdpdu(j))/(1+u+p/rho)
      cs=dsqrt(dabs(cs2))
c
      rapid(1,j)=p_prev
      rapid(2,j)=inpvar(2)
      rapid(3,j)=inpvar(3)
      rapid(4,j)=inpvar(4)
      rapid(5,j)=t_old
c
      RETURN
C      
      ENTRY INITEOS(nsh)
      CALL loadmx()
      open(unit=65,file='rapid.dat')
      do i=-1,nmax
      if ((i.ge.1).and.(i.le.nsh)) then
        read(65,1000) (rapid(kk,i),kk=1,5)
      else      
          rapid(1,i) = 0.d0
          rapid(2,i) = 0.155
          rapid(3,i) = -15.0
          rapid(4,i) = -10.0
          rapid(5,i) = 1.d0
      endif     
      enddo
      close(65)      
      RETURN     
      
      
      ENTRY SAVEEOS(iter)
      open(unit=66,file='rapid.last',access='append')
      write(66,*) iter
      do i=1,nmax
        write(66,1000) (rapid(kk,i),kk=1,5)
      enddo
      close(66)      
      RETURN     
      
1000  format(5d16.8)    
      END
      
      
     

