ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      subroutine modinnu(first)
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      implicit none
      integer j,k,first
      double precision xxx,dy,mueq,feqe
      include 'size.inc'
      include 'neutrino.inc'
      include 'eos.inc'
      double precision bryd(-2:nmax),detadu(-2:nmax),detady(-2:nmax)
      common/myvareos/bryd,detadu,detady
      
***
      xxx = (200.d0/0.1d0)**(1.0/float(d2-1))
      dy = dlog(xxx)
      do k=1,d2
            yi(k)= dlog(0.1d0) + (float(k)-1.5)*dy
            y(k)= dlog(0.1d0) + (float(k)-1.0)*dy
            omega(k) = dexp(y(k))            
      enddo
      yi(d2+1) = yi(d2)+dy
***            
      open(unit=30,file='energy.lis')                                           
      do 20 j=1,d1
      do 10 k=1,d2
           if (tmatt(j).ne.0.d0)then 
c             mueq = rmue(j)+rmup(j)-rmun(j)
             mueq=0.d0
             u1eq(j,k) = omega(k)**3*feqe(omega(k),mueq,tmatt(j))    
           else
             u1eq(j,k)=0.d0
           endif
           v1eq(j,k) = u1eq(j,k)
           u1(j,k) = 0.d0  
           ff(j,k) = 1.d0
           u2(j,k) = 0.d0
           ov1(j,k) =  u1(j,k) 
           v1(j,k) = ov1(j,k) 
           if (j.eq.1) write(30,*) y(k),omega(k)
           
           CALL KAPPA(omega(k),kabs(j,k),bryd(j),tmatt(j),rmue(j),
     &         rxp(j),rxn(j),rmup(j),rmun(j),rxh(j),rra(j),rrx(j))
           
           ktot(j,k) = 9.0*kabs(j,k)
           
   10 continue
   20 continue
      close(30)
*** 
c      if (first.ne.0) then
c       open (46,form='unformatted',file='neutrino.dat')
c       do j=1,181
c          read(46) (v1(j,k),k=1,d2)
c       enddo
c       close(46)
c      endif
     
      return
      end


cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      subroutine nucaptures(ns,dt,vel,p)
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      implicit none
      include 'size.inc'
      include 'grid.inc'
      include 'neutrino.inc'
      include 'eos.inc'
C
      integer j,k,ns
      double precision dt,dtc
      double precision du0(d2+2),t(2,2),s0(d2+2),v(2,d2),h(2,d2)
      double precision mueq,feqe,dtau,pnu(-2:nmax),dsmom
      doubleprecision dens(-2:nmax),momen(-2:nmax),tauld(-2:nmax),
     &                rye(-2:nmax),vel(-2:nmax),p(-2:nmax)
      common /u/dens,momen,tauld,rye
C     
      double precision bryd(-2:nmax),detadu(-2:nmax),detady(-2:nmax)
      common/myvareos/bryd,detadu,detady
  
      double precision pi,hbarc,brymass,chunit,const,sum
      parameter(pi=3.141592653589793238d0, chunit=1.3234d-6)
      parameter(hbarc=197.3270536d0, brymass=939.d0)
      const = brymass*chunit/(2.d0*pi**2*hbarc**3)
C
      do j=1,ns
         sum = 0.d0
c         mueq = rmue(j) + rmup(j) - rmun(j)
         mueq = 0.d0
      do k=1,d2
         u1eq(j,k) = omega(k)**3*feqe(omega(k),mueq,tmatt(j))
         v1eq(j,k) = u1eq(j,k)*ww(j)*x1(j)
         sum = sum + (yi(k+1)-yi(k))*omega(k)*u1(j,k)
      enddo
         pnu(j) = chunit*sum/(6.d0*pi**2*hbarc**3)
      enddo
         pnu(0) = pnu(1)
         pnu(ns+1)= pnu(ns)
C     
      do j=1,ns
         dtc=dt*alpha1(j)/ww(j)
         call getmat0(j,dtc,v,h,t,s0)
         call bandmat(v,h,t,s0,du0)
         
         dsmom = -dt*ww(j)*alpha1(j)*
     &      (pnu(j+1)-pnu(j-1))/(rad(j+1)-rad(j-1))
C
         if (dens(j).ne.0.d0) then
           dtau = (ww(j)/x1(j))*du0(d2+1)/939.d0
           tauld(j) = tauld(j) + dtau + vel(j)*dsmom
           momen(j) = momen(j) + vel(j)*dtau + dsmom
           rye(j) = rye(j) + du0(d2+2)
         endif

         do k=1,d2
            v1(j,k) = v1(j,k) + du0(k)
cc            if (kabs(j,k).lt.1.d2) v1(j,k)=0.d0
         enddo
      enddo

      return
      end



      
      

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      subroutine getmat0(j,dt,v,h,t,s0)
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      implicit none
      integer j,k
      include 'size.inc'
      include 'grid.inc'
      include 'neutrino.inc'
      include 'eos.inc'
      double precision bryd(-2:nmax),detadu(-2:nmax),detady(-2:nmax)
      common/myvareos/bryd,detadu,detady
                        
      double precision t(2,2),s0(d2+2),d(d2),v(2,d2),h(2,d2)
      double precision dt,dw,const,rhoinv
      double precision arg,mueq,deeq,sum1,sum2,sum3,sum4
      double precision pi,hbarc,brymass,chunit
      parameter(pi=3.141592653589793238d0, chunit=1.3234d-6)
      parameter(hbarc=197.3270536d0, brymass=939.d0)
c 
c-----------------------------------------------------------------------
c-------------------  Opacities ----------------------------------------
c-----------------------------------------------------------------------
      do k=1,d2
        CALL KAPPA(omega(k),kabs(j,k),bryd(j),tmatt(j),rmue(j),
     &         rxp(j),rxn(j),rmup(j),rmun(j),rxh(j),rra(j),rrx(j))
      enddo
c-----------------------------------------------------------------------
c
      const = brymass*chunit/(2.d0*pi**2*hbarc**3)
      rhoinv = 1.d0/(brymass*bryd(j))
c      mueq = rmue(j)+rmup(j)-rmun(j)
      mueq = 0.d0
c
c-----------------------------------------------------------------------
c      
      do k=1,d2
c
c-----------------------------------------------------------------------
c-------------  NEUTRINO-MATTER COUPLING MATRIX ELEMENTS ---------------
c-----------------------------------------------------------------------
        dw = (yi(k+1)-yi(k))*omega(k)
        arg  = (omega(k)-mueq)/tmatt(j)
        if (arg.lt.30.d0) then
           deeq = dw*omega(k)**3/(2.d0*dcosh(0.5d0*arg))**2
        else
           deeq = 0.d0
        endif 
c-----------------------------------------------------------------------
c-------------------  B Matrix   ---------------------------------------
c-----------------------------------------------------------------------
        d(k) = 1.d0 + dt*kabs(j,k) 
c-----------------------------------------------------------------------
c-------------------  V Matrix   ---------------------------------------
c-----------------------------------------------------------------------
        v(1,k) = -dt*kabs(j,k)*deeq*rhoinv*detadu(j)/d(k)
        v(2,k) = -dt*kabs(j,k)*deeq*rhoinv*detady(j)/d(k)
c-----------------------------------------------------------------------
c-------------------  H Matrix   ---------------------------------------
c-----------------------------------------------------------------------
        h(1,k) = -dt*const*kabs(j,k)*dw
        h(2,k) = -dt*const*kabs(j,k)*dw/omega(k)
c-----------------------------------------------------------------------
c-------------  SOURCE TERMS  ------------------------------------------
c-----------------------------------------------------------------------
        s0(k) = dt*kabs(j,k)*(v1eq(j,k)-v1(j,k))/d(k)
c-----------------------------------------------------------------------
c      
        enddo
c
      
c-----------------------------------------------------------------------
c-------------------  T Matrix  ----------------------------------------
c-----------------------------------------------------------------------
        sum1 = 0.d0
        sum2 = 0.d0
        sum3 = 0.d0
        sum4 = 0.d0
c
        do k=1,d2  
           dw = (yi(k+1)-yi(k))*omega(k)
           arg  = (omega(k)-mueq)/tmatt(j)
           if (arg.lt.30.d0) then
            deeq = dw*omega(k)**3/(2.d0*dcosh(0.5d0*arg))**2
           else
            deeq = 0.d0
           endif 
           sum1 = sum1+kabs(j,k)*deeq*detadu(j)
           sum2 = sum2+kabs(j,k)*deeq*detady(j)
           deeq = deeq/omega(k)
           sum3 = sum3+kabs(j,k)*deeq*detadu(j)
           sum4 = sum4+kabs(j,k)*deeq*detady(j)
        enddo
c      
        t(1,1) = 1.d0 + dt*const*rhoinv*sum1
        t(1,2) = dt*const*rhoinv*sum2
        t(2,1) = dt*const*rhoinv*sum3
        t(2,2) = 1.d0 + dt*const*rhoinv*sum4
c-----------------------------------------------------------------------
c-------------------  Source Term   ------------------------------------
c-----------------------------------------------------------------------
        sum3=0.d0
        sum4=0.d0
        do k=1,d2   
          dw = (yi(k+1)-yi(k))*omega(k)
          sum4 = sum4+dw*kabs(j,k)*(v1(j,k)-v1eq(j,k))     
          sum3 = sum3+dw*kabs(j,k)*(v1(j,k)-v1eq(j,k))/omega(k)
        enddo

        s0(d2+1) = dt*const*sum4  
        s0(d2+2) = dt*const*sum3 
c
c-----------------------------------------------------------------------
        return
        end 
        
        
      SUBROUTINE KAPPA(E,KABS,n_b,tx,mue,xprot,xnut,muprot,mun,xh,a,xxx)
************************************************************************
*  THIS FUNCTION CALCULATES THE ENERGY DEPENDENT TOTAL OPACITY
************************************************************************
      implicit none
      double precision E,KABS
      double precision etanp,etapn,fnucli,f_e,energt,muet,feqe
      double precision opac1,opac2,emis,abs
      
      double precision n_b,tx,mue,xprot,xnut,muprot,mun,muhat,dd
      double precision  xh,a,xxx,z,n,n_a 
      double precision g2pi,q1,q2,g_a,sigma_0,corr1
      parameter (g2pi=1.687d-18,q1=1.2938d0,g_a=1.23d0,sigma_0=1.76d-18)

************************************************************************
*
      if (n_b.eq.0.d0) then
             kabs=0.d0
             return
      endif
*
************************************************************************
*             
      muhat = mun-muprot+q1
      muet = mue+0.511d0
      z = a*xxx
      n = a - z
*
************************************************************************
***********  NEUTRINO ABSORPTION ON NUCLEONS ***************************
************************************************************************
C
      energt = e+q1
      corr1 = dsqrt(1.d0-(0.511d0/energt)**2)
      f_e = feqe(energt,muet,tx)
C
      etanp=n_b*(xprot-xnut)/(dexp(-muhat/tx)-1.d0)
      etapn=n_b*(xnut-xprot)/(dexp(muhat/tx)-1.d0)
      emis=g2pi*etapn*(1.d0+3.*g_a**2)*(energt)**2*corr1*f_e 
      abs =g2pi*etanp*(1.d0+3.*g_a**2)*(energt)**2*corr1*(1.d0-f_e) 
      
      opac1 = emis+abs
C       
C-----------------------------------------------------------------------
C-----------------------------------------------------------------------
C
C
C
C-----------------------------------------------------------------------
C-----------------------------------------------------------------------
************************************************************************
***********  NEUTRINO ABSORPTION ON NUCLEI  ****************************
************************************************************************
C
      dd = 3.d0
      q2=muhat+q1+dd
      energt = e+q2
      f_e = feqe(energt,muet,tx)
      IF ((XH.EQ.0.0).OR.(Z.LT.20.0).OR.(N.GT.40.0)) THEN
        emis=0.d0
        abs =0.d 0
      ELSE
        n_a = n_b*xh/a
        FNUCLI=(2.D0/7.D0)*DMIN1(Z-20,8.0D0)*DMIN1(40.0D0-N,6.0D0)
        emis= g2pi*n_a*g_a**2*fnucli*(energt)**2*f_e
        abs = g2pi*n_a*g_a**2*fnucli*(energt)**2*(1.d0-f_e)*dexp(-dd/tx)
      ENDIF
        
      opac2 = emis+abs
C-----------------------------------------------------------------------
C-----------------------------------------------------------------------
C
*      THIS IS THE TOTAL OPACITY IN Km^(-1) FOR THIS ENERGY
************************************************************************
      KABS = 1.d18*(opac1+opac2)
************************************************************************
      return
      end




      double precision function feqe(w,mu,t)
      double precision w,mu,t,xxx
      
      xxx = (w-mu)/t
      
      if (xxx.ge.30.d0) then
         feqe = 0.d0
      elseif (xxx.lt.-30.d0) then
         feqe = 1.d0
      else
         feqe = 1.d0/(dexp(xxx)+1.d0)
      endif
      
      return
      end   
      
      
      
      SUBROUTINE BANDMAT(V,H,T,RHS,SOL)
      implicit none
      include 'size.inc'
      integer i,j,k
      double precision v(2,d2),h(2,d2),t(2,2),rhs(d2+2),sol(d2+2)
      double precision sumt,th(2,2),detth,q(2,d2),xinv(d2+2,d2+2)
c-----------------------------------------------------------------------
c-----------    Auxiliar variables  ------------------------------------
c-----------------------------------------------------------------------
      do i=1,2
      do j=1,2
         sumt = 0.d0
         do k=1,d2
            sumt = sumt + h(i,k)*v(j,k)
         enddo
         th(i,j) = t(i,j) - sumt
      enddo
      enddo
      detth = th(1,1)*th(2,2)-th(1,2)*th(2,1)
c
      do k=1,d2
         q(1,k) = (-h(1,k)*th(2,2)+h(2,k)*th(1,2))/detth
         q(2,k) = (-h(2,k)*th(1,1)+h(1,k)*th(2,1))/detth
      enddo
c-----------------------------------------------------------------------
c-----------    Inverting matrix   -------------------------------------
c-----------------------------------------------------------------------
      do i=1,d2
      do j=1,d2
         xinv(i,j) = -v(1,i)*q(1,j)-v(2,i)*q(2,j)
         if (i.eq.j) xinv(i,j) = 1.d0 + xinv(i,j)
      enddo
      enddo
c      
      do j=1,d2
         xinv(d2+1,j) = q(1,j)
         xinv(d2+2,j) = q(2,j)
      enddo
c
      do i=1,d2
         xinv(i,d2+1) = (-v(1,i)*th(2,2)+v(2,i)*th(2,1))/detth
         xinv(i,d2+2) = (-v(2,i)*th(1,1)+v(1,i)*th(1,2))/detth
      enddo
c
      xinv(d2+1,d2+1) = th(2,2)/detth
      xinv(d2+1,d2+2) = -th(1,2)/detth
      xinv(d2+2,d2+1) = -th(2,1)/detth
      xinv(d2+2,d2+2) = th(1,1)/detth       
c-----------------------------------------------------------------------
c-----------    Calculating solution  ----------------------------------
c-----------------------------------------------------------------------
      do i=1,d2+2
         sol(i) = 0.d0
         do j=1,d2+2
            sol(i) = sol(i) + xinv(i,j)*rhs(j)
         enddo
      enddo
c
      return
      end
      
      
      SUBROUTINE MATSOL22(T,RHS,SOL)
      implicit none
      integer i,j
      double precision t(2,2),rhs(2),sol(2)
      double precision dett,tinv(2,2)
c-----------------------------------------------------------------------
      dett = t(1,1)*t(2,2)-t(1,2)*t(2,1)
c-----------------------------------------------------------------------
c-----------    Inverting matrix   -------------------------------------
c-----------------------------------------------------------------------
      tinv(1,1) = t(2,2)/dett
      tinv(1,2) = -t(1,2)/dett
      tinv(2,1) = -t(2,1)/dett
      tinv(2,2) = t(1,1)/dett       
c-----------------------------------------------------------------------
c-----------    Calculating solution  ----------------------------------
c-----------------------------------------------------------------------
      do i=1,2
         sol(i) = 0.d0
         do j=1,2
            sol(i) = sol(i) + tinv(i,j)*rhs(j)
         enddo
      enddo
c
      return
      end


c     ******************************************************************
      character*(*) function nufile(iter)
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
                                                 
      nufile='n'//aux
      
      return
      end      
