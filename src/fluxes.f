c     ******************************************************************
      subroutine fluxes(ns,rhop,rhom,velp,velm,up,
     1              um,pp,pm,csp,csm,fd,fm,ft)
c     ******************************************************************
      implicit none
      include 'size.inc'
      include 'grid.inc'

      integer i,j,ns

      doubleprecision pp(-2:nmax),pm(-2:nmax),rhop(-2:nmax),
     1                rhom(-2:nmax),velp(-2:nmax),velm(-2:nmax),
     1                up(-2:nmax),
     1                um(-2:nmax),csp(-2:nmax),csm(-2:nmax)

      doubleprecision vel(-2:nmax),cs(-2:nmax),rho(-2:nmax),
     1                u(-2:nmax),p(-2:nmax),h(-2:nmax),w(-2:nmax)
      
      real*8 densp,densm,momenp,momenm,taup,taum,wp2,wm2
       
      real*8 f1l(0:nmax),f2l(0:nmax),f3l(0:nmax)
      real*8 f1r(0:nmax),f2r(0:nmax),f3r(0:nmax)
      real*8 dsur, fd(-2:nmax), fm(-2:nmax), ft(-2:nmax)

      real*8 q1(-2:nmax),q2(-2:nmax),q3(-2:nmax)
      real*8 lamb1, lamb2, lamb3
      real*8 rrinv(3,3),rr(3,3),detr,cskap,psi1,psi2,psi3
      real*8 deltr,deltm,delte,beta(3)
      
      double precision dpdrh(-2:nmax),dpdy(-2:nmax),dpdu(-2:nmax)
      common /derspm / dpdrh,dpdy,dpdu

c     mean values at interfaces ****************************************

      i=0

        fd(i) = 0.d0
        fm(i) = 0.d0
        ft(i) = 0.d0

      do i=1,ns
        vel(i)    = (velp(i) + velm(i+1))/2.d0
        w(i)      = 1./dsqrt(1.-vel(i)**2)
        rho(i)    = (rhop(i) + rhom(i+1))/2.d0
        u(i)      = (up(i) + um(i+1))/2.d0
        p(i)      = (pp(i) + pm(i+1))/2.d0
        cs(i)     = (csp(i) + csm(i+1))/2.d0
        if(rho(i).ne.0)then
          h(i) = 1.d0 + u(i) + p(i)/rho(i)
        else
          h(i) = 1.d0
        end if

c     eigenvalues *****************************************************

        lamb1 = (vel(i)-cs(i))/(1.-vel(i)*cs(i))
        lamb2 = vel(i)
        lamb3 = (vel(i)+cs(i))/(1.+vel(i)*cs(i))
    
c     eigenvectors *****************************************************

        cskap = cs(i)**2*rho(i)/dpdu(i)              !! cs2/kappa-hat
        rr(1,1) = xm(i)*(1-lamb1*vel(i))*w(i)/h(i)
        rr(2,1) = lamb1
        rr(3,1) = 1.d0-rr(1,1)
        rr(1,2) = xm(i)/(h(i)*w(i)*(1.d0-cskap))
        rr(2,2) = lamb2
        rr(3,2) = 1.d0-rr(1,2)
        rr(1,3) = xm(i)*(1-lamb3*vel(i))*w(i)/h(i)
        rr(2,3) = lamb3
        rr(3,3) = 1.d0-rr(1,3)
 
c     inverting the eigenvector's matrix********************************

        detr=(xm(i)/(h(i)*w(i)))*(lamb3-lamb1)/(1.d0/cskap-1.d0)

        rrinv(1,1) = (rr(2,2)*rr(3,3)-rr(2,3)*rr(3,2))/detr
        rrinv(1,2) = (rr(1,3)*rr(3,2)-rr(1,2)*rr(3,3))/detr
        rrinv(1,3) = (rr(1,2)*rr(2,3)-rr(1,3)*rr(2,2))/detr
        rrinv(2,1) = (rr(2,3)*rr(3,1)-rr(2,1)*rr(3,3))/detr
        rrinv(2,2) = (rr(1,1)*rr(3,3)-rr(1,3)*rr(3,1))/detr
        rrinv(2,3) = (rr(1,3)*rr(2,1)-rr(1,1)*rr(2,3))/detr
        rrinv(3,1) = (rr(2,1)*rr(3,2)-rr(2,2)*rr(3,1))/detr
        rrinv(3,2) = (rr(1,2)*rr(3,1)-rr(1,1)*rr(3,2))/detr
        rrinv(3,3) = (rr(1,1)*rr(2,2)-rr(1,2)*rr(2,1))/detr
 
c     friedrich's variables ********************************************

        wm2    = 1.d0/(1.d0-velm(i+1)**2)
        densm  = rhom(i+1)*dsqrt(wm2)*xm(i)
        momenm = ( rhom(i+1)*(1.d0+um(i+1)) + pm(i+1) )*wm2*velm(i+1)
        taum   = ( rhom(i+1)*(1.d0+um(i+1)) + pm(i+1) )*wm2 
     1           - pm(i+1) - densm
            
        wp2    = 1.d0/(1.d0-velp(i)**2)
        densp  = rhop(i)*dsqrt(wp2)*xm(i) 
        momenp = ( rhop(i)*(1.d0+up(i)) + pp(i) )*wp2*velp(i)
        taup   = ( rhop(i)*(1.d0+up(i)) + pp(i) )*wp2 - pp(i) - densp

        deltr = densm - densp
        deltm = momenm - momenp
        delte = taum - taup

        do j=1,3
          beta(j) = rrinv(j,1)*deltr+rrinv(j,2)*deltm+rrinv(j,3)*delte
        enddo

c      fluxes left and right *******************************************

        f1r(i) = densm*velm(i+1)
        f2r(i) = momenm*velm(i+1)+pm(i+1)
        f3r(i) = (taum+pm(i+1))*velm(i+1)        
 
        f1l(i) = densp*velp(i)
        f2l(i) = momenp*velp(i)+pp(i)
        f3l(i) = (taup+pp(i))*velp(i)        

c     numerical viscosity **********************************************

        if (p(i).ne.0) then

         psi1 = dabs(lamb1)
         psi2 = dabs(lamb2)
         psi3 = dabs(lamb3)
    
          q1(i) = psi1*beta(1)*rr(1,1)+
     1            psi2*beta(2)*rr(1,2)+
     1            psi3*beta(3)*rr(1,3)
 
          q2(i) = psi1*beta(1)*rr(2,1)+
     1            psi2*beta(2)*rr(2,2)+
     1            psi3*beta(3)*rr(2,3)
 
          q3(i) = psi1*beta(1)*rr(3,1)+
     1            psi2*beta(2)*rr(3,2)+
     1            psi3*beta(3)*rr(3,3)
        else

          q1(i) = dabs(vel(i))*deltr
          q2(i) = dabs(vel(i))*deltm
          q3(i) = dabs(vel(i))*delte

        end if

      enddo

c********       Numerical fluxes

      do i=0,ns
        dsur  = alpham(i)*radm(i)**2/xm(i)
        fd(i) = dsur*(f1l(i) + f1r(i) - q1(i))/2.d0
        fm(i) = dsur*(f2l(i) + f2r(i) - q2(i))/2.d0
        ft(i) = dsur*(f3l(i) + f3r(i) - q3(i))/2.d0
      enddo

c      i=ns
c      fd(i) = 0.d0
c      ft(i) = 0.d0
 
      return
      end


c     ******************************************************************
      subroutine getfy(ns,yem,yep,fd,fy)
c     ******************************************************************

      implicit none
      include 'size.inc'
      
      integer i,ns
      doubleprecision yem(-2:nmax),yep(-2:nmax),
     &                fy(-2:nmax),fd(-2:nmax)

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
 
