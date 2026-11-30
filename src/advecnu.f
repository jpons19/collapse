C     ******************************************************************
      subroutine predicnu(ns,dt,rad,radm,ov1,ofnu,v1,drh)
c     ******************************************************************
      
      implicit none
      include 'size.inc'
                  
      integer i,k,ns
      doubleprecision dt,radm(-2:nmax),rad(-2:nmax)
      double precision compterm,drh(-2:nmax)
      double precision ofnu(0:d1+1,0:d2+1),ov1(0:d1+1,0:d2+1)
     &                 ,v1(0:d1+1,0:d2+1)

      do k=1,d2
      
      do i=1,ns
         call compress(i,k,drh(i),ov1,compterm)
         v1(i,k) = ov1(i,k) + (dt/rad(i)**2/(radm(i)-radm(i-1)))*
     1     ( ofnu(i-1,k) - ofnu(i,k) ) - dt*compterm
      enddo

      enddo
                                                  
      return
      end
      
c     ******************************************************************
      subroutine correcnu(ns,dt,rad,radm,ov1,ofnu,fnu,v1,drh)
c     ******************************************************************
      
      implicit        none
      include 'size.inc'      

      integer i,k,ns
      doubleprecision dt,radm(-2:nmax),rad(-2:nmax)
      double precision compterm,drh(-2:nmax)
      double precision ofnu(0:d1+1,0:d2+1),fnu(0:d1+1,0:d2+1)
     &                 ,ov1(0:d1+1,0:d2+1),v1(0:d1+1,0:d2+1)

      do k=1,d2
      
      do i=1,ns
         call compress(i,k,drh(i),ov1,compterm)
         v1(i,k) = ov1(i,k) + (dt/rad(i)**2/(radm(i)-radm(i-1)))*0.5d0*
     1    ( ofnu(i-1,k) + fnu(i-1,k) - ofnu(i,k) - fnu(i,k) )
     1    - dt*compterm
      enddo

      enddo
                                                                      
      return
      end
                                                                          
c     ******************************************************************
      subroutine rcopynu(n,x,ox)
c     ******************************************************************
      
      implicit none
      include 'size.inc'
      integer j,k,n
      double precision x(0:d1+1,0:d2+1),ox(0:d1+1,0:d2+1)

      do j=1,n
      do k=1,d2
         ox(j,k) = x(j,k)
      enddo
      enddo   

      return
      end
     
c     ******************************************************************
      subroutine reclnlnu(n,rad,radm,u,um,up)
c     ******************************************************************

      implicit none
      include 'size.inc'
      integer i,k,n

      double precision rad(-2:nmax),radm(-2:nmax),s(-2:nmax),ss(0:nmax)
      double precision u(0:d1+1,0:d2+1),um(0:d1+1,0:d2+1) 
     &                ,up(0:d1+1,0:d2+1)

      do k=1,d2
         
         do i=0,n
           ss(i)=(u(i+1,k)-u(i,k))/(rad(i+1)-rad(i))
         enddo
         
         s(0)=0.d0

         do i=1,n
           if (ss(i)*ss(i-1).gt.0.d0) then
              s(i)= dmin1(dabs(ss(i)),dabs(ss(i-1)))/dabs(ss(i))*ss(i)
           else
              s(i)=0.d0
           endif
         enddo

         do i=0,n+1
            um(i,k) = u(i,k)+s(i)*(radm(i-1)-rad(i))
            up(i,k) = u(i,k)+s(i)*(radm(i)-rad(i))
         enddo

      enddo
      
      return
      end

c     ******************************************************************
      subroutine getfnu(n,um,up,fd,fnu)
c     ******************************************************************

      implicit none
      include 'size.inc'
      integer i,k,n

      double precision fd(-2:nmax),fnu(0:d1+1,0:d2+1)
      double precision up(0:d1+1,0:d2+1),um(0:d1+1,0:d2+1) 

      do k=1,d2
      do i=0,n
        if(fd(i).gt.0.d0)then
           fnu(i,k)=up(i,k)*fd(i)
        else if(fd(i).lt.0.d0)then
           fnu(i,k)=um(i+1,k)*fd(i)
        else
           fnu(i,k)=0.d0
        end if
      enddo
      enddo

      return
      end



c *********************************************************************
      subroutine compress(j,k,drh,v1,compterm)
c *********************************************************************
      include 'size.inc'
      include 'grid.inc'
      double precision  y(d2),yi(d2+1),omega(d2)
      common /gridy/ y,yi,omega
            
      double precision v1(0:d1+1,0:d2+1),drh,dpwdy,compterm
      integer j,k
      
      
      if (drh.ge.0.d0) then
         if (k.eq.1) then
             dpwdy = v1(j,k)/(yi(k+1)-yi(k))/3.d0
         elseif (k.eq.d2) then
             dpwdy = (-v1(j,k-1))/(yi(k+1)-yi(k))/3.d0
         else
             dpwdy = (v1(j,k)-v1(j,k-1))/(yi(k+1)-yi(k))/3.d0
         endif
      else
         if (k.eq.1) then
             dpwdy = v1(j,k+1)/(yi(k+1)-yi(k))/3.d0
         elseif (k.eq.d2) then
             dpwdy = (-v1(j,k))/(yi(k+1)-yi(k))/3.d0
         else
             dpwdy = (v1(j,k+1)-v1(j,k))/(yi(k+1)-yi(k))/3.d0
         endif
      endif
     
      compterm = (drh*alpha1(j)/ww(j))*dpwdy
      
      return
      end
        
        
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc       
      subroutine drho(ns,dt,rho,orho,vel,drh)
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      implicit none
      integer i,ns
      include 'size.inc'
      include 'grid.inc'
      double precision rho(-2:nmax),orho(-2:nmax),dt
      double precision drh(-2:nmax),vel(-2:nmax),drr,dtr


      if (dt.eq.0.d0) then
       
       do i=1,ns
         drh(i) = 0.d0
       enddo
       
      else
      
       drr=(rho(2)-rho(1))/(rad(2)-rad(1))
       dtr=(rho(1)-orho(1))/dt
       drh(1)= ww(1)*(dtr/alpha1(1) + drr*vel(1)/x1(1))

       do i=2,ns-1

       drr=(rho(i+1)-rho(i-1))/(rad(i+1)-rad(i-1))
       dtr=(rho(i)-orho(i))/dt
       drh(i)= ww(i)*(dtr/alpha1(i) + drr*vel(i)/x1(i))

       end do


       drr=(rho(ns)-rho(ns-1))/(rad(ns)-rad(ns-1))
       dtr=(rho(ns)-orho(ns))/dt
       drh(ns)= ww(ns)*(dtr/alpha1(ns)+ drr*vel(ns)/x1(ns))

      endif
      
      do i=1,ns
       if(rho(i).ne.0.d0) then 
             drh(i)=drh(i)/rho(i)
       else
             drh(i)=0.d0
       endif
      enddo       
       
      return
      end

