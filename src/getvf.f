c     ******************************************************************
      subroutine getvf(ns,op,r,rye,mom,e,vel,rho,u,p,cs,g,cye)
c     ******************************************************************
 
      implicit        none
      include 'size.inc'
      include 'grid.inc'
      include 'neutrino.inc'
      
      doubleprecision op(-2:nmax),r(-2:nmax),mom(-2:nmax),e(-2:nmax),
     1                vel(-2:nmax),rye(-2:nmax),
     1                rho(-2:nmax),u(-2:nmax),p(-2:nmax),
     1                cs(-2:nmax),g(-2:nmax),cye(-2:nmax)

      integer         i,ns,icr,k,itfase
      real*8 vvel,fp,dfdp,errp,tol
      real*8 rrho,uu,pp
  
      real*8 dpdrh(-2:nmax),dpdy(-2:nmax),dpdu(-2:nmax)
      common /derspm / dpdrh,dpdy,dpdu

c     tolerance on the relative error for pressure**********************
      
      tol = 1.d-5
      icr=0

      mom(ns)=0.d0

      do 10 i=1,ns

         icr=0
         if (r(i).lt.2.d-11) then

            vel(i) = 0.d0
            rho(i) = rho(i-1)
            u(i) = u(i-1)
            p(i) = p(i-1)
            cs(i) = cs(i-1)
            op(i) = op(i-1)
            cye(i)= cye(i-1)
                  
            do k=1,d2
                 u1(i,k) = 0.d0
            enddo  

         else

             if (mom(i).eq.0.d0) then

               vel(i) = 0.d0
               ww(i) = 1.d0
               rho(i) = r(i)/x1(i)
               u(i) = (e(i)+r(i)-rho(i))/rho(i)
               cye(i)=rye(i)/r(i)

               do k=1,d2
                  u1(i,k) = v1(i,k)/x1(i)
               enddo
             
               CALL EOS(i,u(i),rho(i),p(i),g(i),cs(i),cye(i),itfase)

               op(i) = p(i)

             else

    5           continue

                if (op(i).eq.0.d0) op(i) = op(i-1)

                vvel = mom(i)/(e(i)+r(i)+op(i))
     
                if (dabs(vvel).ge.1.d0) then

                 write(*,*) 'getvf: vel in cell ', i,' greater than 1.'
                 write(*,*) '       dens=', r(i)
                 write(*,*) '      momen=', mom(i)
                 write(*,*) '      tauld=', e(i)
                 write(*,*) '       pres=', op(i)
                 vvel=0.99

                end if

                ww(i) = 1.d0/dsqrt(1.d0-vvel**2)
                rrho = r(i)/ww(i)/x1(i)
                uu  = (e(i)+r(i)+op(i)*(1.d0-ww(i)**2))
     &                             /(r(i)/x1(i)*ww(i)) - 1.d0
                cye(i)=rye(i)/r(i)

                CALL EOS(i,uu,rrho,pp,g(i),cs(i),cye(i),itfase)

                if(op(i).ne.0.d0)then
                    errp = dabs(1.d0-pp/op(i))
                else
                    errp = tol+1.d0
                end if

                if ((errp.gt.tol).and.(itfase.eq.0)) then

                  fp =  pp - op(i)
c                  dfdp = dpdrh(i)*r(i)/x1(i)*vvel**2*ww(i)
c     1             /(e(i)+r(i)+op(i)) +
c     1            dpdu(i)*op(i)*vvel**2*ww(i)**3
c     1             /(r(i)/x1(i)*(e(i)+r(i)+op(i))) - 1.d0
                  dfdp = (vvel*cs(i))**2 - 1.d0

                  if (dfdp.ne.0.) then
                     op(i) = op(i)-fp/dfdp
                  else
                   write(*,*) 'getvf: problems with dfdp in cell: ',i
                   op(i) = pp
                  end if  
                  
                  icr=icr+1
                  
                  if(icr.le.20) then 
                      goto 5
                  else
                      print*,'Mas de 20 its en getvf !!!! '
                  endif
                      
                else
                
                  u(i)  = uu
                  p(i) = pp
                  vel(i) = mom(i)/(e(i)+r(i)+p(i))
                  ww(i) = 1.d0/dsqrt(1.d0-vel(i)**2)
                  rho(i) = r(i)/ww(i)/x1(i)
                  cye(i)=rye(i)/r(i)
                          
                  do k=1,d2
                     u1(i,k) = v1(i,k)/ww(i)/x1(i)
                  enddo

                end if

            end if

         end if

   10 continue

      do i=0,d1+1
      do k=0,d2+1
         if (r(i).ne.0.d0) then
             ynw(i,k)=v1(i,k)/r(i)
         else
             ynw(i,k)=0.d0
         endif
      enddo
      enddo
      
      return
      end
 

