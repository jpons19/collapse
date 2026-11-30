      double precision  y(d2),yi(d2+1),omega(d2)
      common /gridy/ y,yi,omega
 
******* neutrino equilibrium 

      double precision u1eq(0:d1+1,0:d2+1),v1eq(0:d1+1,0:d2+1)
      common/equil/u1eq,v1eq
      
******  opacities
      double precision kabs(d1,d2),ktot(d1,d2)
      common/opacity/kabs,ktot

******* neutrino variables
      
      double precision u1(0:d1+1,0:d2+1),u2(0:d1+1,0:d2+1)
     &                ,ov1(0:d1+1,0:d2+1),v1(0:d1+1,0:d2+1) 
     &                ,ynw(0:d1+1,0:d2+1),ff(0:d1+1,0:d2+1)
      common /nuvars/u1,u2,ov1,v1,ynw,ff


