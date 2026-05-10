c
c    $Date: 2020-12-07 $
c    $Revision:$
c
c     Created by Shidong Jiang on 10/23/2021 
c
c
c     Note: all eval subroutines simply add the computation to
c     the output arguments. The user is responsible for proper 
c     initialization of the output arguments.
c
c      
c
c      
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c    This is the end of the debugging code and the beginning 
c    of the planewave expansion for 2d Stokes stresslet routines
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c
c
c    This file contains a set of subroutines for the handling 
c    of planewave expansions. It contains the following subroutines that are 
c    user-callable. Following is a brief description of these 
c    subroutines.
c
c     s2dformnorthsouth - form planewave operator computes
c        planewave coefficients representing north and south images.
c
c     s2dformnorthsouth_fast - same as s2dformnorthsouth but
c        uses NUFFT acceleration
c      
c     s2dnorthsoutheval - evaluate the planewave expansions used
c        to represent north and south images (coefficients should
c        be computed using s2dformnorthsouth(fast)) at a set  
c        of target points, potential only
c
c     s2dnorthsoutheval_fast - same as s2dnorthsoutheval but uses
c        NUFFT acceleration
c
c     s2dformeastwest - planewave operator computes planewave 
c        coefficients representing esat and west images.
c
c     s2deastwesteval - evaluate the planewave expansions used
c        to represent east and est images (coefficients should
c        be computed using s2dformeastwest) at a set  
c        of target points, potential only
c
c
c
c    (1) The north part contains all image cells at or above n=2, see figure below
c
c     ------------------------------------------------
c     |                       .                      |
c     |                       .                      |
c     |                       ^                      |
c     |                       |                      |
c     |                                              |
c     -------------------north part------------------- n = 2
c
c     ------------------------------------------------ n = 1
c      
c     --------------fundamental unit cell------------- n = 0
c
c 
c
c
c
c    (2) The south part contains all image cells at or below n=-2, see figure below
c
c
c     --------------fundamental unit cell------------- n = 0
c
c     ------------------------------------------------ n = -1
c 
c     -------------------south part------------------- n = -2
c                            |
c                            v
c                            .
c                            .
c                            .
c                            .
c
c
c
c
c     (3) The east part contains all image cells centered at m e1 + n e2
c     with m in [m0,\infty), n in [-1,1], see figure below
c      
c      
c      
c     ------------------------------------------------n=1
c                                           |
c                                           |
c     fundamental unit cell at (m,n)=(0,0)  |   east part .....->
c                                           |       
c                                           |        
c     ------------------------------------------------n=-1
c                                           |
c                                           |
c                                           |
c                                          m=m0
c
c
c
c
c      
c     (4) The west part contains all image cells centered at m e1 + n e2
c     with m in (-\infty, -m0], n in [-1,1], see figure below
c      
c      
c      
c     ------------------------------------------------n=1
c                       |     
c                       |     
c     <-.... west part  |    fundamental unit cell at (m,n)=(0,0)
c                       |                              
c                       |                              
c     ------------------------------------------------n=-1
c                       |
c                       |
c                       |
c                      m=-m0
c
c      
c     Note, m0 in [2,4]. For rectangular cells, m0=2. If xi very close to d,
c     then m0=4.
c
c
c           
c-----------------------------------------------------------------------
c
c
      subroutine s2dformnorthsouth_stresslet(nd,cellpars,ns,sources,
     1    strslet,strsvec,mterms,pwn1,pwn2,pws1,pws2)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 sources(2,ns)
      real *8 strslet(nd,2,ns),strsvec(nd,2,ns)
      complex *16 pwn1(nd,2,2,-mterms:mterms),pwn2(nd,2,-mterms:mterms)
      complex *16 pws1(nd,2,2,-mterms:mterms),pws2(nd,2,-mterms:mterms)
      complex *16 eye,zm,zb,t1,t2,ztmp,sm
      real *8, allocatable :: dexpy(:,:),dwy(:)
      complex *16, allocatable :: zn1(:,:,:),zn2(:,:)
      complex *16, allocatable :: zs1(:,:,:),zs2(:,:)
      complex *16, allocatable :: zexpx(:,:),zwx(:)
      data eye/(0.0d0,1.0d0)/
c
c---------------------------------------------------------------------
c     This subroutine forms planewave expansion coefficients 
c     induced by ns sources for all north/south interactions.
c
c
c     input parameters:
c     nd : number of expansions
c     cellpars(3)   : real *8 arrary containing the parameters specifying
c                     the geometry of the fundament unit cell
c                     The unit cell has the long side aligned along the x-axis
c                     cellpars(1) = d - the width of the cell
c                     cellpars(2) = eta - the height of the cell
c                     cellpars(3) = xi - the shear of the cell
c      
c                     In other words, the basis vectors are of the form
c                     e1 = d \hat{i}, e2 = xi \hat{i} + eta \hat{j}
c                     with d^2 >= xi^2+eta^2
c     ns - integer, number of sources
c     sources - real*8(2,ns) source locations
c     charge - complex *16(nd,2,ns) vector source strengths
c     mterms - integer, order of planewave expansion
c  
c
c     output parameters:
c     
c     pwn1 - complex *16(nd,2,-mterms:mterms) north planewave coefficients
c     pwn2 - complex *16(nd,2,-mterms:mterms) north planewave coefficients
c            multiplied by sources(2,j)
c     pws1 - complex *16(nd,2,-mterms:mterms) south planewave coefficients
c     pws2 - complex *16(nd,2,-mterms:mterms) south planewave coefficients
c            multiplied by sources(2,j)
c      
c---------------------------------------------------------------------
c
c
      pi = 4.0d0*datan(1.0d0)
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)
      
      fac = 1.0d0/(2*d)

      allocate(zs1(nd,2,2),zs2(nd,2))
      allocate(zn1(nd,2,2),zn2(nd,2))
      allocate(dexpy(-mterms:mterms,ns),zexpx(-mterms:mterms,ns))
      allocate(dwy(-mterms:mterms),zwx(-mterms:mterms))
      
      a0=2*pi/d
      do j=1,ns
         dtmp=exp(a0*sources(2,j))
         dexpy(1,j)=dtmp
         do i=2,mterms
            dexpy(i,j)=dexpy(i-1,j)*dtmp
         enddo
         do i=-mterms,-1
            dexpy(i,j)=dexpy(-i,j)
         enddo
      enddo
      
      do j=1,ns
         ztmp=exp(-eye*a0*sources(1,j))
         zexpx(1,j)=ztmp
         do i=2,mterms
            zexpx(i,j)=zexpx(i-1,j)*ztmp
         enddo
         do i=-mterms,-1
            zexpx(i,j)=conjg(zexpx(-i,j))
         enddo
      enddo

      dtmp=exp(-a0*eta)
      dwy(1)=dtmp
      do i=2,mterms
         dwy(i)=dwy(i-1)*dtmp
      enddo
      do i=-mterms,-1
         dwy(i)=dwy(-i)
      enddo

      ztmp=exp(eye*a0*xi)
      zwx(1)=ztmp
      do i=2,mterms
         zwx(i)=zwx(i-1)*ztmp
      enddo
      do i=-mterms,-1
         zwx(i)=conjg(zwx(-i))
      enddo
      
      
      do mm = -mterms,mterms
         if (mm .ne. 0) then
            afac = a0*abs(mm)
            if (mm.gt.0) then
               sm=eye
            elseif (mm.lt.0) then
               sm=-eye
            endif
            
            do i=1,2
            do ind=1,nd
               zn2(ind,i)=0
               zs2(ind,i)=0
            enddo
            enddo

            do j=1,2
            do i=1,2
            do ind=1,nd
               zn1(ind,i,j)=0
               zs1(ind,i,j)=0
            enddo
            enddo
            enddo
         
            do j = 1,ns
               zb=zexpx(mm,j)*dexpy(mm,j)

               do k=1,2
               do i=1,2
               do ind=1,nd
                  zs1(ind,i,k) = zs1(ind,i,k)
     1                +zb*strsvec(ind,i,j)*strslet(ind,k,j)
               enddo
               enddo
               enddo

               zm=zb*sources(2,j)
               do i=1,2
               do ind=1,nd
                  zs2(ind,i) = zs2(ind,i)+zm*strslet(ind,i,j)
     1                *(sm*strsvec(ind,1,j)-strsvec(ind,2,j))
               enddo
               enddo
               
               zb=zexpx(mm,j)/dexpy(mm,j)
               do k=1,2
               do i=1,2
               do ind=1,nd
                  zn1(ind,i,k) = zn1(ind,i,k)
     1                +zb*strsvec(ind,i,j)*strslet(ind,k,j)
               enddo
               enddo
               enddo

               zm=zb*sources(2,j)
               do i=1,2
               do ind=1,nd
                  zn2(ind,i) = zn2(ind,i)+zm*strslet(ind,i,j)
     1                *(sm*strsvec(ind,1,j)+strsvec(ind,2,j))
               enddo
               enddo
            enddo
         
            t1 = dwy(mm)*zwx(mm)
            t2 = t1*t1/(1-t1)*fac

            do k=1,2
            do i=1,2
            do ind=1,nd
               pws1(ind,i,k,mm)=zs1(ind,i,k)*t2
            enddo
            enddo
            enddo
         
            do i=1,2
            do ind=1,nd
               pws2(ind,i,mm)=zs2(ind,i)*t2*afac
            enddo
            enddo
         
            t1 = dwy(mm)/zwx(mm)
            t2 = t1*t1/(1-t1)*fac
            
            do k=1,2
            do i=1,2
            do ind=1,nd
               pwn1(ind,i,k,mm)=zn1(ind,i,k)*t2
            enddo
            enddo
            enddo
         
            do i=1,2
            do ind=1,nd
               pwn2(ind,i,mm)=zn2(ind,i)*t2*afac
            enddo
            enddo
         endif
      enddo

      do k=1,2
      do i=1,2
      do ind=1,nd
         pws1(ind,i,k,0)=0
         pwn1(ind,i,k,0)=0
      enddo
      enddo
      enddo

      do i=1,2
      do ind=1,nd
         pws2(ind,i,0)=0
         pwn2(ind,i,0)=0
      enddo
      enddo

      do j=1,ns
      do ind=1,nd
         pws2(ind,1,0)=pws2(ind,1,0)
     1       +(strsvec(ind,2,j)*strslet(ind,1,j)
     2        +strsvec(ind,1,j)*strslet(ind,2,j))
         pws2(ind,2,0)=pws2(ind,2,0)
     1       +(strsvec(ind,1,j)*strslet(ind,1,j)
     2        +strsvec(ind,2,j)*strslet(ind,2,j))
         pwn2(ind,1,0)=pwn2(ind,1,0)
     1       +(strsvec(ind,2,j)*strslet(ind,1,j)
     2        +strsvec(ind,1,j)*strslet(ind,2,j))
         pwn2(ind,2,0)=pwn2(ind,2,0)
     1       +(strsvec(ind,1,j)*strslet(ind,1,j)
     2        +strsvec(ind,2,j)*strslet(ind,2,j))
      enddo
      enddo

      fac=1.0d0/(2*d*eta)
      do i=1,2
      do ind=1,nd
         pws2(ind,i,0)=fac*pws2(ind,i,0)
         pwn2(ind,i,0)=fac*pwn2(ind,i,0)
      enddo
      enddo
c  
      return
      end
c
c
c
c
      subroutine s2dnorthsoutheval_stresslet(nd,cellpars,mterms,
     1    pwn1,pwn2,pws1,pws2,nt,targ,pot)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 targ(2,nt)
      complex *16 pwn1(nd,2,2,-mterms:mterms)
      complex *16 pwn2(nd,2,-mterms:mterms)
      complex *16 pws1(nd,2,2,-mterms:mterms)
      complex *16 pws2(nd,2,-mterms:mterms)
      complex *16 pot(nd,2,nt)
      complex *16 eye,zfac,sm,t1,t2,ztmp,zz1,zz2
      complex *16, allocatable :: zpot(:,:)
      real *8, allocatable :: dexpy(:,:),dwy(:)
      complex *16, allocatable :: zexpx(:,:),zwx(:)
      data eye/(0.0d0,1.0d0)/
c
c
c----------------------------------------------------------------
c     This subroutine evaluates north/south planewave expansions at 
c     nt targets.
c
c
c     input parameters:
c     nd - number of expansions
c     cellpars(3)   : real *8 arrary containing the parameters specifying
c                     the geometry of the fundament unit cell
c                     The unit cell has the long side aligned along the x-axis
c                     cellpars(1) = d - the width of the cell
c                     cellpars(2) = eta - the height of the cell
c                     cellpars(3) = xi - the shear of the cell
c      
c                     In other words, the basis vectors are of the form
c                     e1 = d \hat{i}, e2 = xi \hat{i} + eta \hat{j}
c                     with d^2 >= xi^2+eta^2
c     mterms - integer, order of planewave expansion
c     pwn1 - complex *16(nd,2,-mterms:mterms) north planewave coefficients
c     pwn2 - complex *16(nd,2,-mterms:mterms) north planewave coefficients
c            multiplied by sources(2,j)
c     pws1 - complex *16(nd,2,-mterms:mterms) south planewave coefficients
c     pws2 - complex *16(nd,2,-mterms:mterms) south planewave coefficients
c            multiplied by sources(2,j)
c      
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c  
c
c     output parameters:
c     
c     pot - complex *16(nd,2,nt), potential evaluated at nt targets
c-----------------------------------------------------------------
c
      pi = 4.0d0*datan(1.0d0)

      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)
      
      allocate(zpot(nd,2))
      allocate(dexpy(-mterms:mterms,nt),zexpx(-mterms:mterms,nt))
      allocate(dwy(-mterms:mterms),zwx(-mterms:mterms))

      a0=2*pi/d
      do j=1,nt
         dtmp=exp(a0*targ(2,j))
         dexpy(1,j)=dtmp
         do i=2,mterms
            dexpy(i,j)=dexpy(i-1,j)*dtmp
         enddo
         do i=-mterms,-1
            dexpy(i,j)=dexpy(-i,j)
         enddo
      enddo
      
      do j=1,nt
         ztmp=exp(eye*a0*targ(1,j))
         zexpx(1,j)=ztmp
         do i=2,mterms
            zexpx(i,j)=zexpx(i-1,j)*ztmp
         enddo
         do i=-mterms,-1
            zexpx(i,j)=conjg(zexpx(-i,j))
         enddo
      enddo

      dtmp=exp(-a0*eta)
      dwy(1)=dtmp
      do i=2,mterms
         dwy(i)=dwy(i-1)*dtmp
      enddo
      do i=-mterms,-1
         dwy(i)=dwy(-i)
      enddo

      ztmp=exp(-eye*a0*xi)
      zwx(1)=ztmp
      do i=2,mterms
         zwx(i)=zwx(i-1)*ztmp
      enddo
      do i=-mterms,-1
         zwx(i)=conjg(zwx(-i))
      enddo
      
      do j=1,nt
        do i=1,2
        do ind=1,nd
          zpot(ind,i)=0
        enddo
        enddo
        do mm = -mterms,mterms
          if (mm .ne. 0) then
            alpha = 2*pi*mm/d
            afac = abs(alpha)


            if (mm .gt. 0) then
               sm = eye
            else
               sm = -eye
            endif

c     north part
            zfac = zexpx(mm,j)*dexpy(mm,j)
            t1 = zwx(mm)*dwy(mm) 
            t2 = targ(2,j)-eta*(2-t1)/(1-t1)

            do ind=1,nd
               zpot(ind,1) = zpot(ind,1)+zfac
     1             *(2*sm*pwn1(ind,1,1,mm)+pwn1(ind,2,1,mm)
     2             +pwn1(ind,1,2,mm))
               zpot(ind,2) = zpot(ind,2)+zfac
     1             *(pwn1(ind,1,1,mm)+pwn1(ind,2,2,mm))
            enddo

            do ind=1,nd
               zz1 = afac*(sm*pwn1(ind,1,1,mm)+pwn1(ind,2,1,mm))
               zz2 = afac*(sm*pwn1(ind,1,2,mm)+pwn1(ind,2,2,mm))
               
               zpot(ind,1) = zpot(ind,1) + (-t2*(-zz1+sm*zz2)
     1             -pwn2(ind,1,mm)+sm*pwn2(ind,2,mm))*zfac
               zpot(ind,2) = zpot(ind,2) + (-t2*(sm*zz1+zz2)
     1             +sm*pwn2(ind,1,mm)+pwn2(ind,2,mm))*zfac
            enddo

c     south part
            zfac = zexpx(mm,j)/dexpy(mm,j)
            t1 = dwy(mm)/zwx(mm)
            t2 = targ(2,j)+eta*(2-t1)/(1-t1)

            do ind=1,nd
               zpot(ind,1) = zpot(ind,1)+zfac
     1             *(2*sm*pws1(ind,1,1,mm)-pws1(ind,2,1,mm)
     2             -pws1(ind,1,2,mm))
               zpot(ind,2) = zpot(ind,2)+zfac
     1             *(-pws1(ind,1,1,mm)-pws1(ind,2,2,mm))
            enddo

            do ind=1,nd
               zz1 = afac*(sm*pws1(ind,1,1,mm)-pws1(ind,2,1,mm))
               zz2 = afac*(sm*pws1(ind,1,2,mm)-pws1(ind,2,2,mm))
               
               zpot(ind,1) = zpot(ind,1) + (-t2*(zz1+sm*zz2)
     1             +pws2(ind,1,mm)+sm*pws2(ind,2,mm))*zfac
               zpot(ind,2) = zpot(ind,2) + (-t2*(sm*zz1-zz2)
     1             +sm*pws2(ind,1,mm)-pws2(ind,2,mm))*zfac
            enddo
          endif
        enddo 

        do i=1,2
        do ind=1,nd
           pot(ind,i,j)=pot(ind,i,j)+zpot(ind,i)
        enddo
        enddo

        do i=1,2
        do ind=1,nd
           pot(ind,i,j)=pot(ind,i,j)+targ(2,j)
     1         *(pwn2(ind,i,0)+pws2(ind,i,0))
        enddo
        enddo
      enddo

c
      return
      end
c
c
c
c
      subroutine s2dformeastwest_stresslet(nd,m0,cellpars,
     1    ns,sources,strslet,strsvec,nquad,xs,
     2    pwe1p,pwe1m,pwe2p,pwe2m,pww1p,pww1m,pww2p,pww2m)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 sources(2,ns),xs(nquad)
      real *8 strslet(nd,2,ns),strsvec(nd,2,ns)
      complex *16 pwe1p(nd,2,2,nquad),pwe1m(nd,2,2,nquad)
      complex *16 pwe2p(nd,2,nquad),pwe2m(nd,2,nquad)
      complex *16 pww1p(nd,2,2,nquad),pww1m(nd,2,2,nquad)
      complex *16 pww2p(nd,2,nquad),pww2m(nd,2,nquad)
      complex *16 eye
      complex *16 yp,ym,zexpy,ztmp
      data eye/(0.0d0,1.0d0)/
c
c
c---------------------------------------------------------------------
c     This subroutine forms planewave expansion coefficients 
c     induced by ns sources for all east/west interactions.
c
c
c     input parameters:
c     nd : number of expansions
c     m0 - integer, index of first image cell to the east
c     cellpars(3)   : real *8 arrary containing the parameters specifying
c                     the geometry of the fundament unit cell
c                     The unit cell has the long side aligned along the x-axis
c                     cellpars(1) = d - the width of the cell
c                     cellpars(2) = eta - the height of the cell
c                     cellpars(3) = xi - the shear of the cell
c      
c                     In other words, the basis vectors are of the form
c                     e1 = d \hat{i}, e2 = xi \hat{i} + eta \hat{j}
c                     with d^2 >= xi^2+eta^2
c     ns - integer, number of sources
c     sources - real*8(2,ns) source locations
c     charge - complex *16(nd,2,ns) source strengths
c     nquad - number of quadrature nodes
c     xs - quadrature nodes
c
c     output parameters:
c     
c     pwe1p,pwe1m - complex *16 (nd,2,nquad) east planewave coefficients 
c     pwe2p,pwe2m - complex *16 (nd,2,nquad) east planewave coefficients 
c                   multiplied by sources(1,j)
c     pww1p,pww1m - complex *16 (nd,2,nquad) west planewave coefficients 
c     pww2p,pww2m - complex *16 (nd,2,nquad) west planewave coefficients 
c                   multiplied by sources(1,j)
c
c---------------------------------------------------------------
c
      pi = 4.0d0*datan(1.0d0)
      
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)

      fac = 1.0d0/(4*pi*d)
      
      do j=1,nquad
         do k=1,2
         do i=1,2
         do ind=1,nd
            pwe1p(ind,i,k,j) = 0.0d0
            pwe1m(ind,i,k,j) = 0.0d0
            
            pww1p(ind,i,k,j) = 0.0d0
            pww1m(ind,i,k,j) = 0.0d0
         enddo
         enddo
         enddo

         do i=1,2
         do ind=1,nd
            pwe2p(ind,i,j) = 0.0d0
            pwe2m(ind,i,j) = 0.0d0
            pww2p(ind,i,j) = 0.0d0
            pww2m(ind,i,j) = 0.0d0
         enddo
         enddo
      enddo

      do k=1,nquad
         rk1=xs(k)
         do j = 1,ns
            dexpx = exp(-rk1*sources(1,j)/d)         
            zexpy = exp(-eye*rk1*sources(2,j)/d)
            yp = dexpx*zexpy
            ym = dexpx/zexpy
c     east part
            do l=1,2
            do i=1,2
            do ind=1,nd
               pwe1p(ind,i,l,k) = pwe1p(ind,i,l,k)
     1             +yp*strsvec(ind,i,j)*strslet(ind,l,j)
               pwe1m(ind,i,l,k) = pwe1m(ind,i,l,k)
     1             +ym*strsvec(ind,i,j)*strslet(ind,l,j)
            enddo
            enddo
            enddo
               
            do i=1,2
            do ind=1,nd
               ztmp = strslet(ind,i,j)*sources(1,j)/d
               pwe2p(ind,i,k) = pwe2p(ind,i,k)+yp*ztmp
     1             *(strsvec(ind,1,j)+eye*strsvec(ind,2,j))
               pwe2m(ind,i,k) = pwe2m(ind,i,k)+ym*ztmp
     1             *(strsvec(ind,1,j)-eye*strsvec(ind,2,j))
            enddo
            enddo
c     west part
            yp = zexpy/dexpx
            ym = 1/dexpx/zexpy
            do l=1,2
            do i=1,2
            do ind=1,nd
               pww1p(ind,i,l,k) = pww1p(ind,i,l,k)
     1             +yp*strsvec(ind,i,j)*strslet(ind,l,j)
               pww1m(ind,i,l,k) = pww1m(ind,i,l,k)
     1             +ym*strsvec(ind,i,j)*strslet(ind,l,j)
            enddo
            enddo
            enddo
               
            do i=1,2
            do ind=1,nd
               ztmp = strslet(ind,i,j)*sources(1,j)/d
               pww2p(ind,i,k) = pww2p(ind,i,k)+yp*ztmp
     1             *(-strsvec(ind,1,j)+eye*strsvec(ind,2,j))
               pww2m(ind,i,k) = pww2m(ind,i,k)+ym*ztmp
     1             *(-strsvec(ind,1,j)-eye*strsvec(ind,2,j))
            enddo
            enddo
         enddo
c

         d2 = fac*exp(-m0*rk1) /(1-exp(-rk1))
         do l=1,2
            do i=1,2
               do ind=1,nd
                  pwe1p(ind,i,l,k)=pwe1p(ind,i,l,k)*d2
                  pwe1m(ind,i,l,k)=pwe1m(ind,i,l,k)*d2
                  pww1p(ind,i,l,k)=pww1p(ind,i,l,k)*d2
                  pww1m(ind,i,l,k)=pww1m(ind,i,l,k)*d2
               enddo
            enddo
         enddo

         do i=1,2
            do ind=1,nd
               pwe2p(ind,i,k)=pwe2p(ind,i,k)*d2*rk1
               pwe2m(ind,i,k)=pwe2m(ind,i,k)*d2*rk1
               pww2p(ind,i,k)=pww2p(ind,i,k)*d2*rk1
               pww2m(ind,i,k)=pww2m(ind,i,k)*d2*rk1
            enddo
         enddo
      enddo
c
      return
      end
c
c
c
c
      subroutine s2deastwesteval_stresslet(nd,m0,cellpars,iper,
     1    nquad,xs,ws,pwe1p,pwe1m,pwe2p,pwe2m,
     2    pww1p,pww1m,pww2p,pww2m,nt,targ,pot)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 xs(nquad),ws(nquad)
      real *8 targ(2,nt)
      complex *16 pwe1p(nd,2,2,nquad),pwe1m(nd,2,2,nquad)
      complex *16 pwe2p(nd,2,nquad),pwe2m(nd,2,nquad)
      complex *16 pww1p(nd,2,2,nquad),pww1m(nd,2,2,nquad)
      complex *16 pww2p(nd,2,nquad),pww2m(nd,2,nquad)
      complex *16 pot(nd,2,nt)
      complex *16, allocatable :: zpot(:,:)
      complex *16 zp,zm,e1,c1p,c1m,c2p,c2m,zexpy,zwy
      complex *16 eye,zz1p,zz1m,zz2p,zz2m
      data eye/(0.0d0,1.0d0)/
c
c
c--------------------------------------------------------------------
c     This subroutine evaluates the east/west planewave expansions
c     at nt targets.
c
c
c     input parameters:
c     nd - number of expansions
c     m0 - integer, index of first image cell to the east
c     cellpars(3)   : real *8 arrary containing the parameters specifying
c                     the geometry of the fundament unit cell
c                     The unit cell has the long side aligned along the x-axis
c                     cellpars(1) = d - the width of the cell
c                     cellpars(2) = eta - the height of the cell
c                     cellpars(3) = xi - the shear of the cell
c      
c                     In other words, the basis vectors are of the form
c                     e1 = d \hat{i}, e2 = xi \hat{i} + eta \hat{j}
c                     with d^2 >= xi^2+eta^2
c      
c     nquad - integer, number of quadrature nodes
c     xs - real*8(nquad), set of precomputed quadrature nodes
c     ws - real*8(nquad), set of precomputed quadrature weights
c      
c     pwe1p,pwe1m - complex *16 (nd,2,nquad) east planewave coefficients 
c     pwe2p,pwe2m - complex *16 (nd,2,nquad) east planewave coefficients 
c                   multiplied by sources(1,j)
c     pww1p,pww1m - complex *16 (nd,2,nquad) west planewave coefficients 
c     pww2p,pww2m - complex *16 (nd,2,nquad) west planewave coefficients 
c                   multiplied by sources(1,j)
c
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c
c
c     output parameters:
c     
c     pot - complex *16(nd,2,nt), (incremented) potential evaluated at nt targets
c----------------------------------------------------------------------
c
      pi = 4*atan(1.0d0)

      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)

      allocate(zpot(nd,2))

      do j=1,nt
        do i=1,2
        do ind=1,nd
           zpot(ind,i)=0
        enddo
        enddo
c	  
        do mm = 1,nquad
          rk1 = xs(mm)

          dexpx=exp(rk1*targ(1,j)/d)
          zexpy=exp(eye*rk1*targ(2,j)/d)

          if (iper.eq.2) then
             t1 = exp(rk1*xi/d)
             e1 = exp(eye*rk1*eta/d)
          
             c1p = 1+t1*e1+1/(t1*e1)
             c1m = conjg(c1p)

             c2p = -(t1*e1-1/(t1*e1))*xi/d
             c2m = -(t1/e1-e1/t1)*xi/d
          elseif (iper.eq.1) then
             c1p = 1
             c1m = 1
             c2p = 0
             c2m = 0
          endif
c     east part
          zp = dexpx*zexpy
          zm = dexpx/zexpy
          t2 = exp(-rk1)
          rd = targ(1,j)/d-(m0-(m0-1)*t2)/(1-t2)
          
          do ind=1,nd
             zpot(ind,1)=zpot(ind,1)
     1           +( (pwe1p(ind,1,1,mm)+pwe1p(ind,2,2,mm))*c1p*zp
     2             +(pwe1m(ind,1,1,mm)+pwe1m(ind,2,2,mm))*c1m*zm )
     3           *ws(mm)
             zpot(ind,2)=zpot(ind,2)
     1           +( ( pwe1p(ind,2,1,mm)+pwe1p(ind,1,2,mm)
     2               +2*eye*pwe1p(ind,2,2,mm) )*c1p*zp
     3             +( pwe1m(ind,2,1,mm)+pwe1m(ind,1,2,mm)
     4               -2*eye*pwe1m(ind,2,2,mm) )*c1m*zm )
     3           *ws(mm)
          enddo

          do ind=1,nd
             zz1p = rk1*(pwe1p(ind,1,1,mm)+eye*pwe1p(ind,2,1,mm))
             zz1m = rk1*(pwe1m(ind,1,1,mm)-eye*pwe1m(ind,2,1,mm))
             zz2p = rk1*(pwe1p(ind,1,2,mm)+eye*pwe1p(ind,2,2,mm))
             zz2m = rk1*(pwe1m(ind,1,2,mm)-eye*pwe1m(ind,2,2,mm))
             
             zpot(ind,1)=zpot(ind,1)
     1           +((c2p-rd*c1p)*(zz1p+eye*zz2p)*zp
     1            +(c2m-rd*c1m)*(zz1m-eye*zz2m)*zm
     2           +(pwe2p(ind,1,mm)+eye*pwe2p(ind,2,mm))*zp*c1p
     3           +(pwe2m(ind,1,mm)-eye*pwe2m(ind,2,mm))*zm*c1m )*ws(mm)

             zpot(ind,2)=zpot(ind,2)
     1          +((c2p-rd*c1p)*( eye*zz1p-zz2p)*zp
     1           +(c2m-rd*c1m)*(-eye*zz1m-zz2m)*zm
     2           +( eye*pwe2p(ind,1,mm)-pwe2p(ind,2,mm))*zp*c1p
     3           +(-eye*pwe2m(ind,1,mm)-pwe2m(ind,2,mm))*zm*c1m )*ws(mm)
          enddo
c     west part
          zp = zexpy/dexpx
          zm = 1/dexpx/zexpy
          
          rd = targ(1,j)/d+(m0-(m0-1)*t2)/(1-t2)

          do ind=1,nd
             zpot(ind,1)=zpot(ind,1)
     1           -( (pww1p(ind,1,1,mm)+pww1p(ind,2,2,mm))*c1m*zp
     2             +(pww1m(ind,1,1,mm)+pww1m(ind,2,2,mm))*c1p*zm )
     3           *ws(mm)
             zpot(ind,2)=zpot(ind,2)
     1           -( ( pww1p(ind,2,1,mm)+pww1p(ind,1,2,mm)
     2               -2*eye*pww1p(ind,2,2,mm) )*c1m*zp
     3             +( pww1m(ind,2,1,mm)+pww1m(ind,1,2,mm)
     4               +2*eye*pww1m(ind,2,2,mm) )*c1p*zm )
     3           *ws(mm)
          enddo

          do ind=1,nd
             zz1p = rk1*(-pww1p(ind,1,1,mm)+eye*pww1p(ind,2,1,mm))
             zz1m = rk1*(-pww1m(ind,1,1,mm)-eye*pww1m(ind,2,1,mm))
             zz2p = rk1*(-pww1p(ind,1,2,mm)+eye*pww1p(ind,2,2,mm))
             zz2m = rk1*(-pww1m(ind,1,2,mm)-eye*pww1m(ind,2,2,mm))

             zpot(ind,1)=zpot(ind,1)
     1         +(-(c2m+rd*c1m)*(-zz1p+eye*zz2p)*zp
     2           -(c2p+rd*c1p)*(-zz1m-eye*zz2m)*zm
     3          +(-pww2p(ind,1,mm)+eye*pww2p(ind,2,mm))*zp*c1m
     4          +(-pww2m(ind,1,mm)-eye*pww2m(ind,2,mm))*zm*c1p )*ws(mm)

             zpot(ind,2)=zpot(ind,2)
     1        +(-(c2m+rd*c1m)*( eye*zz1p+zz2p)*zp
     2          -(c2p+rd*c1p)*(-eye*zz1m+zz2m)*zm
     3          +( eye*pww2p(ind,1,mm)+pww2p(ind,2,mm))*zp*c1m
     4          +(-eye*pww2m(ind,1,mm)+pww2m(ind,2,mm))*zm*c1p )*ws(mm)
          enddo
        enddo    
c
        do i=1,2
        do ind=1,nd
           pot(ind,i,j)=pot(ind,i,j)+zpot(ind,i)
        enddo
        enddo
      enddo

      return
      end
c
c
c
c
