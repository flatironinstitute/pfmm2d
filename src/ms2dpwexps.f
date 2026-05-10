c
c    $Date: 2020-16-06 $
c    $Revision:$
c
c     Created by Shidong Jiang on 12/06/2020 
c
c     last modified on 08/25/2021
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
c    of the planewave expansion for 2d Modified Stokeslet routines
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c
c    This file contains a set of subroutines for the handling 
c    of planewave expansions. It contains the following subroutines that are 
c    user-callable. Following is a brief description of these 
c    subroutines.
c
c     ms2dformnorthsouth - form planewave operator computes
c        planewave coefficients representing north and south images.
c
c     ms2dformnorthsouth_fast - same as ms2dformnorthsouth but
c        uses NUFFT acceleration
c      
c     ms2dnorthsoutheval - evaluate the planewave expansions used
c        to represent north and south images (coefficients should
c        be computed using ms2dformnorthsouth(fast)) at a set  
c        of target points, potential only
c
c     ms2dnorthsoutheval_fast - same as ms2dnorthsoutheval but uses
c        NUFFT acceleration
c
c     ms2dformeastwest - planewave operator computes planewave 
c        coefficients representing esat and west images.
c
c     ms2deastwesteval - evaluate the planewave expansions used
c        to represent east and est images (coefficients should
c        be computed using ms2dformeastwest) at a set  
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
c-----------------------------------------------------------------------
c
c
c
c
c
c
      subroutine ms2dformnorthsouth(nd,beta,cellpars,ns,sources,charge,
     1    mterms,pwn1,pwn2,pws1,pws2)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*),sources(2,ns)
      complex *16 charge(nd,2,ns)
      complex *16 pwn1(nd,2,-mterms:mterms),pwn2(nd,2,-mterms:mterms)
      complex *16 pws1(nd,2,-mterms:mterms),pws2(nd,2,-mterms:mterms)
      complex *16 eye,zmn,zbn,zms,zbs
      complex *16 ia,t1,tn1,tn2,ts1,ts2,ztmp
      real *8, allocatable :: dexpy(:,:),dexpy2(:,:),dwy(:),dwy2(:)
      complex *16, allocatable :: zn1(:,:),zn2(:,:),zexpx(:,:),zwx(:)
      complex *16, allocatable :: zs1(:,:),zs2(:,:)
      
      data eye/(0.0d0,1.0d0)/
c
c---------------------------------------------------------------------
c     This subroutine forms planewave expansion coefficients 
c     induced by ns sources for all north/south interactions.
c
c
c     input parameters:
c     nd - number of expansions
c     beta - real *8, parameter of the modified bessel function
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
c            Yukawa part
c     pwn2 - complex *16(nd,2,-mterms:mterms) north planewave coefficients
c            Laplace part
c     pws1 - complex *16(nd,2,-mterms:mterms) south planewave coefficients
c            Yukawa part
c     pws2 - complex *16(nd,2,-mterms:mterms) south planewave coefficients
c            Laplace part
c      
c---------------------------------------------------------------------
c
c
      pi = 4.0d0*datan(1.0d0)
      
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)
      
      
      fac = -1/(2*d*beta**2)
      
      allocate(zs1(nd,2),zs2(nd,2))
      allocate(zn1(nd,2),zn2(nd,2))
      allocate(dexpy(-mterms:mterms,ns),zexpx(-mterms:mterms,ns))
      allocate(dexpy2(-mterms:mterms,ns))
      allocate(dwy(-mterms:mterms),zwx(-mterms:mterms))
      allocate(dwy2(-mterms:mterms))

      do j=1,ns
         do mm=0,mterms
            alpha = 2*pi*mm/d
            rfac = sqrt( alpha**2 + beta**2 )
            dexpy(mm,j)=exp(rfac*sources(2,j))
         enddo
         do i=-mterms,-1
            dexpy(i,j)=dexpy(-i,j)
         enddo
      enddo
      
      a0=2*pi/d
      do j=1,ns
         dtmp=exp(a0*sources(2,j))
         dexpy2(0,j)=1.0d0
         do i=1,mterms
            dexpy2(i,j)=dexpy2(i-1,j)*dtmp
         enddo
         do i=-mterms,-1
            dexpy2(i,j)=dexpy2(-i,j)
         enddo
      enddo

      do j=1,ns
         ztmp=exp(-eye*a0*sources(1,j))
         zexpx(0,j)=1.0d0
         do i=1,mterms
            zexpx(i,j)=zexpx(i-1,j)*ztmp
         enddo
         do i=-mterms,-1
            zexpx(i,j)=conjg(zexpx(-i,j))
         enddo
      enddo

      do mm=0,mterms
         alpha = 2*pi*mm/d
         rfac = sqrt( alpha**2 + beta**2 )
         dwy(mm)=exp(-rfac*eta)
      enddo
      do i=-mterms,-1
         dwy(i)=dwy(-i)
      enddo

      dtmp=exp(-a0*eta)
      dwy2(0)=1.0d0
      do i=1,mterms
         dwy2(i)=dwy2(i-1)*dtmp
      enddo
      do i=-mterms,-1
         dwy2(i)=dwy2(-i)
      enddo
      
      ztmp=exp(-eye*a0*xi)
      zwx(0)=1.0d0
      do i=1,mterms
         zwx(i)=zwx(i-1)*ztmp
      enddo
      do i=-mterms,-1
         zwx(i)=conjg(zwx(-i))
      enddo

      do mm = -mterms,mterms
         do i=1,2
            do ind=1,nd
               zn1(ind,i)=0
               zn2(ind,i)=0
               zs1(ind,i)=0
               zs2(ind,i)=0
            enddo
         enddo
         alpha = 2*pi*mm/d
         rfac = sqrt( alpha**2 + beta**2 )
         afac = abs(alpha)
         ia = eye*alpha
         
         do j = 1,ns
            zbn=zexpx(mm,j)/dexpy(mm,j)
            zmn=zexpx(mm,j)/dexpy2(mm,j)
            
            zbs=zexpx(mm,j)*dexpy(mm,j)
            zms=zexpx(mm,j)*dexpy2(mm,j)

            do i=1,2
            do ind=1,nd
               zn1(ind,i)=zn1(ind,i)+charge(ind,i,j)*zbn
               zn2(ind,i)=zn2(ind,i)+charge(ind,i,j)*zmn

               zs1(ind,i)=zs1(ind,i)+charge(ind,i,j)*zbs
               zs2(ind,i)=zs2(ind,i)+charge(ind,i,j)*zms
            enddo
            enddo
         enddo

         do ind=1,nd
            pwn1(ind,1,mm) = -rfac*zn1(ind,1) + ia*zn1(ind,2)
            pwn1(ind,2,mm) = ia*zn1(ind,1) + (alpha**2/rfac)*zn1(ind,2)

            pws1(ind,1,mm) = rfac*zs1(ind,1) + ia*zs1(ind,2)
            pws1(ind,2,mm) = ia*zs1(ind,1) - (alpha**2/rfac)*zs1(ind,2)
         enddo

         do ind=1,nd
            pwn2(ind,1,mm) = afac*zn2(ind,1) - ia  *zn2(ind,2)
            pwn2(ind,2,mm) = -ia *zn2(ind,1) - afac*zn2(ind,2)

            pws2(ind,1,mm) = -afac*zs2(ind,1) - ia*zs2(ind,2)
            pws2(ind,2,mm) = -ia*zs2(ind,1) + afac*zs2(ind,2)
         enddo
         
         t1 = dwy(mm)*zwx(mm)
         tn1 = t1*t1/(1-t1)*fac

         t1 = dwy(mm)/zwx(mm)
         ts1 = -t1*t1/(1-t1)*fac
         
         t1 = dwy2(mm)*zwx(mm)
         tn2 = t1*t1/(1-t1)*fac

         t1 = dwy2(mm)/zwx(mm)
         ts2 = -t1*t1/(1-t1)*fac

         do i=1,2
            do ind=1,nd
               pwn1(ind,i,mm)=pwn1(ind,i,mm)*tn1
               pws1(ind,i,mm)=pws1(ind,i,mm)*ts1
            enddo
         enddo

         do i=1,2
         do ind=1,nd
            pwn2(ind,i,mm)=pwn2(ind,i,mm)*tn2
            pws2(ind,i,mm)=pws2(ind,i,mm)*ts2
         enddo
         enddo
      enddo

      do i=1,2
      do ind=1,nd
         pwn2(ind,i,0)=0
         pws2(ind,i,0)=0
      enddo
      enddo
c  
      return
      end
c
c
c
      subroutine ms2dformnorthsouth_fast(nleg,eps,nd,beta,cellpars,
     1    ns,sources,charge,mterms,pwn1,pwn2,pws1,pws2)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*),sources(2,ns), u, v
      complex *16 charge(nd,2,ns)
      complex *16 pwn1(nd,2,-mterms:mterms),pwn2(nd,2,-mterms:mterms)
      complex *16 pws1(nd,2,-mterms:mterms),pws2(nd,2,-mterms:mterms)
      complex *16 eye,zmn,zbn,zms,zbs,zj
      complex *16 ia,t1,tn1,tn2,ts1,ts2,ztmp
      real *8, allocatable :: t(:), w(:), ts(:), lam(:), cc(:,:), xs(:)
      complex *16, allocatable :: charges(:,:,:,:), coeffs(:,:,:,:)
      
      real *8, allocatable :: dexpy(:,:),dexpy2(:,:),dwy(:),dwy2(:)
      complex *16, allocatable :: zn1(:,:),zn2(:,:),zwx(:)
      complex *16, allocatable :: zs1(:,:),zs2(:,:)
      
      data eye/(0.0d0,1.0d0)/
c     for calling finufft
      integer *8, allocatable :: null
      integer *8 mpt,ncoeff
c
c---------------------------------------------------------------------
c     This subroutine forms planewave expansion coefficients 
c     induced by ns sources for all north/south interactions.
c
c     uses anterpolation + nufft to accelerate the calculation
c     for large mterms
c
c
c     input parameters:
c     nleg : number of Legendre anterpolation nodes
c     nd - number of expansions
c     beta - real *8, parameter of the modified bessel function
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
c            Yukawa part
c     pwn2 - complex *16(nd,2,-mterms:mterms) north planewave coefficients
c            Laplace part
c     pws1 - complex *16(nd,2,-mterms:mterms) south planewave coefficients
c            Yukawa part
c     pws2 - complex *16(nd,2,-mterms:mterms) south planewave coefficients
c            Laplace part
c      
c      
c---------------------------------------------------------------------
c
c
      pi = 4.0d0*datan(1.0d0)
      
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)
      
      
      fac = -1/(2*d*beta**2)
      
      allocate(zs1(nd,2),zs2(nd,2))
      allocate(zn1(nd,2),zn2(nd,2))
      allocate(dwy(-mterms:mterms),zwx(-mterms:mterms))
      allocate(dwy2(-mterms:mterms))

      a0=2*pi/d
      do mm=0,mterms
         alpha = mm*a0
         rfac = sqrt( alpha**2 + beta**2 )
         dwy(mm)=exp(-rfac*eta)
      enddo
      do i=-mterms,-1
         dwy(i)=dwy(-i)
      enddo

      dtmp=exp(-a0*eta)
      dwy2(0)=1.0d0
      do i=1,mterms
         dwy2(i)=dwy2(i-1)*dtmp
      enddo
      do i=-mterms,-1
         dwy2(i)=dwy2(-i)
      enddo
      
      ztmp=exp(-eye*a0*xi)
      zwx(0)=1.0d0
      do i=1,mterms
         zwx(i)=zwx(i-1)*ztmp
      enddo
      do i=-mterms,-1
         zwx(i)=conjg(zwx(-i))
      enddo


      allocate(t(nleg),w(nleg),lam(nleg),ts(nleg))
      itype = 1
      call legeexps(itype,nleg,t,u,v,w)
      call legbarywts(nleg,t,w,lam)

      do i = 1,nleg
         ts(i) = eta*t(i)/2
      enddo
      
      allocate(dexpy(-mterms:mterms,nleg))
      allocate(dexpy2(-mterms:mterms,nleg))

      do j=1,nleg
         do mm=0,mterms
            alpha = mm*a0
            rfac = sqrt( alpha**2 + beta**2 )
            dexpy(mm,j)=exp(rfac*ts(j))
         enddo
         do i=-mterms,-1
            dexpy(i,j)=dexpy(-i,j)
         enddo
      enddo
      
      do j=1,nleg
         dtmp=exp(a0*ts(j))
         dexpy2(0,j)=1.0d0
         do i=1,mterms
            dexpy2(i,j)=dexpy2(i-1,j)*dtmp
         enddo
         do i=-mterms,-1
            dexpy2(i,j)=dexpy2(-i,j)
         enddo
      enddo
c     prep for vectorized NUFFT call

      allocate(charges(ns,2,nleg,nd),cc(nleg,ns),
     1     coeffs(-mterms:mterms,2,nleg,nd),xs(ns))

c     get denominators for interpolation coeffs

      do i = 1,ns
         yy = sources(2,i)
         call legbarycoefs(nleg,ts,lam,yy,cc(1,i))
      enddo
      
c     set up equivalent (anterpolated) charges

      do ind=1,nd
      do j = 1,nleg
      do l = 1,2
      do i = 1,ns
         charges(i,l,j,ind) = charge(ind,l,i)*cc(j,i)
      enddo
      enddo
      enddo
      enddo
      
c     make x locations suitable for fft call using periodicity

      do i = 1,ns
         xx = sources(1,i)
         if (xx .gt. d/2) xx = xx-d
         if (xx .lt. -d/2) xx = xx+d
         xs(i) = xx*a0
      enddo

      mpt = ns
      ntrans = 2*nleg*nd
      iflag = -1
      ncoeff = 2*mterms+1

      call finufft1d1many(ntrans,mpt,xs,charges,iflag,eps,ncoeff,
     1     coeffs,null,ier8)
c     diagonal post multiplication/ combination

      do mm = -mterms,mterms
         do i=1,2
            do ind=1,nd
               zn1(ind,i)=0
               zn2(ind,i)=0
               zs1(ind,i)=0
               zs2(ind,i)=0
            enddo
         enddo
         
         do j = 1,nleg
            do i=1,2
            do ind=1,nd
               zj=coeffs(mm,i,j,ind)
               
               zn1(ind,i)=zn1(ind,i)+zj/dexpy(mm,j)
               zn2(ind,i)=zn2(ind,i)+zj/dexpy2(mm,j)

               zs1(ind,i)=zs1(ind,i)+zj*dexpy(mm,j)
               zs2(ind,i)=zs2(ind,i)+zj*dexpy2(mm,j)
            enddo
            enddo
         enddo

         alpha = 2*pi*mm/d
         rfac = sqrt( alpha**2 + beta**2 )
         afac = abs(alpha)
         ia = eye*alpha

         do ind=1,nd
            pwn1(ind,1,mm) = -rfac*zn1(ind,1) + ia*zn1(ind,2)
            pwn1(ind,2,mm) = ia*zn1(ind,1) + (alpha**2/rfac)*zn1(ind,2)

            pws1(ind,1,mm) = rfac*zs1(ind,1) + ia*zs1(ind,2)
            pws1(ind,2,mm) = ia*zs1(ind,1) - (alpha**2/rfac)*zs1(ind,2)
         enddo

         do ind=1,nd
            pwn2(ind,1,mm) = afac*zn2(ind,1) - ia  *zn2(ind,2)
            pwn2(ind,2,mm) = -ia *zn2(ind,1) - afac*zn2(ind,2)

            pws2(ind,1,mm) = -afac*zs2(ind,1) - ia*zs2(ind,2)
            pws2(ind,2,mm) = -ia*zs2(ind,1) + afac*zs2(ind,2)
         enddo
         
         t1 = dwy(mm)*zwx(mm)
         tn1 = t1*t1/(1-t1)*fac

         t1 = dwy(mm)/zwx(mm)
         ts1 = -t1*t1/(1-t1)*fac
         
         t1 = dwy2(mm)*zwx(mm)
         tn2 = t1*t1/(1-t1)*fac

         t1 = dwy2(mm)/zwx(mm)
         ts2 = -t1*t1/(1-t1)*fac

         do i=1,2
            do ind=1,nd
               pwn1(ind,i,mm)=pwn1(ind,i,mm)*tn1
               pws1(ind,i,mm)=pws1(ind,i,mm)*ts1
            enddo
         enddo

         do i=1,2
         do ind=1,nd
            pwn2(ind,i,mm)=pwn2(ind,i,mm)*tn2
            pws2(ind,i,mm)=pws2(ind,i,mm)*ts2
         enddo
         enddo
      enddo

      do i=1,2
      do ind=1,nd
         pwn2(ind,i,0)=0
         pws2(ind,i,0)=0
      enddo
      enddo
c
      return
      end
c
c
c
      subroutine ms2dnorthsoutheval(nd,beta,cellpars,mterms,
     1    pwn1,pwn2,pws1,pws2,nt,targ,pot)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*),targ(2,nt)
      complex *16 pwn1(nd,2,-mterms:mterms),pwn2(nd,2,-mterms:mterms)
      complex *16 pws1(nd,2,-mterms:mterms),pws2(nd,2,-mterms:mterms)
      complex *16 pot(nd,2,nt)
      complex *16 eye,zn1,zn2,zs1,zs2,ztmp
      complex *16, allocatable :: zpot(:,:)
      real *8, allocatable :: dexpy(:,:),dexpy2(:,:)
      complex *16, allocatable :: zexpx(:,:)
      
      data eye/(0.0d0,1.0d0)/
c
c
c     This subroutine evaluates north/south planewave expansions at 
c     nt targets.
c
c
c     input parameters:
c     nd - number of expansions
c     beta - real *8, parameter of bessel function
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

c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c  
c     pwn1 - complex *16(nd,2,-mterms:mterms) north planewave coefficients
c            Yukawa part
c     pwn2 - complex *16(nd,2,-mterms:mterms) north planewave coefficients
c            Laplace part
c     pws1 - complex *16(nd,2,-mterms:mterms) south planewave coefficients
c            Yukawa part
c     pws2 - complex *16(nd,2,-mterms:mterms) south planewave coefficients
c            Laplace part
c      
c     output parameters:
c     
c     pot - complex *16(nd,2,nt), incremented potential evaluated at nt targets
c-----------------------------------------------------------------
c
      pi = 4.0d0*datan(1.0d0)
      
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)

      allocate(zpot(nd,2))
      allocate(dexpy(-mterms:mterms,nt),zexpx(-mterms:mterms,nt))
      allocate(dexpy2(-mterms:mterms,nt))

      do j=1,nt
         do mm=0,mterms
            alpha = 2*pi*mm/d
            rfac = sqrt( alpha**2 + beta**2 )
            dexpy(mm,j)=exp(rfac*targ(2,j))
         enddo
         do i=-mterms,-1
            dexpy(i,j)=dexpy(-i,j)
         enddo
      enddo
      
      a0=2*pi/d
      do j=1,nt
         dtmp=exp(a0*targ(2,j))
         dexpy2(0,j)=1
         do i=1,mterms
            dexpy2(i,j)=dexpy2(i-1,j)*dtmp
         enddo
         do i=-mterms,-1
            dexpy2(i,j)=dexpy2(-i,j)
         enddo
      enddo

      do j=1,nt
         ztmp=exp(eye*a0*targ(1,j))
         zexpx(0,j)=1
         do i=1,mterms
            zexpx(i,j)=zexpx(i-1,j)*ztmp
         enddo
         do i=-mterms,-1
            zexpx(i,j)=conjg(zexpx(-i,j))
         enddo
      enddo

      
      do j=1,nt
         do i=1,2
            do ind=1,nd
               zpot(ind,i)=0
            enddo
         enddo

         do mm = -mterms,mterms
            alpha = 2*pi*mm/d
            rfac = sqrt(alpha**2 + beta**2)
            afac = abs(alpha)

            zn1 = zexpx(mm,j)*dexpy(mm,j)
            zn2 = zexpx(mm,j)*dexpy2(mm,j)
            zs1 = zexpx(mm,j)/dexpy(mm,j)
            zs2 = zexpx(mm,j)/dexpy2(mm,j)

            do i=1,2
            do ind=1,nd
               zpot(ind,i) = zpot(ind,i)
     1             +pwn1(ind,i,mm)*zn1+pwn2(ind,i,mm)*zn2
     2             +pws1(ind,i,mm)*zs1+pws2(ind,i,mm)*zs2
            enddo
            enddo
         enddo 

         do i=1,2
         do ind=1,nd
            pot(ind,i,j)=pot(ind,i,j)+zpot(ind,i)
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
      subroutine ms2dnorthsoutheval_fast(nleg,eps,
     1    nd,beta,cellpars,mterms,
     1    pwn1,pwn2,pws1,pws2,nt,targ,pot)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*),targ(2,nt)
      complex *16 pwn1(nd,2,-mterms:mterms),pwn2(nd,2,-mterms:mterms)
      complex *16 pws1(nd,2,-mterms:mterms),pws2(nd,2,-mterms:mterms)
      complex *16 pot(nd,2,nt)
      complex *16 eye,zn1,zn2,zs1,zs2,ztmp,zpot
      real *8, allocatable :: dexpy(:,:),dexpy2(:,:)
      real *8, allocatable :: t(:), w(:), ts(:), lam(:), c(:), xs(:)
      complex *16, allocatable :: vals(:,:,:,:)
      complex *16, allocatable :: coeffs(:,:,:,:)
      
      data eye/(0.0d0,1.0d0)/
c     for calling finufft
      integer *8, allocatable :: null
      integer *8 mpt,ncoeff
c
c----------------------------------------------------------------
c     This subroutine evaluates north/south planewave expansions at 
c     nt targets.
c
c     Uses NUFFT + interpolation to accelerate the calculation for 
c     large mterms
c
c
c
c     input parameters:
c     nleg - number of Legendre interpolation nodes
c     nd - number of expansions
c     beta - real *8, parameter of bessel function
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
c            Yukawa part
c     pwn2 - complex *16(nd,2,-mterms:mterms) north planewave coefficients
c            Laplace part
c     pws1 - complex *16(nd,2,-mterms:mterms) south planewave coefficients
c            Yukawa part
c     pws2 - complex *16(nd,2,-mterms:mterms) south planewave coefficients
c            Laplace part
c      
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c  
c
c     output parameters:
c     
c     pot - complex *16(nd,2,nt), incremented potential evaluated at nt targets
c-----------------------------------------------------------------
c
      pi = 4.0d0*datan(1.0d0)
      
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)


      allocate(t(nleg),w(nleg),lam(nleg),ts(nleg),c(nleg))
      itype = 1
      call legeexps(itype,nleg,t,u,v,w)
      call legbarywts(nleg,t,w,lam)

      do i = 1,nleg
         ts(i) = eta*t(i)/2
      enddo

      
c     prep for vectorized NUFFT call
      nfunper = 2
      allocate(vals(nt,nfunper,nleg,nd),
     1     coeffs(-mterms:mterms,nfunper,nleg,nd),xs(nt))
      
      allocate(dexpy(-mterms:mterms,nleg))
      allocate(dexpy2(-mterms:mterms,nleg))

      a0=2*pi/d
      do j=1,nleg
         do mm=0,mterms
            alpha = mm*a0
            rfac = sqrt( alpha**2 + beta**2 )
            dexpy(mm,j)=exp(rfac*ts(j))
         enddo
         do i=-mterms,-1
            dexpy(i,j)=dexpy(-i,j)
         enddo
      enddo
      
      do j=1,nleg
         dtmp=exp(a0*ts(j))
         dexpy2(0,j)=1
         do i=1,mterms
            dexpy2(i,j)=dexpy2(i-1,j)*dtmp
         enddo
         do i=-mterms,-1
            dexpy2(i,j)=dexpy2(-i,j)
         enddo
      enddo

      do ind=1,nd
      do j=1,nleg
         do i=1,2
            do mm = -mterms,mterms
               coeffs(mm,i,j,ind)=pwn1(ind,i,mm)*dexpy(mm,j)
     1             +pwn2(ind,i,mm)*dexpy2(mm,j)
     2             +pws1(ind,i,mm)/dexpy(mm,j)
     3             +pws2(ind,i,mm)/dexpy2(mm,j)
            enddo
         enddo 
      enddo
      enddo
c      
c     make x locations suitable for fft call using periodicity

      do i = 1,nt
         xx = targ(1,i)
         if (xx .gt. d/2) xx = xx-d
         if (xx .lt. -d/2) xx = xx+d
         xs(i) = xx*2*pi/d
      enddo

      ntrans = nfunper*nleg*nd
      mpt = nt
      iflag = 1
      ncoeff = 2*mterms+1
      
      call finufft1d2many(ntrans,mpt,xs,vals,iflag,eps,ncoeff,
     1     coeffs,null,ier8)


c     interpolate

      do i = 1,nt
         yy = targ(2,i)
         call legbarycoefs(nleg,ts,lam,yy,c)
         
         do l=1,2   
         do ind=1,nd
            zpot = 0
            do j = 1,nleg
               zpot = zpot + c(j)*vals(i,l,j,ind)
            enddo
            pot(ind,l,i) = pot(ind,l,i)+zpot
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
      subroutine ms2dformeastwest(nd,beta,m0,cellpars,iper,
     1    ns,sources,charge,nquad1,xnodes1,nquad2,xnodes2,
     2    pwe1p,pwe1m,pwe2p,pwe2m,pww1p,pww1m,pww2p,pww2m)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*),sources(2,ns)
      real *8 xnodes1(nquad1),xnodes2(nquad2)
      complex *16 pwe1p(nd,2,nquad1),pwe1m(nd,2,nquad1)
      complex *16 pwe2p(nd,2,nquad2),pwe2m(nd,2,nquad2)
      complex *16 pww1p(nd,2,nquad1),pww1m(nd,2,nquad1)
      complex *16 pww2p(nd,2,nquad2),pww2m(nd,2,nquad2)
      complex *16 eye,charge(nd,2,ns)
      complex *16 ype,yme,z1p,z1m,z2p,z2m,e1,zy
      complex *16 ypw,ymw,erk1,erk2

      complex *16,allocatable:: zpe(:,:),zme(:,:),zpw(:,:),zmw(:,:)
      
      data eye/(0.0d0,1.0d0)/
c
c
c---------------------------------------------------------------------
c     This subroutine forms planewave expansion coefficients 
c     induced by ns sources for all east/west interactions.
c
c
c     input parameters:
c
c     nd : number of expansions
c     beta - real *8, parameter of the modified Stokeslet
c     m0 - integer, index of initial unit cell count for west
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
c     ns - integer, number of sources
c     sources - real*8(2,ns) source locations
c     charge - complex *16(nd,2,ns) source strengths
c     nquad1 - number of quadrature nodes for the Yukawa part
c     xnodes1 - quadrature nodes for the Yukawa part
c     nquad2 - number of quadrature nodes for the Laplace part
c     xnodes2 - quadrature nodes for the Laplace part
c
c     output parameters:
c     
c     pwe1p,pwe1m - complex *16 (nd,2,nquad) east planewave coefficients 
c                   Yukawa part
c     pwe2p,pwe2m - complex *16 (nd,2,nquad) east planewave coefficients 
c                   Laplace part
c     pww1p,pww1m - complex *16 (nd,2,nquad) west planewave coefficients 
c                   Yukawa part
c     pww2p,pww2m - complex *16 (nd,2,nquad) west planewave coefficients 
c                   Laplace part
c
c
c---------------------------------------------------------------
c
      pi = 4.0d0*datan(1.0d0)
      
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)
      
      dd = -1.0d0/(4*pi*beta**2)

      allocate(zpe(nd,2),zme(nd,2))
      allocate(zpw(nd,2),zmw(nd,2))
      
      do mm=1,nquad1
c
         rk1 = xnodes1(mm)
         erk1 = eye*rk1
         rfac = sqrt( rk1**2 + beta**2 )

         c2 = rk1**2/rfac
      
         do i=1,2
            do ind=1,nd
               zpe(ind,i)=0
               zme(ind,i)=0
               zpw(ind,i)=0
               zmw(ind,i)=0
            enddo
         enddo
         
         do j = 1,ns
            dx = exp(-rfac*sources(1,j)/d)         
            zy = exp(-eye*rk1*sources(2,j)/d)
            
            ype = dx*zy
            yme = dx/zy

            ypw = zy/dx
            ymw = 1/dx/zy

            do i=1,2
            do ind=1,nd
               zpe(ind,i)=zpe(ind,i)+charge(ind,i,j)*ype
               zme(ind,i)=zme(ind,i)+charge(ind,i,j)*yme
               zpw(ind,i)=zpw(ind,i)+charge(ind,i,j)*ypw
               zmw(ind,i)=zmw(ind,i)+charge(ind,i,j)*ymw
            enddo
            enddo
         enddo

         do ind=1,nd
            pwe1p(ind,1,mm) =   c2*zpe(ind,1)+erk1*zpe(ind,2)
            pwe1p(ind,2,mm) = erk1*zpe(ind,1)-rfac*zpe(ind,2)
            
            pwe1m(ind,1,mm) =    c2*zme(ind,1)-erk1*zme(ind,2)
            pwe1m(ind,2,mm) = -erk1*zme(ind,1)-rfac*zme(ind,2)
               
            pww1p(ind,1,mm) =  -c2*zpw(ind,1)+erk1*zpw(ind,2)
            pww1p(ind,2,mm) = erk1*zpw(ind,1)+rfac*zpw(ind,2)
            
            pww1m(ind,1,mm) =   -c2*zmw(ind,1)-erk1*zmw(ind,2)
            pww1m(ind,2,mm) = -erk1*zmw(ind,1)+rfac*zmw(ind,2)
         enddo

         d1 = dd*exp(-m0*rfac)/(1.0d0-exp(-rfac))

         if (iper.eq.2) then
            e1 = exp(eye*rk1*eta/d)
            t1 = exp(-rfac*xi/d)
            
            z1p = (1+t1/e1+e1/t1)*d1
            z1m = conjg(z1p)
         else
            z1p = d1
            z1m = d1
         endif
         
         do i=1,2
            do ind=1,nd
               pwe1p(ind,i,mm)=pwe1p(ind,i,mm)*z1p
               pwe1m(ind,i,mm)=pwe1m(ind,i,mm)*z1m

               pww1p(ind,i,mm)=-pww1p(ind,i,mm)*z1m
               pww1m(ind,i,mm)=-pww1m(ind,i,mm)*z1p
               
            enddo
         enddo
      enddo

      do mm=1,nquad2
         rk2 = xnodes2(mm)
         erk2=eye*rk2
         
         do i=1,2
            do ind=1,nd
               zpe(ind,i)=0
               zme(ind,i)=0
               zpw(ind,i)=0
               zmw(ind,i)=0
            enddo
         enddo
         
         do j = 1,ns
            dx = exp(-rk2 *sources(1,j)/d)         
            zy = exp(-eye*rk2*sources(2,j)/d)
            
            ype = dx*zy
            yme = dx/zy
            
            ypw = zy/dx
            ymw = 1/dx/zy
         
            do i=1,2
            do ind=1,nd
               zpe(ind,i)=zpe(ind,i)+charge(ind,i,j)*ype
               zme(ind,i)=zme(ind,i)+charge(ind,i,j)*yme
               zpw(ind,i)=zpw(ind,i)+charge(ind,i,j)*ypw
               zmw(ind,i)=zmw(ind,i)+charge(ind,i,j)*ymw
            enddo
            enddo
         enddo

         do ind=1,nd
            pwe2p(ind,1,mm) = -rk2*zpe(ind,1)-erk2*zpe(ind,2)
            pwe2p(ind,2,mm) =-erk2*zpe(ind,1)+ rk2*zpe(ind,2)
            
            pwe2m(ind,1,mm) = -rk2*zme(ind,1)+erk2*zme(ind,2)
            pwe2m(ind,2,mm) = erk2*zme(ind,1)+ rk2*zme(ind,2)
            
            pww2p(ind,1,mm) =   rk2*zpw(ind,1)-erk2*zpw(ind,2)
            pww2p(ind,2,mm) = -erk2*zpw(ind,1)- rk2*zpw(ind,2)
            
            pww2m(ind,1,mm) =  rk2*zmw(ind,1)+erk2*zmw(ind,2)
            pww2m(ind,2,mm) = erk2*zmw(ind,1)- rk2*zmw(ind,2)
         enddo
         
         d2 = dd*exp(-m0*rk2) /(1.0d0-exp(-rk2))
         if (iper.eq.2) then
            e1 = exp(eye*rk2*eta/d)
            t2 = exp(-rk2*xi/d)
            z2p = (1+t2/e1+e1/t2)*d2
            z2m = conjg(z2p)
         else
            z2p = d2
            z2m = d2
         endif

         do i=1,2
            do ind=1,nd
               pwe2p(ind,i,mm)=pwe2p(ind,i,mm)*z2p
               pwe2m(ind,i,mm)=pwe2m(ind,i,mm)*z2m

               pww2p(ind,i,mm)=-pww2p(ind,i,mm)*z2m
               pww2m(ind,i,mm)=-pww2m(ind,i,mm)*z2p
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
      subroutine ms2dformeastwest_fast(nleg,eps,
     1    nd,beta,m0,cellpars,iper,
     1    ns,sources,charge,nquad1,xnodes1,nquad2,xnodes2,
     2    pwe1p,pwe1m,pwe2p,pwe2m,pww1p,pww1m,pww2p,pww2m)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*),sources(2,ns)
      real *8 xnodes1(nquad1),xnodes2(nquad2)
      complex *16 pwe1p(nd,2,nquad1),pwe1m(nd,2,nquad1)
      complex *16 pwe2p(nd,2,nquad2),pwe2m(nd,2,nquad2)
      complex *16 pww1p(nd,2,nquad1),pww1m(nd,2,nquad1)
      complex *16 pww2p(nd,2,nquad2),pww2m(nd,2,nquad2)
      complex *16 eye,charge(nd,2,ns)
      complex *16 ype,yme,z1p,z1m,z2p,z2m,e1,zy
      complex *16 ypw,ymw,erk1,erk2

      complex *16,allocatable:: zpe(:,:),zme(:,:),zpw(:,:),zmw(:,:)
      real *8, allocatable :: t(:), w(:), ts(:), lam(:), cc(:,:), ys(:)
      real *8, allocatable :: sk(:)
      
      complex *16, allocatable :: charges(:,:,:,:), coeffs(:,:,:,:)
      data eye/(0.0d0,1.0d0)/
c     for calling finufft
      integer *8, allocatable :: null
      integer *8 mpt,ncoeff
c
c
c---------------------------------------------------------------------
c     This subroutine forms planewave expansion coefficients 
c     induced by ns sources for all east/west interactions.
c
c
c     input parameters:
c
c     nd : number of expansions
c     beta - real *8, parameter of the modified Stokeslet
c     m0 - integer, index of initial unit cell count for west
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
c     ns - integer, number of sources
c     sources - real*8(2,ns) source locations
c     charge - complex *16(nd,2,ns) source strengths
c     nquad1 - number of quadrature nodes for the Yukawa part
c     xnodes1 - quadrature nodes for the Yukawa part
c     nquad2 - number of quadrature nodes for the Laplace part
c     xnodes2 - quadrature nodes for the Laplace part
c
c     output parameters:
c     
c     pwe1p,pwe1m - complex *16 (nd,2,nquad) east planewave coefficients 
c                   Yukawa part
c     pwe2p,pwe2m - complex *16 (nd,2,nquad) east planewave coefficients 
c                   Laplace part
c     pww1p,pww1m - complex *16 (nd,2,nquad) west planewave coefficients 
c                   Yukawa part
c     pww2p,pww2m - complex *16 (nd,2,nquad) west planewave coefficients 
c                   Laplace part
c
c
c---------------------------------------------------------------
c
      pi = 4.0d0*datan(1.0d0)
      
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)
      
      dd = -1.0d0/(4*pi*beta**2)

      allocate(t(nleg),w(nleg),lam(nleg),ts(nleg))
      itype = 1
      call legeexps(itype,nleg,t,u,v,w)
      call legbarywts(nleg,t,w,lam)

      do i = 1,nleg
         ts(i) = (d+abs(xi))*t(i)/2
      enddo
      
c     prep for vectorized NUFFT call
      ncoeff = 2*(nquad1+nquad2)

      allocate(charges(ns,2,nleg,nd),cc(nleg,ns))
      allocate(coeffs(ncoeff,2,nleg,nd),ys(ns))
      allocate(sk(ncoeff))
      
c     compute interpolation coeffs

      do i = 1,ns
         xx = sources(1,i)
         call legbarycoefs(nleg,ts,lam,xx,cc(1,i))
      enddo
      
c     set up equivalent (anterpolated) charges

      do ind=1,nd
      do j = 1,nleg
      do l = 1,2
      do i = 1,ns
         charges(i,l,j,ind) = charge(ind,l,i)*cc(j,i)
      enddo
      enddo
      enddo
      enddo
      
c     make y locations suitable for nufft calls 

      do i = 1,ns
         yy = sources(2,i)
         ys(i) = yy/d
      enddo

      do i=1,nquad1
         sk(i)=xnodes1(i)
         sk(i+nquad1)=-xnodes1(i)
      enddo

      k=nquad1*2
      do i=1,nquad2
         sk(i+k)=xnodes2(i)
         sk(i+nquad2+k)=-xnodes2(i)
      enddo
      
      mpt = ns
      ntrans = nleg*nd*2
      iflag = -1

cccc      call cpu_time(t1)
      call finufft1d3many(ntrans,mpt,ys,charges,iflag,eps,ncoeff,
     1     sk,coeffs,null,ier8)
      
      
      
      allocate(zpe(nd,2),zme(nd,2))
      allocate(zpw(nd,2),zmw(nd,2))
      
      do mm=1,nquad1
c
         rk1 = xnodes1(mm)
         erk1 = eye*rk1
         rfac = sqrt( rk1**2 + beta**2 )

         c2 = rk1**2/rfac
      
         do i=1,2
            do ind=1,nd
               zpe(ind,i)=0
               zme(ind,i)=0
               zpw(ind,i)=0
               zmw(ind,i)=0
            enddo
         enddo
         
         do j = 1,nleg
            dx = exp(-rfac*ts(j)/d)         
            
            do i=1,2
            do ind=1,nd
               ype = coeffs(mm,i,j,ind)*dx
               yme = coeffs(mm+nquad1,i,j,ind)*dx

               ypw = coeffs(mm,i,j,ind)/dx
               ymw = coeffs(mm+nquad1,i,j,ind)/dx

               zpe(ind,i)=zpe(ind,i)+ype
               zme(ind,i)=zme(ind,i)+yme
               zpw(ind,i)=zpw(ind,i)+ypw
               zmw(ind,i)=zmw(ind,i)+ymw
            enddo
            enddo
         enddo

         do ind=1,nd
            pwe1p(ind,1,mm) =   c2*zpe(ind,1)+erk1*zpe(ind,2)
            pwe1p(ind,2,mm) = erk1*zpe(ind,1)-rfac*zpe(ind,2)
            
            pwe1m(ind,1,mm) =    c2*zme(ind,1)-erk1*zme(ind,2)
            pwe1m(ind,2,mm) = -erk1*zme(ind,1)-rfac*zme(ind,2)
               
            pww1p(ind,1,mm) =  -c2*zpw(ind,1)+erk1*zpw(ind,2)
            pww1p(ind,2,mm) = erk1*zpw(ind,1)+rfac*zpw(ind,2)
            
            pww1m(ind,1,mm) =   -c2*zmw(ind,1)-erk1*zmw(ind,2)
            pww1m(ind,2,mm) = -erk1*zmw(ind,1)+rfac*zmw(ind,2)
         enddo

         d1 = dd*exp(-m0*rfac)/(1.0d0-exp(-rfac))

         if (iper.eq.2) then
            e1 = exp(eye*rk1*eta/d)
            t1 = exp(-rfac*xi/d)
            
            z1p = (1+t1/e1+e1/t1)*d1
            z1m = conjg(z1p)
         else
            z1p = d1
            z1m = d1
         endif
         
         do i=1,2
            do ind=1,nd
               pwe1p(ind,i,mm)=pwe1p(ind,i,mm)*z1p
               pwe1m(ind,i,mm)=pwe1m(ind,i,mm)*z1m

               pww1p(ind,i,mm)=-pww1p(ind,i,mm)*z1m
               pww1m(ind,i,mm)=-pww1m(ind,i,mm)*z1p
               
            enddo
         enddo
      enddo

      k = 2*nquad1
      do mm=1,nquad2
         rk2 = xnodes2(mm)
         erk2=eye*rk2
         
         do i=1,2
            do ind=1,nd
               zpe(ind,i)=0
               zme(ind,i)=0
               zpw(ind,i)=0
               zmw(ind,i)=0
            enddo
         enddo
         
         do j = 1,nleg
            dx = exp(-rk2 *ts(j)/d)         
         
            do i=1,2
            do ind=1,nd
               ype = coeffs(mm+k,i,j,ind)*dx
               yme = coeffs(mm+k+nquad2,i,j,ind)*dx

               ypw = coeffs(mm+k,i,j,ind)/dx
               ymw = coeffs(mm+k+nquad2,i,j,ind)/dx

               zpe(ind,i)=zpe(ind,i)+ype
               zme(ind,i)=zme(ind,i)+yme
               zpw(ind,i)=zpw(ind,i)+ypw
               zmw(ind,i)=zmw(ind,i)+ymw
            enddo
            enddo
         enddo

         do ind=1,nd
            pwe2p(ind,1,mm) = -rk2*zpe(ind,1)-erk2*zpe(ind,2)
            pwe2p(ind,2,mm) =-erk2*zpe(ind,1)+ rk2*zpe(ind,2)
            
            pwe2m(ind,1,mm) = -rk2*zme(ind,1)+erk2*zme(ind,2)
            pwe2m(ind,2,mm) = erk2*zme(ind,1)+ rk2*zme(ind,2)
            
            pww2p(ind,1,mm) =   rk2*zpw(ind,1)-erk2*zpw(ind,2)
            pww2p(ind,2,mm) = -erk2*zpw(ind,1)- rk2*zpw(ind,2)
            
            pww2m(ind,1,mm) =  rk2*zmw(ind,1)+erk2*zmw(ind,2)
            pww2m(ind,2,mm) = erk2*zmw(ind,1)- rk2*zmw(ind,2)
         enddo
         
         d2 = dd*exp(-m0*rk2) /(1.0d0-exp(-rk2))
         if (iper.eq.2) then
            e1 = exp(eye*rk2*eta/d)
            t2 = exp(-rk2*xi/d)
            z2p = (1+t2/e1+e1/t2)*d2
            z2m = conjg(z2p)
         else
            z2p = d2
            z2m = d2
         endif

         do i=1,2
            do ind=1,nd
               pwe2p(ind,i,mm)=pwe2p(ind,i,mm)*z2p
               pwe2m(ind,i,mm)=pwe2m(ind,i,mm)*z2m

               pww2p(ind,i,mm)=-pww2p(ind,i,mm)*z2m
               pww2m(ind,i,mm)=-pww2m(ind,i,mm)*z2p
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
      subroutine ms2deastwesteval(nd,beta,cellpars,
     1    nquad1,xnodes1,ws1,nquad2,xnodes2,ws2,
     2    pwe1p,pwe1m,pwe2p,pwe2m,pww1p,pww1m,pww2p,pww2m,
     3    nt,targ,pot)
      implicit real *8 (a-h,o-z)
      real *8 xnodes1(nquad1),ws1(nquad1)
      real *8 xnodes2(nquad2),ws2(nquad2)
      real *8 cellpars(*),targ(2,nt)
      complex *16 pwe1p(nd,2,nquad1),pwe1m(nd,2,nquad1)
      complex *16 pwe2p(nd,2,nquad2),pwe2m(nd,2,nquad2)
      complex *16 pww1p(nd,2,nquad1),pww1m(nd,2,nquad1)
      complex *16 pww2p(nd,2,nquad2),pww2m(nd,2,nquad2)
      complex *16 pot(nd,2,nt)
      complex *16 zp,zm
      complex *16, allocatable :: zpot(:,:)
      complex *16 eye
      data eye/(0.0d0,1.0d0)/
c
c
c--------------------------------------------------------------------
c     This subroutine evaluates the east part of the periodization operator
c     nt targets with precomputed quadrature nodes and weights.
c
c
c     input parameters:
c
c     beta - real *8, parameter of bessel function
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
c     nquad1 - integer, number of quadrature nodes for the Yukawa part
c     xnodes1 - real*8(nquad), quadrature nodes for the Yukawa part
c     ws1 - real*8(nquad), quadrature weights
c      
c     nquad2 - integer, number of quadrature nodes for the Laplace part
c     xnodes2 - real*8(nquad), quadrature nodes for the Laplace part
c     ws2 - real*8(nquad), quadrature weights for the Laplace part
c     
c     pwe1p,pwe1m - complex *16 (nd,2,nquad) east planewave coefficients 
c                   Yukawa part
c     pwe2p,pwe2m - complex *16 (nd,2,nquad) east planewave coefficients 
c                   Laplace part
c     pww1p,pww1m - complex *16 (nd,2,nquad) west planewave coefficients 
c                   Yukawa part
c     pww2p,pww2m - complex *16 (nd,2,nquad) west planewave coefficients 
c                   Laplace part
c      
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c
c
c     output parameters:
c     
c     pot - complex *16(nd,2,nt), incremented potential evaluated at nt targets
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
           zpot(ind,i) = 0.0d0
        enddo
        enddo
c	  
        do mm = 1,nquad1
          rk1 = xnodes1(mm)
          rfac = sqrt(rk1**2 + beta**2)

          zp = exp( eye*rk1*targ(2,j)/d )*ws1(mm)
          zm = conjg(zp)

          dx = exp(rfac*targ(1,j)/d)

          do i=1,2
          do ind=1,nd
            zpot(ind,i)=zpot(ind,i)
     1           +zp*(pwe1p(ind,i,mm)*dx+pww1p(ind,i,mm)/dx)
     2           +zm*(pwe1m(ind,i,mm)*dx+pww1m(ind,i,mm)/dx)
          enddo
          enddo
        enddo    
c
        do mm = 1,nquad2
          rk2 = xnodes2(mm)

          zp = exp( eye*rk2*targ(2,j)/d)*ws2(mm)
          zm = conjg(zp)

          dx = exp(rk2*targ(1,j)/d)

          do i=1,2
          do ind=1,nd
            zpot(ind,i)=zpot(ind,i)
     1           +zp*(pwe2p(ind,i,mm)*dx+pww2p(ind,i,mm)/dx)
     2           +zm*(pwe2m(ind,i,mm)*dx+pww2m(ind,i,mm)/dx)
          enddo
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
c
      subroutine ms2deastwesteval_fast(nleg,eps,nd,beta,cellpars,
     1    nquad1,xnodes1,ws1,nquad2,xnodes2,ws2,
     2    pwe1p,pwe1m,pwe2p,pwe2m,pww1p,pww1m,pww2p,pww2m,
     3    nt,targ,pot)
      implicit real *8 (a-h,o-z)
      real *8 xnodes1(nquad1),ws1(nquad1)
      real *8 xnodes2(nquad2),ws2(nquad2)
      real *8 cellpars(*),targ(2,nt)
      complex *16 pwe1p(nd,2,nquad1),pwe1m(nd,2,nquad1)
      complex *16 pwe2p(nd,2,nquad2),pwe2m(nd,2,nquad2)
      complex *16 pww1p(nd,2,nquad1),pww1m(nd,2,nquad1)
      complex *16 pww2p(nd,2,nquad2),pww2m(nd,2,nquad2)
      complex *16 pot(nd,2,nt)
      complex *16 zp,zm,zpot
      complex *16 eye
      data eye/(0.0d0,1.0d0)/

      real *8, allocatable :: t(:), w(:), ts(:), lam(:), c(:), ys(:)
      real *8, allocatable :: rlam(:)
      complex *16, allocatable :: vals(:,:,:,:), coeffs(:,:,:,:)

c     for calling finufft
      integer *8, allocatable :: null
      integer *8 mpt,ncoeff
c
c
c--------------------------------------------------------------------
c     This subroutine evaluates the east part of the periodization operator
c     nt targets with precomputed quadrature nodes and weights.
c
c
c     input parameters:
c
c     beta - real *8, parameter of bessel function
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
c     nquad1 - integer, number of quadrature nodes for the Yukawa part
c     xnodes1 - real*8(nquad), quadrature nodes for the Yukawa part
c     ws1 - real*8(nquad), quadrature weights
c      
c     nquad2 - integer, number of quadrature nodes for the Laplace part
c     xnodes2 - real*8(nquad), quadrature nodes for the Laplace part
c     ws2 - real*8(nquad), quadrature weights for the Laplace part
c     
c     pwe1p,pwe1m - complex *16 (nd,2,nquad) east planewave coefficients 
c                   Yukawa part
c     pwe2p,pwe2m - complex *16 (nd,2,nquad) east planewave coefficients 
c                   Laplace part
c     pww1p,pww1m - complex *16 (nd,2,nquad) west planewave coefficients 
c                   Yukawa part
c     pww2p,pww2m - complex *16 (nd,2,nquad) west planewave coefficients 
c                   Laplace part
c      
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c
c
c     output parameters:
c     
c     pot - complex *16(nd,2,nt), incremented potential evaluated at nt targets
c----------------------------------------------------------------------
c
      pi = 4*atan(1.0d0)

      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)

      allocate(t(nleg),w(nleg),lam(nleg),ts(nleg),c(nleg))
      itype = 1
      call legeexps(itype,nleg,t,u,v,w)
      call legbarywts(nleg,t,w,lam)

      do i = 1,nleg
         ts(i) = (d+abs(xi))*t(i)/2
      enddo
      
c     prep for vectorized NUFFT call
      ncoeff = 2*(nquad1+nquad2)
      allocate(vals(nt,2,nleg,nd),
     1     coeffs(ncoeff,2,nleg,nd),ys(nt))
      allocate(rlam(ncoeff))
      
      do i=1,nquad1
         rlam(i)=xnodes1(i)
         rlam(i+nquad1)=-xnodes1(i)
      enddo

      kk=nquad1*2
      do i=1,nquad2
         rlam(i+kk)=xnodes2(i)
         rlam(i+nquad2+kk)=-xnodes2(i)
      enddo
      
      do j=1,nleg
c	  
        do mm = 1,nquad1
          rk1 = xnodes1(mm)
          rfac = sqrt(rk1**2 + beta**2)

          dx = exp(rfac*ts(j)/d)

          do i=1,2
          do ind=1,nd
             coeffs(mm,i,j,ind)=
     1           (pwe1p(ind,i,mm)*dx+pww1p(ind,i,mm)/dx)*ws1(mm)
             coeffs(mm+nquad1,i,j,ind)=
     1           (pwe1m(ind,i,mm)*dx+pww1m(ind,i,mm)/dx)*ws1(mm)
          enddo
          enddo
        enddo    
c
        do mm = 1,nquad2
          rk2 = xnodes2(mm)

          dx = exp(rk2*ts(j)/d)

          do i=1,2
          do ind=1,nd
             coeffs(mm+kk,i,j,ind)=
     1           (pwe2p(ind,i,mm)*dx+pww2p(ind,i,mm)/dx)*ws2(mm)
             coeffs(mm+kk+nquad2,i,j,ind)=
     1           +(pwe2m(ind,i,mm)*dx+pww2m(ind,i,mm)/dx)*ws2(mm)
          enddo
          enddo
        enddo
c       
      enddo

c
c
c     make y locations suitable for fft call using periodicity
c
      do i = 1,nt
         yy = targ(2,i)
         ys(i) = yy/d
      enddo

      ntrans = nleg*nd*2
      iflag = 1
      mpt = nt
      
      call finufft1d3many(ntrans,ncoeff,rlam,coeffs,iflag,eps,mpt,
     1     ys,vals,null,ier8)
c
c     interpolate
c
      do i = 1,nt
         xx = targ(1,i)
         call legbarycoefs(nleg,ts,lam,xx,c)

         do k=1,2
         do ind=1,nd
            zpot=0
            do j=1,nleg
               zpot=zpot+c(j)*vals(i,k,j,ind)
            enddo
            pot(ind,k,i)=pot(ind,k,i)+zpot
         enddo
         enddo
      enddo
      
      return
      end
c
c
c
c
c
