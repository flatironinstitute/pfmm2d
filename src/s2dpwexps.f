c
c    $Date: 2020-12-07 $
c    $Revision:$
c
c     Created by Shidong Jiang on 12/07/2020 
c
c     last modified on 08/25/2021 by Shidong Jiang 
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
c    of the planewave expansion for 2d Stokeslet routines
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
      subroutine s2dformnorthsouth(nd,cellpars,ns,sources,charge,
     1    mterms,pwn1,pwn2,pws1,pws2)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 sources(2,ns)
      complex *16 charge(nd,2,ns)
      complex *16 pwn1(nd,2,-mterms:mterms),pwn2(nd,2,-mterms:mterms)
      complex *16 pws1(nd,2,-mterms:mterms),pws2(nd,2,-mterms:mterms)
      complex *16 eye,zm,zb,t1,t2,ztmp
      real *8, allocatable :: dexpy(:,:),dwy(:)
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
      
      fac = 1.0d0/(4*d)

      allocate(zs1(nd,2),zs2(nd,2))
      allocate(zn1(nd,2),zn2(nd,2))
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
            do i=1,2
            do ind=1,nd
               zn1(ind,i)=0
               zn2(ind,i)=0
               zs1(ind,i)=0
               zs2(ind,i)=0
            enddo
            enddo
         
            do j = 1,ns
               zb=zexpx(mm,j)*dexpy(mm,j)
               zm=zb*sources(2,j)

               do i=1,2
               do ind=1,nd
                  zs1(ind,i) = zs1(ind,i)+zb*charge(ind,i,j)
                  zs2(ind,i) = zs2(ind,i)+zm*charge(ind,i,j)               
               enddo
               enddo
            
               zb=zexpx(mm,j)/dexpy(mm,j)
               zm=zb*sources(2,j)

               do i=1,2
               do ind=1,nd
                  zn1(ind,i) = zn1(ind,i)+zb*charge(ind,i,j)
                  zn2(ind,i) = zn2(ind,i)+zm*charge(ind,i,j)               
               enddo
               enddo
            enddo
         
            t1 = dwy(mm)*zwx(mm)
            t2 = t1*t1/(1-t1)*fac
            
            do i=1,2
            do ind=1,nd
               pws1(ind,i,mm)=zs1(ind,i)*t2
               pws2(ind,i,mm)=zs2(ind,i)*t2
            enddo
            enddo
         
            t1 = dwy(mm)/zwx(mm)
            t2 = t1*t1/(1-t1)*fac
            
            do i=1,2
            do ind=1,nd
               pwn1(ind,i,mm)=zn1(ind,i)*t2
               pwn2(ind,i,mm)=zn2(ind,i)*t2
            enddo
            enddo
         endif
      enddo

      do i=1,2
      do ind=1,nd
         pws1(ind,i,0)=0
         pws2(ind,i,0)=0
         pwn1(ind,i,0)=0
         pwn2(ind,i,0)=0
      enddo
      enddo

      do j=1,ns
      do ind=1,nd
         pws2(ind,1,0)=pws2(ind,1,0)+sources(2,j)*charge(ind,1,j)
         pwn2(ind,1,0)=pwn2(ind,1,0)+sources(2,j)*charge(ind,1,j)
      enddo
      enddo

      fac=-1.0d0/(2*d*eta)
      do ind=1,nd
         pws2(ind,1,0)=fac*pws2(ind,1,0)
         pwn2(ind,1,0)=fac*pwn2(ind,1,0)
      enddo
c  
      return
      end
c
c
c
      subroutine s2dformnorthsouth_fast(nleg,eps,
     1    nd,cellpars,ns,sources,charge,
     2    mterms,pwn1,pwn2,pws1,pws2)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 sources(2,ns)
      complex *16 charge(nd,2,ns)
      complex *16 pwn1(nd,2,-mterms:mterms),pwn2(nd,2,-mterms:mterms)
      complex *16 pws1(nd,2,-mterms:mterms),pws2(nd,2,-mterms:mterms)
      complex *16 eye,zm,zb,t1,t2,ztmp,zj
      real *8, allocatable :: dexpy(:,:),dwy(:)
      complex *16, allocatable :: zn1(:,:),zn2(:,:),zwx(:)
      complex *16, allocatable :: zs1(:,:),zs2(:,:)

      real *8, allocatable :: t(:), w(:), ts(:), lam(:), cc(:,:), xs(:)
      complex *16, allocatable :: charges(:,:,:,:), coeffs(:,:,:,:)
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
      
      fac = 1.0d0/(4*d)

      allocate(t(nleg),w(nleg),lam(nleg),ts(nleg))
      itype = 1
      call legeexps(itype,nleg,t,u,v,w)
      call legbarywts(nleg,t,w,lam)

      do i = 1,nleg
         ts(i) = eta*t(i)/2
      enddo

      allocate(zs1(nd,2),zs2(nd,2))
      allocate(zn1(nd,2),zn2(nd,2))
      allocate(dexpy(-mterms:mterms,nleg))
      allocate(dwy(-mterms:mterms),zwx(-mterms:mterms))
      
      a0=2*pi/d
      do j=1,nleg
         dtmp=exp(a0*ts(j))
         dexpy(1,j)=dtmp
         do i=2,mterms
            dexpy(i,j)=dexpy(i-1,j)*dtmp
         enddo
         do i=-mterms,-1
            dexpy(i,j)=dexpy(-i,j)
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
      
c     prep for vectorized NUFFT call

      allocate(charges(ns,2,nleg,nd),cc(nleg,ns),
     1     coeffs(-mterms:mterms,2,nleg,nd),xs(ns))

c     compute interpolation coeffs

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
         if (mm .ne. 0) then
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
                  zb=zj*dexpy(mm,j)
                  zm=zb*ts(j)

                  zs1(ind,i) = zs1(ind,i)+zb
                  zs2(ind,i) = zs2(ind,i)+zm
            
                  zb=zj/dexpy(mm,j)
                  zm=zb*ts(j)

                  zn1(ind,i) = zn1(ind,i)+zb
                  zn2(ind,i) = zn2(ind,i)+zm
               enddo
               enddo
            enddo
         
            t1 = dwy(mm)*zwx(mm)
            t2 = t1*t1/(1-t1)*fac
            
            do i=1,2
            do ind=1,nd
               pws1(ind,i,mm)=zs1(ind,i)*t2
               pws2(ind,i,mm)=zs2(ind,i)*t2
            enddo
            enddo
         
            t1 = dwy(mm)/zwx(mm)
            t2 = t1*t1/(1-t1)*fac
            
            do i=1,2
            do ind=1,nd
               pwn1(ind,i,mm)=zn1(ind,i)*t2
               pwn2(ind,i,mm)=zn2(ind,i)*t2
            enddo
            enddo
         endif
      enddo

      do i=1,2
      do ind=1,nd
         pws1(ind,i,0)=0
         pws2(ind,i,0)=0
         pwn1(ind,i,0)=0
         pwn2(ind,i,0)=0
      enddo
      enddo

      do j=1,ns
      do ind=1,nd
         pws2(ind,1,0)=pws2(ind,1,0)+sources(2,j)*charge(ind,1,j)
         pwn2(ind,1,0)=pwn2(ind,1,0)+sources(2,j)*charge(ind,1,j)
      enddo
      enddo

      fac=-1.0d0/(2*d*eta)
      do ind=1,nd
         pws2(ind,1,0)=fac*pws2(ind,1,0)
         pwn2(ind,1,0)=fac*pwn2(ind,1,0)
      enddo
c  
      return
      end
c
c
c
      subroutine s2dnorthsoutheval(nd,cellpars,mterms,
     1    pwn1,pwn2,pws1,pws2,nt,targ,pot)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 targ(2,nt)
      complex *16 pwn1(nd,2,-mterms:mterms)
      complex *16 pwn2(nd,2,-mterms:mterms)
      complex *16 pws1(nd,2,-mterms:mterms)
      complex *16 pws2(nd,2,-mterms:mterms)
      complex *16 pot(nd,2,nt)
      complex *16 eye,zfac,sm,t1,t2,ztmp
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
          
            zfac = zexpx(mm,j)*dexpy(mm,j)
            t1 = zwx(mm)*dwy(mm) 
            t2 = targ(2,j)-eta*(2-t1)/(1-t1)

            do i=1,2
            do ind=1,nd
               zpot(ind,i) = zpot(ind,i)+pwn1(ind,i,mm)*zfac/afac 
            enddo
            enddo

            do ind=1,nd
               zpot(ind,1) = zpot(ind,1)
     1             + ( -pwn2(ind,1,mm)+sm*pwn2(ind,2,mm)
     2             +t2*(pwn1(ind,1,mm)-sm*pwn1(ind,2,mm)) )*zfac
               zpot(ind,2) = zpot(ind,2)
     1             + (  sm*pwn2(ind,1,mm)+pwn2(ind,2,mm)
     2             -t2*(sm*pwn1(ind,1,mm)+pwn1(ind,2,mm)) )*zfac
            enddo

            zfac = zexpx(mm,j)/dexpy(mm,j)
            t1 = dwy(mm)/zwx(mm)
            t2 = targ(2,j)+eta*(2-t1)/(1-t1)

            do i=1,2
            do ind=1,nd
               zpot(ind,i) = zpot(ind,i)+pws1(ind,i,mm)*zfac/afac 
            enddo
            enddo

            do ind=1,nd
               zpot(ind,1) = zpot(ind,1)
     1             + (  pws2(ind,1,mm)+sm*pws2(ind,2,mm)
     2             -t2*(pws1(ind,1,mm)+sm*pws1(ind,2,mm)) )*zfac
               zpot(ind,2) = zpot(ind,2)
     1             + (  sm*pws2(ind,1,mm)-pws2(ind,2,mm)
     1             -t2*(sm*pws1(ind,1,mm)-pws1(ind,2,mm)) )*zfac
            enddo
          endif
        enddo 

        do i=1,2
        do ind=1,nd
           pot(ind,i,j)=pot(ind,i,j)+zpot(ind,i)
        enddo
        enddo
        
        do ind=1,nd
           pot(ind,1,j)=pot(ind,1,j)
     1         +targ(2,j)*(pwn2(ind,1,0)+pws2(ind,1,0))
        enddo
      enddo

c
      return
      end
c
c
c
c
      subroutine s2dnorthsoutheval_fast(nleg,eps,nd,cellpars,mterms,
     1    pwn1,pwn2,pws1,pws2,nt,targ,pot)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 targ(2,nt)
      complex *16 pwn1(nd,2,-mterms:mterms)
      complex *16 pwn2(nd,2,-mterms:mterms)
      complex *16 pws1(nd,2,-mterms:mterms)
      complex *16 pws2(nd,2,-mterms:mterms)
      complex *16 pot(nd,2,nt)
      complex *16 eye,zfac,t1,ztmp,zpot,sm,ztmp1,ztmp2,zv(2)
      real *8, allocatable :: dexpy(:,:),dwy(:),am(:)
      complex *16, allocatable :: zwx(:),cn(:),cs(:)
      complex *16, allocatable :: cpw(:,:,:)

      real *8, allocatable :: t(:), w(:), ts(:), lam(:), c(:), xs(:)
      complex *16, allocatable :: vals(:,:,:,:)
      complex *16, allocatable :: coeffs(:,:,:,:)
      
      data eye/(0.0d0,1.0d0)/
c     for calling finufft
      integer *8, allocatable :: null
      integer *8 mpt,ncoeff
c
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
      allocate(dwy(-mterms:mterms))
      allocate(zwx(-mterms:mterms))
      allocate(cn(-mterms:mterms))
      allocate(cs(-mterms:mterms))
      allocate(am(-mterms:mterms))
      allocate(cpw(-mterms:mterms,nd,4))
c
c     precomputation
c      
      a0=2*pi/d
      do j=1,nleg
         dtmp=exp(a0*ts(j))
         dexpy(1,j)=dtmp
         do i=2,mterms
            dexpy(i,j)=dexpy(i-1,j)*dtmp
         enddo
         do i=-mterms,-1
            dexpy(i,j)=dexpy(-i,j)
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


      alpha=1/a0
      do mm=1,mterms
         am(mm)=alpha/mm
      enddo
      do mm=-mterms,-1
         am(mm)=am(-mm)
      enddo

      do mm=-mterms,mterms
         t1 = zwx(mm)*dwy(mm) 
         cn(mm) = -eta*(2-t1)/(1-t1)
      enddo

      do mm=-mterms,mterms
         t1 = dwy(mm)/zwx(mm)
         cs(mm) = eta*(2-t1)/(1-t1)
      enddo

      do ind=1,nd
      do mm=-mterms,mterms
         if (mm .ne. 0) then
            if (mm .gt. 0) then
               sm = eye
            else
               sm = -eye
            endif
            cpw(mm,ind,1)=pwn1(ind,1,mm)-sm*pwn1(ind,2,mm)
            cpw(mm,ind,2)=pwn2(ind,1,mm)-sm*pwn2(ind,2,mm)
            cpw(mm,ind,3)=pws1(ind,1,mm)+sm*pws1(ind,2,mm)
            cpw(mm,ind,4)=pws2(ind,1,mm)+sm*pws2(ind,2,mm)
         endif
      enddo
      enddo
c
c     preprocess block operations for each mode
c
      do ind=1,nd
      do j=1,nleg
      do i=1,2
      do mm=-mterms,mterms
         if (mm .ne. 0) then
            if (mm .gt. 0) then
               sm = eye
            else
               sm = -eye
            endif

            ztmp1 = (cpw(mm,ind,1)*(ts(j)+cn(mm))
     1              -cpw(mm,ind,2) )*dexpy(mm,j)
            ztmp2 = (cpw(mm,ind,3)*(ts(j)+cs(mm))
     2              -cpw(mm,ind,4) )/dexpy(mm,j)
            
            zv(1) = ztmp1-ztmp2
            zv(2) = -sm*(ztmp1+ztmp2)

            coeffs(mm,i,j,ind) = ( pwn1(ind,i,mm)*dexpy(mm,j)
     1                            +pws1(ind,i,mm)/dexpy(mm,j) )*am(mm)
     2                         + zv(i)
         endif
      enddo
      enddo
      enddo
      enddo

      do ind=1,nd
      do j=1,nleg
      do i=1,2
         coeffs(0,i,j,ind)=0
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

c     interpolate back to the original target points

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
c     add the zeroth mode correction
      do j=1,nt
         do ind=1,nd
            pot(ind,1,j)=pot(ind,1,j)
     1          +targ(2,j)*(pwn2(ind,1,0)+pws2(ind,1,0))
         enddo
      enddo

c
      return
      end
c
c
c
c
      subroutine s2dformeastwest(nd,m0,cellpars,
     1    ns,sources,charge,nquad,xs,
     2    pwe1p,pwe1m,pwe2p,pwe2m,pww1p,pww1m,pww2p,pww2m)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 sources(2,ns),xs(nquad)
      complex *16 pwe1p(nd,2,nquad),pwe1m(nd,2,nquad)
      complex *16 pwe2p(nd,2,nquad),pwe2m(nd,2,nquad)
      complex *16 pww1p(nd,2,nquad),pww1m(nd,2,nquad)
      complex *16 pww2p(nd,2,nquad),pww2m(nd,2,nquad)
      complex *16 eye,charge(nd,2,ns)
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

      fac = 1.0d0/(8*pi)
      
      do j=1,nquad
         do i=1,2
         do ind=1,nd
            pwe1p(ind,i,j) = 0.0d0
            pwe1m(ind,i,j) = 0.0d0
            pwe2p(ind,i,j) = 0.0d0
            pwe2m(ind,i,j) = 0.0d0
            
            pww1p(ind,i,j) = 0.0d0
            pww1m(ind,i,j) = 0.0d0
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

            do i=1,2
            do ind=1,nd
               pwe1p(ind,i,k) = pwe1p(ind,i,k)+yp*charge(ind,i,j)
               pwe1m(ind,i,k) = pwe1m(ind,i,k)+ym*charge(ind,i,j)
               
               ztmp = charge(ind,i,j)*sources(1,j)/d
               pwe2p(ind,i,k) = pwe2p(ind,i,k)+yp*ztmp
               pwe2m(ind,i,k) = pwe2m(ind,i,k)+ym*ztmp
            enddo
            enddo

            yp = zexpy/dexpx
            ym = 1/dexpx/zexpy
            do i=1,2
            do ind=1,nd
               pww1p(ind,i,k) = pww1p(ind,i,k)+yp*charge(ind,i,j)
               pww1m(ind,i,k) = pww1m(ind,i,k)+ym*charge(ind,i,j)
               
               ztmp = charge(ind,i,j)*sources(1,j)/d
               pww2p(ind,i,k) = pww2p(ind,i,k)+yp*ztmp
               pww2m(ind,i,k) = pww2m(ind,i,k)+ym*ztmp
            enddo
            enddo

            
         enddo
c

         d2 = fac*exp(-m0*rk1) /(1-exp(-rk1))
         do i=1,2
         do ind=1,nd
            pwe1p(ind,i,k)=pwe1p(ind,i,k)*d2
            pwe1m(ind,i,k)=pwe1m(ind,i,k)*d2
            pwe2p(ind,i,k)=pwe2p(ind,i,k)*d2
            pwe2m(ind,i,k)=pwe2m(ind,i,k)*d2
            
            pww1p(ind,i,k)=pww1p(ind,i,k)*d2
            pww1m(ind,i,k)=pww1m(ind,i,k)*d2
            pww2p(ind,i,k)=pww2p(ind,i,k)*d2
            pww2m(ind,i,k)=pww2m(ind,i,k)*d2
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
      subroutine s2dformeastwest_fast(nleg,eps,nd,m0,cellpars,
     1    ns,sources,charge,nquad,rlambdas,
     2    pwe1p,pwe1m,pwe2p,pwe2m,pww1p,pww1m,pww2p,pww2m)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 sources(2,ns),rlambdas(nquad)
      complex *16 pwe1p(nd,2,nquad),pwe1m(nd,2,nquad)
      complex *16 pwe2p(nd,2,nquad),pwe2m(nd,2,nquad)
      complex *16 pww1p(nd,2,nquad),pww1m(nd,2,nquad)
      complex *16 pww2p(nd,2,nquad),pww2m(nd,2,nquad)
      complex *16 eye,charge(nd,2,ns)
      complex *16 yp,ym,zexpy,ztmp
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

      fac = 1.0d0/(8*pi)

      allocate(t(nleg),w(nleg),lam(nleg),ts(nleg))
      itype = 1
      call legeexps(itype,nleg,t,u,v,w)
      call legbarywts(nleg,t,w,lam)

      do i = 1,nleg
         ts(i) = (d+abs(xi))*t(i)/2 
      enddo
      
c     prep for vectorized NUFFT call

      allocate(charges(ns,2,nleg,nd),cc(nleg,ns))
      allocate(coeffs(2*nquad,2,nleg,nd),ys(ns))
      allocate(sk(2*nquad))
      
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

      do i=1,nquad
         sk(i)=rlambdas(i)
         sk(i+nquad)=-rlambdas(i)
      enddo
      
      mpt = ns
      ntrans = nleg*nd*2
      iflag = -1
      ncoeff = 2*nquad

cccc      call cpu_time(t1)
      call finufft1d3many(ntrans,mpt,ys,charges,iflag,eps,ncoeff,
     1     sk,coeffs,null,ier8)
      
      
      do j=1,nquad
         do i=1,2
         do ind=1,nd
            pwe1p(ind,i,j) = 0.0d0
            pwe1m(ind,i,j) = 0.0d0
            pwe2p(ind,i,j) = 0.0d0
            pwe2m(ind,i,j) = 0.0d0
            
            pww1p(ind,i,j) = 0.0d0
            pww1m(ind,i,j) = 0.0d0
            pww2p(ind,i,j) = 0.0d0
            pww2m(ind,i,j) = 0.0d0
         enddo
         enddo
      enddo

      do k=1,nquad
         rk1=rlambdas(k)
         do j = 1,nleg
            dexpx = exp(-rk1*ts(j)/d)         

            do i=1,2
            do ind=1,nd
               yp = coeffs(k,i,j,ind)*dexpx
               ym = coeffs(k+nquad,i,j,ind)*dexpx
               
               pwe1p(ind,i,k) = pwe1p(ind,i,k)+yp
               pwe1m(ind,i,k) = pwe1m(ind,i,k)+ym
               
               pwe2p(ind,i,k) = pwe2p(ind,i,k)+yp*ts(j)/d
               pwe2m(ind,i,k) = pwe2m(ind,i,k)+ym*ts(j)/d
            enddo
            enddo

            do i=1,2
            do ind=1,nd
               yp = coeffs(k,i,j,ind)/dexpx
               ym = coeffs(k+nquad,i,j,ind)/dexpx
               
               pww1p(ind,i,k) = pww1p(ind,i,k)+yp
               pww1m(ind,i,k) = pww1m(ind,i,k)+ym
               
               pww2p(ind,i,k) = pww2p(ind,i,k)+yp*ts(j)/d
               pww2m(ind,i,k) = pww2m(ind,i,k)+ym*ts(j)/d
            enddo
            enddo
         enddo
c

         d2 = fac*exp(-m0*rk1) /(1-exp(-rk1))
         do i=1,2
         do ind=1,nd
            pwe1p(ind,i,k)=pwe1p(ind,i,k)*d2
            pwe1m(ind,i,k)=pwe1m(ind,i,k)*d2
            pwe2p(ind,i,k)=pwe2p(ind,i,k)*d2
            pwe2m(ind,i,k)=pwe2m(ind,i,k)*d2
            
            pww1p(ind,i,k)=pww1p(ind,i,k)*d2
            pww1m(ind,i,k)=pww1m(ind,i,k)*d2
            pww2p(ind,i,k)=pww2p(ind,i,k)*d2
            pww2m(ind,i,k)=pww2m(ind,i,k)*d2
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
      subroutine s2deastwesteval(nd,m0,cellpars,iper,nquad,xs,ws,
     1    pwe1p,pwe1m,pwe2p,pwe2m,pww1p,pww1m,pww2p,pww2m,
     2    nt,targ,pot)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 xs(nquad),ws(nquad)
      real *8 targ(2,nt)
      complex *16 pwe1p(nd,2,nquad),pwe1m(nd,2,nquad)
      complex *16 pwe2p(nd,2,nquad),pwe2m(nd,2,nquad)
      complex *16 pww1p(nd,2,nquad),pww1m(nd,2,nquad)
      complex *16 pww2p(nd,2,nquad),pww2m(nd,2,nquad)
      complex *16 pot(nd,2,nt)
      complex *16, allocatable :: zpot(:,:)
      complex *16 zp,zm,e1,c1p,c1m,c2p,c2m,zexpy,zwy
      complex *16 eye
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
          zp = dexpx*zexpy
          zm = dexpx/zexpy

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
          
          t2 = exp(-rk1)
          rd = targ(1,j)/d-(m0-(m0-1)*t2)/(1-t2)
          
          do i=1,2
          do ind=1,nd
             zpot(ind,i)=zpot(ind,i)
     1           +(pwe1p(ind,i,mm)*c1p*zp+pwe1m(ind,i,mm)*c1m*zm)
     2           *ws(mm)/rk1
          enddo
          enddo

          do ind=1,nd
             zpot(ind,1)=zpot(ind,1)
     1           +((c2p-rd*c1p)*(pwe1p(ind,1,mm)+eye*pwe1p(ind,2,mm))*zp
     1            +(c2m-rd*c1m)*(pwe1m(ind,1,mm)-eye*pwe1m(ind,2,mm))*zm
     2           +(pwe2p(ind,1,mm)+eye*pwe2p(ind,2,mm))*zp*c1p
     3           +(pwe2m(ind,1,mm)-eye*pwe2m(ind,2,mm))*zm*c1m )*ws(mm)

             zpot(ind,2)=zpot(ind,2)
     1          +((c2p-rd*c1p)*( eye*pwe1p(ind,1,mm)-pwe1p(ind,2,mm))*zp
     1           +(c2m-rd*c1m)*(-eye*pwe1m(ind,1,mm)-pwe1m(ind,2,mm))*zm
     2           +( eye*pwe2p(ind,1,mm)-pwe2p(ind,2,mm))*zp*c1p
     3           +(-eye*pwe2m(ind,1,mm)-pwe2m(ind,2,mm))*zm*c1m )*ws(mm)
          enddo

          zp = zexpy/dexpx
          zm = 1/dexpx/zexpy
          
          rd = targ(1,j)/d+(m0-(m0-1)*t2)/(1-t2)

          do i=1,2
          do ind=1,nd
             zpot(ind,i)=zpot(ind,i)
     1           +(pww1p(ind,i,mm)*c1m*zp+pww1m(ind,i,mm)*c1p*zm)
     2           *ws(mm)/rk1
          enddo
          enddo

          do ind=1,nd
             zpot(ind,1)=zpot(ind,1)
     1         +((c2m+rd*c1m)*(pww1p(ind,1,mm)-eye*pww1p(ind,2,mm))*zp
     1          +(c2p+rd*c1p)*(pww1m(ind,1,mm)+eye*pww1m(ind,2,mm))*zm
     2          +(-pww2p(ind,1,mm)+eye*pww2p(ind,2,mm))*zp*c1m
     3          +(-pww2m(ind,1,mm)-eye*pww2m(ind,2,mm))*zm*c1p )*ws(mm)

             zpot(ind,2)=zpot(ind,2)
     1        +(-(c2m+rd*c1m)*( eye*pww1p(ind,1,mm)+pww1p(ind,2,mm))*zp
     1          -(c2p+rd*c1p)*(-eye*pww1m(ind,1,mm)+pww1m(ind,2,mm))*zm
     2          +( eye*pww2p(ind,1,mm)+pww2p(ind,2,mm))*zp*c1m
     3          +(-eye*pww2m(ind,1,mm)+pww2m(ind,2,mm))*zm*c1p )*ws(mm)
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
      subroutine s2deastwesteval_fast(nleg,eps,
     1    nd,m0,cellpars,iper,nquad,xnodes,weights,
     1    pwe1p,pwe1m,pwe2p,pwe2m,pww1p,pww1m,pww2p,pww2m,
     2    nt,targ,pot)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 xnodes(nquad),weights(nquad)
      real *8 targ(2,nt)
      complex *16 pwe1p(nd,2,nquad),pwe1m(nd,2,nquad)
      complex *16 pwe2p(nd,2,nquad),pwe2m(nd,2,nquad)
      complex *16 pww1p(nd,2,nquad),pww1m(nd,2,nquad)
      complex *16 pww2p(nd,2,nquad),pww2m(nd,2,nquad)
      complex *16 pot(nd,2,nt)
      complex *16 e1,c1p,c1m,c2p,c2m,zpot
      complex *16 eye

      real *8, allocatable :: t(:), w(:), ts(:), lam(:), c(:), ys(:)
      real *8, allocatable :: rlam(:)
      complex *16, allocatable :: vals(:,:,:,:), coeffs(:,:,:,:)
      data eye/(0.0d0,1.0d0)/

c     for calling finufft
      integer *8, allocatable :: null
      integer *8 mpt,ncoeff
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

      allocate(t(nleg),w(nleg),lam(nleg),ts(nleg),c(nleg))
      itype = 1
      call legeexps(itype,nleg,t,u,v,w)
      call legbarywts(nleg,t,w,lam)

      do i = 1,nleg
         ts(i) = (d+abs(xi))*t(i)/2
      enddo
      
c     prep for vectorized NUFFT call
      allocate(vals(nt,2,nleg,nd),
     1     coeffs(2*nquad,2,nleg,nd),ys(nt))
      allocate(rlam(2*nquad))
      
      do i=1,nquad
         rlam(i)=xnodes(i)
         rlam(i+nquad)=-xnodes(i)
      enddo

c		       
      do j=1,nleg
        do mm = 1,nquad
          rk1 = xnodes(mm)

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

          dexpx=exp(rk1*ts(j)/d)
          
          t2 = exp(-rk1)
          rd = ts(j)/d-(m0-(m0-1)*t2)/(1-t2)
          
          do i=1,2
          do ind=1,nd
             coeffs(mm,i,j,ind) = pwe1p(ind,i,mm)*c1p*dexpx
     1           *weights(mm)/rk1
             coeffs(mm+nquad,i,j,ind) = pwe1m(ind,i,mm)*c1m*dexpx
     1           *weights(mm)/rk1
          enddo
          enddo

          do ind=1,nd
             coeffs(mm,1,j,ind)=coeffs(mm,1,j,ind)
     1           +( (c2p-rd*c1p)*(pwe1p(ind,1,mm)+eye*pwe1p(ind,2,mm))
     2             +(pwe2p(ind,1,mm)+eye*pwe2p(ind,2,mm))*c1p
     3            )*weights(mm)*dexpx
             coeffs(mm+nquad,1,j,ind)=coeffs(mm+nquad,1,j,ind)
     1           +( (c2m-rd*c1m)*(pwe1m(ind,1,mm)-eye*pwe1m(ind,2,mm))
     2             +(pwe2m(ind,1,mm)-eye*pwe2m(ind,2,mm))*c1m
     3            )*weights(mm)*dexpx

             coeffs(mm,2,j,ind)=coeffs(mm,2,j,ind)
     1          +( (c2p-rd*c1p)*( eye*pwe1p(ind,1,mm)-pwe1p(ind,2,mm))
     2            +( eye*pwe2p(ind,1,mm)-pwe2p(ind,2,mm))*c1p
     3           )*weights(mm)*dexpx

             coeffs(mm+nquad,2,j,ind)=coeffs(mm+nquad,2,j,ind)
     1           +( (c2m-rd*c1m)*(-eye*pwe1m(ind,1,mm)-pwe1m(ind,2,mm))
     2             +(-eye*pwe2m(ind,1,mm)-pwe2m(ind,2,mm))*c1m 
     3            )*weights(mm)*dexpx
          enddo

          rd = ts(j)/d+(m0-(m0-1)*t2)/(1-t2)

          do i=1,2
          do ind=1,nd
             coeffs(mm,i,j,ind) = coeffs(mm,i,j,ind) 
     1           +pww1p(ind,i,mm)*c1m/dexpx*weights(mm)/rk1
             coeffs(mm+nquad,i,j,ind) = coeffs(mm+nquad,i,j,ind) 
     1           +pww1m(ind,i,mm)*c1p/dexpx*weights(mm)/rk1
          enddo
          enddo

          do ind=1,nd
             coeffs(mm,1,j,ind)=coeffs(mm,1,j,ind)
     1           +( (c2m+rd*c1m)*(pww1p(ind,1,mm)-eye*pww1p(ind,2,mm))
     2             +(-pww2p(ind,1,mm)+eye*pww2p(ind,2,mm))*c1m
     3            )*weights(mm)/dexpx

             coeffs(mm+nquad,1,j,ind)=coeffs(mm+nquad,1,j,ind)
     1           +( (c2p+rd*c1p)*(pww1m(ind,1,mm)+eye*pww1m(ind,2,mm))
     2             +(-pww2m(ind,1,mm)-eye*pww2m(ind,2,mm))*c1p 
     3            )*weights(mm)/dexpx
             
             coeffs(mm,2,j,ind)=coeffs(mm,2,j,ind)
     1           +(-(c2m+rd*c1m)*(eye*pww1p(ind,1,mm)+pww1p(ind,2,mm))
     2             +( eye*pww2p(ind,1,mm)+pww2p(ind,2,mm))*c1m
     3            )*weights(mm)/dexpx

             coeffs(mm+nquad,2,j,ind)=coeffs(mm+nquad,2,j,ind)
     1           +(-(c2p+rd*c1p)*(-eye*pww1m(ind,1,mm)+pww1m(ind,2,mm))
     2             +(-eye*pww2m(ind,1,mm)+pww2m(ind,2,mm))*c1p
     3            )*weights(mm)/dexpx
          enddo
        enddo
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
      ncoeff = 2*nquad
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
