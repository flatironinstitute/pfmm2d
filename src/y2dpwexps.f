c
c    $Date: 2020-11-15 00:00:34 $
c    $Revision:$
c
c     modified by Travis Askham at 10:23pm on 02/09/2021 
c
c     Add NUFFT accelerated operators and restructure
c     representations for more speed (even in non-NUFFT case)
c      
c     Modified by Shidong Jiang at 8:00pm on 08/25/2021 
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
c    of the planewave expansion for 2d Yukawa kernel routines
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c
c
c     This file contains a set of subroutines for the handling 
c     of planewave expansions. It contains the following subroutines 
c     that are user-callable. Following is a brief description of these 
c     subroutines.
c
c     y2dmpformnorthsouth - form planewave operator computes
c        planewave coefficients representing north and south images.
c        charges are taken to be (short) multipole expansions at
c        each source point.
c     y2dmpformnorthsouthfast - same as y2dmpformnorthsouth but
c        uses NUFFT acceleration
c      
c     y2dnorthsouthevalp - evaluate the planewave expansions used
c        to represent north and south images (coefficients should
c        be computed using y2dmpformnorthsouth(fast)) at a set  
c        of target points, potential only
c     y2dnorthsouthevalg - evaluate the planewave expansions used
c        to represent north and south images (coefficients should
c        be computed using y2dmpformnorthsouth(fast)) at a set  
c        of target points, potential + gradient
c     y2dnorthsouthevalp - evaluate the planewave expansions used
c        to represent north and south images (coefficients should
c        be computed using y2dmpformnorthsouth(fast)) at a set  
c        of target points, potential + gradient + hessian
c
c     y2dnorthsouthevalp_fast - same as y2dnorthsouthevalp but uses
c        NUFFT acceleration
c     y2dnorthsouthevalg_fast - same as y2dnorthsouthevalg but uses
c        NUFFT acceleration
c     y2dnorthsouthevalh_fast - same as y2dnorthsouthevalh but uses
c        NUFFT acceleration
c
c     y2dmpformeastwest - planewave operator computes planewave 
c        coefficients representing esat and west images. charges are
c        taken to be (short) multipole expansions at each source
c        point.
c
c     y2deastwestevalp - evaluate the planewave expansions used
c        to represent east and est images (coefficients should
c        be computed using y2dmpformeastwest) at a set  
c        of target points, potential only
c     y2deastwestevalg - evaluate the planewave expansions used
c        to represent east and est images (coefficients should
c        be computed using y2dmpformeastwest) at a set  
c        of target points, potential + gradient
c     y2deastwestevalh - evaluate the planewave expansions used
c        to represent east and est images (coefficients should
c        be computed using y2dmpformeastwest) at a set  
c        of target points, potential + gradient + hessian
c
c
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
c
c-----------------------------------------------------------------------
c
c
c
      subroutine y2dmpformnorthsouth(nd,beta,cellpars,pwn,pws,mterms,
     1           ns,sources,nterms,mpexp)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 sources(2,ns)
      complex *16 pwn(-mterms:mterms,nd), pws(-mterms:mterms,nd)
      complex *16 mpexp(nd,-nterms:nterms,ns)
      complex *16 eye,ztmp,zj,zfac,zfacm

      complex *16, allocatable :: ztmpexp(:,:)
      data eye/(0.0d0,1.0d0)/
c
c---------------------------------------------------------------------
c     This subroutine forms coefficients induced by ns multipole
c     expansions (multiparticles) at the locations in sources
c     for all north/south interactions.
c
c
c     input parameters:
c
c     nd : number of FMMs 
c     beta - real *8, parameter of bessel function
c     mterms - integer, order of planewave expansion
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
c     nterms - integer, degree of mpole expansions
c     mpexp - complex *16(nd,-nterms:nterms,ns) source strengths
c  
c
c     output parameters:
c     
c     pwn - complex *16(-mterms:mterms,nd) planewave coefficients (north)
c     pws - complex *16(-mterms:mterms,nd) planewave coefficients (south)
c    
c---------------------------------------------------------------------
c
c

      
      pi = 4.0d0*datan(1.0d0)
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)

      allocate(ztmpexp(2,ns))
      do j = 1,ns
         ztmpexp(1,j) = exp(-eye*2*pi*sources(1,j)/d)
         ztmpexp(2,j) = exp(mterms*eye*2*pi*sources(1,j)/d)
      enddo

      ll=abs(l)
      zfac = exp(eye*2*pi*xi/d)
      zfacm = exp(-eye*2*pi*mterms*xi/d)
      
      do mm = -mterms,mterms
         do ind=1,nd
            pws(mm,ind) = 0.0d0
            pwn(mm,ind) = 0.0d0
         enddo
         alpha = 2*pi*mm/d         
         rfac = sqrt( alpha**2 + beta**2 )

         do j = 1,ns
            do l = -nterms,nterms
               isign = 1
               if (l .lt. 0) isign = -1
               ll = abs(l)
               
               dtmp = exp(rfac*sources(2,j))
              
               do ind=1,nd
               zj=mpexp(ind,l,j)
               
               pws(mm,ind) = pws(mm,ind) + zj*dtmp*ztmpexp(2,j) *
     1              (isign*eye*(rfac-isign*alpha)/beta)**ll
               pwn(mm,ind) = pwn(mm,ind) + zj/dtmp*ztmpexp(2,j) *
     1              (-isign*eye*(rfac+isign*alpha)/beta)**ll
               enddo
            enddo
            ztmpexp(2,j) = ztmpexp(2,j)*ztmpexp(1,j)
            
         enddo

         dtmp = exp(-rfac*eta)
         
         ztmp = dtmp*zfacm
         ztmp = ztmp*ztmp/(1-ztmp)/rfac/d/2
         do ind=1,nd
            pws(mm,ind) = pws(mm,ind)*ztmp
         enddo
         
         ztmp = dtmp/zfacm
         ztmp = ztmp*ztmp/(1-ztmp)/rfac/d/2
         do ind=1,nd
            pwn(mm,ind) = pwn(mm,ind)*ztmp
         enddo
      
         zfacm = zfacm*zfac
      enddo
c  
      return
      end
c
c
c
c
      subroutine y2dmpformnorthsouth_fast(nleg,eps,
     1    nd,beta,cellpars,pwn,pws,
     1    mterms,ns,sources,nterms,mpexp)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 sources(2,ns), u, v
      real *8, allocatable :: t(:), w(:), ts(:), lam(:), cc(:,:), xs(:)
      complex *16 pwn(-mterms:mterms,nd), pws(-mterms:mterms,nd)
      complex *16 mpexp(nd,-nterms:nterms,ns)
      complex *16 eye,ztmp,zj,zfac,zfacm
      complex *16, allocatable :: charges(:,:,:,:), coeffs(:,:,:,:)
      data eye/(0.0d0,1.0d0)/
      
c     for calling finufft
      integer *8, allocatable :: null
      integer *8 mpt,ncoeff,iflag,ntrans,ier8 
      
c
c---------------------------------------------------------------------
c     This subroutine forms coefficients induced by ns multipole
c     expansions (multiparticles) at the locations in sources
c     for all north/south interactions using FFT acceleration
c
c
c     input parameters:
c
c     nleg - integer, order of Legendre nodes to use for
c            anterpolation
c     nd - number of expansions
c     beta - real *8, parameter of bessel function
c     mterms - integer, order of planewave expansion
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
c     nterms - integer, degree of mpole expansions
c     mpexp - complex *16(nd,-nterms:nterms,ns) source strengths
c  
c
c     output parameters:
c     
c     pwn - complex *16(-mterms:mterms,nd) planewave coefficients (north)
c     pws - complex *16(-mterms:mterms,nd) planewave coefficients (south)
c    
c---------------------------------------------------------------------
c
c

      pi = 4.0d0*datan(1.0d0)
      
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)

      allocate(t(nleg),w(nleg),lam(nleg),ts(nleg))
      itype = 1
      call legeexps(itype,nleg,t,u,v,w)
      call legbarywts(nleg,t,w,lam)

      do i = 1,nleg
         ts(i) = eta*t(i)/2
      enddo
      
c     prep for vectorized NUFFT call

      allocate(charges(ns,-nterms:nterms,nleg,nd),cc(nleg,ns),
     1     coeffs(-mterms:mterms,-nterms:nterms,nleg,nd),xs(ns))

c     get denominators for interpolation coeffs

      do i = 1,ns
         yy = sources(2,i)
         call legbarycoefs(nleg,ts,lam,yy,cc(1,i))
      enddo
      
c     set up equivalent (anterpolated) charges

      do ind=1,nd
      do j = 1,nleg
      do l = -nterms,nterms
      do i = 1,ns
         charges(i,l,j,ind) = mpexp(ind,l,i)*cc(j,i)
      enddo
      enddo
      enddo
      enddo
      
c     make x locations suitable for fft call using periodicity

      do i = 1,ns
         xx = sources(1,i)
         if (xx .gt. d/2) xx = xx-d
         if (xx .lt. -d/2) xx = xx+d
         xs(i) = xx*2*pi/d
      enddo

      mpt = ns
      ntrans = (2*nterms+1)*nleg*nd
      iflag = -1
      ncoeff = 2*mterms+1

      call finufft1d1many(ntrans,mpt,xs,charges,iflag,eps,ncoeff,
     1     coeffs,null,ier8)

c     diagonal post multiplication/ combination
c     FUTURE: consider re-ordering or pre-computing re-used stuff

      do ind=1,nd
      do mm = -mterms,mterms
         pws(mm,ind) = 0.0d0
         pwn(mm,ind) = 0.0d0
      enddo
      enddo

      do j = 1,nleg
         do l = -nterms,nterms
            isign = 1
            if (l .lt. 0) isign = -1
            ll = abs(l)

            do mm = -mterms,mterms
               alpha = 2*pi*mm/d         
               rfac = sqrt( alpha**2 + beta**2 )
               dtmp = exp(rfac*ts(j))

               do ind=1,nd
                  zj=coeffs(mm,l,j,ind)
                  
                  pws(mm,ind) = pws(mm,ind) + zj*dtmp*
     1              (isign*eye*(rfac-isign*alpha)/beta)**ll
                  pwn(mm,ind) = pwn(mm,ind) + zj/dtmp*
     1              (-isign*eye*(rfac+isign*alpha)/beta)**ll
               enddo
            enddo
            
         enddo

      enddo

      zfac = exp(eye*2*pi*xi/d)
      zfacm = exp(-eye*2*pi*mterms*xi/d)

      do mm = -mterms,mterms
         alpha = 2*pi*mm/d         
         rfac = sqrt( alpha**2 + beta**2 )
         
         dtmp = exp(-rfac*eta)
         
         ztmp = dtmp*zfacm
         ztmp = ztmp*ztmp/(1-ztmp)/rfac/d/2
         do ind=1,nd
            pws(mm,ind) = pws(mm,ind)*ztmp
         enddo

         ztmp = dtmp/zfacm
         ztmp = ztmp*ztmp/(1-ztmp)/rfac/d/2
         do ind=1,nd
            pwn(mm,ind) = pwn(mm,ind)*ztmp
         enddo
         
         zfacm = zfacm*zfac
      enddo
c  
      return
      end
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     evaluation routines p, g (p+g), h (p+g+h)
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc      
      subroutine y2dnorthsouthevalp(nd,beta,cellpars,pwn,pws,mterms,
     1    nt,targ,pot)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 targ(2,nt)
      complex *16 pwn(-mterms:mterms,nd),pws(-mterms:mterms,nd)
      complex *16 pot(nd,nt)
      complex *16 eye,zpot,zx,zy,zxx,zxy,zyy,ztmp,zfac,zfacm
      data eye/(0.0d0,1.0d0)/
c
c
c----------------------------------------------------------------
c     This subroutine evaluates planewave expansions at 
c     nt targets for all north/south interactions.
c
c
c     input parameters:
c     nd - number of expansions
c     beta - real *8, parameter of bessel function
c     mterms - integer, order of planewave expansion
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
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c     pwn - complex *16(-mterms:mterms,nd) planewave coefficients (north)
c     pws - complex *16(-mterms:mterms,nd) planewave coefficients (south)
c  
c
c     output parameters:
c     
c     pot - complex *16(nd,nt), potential evaluated at nt targets
c     grad - complex *16(nd,2,nt), gradients evaluated at nt targets
c     hess - complex *16(nd,3,nt), hessians evaluated at nt targets
c
c-----------------------------------------------------------------
c
      pi = 4.0d0*datan(1.0d0)

      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)

      do i=1,nt
      do ind=1,nd
        zpot = 0.0d0

        zfac = exp(eye*2*pi*targ(1,i)/d)
        zfacm = exp(-mterms*eye*2*pi*targ(1,i)/d)

        do mm = -mterms,mterms
          alpha = 2*pi*mm/d
          rfac = sqrt(alpha**2 + beta**2)

          dtmp = exp(-rfac*targ(2,i))
          zpot = zpot + zfacm*(pwn(mm,ind)/dtmp+pws(mm,ind)*dtmp)

          zfacm = zfacm*zfac
        enddo 

        pot(ind,i) = pot(ind,i)+zpot
      enddo
      enddo
c
      return
      end
c
c
c
      subroutine y2dnorthsouthevalg(nd,beta,cellpars,pwn,pws,mterms,
     1    nt,targ,pot,grad)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 targ(2,nt)
      complex *16 pwn(-mterms:mterms,nd),pws(-mterms:mterms,nd)
      complex *16 pot(nd,nt),grad(nd,2,nt)
      complex *16 eye,zpot,zx,zy,zxx,zxy,zyy,ztmp,zfac,zfacm
      data eye/(0.0d0,1.0d0)/
c
c
c----------------------------------------------------------------
c     This subroutine evaluates planewave expansions at 
c     nt targets for all north/south interactions.
c
c
c     input parameters:
c     nd - number of expansions
c     beta - real *8, parameter of bessel function
c     mterms - integer, order of planewave expansion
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
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c     pwn - complex *16(-mterms:mterms,nd) planewave coefficients (north)
c     pws - complex *16(-mterms:mterms,nd) planewave coefficients (south)
c  
c
c     output parameters:
c     
c     pot - complex *16(nd,nt), potential evaluated at nt targets
c     grad - complex *16(nd,2,nt), gradients evaluated at nt targets
c-----------------------------------------------------------------
c
      pi = 4.0d0*datan(1.0d0)

      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)

      do i=1,nt
      do ind=1,nd
        zpot = 0.0d0
         
        zx = 0.0d0
        zy = 0.0d0

        zfac = exp(eye*2*pi*targ(1,i)/d)
        zfacm = exp(-mterms*eye*2*pi*targ(1,i)/d)

        do mm = -mterms,mterms
          alpha = 2*pi*mm/d
          rfac = sqrt(alpha**2 + beta**2)

          dtmp = exp(-rfac*targ(2,i))


          ztmp = zfacm*dtmp*pws(mm,ind)
          
          zpot = zpot + ztmp
         
          zx = zx + eye*alpha*ztmp
          zy = zy - rfac*ztmp

          ztmp = zfacm/dtmp*pwn(mm,ind)
          
          zpot = zpot + ztmp
         
          zx = zx + eye*alpha*ztmp
          zy = zy + rfac*ztmp
c	 	
          zfacm = zfacm*zfac
        enddo 

        pot(ind,i) = pot(ind,i)+zpot

        grad(ind,1,i) = grad(ind,1,i)+zx
        grad(ind,2,i) = grad(ind,2,i)+zy
      enddo
      enddo
c
      return
      end
c
c
c
      subroutine y2dnorthsouthevalh(nd,beta,cellpars,pwn,pws,mterms,
     1    nt,targ,pot,grad,hess)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 targ(2,nt)
      complex *16 pwn(-mterms:mterms,nd),pws(-mterms:mterms,nd)
      complex *16 pot(nd,nt),grad(nd,2,nt),hess(nd,3,nt)
      complex *16 eye,zpot,zx,zy,zxx,zxy,zyy,ztmp,zfac,zfacm
      data eye/(0.0d0,1.0d0)/
c
c
c----------------------------------------------------------------
c     This subroutine evaluates planewave expansions at 
c     nt targets for all north/south interactions.
c
c
c     input parameters:
c     nd - number of expansions
c     beta - real *8, parameter of bessel function
c     mterms - integer, order of planewave expansion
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
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c     pwn - complex *16(-mterms:mterms,nd) planewave coefficients (north)
c     pws - complex *16(-mterms:mterms,nd) planewave coefficients (south)
c  
c
c     output parameters:
c     
c     pot - complex *16(nd,nt), potential evaluated at nt targets
c     grad - complex *16(nd,2,nt), gradients evaluated at nt targets
c     hess - complex *16(nd,3,nt), hessians evaluated at nt targets
c
c
      pi = 4.0d0*datan(1.0d0)

      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)

      do i=1,nt
      do ind=1,nd
        zpot = 0.0d0
         
        zx = 0.0d0
        zy = 0.0d0

        zxx = 0.0d0
        zxy = 0.0d0
        zyy = 0.0d0

        zfac = exp(eye*2*pi*targ(1,i)/d)
        zfacm = exp(-mterms*eye*2*pi*targ(1,i)/d)

        do mm = -mterms,mterms
          alpha = 2*pi*mm/d
          rfac = sqrt(alpha**2 + beta**2)

          dtmp = exp(-rfac*targ(2,i))


          ztmp = zfacm*dtmp*pws(mm,ind)
          
          zpot = zpot + ztmp
         
          zx = zx + eye*alpha*ztmp
          zy = zy - rfac*ztmp
c	 	
          zxx = zxx - alpha**2*ztmp
          zxy = zxy - rfac*eye*alpha*ztmp
          zyy = zyy + rfac**2*ztmp

          ztmp = zfacm/dtmp*pwn(mm,ind)
          
          zpot = zpot + ztmp
         
          zx = zx + eye*alpha*ztmp
          zy = zy + rfac*ztmp
c	 	
          zxx = zxx - alpha**2*ztmp
          zxy = zxy + rfac*eye*alpha*ztmp
          zyy = zyy + rfac**2*ztmp

          zfacm = zfacm*zfac
          
        enddo 

        pot(ind,i) = pot(ind,i)+zpot

        grad(ind,1,i) = grad(ind,1,i)+zx
        grad(ind,2,i) = grad(ind,2,i)+zy

        hess(ind,1,i) = hess(ind,1,i)+zxx
        hess(ind,2,i) = hess(ind,2,i)+zxy
        hess(ind,3,i) = hess(ind,3,i)+zyy
      enddo
      enddo
c
      return
      end
c
c
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     fast evaluation routines p, g (p+g), h (p+g+h)
c     use NUFFTs
c     
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc      
      subroutine y2dnorthsouthevalp_fast(nleg,eps,
     1    nd,beta,cellpars,pwn,pws,
     1    mterms,nt,targ,pot)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 targ(2,nt)
      real *8, allocatable :: t(:), w(:), ts(:), lam(:), c(:), xs(:)
      complex *16, allocatable :: vals(:,:,:), coeffs(:,:,:)
      complex *16 pwn(-mterms:mterms,nd),pws(-mterms:mterms,nd)
      complex *16 pot(nd,nt)
      complex *16 eye,zpot,zx,zy,zxx,zxy,zyy,ztmp,zfac,zfacm
      data eye/(0.0d0,1.0d0)/
c     for calling finufft
      integer *8, allocatable :: null
      integer *8 mpt,ncoeff,iflag,ntrans,ier8 
c
c
c----------------------------------------------------------------
c     This subroutine evaluates planewave expansions at 
c     nt targets for all north/south interactions.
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
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c     mterms - integer, order of planewave expansion
c     pwn - complex *16(-mterms:mterms,nd) planewave coefficients (north)
c     pws - complex *16(-mterms:mterms,nd) planewave coefficients (south)
c
c     output parameters:
c     
c     pot - complex *16(nd,nt), potential evaluated at nt targets
c     grad - complex *16(nd,2,nt), gradients evaluated at nt targets
c     hess - complex *16(nd,3,nt), hessians evaluated at nt targets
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
      allocate(vals(nt,nleg,nd),
     1     coeffs(-mterms:mterms,nleg,nd),xs(nt))

c     set up coefficients for each interpolation point
c     FUTURE: transpose this and transpose back

      do ii=1,nd
      do j = 1,nleg
         do mm = -mterms,mterms
          alpha = 2*pi*mm/d
          rfac = sqrt(alpha**2 + beta**2)
          dtmp = exp(-rfac*ts(j))
          coeffs(mm,j,ii) = pwn(mm,ii)/dtmp+pws(mm,ii)*dtmp
         enddo
      enddo
      enddo

c     make x locations suitable for fft call using periodicity

      do i = 1,nt
         xx = targ(1,i)
         if (xx .gt. d/2) xx = xx-d
         if (xx .lt. -d/2) xx = xx+d
         xs(i) = xx*2*pi/d
      enddo

      ntrans = nleg*nd
      mpt = nt
      iflag = 1
      ncoeff = 2*mterms+1
      
      call finufft1d2many(ntrans,mpt,xs,vals,iflag,eps,ncoeff,
     1     coeffs,null,ier8)


c     interpolate

      do i = 1,nt
         yy = targ(2,i)
         call legbarycoefs(nleg,ts,lam,yy,c)

         do ii=1,nd
            zpot = 0
            do j = 1,nleg
               zpot = zpot + c(j)*vals(i,j,ii)
            enddo
            pot(ii,i) = pot(ii,i)+zpot
         enddo
      enddo
c
      return
      end
c
c
c
c      
      subroutine y2dnorthsouthevalg_fast(nleg,eps,
     1    nd,beta,cellpars,pwn,pws,
     1    mterms,nt,targ,pot,grad)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 targ(2,nt)
      real *8, allocatable :: t(:), w(:), ts(:), lam(:), c(:), xs(:)
      complex *16, allocatable :: vals(:,:,:,:), coeffs(:,:,:,:)
      complex *16 pwn(-mterms:mterms,nd),pws(-mterms:mterms,nd)
      complex *16 pot(nd,nt),grad(nd,2,nt)
      complex *16 eye,zpot,zx,zy,zxx,zxy,zyy,ztmp,zfac,zfacm
      data eye/(0.0d0,1.0d0)/
c     for calling finufft
      integer *8, allocatable :: null
      integer *8 mpt,ncoeff,iflag,ntrans,ier8 
c
c
c----------------------------------------------------------------
c     This subroutine evaluates planewave expansions at 
c     nt targets for all north/south interactions.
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
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c     mterms - integer, order of planewave expansion
c     pwn - complex *16(-mterms:mterms,nd) planewave coefficients (north)
c     pws - complex *16(-mterms:mterms,nd) planewave coefficients (south)
c
c     output parameters:
c     
c     pot - complex *16(nd,nt), potential evaluated at nt targets
c     grad - complex *16(nd,2,nt), gradients evaluated at nt targets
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

      nfunper = 0
      nfunper = nfunper+1
      nfunper = nfunper+2

      allocate(vals(nt,nfunper,nleg,nd),
     1     coeffs(-mterms:mterms,nfunper,nleg,nd),xs(nt))

c     set up coefficients for each interpolation point
c     FUTURE: transpose this and transpose back

      do ii=1,nd
      do j = 1,nleg
         do mm = -mterms,mterms
          alpha = 2*pi*mm/d
          rfac = sqrt(alpha**2 + beta**2)

          dtmp = exp(-rfac*ts(j))

          zpot = 0
          zx = 0
          zy = 0

          ztmp = pws(mm,ii)*dtmp
          
          zpot = zpot + ztmp
         
          zx = zx + eye*alpha*ztmp
          zy = zy - rfac*ztmp
c	 	
          ztmp = pwn(mm,ii)/dtmp
          
          zpot = zpot + ztmp
         
          zx = zx + eye*alpha*ztmp
          zy = zy + rfac*ztmp
c	 	
          ind = 0

          ind = ind+1
          coeffs(mm,ind,j,ii) = zpot

          ind = ind+1
          coeffs(mm,ind,j,ii) = zx
          ind = ind+1
          coeffs(mm,ind,j,ii) = zy
         enddo
      enddo
      enddo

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

         do ii=1,nd
            zpot = 0
            do j = 1,nleg
               zpot = zpot + c(j)*vals(i,1,j,ii)
            enddo
            pot(ii,i) = pot(ii,i)+zpot

            zx = 0
            zy = 0
            do j = 1,nleg
               zx = zx + c(j)*vals(i,2,j,ii)
               zy = zy + c(j)*vals(i,3,j,ii)
            enddo

            grad(ii,1,i) = grad(ii,1,i)+zx
            grad(ii,2,i) = grad(ii,2,i)+zy
         enddo
      enddo
c
      return
      end
c
c
c
c      
      subroutine y2dnorthsouthevalh_fast(nleg,eps,
     1    nd,beta,cellpars,pwn,pws,
     1    mterms,nt,targ,pot,grad,hess)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 targ(2,nt)
      real *8, allocatable :: t(:), w(:), ts(:), lam(:), c(:), xs(:)
      complex *16, allocatable :: vals(:,:,:,:), coeffs(:,:,:,:)
      complex *16 pwn(-mterms:mterms,nd),pws(-mterms:mterms,nd)
      complex *16 pot(nd,nt),grad(nd,2,nt),hess(nd,3,nt)
      complex *16 eye,zpot,zx,zy,zxx,zxy,zyy,ztmp,zfac,zfacm
      data eye/(0.0d0,1.0d0)/
c     for calling finufft
      integer *8, allocatable :: null
      integer *8 mpt,ncoeff,iflag,ntrans,ier8 
c
c
c----------------------------------------------------------------
c     This subroutine evaluates planewave expansions at 
c     nt targets for all north/south interactions.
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
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c     mterms - integer, order of planewave expansion
c     pwn - complex *16(-mterms:mterms,nd) planewave coefficients (north)
c     pws - complex *16(-mterms:mterms,nd) planewave coefficients (south)
c
c     output parameters:
c     
c     pot - complex *16(nd,nt), potential evaluated at nt targets
c     grad - complex *16(nd,2,nt), gradients evaluated at nt targets
c     hess - complex *16(nd,3,nt), hessians evaluated at nt targets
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

      nfunper = 0
      nfunper = nfunper+1
      nfunper = nfunper+2
      nfunper = nfunper+3

      if (nfunper .eq. 0) return

      allocate(vals(nt,nfunper,nleg,nd),
     1     coeffs(-mterms:mterms,nfunper,nleg,nd),xs(nt))

c     set up coefficients for each interpolation point
c     FUTURE: transpose this and transpose back

      do ii=1,nd
      do j = 1,nleg
         do mm = -mterms,mterms
          alpha = 2*pi*mm/d
          rfac = sqrt(alpha**2 + beta**2)

          dtmp = exp(-rfac*ts(j))

          zpot = 0
          zx = 0
          zy = 0
          zxx = 0
          zxy = 0
          zyy = 0

          ztmp = dtmp*pws(mm,ii)
          
          zpot = zpot + ztmp
         
          zx = zx + eye*alpha*ztmp
          zy = zy - rfac*ztmp
c	 	
          zxx = zxx - alpha**2*ztmp
          zxy = zxy - rfac*eye*alpha*ztmp
          zyy = zyy + rfac**2*ztmp

          ztmp = pwn(mm,ii)/dtmp
          
          zpot = zpot + ztmp
         
          zx = zx + eye*alpha*ztmp
          zy = zy + rfac*ztmp
c	 	
          zxx = zxx - alpha**2*ztmp
          zxy = zxy + rfac*eye*alpha*ztmp
          zyy = zyy + rfac**2*ztmp

          ind = 0
          ind = ind+1
          coeffs(mm,ind,j,ii) = zpot

          ind = ind+1
          coeffs(mm,ind,j,ii) = zx
          ind = ind+1
          coeffs(mm,ind,j,ii) = zy

          ind = ind+1
          coeffs(mm,ind,j,ii) = zxx
          ind = ind+1
          coeffs(mm,ind,j,ii) = zxy
          ind = ind+1
          coeffs(mm,ind,j,ii) = zyy
         enddo
      enddo
      enddo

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

         do ii=1,nd
            zpot = 0
            do j = 1,nleg
               zpot = zpot + c(j)*vals(i,1,j,ii)
            enddo
            pot(ii,i) = pot(ii,i)+zpot

            zx = 0
            zy = 0
            do j = 1,nleg
               zx = zx + c(j)*vals(i,2,j,ii)
               zy = zy + c(j)*vals(i,3,j,ii)
            enddo

            grad(ii,1,i) = grad(ii,1,i)+zx
            grad(ii,2,i) = grad(ii,2,i)+zy

            zxx = 0
            zxy = 0
            zyy = 0
            do j = 1,nleg
               zxx = zxx + c(j)*vals(i,4,j,ii)
               zxy = zxy + c(j)*vals(i,5,j,ii)
               zyy = zyy + c(j)*vals(i,6,j,ii)               
            enddo

            hess(ii,1,i) = hess(ii,1,i)+zxx
            hess(ii,2,i) = hess(ii,2,i)+zxy
            hess(ii,3,i) = hess(ii,3,i)+zyy
         enddo
      enddo
c
      return
      end
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     form east-west
c      
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      subroutine y2dmpformeastwest(nd,beta,m0,cellpars,iper,
     1    nlam,rlambdas,pwwp,pwwm,pwep,pwem,
     2    ns,sources,nterms,mpole)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      complex *16 pwwp1,pwwm1,pwep1,pwem1
      complex *16 pwwp(nlam,nd),pwwm(nlam,nd)
      complex *16 pwep(nlam,nd),pwem(nlam,nd)
      real *8 sources(2,ns), rlambdas(nlam)
      real *8, allocatable :: dfacpm(:,:)
      complex *16 eye,mpole(nd,-nterms:nterms,ns), one
      complex *16 yp,ym,e1,e2,dd,zp,zm,zj,zwp,zwm
      data eye/(0.0d0,1.0d0)/
c
c------------------------------------------------------------
c
c     This subroutine forms coefficients induced by ns multipole
c     expansions (multiparticles) at the locations in sources
c     for all east/west interactions.
c
c     input parameters:
c     nd - number of expansions
c     beta - real *8, parameter of bessel function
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
c     nlam - number of quadrature nodes
c     rlambdas - all quadrature nodes
c     ns - integer, number of sources
c     sources - real*8(2,ns) source locations
c     nterms - integer, order of mpole expansions at sources
c     mpole - complex *16 (nd,-nterms:nterms,ns), multipole coefficients
c  
c
c     output parameters:
c     
c     pwep - complex *16 positive planewave coefficients term
c                for east images
c     pwem - complex *16 negative planewave coefficients term
c                for east images
c     pwwp - complex *16 positive planewave coefficients term
c                for west images
c     pwwm - complex *16 negative planewave coefficients term
c                for west images
c
c
c---------------------------------------------------------------
c
      pi = 4.0d0*datan(1.0d0)
      one = 1
      
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)

      allocate(dfacpm(4,-nterms:nterms))

      do i = 1,nlam
         rlambda = rlambdas(i)

         do ind=1,nd
            pwwp(i,ind) = 0
            pwwm(i,ind) = 0
            pwep(i,ind) = 0
            pwem(i,ind) = 0
         enddo
c     
         rfac = sqrt( rlambda**2 + beta**2 )
         
         if (iper.eq.1) then
            zp=1
            zm=1
            zwp=1
            zwm=1
         else
            e1 = exp(eye*rlambda*eta/d)
            e2 = conjg(e1)
         
            tm = exp(-rfac*xi/d)
            tp = 1.0d0/tm

            zp = 1+tp*e1+tm*e2
            zm = conjg(zp)

            zwp = 1+tm*e1+tp*e2
            zwm = conjg(zwp)
         endif

         do l = -nterms,nterms
            ll=abs(l)
            dd = exp(-m0*rfac)/(1.0d0-exp(-rfac))/(2*beta**ll*rfac)
            d1 = (rfac+rlambda)**ll
            d2 = (rfac-rlambda)**ll            
            dfacpm(1,l) = dd*d2*(-1)**ll/(2*pi)
            dfacpm(2,l) = dd*d1*(-1)**ll/(2*pi)
            dfacpm(3,l) = dd*d1/(2*pi)
            dfacpm(4,l) = dd*d2/(2*pi)
         enddo
         
         do j = 1,ns
            t0 = exp(-rfac*sources(1,j)/d)
            t0w = 1.0d0/t0

            yp = exp(-eye*rlambda*sources(2,j)/d)
            ym = conjg(yp)

            do l = -nterms,nterms
            do ind=1,nd
               zj=mpole(ind,l,j)

               if (l .ge. 0) then
                  pwep(i,ind) = pwep(i,ind) + zj*t0*yp*zp*dfacpm(1,l)
                  pwem(i,ind) = pwem(i,ind) + zj*t0*ym*zm*dfacpm(2,l)
                  pwwp(i,ind) = pwwp(i,ind) + zj*t0w*yp*zwp*dfacpm(3,l)
                  pwwm(i,ind) = pwwm(i,ind) + zj*t0w*ym*zwm*dfacpm(4,l)
               else
                  pwep(i,ind) = pwep(i,ind) + zj*t0*yp*zp*dfacpm(2,l)
                  pwem(i,ind) = pwem(i,ind) + zj*t0*ym*zm*dfacpm(1,l)
                  pwwp(i,ind) = pwwp(i,ind) + zj*t0w*yp*zwp*dfacpm(4,l)
                  pwwm(i,ind) = pwwm(i,ind) + zj*t0w*ym*zwm*dfacpm(3,l)
               endif
            enddo
            enddo
         enddo
      enddo
c     
c     
      return
      end
c
c
c
c
      subroutine y2dmpformeastwest_fast(nleg,eps,
     1    nd,beta,m0,cellpars,iper,
     1    nlam,rlambdas,pwwp,pwwm,pwep,pwem,
     2    ns,sources,nterms,mpole)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      complex *16 pwwp1,pwwm1,pwep1,pwem1
      complex *16 pwwp(nlam,nd),pwwm(nlam,nd)
      complex *16 pwep(nlam,nd),pwem(nlam,nd)
      real *8 sources(2,ns), rlambdas(nlam)
      real *8, allocatable :: dfacpm(:,:)
      real *8, allocatable :: t(:), w(:), ts(:), lam(:), cc(:,:), ys(:)
      real *8, allocatable :: sk(:)
      complex *16 eye,mpole(nd,-nterms:nterms,ns), one
      complex *16 yp,ym,e1,e2,dd,zp,zm,zj,zwp,zwm,zjp,zjm
      data eye/(0.0d0,1.0d0)/
      complex *16, allocatable :: charges(:,:,:,:), coeffs(:,:,:,:)

c     for calling finufft
      integer *8, allocatable :: null
      integer *8 mpt,ncoeff     
      
c
c------------------------------------------------------------
c
c     This subroutine forms coefficients induced by ns multipole
c     expansions (multiparticles) at the locations in sources
c     for all east/west interactions.
c
c     This subroutine uses anterpolation in the x direction and apply type 3 
c     nufft1d to calculate the plane-wave expansion coefficients. 
c     It should be used when nlam is large
c      
c     input parameters:
c     nleg : number of Legendre interpolation nodes along the x-direction
c     nd - number of expansions
c     beta - real *8, parameter of bessel function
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
c     nlam - number of quadrature nodes
c     rlambdas - all quadrature nodes
c     ns - integer, number of sources
c     sources - real*8(2,ns) source locations
c     nterms - integer, order of mpole expansions at sources
c     mpole - complex *16 (nd,-nterms:nterms,ns), multipole coefficients
c  
c
c     output parameters:
c     
c     pwep - complex *16 positive planewave coefficients term
c                for east images
c     pwem - complex *16 negative planewave coefficients term
c                for east images
c     pwwp - complex *16 positive planewave coefficients term
c                for west images
c     pwwm - complex *16 negative planewave coefficients term
c                for west images
c
c
c---------------------------------------------------------------
c
      pi = 4.0d0*datan(1.0d0)
      one = 1
      
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)

      allocate(t(nleg),w(nleg),lam(nleg),ts(nleg))
      itype = 1
      call legeexps(itype,nleg,t,u,v,w)
      call legbarywts(nleg,t,w,lam)

      do i = 1,nleg
         ts(i) = (d+abs(xi))*t(i)/2
      enddo
      
c     prep for vectorized NUFFT call

      allocate(charges(ns,-nterms:nterms,nleg,nd),cc(nleg,ns))
      allocate(coeffs(2*nlam,-nterms:nterms,nleg,nd),ys(ns))
      allocate(sk(2*nlam))
      
c     compute interpolation coeffs

      do i = 1,ns
         xx = sources(1,i)
         call legbarycoefs(nleg,ts,lam,xx,cc(1,i))
      enddo
      
c     set up equivalent (anterpolated) charges

      do ind=1,nd
      do j = 1,nleg
      do l = -nterms,nterms
      do i = 1,ns
         charges(i,l,j,ind) = mpole(ind,l,i) * cc(j,i)
      enddo
      enddo
      enddo
      enddo
      
c     make y locations suitable for nufft calls 

      do i = 1,ns
         yy = sources(2,i)
         ys(i) = yy/d
      enddo

      do i=1,nlam
         sk(i)=rlambdas(i)
         sk(i+nlam)=-rlambdas(i)
      enddo
      
      mpt = ns
      ntrans = (2*nterms+1)*nleg*nd
      iflag = -1
      ncoeff = 2*nlam

cccc      call cpu_time(t1)
      call finufft1d3many(ntrans,mpt,ys,charges,iflag,eps,ncoeff,
     1     sk,coeffs,null,ier8)
      
      allocate(dfacpm(4,-nterms:nterms))

      do i = 1,nlam
         rlambda = rlambdas(i)

         do ind=1,nd
            pwwp(i,ind) = 0
            pwwm(i,ind) = 0
            pwep(i,ind) = 0
            pwem(i,ind) = 0
         enddo
c     
         rfac = sqrt( rlambda**2 + beta**2 )
         
         if (iper.eq.1) then
            zp=1
            zm=1
            zwp=1
            zwm=1
         else
            e1 = exp(eye*rlambda*eta/d)
            e2 = conjg(e1)
         
            tm = exp(-rfac*xi/d)
            tp = 1.0d0/tm

            zp = 1+tp*e1+tm*e2
            zm = conjg(zp)

            zwp = 1+tm*e1+tp*e2
            zwm = conjg(zwp)
         endif

         do l = -nterms,nterms
            ll=abs(l)
            dd = exp(-m0*rfac)/(1.0d0-exp(-rfac))/(2*beta**ll*rfac)
            d1 = (rfac+rlambda)**ll
            d2 = (rfac-rlambda)**ll            
            dfacpm(1,l) = dd*d2*(-1)**ll/(2*pi)
            dfacpm(2,l) = dd*d1*(-1)**ll/(2*pi)
            dfacpm(3,l) = dd*d1/(2*pi)
            dfacpm(4,l) = dd*d2/(2*pi)
         enddo
         
         do j = 1,nleg
            t0 = exp(-rfac*ts(j)/d)
            t0w = 1.0d0/t0

            do l = -nterms,nterms
            do ind=1,nd
               zjp=coeffs(i,l,j,ind)
               zjm=coeffs(i+nlam,l,j,ind)
               
               if (l .ge. 0) then
                  pwep(i,ind) = pwep(i,ind) + zjp*t0*zp*dfacpm(1,l)
                  pwem(i,ind) = pwem(i,ind) + zjm*t0*zm*dfacpm(2,l)
                  pwwp(i,ind) = pwwp(i,ind) + zjp*t0w*zwp*dfacpm(3,l)
                  pwwm(i,ind) = pwwm(i,ind) + zjm*t0w*zwm*dfacpm(4,l)
               else
                  pwep(i,ind) = pwep(i,ind) + zjp*t0*zp*dfacpm(2,l)
                  pwem(i,ind) = pwem(i,ind) + zjm*t0*zm*dfacpm(1,l)
                  pwwp(i,ind) = pwwp(i,ind) + zjp*t0w*zwp*dfacpm(4,l)
                  pwwm(i,ind) = pwwm(i,ind) + zjm*t0w*zwm*dfacpm(3,l)
               endif
            enddo
            enddo
         enddo
      enddo
c     
c     
      return
      end
c
c
c
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     east-west eval
c      
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      subroutine y2deastwestevalp(nd,beta,cellpars,
     1    pwwp,pwwm,pwep,pwem,
     1    nquad,xnodes,weights,nt,targ,pot)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      complex *16 pwep(nquad,nd),pwem(nquad,nd)
      complex *16 pwwp(nquad,nd),pwwm(nquad,nd)
      real *8 xnodes(nquad),weights(nquad)
      real *8 targ(2,nt)
      complex *16 pot(nd,nt)
      complex *16 zpot,zp,zm,zx,zy,zxx,zxy,zyy,zexpy
      complex *16 z1w,z2w,z1e,z2e
      complex *16 eye
      data eye/(0.0d0,1.0d0)/
c
c--------------------------------------------------------------------
c     This subroutine evaluates planewave expansions at 
c     nt targets for all east/west interactions.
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
c     pwep - complex *16 positive planewave coefficients term
c                for east images
c     pwem - complex *16 negative planewave coefficients term
c                for east images
c     pwwp - complex *16 positive planewave coefficients term
c                for west images
c     pwwm - complex *16 negative planewave coefficients term
c                for west images
c     nquad - integer, number of quadrature nodes
c     xnodes - real*8(nquad), set of precomputed quadrature nodes
c     weights - real*8(nquad), set of precomputed quadrature weights
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c
c     output parameters:
c     
c     pot - complex *16(nd,nt), potential evaluated at nt targets
c     grad - complex *16(nd,2,nt), gradients evaluated at nt targets
c     hess - complex *16(nd,3,nt), hessians evaluated at nt targets
c----------------------------------------------------------------------
c
      pi = 4*datan(1.0d0)

      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)

      tbeta=beta/d
      
      do i=1,nt
      do ind=1,nd
        zpot = 0.0d0
      
        zx = 0.0d0
        zy = 0.0d0

        zxx = 0.0d0
        zxy = 0.0d0
        zyy = 0.0d0
c	  
        do mm = 1,nquad
          rlambda = xnodes(mm)/d
          rfac = sqrt(rlambda**2 + tbeta**2)

          dexpx = exp(rfac*targ(1,i))
          zexpy = exp(eye*rlambda*targ(2,i))

          zpot = zpot
     1        +( (pwep(mm,ind)*dexpx+pwwp(mm,ind)/dexpx)*zexpy
     2          +(pwem(mm,ind)*dexpx+pwwm(mm,ind)/dexpx)/zexpy )
     3        *weights(mm)
        enddo    
c
        pot(ind,i) = pot(ind,i)+zpot
      enddo
      enddo
      
      return
      end
c
c
c
c
      subroutine y2deastwestevalg(nd,beta,cellpars,pwwp,pwwm,pwep,pwem,
     1     nquad,xnodes,weights,nt,targ,pot,grad)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      complex *16 pwep(nquad,nd),pwem(nquad,nd)
      complex *16 pwwp(nquad,nd),pwwm(nquad,nd)
      real *8 xnodes(nquad),weights(nquad)
      real *8 targ(2,nt)
      complex *16 pot(nd,nt),grad(nd,2,nt)
      complex *16 zpot,zp,zm,zx,zy,zxx,zxy,zyy,zexpy
      complex *16 z1w,z2w,z1e,z2e
      complex *16 eye
      data eye/(0.0d0,1.0d0)/
c
c--------------------------------------------------------------------
c     This subroutine evaluates planewave expansions at 
c     nt targets for all east/west interactions.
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
c     pwep - complex *16 positive planewave coefficients term
c                for east images
c     pwem - complex *16 negative planewave coefficients term
c                for east images
c     pwwp - complex *16 positive planewave coefficients term
c                for west images
c     pwwm - complex *16 negative planewave coefficients term
c                for west images
c     nquad - integer, number of quadrature nodes
c     xnodes - real*8(nquad), set of precomputed quadrature nodes
c     weights - real*8(nquad), set of precomputed quadrature weights
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c
c     output parameters:
c     
c     pot - complex *16(nd,nt), potential evaluated at nt targets
c     grad - complex *16(nd,2,nt), gradients evaluated at nt targets
c----------------------------------------------------------------------
c
      pi = 4*datan(1.0d0)

      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)

      tbeta=beta/d
      
      do i=1,nt
      do ind=1,nd
        zpot = 0.0d0
      
        zx = 0.0d0
        zy = 0.0d0

        zxx = 0.0d0
        zxy = 0.0d0
        zyy = 0.0d0
c	  
        do mm = 1,nquad
          rlambda = xnodes(mm)/d
          rfac = sqrt(rlambda**2 + tbeta**2)

          dexpx = exp(rfac*targ(1,i))
          zexpy = exp(eye*rlambda*targ(2,i))

          zp = pwep(mm,ind)*dexpx*zexpy
          zm = pwem(mm,ind)*dexpx/zexpy

          z1e = (zp+zm)*weights(mm)
          z2e = (zp-zm)*weights(mm)
          
          zp = pwwp(mm,ind)/dexpx*zexpy
          zm = pwwm(mm,ind)/dexpx/zexpy

          z1w = (zp+zm)*weights(mm)
          z2w = (zp-zm)*weights(mm)

          zpot = zpot + z1e +z1w

          zx = zx + (z1e-z1w)*rfac
          zy = zy + (z2e+z2w)*eye*rlambda
        enddo    
c
        pot(ind,i) = pot(ind,i)+zpot
        
        grad(ind,1,i) = grad(ind,1,i)+zx
        grad(ind,2,i) = grad(ind,2,i)+zy
      enddo
      enddo
      
      return
      end
c
c
c
c
      subroutine y2deastwestevalh(nd,beta,cellpars,pwwp,pwwm,pwep,pwem,
     1     nquad,xnodes,weights,nt,targ,pot,grad,hess)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      complex *16 pwep(nquad,nd),pwem(nquad,nd)
      complex *16 pwwp(nquad,nd),pwwm(nquad,nd)
      real *8 xnodes(nquad),weights(nquad)
      real *8 targ(2,nt)
      complex *16 pot(nd,nt),grad(nd,2,nt),hess(nd,3,nt)
      complex *16 zpot,zp,zm,zx,zy,zxx,zxy,zyy,zexpy
      complex *16 z1w,z2w,z1e,z2e
      complex *16 eye
      data eye/(0.0d0,1.0d0)/
c
c--------------------------------------------------------------------
c     This subroutine evaluates planewave expansions at 
c     nt targets for all east/west interactions.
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
c     pwep - complex *16 positive planewave coefficients term
c                for east images
c     pwem - complex *16 negative planewave coefficients term
c                for east images
c     pwwp - complex *16 positive planewave coefficients term
c                for west images
c     pwwm - complex *16 negative planewave coefficients term
c                for west images
c     nquad - integer, number of quadrature nodes
c     xnodes - real*8(nquad), set of precomputed quadrature nodes
c     weights - real*8(nquad), set of precomputed quadrature weights
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c
c     output parameters:
c     
c     pot - complex *16(nd,nt), potential evaluated at nt targets
c     grad - complex *16(nd,2,nt), gradients evaluated at nt targets
c     hess - complex *16(nd,3,nt), hessians evaluated at nt targets
c----------------------------------------------------------------------
c
      pi = 4*datan(1.0d0)

      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)

      tbeta=beta/d
      
      do i=1,nt
      do ind=1,nd
        zpot = 0.0d0
      
        zx = 0.0d0
        zy = 0.0d0

        zxx = 0.0d0
        zxy = 0.0d0
        zyy = 0.0d0
c	  
        do mm = 1,nquad
          rlambda = xnodes(mm)/d
          rfac = sqrt(rlambda**2 + tbeta**2)

          dexpx = exp(rfac*targ(1,i))
          zexpy = exp(eye*rlambda*targ(2,i))

          zp = pwep(mm,ind)*dexpx*zexpy
          zm = pwem(mm,ind)*dexpx/zexpy

          z1e = (zp+zm)*weights(mm)
          z2e = (zp-zm)*weights(mm)
          
          zp = pwwp(mm,ind)/dexpx*zexpy
          zm = pwwm(mm,ind)/dexpx/zexpy

          z1w = (zp+zm)*weights(mm)
          z2w = (zp-zm)*weights(mm)

          zpot = zpot + z1e +z1w

          zx = zx + (z1e-z1w)*rfac
          zy = zy + (z2e+z2w)*eye*rlambda

          zxx = zxx + (z1e+z1w)*rfac**2
          zxy = zxy + (z2e-z2w)*eye*rlambda*rfac
          zyy = zyy - (z1e+z1w)*rlambda**2
        enddo    
c
        pot(ind,i) = pot(ind,i)+zpot
        
        grad(ind,1,i) = grad(ind,1,i)+zx
        grad(ind,2,i) = grad(ind,2,i)+zy

        hess(ind,1,i) = hess(ind,1,i)+zxx
        hess(ind,2,i) = hess(ind,2,i)+zxy
        hess(ind,3,i) = hess(ind,3,i)+zyy
      enddo
      enddo
      
      return
      end
c
c
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     fast eastwest eval p, g (p+g), h (p+g+h) via nufft
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
      subroutine y2deastwestevalp_fast(nleg,eps,
     1    nd,beta,cellpars,pwwp,pwwm,pwep,pwem,
     1    nquad,xnodes,weights,nt,targ,pot)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      complex *16 pwep(nquad,nd),pwem(nquad,nd)
      complex *16 pwwp(nquad,nd),pwwm(nquad,nd)
      real *8 xnodes(nquad),weights(nquad)
      real *8 targ(2,nt)
      complex *16 pot(nd,nt)

      real *8, allocatable :: t(:), w(:), ts(:), lam(:), c(:), ys(:)
      real *8, allocatable :: rlam(:)
      complex *16, allocatable :: vals(:,:,:), coeffs(:,:,:)
      complex *16 zpot
      complex *16 eye
      data eye/(0.0d0,1.0d0)/
c     for calling finufft
      integer *8, allocatable :: null
      integer *8 mpt,ncoeff,iflag,ntrans,ier8 
c
c--------------------------------------------------------------------
c     This subroutine evaluates planewave expansions at 
c     nt targets for all east/west interactions.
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
c     pwep - complex *16 positive planewave coefficients term
c                for east images
c     pwem - complex *16 negative planewave coefficients term
c                for east images
c     pwwp - complex *16 positive planewave coefficients term
c                for west images
c     pwwm - complex *16 negative planewave coefficients term
c                for west images
c     nquad - integer, number of quadrature nodes
c     xnodes - real*8(nquad), set of precomputed quadrature nodes
c     weights - real*8(nquad), set of precomputed quadrature weights
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c
c     output parameters:
c     
c     pot - complex *16(nd,nt), potential evaluated at nt targets
c----------------------------------------------------------------------
c
      pi = 4*datan(1.0d0)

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

      allocate(vals(nt,nleg,nd),
     1     coeffs(2*nquad,nleg,nd),ys(nt))
      allocate(rlam(2*nquad))
      
      do i=1,nquad
         rlam(i)=xnodes(i)
         rlam(i+nquad)=-xnodes(i)
      enddo
      
      tbeta=beta/d
      
      do ii=1,nd
      do j=1,nleg
c	  
        do mm = 1,nquad
          rlambda = xnodes(mm)/d
          rfac = sqrt(rlambda**2 + tbeta**2)

          dexpx = exp(rfac*ts(j))

          coeffs(mm,j,ii) = (pwep(mm,ii)*dexpx+pwwp(mm,ii)/dexpx)
     1        *weights(mm)
          coeffs(mm+nquad,j,ii) = (pwem(mm,ii)*dexpx+pwwm(mm,ii)/dexpx)
     1        *weights(mm)
        enddo    
c
      enddo
      enddo
      
c     make y locations suitable for fft call using periodicity

      do i = 1,nt
         yy = targ(2,i)
         ys(i) = yy/d
      enddo

      ntrans = nleg*nd
      ncoeff = 2*nquad
      iflag = 1
      mpt = nt
      
      call finufft1d3many(ntrans,ncoeff,rlam,coeffs,iflag,eps,mpt,
     1     ys,vals,null,ier8)

c     interpolate

      do i = 1,nt
         xx = targ(1,i)
         call legbarycoefs(nleg,ts,lam,xx,c)

         do ii=1,nd
            zpot = 0
            do j = 1,nleg
               zpot = zpot + c(j)*vals(i,j,ii)
            enddo
            pot(ii,i) = pot(ii,i)+zpot
         enddo
      enddo
      
      return
      end
c
c
c
c
      subroutine y2deastwestevalg_fast(nleg,eps,
     1    nd,beta,cellpars,pwwp,pwwm,pwep,pwem,
     1    nquad,xnodes,weights,nt,targ,pot,grad)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      complex *16 pwep(nquad,nd),pwem(nquad,nd)
      complex *16 pwwp(nquad,nd),pwwm(nquad,nd)
      real *8 xnodes(nquad),weights(nquad)
      real *8 targ(2,nt)
      complex *16 pot(nd,nt),grad(nd,2,nt)

      real *8, allocatable :: t(:), w(:), ts(:), lam(:), c(:), ys(:)
      real *8, allocatable :: rlam(:)
      complex *16, allocatable :: vals(:,:,:,:), coeffs(:,:,:,:)
      complex *16 zpot,zx,zy
      complex *16 zp1,zm1,zp2,zm2
      complex *16 eye
      data eye/(0.0d0,1.0d0)/
c     for calling finufft
      integer *8, allocatable :: null
      integer *8 mpt,ncoeff,iflag,ntrans,ier8 
c
c--------------------------------------------------------------------
c     This subroutine evaluates planewave expansions at 
c     nt targets for all east/west interactions.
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
c     pwep - complex *16 positive planewave coefficients term
c                for east images
c     pwem - complex *16 negative planewave coefficients term
c                for east images
c     pwwp - complex *16 positive planewave coefficients term
c                for west images
c     pwwm - complex *16 negative planewave coefficients term
c                for west images
c     nquad - integer, number of quadrature nodes
c     xnodes - real*8(nquad), set of precomputed quadrature nodes
c     weights - real*8(nquad), set of precomputed quadrature weights
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c
c     output parameters:
c     
c     pot - complex *16(nd,nt), potential evaluated at nt targets
c     grad - complex *16(nd,2,nt), gradients evaluated at nt targets
c----------------------------------------------------------------------
c
      pi = 4*datan(1.0d0)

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

      nfunper = 0
      nfunper = nfunper+1
      nfunper = nfunper+2

      if (nfunper .eq. 0) return

      allocate(vals(nt,nfunper,nleg,nd),
     1     coeffs(2*nquad,nfunper,nleg,nd),ys(nt))
      allocate(rlam(2*nquad))
      
      do i=1,nquad
         rlam(i)=xnodes(i)
         rlam(i+nquad)=-xnodes(i)
      enddo
      
      tbeta=beta/d
      
      do ii=1,nd
      do j=1,nleg
c	  
        do mm = 1,nquad
          rlambda = xnodes(mm)/d
          rfac = sqrt(rlambda**2 + tbeta**2)

          dexpx = exp(rfac*ts(j))

          zp1 = (pwep(mm,ii)*dexpx+pwwp(mm,ii)/dexpx)*weights(mm)
          zm1 = (pwem(mm,ii)*dexpx+pwwm(mm,ii)/dexpx)*weights(mm)

          zp2 = (pwep(mm,ii)*dexpx-pwwp(mm,ii)/dexpx)*weights(mm)
          zm2 = (pwem(mm,ii)*dexpx-pwwm(mm,ii)/dexpx)*weights(mm)
          
          ind = 0
          ind = ind+1
          coeffs(mm,ind,j,ii) = zp1
          coeffs(mm+nquad,ind,j,ii) = zm1

          ind = ind+1
          coeffs(mm,ind,j,ii) = zp2*rfac
          coeffs(mm+nquad,ind,j,ii) = zm2*rfac
          ind = ind+1
          coeffs(mm,ind,j,ii) = zp1*eye*rlambda
          coeffs(mm+nquad,ind,j,ii) = -zm1*eye*rlambda
        enddo    
c
      enddo
      enddo
      
c     make y locations suitable for fft call using periodicity

      do i = 1,nt
         yy = targ(2,i)
         ys(i) = yy/d
      enddo

      ntrans = nfunper*nleg*nd
      ncoeff = 2*nquad
      iflag = 1
      mpt = nt
      
      call finufft1d3many(ntrans,ncoeff,rlam,coeffs,iflag,eps,mpt,
     1     ys,vals,null,ier8)

c     interpolate

      do i = 1,nt
         xx = targ(1,i)
         call legbarycoefs(nleg,ts,lam,xx,c)

         do ii=1,nd
            zpot = 0
            do j = 1,nleg
               zpot = zpot + c(j)*vals(i,1,j,ii)
            enddo
            pot(ii,i) = pot(ii,i)+zpot

            zx = 0
            zy = 0
            do j = 1,nleg
               zx = zx + c(j)*vals(i,2,j,ii)
               zy = zy + c(j)*vals(i,3,j,ii)
            enddo

            grad(ii,1,i) = grad(ii,1,i)+zx
            grad(ii,2,i) = grad(ii,2,i)+zy
         enddo
      enddo
      
      return
      end
c
c
c
c
      subroutine y2deastwestevalh_fast(nleg,eps,
     1    nd,beta,cellpars,pwwp,pwwm,pwep,pwem,
     1    nquad,xnodes,weights,nt,targ,pot,grad,hess)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      complex *16 pwep(nquad,nd),pwem(nquad,nd)
      complex *16 pwwp(nquad,nd),pwwm(nquad,nd)
      real *8 xnodes(nquad),weights(nquad)
      real *8 targ(2,nt)
      complex *16 pot(nd,nt),grad(nd,2,nt),hess(nd,3,nt)

      real *8, allocatable :: t(:), w(:), ts(:), lam(:), c(:), ys(:)
      real *8, allocatable :: rlam(:)
      complex *16, allocatable :: vals(:,:,:,:), coeffs(:,:,:,:)
      complex *16 zpot,zx,zy,zxx,zxy,zyy
      complex *16 zp1,zm1,zp2,zm2
      complex *16 eye
      data eye/(0.0d0,1.0d0)/
c     for calling finufft
      integer *8, allocatable :: null
      integer *8 mpt,ncoeff,iflag,ntrans,ier8 
c
c--------------------------------------------------------------------
c     This subroutine evaluates planewave expansions at 
c     nt targets for all east/west interactions.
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
c     pwep - complex *16 positive planewave coefficients term
c                for east images
c     pwem - complex *16 negative planewave coefficients term
c                for east images
c     pwwp - complex *16 positive planewave coefficients term
c                for west images
c     pwwm - complex *16 negative planewave coefficients term
c                for west images
c     nquad - integer, number of quadrature nodes
c     xnodes - real*8(nquad), set of precomputed quadrature nodes
c     weights - real*8(nquad), set of precomputed quadrature weights
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c
c     output parameters:
c     
c     pot - complex *16(nd,nt), potential evaluated at nt targets
c     grad - complex *16(nd,2,nt), gradients evaluated at nt targets
c     hess - complex *16(nd,3,nt), hessians evaluated at nt targets
c----------------------------------------------------------------------
c
      pi = 4*datan(1.0d0)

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

      nfunper = 0
      nfunper = nfunper+1
      nfunper = nfunper+2
      nfunper = nfunper+3

      if (nfunper .eq. 0) return

      allocate(vals(nt,nfunper,nleg,nd),
     1     coeffs(2*nquad,nfunper,nleg,nd),ys(nt))
      allocate(rlam(2*nquad))
      
      do i=1,nquad
         rlam(i)=xnodes(i)
         rlam(i+nquad)=-xnodes(i)
      enddo
      
      tbeta=beta/d
      
      do ii=1,nd
      do j=1,nleg
c	  
        do mm = 1,nquad
          rlambda = xnodes(mm)/d
          rfac = sqrt(rlambda**2 + tbeta**2)

          dexpx = exp(rfac*ts(j))

          zp1 = (pwep(mm,ii)*dexpx+pwwp(mm,ii)/dexpx)*weights(mm)
          zm1 = (pwem(mm,ii)*dexpx+pwwm(mm,ii)/dexpx)*weights(mm)

          zp2 = (pwep(mm,ii)*dexpx-pwwp(mm,ii)/dexpx)*weights(mm)
          zm2 = (pwem(mm,ii)*dexpx-pwwm(mm,ii)/dexpx)*weights(mm)
          
          ind = 0
          ind = ind+1
          coeffs(mm,ind,j,ii) = zp1
          coeffs(mm+nquad,ind,j,ii) = zm1

          ind = ind+1
          coeffs(mm,ind,j,ii) = zp2*rfac
          coeffs(mm+nquad,ind,j,ii) = zm2*rfac
          ind = ind+1
          coeffs(mm,ind,j,ii) = zp1*eye*rlambda
          coeffs(mm+nquad,ind,j,ii) = -zm1*eye*rlambda

          ind = ind+1
          coeffs(mm,ind,j,ii) = zp1*rfac**2
          coeffs(mm+nquad,ind,j,ii) = zm1*rfac**2
          ind = ind+1
          coeffs(mm,ind,j,ii) = zp2*eye*rlambda*rfac
          coeffs(mm+nquad,ind,j,ii) = -zm2*eye*rlambda*rfac
          ind = ind+1
          coeffs(mm,ind,j,ii) = -zp1*rlambda**2
          coeffs(mm+nquad,ind,j,ii) = -zm1*rlambda**2
        enddo    
c
      enddo
      enddo
      
c     make y locations suitable for fft call using periodicity

      do i = 1,nt
         yy = targ(2,i)
         ys(i) = yy/d
      enddo

      ntrans = nfunper*nleg*nd
      ncoeff = 2*nquad
      iflag = 1
cccc      eps = 1.0d-16
      mpt = nt
      
      call finufft1d3many(ntrans,ncoeff,rlam,coeffs,iflag,eps,mpt,
     1     ys,vals,null,ier8)

c     interpolate

      do i = 1,nt
         xx = targ(1,i)
         call legbarycoefs(nleg,ts,lam,xx,c)

         do ii=1,nd
            zpot = 0
            do j = 1,nleg
               zpot = zpot + c(j)*vals(i,1,j,ii)
            enddo
            pot(ii,i) = pot(ii,i)+zpot

            zx = 0
            zy = 0
            do j = 1,nleg
               zx = zx + c(j)*vals(i,2,j,ii)
               zy = zy + c(j)*vals(i,3,j,ii)
            enddo

            grad(ii,1,i) = grad(ii,1,i)+zx
            grad(ii,2,i) = grad(ii,2,i)+zy

            zxx = 0
            zxy = 0
            zyy = 0
            do j = 1,nleg
               zxx = zxx + c(j)*vals(i,4,j,ii)
               zxy = zxy + c(j)*vals(i,5,j,ii)
               zyy = zyy + c(j)*vals(i,6,j,ii)               
            enddo

            hess(ii,1,i) = hess(ii,1,i)+zxx
            hess(ii,2,i) = hess(ii,2,i)+zxy
            hess(ii,3,i) = hess(ii,3,i)+zyy
         enddo
      enddo
      
      return
      end
c
c
c
c     
c
ccccccccccccccccccccccccc
c
c small beta routines
c       
ccccccccccccccccccccccccc
      subroutine y2dmpformnorthsouth_smallbeta_aux(nd,beta,
     1     cellpars,pw0,pw1,mterms,pws,pwn,ns,sources,
     2     nterms,mpexp)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 sources(2,ns)
      complex *16 pw0(-2:2,nd), pw1(-1:1,nd)
      complex *16 pws(-mterms:mterms,nd), pwn(-mterms:mterms,nd)
      complex *16 mpexp(nd,-nterms:nterms,ns)
      complex *16 eye,ztmp,zj,zfac,zfacm
      data eye/(0.0d0,1.0d0)/
c
c---------------------------------------------------------------------
c     This subroutine updates north and south coefficients and
c     creates auxiliary coefficients for stably evaluating
c     potentials and gradients when beta is small. The charges
c     are ns multipole expansions (multiparticles) at the
c     locations in sources. This subroutine covers all
c     north/south interactions.
c
c     input parameters:
c
c     nd : number of FMMs 
c     beta - real *8, parameter of bessel function
c     mterms - integer, order of planewave expansion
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
c     nterms - integer, degree of mpole expansions
c     mpexp - complex *16(nd,-nterms:nterms,ns) source strengths
c  
c
c     output parameters:
c
c     pw0 - complex *16(-2:2,nd) auxiliary coefficients for
c               charge-like contributions
c     pw1 - complex *16(-1:1,nd) auxiliary coefficients for
c               dipole-like contributions
c     pwn - complex *16(-mterms:mterms,nd) planewave coefficients
c               (north) has the 0 coefficient updated to remove
c               charge and dipole-like contributions
c     pws - complex *16(-mterms:mterms,nd) planewave coefficients
c               (south) has the 0 coefficient updated to remove
c               charge and dipole-like contributions
c---------------------------------------------------------------------
      pi = 4.0d0*datan(1.0d0)
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)
      
      do ind=1,nd
         do l = -2,2
            pw0(l,ind) = 0
         enddo
         do l = -1,1
            pw1(l,ind) = 0
         enddo
         pws(0,ind) = 0
         pwn(0,ind) = 0
      enddo

      rfac = beta
      
      do j = 1,ns
         rtmp = rfac*sources(2,j)
         dtmp = exp(rtmp)
         dtmpy = rtmp
         call dexpm1(rtmp,dtmp1)
         call dexpm1x(rtmp,dtmp2)
         rtmp = -rtmp
         call dexpm1(rtmp,dtmp1m)
         call dexpm1x(rtmp,dtmp2m)
         
         do l = -nterms,nterms
            isign = 1
            if (l .lt. 0) isign = -1
            ll = abs(l)

            if (ll .gt. 1) then
               do ind = 1,nd
                  zj=mpexp(ind,l,j)
                  pws(0,ind) = pws(0,ind) + zj*dtmp*
     1                 (isign*eye)**ll
                  pwn(0,ind) = pwn(0,ind) + zj/dtmp*
     1                 (-isign*eye)**ll
               enddo
            endif
            if (ll .eq. 0) then
               do ind=1,nd
                  zj=mpexp(ind,l,j)
                  pw0(-2,ind) = pw0(-2,ind) + zj*dtmp2m
                  pw0(-1,ind) = pw0(-1,ind) - zj*dtmpy
                  pw0(0,ind) = pw0(0,ind) + 2*zj
                  pw0(1,ind) = pw0(1,ind) + zj*dtmpy
                  pw0(2,ind) = pw0(2,ind) + zj*dtmp2
               enddo
            endif
            if (ll .eq. 1) then
               do ind=1,nd
                  zj=mpexp(ind,l,j)*(isign*eye)**ll

                  pw1(-1,ind) = pw1(-1,ind) + zj*dtmp1m
                  pw1(0,ind) = pw1(0,ind) + zj
                  pw1(1,ind) = pw1(1,ind) + zj*dtmp1

               enddo
            endif
         enddo
      enddo

      rtmp = -rfac*eta
      dtmp = exp(rtmp)
      call dexpm1(rtmp,dtmp2)
      dtmp2 = -dtmp2
      
      dtmp = dtmp*dtmp/dtmp2/rfac/d/2
      
      do ind=1,nd
         do l = -2,2
            pw0(l,ind) = pw0(l,ind)*dtmp
         enddo
         do l = -1,1
            pw1(l,ind) = pw1(l,ind)*dtmp
         enddo
         pws(0,ind) = pws(0,ind)*dtmp
         pwn(0,ind) = pwn(0,ind)*dtmp
      enddo
c  
      return
      end
c
c
c
      subroutine y2dnorthsouthevalauxp(nd,beta,cellpars,pw0,pw1,
     1     nt,targ,pot)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 targ(2,nt)
      complex *16 pw0(-2:2,nd),pw1(-1:1,nd)
      complex *16 pot(nd,nt)
      complex *16 eye,zpot,zx,zy,zxx,zxy,zyy,ztmp,zfac,zfacm
      data eye/(0.0d0,1.0d0)/
c
c
c----------------------------------------------------------------
c     This subroutine evaluates auxiliary planewave expansions at 
c     nt targets for all north/south interactions.
c
c     input parameters:
c     nd - number of expansions
c     beta - real *8, parameter of bessel function
c     mterms - integer, order of planewave expansion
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
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c     pw0 - complex *16(-2:2,nd) auxiliary planewave coeffs
c                 for charge-like contributions from north+south
c     pw1 - complex *16(-1:1,nd) auxiliary planewave coeffs
c                 for dipole-like contributions from north+south
c
c     output parameters:
c     
c     pot - complex *16(nd,nt), potential evaluated at nt targets
c     grad - complex *16(nd,2,nt), gradients evaluated at nt targets
c     hess - complex *16(nd,3,nt), hessians evaluated at nt targets
c
c-----------------------------------------------------------------
c
      pi = 4.0d0*datan(1.0d0)

      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)

      rfac = beta

      do i=1,nt
         do ind=1,nd
            zpot = 0.0d0

            rtmp = rfac*targ(2,i)
            dtmpy = rtmp
            dtmp = exp(rtmp)
            call dexpm1(rtmp,dtmp1)
            call dexpm1x(rtmp,dtmp2)
            rtmp = -rtmp
            call dexpm1(rtmp,dtmp1m)
            call dexpm1x(rtmp,dtmp2m)

            zpot = zpot + 2*pw0(0,ind)+pw0(-2,ind)+pw0(2,ind)
            zpot = zpot + dtmpy*(pw0(-2,ind)-pw0(2,ind)+2*pw0(-1,ind))
            zpot = zpot + dtmp2*(pw0(0,ind)+pw0(-1,ind)+pw0(-2,ind))
            zpot = zpot + dtmp2m*(pw0(0,ind)+pw0(1,ind)+pw0(2,ind))

            zpot = zpot + (pw1(1,ind)-pw1(-1,ind))
            zpot = zpot - dtmp1*(pw1(0,ind)+pw1(-1,ind))
            zpot = zpot + dtmp1m*(pw1(0,ind)+pw1(1,ind))

            pot(ind,i) = pot(ind,i)+zpot            
         enddo


      enddo
c
      return
      end
c
c
c
      subroutine y2dnorthsouthevalauxg(nd,beta,cellpars,pw0,pw1,
     1     nt,targ,pot,grad)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 targ(2,nt)
      complex *16 pw0(-2:2,nd),pw1(-1:1,nd)
      complex *16 pot(nd,nt), grad(nd,2,nt)
      complex *16 eye,zpot,zx,zy,zxx,zxy,zyy,ztmp,zfac,zfacm
      data eye/(0.0d0,1.0d0)/
c
c
c----------------------------------------------------------------
c     This subroutine evaluates auxiliary planewave expansions at 
c     nt targets for all north/south interactions.
c
c     input parameters:
c     nd - number of expansions
c     beta - real *8, parameter of bessel function
c     mterms - integer, order of planewave expansion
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
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c     pw0 - complex *16(-2:2,nd) auxiliary planewave coeffs
c                 for charge-like contributions from north+south
c     pw1 - complex *16(-1:1,nd) auxiliary planewave coeffs
c                 for dipole-like contributions from north+south
c
c     output parameters:
c     
c     pot - complex *16(nd,nt), potential evaluated at nt targets
c     grad - complex *16(nd,2,nt), gradients evaluated at nt targets
c     hess - complex *16(nd,3,nt), hessians evaluated at nt targets
c
c-----------------------------------------------------------------
c
      pi = 4.0d0*datan(1.0d0)

      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)

      rfac = beta

      do i=1,nt
         do ind=1,nd
            zpot = 0
            zy = 0

            rtmp = rfac*targ(2,i)
            dtmpy = rtmp
            dtmp = exp(rtmp)
            call dexpm1(rtmp,dtmp1)
            call dexpm1x(rtmp,dtmp2)
            rtmp = -rtmp
            dtmpm = 1/dtmp
            call dexpm1(rtmp,dtmp1m)
            call dexpm1x(rtmp,dtmp2m)

            zpot = zpot + 2*pw0(0,ind)+pw0(-2,ind)+pw0(2,ind)
            
            zpot = zpot + dtmpy*(pw0(-2,ind)-pw0(2,ind)+2*pw0(-1,ind))

            zy = zy + rfac*(pw0(-2,ind)-pw0(2,ind)+2*pw0(-1,ind))
            
            zpot = zpot + dtmp2*(pw0(0,ind)+pw0(-1,ind)+pw0(-2,ind))
            zy = zy +
     1           rfac*dtmp1*(pw0(0,ind)+pw0(-1,ind)+pw0(-2,ind))
            
            zpot = zpot + dtmp2m*(pw0(0,ind)+pw0(1,ind)+pw0(2,ind))
            zy = zy -
     1           rfac*dtmp1m*(pw0(0,ind)+pw0(1,ind)+pw0(2,ind))
            
            zpot = zpot + (pw1(1,ind)-pw1(-1,ind))
            
            zpot = zpot - dtmp1*(pw1(0,ind)+pw1(-1,ind))
            zy = zy - rfac*dtmp*(pw1(0,ind)+pw1(-1,ind))
            
            zpot = zpot + dtmp1m*(pw1(0,ind)+pw1(1,ind))
            zy = zy - rfac*dtmpm*(pw1(0,ind)+pw1(1,ind))
            
            pot(ind,i) = pot(ind,i)+zpot
            grad(ind,2,i) = grad(ind,2,i)+zy
         enddo


      enddo
c
      return
      end
c
c
      subroutine y2dnorthsouthevalauxh(nd,beta,cellpars,pw0,pw1,
     1     nt,targ,pot,grad,hess)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 targ(2,nt)
      complex *16 pw0(-2:2,nd),pw1(-1:1,nd)
      complex *16 pot(nd,nt), grad(nd,2,nt), hess(nd,3,nt)
      complex *16 eye,zpot,zx,zy,zxx,zxy,zyy,ztmp,zfac,zfacm
      data eye/(0.0d0,1.0d0)/
c
c
c----------------------------------------------------------------
c     This subroutine evaluates auxiliary planewave expansions at 
c     nt targets for all north/south interactions.
c
c     input parameters:
c     nd - number of expansions
c     beta - real *8, parameter of bessel function
c     mterms - integer, order of planewave expansion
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
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c     pw0 - complex *16(-2:2,nd) auxiliary planewave coeffs
c                 for charge-like contributions from north+south
c     pw1 - complex *16(-1:1,nd) auxiliary planewave coeffs
c                 for dipole-like contributions from north+south
c
c     output parameters:
c     
c     pot - complex *16(nd,nt), potential evaluated at nt targets
c     grad - complex *16(nd,2,nt), gradients evaluated at nt targets
c     hess - complex *16(nd,3,nt), hessians evaluated at nt targets
c
c-----------------------------------------------------------------
c
      pi = 4.0d0*datan(1.0d0)

      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)

      rfac = beta
      rfac2 = beta*beta

      do i=1,nt
         do ind=1,nd
            zpot = 0
            zy = 0
            zyy = 0

            rtmp = rfac*targ(2,i)
            dtmpy = rtmp
            dtmp = exp(rtmp)
            call dexpm1(rtmp,dtmp1)
            call dexpm1x(rtmp,dtmp2)
            rtmp = -rtmp
            dtmpm = 1/dtmp
            call dexpm1(rtmp,dtmp1m)
            call dexpm1x(rtmp,dtmp2m)

            zpot = zpot + 2*pw0(0,ind)+pw0(-2,ind)+pw0(2,ind)
            
            zpot = zpot + dtmpy*(pw0(-2,ind)-pw0(2,ind)+2*pw0(-1,ind))

            zy = zy + rfac*(pw0(-2,ind)-pw0(2,ind)+2*pw0(-1,ind))
            
            zpot = zpot + dtmp2*(pw0(0,ind)+pw0(-1,ind)+pw0(-2,ind))
            zy = zy +
     1           rfac*dtmp1*(pw0(0,ind)+pw0(-1,ind)+pw0(-2,ind))
            zyy = zyy +
     1           rfac2*dtmp*(pw0(0,ind)+pw0(-1,ind)+pw0(-2,ind))

            zpot = zpot + dtmp2m*(pw0(0,ind)+pw0(1,ind)+pw0(2,ind))
            zy = zy -
     1           rfac*dtmp1m*(pw0(0,ind)+pw0(1,ind)+pw0(2,ind))
            zyy = zyy +
     1           rfac2*dtmpm*(pw0(0,ind)+pw0(1,ind)+pw0(2,ind))
            
            zpot = zpot + (pw1(1,ind)-pw1(-1,ind))
            
            zpot = zpot - dtmp1*(pw1(0,ind)+pw1(-1,ind))
            zy = zy - rfac*dtmp*(pw1(0,ind)+pw1(-1,ind))
            zyy = zyy - rfac2*dtmp*(pw1(0,ind)+pw1(-1,ind))
            
            zpot = zpot + dtmp1m*(pw1(0,ind)+pw1(1,ind))
            zy = zy - rfac*dtmpm*(pw1(0,ind)+pw1(1,ind))
            zyy = zyy + rfac2*dtmpm*(pw1(0,ind)+pw1(1,ind))

            
            pot(ind,i) = pot(ind,i)+zpot
            grad(ind,2,i) = grad(ind,2,i)+zy
            hess(ind,3,i) = hess(ind,3,i)+zyy            
         enddo


      enddo
c
      return
      end
c
c
