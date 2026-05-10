c
c     $Date: 2020-11-15 00:00:34 $
c     $Revision:$
c      
c     Last modified by Shidong Jiang on 08/25/2021
c     
c     Note: all eval subroutines simply add the computation to
c     the output arguments. The user is responsible for proper 
c     initialization of the output arguments.
c
c
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     This is the end of the debugging code and the beginning 
c     of the planewave expansion for 2d Laplace kernel routines
c
c     This file contains subroutines for evaluating various parts
c     of the periodizing operator for the lth order multipole expansion 
c     of the Laplace kernel in two dimensions (l>=1).
c
c     That is, it computes the potential (plus gradient and the hessian)
c
c     P(t_i) = \sum_m \sum_n charge(j)/(t_i-s_j-m e_1-n e_2)^l,
c                    
c     gradient = (P_x, P_y),
c     hessian = (P_xx, P_xy, P_yy).
c
c     Here e_1 = (d,0), e_2 = (xi,eta) are vectors specifying the fundamental
c     unit cell, t_i are target location in complex number, s_j are
c     source locations in complex number, charge(j) are multipol coefficients
c     in complex number, and the double infinite summation over (m,n) excludes 
c     the center [-m0+1,m0-1]x[-1,1] cells. Here m0 is in [2,4].
c     m0 = 2 for rectangular cells, and m0=4 if xi is very close to d.
c
c     The sum is split into four parts with each part approximated
c     by a plane wave expansion.
c
c     The cell is oriented in such a way that xi^2+eta^2 <= d^2, i.e.,
c     the long side is parallel to the x-axis.
c      
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c
c    This file contains a set of subroutines for the handling 
c    of planewave expansions. It contains the following subroutines that are 
c    user-callable. Following is a brief description of these 
c    subroutines.
c
c     l2dformnorthsouth - form the plane-wave expansion for the north-south part
c                         source to plane wave
c     l2dformnorthsouth_fast - form the plane-wave expansion for the north-south part
c                              using anterpolation and type 1 nufft1d
c                         
c     l2dnorthsouthevalp - evaluate the plane-wave expansion for the north-south part
c                          at targets, potential only
c     l2dnorthsouthevalg - evaluate the plane-wave expansion for the north-south part
c                          at targets, potential + gradient
c     l2dnorthsouthevalh - evaluate the plane-wave expansion for the north-south part
c                          at targets, potential + gradient + hessian
c
c     l2dnorthsouthevalp_fast - evaluate the plane-wave expansion for the north-south part
c                               at targets using interpolation and type 2 nufft1d,
c                               potential only
c     l2dnorthsouthevalg_fast - evaluate the plane-wave expansion for the north-south part
c                               at targets using interpolation and type 2 nufft1d,
c                               potential + gradient
c     l2dnorthsouthevalh_fast - evaluate the plane-wave expansion for the north-south part
c                               at targets using interpolation and type 2 nufft1d,
c                               potential + gradient + hessian
c
c     l2dformeastwest - form the plane-wave expansion for the east-west part
c                       source to plane wave
c
c     l2deastwestevalp - evaluate the plane-wave expansion for the east-west part
c                        at targets, potential only
c     l2deastwestevalg - evaluate the plane-wave expansion for the east-west part
c                        at targets, potential + gradient
c     l2deastwestevalh - evaluate the plane-wave expansion for the east-west part
c                        at targets, potential + gradient + hessian
c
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
c-----------------------------------------------------------------------
c
c
c
      subroutine l2dformnorthsouth(nd,l,cellpars,pwn,pws,mterms,
     1           ns,sources,charge)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 sources(2,ns)
      complex *16 pwn(0:mterms,nd),pws(0:mterms,nd),charge(nd,ns)
      complex *16 eye,zj,dtmp,zfac,cc,zz,zm,ztmp
      complex *16, allocatable :: wexps(:,:),zws(:)
      data eye/(0.0d0,1.0d0)/
c
c---------------------------------------------------------------------
c     This subroutine returns plane-wave expansion coefficients pwn and pws
c     due to ns sources for the north-south part.
c
c     input parameters:
c     nd : number of FMMs 
c     l : order of the multipole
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
c     charge - complex *16(nd,ns) multipole strengths
c     mterms - integer, order of planewave expansion
c  
c     output parameters:
c     
c     pwn - complex *16(0:mterms,nd) planewave expansion coefficients for the north part
c     pws - complex *16(0:mterms,nd) planewave expansion coefficients for the south part
c    
c---------------------------------------------------------------------
c
      pi = 4.0d0*datan(1.0d0)
  
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)
      
      call factorial(l-1,dfac)
      zfac = (-2*pi*eye/d)**l/dfac

      allocate(wexps(ns,mterms))
      allocate(zws(mterms))

      a0=2*pi/d
      do j=1,ns
         ztmp=exp(a0*(eye*sources(1,j)-sources(2,j)))
         wexps(j,1)=ztmp
         do i=2,mterms
            wexps(j,i)=wexps(j,i-1)*ztmp
         enddo
      enddo

      ztmp=exp(a0*(eye*xi-eta))
      zws(1)=ztmp
      do i=2,mterms
         zws(i)=zws(i-1)*ztmp
      enddo
      
      do ind=1,nd
         do mm=0,mterms
            pwn(mm,ind)=0.0d0
            pws(mm,ind)=0.0d0
         enddo
      enddo

      do ind=1,nd
      do mm = 1,mterms
         rfac = 2*pi*mm/d
         do j = 1,ns
            zj = charge(ind,j)
            
            pwn(mm,ind) = pwn(mm,ind) + zj*wexps(j,mm)
            pws(mm,ind) = pws(mm,ind) + zj/wexps(j,mm)
         enddo
         dm = (mm*1.0d0)**(l-1)
         zz = zws(mm)
         zz = dm*zfac*zz*zz/(1-zz)
         pwn(mm,ind) = pwn(mm,ind)*zz*(-1)**l
         pws(mm,ind) = pws(mm,ind)*zz
      enddo
      enddo

      if (l .eq. 1) then
         ztmp = eye*pi/d/eta
         do ind=1,nd
         do j=1,ns
            zj = charge(ind,j)
            pwn(0,ind)=pwn(0,ind)+zj
            pws(0,ind)=pws(0,ind)+zj
         enddo
         pwn(0,ind)=pwn(0,ind)*ztmp
         pws(0,ind)=pws(0,ind)*ztmp
         enddo
      endif
c
      return
      end
c
c
c
c
      
      subroutine l2dformnorthsouth_fast(nleg,eps,nd,l,cellpars,pwn,pws,
     1     mterms,ns,sources,charge)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 sources(2,ns), u, v
      real *8, allocatable :: t(:), w(:), ts(:), lam(:), cc(:,:), xs(:)
      complex *16 pwn(0:mterms,nd), pws(0:mterms,nd),charge(nd,ns)
      complex *16 eye,zeye,zfac,cfac
      complex *16, allocatable :: charges(:,:,:), coeffs(:,:,:)
      data eye/(0.0d0,1.0d0)/
      
c     for calling finufft
      integer *8, allocatable :: null
      integer *8 mpt,ncoeff,iflag,ntrans,ier8
c
c---------------------------------------------------------------------
c     This subroutine returns plane-wave expansion coefficients pwn and pws
c     due to ns sources for the north-south part.
c
c     This subroutine uses anterpolation in the y direction and apply type 1 
c     nufft1d to calculate the plane-wave expansion coefficients. 
c     It should be used when mterms is large
c      
c      
c     input parameters:
c     nleg : number of Legendre interpolation nodes along the y-direction
c     nd : number of FMMs 
c     l : multipole order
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
c     charge - complex *16(nd,ns) multipole strengths
c     mterms - integer, order of planewave expansion
c  
c     output parameters:
c     
c     pwn - complex *16(0:mterms,nd) planewave expansion coefficients for the north part
c     pws - complex *16(0:mterms,nd) planewave expansion coefficients for the south part
c    
c---------------------------------------------------------------------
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

      allocate(charges(ns,nleg,nd),cc(nleg,ns))
      allocate(coeffs(-mterms:mterms,nleg,nd),xs(ns))

c     compute interpolation coeffs

      do i = 1,ns
         yy = sources(2,i)
         call legbarycoefs(nleg,ts,lam,yy,cc(1,i))
      enddo
      
c     set up equivalent (anterpolated) charges

      do ind=1,nd
      do j = 1,nleg
      do i = 1,ns
         charges(i,j,ind) = charge(ind,i) * cc(j,i)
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
      ntrans = nleg*nd
      iflag = -1
      ncoeff = 2*mterms+1

cccc      call cpu_time(t1)
      call finufft1d1many(ntrans,mpt,xs,charges,iflag,eps,ncoeff,
     1     coeffs,null,ier8)
cccc      call cpu_time(t2)
cccc      call prin2('time on nufft1d1=*',t2-t1,1)
      
c     diagonal post multiplication/ combination
c     FUTURE: consider re-ordering or pre-computing re-used stuff

      call factorial(l-1,dfac)
      zfac = (-2*pi*eye/d)**l/dfac
      
      do ind=1,nd
      do mm = 0,mterms
         pws(mm,ind) = 0.0d0
         pwn(mm,ind) = 0.0d0
      enddo
      enddo
      

      do ind=1,nd
      do mm = 1,mterms
      
         alpha = 2*pi*mm/d         
         rfac = alpha
            
         do j = 1,nleg
            dtmp = exp(-rfac*ts(j))
c
            pwn(mm,ind) = pwn(mm,ind) + coeffs(-mm,j,ind)*dtmp              
            pws(mm,ind) = pws(mm,ind) + coeffs(mm,j,ind)/dtmp
         enddo
         dm = (mm*1.0d0)**(l-1)
         cfac = exp(-(eta-eye*xi)*rfac)
         cfac = dm*zfac*cfac*cfac/(1-cfac)
         pwn(mm,ind) = pwn(mm,ind)*cfac*(-1)**l
         pws(mm,ind) = pws(mm,ind)*cfac
      enddo
      enddo
c
      if (l .eq. 1) then
         do ind=1,nd
         do j=1,ns
            pwn(0,ind)=pwn(0,ind)+charge(ind,j)
            pws(0,ind)=pws(0,ind)+charge(ind,j)
         enddo
         pwn(0,ind)=pwn(0,ind)*eye*pi/d/eta
         pws(0,ind)=pws(0,ind)*eye*pi/d/eta
         enddo
      endif

c  
      return
      end
  
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     northsouth evaluation p (potential only), g (p+g), h (p+g+h)
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      subroutine l2dnorthsouthevalp(nd,l,cellpars,pwn,pws,mterms,
     1    nt,targ,pot)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 targ(2,nt)
      complex *16 pwn(0:mterms,nd),pws(0:mterms,nd)
      complex *16 pot(nd,*)
      complex *16 zpot,zx,zy,zxx,zxy,zyy
      complex *16 eye,zeye,ztarg,ztmp,z1,zfac,zn,zs
      complex *16, allocatable :: wexps(:,:)
      data eye/(0.0d0,1.0d0)/
c
c----------------------------------------------------------------
c     This subroutine evaluates the potential
c     at target points due to image
c     sources in the north-south part by the plane wave expansion. 
c
c
c     INPUT PARAMETERS:
c     nd : number of FMMs
c     l : multipole order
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
c     pwn - complex *16(0:mterms,nd) planewave coefficients for the north part
c     pws - complex *16(0:mterms,nd) planewave coefficients for the south part
c     mterms - integer, order of planewave expansion
c
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c  
c     OUTPUT PARAMETERS:
c      
c     pot(nd,nt)   : (incremented) potential at the target locations
c
c-----------------------------------------------------------------
c
      pi = 4.0d0*datan(1.0d0)
      
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)

      allocate(wexps(mterms,nt))

      a0=2*pi/d
      do i=1,nt
         ztarg=targ(1,i)+eye*targ(2,i)
         ztmp=exp(eye*a0*ztarg)
         wexps(1,i)=ztmp
         do j=2,mterms
            wexps(j,i)=wexps(j-1,i)*ztmp
         enddo
      enddo
      
      do i = 1,nt
      do ind=1,nd
        z1 = 0.0d0
        do mm = 1,mterms
           z1 = z1 + pwn(mm,ind)/wexps(mm,i) + pws(mm,ind)*wexps(mm,i) 
        enddo
c
        pot(ind,i) = pot(ind,i)+z1
        if (l.eq. 1) pot(ind,i)=pot(ind,i)
     1      +targ(2,i)*(pwn(0,ind)+pws(0,ind))
      enddo
      enddo
      
      return
      end
c	  
c	  
c	  
      subroutine l2dnorthsouthevalg(nd,l,cellpars,pwn,pws,mterms,
     1    nt,targ,pot,grad)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 targ(2,nt)
      complex *16 pwn(0:mterms,nd),pws(0:mterms,nd)
      complex *16 pot(nd,*),grad(nd,2,*)
      complex *16 zpot,zx,zy,zxx,zxy,zyy
      complex *16 eye,zeye,ztarg,ztmp,z1,zfac,zn,zs
      complex *16, allocatable :: wexps(:,:)
      data eye/(0.0d0,1.0d0)/
c
c
c----------------------------------------------------------------
c     This subroutine evaluates the potential and gradient
c     at target points due to image
c     sources in the north-south part by the plane wave expansion. 
c
c
c     INPUT PARAMETERS:
c     nd : number of FMMs
c     l : multipole order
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
c     pwn - complex *16(0:mterms,nd) planewave coefficients for the north part
c     pws - complex *16(0:mterms,nd) planewave coefficients for the south part
c     mterms - integer, order of planewave expansion
c
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c  
c     OUTPUT PARAMETERS:
c      
c     pot(nd,nt)   : (incremented) potential at target locations
c     grad(nd,2,nt): (incremented) gradient at target locations
c     
c-----------------------------------------------------------------
c
      pi = 4.0d0*datan(1.0d0)
      
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)

      allocate(wexps(mterms,nt))

      a0=2*pi/d
      do i=1,nt
         ztarg=targ(1,i)+eye*targ(2,i)
         ztmp=exp(eye*a0*ztarg)
         wexps(1,i)=ztmp
         do j=2,mterms
            wexps(j,i)=wexps(j-1,i)*ztmp
         enddo
      enddo
      
      do i = 1,nt
      do ind=1,nd
  
        z1 = 0.0d0
        
        zx = 0.0d0
      
        do mm = 1,mterms
           rfac = mm*a0
           
           zn = pwn(mm,ind)/wexps(mm,i)
           zs = pws(mm,ind)*wexps(mm,i)
		   
           z1 = z1 + zn + zs
           zx = zx - eye*rfac*(zn-zs)
        enddo
c      
c
        pot(ind,i) = pot(ind,i)+z1
        if (l.eq. 1) pot(ind,i)=pot(ind,i)
     1      +targ(2,i)*(pwn(0,ind)+pws(0,ind))
c
        grad(ind,1,i) = grad(ind,1,i)+zx
        grad(ind,2,i) = grad(ind,2,i)+zx*eye
        if (l.eq.1) grad(ind,2,i)=grad(ind,2,i)+pwn(0,ind)+pws(0,ind)
      enddo
      enddo
      
      return
      end
c	  
c	  
c	  
      subroutine l2dnorthsouthevalh(nd,l,cellpars,pwn,pws,mterms,
     1    nt,targ,pot,grad,hess)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 targ(2,nt)
      complex *16 pwn(0:mterms,nd),pws(0:mterms,nd)
      complex *16 pot(nd,*),grad(nd,2,*),hess(nd,3,*)
      complex *16 zpot,zx,zy,zxx,zxy,zyy
      complex *16 eye,zeye,ztarg,ztmp,z1,zfac,zn,zs
      complex *16, allocatable :: wexps(:,:)
      data eye/(0.0d0,1.0d0)/
c
c----------------------------------------------------------------
c     This subroutine evaluates the potential, gradient and hessian
c     at target points due to image
c     sources in the north-south part by the plane wave expansion. 
c
c
c     INPUT PARAMETERS:
c     nd : number of FMMs
c     l : multipole order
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
c     pwn - complex *16(0:mterms,nd) planewave coefficients for the north part
c     pws - complex *16(0:mterms,nd) planewave coefficients for the south part
c     mterms - integer, order of planewave expansion
c
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c  
c     OUTPUT PARAMETERS:
c      
c     pot(nd,nt)   : (incremented) potential at target locations
c     grad(nd,2,nt): (incremented) gradient at target locations
c     hess(nd,3,nt): (incremented) hessian at target locations
c     
c-----------------------------------------------------------------
c
      pi = 4.0d0*datan(1.0d0)
      
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)

      allocate(wexps(mterms,nt))

      a0=2*pi/d
      do i=1,nt
         ztarg=targ(1,i)+eye*targ(2,i)
         ztmp=exp(eye*a0*ztarg)
         wexps(1,i)=ztmp
         do j=2,mterms
            wexps(j,i)=wexps(j-1,i)*ztmp
         enddo
      enddo
      
      do i = 1,nt
      do ind=1,nd
  
        z1 = 0.0d0
        
        zx = 0.0d0
        zxx = 0.0d0
      
        do mm = 1,mterms
           rfac = mm*a0
           rfac2=rfac*rfac
           
           zn = pwn(mm,ind)/wexps(mm,i)
           zs = pws(mm,ind)*wexps(mm,i)
		   
           z1 = z1 + zn + zs
           zx = zx - eye*rfac*(zn-zs)
           zxx = zxx - rfac2*(zn+zs)
        enddo
c      
c
        pot(ind,i) = pot(ind,i)+z1
        if (l.eq. 1) pot(ind,i)=pot(ind,i)
     1      +targ(2,i)*(pwn(0,ind)+pws(0,ind))

        grad(ind,1,i) = grad(ind,1,i)+zx
        grad(ind,2,i) = grad(ind,2,i)+zx*eye
        if (l.eq.1) grad(ind,2,i)=grad(ind,2,i)+pwn(0,ind)+pws(0,ind)
c
        hess(ind,1,i) = hess(ind,1,i)+zxx
        hess(ind,2,i) = hess(ind,2,i)+zxx*eye
        hess(ind,3,i) = hess(ind,3,i)-zxx
      enddo
      enddo

      return
      end
c	  
c	  
c	  
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc	  
c	  
c     northsoutheval_fast p,g,h
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      subroutine l2dnorthsouthevalp_fast(nleg,eps,
     1    nd,l,cellpars,pwn,pws,mterms,
     2    nt,targ,pot)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 targ(2,nt)
      real *8, allocatable :: t(:), w(:), ts(:), lam(:), c(:), xs(:)
      complex *16, allocatable :: vals(:,:,:)
      complex *16, allocatable :: coeffs(:,:,:)
      complex *16 pwn(0:mterms,nd),pws(0:mterms,nd)
      complex *16 pot(nd,nt)
      complex *16 zpotp,zxp,zyp,zxxp,zxyp,zyyp
      complex *16 zpotm,zxm,zym,zxxm,zxym,zyym
      complex *16 eye,zeye,ztmp,z1,zfac,zj,zpot,zx,zxx
      data eye/(0.0d0,1.0d0)/
c     for calling finufft
      integer *8, allocatable :: null
      integer *8 mpt,ncoeff,iflag,ntrans,ier8
c
c----------------------------------------------------------------
c     This subroutine evaluates the potential
c     at target points due to image
c     sources in the north-south part by the plane wave expansion. 
c
c     This subroutine applies type 2 nufft1d to evaluate the potential 
c     at nleg Legendre nodes for each target, then uses interpolation to
c     evaluate the potential at the target.
c     It should be used when mterms is large
c      
c
c     INPUT PARAMETERS:
c     nleg : number of Legendre interpolation nodes along the y-direction
c     nd : number of FMMs
c     l : multipole order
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
c     pwn - complex *16(0:mterms,nd) planewave coefficients for the north part
c     pws - complex *16(0:mterms,nd) planewave coefficients for the south part
c     mterms - integer, order of planewave expansion
c
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c  
c     OUTPUT PARAMETERS:
c      
c     pot(nd,nt)   : (incremented) potential at the target locations
c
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

      allocate(vals(nt,nleg,nd))
      allocate(coeffs(-mterms:mterms,nleg,nd),xs(nt))

      do ii= 1,nd
      do j = 1,nleg
        do mm = 1,mterms
           rfac = 2*pi*mm/d
           dtmp = exp(-rfac*ts(j))
		   
           zpotp = pws(mm,ii)*dtmp
           zpotm = pwn(mm,ii)/dtmp

           coeffs(mm,j,ii) = zpotp
           coeffs(-mm,j,ii) = zpotm
        enddo
      enddo
c	  
c     set the zeroth mode to 0	  
      do j = 1,nleg
         coeffs(0,j,ii) = 0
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

      ntrans = nleg*nd
      mpt = nt
      iflag = 1
      ncoeff = 2*mterms+1
      
      call finufft1d2many(ntrans,mpt,xs,vals,iflag,eps,ncoeff,
     1     coeffs,null,ier)
	 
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
            if (l.eq. 1) pot(ii,i) = pot(ii,i)
     1          +targ(2,i)*(pwn(0,ii)+pws(0,ii))
         enddo
      enddo
      
      return
      end
c
c
c
c
      subroutine l2dnorthsouthevalg_fast(nleg,eps,
     1    nd,l,cellpars,pwn,pws,mterms,
     2    nt,targ,pot,grad)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 targ(2,nt)
      real *8, allocatable :: t(:), w(:), ts(:), lam(:), c(:), xs(:)
      complex *16, allocatable :: vals(:,:,:,:)
      complex *16, allocatable :: coeffs(:,:,:,:)
      complex *16 pwn(0:mterms,nd),pws(0:mterms,nd)
      complex *16 pot(nd,nt),grad(nd,2,nt)
      complex *16 zpotp,zxp,zyp,zxxp,zxyp,zyyp
      complex *16 zpotm,zxm,zym,zxxm,zxym,zyym
      complex *16 eye,zeye,ztmp,z1,zfac,zj,zpot,zx,zxx
      data eye/(0.0d0,1.0d0)/
c     for calling finufft
      integer *8, allocatable :: null
      integer *8 mpt,ncoeff,iflag,ntrans,ier8
c
c----------------------------------------------------------------
c     This subroutine evaluates the potential and gradient
c     at target points due to image
c     sources in the north-south part by the plane wave expansion. 
c
c     This subroutine applies type 2 nufft1d to evaluate the potential 
c     at nleg Legendre nodes for each target, then uses interpolation to
c     evaluate the potential at the target.
c     It should be used when mterms is large
c      
c
c     INPUT PARAMETERS:
c     nleg : number of Legendre interpolation nodes along the y-direction
c     nd : number of FMMs
c     l : multipole order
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
c     pwn - complex *16(0:mterms,nd) planewave coefficients for the north part
c     pws - complex *16(0:mterms,nd) planewave coefficients for the south part
c     mterms - integer, order of planewave expansion
c
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c  
c     OUTPUT PARAMETERS:
c      
c     pot(nd,nt)   : (incremented) potential at the target locations
c     grad(nd,2,nt): (incremented) gradient at the target locations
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

      allocate(vals(nt,nfunper,nleg,nd))
      allocate(coeffs(-mterms:mterms,nfunper,nleg,nd),xs(nt))

      do ii= 1,nd
      do j = 1,nleg
        do mm = 1,mterms
           rfac = 2*pi*mm/d
           dtmp = exp(-rfac*ts(j))
           
           ztmp = pws(mm,ii)*dtmp
           zpotp = ztmp
           zxp = eye*rfac*ztmp
		   
           ztmp = pwn(mm,ii)/dtmp
           zpotm = ztmp
           zxm = -eye*rfac*ztmp

           ind = 0
           ind = ind+1
           coeffs(mm,ind,j,ii) = zpotp
           coeffs(-mm,ind,j,ii) = zpotm

           ind = ind+1
           coeffs(mm,ind,j,ii) = zxp
           coeffs(-mm,ind,j,ii) = zxm
        enddo
c     
      enddo
c	  
c     set the zeroth mode to 0	  
      do j = 1,nleg
         ind = 0
         ind = ind+1
         coeffs(0,ind,j,ii) = 0
         ind = ind+1
         coeffs(0,ind,j,ii) = 0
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
     1     coeffs,null,ier)
	 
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
            if (l.eq. 1) pot(ii,i) = pot(ii,i)
     1          +targ(2,i)*(pwn(0,ii)+pws(0,ii))

            zx = 0
            do j = 1,nleg
               zx = zx + c(j)*vals(i,2,j,ii)
            enddo
            grad(ii,1,i) = grad(ii,1,i)+zx
            grad(ii,2,i) = grad(ii,2,i)+zx*eye
            if (l.eq.1) grad(ii,2,i) = grad(ii,2,i)+pwn(0,ii)+pws(0,ii)
         enddo
      enddo
      
      return
      end
c
c
c
c
      subroutine l2dnorthsouthevalh_fast(nleg,eps,
     1    nd,l,cellpars,pwn,pws,mterms,
     2    nt,targ,pot,grad,hess)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 targ(2,nt)
      real *8, allocatable :: t(:), w(:), ts(:), lam(:), c(:), xs(:)
      complex *16, allocatable :: vals(:,:,:,:)
      complex *16, allocatable :: coeffs(:,:,:,:)
      complex *16 pwn(0:mterms,nd),pws(0:mterms,nd)
      complex *16 pot(nd,nt),grad(nd,2,nt),hess(nd,3,nt)
      complex *16 zpotp,zxp,zyp,zxxp,zxyp,zyyp
      complex *16 zpotm,zxm,zym,zxxm,zxym,zyym
      complex *16 eye,zeye,ztmp,z1,zfac,zj,zpot,zx,zxx
      data eye/(0.0d0,1.0d0)/
c     for calling finufft
      integer *8, allocatable :: null
      integer *8 mpt,ncoeff,iflag,ntrans,ier8
c
c----------------------------------------------------------------
c     This subroutine evaluates the potential, gradient, and hessian
c     at target points due to image
c     sources in the north-south part by the plane wave expansion. 
c
c     This subroutine applies type 2 nufft1d to evaluate the potential 
c     at nleg Legendre nodes for each target, then uses interpolation to
c     evaluate the potential at the target.
c     It should be used when mterms is large
c      
c
c     INPUT PARAMETERS:
c     nleg : number of Legendre interpolation nodes along the y-direction
c     nd : number of FMMs
c     l : multipole order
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
c     pwn - complex *16(0:mterms,nd) planewave coefficients for the north part
c     pws - complex *16(0:mterms,nd) planewave coefficients for the south part
c     mterms - integer, order of planewave expansion
c
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c  
c     OUTPUT PARAMETERS:
c      
c     pot(nd,nt)   : (incremented) potential at the target locations
c     grad(nd,2,nt): (incremented) gradient at the target locations
c     hess(nd,3,nt): (incremented) hessian at the target locations
c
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

      nfunper = 3

      allocate(vals(nt,nfunper,nleg,nd))
      allocate(coeffs(-mterms:mterms,nfunper,nleg,nd),xs(nt))

      do ii= 1,nd
      do j = 1,nleg
        do mm = 1,mterms
           rfac = 2*pi*mm/d
		   
           dtmp = exp(-rfac*ts(j))
           
           zpot = 0.0d0
           zx = 0.0d0
           zxx = 0.0d0
		   
           ztmp = pws(mm,ii)*dtmp
           
           zpotp = ztmp
           zxp = eye*rfac*ztmp
           zxxp = -rfac**2*ztmp
		   
		   		   
           ztmp = pwn(mm,ii)/dtmp
           
           zpotm = ztmp
           zxm = -eye*rfac*ztmp
           zxxm = -rfac**2*ztmp

           ind = 0
           ind = ind+1
           coeffs(mm,ind,j,ii) = zpotp
           coeffs(-mm,ind,j,ii) = zpotm

           ind = ind+1
           coeffs(mm,ind,j,ii) = zxp
           coeffs(-mm,ind,j,ii) = zxm

           ind = ind+1
           coeffs(mm,ind,j,ii) = zxxp
           coeffs(-mm,ind,j,ii) = zxxm
        enddo
c     
      enddo
c	  
c     set the zeroth mode to 0	  
      do j = 1,nleg
         ind = 0
         ind = ind+1
         coeffs(0,ind,j,ii) = 0

         ind = ind+1
         coeffs(0,ind,j,ii) = 0

         ind = ind+1
         coeffs(0,ind,j,ii) = 0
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
     1     coeffs,null,ier)
	 
c     interpolate
      do i = 1,nt
         yy = targ(2,i)
         call legbarycoefs(nleg,ts,lam,yy,c)
         do ii=1,nd
            ind = 0
            ind = ind+1
            zpot = 0
            do j = 1,nleg
               zpot = zpot + c(j)*vals(i,ind,j,ii)
            enddo
            pot(ii,i) = pot(ii,i)+zpot
            if (l.eq. 1) pot(ii,i) = pot(ii,i)
     1          +targ(2,i)*(pwn(0,ii)+pws(0,ii))

            ind = ind+1
            zx = 0
            do j = 1,nleg
               zx = zx + c(j)*vals(i,ind,j,ii)
            enddo
            grad(ii,1,i) = grad(ii,1,i)+zx
            grad(ii,2,i) = grad(ii,2,i)+zx*eye
            if (l.eq.1) grad(ii,2,i) = grad(ii,2,i)+pwn(0,ii)+pws(0,ii)

            ind = ind+1
            zxx = 0
            do j = 1,nleg
               zxx = zxx + c(j)*vals(i,ind,j,ii)
            enddo
            hess(ii,1,i) = hess(ii,1,i)+zxx
            hess(ii,2,i) = hess(ii,2,i)+zxx*eye
            hess(ii,3,i) = hess(ii,3,i)-zxx
         enddo
      enddo
      
      return
      end
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     form east-west
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      subroutine l2dformeastwest(nd,l,m0,cellpars,iper,nlam,rlambdas,
     1           pww,pwe,ns,sources,charge)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 sources(2,ns),rlambdas(nlam)
      complex *16 pww(nlam,nd),pwe(nlam,nd),charge(nd,ns)
      complex *16 eye,tt,ee,t0,zzz
      data eye/(0.0d0,1.0d0)/
c
c------------------------------------------------------------
c
c     This subroutine forms plane-wave expansion coefficients for 
c     the east-west part
c
c     input parameters:
c     nd - number of FMMs
c     l - multipole order
c     m0 - integer, index of initial unit cell count for east-west
c     cellpars(3)   : real *8 arrary containing the parameters specifying
c                     the geometry of the fundament unit cell
c                     The unit cell has the long side aligned along the x-axis
c                     cellpars(1) = d - the width of the cell
c                     cellpars(2) = eta - the height of the cell
c                     cellpars(3) = xi - the shear of the cell
c      
c                     In other words, the basis vectors are of the form
c                     e1 = d \hat{i}, e2 = xi \hat{i} + eta \hat{j}
c                     with d^2 >= xi^2+eta^2c     rlambda - quadrature nodes called by index
c     nlam - integer, number of quadrature nodes for discretizing the east-west part
c            integrals
c     lambdas - quadrature nodes 
c     ns - integer, number of sources
c     sources - real*8(2,ns) source locations
c     charge - complex *16(nd,ns) source strengths
c  
c     output parameters:
c     
c     pww - complex *16(nlam,nd) west planewave expansion coefficients
c     pwe - complex *16(nlam,nd) east planewave expansion coefficients
c
c---------------------------------------------------------------
c
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)

      call factorial(l-1,dfac)
      dml = (-1)**l

      do ind=1,nd
      do i=1,nlam
         rlambda=rlambdas(i)
         
         pwe(i,ind) = 0.0d0
         pww(i,ind) = 0.0d0
c
         if (iper.eq.2) then
            tt = exp(rlambda*(xi+eye*eta)/d)
            ee = 1.0d0+tt+1.0d0/tt
         elseif (iper.eq.1) then
            ee = 1
         endif
c      
         do j = 1,ns 
            t0 = exp(rlambda*(sources(1,j)+eye*sources(2,j))/d)
            
            pwe(i,ind) = pwe(i,ind) + charge(ind,j)/t0
            pww(i,ind) = pww(i,ind) + charge(ind,j)*t0
         enddo
c	  
c
         zzz = ee*(rlambda**(l-1))*exp(-m0*rlambda)
     1       /(1.0d0-exp(-rlambda))/d**l/dfac
         pwe(i,ind) = dml*zzz*pwe(i,ind)
c      
         pww(i,ind) = zzz*pww(i,ind)
      enddo
      enddo
c         
      return
      end
c
c
c
c
      subroutine l2dformeastwest_fast(nleg,eps,
     1    nd,l,m0,cellpars,iper,nlam,rlambdas,
     1    pww,pwe,ns,sources,charge)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 sources(2,ns),rlambdas(nlam)
      complex *16 pww(nlam,nd),pwe(nlam,nd),charge(nd,ns)
      complex *16 eye,tt,ee,t0,zzz
      real *8, allocatable :: t(:), w(:), ts(:), lam(:), cc(:,:), ys(:)
      real *8, allocatable :: sk(:)
      data eye/(0.0d0,1.0d0)/
      complex *16, allocatable :: charges(:,:,:), coeffs(:,:,:)

c     for calling finufft
      integer *8, allocatable :: null
      integer *8 mpt,ncoeff,iflag,ntrans,ier8
      
c
c------------------------------------------------------------
c
c     This subroutine forms plane-wave expansion coefficients for 
c     the east-west part
c
c     input parameters:
c     nd - number of FMMs
c     l - multipole order
c     m0 - integer, index of initial unit cell count for east-west
c     cellpars(3)   : real *8 arrary containing the parameters specifying
c                     the geometry of the fundament unit cell
c                     The unit cell has the long side aligned along the x-axis
c                     cellpars(1) = d - the width of the cell
c                     cellpars(2) = eta - the height of the cell
c                     cellpars(3) = xi - the shear of the cell
c      
c                     In other words, the basis vectors are of the form
c                     e1 = d \hat{i}, e2 = xi \hat{i} + eta \hat{j}
c                     with d^2 >= xi^2+eta^2c     rlambda - quadrature nodes called by index
c     nlam - integer, number of quadrature nodes for discretizing the east-west part
c            integrals
c     lambdas - quadrature nodes 
c     ns - integer, number of sources
c     sources - real*8(2,ns) source locations
c     charge - complex *16(nd,ns) source strengths
c  
c     output parameters:
c     
c     pww - complex *16(nlam,nd) west planewave expansion coefficients
c     pwe - complex *16(nlam,nd) east planewave expansion coefficients
c
c---------------------------------------------------------------
c
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)

      
      call factorial(l-1,dfac)
      dml = (-1)**l

      allocate(t(nleg),w(nleg),lam(nleg),ts(nleg))
      itype = 1
      call legeexps(itype,nleg,t,u,v,w)
      call legbarywts(nleg,t,w,lam)

      do i = 1,nleg
         ts(i) = (d+abs(xi))*t(i)/2
      enddo
      
c     prep for vectorized NUFFT call

      allocate(charges(ns,nleg,nd),cc(nleg,ns))
      allocate(coeffs(2*nlam,nleg,nd),ys(ns))
      allocate(sk(2*nlam))
      
c     compute interpolation coeffs

      do i = 1,ns
         xx = sources(1,i)
         call legbarycoefs(nleg,ts,lam,xx,cc(1,i))
      enddo
      
c     set up equivalent (anterpolated) charges

      do ind=1,nd
      do j = 1,nleg
      do i = 1,ns
         charges(i,j,ind) = charge(ind,i) * cc(j,i)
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
      ntrans = nleg*nd
      iflag = -1
      ncoeff = 2*nlam

cccc      call cpu_time(t1)
      call finufft1d3many(ntrans,mpt,ys,charges,iflag,eps,ncoeff,
     1     sk,coeffs,null,ier8)
      
      
      do ind=1,nd
      do i=1,nlam
         rlambda=rlambdas(i)
         
         pwe(i,ind) = 0.0d0
         pww(i,ind) = 0.0d0
c
         if (iper.eq.2) then
            tt = exp(rlambda*(xi+eye*eta)/d)
            ee = 1.0d0+tt+1.0d0/tt
         elseif (iper.eq.1) then
            ee = 1
         endif
c      
         do j = 1,nleg
            t0 = exp(rlambda*ts(j)/d)
            
            pwe(i,ind) = pwe(i,ind) + coeffs(i,j,ind)/t0
            pww(i,ind) = pww(i,ind) + coeffs(i+nlam,j,ind)*t0
         enddo
c	  
c
         zzz = ee*(rlambda**(l-1))*exp(-m0*rlambda)
     1       /(1.0d0-exp(-rlambda))/d**l/dfac
         pwe(i,ind) = dml*zzz*pwe(i,ind)
c      
         pww(i,ind) = zzz*pww(i,ind)
      enddo
      enddo
c         
      return
      end
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     eastwest eval p, g, h
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      subroutine l2deastwestevalp(nd,cellpars,pww,pwe,
     1    nquad,xnodes,weights,
     1    nt,targ,pot,grad,hess)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      complex *16 pww(nquad,nd),pwe(nquad,nd)
      real *8 xnodes(nquad),weights(nquad)
      real *8 targ(2,nt)
      complex *16 eye,zeye,zpot,ee,ztmp,z1,zw,ze
      complex *16 pot(nd,*)
      complex *16 zx,zy,zxx,zxy,zyy
      data eye/(0.0d0,1.0d0)/
c
c----------------------------------------------------------------
c     This subroutine evaluates the potential
c     at target points due to image
c     sources in the east-west part by the plane wave expansion. 
c
c     INPUT PARAMETERS:
c     nd : number of FMMs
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
c     pww - complex *16(nquad,nd) west planewave expansion coefficients
c     pwe - complex *16(nquad,nd) east planewave expansion coefficients
c
c     nquad - integer, number of quadrature nodes
c     xnodes - real*8(nquad), set of precomputed quadrature nodes
c     weights - real*8(nquad), set of precomputed quadrature weights
c
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c  
c     OUTPUT PARAMETERS:
c      
c     pot(nd,nt)   : (incremented) potential at target locations
c
c
c----------------------------------------------------------------------
c
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)
      
      do ind=1,nd
      do i = 1,nt
        z1 = 0.0d0
        do mm = 1,nquad
           rlambda = xnodes(mm)
           ee = exp( -rlambda*(targ(1,i)+eye*targ(2,i))/d )

           zw = weights(mm)*pww(mm,ind)*ee
           ze = weights(mm)*pwe(mm,ind)/ee
c         
           z1 = z1 + ze +zw
        enddo
c
        pot(ind,i) = pot(ind,i)+z1
      enddo
      enddo
c	  
      return
      end
c
c
c
c
c
      subroutine l2deastwestevalg(nd,cellpars,pww,pwe,
     1    nquad,xnodes,weights,
     1    nt,targ,pot,grad)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      complex *16 pww(nquad,nd),pwe(nquad,nd)
      real *8 xnodes(nquad),weights(nquad)
      real *8 targ(2,nt)
      complex *16 eye,zeye,zpot,ee,ztmp,z1,zw,ze
      complex *16 pot(nd,*),grad(nd,2,*)
      complex *16 zx,zy,zxx,zxy,zyy
      data eye/(0.0d0,1.0d0)/
c
c----------------------------------------------------------------
c     This subroutine evaluates the potential and gradient
c     at target points due to image
c     sources in the east-west part by the plane wave expansion. 
c
c     INPUT PARAMETERS:
c     nd : number of FMMs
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
c     pww - complex *16(nquad,nd) west planewave expansion coefficients
c     pwe - complex *16(nquad,nd) east planewave expansion coefficients
c
c     nquad - integer, number of quadrature nodes
c     xnodes - real*8(nquad), set of precomputed quadrature nodes
c     weights - real*8(nquad), set of precomputed quadrature weights
c
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c  
c     OUTPUT PARAMETERS:
c      
c     pot(nd,nt)   : (incremented) potential at target locations
c     grad(nd,2,nt): (incremented) gradient at target locations
c
c----------------------------------------------------------------------
c
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)
      
      do ind=1,nd
      do i = 1,nt
        z1 = 0.0d0
        zx = 0.0d0
        do mm = 1,nquad
           rlambda = xnodes(mm)
           ee = exp( -rlambda*(targ(1,i)+eye*targ(2,i))/d )

           zw = weights(mm)*pww(mm,ind)*ee
           ze = weights(mm)*pwe(mm,ind)/ee
c         
           z1 = z1 + ze +zw
           zx = zx + (ze-zw)*(rlambda/d)
        enddo
c
        pot(ind,i) = pot(ind,i)+z1

        grad(ind,1,i) = grad(ind,1,i)+zx
        grad(ind,2,i) = grad(ind,2,i)+zx*eye
      enddo
      enddo
c	  
      return
      end
c
c
c
c
c
      subroutine l2deastwestevalh(nd,cellpars,pww,pwe,
     1    nquad,xnodes,weights,
     1    nt,targ,pot,grad,hess)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      complex *16 pww(nquad,nd),pwe(nquad,nd)
      real *8 xnodes(nquad),weights(nquad)
      real *8 targ(2,nt)
      complex *16 eye,zeye,zpot,ee,ztmp,z1,zw,ze
      complex *16 pot(nd,*),grad(nd,2,*),hess(nd,3,*)
      complex *16 zx,zy,zxx,zxy,zyy
      data eye/(0.0d0,1.0d0)/
c
c----------------------------------------------------------------
c     This subroutine evaluates the potential, gradient, and hessian
c     at target points due to image
c     sources in the east-west part by the plane wave expansion. 
c
c     INPUT PARAMETERS:
c     nd : number of FMMs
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
c     pww - complex *16(nquad,nd) west planewave expansion coefficients
c     pwe - complex *16(nquad,nd) east planewave expansion coefficients
c
c     nquad - integer, number of quadrature nodes
c     xnodes - real*8(nquad), set of precomputed quadrature nodes
c     weights - real*8(nquad), set of precomputed quadrature weights
c
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c  
c     OUTPUT PARAMETERS:
c      
c     pot(nd,nt)   : (incremented) potential at target locations
c     grad(nd,2,nt): (incremented) gradient at target locations
c     hess(nd,3,nt): (incremented) hessian at target locations
c
c----------------------------------------------------------------------
c
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)
      
      do ind=1,nd
      do i = 1,nt
        z1 = 0.0d0
        zx = 0.0d0
        zxx = 0.0d0
        do mm = 1,nquad
           rlambda = xnodes(mm)
c		 
           ee = exp( -rlambda*(targ(1,i)+eye*targ(2,i))/d )
           zw = weights(mm)*pww(mm,ind)*ee
           ze = weights(mm)*pwe(mm,ind)/ee
c         
           z1 = z1 + ze +zw
           zx = zx + (ze-zw)*(rlambda/d)
           zxx = zxx + (ze+zw)*(rlambda/d)**2
        enddo
c
        pot(ind,i) = pot(ind,i)+z1

        grad(ind,1,i) = grad(ind,1,i)+zx
        grad(ind,2,i) = grad(ind,2,i)+zx*eye

        hess(ind,1,i) = hess(ind,1,i)+zxx
        hess(ind,2,i) = hess(ind,2,i)+zxx*eye
        hess(ind,3,i) = hess(ind,3,i)-zxx
      enddo
      enddo
c	  
      return
      end
c
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     fast eastwest eval p, g, h via nufft
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c
c
c
c
      subroutine l2deastwestevalp_fast(nleg,eps,nd,cellpars,pww,pwe,
     1    nquad,xnodes,weights,
     1    nt,targ,pot)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      complex *16 pww(nquad,nd),pwe(nquad,nd)
      real *8 xnodes(nquad),weights(nquad)
      real *8 targ(2,nt)
      complex *16 eye,zeye,zpot,ztmp,z1,zw,ze
      complex *16 pot(nd,*)
      complex *16 zx,zxx
      real *8, allocatable :: t(:), w(:), ts(:), lam(:), c(:), ys(:)
      real *8, allocatable :: rlam(:)
      complex *16, allocatable :: vals(:,:,:), coeffs(:,:,:)
      data eye/(0.0d0,1.0d0)/
c     for calling finufft
      integer *8, allocatable :: null
      integer *8 mpt,ncoeff,iflag,ntrans,ier8
c
c----------------------------------------------------------------
c     This subroutine evaluates the potential, gradient, and hessian
c     at target points due to image
c     sources in the east-west part by the plane wave expansion. 
c
c     INPUT PARAMETERS:
c     nd : number of FMMs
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
c     pww - complex *16(nquad,nd) west planewave expansion coefficients
c     pwe - complex *16(nquad,nd) east planewave expansion coefficients
c
c     nquad - integer, number of quadrature nodes
c     xnodes - real*8(nquad), set of precomputed quadrature nodes
c     weights - real*8(nquad), set of precomputed quadrature weights
c
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c  
c     OUTPUT PARAMETERS:
c      
c     pot(nd,nt)   : (incremented) potential at target locations
c
c----------------------------------------------------------------------
c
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

c		       
      do ii=1,nd
      do j = 1,nleg
        do mm = 1,nquad
           rlambda = xnodes(mm)/d
           rlambda2 = rlambda**2
c		 
           dexpx = exp(rlambda*ts(j))
c         
           coeffs(mm,j,ii) = weights(mm)*pwe(mm,ii)*dexpx
           coeffs(mm+nquad,j,ii) = weights(mm)*pww(mm,ii)/dexpx
        enddo
      enddo
      enddo
c
c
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
      subroutine l2deastwestevalg_fast(nleg,eps,nd,cellpars,pww,pwe,
     1    nquad,xnodes,weights,
     1    nt,targ,pot,grad)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      complex *16 pww(nquad,nd),pwe(nquad,nd)
      real *8 xnodes(nquad),weights(nquad)
      real *8 targ(2,nt)
      complex *16 eye,zeye,zpot,ztmp,z1,zw,ze
      complex *16 pot(nd,*),grad(nd,2,*)
      complex *16 zx,zxx
      real *8, allocatable :: t(:), w(:), ts(:), lam(:), c(:), ys(:)
      real *8, allocatable :: rlam(:)
      complex *16, allocatable :: vals(:,:,:,:), coeffs(:,:,:,:)
      data eye/(0.0d0,1.0d0)/
c     for calling finufft
      integer *8, allocatable :: null
      integer *8 mpt,ncoeff,iflag,ntrans,ier8
c
c----------------------------------------------------------------
c     This subroutine evaluates the potential, gradient, and hessian
c     at target points due to image
c     sources in the east-west part by the plane wave expansion. 
c
c     INPUT PARAMETERS:
c     nd : number of FMMs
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
c     pww - complex *16(nquad,nd) west planewave expansion coefficients
c     pwe - complex *16(nquad,nd) east planewave expansion coefficients
c
c     nquad - integer, number of quadrature nodes
c     xnodes - real*8(nquad), set of precomputed quadrature nodes
c     weights - real*8(nquad), set of precomputed quadrature weights
c
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c  
c     OUTPUT PARAMETERS:
c      
c     pot(nd,nt)   : (incremented) potential at target locations
c     grad(nd,2,nt): (incremented) gradient at target locations
c     hess(nd,3,nt): (incremented) hessian at target locations
c
c----------------------------------------------------------------------
c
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
      nfunper = nfunper+1

      allocate(vals(nt,nfunper,nleg,nd),
     1     coeffs(2*nquad,nfunper,nleg,nd),ys(nt))
      allocate(rlam(2*nquad))
      
      do i=1,nquad
         rlam(i)=xnodes(i)
         rlam(i+nquad)=-xnodes(i)
      enddo

c		       
      do ii=1,nd
      do j = 1,nleg
        do mm = 1,nquad
           rlambda = xnodes(mm)/d
           rlambda2 = rlambda**2
c		 
           dexpx = exp(rlambda*ts(j))

           ze = weights(mm)*pwe(mm,ii)*dexpx
           zw = weights(mm)*pww(mm,ii)/dexpx
c         
           ind = 0
           ind = ind+1
           coeffs(mm,ind,j,ii) = ze
           coeffs(mm+nquad,ind,j,ii) = zw

           ind = ind+1
           coeffs(mm,ind,j,ii) = ze*rlambda
           coeffs(mm+nquad,ind,j,ii) = -zw*rlambda
        enddo
      enddo
      enddo
c
c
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
            do j = 1,nleg
               zx = zx + c(j)*vals(i,2,j,ii)
            enddo

            grad(ii,1,i) = grad(ii,1,i)+zx
            grad(ii,2,i) = grad(ii,2,i)+zx*eye
         enddo
      enddo
      
      return
      end
c
c
c
c
      subroutine l2deastwestevalh_fast(nleg,eps,nd,cellpars,pww,pwe,
     1    nquad,xnodes,weights,
     1    nt,targ,pot,grad,hess)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      complex *16 pww(nquad,nd),pwe(nquad,nd)
      real *8 xnodes(nquad),weights(nquad)
      real *8 targ(2,nt)
      complex *16 eye,zeye,zpot,ztmp,z1,zw,ze
      complex *16 pot(nd,*),grad(nd,2,*),hess(nd,3,*)
      complex *16 zx,zxx
      real *8, allocatable :: t(:), w(:), ts(:), lam(:), c(:), ys(:)
      real *8, allocatable :: rlam(:)
      complex *16, allocatable :: vals(:,:,:,:), coeffs(:,:,:,:)
      data eye/(0.0d0,1.0d0)/
c     for calling finufft
      integer *8, allocatable :: null
      integer *8 mpt,ncoeff,iflag,ntrans,ier8
c
c----------------------------------------------------------------
c     This subroutine evaluates the potential, gradient, and hessian
c     at target points due to image
c     sources in the east-west part by the plane wave expansion. 
c
c     INPUT PARAMETERS:
c     nd : number of FMMs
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
c     pww - complex *16(nquad,nd) west planewave expansion coefficients
c     pwe - complex *16(nquad,nd) east planewave expansion coefficients
c
c     nquad - integer, number of quadrature nodes
c     xnodes - real*8(nquad), set of precomputed quadrature nodes
c     weights - real*8(nquad), set of precomputed quadrature weights
c
c     nt - integer, number of targets
c     targ - real*8(2,nt) targets locations
c  
c     OUTPUT PARAMETERS:
c      
c     pot(nd,nt)   : (incremented) potential at target locations
c     grad(nd,2,nt): (incremented) gradient at target locations
c     hess(nd,3,nt): (incremented) hessian at target locations
c
c----------------------------------------------------------------------
c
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
      nfunper = nfunper+1
      nfunper = nfunper+1

      allocate(vals(nt,nfunper,nleg,nd),
     1     coeffs(2*nquad,nfunper,nleg,nd),ys(nt))
      allocate(rlam(2*nquad))
      
      do i=1,nquad
         rlam(i)=xnodes(i)
         rlam(i+nquad)=-xnodes(i)
      enddo

c		       
      do ii=1,nd
      do j = 1,nleg
        do mm = 1,nquad
           rlambda = xnodes(mm)/d
           rlambda2 = rlambda**2
c		 
           dexpx = exp(rlambda*ts(j))

           ze = weights(mm)*pwe(mm,ii)*dexpx
           zw = weights(mm)*pww(mm,ii)/dexpx
c         
           ind = 0
           ind = ind+1
           coeffs(mm,ind,j,ii) = ze
           coeffs(mm+nquad,ind,j,ii) = zw

           ind = ind+1
           coeffs(mm,ind,j,ii) = ze*rlambda
           coeffs(mm+nquad,ind,j,ii) = -zw*rlambda
          
           ind = ind+1
           coeffs(mm,ind,j,ii) = ze*rlambda2
           coeffs(mm+nquad,ind,j,ii) = zw*rlambda2
        enddo
      enddo
      enddo
c
c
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
            do j = 1,nleg
               zx = zx + c(j)*vals(i,2,j,ii)
            enddo

            grad(ii,1,i) = grad(ii,1,i)+zx
            grad(ii,2,i) = grad(ii,2,i)+zx*eye
            
            zxx = 0
            do j = 1,nleg
               zxx = zxx + c(j)*vals(i,3,j,ii)
            enddo

            hess(ii,1,i) = hess(ii,1,i)+zxx
            hess(ii,2,i) = hess(ii,2,i)+zxx*eye
            hess(ii,3,i) = hess(ii,3,i)-zxx
         enddo
      enddo
      
      return
      end
c
c
c
c
      subroutine factorial(n,dfac)
      implicit real *8 (a-h,o-z)
c	  
      dfac = 1.0d0
      do k = 2,n
         dfac = dfac * k
      enddo
      
      return
      end
c
c
c
c
