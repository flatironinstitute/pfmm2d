c
c     $Revision:$
c     Last modified by Shidong Jiang on 08/25/2021
c
c     Note: all eval subroutines simply add the computation to
c     the output arguments. The user is responsible for proper 
c     initialization of the output arguments.
c
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     This is the end of the debugging code and the beginning 
c     of the planewave expansion for 2d Logarithmic kernel routines
c
c     This file contains subroutines for evaluating various parts
c     of the periodizing operator for the logarithmic potential
c     in two dimensions.
c
c     That is, it computes the potential (plus gradient and the hessian)
c
c     P(t_i) = \sum_m \sum_n charge(j) \log|t_i-s_j-m e_1-n e_2|,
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
c
c    This file contains a set of subroutines for the handling 
c    of planewave expansions. It contains the following subroutines that are 
c    user-callable. Following is a brief description of these 
c    subroutines.
c
c     logformnorthsouth - form the plane-wave expansion for the north-south part
c                         source to plane wave
c     logformnorthsouth_fast - form the plane-wave expansion for the north-south part
c                              using anterpolation and type 1 nufft1d
c                         
c     lognorthsouthevalp - evaluate the plane-wave expansion for the north-south part
c                          at targets, potential only
c     lognorthsouthevalg - evaluate the plane-wave expansion for the north-south part
c                          at targets, potential + gradient
c     lognorthsouthevalh - evaluate the plane-wave expansion for the north-south part
c                          at targets, potential + gradient + hessian
c
c     lognorthsouthevalp_fast - evaluate the plane-wave expansion for the north-south part
c                               at targets using interpolation and type 2 nufft1d,
c                               potential only
c     lognorthsouthevalg_fast - evaluate the plane-wave expansion for the north-south part
c                               at targets using interpolation and type 2 nufft1d,
c                               potential + gradient
c     lognorthsouthevalh_fast - evaluate the plane-wave expansion for the north-south part
c                               at targets using interpolation and type 2 nufft1d,
c                               potential + gradient + hessian
c
c     logformeastwest - form the plane-wave expansion for the east-west part
c                       source to plane wave
c
c     logeastwestevalp - evaluate the plane-wave expansion for the east-west part
c                        at targets, potential only
c     logeastwestevalg - evaluate the plane-wave expansion for the east-west part
c                        at targets, potential + gradient
c     logeastwestevalh - evaluate the plane-wave expansion for the east-west part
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

      subroutine logformnorthsouth(nd,cellpars,pwn,pws,mterms,
     1           ns,sources,charge)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 sources(2,ns)
      complex *16 pwn(-mterms:mterms,nd),pws(-mterms:mterms,nd)
      complex *16 charge(nd,ns)
      complex *16 eye,zfac,zj,tmp,ztmp,zm
      real *8, allocatable :: dexpy(:,:)
      complex *16, allocatable :: zexpx(:,:),zws(:)
      data eye/(0.0d0,1.0d0)/
c
c---------------------------------------------------------------------
c     This subroutine returns plane-wave expansion coefficients pwn and pws
c     due to ns sources for the north-south part.
c
c     input parameters:
c     nd : number of FMMs 
c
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
c     charge - complex *16(nd,ns) source strengths
c     mterms - integer, order of planewave expansion
c  
c     output parameters:
c     
c     pwn - complex *16(-mterms:mterms,nd) planewave expansion coefficients for the north part
c     pws - complex *16(-mterms:mterms,nd) planewave expansion coefficients for the south part
c    
c---------------------------------------------------------------------
c
      pi = 4.0d0*datan(1.0d0)
      
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)
      
      allocate(zexpx(-mterms:mterms,ns))
      allocate(dexpy(-mterms:mterms,ns))
      allocate(zws(-mterms:mterms))
      
      a0=2*pi/d
      do j=1,ns
         dtmp=exp(-a0*sources(2,j))
         qy = dtmp
         do i=1,mterms
            dexpy(i,j) = qy
            qy = qy*dtmp
         enddo
         do i=-mterms,-1
            dexpy(i,j)=dexpy(-i,j)
         enddo
      enddo
      
      do j = 1,ns
         ztmp = exp(-eye*a0*sources(1,j))
         zm = ztmp
         do mm = 1,mterms
            zexpx(mm,j) = zm
            zexpx(-mm,j) = conjg(zm)
            zm = zm*ztmp
         enddo
      enddo

      ztmp = exp(-(a0*(eta+eye*xi)))
      zws(1)=ztmp
      do i=2,mterms
         zws(i)=zws(i-1)*ztmp
      enddo
      do i=-mterms,-1
         zws(i)=conjg(zws(-i))
      enddo

      
      do ind=1,nd
      do mm = -mterms,mterms
         if (mm .ne. 0) then
            pwn(mm,ind) = 0.0d0
            pws(mm,ind) = 0.0d0
            do j = 1,ns
               zj = charge(ind,j)*zexpx(mm,j)
			
               pwn(mm,ind) = pwn(mm,ind) + zj*dexpy(mm,j)
               pws(mm,ind) = pws(mm,ind) + zj/dexpy(mm,j)
            enddo
c
            tmp = zws(mm)
            tmp = -tmp*tmp/(1-tmp)/abs(mm*2.0d0)
          
            pwn(mm,ind) = pwn(mm,ind)*tmp
            pws(mm,ind) = pws(mm,ind)*conjg(tmp)
         endif
      enddo
      enddo
c
      do ind=1,nd
      pwn(0,ind) = 0.0d0
      pws(0,ind) = 0.0d0
      do j=1,ns
         ztmp = charge(ind,j)*sources(2,j)
         pwn(0,ind)=pwn(0,ind)+ztmp
         pws(0,ind)=pws(0,ind)+ztmp
      enddo
      dtmp=pi/d/eta
      pwn(0,ind)=pwn(0,ind)*dtmp
      pws(0,ind)=pws(0,ind)*dtmp
      enddo
c
      return
      end
c
c
c
c
      subroutine logformnorthsouth_fast(nleg,eps,nd,cellpars,pwn,pws,
     1           mterms,ns,sources,charge)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 sources(2,ns), u, v
      complex *16 pwn(-mterms:mterms,nd),pws(-mterms:mterms,nd)
      complex *16 charge(nd,ns)
      complex *16 eye,zeye,zfac,cfac,tmp,ztmp
      complex *16, allocatable :: charges(:,:,:), coeffs(:,:,:)
      real *8, allocatable :: t(:), w(:), ts(:), lam(:), cc(:,:), xs(:)
      real *8, allocatable :: dexpt(:,:)
      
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
c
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
c     charge - complex *16(nd,ns) source strengths
c     mterms - integer, order of planewave expansion
c  
c     output parameters:
c     
c     pwn - complex *16(-mterms:mterms,nd) planewave expansion coefficients for the north part
c     pws - complex *16(-mterms:mterms,nd) planewave expansion coefficients for the south part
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

      allocate(charges(ns,nleg,nd),cc(nleg,ns),
     1     coeffs(-mterms:mterms,nleg,nd),xs(ns))

c     get denominators for interpolation coeffs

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

      a0=2*pi/d
      do i = 1,ns
         xx = sources(1,i)
         if (xx .gt. d/2) xx = xx-d
         if (xx .lt. -d/2) xx = xx+d
         xs(i) = xx*a0
      enddo

      mpt = ns
      ntrans = nleg*nd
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

      
      allocate(dexpt(mterms,nleg))
      do j=1,nleg
         dtmp = exp(-a0*ts(j))
         qt = dtmp
         do mm=1,mterms
            dexpt(mm,j)=qt
            qt=qt*dtmp
         enddo
      enddo

      
      do ind=1,nd
      do mm = -mterms,mterms
        if (mm .ne. 0) then
          alpha = mm*a0
          rfac = abs(alpha)

          do j = 1,nleg
             pwn(mm,ind) = pwn(mm,ind)
     1           + coeffs(mm,j,ind)*dexpt(abs(mm),j)
             pws(mm,ind) = pws(mm,ind)
     1           + coeffs(mm,j,ind)/dexpt(abs(mm),j)
          enddo
c
          tmp = exp(-(rfac*eta+eye*alpha*xi))
          tmp = -tmp*tmp/(1-tmp)/abs(mm*2.0d0)
          
          pwn(mm,ind) = pwn(mm,ind)*tmp
          pws(mm,ind) = pws(mm,ind)*conjg(tmp)
        endif
      enddo
      enddo
c
      do ind=1,nd
      pwn(0,ind) = 0.0d0
      pws(0,ind) = 0.0d0
      do j=1,ns
         ztmp = charge(ind,j)*sources(2,j)
         pwn(0,ind)=pwn(0,ind)+ztmp
         pws(0,ind)=pws(0,ind)+ztmp
      enddo
      dtmp=pi/d/eta
      pwn(0,ind)=pwn(0,ind)*dtmp
      pws(0,ind)=pws(0,ind)*dtmp
      enddo
c
      return
      end
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     northsouth eval p, g (p+g), h (p+g+h) 
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      subroutine lognorthsouthevalp(nd,cellpars,pwn,pws,mterms,
     1    nt,targ,pot)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 targ(2,nt)
      complex *16 pwn(-mterms:mterms,nd),pws(-mterms:mterms,nd)
      complex *16 pot(nd,*)
      complex *16 z1,zx,zy,zxx,zxy,zyy,zi
      complex *16 eye,zn,zs,zp,zm,ztmp
      real *8, allocatable :: dexpy(:,:)
      complex *16, allocatable :: zexpx(:,:)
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
c     pwn - complex *16(-mterms:mterms,nd) planewave coefficients for the north part
c     pws - complex *16(-mterms:mterms,nd) planewave coefficients for the south part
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
      
      allocate(zexpx(-mterms:mterms,nt))
      allocate(dexpy(-mterms:mterms,nt))
      
      a0=2*pi/d
      do j=1,nt
         dtmp=exp(a0*targ(2,j))
         qy = dtmp
         do i=1,mterms
            dexpy(i,j) = qy
            qy = qy*dtmp
         enddo
         do i=-mterms,-1
            dexpy(i,j)=dexpy(-i,j)
         enddo
      enddo
      
      do j = 1,nt
         ztmp = exp(eye*a0*targ(1,j))
         zm = ztmp
         do mm = 1,mterms
            zexpx(mm,j) = zm
            zexpx(-mm,j) = conjg(zm)
            zm = zm*ztmp
         enddo
      enddo

      do i = 1,nt
      do ind=1,nd
        z1 = 0.0d0
        do mm = -mterms,mterms
           if (mm .ne. 0) then
              z1 = z1 + zexpx(mm,i)*(pwn(mm,ind)*dexpy(mm,i)
     1                              +pws(mm,ind)/dexpy(mm,i))
           endif
        enddo
c
        pot(ind,i) = pot(ind,i)+z1+targ(2,i)*(pws(0,ind)+pwn(0,ind))
      enddo
      enddo
      
      return
      end
c      
c      
c      
c      
      subroutine lognorthsouthevalg(nd,cellpars,pwn,pws,mterms,
     1    nt,targ,pot,grad)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 targ(2,nt)
      complex *16 pwn(-mterms:mterms,nd),pws(-mterms:mterms,nd)
      complex *16 pot(nd,*),grad(nd,2,*)
      complex *16 z1,zx,zy,zxx,zxy,zyy,zi
      complex *16 eye,zn,zs,zp,zm,ztmp
      real *8, allocatable :: dexpy(:,:)
      complex *16, allocatable :: zexpx(:,:)
      data eye/(0.0d0,1.0d0)/
c
c----------------------------------------------------------------
c     This subroutine evaluates the potential and gradient
c     at target points due to image
c     sources in the north-south part by the plane wave expansion. 
c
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
c     pwn - complex *16(-mterms:mterms,nd) planewave coefficients for the north part
c     pws - complex *16(-mterms:mterms,nd) planewave coefficients for the south part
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
      
      allocate(zexpx(-mterms:mterms,nt))
      allocate(dexpy(-mterms:mterms,nt))
      
      a0=2*pi/d
      do j=1,nt
         dtmp=exp(a0*targ(2,j))
         qy = dtmp
         do i=1,mterms
            dexpy(i,j) = qy
            qy = qy*dtmp
         enddo
         do i=-mterms,-1
            dexpy(i,j)=dexpy(-i,j)
         enddo
      enddo
      
      do j = 1,nt
         ztmp = exp(eye*a0*targ(1,j))
         zm = ztmp
         do mm = 1,mterms
            zexpx(mm,j) = zm
            zexpx(-mm,j) = conjg(zm)
            zm = zm*ztmp
         enddo
      enddo

      do i = 1,nt
      do ind=1,nd
  
        z1 = 0.0d0
        
        zx = 0.0d0
        zy = 0.0d0
		
        do mm = -mterms,mterms
           if (mm .ne. 0) then
              alpha = mm*a0
              rfac = abs(alpha)
              
              zs = pws(mm,ind)*zexpx(mm,i)/dexpy(mm,i)
              zn = pwn(mm,ind)*zexpx(mm,i)*dexpy(mm,i)
              
              zp = zs+zn
              zm = zs-zn

              z1 = z1 + zp
 
              zx = zx + eye*alpha*zp
              zy = zy - rfac*zm
           endif
        enddo

c
        pot(ind,i) = pot(ind,i)+z1+targ(2,i)*(pws(0,ind)+pwn(0,ind))

        grad(ind,1,i) = grad(ind,1,i)+zx
        grad(ind,2,i) = grad(ind,2,i)+zy+pws(0,ind)+pwn(0,ind)
      enddo
      enddo
      
      return
      end
c      
c      
c      
c      
      subroutine lognorthsouthevalh(nd,cellpars,pwn,pws,mterms,
     1    nt,targ,pot,grad,hess)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 targ(2,nt)
      complex *16 pwn(-mterms:mterms,nd),pws(-mterms:mterms,nd)
      complex *16 pot(nd,*),grad(nd,2,*),hess(nd,3,*)
      complex *16 z1,zx,zy,zxx,zxy,zyy,zi
      complex *16 eye,zn,zs,zp,zm,ztmp
      real *8, allocatable :: dexpy(:,:)
      complex *16, allocatable :: zexpx(:,:)
      data eye/(0.0d0,1.0d0)/
c
c
c----------------------------------------------------------------
c     This subroutine evaluates the potential, gradient and hessian
c     at target points due to image
c     sources in the north-south part by the plane wave expansion. 
c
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
c     pwn - complex *16(-mterms:mterms,nd) planewave coefficients for the north part
c     pws - complex *16(-mterms:mterms,nd) planewave coefficients for the south part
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
      
      allocate(zexpx(-mterms:mterms,nt))
      allocate(dexpy(-mterms:mterms,nt))
      
      a0=2*pi/d
      do j=1,nt
         dtmp=exp(a0*targ(2,j))
         qy = dtmp
         do i=1,mterms
            dexpy(i,j) = qy
            qy = qy*dtmp
         enddo
         do i=-mterms,-1
            dexpy(i,j)=dexpy(-i,j)
         enddo
      enddo
      
      do j = 1,nt
         ztmp = exp(eye*a0*targ(1,j))
         zm = ztmp
         do mm = 1,mterms
            zexpx(mm,j) = zm
            zexpx(-mm,j) = conjg(zm)
            zm = zm*ztmp
         enddo
      enddo

      do i = 1,nt
      do ind=1,nd
  
        z1 = 0.0d0
        
        zx = 0.0d0
        zy = 0.0d0
  
        zxx = 0.0d0
        zxy = 0.0d0
		
        do mm = -mterms,mterms
           if (mm .ne. 0) then
              alpha = mm*a0
              rfac = abs(alpha)
              
              zs = pws(mm,ind)*zexpx(mm,i)/dexpy(mm,i)
              zn = pwn(mm,ind)*zexpx(mm,i)*dexpy(mm,i)
              
              zp = zs+zn
              zm = zs-zn

              z1 = z1 + zp
 
              zx = zx + eye*alpha*zp
              zy = zy - rfac*zm
  
              zxx = zxx - alpha**2*zp
              zxy = zxy - rfac*eye*alpha*zm
           endif
        enddo

c
        pot(ind,i) = pot(ind,i)+z1+targ(2,i)*(pws(0,ind)+pwn(0,ind))

        grad(ind,1,i) = grad(ind,1,i)+zx
        grad(ind,2,i) = grad(ind,2,i)+zy+pws(0,ind)+pwn(0,ind)

        hess(ind,1,i) = hess(ind,1,i)+zxx
        hess(ind,2,i) = hess(ind,2,i)+zxy
        hess(ind,3,i) = hess(ind,3,i)-zxx
      enddo
      enddo
      
      return
      end
c      
c      
c      
c      
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     northsouth eval_fast p, g (p+g), h (p+g+h) 
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      subroutine lognorthsouthevalp_fast(nleg,eps,nd,cellpars,
     1    pwn,pws,mterms,nt,targ,pot)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 targ(2,nt)
      real *8, allocatable :: t(:), w(:), ts(:), lam(:), c(:), xs(:)
      complex *16, allocatable :: vals(:,:,:)
      complex *16, allocatable :: coeffs(:,:,:)
      complex *16 pwn(-mterms:mterms,nd),pws(-mterms:mterms,nd)
      complex *16 pot(nd,nt)
      complex *16 zpot,zx,zy,zxx,zxy,zyy
      complex *16 zpotp,zxp,zyp,zxxp,zxyp,zyyp
      complex *16 zpotm,zxm,zym,zxxm,zxym,zyym
      complex *16 eye,zeye,ztmp,z1,zfac,zj,zs,zn,zp,zm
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
c     pwn - complex *16(-mterms:mterms,nd) planewave coefficients for the north part
c     pws - complex *16(-mterms:mterms,nd) planewave coefficients for the south part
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

      allocate(vals(nt,nleg,nd),
     1     coeffs(-mterms:mterms,nleg,nd),xs(nt))
c
      do j = 1,nleg
        do mm = -mterms,mterms
          
           if (mm .ne. 0) then
              alpha = 2*pi*mm/d
              rfac = abs(alpha)
              dtmp = exp(-rfac*ts(j))
c
              do ii= 1,nd
                 coeffs(mm,j,ii) = pwn(mm,ii)/dtmp + pws(mm,ii)*dtmp
              enddo
           endif	              
c					  	   
        enddo
      enddo
c
c     set the zeroth mode to 0	
c
      do ii= 1,nd
      do j = 1,nleg
         coeffs(0,j,ii) = 0
      enddo
      enddo
c
c     make x locations suitable for fft call using periodicity
c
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

         do ii= 1,nd
            zpot = 0
            do j = 1,nleg
               zpot = zpot + c(j)*vals(i,j,ii)
            enddo
            pot(ii,i)=pot(ii,i)+zpot+targ(2,i)*(pwn(0,ii)+pws(0,ii))
         enddo
      enddo
      
      return
      end
c	  
c
c
c
      subroutine lognorthsouthevalg_fast(nleg,eps,nd,cellpars,
     1    pwn,pws,mterms,nt,targ,pot,grad)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 targ(2,nt)
      real *8, allocatable :: t(:), w(:), ts(:), lam(:), c(:), xs(:)
      complex *16, allocatable :: vals(:,:,:,:)
      complex *16, allocatable :: coeffs(:,:,:,:)
      complex *16 pwn(-mterms:mterms,nd),pws(-mterms:mterms,nd)
      complex *16 pot(nd,nt),grad(nd,2,nt)
      complex *16 zpot,zx,zy,zxx,zxy,zyy
      complex *16 zpotp,zxp,zyp,zxxp,zxyp,zyyp
      complex *16 zpotm,zxm,zym,zxxm,zxym,zyym
      complex *16 eye,zeye,ztmp,z1,zfac,zj,zs,zn,zp,zm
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
c     pwn - complex *16(-mterms:mterms,nd) planewave coefficients for the north part
c     pws - complex *16(-mterms:mterms,nd) planewave coefficients for the south part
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

      nfunper = 3

      allocate(vals(nt,nfunper,nleg,nd),
     1     coeffs(-mterms:mterms,nfunper,nleg,nd),xs(nt))
c
      do ii= 1,nd
      do j = 1,nleg
        do mm = -mterms,mterms
           if (mm .ne. 0) then
              z1 = 0.0d0
        
              zx = 0.0d0
              zy = 0.0d0
c			  
              alpha = 2*pi*mm/d
              rfac = abs(alpha)
			  
              dtmp = exp(-rfac*ts(j))
	
              zs = pws(mm,ii)*dtmp
              zn = pwn(mm,ii)/dtmp
              zp = zs+zn
              zm = zs-zn
              
              z1 = z1 + zp
 
              zx = zx + eye*alpha*zp
              zy = zy - rfac*zm
c
              ind = 0
              ind = ind+1
              coeffs(mm,ind,j,ii) = z1

              ind = ind+1
              coeffs(mm,ind,j,ii) = zx
              ind = ind+1
              coeffs(mm,ind,j,ii) = zy
           endif	              
        enddo
      enddo
      enddo
c
c     set the zeroth mode to 0	
c
      do ii= 1,nd
      do j = 1,nleg
         do ind=1,3
            coeffs(0,ind,j,ii) = 0
         enddo
      enddo
      enddo
c
c     make x locations suitable for fft call using periodicity
c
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

         do ii= 1,nd
            ind = 0
            ind = ind+1
            zpot = 0
            do j = 1,nleg
               zpot = zpot + c(j)*vals(i,ind,j,ii)
            enddo
            pot(ii,i)=pot(ii,i)+zpot+targ(2,i)*(pwn(0,ii)+pws(0,ii))

            ind = ind+1
            zx = 0
            zy = 0
            do j = 1,nleg
               zx = zx + c(j)*vals(i,ind,j,ii)
               zy = zy + c(j)*vals(i,ind+1,j,ii)
            enddo
            ind = ind+1
            grad(ii,1,i) = grad(ii,1,i) + zx
            grad(ii,2,i) = grad(ii,2,i) + zy +pwn(0,ii)+pws(0,ii)
         enddo
      enddo
      
      return
      end
c	  
c
c
c
      subroutine lognorthsouthevalh_fast(nleg,eps,nd,cellpars,
     1    pwn,pws,mterms,nt,targ,pot,grad,hess)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 targ(2,nt)
      real *8, allocatable :: t(:), w(:), ts(:), lam(:), c(:), xs(:)
      complex *16, allocatable :: vals(:,:,:,:)
      complex *16, allocatable :: coeffs(:,:,:,:)
      complex *16 pwn(-mterms:mterms,nd),pws(-mterms:mterms,nd)
      complex *16 pot(nd,nt),grad(nd,2,nt),hess(nd,3,nt)
      complex *16 zpot,zx,zy,zxx,zxy,zyy
      complex *16 zpotp,zxp,zyp,zxxp,zxyp,zyyp
      complex *16 zpotm,zxm,zym,zxxm,zxym,zyym
      complex *16 eye,zeye,ztmp,z1,zfac,zj,zs,zn,zp,zm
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
c     pwn - complex *16(-mterms:mterms,nd) planewave coefficients for the north part
c     pws - complex *16(-mterms:mterms,nd) planewave coefficients for the south part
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

      nfunper = 5

      allocate(vals(nt,nfunper,nleg,nd),
     1     coeffs(-mterms:mterms,nfunper,nleg,nd),xs(nt))
c
      do ii= 1,nd
      do j = 1,nleg
        do mm = -mterms,mterms
           if (mm .ne. 0) then
              z1 = 0.0d0
        
              zx = 0.0d0
              zy = 0.0d0
  
              zxx = 0.0d0
              zxy = 0.0d0
c			  
              alpha = 2*pi*mm/d
              rfac = abs(alpha)
			  
              dtmp = exp(-rfac*ts(j))
	
              zs = pws(mm,ii)*dtmp
              zn = pwn(mm,ii)/dtmp
              zp = zs+zn
              zm = zs-zn
              
              z1 = z1 + zp
 
              zx = zx + eye*alpha*zp
              zy = zy - rfac*zm
  
              zxx = zxx - alpha**2*zp
              zxy = zxy - rfac*eye*alpha*zm
c
              ind = 0
              ind = ind+1
              coeffs(mm,ind,j,ii) = z1

              ind = ind+1
              coeffs(mm,ind,j,ii) = zx
              ind = ind+1
              coeffs(mm,ind,j,ii) = zy

              ind = ind+1
              coeffs(mm,ind,j,ii) = zxx
              ind = ind+1
              coeffs(mm,ind,j,ii) = zxy
           endif	              
c					  	   
        enddo
      enddo
      enddo
c
c     set the zeroth mode to 0	
c
      do ii= 1,nd
      do j = 1,nleg
         do ind=1,5
            coeffs(0,ind,j,ii) = 0
         enddo
      enddo
      enddo
c
c     make x locations suitable for fft call using periodicity
c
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

         do ii= 1,nd
            ind = 0
            ind = ind+1
            zpot = 0
            do j = 1,nleg
               zpot = zpot + c(j)*vals(i,ind,j,ii)
            enddo
            pot(ii,i)=pot(ii,i)+zpot+targ(2,i)*(pwn(0,ii)+pws(0,ii))

            ind = ind+1
            zx = 0
            zy = 0
            do j = 1,nleg
               zx = zx + c(j)*vals(i,ind,j,ii)
               zy = zy + c(j)*vals(i,ind+1,j,ii)
            enddo
            ind = ind+1
            grad(ii,1,i) = grad(ii,1,i) + zx
            grad(ii,2,i) = grad(ii,2,i) + zy +pwn(0,ii)+pws(0,ii)

            ind = ind+1
            zxx = 0
            zxy = 0
            do j = 1,nleg
               zxx = zxx + c(j)*vals(i,ind,j,ii)
               zxy = zxy + c(j)*vals(i,ind+1,j,ii)
            enddo
            ind = ind+1
            hess(ii,1,i) = hess(ii,1,i) + zxx
            hess(ii,2,i) = hess(ii,2,i) + zxy
            hess(ii,3,i) = hess(ii,3,i) - zxx
         enddo
      enddo
      
      return
      end
c	  
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     form east-west
c      
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      subroutine logformeastwest(nd,m0,cellpars,iper,nlam,rlambdas,
     1           pwpw,pwmw,pwpe,pwme,ns,sources,charge)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 sources(2,ns),rlambdas(nlam)
      complex *16 pwpw(nlam,nd),pwmw(nlam,nd)
      complex *16 pwpe(nlam,nd),pwme(nlam,nd),charge(nd,ns)
      complex *16 eye,yp,ym,e1,e2,dd,zpw,zmw,zpe,zme
      data eye/(0.0d0,1.0d0)/
c
c------------------------------------------------------------
c
c     This subroutine forms plane-wave expansion coefficients for 
c     the east-west part
c
c     input parameters:
c     nd - number of FMMs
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
c     pwpw - complex *16(nlam,nd) west planewave coefficients for exp(i lambda y)
c     pwmw - complex *16(nlam,nd) west planewave coefficients for exp(-i lambda y)
c
c     pwpe - complex *16(nlam,nd) east planewave coefficients for exp(i lambda y)
c     pwme - complex *16(nlam,nd) east planewave coefficients for exp(-i lambda y)
c
c---------------------------------------------------------------
c
      pi = 4.0d0*datan(1.0d0)

      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)

      do i=1,nlam 
         do ind=1,nd
            pwpw(i,ind) = 0.0d0
            pwmw(i,ind) = 0.0d0
	  
            pwpe(i,ind) = 0.0d0
            pwme(i,ind) = 0.0d0
         enddo
c
         rlambda = rlambdas(i)
         rfac = rlambda

         if (iper.eq.2) then
            e1 = exp(eye*rlambda*eta/d)
            e2 = conjg(e1)
      
            tm = exp(-rfac*xi/d)
            tp = 1/tm

            zpw = 1+tm*e1+tp*e2
            zmw = 1+tm*e2+tp*e1
         
            zpe = 1+tp*e1+tm*e2
            zme = 1+tp*e2+tm*e1
         elseif (iper.eq.1) then
            zpw=1
            zmw=1
            zpe=1
            zme=1
         endif
         
         do j = 1,ns
            dx = exp(rfac*sources(1,j)/d)         
            yp = exp(-eye*rlambda*sources(2,j)/d)
            ym = conjg(yp)

            do ind=1,nd
            pwpw(i,ind) = pwpw(i,ind) + charge(ind,j)*dx*yp
            pwmw(i,ind) = pwmw(i,ind) + charge(ind,j)*dx*ym
		 
            pwpe(i,ind) = pwpe(i,ind) + charge(ind,j)/dx*yp
            pwme(i,ind) = pwme(i,ind) + charge(ind,j)/dx*ym
            enddo
         enddo
c		
         dd = -exp(-m0*rfac)/(1.0d0-exp(-rfac))/(2*rfac)
c
         do ind=1,nd
         pwpw(i,ind) = pwpw(i,ind)*dd*zpw
         pwmw(i,ind) = pwmw(i,ind)*dd*zmw
c
         pwpe(i,ind) = pwpe(i,ind)*dd*zpe
         pwme(i,ind) = pwme(i,ind)*dd*zme
         enddo
      enddo
      
      return
      end
c
c
c
c      
      subroutine logformeastwest_fast(nleg,eps,
     1    nd,m0,cellpars,iper,nlam,rlambdas,
     1    pwpw,pwmw,pwpe,pwme,ns,sources,charge)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 sources(2,ns),rlambdas(nlam)
      complex *16 pwpw(nlam,nd),pwmw(nlam,nd)
      complex *16 pwpe(nlam,nd),pwme(nlam,nd),charge(nd,ns)
      complex *16 eye,yp,ym,e1,e2,dd,zpw,zmw,zpe,zme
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
c     pwpw - complex *16(nlam,nd) west planewave coefficients for exp(i lambda y)
c     pwmw - complex *16(nlam,nd) west planewave coefficients for exp(-i lambda y)
c
c     pwpe - complex *16(nlam,nd) east planewave coefficients for exp(i lambda y)
c     pwme - complex *16(nlam,nd) east planewave coefficients for exp(-i lambda y)
c
c---------------------------------------------------------------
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

      do i=1,nlam
         do ind=1,nd
            pwpw(i,ind) = 0.0d0
            pwmw(i,ind) = 0.0d0
	  
            pwpe(i,ind) = 0.0d0
            pwme(i,ind) = 0.0d0
         enddo
c
         rlambda = rlambdas(i)
         rfac = rlambda

         if (iper.eq.2) then
            e1 = exp(eye*rlambda*eta/d)
            e2 = conjg(e1)
      
            tm = exp(-rfac*xi/d)
            tp = 1/tm

            zpw = 1+tm*e1+tp*e2
            zmw = 1+tm*e2+tp*e1
         
            zpe = 1+tp*e1+tm*e2
            zme = 1+tp*e2+tm*e1
         elseif (iper.eq.1) then
            zpw=1
            zmw=1
            zpe=1
            zme=1
         endif
         
         do j = 1,nleg
            dx = exp(rfac*ts(j)/d)

            do ind=1,nd
            yp = coeffs(i,j,ind)
            ym = coeffs(i+nlam,j,ind)
            pwpw(i,ind) = pwpw(i,ind) + dx*yp
            pwmw(i,ind) = pwmw(i,ind) + dx*ym
		 
            pwpe(i,ind) = pwpe(i,ind) + yp/dx
            pwme(i,ind) = pwme(i,ind) + ym/dx
            enddo
         enddo
c		
         dd = -exp(-m0*rfac)/(1.0d0-exp(-rfac))/(2*rfac)
c
         do ind=1,nd
         pwpw(i,ind) = pwpw(i,ind)*dd*zpw
         pwmw(i,ind) = pwmw(i,ind)*dd*zmw
c
         pwpe(i,ind) = pwpe(i,ind)*dd*zpe
         pwme(i,ind) = pwme(i,ind)*dd*zme
         enddo
      enddo
      
      return
      end
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     eastwest eval p, g (p+g), h (p+g+h) 
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      subroutine logeastwestevalp(nd,cellpars,pwpw,pwmw,pwpe,pwme,nquad,
     1    xnodes,weights,nt,targ,pot)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      complex *16 pwpw(nquad,nd),pwmw(nquad,nd)
      complex *16 pwpe(nquad,nd),pwme(nquad,nd)
      real *8 xnodes(nquad),weights(nquad)
      real *8 targ(2,nt)
      complex *16 eye,zpw,zmw,zpe,zme,wy,erfac,erfac2
      complex *16 z1m,z1p
      complex *16, allocatable :: zpot(:)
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
c     pwpw - complex *16(nquad,nd) west planewave coefficients for exp(i lambda y)
c     pwmw - complex *16(nquad,nd) west planewave coefficients for exp(-i lambda y)
c
c     pwpe - complex *16(nquad,nd) east planewave coefficients for exp(i lambda y)
c     pwme - complex *16(nquad,nd) east planewave coefficients for exp(-i lambda y)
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

      allocate(zpot(nd))
      
      do i = 1,nt
         do ind=1,nd
            zpot(ind) = 0.0d0
         enddo
         do mm = 1,nquad
            rlambda = xnodes(mm)
c		 
            dx = exp(-rlambda*targ(1,i)/d)
            wy = exp(eye*rlambda*targ(2,i)/d)

            do ind=1,nd
               z1m = (pwmw(mm,ind)*dx + pwme(mm,ind)/dx)/wy
               z1p = (pwpw(mm,ind)*dx + pwpe(mm,ind)/dx)*wy
         
               zpot(ind) = zpot(ind) + (z1m + z1p)*weights(mm)
            enddo
         enddo
c
         do ind=1,nd
            pot(ind,i) = pot(ind,i)+zpot(ind)
         enddo
      enddo
c	  
      return
      end
c
c
c
c
      subroutine logeastwestevalg(nd,cellpars,pwpw,pwmw,pwpe,pwme,nquad,
     1    xnodes,weights,nt,targ,pot,grad)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      complex *16 pwpw(nquad,nd),pwmw(nquad,nd)
      complex *16 pwpe(nquad,nd),pwme(nquad,nd)
      real *8 xnodes(nquad),weights(nquad)
      real *8 targ(2,nt)
      complex *16 eye,zpot,zpw,zmw,zpe,zme,wy,erfac,erfac2
      complex *16 z1w,z2w,z1e,z2e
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
c     pwpw - complex *16(nquad,nd) west planewave coefficients for exp(i lambda y)
c     pwmw - complex *16(nquad,nd) west planewave coefficients for exp(-i lambda y)
c
c     pwpe - complex *16(nquad,nd) east planewave coefficients for exp(i lambda y)
c     pwme - complex *16(nquad,nd) east planewave coefficients for exp(-i lambda y)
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
      
      do i = 1,nt
      do ind=1,nd
        zpot = 0.0d0
        zx = 0.0d0
        zy = 0.0d0
        do mm = 1,nquad
          rlambda = xnodes(mm)
c		 
          rfac = rlambda/d

          erfac=eye*rfac
c
          dx = exp(-rlambda*targ(1,i)/d)
          wy = exp(eye*rlambda*targ(2,i)/d)
          
          zpw = pwpw(mm,ind)*wy
          zmw = pwmw(mm,ind)/wy
		  
          zpe = pwpe(mm,ind)*wy
          zme = pwme(mm,ind)/wy
c
          z1e = (zpe+zme)*weights(mm)/dx
          z2e = (zpe-zme)*weights(mm)/dx

          z1w = (zpw+zmw)*weights(mm)*dx
          z2w = (zpw-zmw)*weights(mm)*dx
         
          zpot = zpot + z1e + z1w
         
          zx = zx + (z1e-z1w)*rfac
          zy = zy + (z2e+z2w)*erfac
        enddo
c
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
c
      subroutine logeastwestevalh(nd,cellpars,pwpw,pwmw,pwpe,pwme,nquad,
     1    xnodes,weights,nt,targ,pot,grad,hess)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      complex *16 pwpw(nquad,nd),pwmw(nquad,nd)
      complex *16 pwpe(nquad,nd),pwme(nquad,nd)
      real *8 xnodes(nquad),weights(nquad)
      real *8 targ(2,nt)
      complex *16 eye,zpot,zpw,zmw,zpe,zme,wy,erfac,erfac2
      complex *16 z1w,z2w,z1e,z2e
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
c     pwpw - complex *16(nquad,nd) west planewave coefficients for exp(i lambda y)
c     pwmw - complex *16(nquad,nd) west planewave coefficients for exp(-i lambda y)
c
c     pwpe - complex *16(nquad,nd) east planewave coefficients for exp(i lambda y)
c     pwme - complex *16(nquad,nd) east planewave coefficients for exp(-i lambda y)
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
c     hess(nd,3,nt): (incremented) hessian at the target locations
c
c----------------------------------------------------------------------
c
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)
      
      do i = 1,nt
      do ind=1,nd
        zpot = 0.0d0
        zx = 0.0d0
        zy = 0.0d0
        zxx = 0.0d0
        zxy = 0.0d0
        do mm = 1,nquad
          rlambda = xnodes(mm)
c		 
          rfac = rlambda/d
          rfac2= rfac*rfac

          erfac=eye*rfac
          erfac2=eye*rfac2
c
          dx = exp(-rlambda*targ(1,i)/d)
          wy = exp(eye*rlambda*targ(2,i)/d)
          
          zpw = pwpw(mm,ind)*wy
          zmw = pwmw(mm,ind)/wy
		  
          zpe = pwpe(mm,ind)*wy
          zme = pwme(mm,ind)/wy
c
          z1e = (zpe+zme)*weights(mm)/dx
          z2e = (zpe-zme)*weights(mm)/dx

          z1w = (zpw+zmw)*weights(mm)*dx
          z2w = (zpw-zmw)*weights(mm)*dx
         
          zpot = zpot + z1e + z1w
         
          zx = zx + (z1e-z1w)*rfac
          zy = zy + (z2e+z2w)*erfac

          zxx = zxx + (z1e+z1w)*rfac2
          zxy = zxy + (z2e-z2w)*erfac2
        enddo
c
        pot(ind,i) = pot(ind,i)+zpot

        grad(ind,1,i) = grad(ind,1,i)+zx
        grad(ind,2,i) = grad(ind,2,i)+zy

        hess(ind,1,i) = hess(ind,1,i)+zxx
        hess(ind,2,i) = hess(ind,2,i)+zxy
        hess(ind,3,i) = hess(ind,3,i)-zxx
      enddo
      enddo
c	  
      return
      end
c
c
c
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     fast eastwest eval p, g (p+g), h (p+g+h) via nufft
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      subroutine logeastwestevalp_fast(nleg,eps,
     1    nd,cellpars,pwpw,pwmw,pwpe,pwme,nquad,
     1    xnodes,weights,nt,targ,pot)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      complex *16 pwpw(nquad,nd),pwmw(nquad,nd)
      complex *16 pwpe(nquad,nd),pwme(nquad,nd)
      real *8 xnodes(nquad),weights(nquad)
      real *8 targ(2,nt)
      complex *16 eye,zpot,erfac,erfac2
      complex *16 pot(nd,*)
      complex *16 zp1,zm1,zp2,zm2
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
c     pwpw - complex *16(nquad,nd) west planewave coefficients for exp(i lambda y)
c     pwmw - complex *16(nquad,nd) west planewave coefficients for exp(-i lambda y)
c
c     pwpe - complex *16(nquad,nd) east planewave coefficients for exp(i lambda y)
c     pwme - complex *16(nquad,nd) east planewave coefficients for exp(-i lambda y)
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

      do ii=1,nd
      do j = 1,nleg
        do mm = 1,nquad
          rlambda = xnodes(mm)
c		 
          rfac = rlambda/d
          rfac2= rfac*rfac

          erfac=eye*rfac
          erfac2=eye*rfac2
c
          dexpx = exp(rlambda*ts(j)/d)
c
          coeffs(mm,j,ii) = (pwpe(mm,ii)*dexpx+pwpw(mm,ii)/dexpx)
     1        *weights(mm)
          coeffs(mm+nquad,j,ii) = (pwme(mm,ii)*dexpx+pwmw(mm,ii)/dexpx)
     1        *weights(mm)
        enddo
c
      enddo
      enddo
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
      subroutine logeastwestevalg_fast(nleg,eps,
     1    nd,cellpars,pwpw,pwmw,pwpe,pwme,nquad,
     1    xnodes,weights,nt,targ,pot,grad)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      complex *16 pwpw(nquad,nd),pwmw(nquad,nd)
      complex *16 pwpe(nquad,nd),pwme(nquad,nd)
      real *8 xnodes(nquad),weights(nquad)
      real *8 targ(2,nt)
      complex *16 eye,zpot,erfac,erfac2
      complex *16 pot(nd,*),grad(nd,2,*)
      complex *16 zp1,zm1,zp2,zm2
      complex *16 zx,zy,zxx,zxy,zyy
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
c     pwpw - complex *16(nquad,nd) west planewave coefficients for exp(i lambda y)
c     pwmw - complex *16(nquad,nd) west planewave coefficients for exp(-i lambda y)
c
c     pwpe - complex *16(nquad,nd) east planewave coefficients for exp(i lambda y)
c     pwme - complex *16(nquad,nd) east planewave coefficients for exp(-i lambda y)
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

      do ii=1,nd
      do j = 1,nleg
        do mm = 1,nquad
          rlambda = xnodes(mm)
c		 
          rfac = rlambda/d
          rfac2= rfac*rfac

          erfac=eye*rfac
          erfac2=eye*rfac2
c
          dexpx = exp(rlambda*ts(j)/d)
c
          zp1 = (pwpe(mm,ii)*dexpx+pwpw(mm,ii)/dexpx)*weights(mm)
          zm1 = (pwme(mm,ii)*dexpx+pwmw(mm,ii)/dexpx)*weights(mm)

          zp2 = (pwpe(mm,ii)*dexpx-pwpw(mm,ii)/dexpx)*weights(mm)
          zm2 = (pwme(mm,ii)*dexpx-pwmw(mm,ii)/dexpx)*weights(mm)

          ind = 0
          ind = ind+1
          coeffs(mm,ind,j,ii) = zp1
          coeffs(mm+nquad,ind,j,ii) = zm1

          ind = ind+1
          coeffs(mm,ind,j,ii) = zp2*rfac
          coeffs(mm+nquad,ind,j,ii) = zm2*rfac
          ind = ind+1
          coeffs(mm,ind,j,ii) = zp1*erfac
          coeffs(mm+nquad,ind,j,ii) = -zm1*erfac
        enddo
c
      enddo
      enddo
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
      subroutine logeastwestevalh_fast(nleg,eps,
     1    nd,cellpars,pwpw,pwmw,pwpe,pwme,nquad,
     1    xnodes,weights,nt,targ,pot,grad,hess)
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      complex *16 pwpw(nquad,nd),pwmw(nquad,nd)
      complex *16 pwpe(nquad,nd),pwme(nquad,nd)
      real *8 xnodes(nquad),weights(nquad)
      real *8 targ(2,nt)
      complex *16 eye,zpot,erfac,erfac2
      complex *16 pot(nd,*),grad(nd,2,*),hess(nd,3,*)
      complex *16 zp1,zm1,zp2,zm2
      complex *16 zx,zy,zxx,zxy,zyy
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
c     pwpw - complex *16(nquad,nd) west planewave coefficients for exp(i lambda y)
c     pwmw - complex *16(nquad,nd) west planewave coefficients for exp(-i lambda y)
c
c     pwpe - complex *16(nquad,nd) east planewave coefficients for exp(i lambda y)
c     pwme - complex *16(nquad,nd) east planewave coefficients for exp(-i lambda y)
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
c     hess(nd,3,nt): (incremented) hessian at the target locations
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
      nfunper = nfunper+2
      nfunper = nfunper+2

      if (nfunper .eq. 0) return

      allocate(vals(nt,nfunper,nleg,nd),
     1     coeffs(2*nquad,nfunper,nleg,nd),ys(nt))
      allocate(rlam(2*nquad))
      
      do i=1,nquad
         rlam(i)=xnodes(i)
         rlam(i+nquad)=-xnodes(i)
      enddo

      do ii=1,nd
      do j = 1,nleg
        do mm = 1,nquad
          rlambda = xnodes(mm)
c		 
          rfac = rlambda/d
          rfac2= rfac*rfac

          erfac=eye*rfac
          erfac2=eye*rfac2
c
          dexpx = exp(rlambda*ts(j)/d)
c
          zp1 = (pwpe(mm,ii)*dexpx+pwpw(mm,ii)/dexpx)*weights(mm)
          zm1 = (pwme(mm,ii)*dexpx+pwmw(mm,ii)/dexpx)*weights(mm)

          zp2 = (pwpe(mm,ii)*dexpx-pwpw(mm,ii)/dexpx)*weights(mm)
          zm2 = (pwme(mm,ii)*dexpx-pwmw(mm,ii)/dexpx)*weights(mm)

          ind = 0
          ind = ind+1
          coeffs(mm,ind,j,ii) = zp1
          coeffs(mm+nquad,ind,j,ii) = zm1

          ind = ind+1
          coeffs(mm,ind,j,ii) = zp2*rfac
          coeffs(mm+nquad,ind,j,ii) = zm2*rfac
          ind = ind+1
          coeffs(mm,ind,j,ii) = zp1*erfac
          coeffs(mm+nquad,ind,j,ii) = -zm1*erfac

          ind = ind+1
          coeffs(mm,ind,j,ii) = zp1*rfac2
          coeffs(mm+nquad,ind,j,ii) = zm1*rfac2
          ind = ind+1
          coeffs(mm,ind,j,ii) = zp2*erfac2
          coeffs(mm+nquad,ind,j,ii) = -zm2*erfac2
        enddo
c
      enddo
      enddo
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
            zy = 0
            do j = 1,nleg
               zx = zx + c(j)*vals(i,2,j,ii)
               zy = zy + c(j)*vals(i,3,j,ii)
            enddo

            grad(ii,1,i) = grad(ii,1,i)+zx
            grad(ii,2,i) = grad(ii,2,i)+zy

            zxx = 0
            zxy = 0
            do j = 1,nleg
               zxx = zxx + c(j)*vals(i,4,j,ii)
               zxy = zxy + c(j)*vals(i,5,j,ii)
            enddo

            hess(ii,1,i) = hess(ii,1,i)+zxx
            hess(ii,2,i) = hess(ii,2,i)+zxy
            hess(ii,3,i) = hess(ii,3,i)-zxx
         enddo
      enddo
      
      
      return
      end
c
c
c
c
