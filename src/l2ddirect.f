c**********************************************************************
      subroutine lpotlgrid(nd,l,cellpars,
     1    ns,sources,charge,n1,n2,m1,m2,
     2    nt,targ,ifpgh,pot,grad,hess)
c**********************************************************************
c
c     This subroutine calculates the potential, gradient, and
c     Hessian at a set of target points, due to a collection of 
c     multipoles at SOURCE(2,ns) in image cells centered at ii e1+ jj e2
c     where ii in [n1, n2], jj in [m1,m2].
c     The fundamental translation vectors are e1(d,0) and
c     e2(xi,eta).
c     
c     pot = \sum_{ii=n1}^n2 \sum_{jj=m1}^m2 \sum_{i=1}^ns
c           charge(i)/(z_t-z_{s_i}- ii*d - jj*xi - 1i* jj*eta)**l, for l>0
c         = \sum_{ii=n1}^n2 \sum_{jj=m1}^m2 \sum_{i=1}^ns
c           charge(i)*log(abs(z_t-z_{s_i}- ii*d - jj*xi - 1i* jj*eta)), for l=0
c      
c     grad = gradient
c     hess = hessian (in the order of xx, xy, yy)
c
c     Note: only the real part of the logarithimic potential is evaluated for l=0,
c     but its gradient and hessian are still that of fully complex logarithmic 
c     potential. This is because the imaginary part of the logarithmic potential
c     is multi-valued, while the gradient and hessian of the l=0 case agree with that
c     of higher order multipole expansions.
c
c
c
c
c---------------------------------------------------------------------
c     INPUT:
c     
c     l             : the multipole expansion order
c     callpars(3)   : real *8 arrary containing the parameters specifying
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
c      
c     sources(2,*)  : location of the multipole expansion centers in
c                     the fundamental unit cell
c     charge        : charge strengths
c     ns            : number of sources
c     nt            : number of targets
c     n1,n2         : range in x direction of image cells
c     m1,m2         : range in y direction of image cells
c     targ          : location of the target points
c
c---------------------------------------------------------------------
c     OUTPUT:
c
c     pot   (complex *16) : potentials at target points (ifpot = 1)
c     grad  (complex *16) : gradients at target points (ifgrad = 1)
c     hess  (complex *16) : hessians at target points (ifhess = 1)
c---------------------------------------------------------------------
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 sources(2,ns),targ(2,nt),sim(2),target(2)
      complex *16 pot(nd,*),grad(nd,2,*),hess(nd,3,*)
      complex *16 potloc,gradloc(2),hessloc(3)
      complex *16 cd,cd1,eye,z
      complex *16 charge(nd,ns)
      complex *16, allocatable :: mpole(:,:)
      data eye/(0.0d0,1.0d0)/
c
      pi = 4.0d0*datan(1.0d0)
      
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)

      rscale = 1.0d0

      nterms = l
      allocate(mpole(nd,0:nterms))
      do i=0,nterms
         do j=1,nd
            mpole(j,i)=0
         enddo
      enddo
c
      if (ifpgh .ge. 1) then
         do j = 1,nt
            do ind=1,nd
               pot(ind,j)=0.0d0
            enddo
         enddo
      endif
      
      if (ifpgh.ge.2) then
         do j=1,nt
         do ind=1,nd
            grad(ind,1,j) = 0.0d0
            grad(ind,2,j) = 0.0d0
         enddo
         enddo
      endif
c		
      if (ifpgh.eq.3) then
         do j=1,nt
         do ind=1,nd
            hess(ind,1,j) = 0.0d0
            hess(ind,2,j) = 0.0d0
            hess(ind,3,j) = 0.0d0
         enddo
         enddo
      endif
c
      if (ifpgh.eq.1) then
      do ii = n1,n2
         do jj = m1,m2
            do i = 1,ns
               sim(1) = sources(1,i) + ii*d + jj*xi
               sim(2) = sources(2,i) + jj*eta
               do ind=1,nd
                  mpole(ind,l) = charge(ind,i)
               enddo
            
               call l2dmpevalp(nd,rscale,sim,mpole,nterms,
     1             targ,nt,pot)

            enddo
         enddo
      enddo
      endif

      if (ifpgh.eq.2) then
      do ii = n1,n2
         do jj = m1,m2
            do i = 1,ns
               sim(1) = sources(1,i) + ii*d + jj*xi
               sim(2) = sources(2,i) + jj*eta
               do ind=1,nd
                  mpole(ind,l) = charge(ind,i)
               enddo
            
               call l2dmpevalg(nd,rscale,sim,mpole,nterms,
     1             targ,nt,pot,grad)

            enddo
         enddo
      enddo
      endif

      if (ifpgh.eq.3) then
      do ii = n1,n2
         do jj = m1,m2
            do i = 1,ns
               sim(1) = sources(1,i) + ii*d + jj*xi
               sim(2) = sources(2,i) + jj*eta
               do ind=1,nd
                  mpole(ind,l) = charge(ind,i)
               enddo
            
               call l2dmpevalh(nd,rscale,sim,mpole,nterms,
     1             targ,nt,pot,grad,hess)

            enddo
         enddo
      enddo
      endif
      
      
      return
      end
c 
