c**********************************************************************
      subroutine klpotgrid(nd,l,beta,cellpars,ns,sources,charge,
     1    n1,n2,m1,m2,nt,targ,ifpgh,pot,grad,hess)
c**********************************************************************
c
c     This subroutine calculates the potential POT, gradient GRAD, and
c     Hessian at the target point TARGET, due to a collection of 
c     charges at SOURCE(2,ns) on fundamental unit cells center at
c     the origin. The fundamental translation vectors are e1(d,0) and
c     e2(xi,eta). 
c     The scaling is that required of the delta function
c     response: i.e.,
c     
c       pot = K_l(beta*r)*exp(eye*l*theta)/(2pi)
c		k_l(beta*r) = exp(pi*eye*l/2)*H_l(eye*beta*r)
c       grad = gradient
c       hess = hessian
c---------------------------------------------------------------------
c     INPUT:
c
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
c     sources(2,*)  : location of the sources
c     charge        : charge strengths
c     ns            : number of sources
c     n1,n2         : range in x
c     m1,m2         : range in y
c     target        : location of the target
c     wavek         : Helmholtz parameter
c
c---------------------------------------------------------------------
c     OUTPUT:
c
c     pot   (complex *16)      : calculated potential
c     grad  (complex *16)      : calculated gradient
c     hess  (complex *16)      : calculated hessian
c
c     H2DMPEVAL: computes potential and grad(potential)
c                 due to a multipole expansion.
c---------------------------------------------------------------------
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 sources(2,ns),targ(2,nt),sim(2)
      complex *16 wavek,pot(nd,*),grad(nd,2,*),hess(nd,3,*)
      complex *16 eye,zfac
      complex *16 charge(nd,ns)
      complex *16, allocatable :: mpole(:,:)
      data eye/(0.0d0,1.0d0)/
c
      pi = 4.0d0*datan(1.0d0)
      
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)

      nterms = abs(l)+1
      allocate(mpole(nd,-nterms:nterms))
c          
      center = (0.0d0,0.0d0)
      rscale = 1.0d0
      do i = -nterms, nterms
      do j = 1,nd
         mpole(j,i) = 0
      enddo
      enddo

      wavek = beta*eye
c
c     this factor happens to be correct for negative l as well
c     agrees with the convention in helmrouts2d.f
c
      zfac = exp((pi*eye*l)/2)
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

               call h2dmpevalp(nd,wavek,rscale,sim,mpole,nterms,
     1                     targ,nt,pot)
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

               call h2dmpevalg(nd,wavek,rscale,sim,mpole,nterms,
     1                     targ,nt,pot,grad)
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

               call h2dmpevalh(nd,wavek,rscale,sim,mpole,nterms,
     1                     targ,nt,pot,grad,hess)
            enddo
         enddo
      enddo
      endif
      
      if (ifpgh .ge. 1) then
         do j=1,nt
         do ind=1,nd
            pot(ind,j)=pot(ind,j)*zfac
         enddo
         enddo
      endif
      if (ifpgh .ge. 2) then
         do j=1,nt
         do ind=1,nd
            grad(ind,1,j)=grad(ind,1,j)*zfac
            grad(ind,2,j)=grad(ind,2,j)*zfac
         enddo
         enddo
      endif
      if (ifpgh .eq. 3) then
         do j=1,nt
         do ind=1,nd
            hess(ind,1,j)=hess(ind,1,j)*zfac
            hess(ind,2,j)=hess(ind,2,j)*zfac
            hess(ind,3,j)=hess(ind,3,j)*zfac
         enddo
         enddo
      endif
c
c      
      return
      end
c
