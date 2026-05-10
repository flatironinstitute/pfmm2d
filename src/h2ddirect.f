c**********************************************************************
      subroutine hlpotgrid(l,kappa,d,xi,eta,ns,sources,charge,
     1    n1,n2,m1,m2,nt,targ,ifpot,pot,ifgrad,grad,ifhess,hess)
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
c       pot = K_l(kappa*r)*exp(eye*l*theta)
c		k_l(kappa*r) = exp(pi*eye*l/2)*H_l(kappa*r)
c       grad = gradient
c       hess = hessian
c---------------------------------------------------------------------
c     INPUT:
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
      real *8 sources(2,ns),targ(2,nt),sim(2),target(2)
      complex *16 wavek,pot(nt),grad(2,nt),hess(3,nt)
      complex *16 potloc,gradloc(2),hessloc(3)
      complex *16 eye,zfac,kappa
      complex *16 charge(ns)
      complex *16, allocatable :: mpole(:)
      data eye/(0.0d0,1.0d0)/
c
      pi = 4.0d0*datan(1.0d0)
      nterms = abs(l)+1
      allocate(mpole(-nterms:nterms))
c          
      center = (0.0d0,0.0d0)
      rscale = 1.0d0
      do i = -nterms, nterms
         mpole(i) = 0
      enddo

	  wavek = -kappa
      zfac = exp((pi*eye*l)/2)*2*pi
c     
      if (ifpot .eq. 1) then
         do j = 1,nt 
            pot(j)=0.0d0
         enddo
      endif
      
      if (ifgrad.eq.1) then
         do j=1,nt
            grad(1,j) = 0.0d0
            grad(2,j) = 0.0d0
         enddo
      endif
c		
      if (ifhess.eq.1) then
         do j=1,nt
            hess(1,j) = 0.0d0
            hess(2,j) = 0.0d0
            hess(3,j) = 0.0d0
         enddo
      endif
c
      do ii = n1,n2
         do jj = m1,m2
            do i = 1,ns
               mpole(l) = charge(i)
               sim(1) = sources(1,i) + ii*d + jj*xi
               sim(2) = sources(2,i) + jj*eta
               call h2dmpevalall(wavek,rscale,sim,mpole,nterms,targ,
     1             nt,ifpot,pot,ifgrad,grad,ifhess,hess)
            enddo
         enddo
      enddo

      if (ifpot .eq. 1) then
         do j=1,nt
            pot(j)=pot(j)*zfac
         enddo
      endif
      if (ifgrad .eq. 1) then
         do j=1,nt
            grad(1,j)=grad(1,j)*zfac
            grad(2,j)=grad(2,j)*zfac
         enddo
      endif
      if (ifhess .eq. 1) then
         do j=1,nt
            hess(1,j)=hess(1,j)*zfac
            hess(2,j)=hess(2,j)*zfac
            hess(3,j)=hess(3,j)*zfac
         enddo
      endif
      
c
c      
      return
      end
c