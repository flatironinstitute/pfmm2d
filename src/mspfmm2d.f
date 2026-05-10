c
c     $Date$
c     $Revision$
c     
c     Created by Shidong Jiang on 12/06/2020
c      
c     last modified on 08/25/2021 
c      
c     This file contains the periodic FMM routines and some related
c     subroutines for evaluating modified Stokeslet due to
c     point charges
c
c     mspfmm2d: charges are complex valued, x \in R^2
c
c     Compute the velocities
c      
c     v(t_i) = \sum_m \sum_n \sum_j G^{(\rm MS)}(t_i-s_j-m e_1-n e_2)  charge_j
c
c     where
c          \G^{(\rm MS)}(\P)=(\nabla \otimes \nabla-\Delta)G_{\rm MB}(\P),
c     and
c          G_{\rm MB}(\P)=-\frac{1}{2\pi \beta^2}\left[\ln |\P|+K_0(\beta |\P|)\right].
c     That is, $G_{\rm MB}$ is the Green's function for the modified biharmonic
c     equation.
c    
c 
c     Here e_1 = (d,0), e_2 = (xi,eta) are vectors specifying the fundamental
c     unit cell, t_i are target locations, s_j are source locations. 
c     
c
c     The cell is oriented in such a way that xi^2+eta^2 <= d^2, i.e.,
c     the long side is parallel to the x-axis.
c      
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     mspfmm2d - modified Stokes periodic FMM in R^2: evaluate all pairwise particle
c         interactions (ignoring self-interaction)  +
c         interactions with targets
c
c     ms2dlatsuml - compute remaining lattice sum for the 
c         modified Stokeslet
c
c
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c        this is the end of the debugging code and the beginning 
c        of the modified Stokes periodic FMM in R^2
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c
      subroutine mspfmm2d(nd,eps,beta,cellpars,iper,
     1    ns,sources,ifcharge,charge,
     2    ifpot,pot,
     3    nt,targ,ifpottarg,pottarg,ier)
      implicit real *8 (a-h,o-z)
c       
c      
c     INPUT PARAMETERS:
c
c     nd : number of FMMs (same source and target locations, different charge, dipole strengths)
c
c     eps: PFMM precision requested
c      
c     beta: real *8, parameter of the modified Stokeslet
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
c
c     iper : integer: periodicity flag
c            iper = 1       => singly periodic along x-axis
c            iper = 2       => doubly periodic along x-axis
c      
c     ns: integer:  number of sources
c     sources: real *8 (2,ns):  source locations
c
c     ifcharge:  charge computation flag
c                ifcharge = 1   =>  include charge contribution
c                                     otherwise do not
c     charge: complex *16 (nd,2,ns): charge strengths
c
c     ifpot:  source potential flag 
c             (1=compute potential, otherwise no)
c      
c     nt: integer:  number of targets
c     targ: real *8 (2,nt):  target locations
c
c     ifpottarg:  target potential flag 
c                   (1=compute potential, otherwise no)
c
c     OUTPUT PARAMETERS:
c
c     pot: complex *16 (nd,2,ns): potential at source locations
c     pottarg: complex *16 (nd,2,nt): potential at target locations 
c
c     ier   =  error return code
c                ier=0     =>  normal execution
c                ier=4     =>  cannot allocate tree workspace
c                ier=8     =>  cannot allocate bulk FMM  workspace
c                ier=16    =>  cannot allocate mpole expansion
c                              workspace in FMM
c
c
c
      real *8 cellpars(*)
      real *8 sources(2,*)
      complex *16 charge(nd,2,*)
      complex *16 pot(nd,2,*)
c
      real *8 targ(2,*)
      complex *16 pottarg(nd,2,*)
c      
      real *8, allocatable :: sim(:,:)
c      
      complex *16, allocatable :: charge1(:,:,:)
      complex *16, allocatable :: pot1(:,:,:)
      complex *16, allocatable :: pottarg1(:,:,:)
c
      complex *16 ima,zbeta
      data ima/(0.0d0,1.0d0)/
c
c
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)
            
      if (abs(xi) .eq. 0) then
         m0=2
      elseif (abs(xi) .le. d/2) then
         m0=3
      else
         m0=4
      endif
      call prinf('m0=*',m0,1)
c
      if (iper .eq. 1) then
         n0 = 0
      elseif (iper .eq. 2) then
         n0 = 1
      endif

      ncell = (2*m0-1)*(2*n0+1)
      nsim = ns*ncell
      allocate(sim(2,nsim))

      k=0
      do ii=-m0+1,m0-1
         do jj=-n0,n0
            do i=1,ns
               k=k+1
               sim(1,k)=sources(1,i)+ii*d+jj*xi
               sim(2,k)=sources(2,i)+jj*eta
            enddo
         enddo
      enddo

      if (ifcharge .eq. 1) then
         allocate(charge1(nd,2,nsim))
         k=0
         do nc=1,ncell
            do i=1,ns
               k=k+1
               do j=1,2
               do ind=1,nd
                  charge1(ind,j,k)=charge(ind,j,i)
               enddo
               enddo
            enddo
         enddo
      else
         allocate(charge1(nd,2,1))
      endif
      
      if( ifpot .eq. 1 ) then
         allocate(pot1(nd,2,ns))
         do j=1,ns
            do i=1,2
            do ind=1,nd
               pot(ind,i,j)=0
            enddo
            enddo
         enddo
      else
         allocate(pot1(nd,2,1))
      endif
c
      if( ifpottarg .eq. 1 ) then
         allocate(pottarg1(nd,2,nt))
         do j=1,nt
            do i=1,2
            do ind=1,nd
               pottarg(ind,i,j)=0
            enddo
            enddo
         enddo
      else
         allocate(pottarg1(nd,2,1))
      endif
c
      call cpu_time(t1)
C$        t1=omp_get_wtime()
c
c      
c     call modified Stokes FMM directly on (2m0-1)*3 cells.
c     need to be replaced by more efficient FMMs that compute
c     the multipole expansions on the original sources, translate 
c     multipole expansions to image cells, then calculate
c     the potential via the downward pass.
c     The algorithmic structure is similar to sphere-sphere
c     interaction code.
c
c    
c     direct evaluation for now, to be replaced by the modified 
c     Stokes FMM
c
      n1 = -(m0-1)
      n2 =  m0-1
      m1 = -n0
      m2 =  n0
      if (ifpot .eq. 1) then
         call mspotgrid(nd,beta,cellpars,ns,sources,charge,
     1       n1,n2,m1,m2,ns,sources,pot1)
      endif
      
      if (ifpottarg .eq. 1) then
         call mspotgrid(nd,beta,cellpars,ns,sources,charge,
     1       n1,n2,m1,m2,nt,targ,pottarg1)
      endif
c
      call cpu_time(t2)
C$        t2=omp_get_wtime()
c       
c       
      call prin2('after fmm, time (sec)=*',t2-t1,1)
c
      call cpu_time(t1)
      
      if (ifcharge .eq. 1) then
         call ms2dlatsum(nd,eps,beta,m0,cellpars,iper,
     1       ns,sources,charge,
     2       ifpot,pot,
     3       nt,targ,ifpottarg,pottarg,ier)
      endif
      
      call cpu_time(t2)

      call prin2('time on lattice sum (sec)=*', t2-t1,1)
c
c
      if (ifpot .eq. 1) then
         call addvel(nd*2,ns,pot,pot1)
      endif

      if (ifpottarg .eq. 1) then
         call addvel(nd*2,nt,pottarg,pottarg1)
      endif
      
      
      return
      end
c      
c     
c     
c        
c
      subroutine ms2dlatsum(nd,eps,beta,m0,cellpars,iper,
     1    ns,sources,charge,
     2    ifpot,pot,
     3    nt,targ,ifpottarg,pottarg,ier)
      implicit real *8 (a-h,o-z)
c       
c     Periodizing operator for the modified Stokeslet in two dimensions:
c     evaluate all pairwise particle interactions
c     and interactions with targets.
c
c     Compute the velocities
c      
c     v(t_i) = \sum_m \sum_n \sum_j G^{(\rm MS)}(t_i-s_j-m e_1-n e_2)  charge_j
c
c     where
c          \G^{(\rm MS)}(\P)=(\nabla \otimes \nabla-\Delta)G_{\rm MB}(\P),
c     and
c          G_{\rm MB}(\P)=-\frac{1}{2\pi \beta^2}\left[\ln |\P|+K_0(\beta |\P|)\right].
c     That is, $G_{\rm MB}$ is the Green's function for the modified biharmonic
c     equation.
c    
c     Here e_1 = (d,0), e_2 = (xi,eta) are vectors specifying the fundamental
c     unit cell, t_i are target locations, s_j are
c     source locations, 
c     and the double infinite summation over (m,n) excludes 
c     the center [-m0+1,m0-1]x[-1,1] cells. Here m0 is in [2,4].
c     m0 = 2 for rectangular cells, and m0=4 if xi is very close to d.
c
c     The sum is split into four parts with each part approximated
c     by a plane wave expansion.
c
c     The cell is oriented in such a way that xi^2+eta^2 <= d^2, i.e.,
c     the long side is parallel to the x-axis.
c      
c     INPUT PARAMETERS:
c
c     nd : number of FMMs (same source and target locations, different charge, dipole strengths)
c
c     eps: PFMM precision requested
c      
c     beta: real *8, parameter of the modified Stokeslet
c      
c     m0: integer, the center [-m0+1,m0-1] cells in the east-west direction are
c                   excluded in the summation over m.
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
c     ns: integer:  number of sources
c     sources: real *8 (2,ns):  source locations
c
c     charge: complex *16 (nd,2,ns): charge strengths
c
c     ifpot:  potential flag (1=compute potential, otherwise no)
c
c     nt: integer:  number of targets
c     targ: real *8 (2,nt):  target locations
c
c     ifpottarg:  target potential flag 
c                   (1=compute potential, otherwise no)
c
c     OUTPUT PARAMETERS:
c
c     pot: complex *16 (nd,2,ns): potential at source locations
c     pottarg: complex *16 (nd,2,nt): potential at target locations 
c
c     ier   =  error return code
c                ier=0     =>  normal execution
c                ier=4     =>  not enough memory
c
c
      real *8 cellpars(*)
      real *8 sources(2,*)
      complex *16 charge(nd,2,*)
      complex *16 ima
      complex *16 pot(nd,2,*)
c
      real *8 targ(2,*)
      complex *16 pottarg(nd,2,*)
c
      real *8 xnodes1(10000),ws1(10000),xnodes2(10000),ws2(10000)
      complex *16 pwp(2),pwm(2)
      complex *16, allocatable :: pwn1(:,:,:),pwn2(:,:,:)
      complex *16, allocatable :: pws1(:,:,:),pws2(:,:,:)
      complex *16, allocatable :: pwe1p(:,:,:),pwe1m(:,:,:)
      complex *16, allocatable :: pwe2p(:,:,:),pwe2m(:,:,:)
      complex *16, allocatable :: pww1p(:,:,:),pww1m(:,:,:)
      complex *16, allocatable :: pww2p(:,:,:),pww2m(:,:,:)
c
      data ima/(0.0d0,1.0d0)/

      pi = 4*datan(1.0d0)
      
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)
c     
c
c     needs to fix this so that mterms depends on the required precision
c      
      if (iper .eq. 2) then
      c1=log(1/eps)/eta
      if (c1 .lt. beta) then
         mterms = 5
      else
         mterms = ceiling(d/2/pi*sqrt(c1*c1-beta*beta))+20
      endif
      call prinf('mterms=*',mterms,1)

      allocate(pwn1(nd,2,-mterms:mterms))
      allocate(pwn2(nd,2,-mterms:mterms))
      allocate(pws1(nd,2,-mterms:mterms))
      allocate(pws2(nd,2,-mterms:mterms))

      call p2dnufftterms(eps,beta,nleg)
      iffast=1
      if (nleg .gt. 2*mterms+1) iffast=0
      print *, 'for north-south, iffast=',iffast
c     
c     North and South
c
      if (iffast.eq.1) then
         call ms2dformnorthsouth_fast(nleg,eps,
     1       nd,beta,cellpars,ns,sources,charge,
     2       mterms,pwn1,pwn2,pws1,pws2)
      else
         call ms2dformnorthsouth(
     1       nd,beta,cellpars,ns,sources,charge,
     2       mterms,pwn1,pwn2,pws1,pws2)
      endif

      if (iffast.eq.1) then
         if (ifpot .eq. 1) then
            call ms2dnorthsoutheval_fast(nleg,eps,
     1          nd,beta,cellpars,mterms,
     1          pwn1,pwn2,pws1,pws2,ns,sources,pot)
         endif
      
         if (ifpottarg .eq. 1) then
            call ms2dnorthsoutheval_fast(nleg,eps,
     1          nd,beta,cellpars,mterms,
     1          pwn1,pwn2,pws1,pws2,nt,targ,pottarg)
         endif
      else
         if (ifpot .eq. 1) then
            call ms2dnorthsoutheval(nd,beta,cellpars,mterms,
     1          pwn1,pwn2,pws1,pws2,ns,sources,pot)
         endif
      
         if (ifpottarg .eq. 1) then
            call ms2dnorthsoutheval(nd,beta,cellpars,mterms,
     1          pwn1,pwn2,pws1,pws2,nt,targ,pottarg)
         endif
      endif
      endif
c	  
c     East and West
c
c
c     Note: the quadrature has to accurate for tbeta, not beta!!!
c
      tbeta = beta*d
      if (iper.eq.2) then
         call y2dpw(xnodes1,ws1,nquad1)
         call yukq2d_tab12(ier,tbeta,nquad1,xnodes1,ws1)      
         call yquad12(ier,tbeta,nquad1,xnodes1,ws1)
cccc         call y2dp1quad(eps,tbeta,d,eta,xnodes1,ws1,nquad1)
c
         l=1
         call l2dpw(l,eps,xnodes2,ws2,nquad2,ier)
         call l2dp1quad(eps,d,eta,xnodes2,ws2,nquad2)
      elseif (iper.eq.1) then
         call y2dp1quad(eps,tbeta,d,eta,xnodes1,ws1,nquad1)
         call l2dp1quad(eps,d,eta,xnodes2,ws2,nquad2)
      endif
c
      call prinf('nquad1=*',nquad1,1)
      call prinf('nquad2=*',nquad2,1)
c
      call p2dnufftterms(eps,beta,nleg)
      iffast=1
      if (nquad1.lt.nleg .and. nquad2.lt.nleg) iffast=0
      call prinf('for east-west, iffast=*',iffast,1)

      allocate(pwe1p(nd,2,nquad1),pwe1m(nd,2,nquad1))
      allocate(pwe2p(nd,2,nquad2),pwe2m(nd,2,nquad2))
      allocate(pww1p(nd,2,nquad1),pww1m(nd,2,nquad1))
      allocate(pww2p(nd,2,nquad2),pww2m(nd,2,nquad2))

      call cpu_time(t1)
      if (iffast.eq.0) then
         call ms2dformeastwest(nd,tbeta,m0,cellpars,iper,
     1       ns,sources,charge,nquad1,xnodes1,nquad2,xnodes2,
     2       pwe1p,pwe1m,pwe2p,pwe2m,pww1p,pww1m,pww2p,pww2m)
      elseif (iffast .eq. 1) then
         call ms2dformeastwest_fast(nleg,eps,
     1       nd,tbeta,m0,cellpars,iper,
     1       ns,sources,charge,nquad1,xnodes1,nquad2,xnodes2,
     2       pwe1p,pwe1m,pwe2p,pwe2m,pww1p,pww1m,pww2p,pww2m)
      endif
      call cpu_time(t2)
      call prin2('time on ms2dformeastwest=*',t2-t1,1)

      call cpu_time(t1)
      if (iffast.eq.0) then
         if (ifpot .eq. 1) then
            call ms2deastwesteval(nd,tbeta,cellpars,
     1          nquad1,xnodes1,ws1,nquad2,xnodes2,ws2,
     2          pwe1p,pwe1m,pwe2p,pwe2m,pww1p,pww1m,pww2p,pww2m,
     3          ns,sources,pot)
         endif
      
         if (ifpottarg .eq. 1) then
            call ms2deastwesteval(nd,tbeta,cellpars,
     1          nquad1,xnodes1,ws1,nquad2,xnodes2,ws2,
     2          pwe1p,pwe1m,pwe2p,pwe2m,pww1p,pww1m,pww2p,pww2m,
     3          nt,targ,pottarg)
         endif
      else
         if (ifpot .eq. 1) then
            call ms2deastwesteval_fast(nleg,eps,nd,tbeta,cellpars,
     1          nquad1,xnodes1,ws1,nquad2,xnodes2,ws2,
     2          pwe1p,pwe1m,pwe2p,pwe2m,pww1p,pww1m,pww2p,pww2m,
     3          ns,sources,pot)
         endif
      
         if (ifpottarg .eq. 1) then
            call ms2deastwesteval_fast(nleg,eps,nd,tbeta,cellpars,
     1          nquad1,xnodes1,ws1,nquad2,xnodes2,ws2,
     2          pwe1p,pwe1m,pwe2p,pwe2m,pww1p,pww1m,pww2p,pww2m,
     3          nt,targ,pottarg)
         endif
      endif
      call cpu_time(t2)
      call prin2('time on ms2deastwesteval=*',t2-t1,1)
c	  
      return
      end
c
c
c
      subroutine addvel(nd,nt,pot,zpot)
      implicit real *8 (a-h,o-z)
c
      complex *16 pot(nd,*)
      complex *16 zpot(nd,*)
c
      do j=1,nt
         do i=1,nd
            pot(i,j)=pot(i,j)+zpot(i,j)
         enddo
      enddo

      return
      end
c
c
c
