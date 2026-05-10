c
c     $Date$
c     $Revision$
c     
c     Created by Shidong Jiang on 12/07/2020
c      
c     last modified on 08/25/2021 by Shidong Jiang
c
c     added the calculation for the pressure field
c      
c     This file contains the periodic FMM routines and some related
c     subroutines for evaluating Stokeslet due to
c     point charges
c
c     spfmm2d: charges are complex valued, x \in R^2
c
c     Compute the velocities
c      
c     v(t_i) = \sum_m \sum_n \sum_j G^{(\rm S)}(t_i-s_j-m e_1-n e_2)  charge_j
c
c     where
c          \G^{(\rm S)}(\P)=-\frac{1}{4\pi}(\ln|\P|-\frac{\P \otimes \P}{|\P|^2})
c     is the Stokeslet in 2D.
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
c     spfmm2d - Stokes periodic FMM in R^2: evaluate all pairwise particle
c         interactions (ignoring self-interaction)  +
c         interactions with targets
c
c     s2dlatsum - compute remaining lattice sum for the Stokeslet
c     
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
      subroutine spfmm2d(nd,eps,cellpars,iper,ifnear,
     1    ns,sources,ifstoklet,stoklet,ifstrslet,strslet,strsvec,
     2    ifppreg,pot,pres,grad,
     3    nt,targ,ifppregtarg,pottarg,prestarg,gradtarg,ier)
      implicit real *8 (a-h,o-z)
c       
c      
c     INPUT PARAMETERS:
c     nd : number of FMMs (same source and target locations, different stoklet, dipole strengths)
c
c     eps: PFMM precision requested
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
c     ns: integer:  number of sources
c     sources: real *8 (2,ns):  source locations
c
c     ifstoklet:  stoklet computation flag
c                ifstoklet = 1   =>  include stoklet contribution
c                                     otherwise do not
c     stoklet: complex *16 (2,ns): stoklet strengths
c
c     ifppreg    in: integer      
c               flag for evaluating potential, gradient, and pressure
c               at the sources
c               ifppreg = 1, only potential
c               ifppreg = 2, potential and pressure
c               ifppreg = 3, potential, pressure, and gradient 
c      
c     nt: integer:  number of targets
c     targ: real *8 (2,nt):  target locations
c
c     ifppregtarg in: integer
c                flag for evaluating potential, gradient, and pressure
c                at the targets
c                ifppregtarg = 1, only potential
c                ifppregtarg = 2, potential and pressure
c                ifppregtarg = 3, potential, pressure, and gradient
c
c     OUTPUT PARAMETERS:
c
c     pot: complex *16 (nd,2,ns): velocity at source locations
c     pres: complex *16 (nd,ns): pressure at source locations
c     pottarg: complex *16 (nd,2,nt): velocity at target locations 
c     prestarg: complex *16 (nd,nt): pressure at target locations 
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
      complex *16 stoklet(nd,2,*)
      real *8 strslet(nd,2,*), strsvec(nd,2,*)
      complex *16 pot(nd,2,*),pres(nd,*),grad(nd,2,2,*)
c
      real *8 targ(2,*)
      complex *16 pottarg(nd,2,*),prestarg(nd,*),gradtarg(nd,2,2,*)
c      
      real *8, allocatable :: sim(:,:)
      real *8, allocatable :: targets(:,:)
c      
      real *8, allocatable :: stoklet1(:,:,:)

      real *8, allocatable :: strslet1(:,:,:)
      real *8, allocatable :: strsvec1(:,:,:)
      
      real *8, allocatable :: pottarg1(:,:,:)
      real *8, allocatable :: pretarg1(:,:)
      real *8, allocatable :: gradtarg1(:,:,:,:)
      
      complex *16, allocatable :: pottarg2(:,:,:)
c
      real *8 pot1(nd,2,1),pres1(nd,1),grad1(nd,2,2,1)
      complex *16 ima,zbeta

      data ima/(0.0d0,1.0d0)/
c
c
      pi2 = 1/(8*datan(1.0d0))
      pi4 = pi2/2
      
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)
      
      if (xi .eq. 0) then
         m0=2
      elseif (xi .le. d/2) then
         m0=3
      else
         m0=4
      endif
      call prinf('m0=*',m0,1)

      if (iper .eq. 1) then
         n0 = 0
      elseif (iper .eq. 2) then
         n0 = 1
      endif
      
c     allocate image sources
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
c     allocate image stokslet
      if (ifstoklet .eq. 1) then
         allocate(stoklet1(nd,2,nsim))
         k=0
         do nc=1,ncell
            do i=1,ns
               k=k+1
               do j=1,2
               do ind=1,nd
                  stoklet1(ind,j,k)=real(stoklet(ind,j,i))
               enddo
               enddo
            enddo
         enddo
      else
         allocate(stoklet1(nd,2,1))
      endif

c     allocate image strslet
      if (ifstrslet .eq. 1) then
         allocate(strslet1(nd,2,nsim))
         allocate(strsvec1(nd,2,nsim))
         k=0
         do nc=1,ncell
            do i=1,ns
               k=k+1
               do j=1,2
               do ind=1,nd
                  strslet1(ind,j,k)=strslet(ind,j,i)
                  strsvec1(ind,j,k)=strsvec(ind,j,i)
               enddo
               enddo
            enddo
         enddo
      else
         allocate(strslet1(nd,2,1))
         allocate(strsvec1(nd,2,1))
      endif
      
c     treat sources as targets in the FMM call
      ntot=0

      if (ifppreg .gt. 0) then
         ntot = ntot+ns
      endif
      
      if (ifppregtarg .gt. 0) then
         ntot = ntot+nt
      endif
      
      allocate(targets(2,ntot))

      k=0
      if (ifppregtarg .gt. 0) then
         do i=1,nt
            k=k+1
            targets(1,k)=targ(1,i)
            targets(2,k)=targ(2,i)
         enddo
      endif

c     treat sources as targets in the FMM call
      if (ifppreg .gt. 0) then
         do i=1,ns
            k=k+1
            targets(1,k)=sources(1,i)
            targets(2,k)=sources(2,i)
         enddo
      endif
c     initialization
      if( ifppreg .ge. 1 ) then
         do j=1,ns
            do i=1,2
            do ind=1,nd
               pot(ind,i,j)=0
            enddo
            enddo
         enddo
      endif
      if( ifppreg .ge. 2 ) then
         do j=1,ns
            do ind=1,nd
               pres(ind,j)=0
            enddo
         enddo
      endif
      if( ifppreg .eq. 3 ) then
         do i=1,ns
         do j=1,2
         do k=1,2
         do ind=1,nd
               grad(ind,k,j,i)=0
         enddo
         enddo
         enddo
         enddo
      endif
c
      if( ifppregtarg .ge. 1 ) then
         do j=1,nt
            do i=1,2
            do ind=1,nd
               pottarg(ind,i,j)=0
            enddo
            enddo
         enddo
      endif
      if( ifppregtarg .ge. 2 ) then
         do j=1,nt
            do ind=1,nd
               prestarg(ind,j)=0
            enddo
         enddo
      endif
      if( ifppregtarg .eq. 3 ) then
         do i=1,ns
         do j=1,2
         do k=1,2
         do ind=1,nd
               gradtarg(ind,k,j,i)=0
         enddo
         enddo
         enddo
         enddo
      endif
c
c      
      if( ifppreg .gt. 0 .or. ifppregtarg .gt. 0) then
         allocate(pottarg1(nd,2,ntot))
      else
         allocate(pottarg1(nd,2,1))
      endif
c 
      if( ifppreg .gt. 1 .or. ifppregtarg .gt. 1) then     
         allocate(pretarg1(nd,ntot))
      else
         allocate(pretarg1(nd,1))
      endif
c
      if( ifppreg .gt. 2 .or. ifppregtarg .gt. 2) then      
         allocate(gradtarg1(nd,2,2,ntot))
      else
         allocate(gradtarg1(nd,2,2,1))
      endif
      
c
      if (ifnear.eq.1) then
      ifppreg1=0
      ifppregtarg1=ifppreg
      if (ifppregtarg .gt. ifppreg) ifppregtarg1=ifppregtarg
      
      call cpu_time(t1)
C$        t1=omp_get_wtime()
c
c      
c     call Stokes FMM on (2m0-1)*3 image cells.
      call stfmm2d(nd, eps, 
     $    nsim, sim,
     $    ifstoklet, stoklet1, ifstrslet, strslet1, strsvec1,
     $    ifppreg1, pot1, pre1, grad1, ntot, targets, 
     $    ifppregtarg1, pottarg1, pretarg1, gradtarg1,ier)

c
c    
c     direct evaluation for now, to be replaced by the 
c     Stokes FMM
c

cccc      n1 = -(m0-1)
cccc      n2 =  m0-1
cccc      m1 = -1
cccc      m2 =  1
      
cccc      if (ifpot .eq. 1) then
cccc         call spotgrid(nd,cellpars,ns,sources,stoklet,
cccc     1       n1,n2,m1,m2,ns,sources,pot1,ifpres,pres)
cccc      endif
cccc      ifprestarg=0
cccc      allocate(pottarg2(nd,2,nt))
cccc      call spotgrid(nd,cellpars,ns,sources,stoklet,
cccc     1    n1,n2,m1,m2,nt,targ,pottarg2,ifprestarg,prestarg)

c
      call cpu_time(t2)
C$        t2=omp_get_wtime()
c
      tfmm=t2-t1
      endif
c       
c
c       
      call prin2('after fmm, time (sec)=*',t2-t1,1)
c
      call cpu_time(t1)
      
      if (ifstoklet .eq. 1) then
        call s2dlatsum(nd,eps,m0,cellpars,iper,
     1       ns,sources,stoklet,
     2       ifppreg,pot,pres,
     3       nt,targ,ifppregtarg,pottarg,prestarg,ier)
      endif

      if (ifstrslet .eq. 1) then
         call s2dlatsum_stresslet(nd,eps,m0,cellpars,iper,
     1       ns,sources,strslet,strsvec,
     2       ifppreg,pot,pres,
     3       nt,targ,ifppregtarg,pottarg,prestarg,ier)
      endif
      call cpu_time(t2)
      tper=t2-t1
cccc      iw=70
cccc 4800 format(2x, '&', 2x, F6.2, 2x,'&', 2x, F6.2, 2x)
cccc      write(iw,4800,advance="no") tper, tfmm
      
      call prin2('time on lattice sum (sec)=*', t2-t1,1)
c
c
      k=0
      if (ifppregtarg .gt. 0) then
         k=k+nt
      endif
      if (ifppreg .ge. 1) then
         do i=1,ns
            do j=1,2
            do ind=1,nd
               pot(ind,j,i)=pot(ind,j,i)+pottarg1(ind,j,k+i)*pi2
            enddo
            enddo
         enddo
      endif
      if (ifppreg .ge. 2) then
         do i=1,ns
            do ind=1,nd
               pres(ind,i)=pres(ind,i)+pretarg1(ind,k+i)
            enddo
         enddo
      endif
      if (ifppreg .eq. 3) then
         do i=1,ns
            do j=1,2
            do l=1,2
            do ind=1,nd
               grad(ind,l,j,i)=grad(ind,l,j,i)+gradtarg1(ind,l,j,k+i)
            enddo
            enddo
            enddo
         enddo
      endif
      
      if (ifppregtarg .ge. 1) then
         do i=1,nt
         do j=1,2
         do ind=1,nd
            pottarg(ind,j,i)=pottarg(ind,j,i)+pottarg1(ind,j,i)*pi2
         enddo
         enddo
         enddo
      endif
      if (ifppregtarg .ge. 2) then
         do i=1,nt
         do ind=1,nd
            prestarg(ind,i)=prestarg(ind,i)+pretarg1(ind,i)
         enddo
         enddo
      endif
      if (ifppregtarg .eq. 3) then
         do i=1,nt
         do j=1,2
         do k=1,2
         do ind=1,nd
            gradtarg(ind,k,j,i)=gradtarg(ind,k,j,i)+gradtarg1(ind,k,j,i)
         enddo
         enddo
         enddo
         enddo
      endif
      
      
      return
      end
c      
c     
c     
c        
c
      subroutine s2dlatsum(nd,eps,m0,cellpars,iper,
     1    ns,sources,stoklet,
     2    ifppreg,pot,pres,
     3    nt,targ,ifppregtarg,pottarg,prestarg,ier)
      implicit real *8 (a-h,o-z)
c       
c     Periodizing operator for the Stokeslet in two dimensions:
c     evaluate all pairwise particle interactions
c     and interactions with targets.
c
c     Compute the velocities
c      
c     v(t_i) = \sum_m \sum_n \sum_j G^{(\rm S)}(t_i-s_j-m e_1-n e_2)  stoklet_j
c
c     where
c          \G^{(\rm S)}(\P)=-\frac{1}{4\pi}(\ln|\P|-\frac{\P \otimes \P}{|\P|^2})
c     is the Stokeslet in 2D.
c    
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
c     nd : number of FMMs (same source and target locations, different stoklet, dipole strengths)
c
c     eps: PFMM precision requested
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
c     stoklet: complex *16 (ns): multipole strengths
c
c     ifppreg    in: integer      
c               flag for evaluating potential, gradient, and pressure
c               at the sources
c               ifppreg = 1, only potential
c               ifppreg = 2, potential and pressure
c               ifppreg = 3, potential, pressure, and gradient 
c      
c     nt: integer:  number of targets
c     targ: real *8 (2,nt):  target locations
c
c     ifppregtarg in: integer
c                flag for evaluating potential, gradient, and pressure
c                at the targets
c                ifppregtarg = 1, only potential
c                ifppregtarg = 2, potential and pressure
c                ifppregtarg = 3, potential, pressure, and gradient
c
c     OUTPUT PARAMETERS:
c
c     pot: complex *16 (nd,2,ns): velocity at source locations
c     pres: complex *16 (nd,ns): pressure at source locations
c
c     pottarg: complex *16 (nd,2,nt): velocity at target locations 
c     prestarg: complex *16 (nd,nt): pressure at target locations 
c
c
c     ier   =  error return code
c                ier=0     =>  normal execution
c                ier=4     =>  not enough memory
c
      real *8 cellpars(*)
      real *8 sources(2,*)
      complex *16 stoklet(nd,2,*)
      complex *16 ima
      complex *16 pot(nd,2,*),pres(nd,*)
c
      real *8 targ(2,*)
      complex *16 pottarg(nd,2,*),prestarg(nd,*)
c
      real *8 xs(1000 000),ws(1000 000)
      complex *16, allocatable :: pwn1(:,:,:),pwn2(:,:,:)
      complex *16, allocatable :: pws1(:,:,:),pws2(:,:,:)
      
      complex *16, allocatable :: pwe1p(:,:,:),pwe1m(:,:,:)
      complex *16, allocatable :: pwe2p(:,:,:),pwe2m(:,:,:)
      complex *16, allocatable :: pww1p(:,:,:),pww1m(:,:,:)
      complex *16, allocatable :: pww2p(:,:,:),pww2m(:,:,:)
c
      complex *16, allocatable :: stoklet2(:,:)
      complex *16, allocatable :: pot2(:,:)
      complex *16, allocatable :: pottarg2(:,:)
      complex *16, allocatable :: grad2(:,:,:)
      complex *16, allocatable :: gradtarg2(:,:,:)
      complex *16 hess2(nd,3,1),hesstarg2(nd,3,1)
c
      data ima/(0.0d0,1.0d0)/
c
c
c     needs to fix this so that mterms depends on the required precision
c     
      pi = 4*datan(1.0d0)

      d = cellpars(1)
      eta = cellpars(2)

      if (iper.eq.2) then
      mterms = ceiling(d/eta/2/pi*log(1/eps))+10
      call prinf('mterms=*',mterms,1)
      
      allocate(pwn1(nd,2,-mterms:mterms))
      allocate(pwn2(nd,2,-mterms:mterms))
      allocate(pws1(nd,2,-mterms:mterms))
      allocate(pws2(nd,2,-mterms:mterms))

      beta=0
      call p2dnufftterms(eps,beta,nleg)
      iffast=1
cccc      if (nleg.gt. 2*mterms+1) iffast=0
c     
c
c
c     North and South
c
      if (iffast.eq.1) then
         call s2dformnorthsouth_fast(nleg,eps,
     1       nd,cellpars,ns,sources,stoklet,
     2       mterms,pwn1,pwn2,pws1,pws2)
      else
         call s2dformnorthsouth(
     1       nd,cellpars,ns,sources,stoklet,
     2       mterms,pwn1,pwn2,pws1,pws2)
      endif

      if (iffast.eq.1) then
         if (ifppreg .ge. 1) then
            call s2dnorthsoutheval_fast(nleg,eps,
     1          nd,cellpars,mterms,
     2          pwn1,pwn2,pws1,pws2,ns,sources,pot)
         endif
      
         if (ifppregtarg .ge. 1) then
            call s2dnorthsoutheval_fast(nleg,eps,
     1          nd,cellpars,mterms,
     2          pwn1,pwn2,pws1,pws2,nt,targ,pottarg)
         endif
      else
         if (ifppreg .ge. 1) then
            call s2dnorthsoutheval(nd,cellpars,mterms,
     1          pwn1,pwn2,pws1,pws2,ns,sources,pot)
         endif
      
         if (ifppregtarg .ge. 1) then
            call s2dnorthsoutheval(nd,cellpars,mterms,
     1          pwn1,pwn2,pws1,pws2,nt,targ,pottarg)
         endif
      endif
      endif
c	  
c     East and West
c
      if (iper.eq.2) then
         l=1
cccc         call l2dpw(l,eps,xs,ws,nquad,ier)
         ier = int(log10(1/eps))+1
         call lquad(ier,nquad,xs,ws)
         call l2dp1quad(eps,d,eta,xs,ws,nquad)
      elseif (iper.eq.1) then
         call l2dp1quad(eps,d,eta,xs,ws,nquad)
      endif
c
      call prinf('nquad=*',nquad,1)
c
      beta=0
      call p2dnufftterms(eps,beta,nleg)
      iffast=1
cccc      if (nleg .gt. nquad) iffast = 0      
cccc      call prinf('iffast=*',iffast,1)

      allocate(pwe1p(nd,2,nquad),pwe1m(nd,2,nquad))
      allocate(pwe2p(nd,2,nquad),pwe2m(nd,2,nquad))
      allocate(pww1p(nd,2,nquad),pww1m(nd,2,nquad))
      allocate(pww2p(nd,2,nquad),pww2m(nd,2,nquad))
      
      call cpu_time(t1)
      if (iffast.eq.0) then
         call s2dformeastwest(nd,m0,cellpars,
     1       ns,sources,stoklet,nquad,xs,
     2       pwe1p,pwe1m,pwe2p,pwe2m,pww1p,pww1m,pww2p,pww2m)
      elseif (iffast .eq. 1) then
         call s2dformeastwest_fast(nleg,eps,nd,m0,cellpars,
     1       ns,sources,stoklet,nquad,xs,
     2       pwe1p,pwe1m,pwe2p,pwe2m,pww1p,pww1m,pww2p,pww2m)
      endif
      call cpu_time(t2)
      call prin2('time on s2dformeastwest=*',t2-t1,1)
      
      call cpu_time(t1)
      if (iffast.eq.0) then
         if (ifppreg .ge. 1) then
            call s2deastwesteval(nd,m0,cellpars,iper,nquad,xs,ws,
     1          pwe1p,pwe1m,pwe2p,pwe2m,pww1p,pww1m,pww2p,pww2m,
     2          ns,sources,pot)
         endif
      
         if (ifppregtarg .ge. 1) then
            call s2deastwesteval(nd,m0,cellpars,iper,nquad,xs,ws,
     1          pwe1p,pwe1m,pwe2p,pwe2m,pww1p,pww1m,pww2p,pww2m,
     1          nt,targ,pottarg)
         endif
      else
         if (ifppreg .ge. 1) then
            call s2deastwesteval_fast(nleg,eps,
     1          nd,m0,cellpars,iper,nquad,xs,ws,
     1          pwe1p,pwe1m,pwe2p,pwe2m,pww1p,pww1m,pww2p,pww2m,
     2          ns,sources,pot)
         endif
      
         if (ifppregtarg .ge. 1) then
            call s2deastwesteval_fast(nleg,eps,
     1          nd,m0,cellpars,iper,nquad,xs,ws,
     1          pwe1p,pwe1m,pwe2p,pwe2m,pww1p,pww1m,pww2p,pww2m,
     1          nt,targ,pottarg)
         endif
      endif
      call cpu_time(t2)
      call prin2('time on s2deastwesteval=*',t2-t1,1)


c     compute pressure if needed
      ifpgh2=0
      if (ifppreg .ge. 2) ifpgh2=2
      ifpghtarg2=0
      if (ifppregtarg .ge. 2) ifpghtarg2=2

      if (ifppreg .ge. 2 .or. ifppregtarg .ge. 2) then
         allocate(stoklet2(nd,ns))
      endif

      if (ifppreg .ge. 2) then
         allocate(pot2(nd,ns))
         allocate(grad2(nd,2,ns))
         do i=1,ns
            do j=1,2
               do ind=1,nd
                  grad2(ind,j,i)=0
               enddo
            enddo
         enddo
      else
         allocate(pot2(nd,1))
         allocate(grad2(nd,2,1))
      endif

      if (ifppregtarg .ge. 2) then
         allocate(pottarg2(nd,nt))
         allocate(gradtarg2(nd,2,nt))
         do i=1,nt
            do j=1,2
            do ind=1,nd
               gradtarg2(ind,j,i)=0
            enddo
            enddo
         enddo
      else
         allocate(pottarg2(nd,1))
         allocate(gradtarg2(nd,2,1))
      endif

      if (ifppreg .ge. 2 .or. ifppregtarg .ge. 2) then
         do i=1,ns
            do ind=1,nd
               stoklet2(ind,i) = stoklet(ind,1,i)
            enddo
         enddo

         call loglatsum(nd,eps,m0,cellpars,iper,
     1       ns,sources,stoklet2,
     2       ifpgh2,pot2,grad2,hess2,
     3       nt,targ,ifpghtarg2,pottarg2,gradtarg2,
     4       hesstarg2,ier)
         if (ifppreg .ge. 2) then
            do i=1,ns
            do ind=1,nd
               pres(ind,i)=grad2(ind,1,i)
            enddo
            enddo
         endif
         if (ifppregtarg .ge. 2) then
            do i=1,nt
            do ind=1,nd
               prestarg(ind,i)=gradtarg2(ind,1,i)
            enddo
            enddo
         endif

         if (ifppreg .ge. 2) then
            do i=1,ns
               do j=1,2
               do ind=1,nd
                  grad2(ind,j,i)=0
               enddo
               enddo
            enddo
         endif
         
         if (ifppregtarg .ge. 2) then
            do i=1,nt
               do j=1,2
               do ind=1,nd
                  gradtarg2(ind,j,i)=0
               enddo
               enddo
            enddo
         endif

         do i=1,ns
         do ind=1,nd
            stoklet2(ind,i)=stoklet(ind,2,i)
         enddo
         enddo
         call loglatsum(nd,eps,m0,cellpars,iper,
     1       ns,sources,stoklet2,
     2       ifpgh2,pot2,grad2,hess2,
     3       nt,targ,ifpghtarg2,pottarg2,gradtarg2,
     4       hesstarg2,ier)
         if (ifppreg .ge. 2) then
            do i=1,ns
            do ind=1,nd
               pres(ind,i)=pres(ind,i)+grad2(ind,2,i)
            enddo
            enddo
         endif
         if (ifppregtarg .ge. 2) then
            do i=1,nt
            do ind=1,nd
               prestarg(ind,i)=prestarg(ind,i)+gradtarg2(ind,2,i)
            enddo
            enddo
         endif
      endif
      
      return
      end
c
c
c
      subroutine s2dlatsum_stresslet(nd,eps,m0,cellpars,iper,
     1    ns,sources,strslet,strsvec,
     2    ifppreg,pot,pres,
     3    nt,targ,ifppregtarg,pottarg,prestarg,ier)
      implicit real *8 (a-h,o-z)
c       
c     Periodizing operator for the Stokeslet in two dimensions:
c     evaluate all pairwise particle interactions
c     and interactions with targets.
c
c     Compute the velocities
c      
c     v(t_i) = \sum_m \sum_n \sum_j G^{(\rm S)}(t_i-s_j-m e_1-n e_2)  stoklet_j
c
c     where
c          \G^{(\rm S)}(\P)=-\frac{1}{4\pi}(\ln|\P|-\frac{\P \otimes \P}{|\P|^2})
c     is the Stokeslet in 2D.
c    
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
c     nd : number of FMMs (same source and target locations, different stoklet, dipole strengths)
c
c     eps: PFMM precision requested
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
c     stoklet: complex *16 (ns): multipole strengths
c
c     ifppreg    in: integer      
c               flag for evaluating potential, gradient, and pressure
c               at the sources
c               ifppreg = 1, only potential
c               ifppreg = 2, potential and pressure
c               ifppreg = 3, potential, pressure, and gradient 
c      
c     nt: integer:  number of targets
c     targ: real *8 (2,nt):  target locations
c
c     ifppregtarg in: integer
c                flag for evaluating potential, gradient, and pressure
c                at the targets
c                ifppregtarg = 1, only potential
c                ifppregtarg = 2, potential and pressure
c                ifppregtarg = 3, potential, pressure, and gradient
c
c     OUTPUT PARAMETERS:
c
c     pot: complex *16 (nd,2,ns): velocity at source locations
c     pres: complex *16 (nd,ns): pressure at source locations
c
c     pottarg: complex *16 (nd,2,nt): velocity at target locations 
c     prestarg: complex *16 (nd,nt): pressure at target locations 
c
c
c     ier   =  error return code
c                ier=0     =>  normal execution
c                ier=4     =>  not enough memory
c
      real *8 cellpars(*)
      real *8 sources(2,*)
      real *8 strslet(nd,2,*),strsvec(nd,2,*)
      complex *16 ima
      complex *16 pot(nd,2,*),pres(nd,*)
c
      real *8 targ(2,*)
      complex *16 pottarg(nd,2,*),prestarg(nd,*)
c
      real *8 xs(1000 000),ws(1000 000)
      complex *16, allocatable :: pwn1(:,:,:,:),pwn2(:,:,:)
      complex *16, allocatable :: pws1(:,:,:,:),pws2(:,:,:)
      
      complex *16, allocatable :: pwe1p(:,:,:,:),pwe1m(:,:,:,:)
      complex *16, allocatable :: pwe2p(:,:,:),pwe2m(:,:,:)
      complex *16, allocatable :: pww1p(:,:,:,:),pww1m(:,:,:,:)
      complex *16, allocatable :: pww2p(:,:,:),pww2m(:,:,:)
c
      complex *16, allocatable :: stoklet2(:,:)
      complex *16, allocatable :: pot2(:,:)
      complex *16, allocatable :: pottarg2(:,:)
      complex *16, allocatable :: grad2(:,:,:)
      complex *16, allocatable :: gradtarg2(:,:,:)
      complex *16 hess2(nd,3,1),hesstarg2(nd,3,1)
c
      data ima/(0.0d0,1.0d0)/
c
c
c     needs to fix this so that mterms depends on the required precision
c     
      pi = 4*datan(1.0d0)

      d = cellpars(1)
      eta = cellpars(2)

      if (iper.eq.2) then
         mterms = ceiling(d/eta/2/pi*log(1/eps))+10
         call prinf('mterms=*',mterms,1)
      
         allocate(pwn1(nd,2,2,-mterms:mterms))
         allocate(pwn2(nd,2,-mterms:mterms))
         allocate(pws1(nd,2,2,-mterms:mterms))
         allocate(pws2(nd,2,-mterms:mterms))

c
c     North and South
c
         call s2dformnorthsouth_stresslet(
     1       nd,cellpars,ns,sources,strslet,strsvec,
     2       mterms,pwn1,pwn2,pws1,pws2)
         if (ifppreg .ge. 1) then
            call s2dnorthsoutheval_stresslet(nd,cellpars,mterms,
     1          pwn1,pwn2,pws1,pws2,ns,sources,pot)
         endif
      
         if (ifppregtarg .ge. 1) then
            call s2dnorthsoutheval_stresslet(nd,cellpars,mterms,
     1          pwn1,pwn2,pws1,pws2,nt,targ,pottarg)
         endif
      endif
c	  
c     East and West
c
      if (iper.eq.2) then
         l=1
cccc         call l2dpw(l,eps,xs,ws,nquad,ier)
         ier = int(log10(1/eps))+1
         call lquad(ier,nquad,xs,ws)
         call l2dp1quad(eps,d,eta,xs,ws,nquad)
      elseif (iper.eq.1) then
         call l2dp1quad(eps,d,eta,xs,ws,nquad)
      endif
c
      call prinf('nquad=*',nquad,1)
c
      beta=0
      call p2dnufftterms(eps,beta,nleg)
      iffast=0
      if (nleg .gt. nquad) iffast = 0      
      call prinf('iffast=*',iffast,1)

      allocate(pwe1p(nd,2,2,nquad),pwe1m(nd,2,2,nquad))
      allocate(pwe2p(nd,2,nquad),pwe2m(nd,2,nquad))
      allocate(pww1p(nd,2,2,nquad),pww1m(nd,2,2,nquad))
      allocate(pww2p(nd,2,nquad),pww2m(nd,2,nquad))
      
      call s2dformeastwest_stresslet(nd,m0,cellpars,
     1    ns,sources,strslet,strsvec,nquad,xs,
     2    pwe1p,pwe1m,pwe2p,pwe2m,pww1p,pww1m,pww2p,pww2m)
      call cpu_time(t2)
      call prin2('time on s2dformeastwest=*',t2-t1,1)
      
      call cpu_time(t1)
      if (ifppreg .ge. 1) then
         call s2deastwesteval_stresslet(nd,m0,cellpars,iper,nquad,xs,ws,
     1       pwe1p,pwe1m,pwe2p,pwe2m,pww1p,pww1m,pww2p,pww2m,
     2       ns,sources,pot)
      endif
      
      if (ifppregtarg .ge. 1) then
         call s2deastwesteval_stresslet(nd,m0,cellpars,iper,nquad,xs,ws,
     1       pwe1p,pwe1m,pwe2p,pwe2m,pww1p,pww1m,pww2p,pww2m,
     2       nt,targ,pottarg)
      endif
      call cpu_time(t2)
      call prin2('time on s2deastwesteval=*',t2-t1,1)


c     compute pressure if needed
      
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
