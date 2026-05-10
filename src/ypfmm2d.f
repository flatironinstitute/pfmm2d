c
c     $Date$
c     $Revision$
c     
c     Last modified by Shidong Jiang at 8:00pm on 08/25/2021
c      
c     This file contains the periodic FMM routines and some related
c     subroutines for evaluating Yukawa potentials and gradients due to
c     point charges and dipoles. 
c
c     We use K_0/(2pi) as the Green's function.
c      
c     ypfmm2d: charge and dipstr are complex valued, x \in R^2
c
c     Compute the potential
c      
c     P(t_i) = \sum_m \sum_n \sum_j charge_j K_0(\beta |t_i-s_j-m e_1-n e_2| )/(2pi) 
c          + dipstr_j (dipvec_j \dot \grad_j K_0(\beta |t_i-s_j-m e_1-n e_2| )/(2pi)
c
c     or, more precisely,
c
c     P(t_i) = \sum_m \sum_n \sum_j charge_j K_0(\beta |t_i-s_j-m e_1-n e_2| )/(2pi)
c          + dipstr_j (dipvec_j  \dot (t_i-s_j-m e_1 - n e_2))
c          * K_1(\beta |t_i-s_j-m e_1-n e_2| )*\beta/|t_i-s_j-m e_1-n e_2|/(2pi)
c
c     gradient = (P_x, P_y),
c     hessian = (P_xx, P_xy, P_yy).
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
c
c
c    This file contains a set of subroutines for the Yukuwa periodic 
c    FMM. It contains several subroutines that are 
c    user-callable. Following is a brief description of these 
c    subroutines.
c
c    ypfmm2d - Yukawa periodic FMM in R^2: evaluate all pairwise particle
c          interactions (ignoring self-interaction)  +
c          interactions with targets. This subroutines calls hfmm2d for the 
c          center (2m0-1)x3 image cells and y2dlatsuml for the remaining lattice
c          sums.
c      
c    y2dlatsuml - compute remaining lattice sum for the l-th oder
c          multipole expansion for the Yukawa kernel
c
c
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c        this is the end of the debugging code and the beginning 
c        of the Yukawa periodic FMM in R^2
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c
      subroutine ypfmm2d(nd,eps,beta,cellpars,iper,ifnear,
     1    ns,sources,ifcharge,charge,ifdipole,dipstr,dipvec,
     2    ifpgh,pot,grad,hess,
     3    nt,targ,ifpghtarg,pottarg,gradtarg,hesstarg,ier)
      implicit real *8 (a-h,o-z)
c       
c      
c     INPUT PARAMETERS:
c     nd : number of FMMs (same source and target locations, different charge, dipole strengths)
c
c     eps: PFMM precision flag
c
c     beta: real *8, Yukawa parameter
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
c     ns: integer:  number of sources
c     sources: real *8 (2,ns):  source locations
c
c     ifcharge:  charge computation flag
c                ifcharge = 1   =>  include charge contribution
c                                     otherwise do not
c     charge: complex *16 (nd,ns): charge strengths
c
c     ifdipole:  dipole computation flag
c                ifdipole = 1   =>  include dipole contribution
c                                     otherwise do not
c     dipstr: complex *16 (nd,ns): dipole strengths
c     dipvec: real *8 (nd,2,ns): dipole orientation vectors. 
c
c     ifpgh       : flag for computing pot/grad/hess
c                   ifpgh = 1, only potential is computed
c                   ifpgh = 2, potential and gradient are computed
c                   ifpgh = 3, potential, gradient, and hessian 
c                   are computed
c
c     nt: integer:  number of targets
c     targ: real *8 (2,nt):  target locations
c     ifpghtarg   : flag for computing pottarg/gradtarg/hesstarg
c                   ifpghtarg = 1, only potential is computed at targets
c                   ifpghtarg = 2, potential and gradient are 
c                   computed at targets
c                   ifpghtarg = 3, potential, gradient, and hessian are 
c                   computed at targets
c
c     OUTPUT PARAMETERS:
c
c     pot: complex *16 (nd,ns): potential at source locations
c     grad: complex *16 (nd,2,ns): gradient  at source locations
c     hess: complex *16 (nd,3,ns): hessian at source locations
c     pottarg: complex *16 (nd,nt): potential at target locations 
c     gradtarg: complex *16 (nd,2,nt): gradient  at target locations 
c     hesstarg: complex *16 (nd,3,nt): hessian at target locations
c
c
c     ier   =  error return code
c                ier=0     =>  normal execution
c                ier=4     =>  cannot allocate tree workspace
c                ier=8     =>  cannot allocate bulk FMM  workspace
c                ier=16    =>  cannot allocate mpole expansion
c                              workspace in FMM
c
c
      real *8 cellpars(*)
      real *8 sources(2,*)
      complex *16 charge(nd,*)
      complex *16 dipstr(nd,*)
      real *8 dipvec(nd,2,*)
      complex *16 pot(nd,*)
      complex *16 grad(nd,2,*)
      complex *16 hess(nd,3,*)
c
      real *8 targ(2,*)
      complex *16 pottarg(nd,*)
      complex *16 gradtarg(nd,2,*)        
      complex *16 hesstarg(nd,3,*)
c      
      real *8, allocatable :: sim(:,:)
      real *8, allocatable :: targets(:,:)
c      
      complex *16, allocatable :: charge1(:,:)
      complex *16, allocatable :: dipstr1(:,:)
      complex *16, allocatable :: mpole(:,:,:)
      real *8, allocatable :: dipvec1(:,:,:)
      complex *16, allocatable :: pot1(:,:)
      complex *16, allocatable :: grad1(:,:,:)
      complex *16, allocatable :: hess1(:,:,:)
      complex *16, allocatable :: pottarg1(:,:)
      complex *16, allocatable :: gradtarg1(:,:,:)
      complex *16, allocatable :: hesstarg1(:,:,:)
c
      complex *16 ima,zbeta
      data ima/(0.0d0,1.0d0)/
c
c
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
c
c     image sources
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

c     image charges
      if (ifcharge .eq. 1) then
         allocate(charge1(nd,nsim))
         k=0
         do nc=1,ncell
            do i=1,ns
               k=k+1
               do j=1,nd
                  charge1(j,k)=charge(j,i)
               enddo
            enddo
         enddo
      else
         allocate(charge1(nd,1))
      endif
c     image dipoles      
      if (ifdipole .eq. 1) then
         allocate(dipstr1(nd,nsim))
         allocate(dipvec1(nd,2,nsim))
         k=0
         do nc=1,ncell
            do i=1,ns
               k=k+1
               do j=1,nd
                  dipstr1(j,k)=dipstr(j,i)
               enddo
            enddo
         enddo
         k=0
         do nc=1,ncell
            do i=1,ns
               k=k+1
               do j=1,nd
                  dipvec1(j,1,k)=dipvec(j,1,i)
                  dipvec1(j,2,k)=dipvec(j,2,i)
               enddo
            enddo
         enddo
      else
         allocate(dipstr1(nd,1))
         allocate(dipvec1(nd,2,1))
      endif

c     treat sources as targets in the FMM call
      ntot=0

      if (ifpgh .gt. 0) then
         ntot = ntot+ns
      endif
      
      if (ifpghtarg .gt. 0) then
         ntot = ntot+nt
      endif
      
      allocate(targets(2,ntot))

      k=0
      if (ifpghtarg .gt. 0) then
         do i=1,nt
            k=k+1
            targets(1,k)=targ(1,i)
            targets(2,k)=targ(2,i)
         enddo
      endif

c     treat sources as targets in the FMM call
      if (ifpgh .gt. 0) then
         do i=1,ns
            k=k+1
            targets(1,k)=sources(1,i)
            targets(2,k)=sources(2,i)
         enddo
      endif

c     initialize to zero
      if (ifpgh .ge. 1) then
         allocate(pot1(nd,ns))
         do i=1,ns
            do j=1,nd
               pot(j,i)=0
            enddo
         enddo
      else
         allocate(pot1(nd,1))
      endif
      if (ifpghtarg .ge. 1) then
         do i=1,nt
            do j=1,nd
               pottarg(j,i)=0
            enddo
         enddo
      endif
      
      if( ifpgh .ge. 2 ) then
         allocate(grad1(nd,2,ns))
         do i=1,ns
            do j=1,nd
               grad(j,1,i)=0
               grad(j,2,i)=0
            enddo
         enddo
      else
         allocate(grad1(nd,2,1))
      endif
      if( ifpghtarg .ge. 2 ) then
         do i=1,nt
         do j=1,nd
            gradtarg(j,1,i)=0
            gradtarg(j,2,i)=0
         enddo
         enddo
      endif

      if( ifpgh .eq. 3 ) then
         allocate(hess1(nd,3,ns))
         do i=1,ns
         do j=1,nd
            hess(j,1,i)=0
            hess(j,2,i)=0
            hess(j,3,i)=0
         enddo
         enddo
      else
         allocate(hess1(nd,3,1))
      endif
      if( ifpghtarg .eq. 3 ) then
         do i=1,nt
         do j=1,nd
            hesstarg(j,1,i)=0
            hesstarg(j,2,i)=0
            hesstarg(j,3,i)=0
         enddo
         enddo
      endif
      
      if( ifpgh .gt. 0 .or. ifpghtarg .gt. 0) then
         allocate(pottarg1(nd,ntot))
      else
         allocate(pottarg1(nd,1))
      endif
c 
      if( ifpgh .gt. 1 .or. ifpghtarg .gt. 1) then     
         allocate(gradtarg1(nd,2,ntot))
      else
         allocate(gradtarg1(nd,2,1))
      endif
c
      if( ifpgh .gt. 2 .or. ifpghtarg .gt. 2) then      
         allocate(hesstarg1(nd,3,ntot))
      else
         allocate(hesstarg1(nd,3,1))
      endif
c
c
c      
c
c
      if (ifnear.eq.1) then
c
c     wavenumber has to be complex for the Helmholtz FMM
c      
      zbeta = ima*beta
c
      iper0 = 0
      ifpgh1=0
      ifpghtarg1=ifpgh
      if (ifpghtarg .gt. ifpgh) ifpghtarg1=ifpghtarg
c    
c     call the Helmholtz FMM on the center (2m0-1)*3 cells.      
      call cpu_time(t1)
C$    t1=omp_get_wtime()
      call hfmm2d(nd,eps,zbeta,nsim,sim,ifcharge,charge1,
     1    ifdipole,dipstr1,dipvec1,iper0,
     2    ifpgh1,pot1,grad1,hess1,
     2    ntot,targets,ifpghtarg1,pottarg1,gradtarg1,
     3    hesstarg1,ier)

c     direct calculation on the interactions
cccc      n1=-m0+1
cccc      n2=m0-1
cccc      m1=-n0
cccc      m2=+n0
cccc      l=0
cccc      call klpotgrid(nd,l,beta,cellpars,ns,sources,charge,
cccc     1    n1,n2,m1,m2,ntot,targets,ifpghtarg1,pottarg1,
cccc     2    gradtarg1,hesstarg1)
      
c
      call cpu_time(t2)
C$    t2=omp_get_wtime()
c       
      call prin2('fmm on (2m0-1)x3 image cells (sec)=*',t2-t1,1)
      tfmm = t2-t1
      endif
c

      nterms = 0
      if (ifdipole .eq. 1) then
         nterms = 1
      endif
      allocate(mpole(nd,-nterms:nterms,ns))

      do i = 1,ns
         do j = -nterms,nterms
         do ind=1,nd
            mpole(ind,j,i) = 0
         enddo
         enddo
         if (ifcharge .eq. 1) then
            do ind=1,nd
               mpole(ind,0,i) = charge(ind,i)
            enddo
         endif
         if (ifdipole .eq. 1) then
            do ind=1,nd
               mpole(ind,-1,i) = beta*dipstr(ind,i)
     1             *(dipvec(ind,1,i)+ima*dipvec(ind,2,i))/2
               mpole(ind,1,i) = beta*dipstr(ind,i)
     1             *(dipvec(ind,1,i)-ima*dipvec(ind,2,i))/2
            enddo
         endif
      enddo

      call cpu_time(t1)
C$    t1=omp_get_wtime()
      call y2dmplatsum(nd,eps,beta,m0,cellpars,iper,
     1       ns,sources,nterms,mpole,
     2       ifpgh,pot,grad,hess,
     3       nt,targ,ifpghtarg,pottarg,gradtarg,hesstarg,ier)
      call cpu_time(t2)
C$    t2=omp_get_wtime()
      call prin2('time on lattice sum (sec)=*', t2-t1,1)
      tper = t2-t1

cccc      iw=70
cccc 4800 format(2x, '&', 2x, F6.2, 2x,'&', 2x, F6.2, 2x)
cccc      write(iw,4800,advance="no") tper, tfmm
c
c
      if (ifpgh .gt. 0) then
         k=0
         if (ifpghtarg .gt. 0) then
            k=k+nt
         endif
         if (ifpgh .ge. 1) then
            do i=1,ns
            do ind=1,nd
               pot1(ind,i)=pottarg1(ind,k+i)
            enddo
            enddo
         endif
         if (ifpgh .ge. 2) then
            do i=1,ns
            do ind=1,nd
               grad1(ind,1,i)=gradtarg1(ind,1,k+i)
               grad1(ind,2,i)=gradtarg1(ind,2,k+i)
            enddo
            enddo
         endif
         if (ifpgh .eq. 3) then
            do i=1,ns
            do ind=1,nd
               hess1(ind,1,i)=hesstarg1(ind,1,k+i)
               hess1(ind,2,i)=hesstarg1(ind,2,k+i)
               hess1(ind,3,i)=hesstarg1(ind,3,k+i)
            enddo
            enddo
         endif
         
         call addpotentialz(nd,ns,ifpgh,pot,grad,hess,
     1       pot1,grad1,hess1)
      endif
      
      if (ifpghtarg .gt. 0) then
         call addpotentialz(nd,nt,ifpghtarg,pottarg,gradtarg,
     1       hesstarg,pottarg1,gradtarg1,hesstarg1)
      endif
      
      return
      end
c      
c     
c     
c        
c
      subroutine y2dmplatsum(nd,eps,beta,m0,cellpars,iper,
     1    ns,sources,nterms,mpole,
     2    ifpgh,pot,grad,hess,
     3    nt,targ,ifpghtarg,pottarg,gradtarg,hesstarg,ier)
      implicit real *8 (a-h,o-z)
c       
c     Periodizing operator for the Yukawa kernel in two dimensions:
c     evaluate all pairwise particle interactions
c     and interactions with targets.
c
c     Compute the periodic Yukawa multipole expansion
c
c     P(t_i) = \sum_m \sum_n \sum_j \sum_l M_lj K_l(\beta |t_i-s_j-m e_1-n e_2|) 
c                                   * e^{i l \theta_{ijmn}}/(2pi),
c      
c     where \theta_{ijmn} is the polar angle of the complex number
c     t_j - s_j -m e_1 - n e_2.
c
c
c     gradient = (P_x, P_y),
c     hessian = (P_xx, P_xy, P_yy).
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
c     nd : number of FMMs
c
c     eps: precision requested
c
c     beta: real *8, Yukawa parameter
c      
c     m0: integer, the center [-m0+1,m0-1] cells in the east-west direction are
c                   excluded in the summation over m.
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
c     nterms - integer, order of multipole expansions
c     mpole - complex *16 (-nterms:nterms,ns): multipole strengths
c
c     ifpgh       : flag for computing pot/grad/hess
c                   ifpgh = 1, only potential is computed
c                   ifpgh = 2, potential and gradient are computed
c                   ifpgh = 3, potential, gradient, and hessian 
c                   are computed
c     nt: integer:  number of targets
c     targ: real *8 (2,nt):  target locations
c     ifpghtarg   : flag for computing pottarg/gradtarg/hesstarg
c                   ifpghtarg = 1, only potential is computed at targets
c                   ifpghtarg = 2, potential and gradient are 
c                   computed at targets
c                   ifpghtarg = 3, potential, gradient, and hessian are 
c                   computed at targets
c
c     OUTPUT PARAMETERS:
c
c     pot: complex *16 (nd,ns): potential at source locations
c     grad: complex *16 (nd,2,ns): gradient  at source locations
c     hess: complex *16 (nd,3,ns): hessian at source locations
c     pottarg: complex *16 (nd,nt): potential at target locations 
c     gradtarg: complex *16 (nd,2,nt): gradient  at target locations 
c     hesstarg: complex *16 (nd,3,nt): hessian at target locations
c
c
c     ier   =  error return code
c                ier=0     =>  normal execution
c                ier=4     =>  cannot allocate tree workspace
c                ier=8     =>  cannot allocate bulk FMM  workspace
c                ier=16    =>  cannot allocate mpole expansion
c                              workspace in FMM
c
      integer ns, nterms, mterms
      real *8 cellpars(*)
      real *8 sources(2,*)
      complex *16 mpole(nd,-nterms:nterms,ns)
      complex *16 ima
      complex *16 pot(nd,*)
      complex *16 grad(nd,2,*)
      complex *16 hess(nd,3,*)
c
      real *8 targ(2,*)
      complex *16 pottarg(nd,*)
      complex *16 gradtarg(nd,2,*)        
      complex *16 hesstarg(nd,3,*)
c
      real *8 xnodes(1000 000),weights(1000 000)

      real *8, allocatable :: dtot(:)
      complex *16, allocatable :: pwexps(:,:), pwexpn(:,:)
      complex *16,allocatable:: pwwp(:,:), pwwm(:,:)
      complex *16,allocatable:: pwep(:,:), pwem(:,:)
      complex *16,allocatable:: pw0(:,:), pw1(:,:), ztot(:)
      
c
      data ima/(0.0d0,1.0d0)/
c
c
c     needs to fix this so that mterms depends on the required precision
c
      pi = 4*datan(1.0d0)
      
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)

c     check for small beta, tolerance for charge neutrality

      ifsmallbeta = 0
      if (beta .lt. 0.5d0) ifsmallbeta=1
      epsneut = 1d-12

c     There is the north-south part for doubly periodic case
      if (iper .eq. 2) then
      c1=log(1/eps)+log(d/eta)
      c1=log(1/eps)/eta
      if (c1 .lt. beta) then
         mterms = 5
      else
         mterms = ceiling(d/2/pi*sqrt(c1*c1-beta*beta))+25
cccc         mterms = ceiling(d/eta/2/pi*c1)+5
      endif
      call prinf('mterms=*',mterms,1)
      
      allocate(pwexps(-mterms:mterms,nd),pwexpn(-mterms:mterms,nd))
      allocate(pw0(-2:2,nd),pw1(-1:1,nd),dtot(nd),ztot(nd))
c

c     north and south together...

      call p2dnufftterms(eps,beta,nleg)
      iffast = 1
      if (nleg .gt. 2*mterms+1) iffast = 0

      call cpu_time(t1)
c     $    t1 = omp_get_wtime()
      if (iffast .eq. 1) then
         call y2dmpformnorthsouth_fast(nleg,eps,
     1       nd,beta,cellpars,pwexpn,pwexps,
     1       mterms,ns,sources,nterms,mpole)
      else
         call y2dmpformnorthsouth(nd,beta,cellpars,pwexpn,pwexps,
     1       mterms,ns,sources,nterms,mpole)
      endif         
      call cpu_time(t2)
c     $    t2 = omp_get_wtime()

c     treat small beta stably...
      if (ifsmallbeta .eq. 1) then

         write(*,*) '-------------------------'
         write(*,*) pwexpn(0,1), pwexps(0,1)
         call y2dmpformnorthsouth_smallbeta_aux(nd,beta,
     1        cellpars,pw0,pw1,mterms,pwexps,pwexpn,ns,sources,
     2        nterms,mpole)
         write(*,*) pwexpn(0,1), pwexps(0,1)
         write(*,*) '-------------------------'
         
         do ind = 1,nd
            dtot(ind) = 0
            ztot(ind) = 0
         enddo
         do j = 1,ns
            do ind = 1,nd
               ztot(ind) = ztot(ind) + mpole(ind,0,ns)
               dtot(ind) = dtot(ind) + abs(mpole(ind,0,ns))
            enddo
         enddo
         do ind = 1,nd
            if (abs(ztot(ind)) .lt. epsneut*dtot(ind)) then
               pw0(0,ind) = 0
            endif
         enddo
      endif

      write(*,*) 'form time north south ', t2-t1
      
      call cpu_time(t1)
c     $    t1 = omp_get_wtime()
      if (iffast .eq. 1) then
         if (ifpgh .eq. 1) then
            call y2dnorthsouthevalp_fast(nleg,eps,
     1          nd,beta,cellpars,pwexpn,pwexps,mterms,
     1          ns,sources,pot)
         elseif (ifpgh .eq. 2) then
            call y2dnorthsouthevalg_fast(nleg,eps,
     1          nd,beta,cellpars,pwexpn,pwexps,mterms,
     1          ns,sources,pot,grad)
         elseif (ifpgh .eq. 3) then
            call y2dnorthsouthevalh_fast(nleg,eps,
     1          nd,beta,cellpars,pwexpn,pwexps,mterms,
     1          ns,sources,pot,grad,hess)
         endif

         if (ifpghtarg .eq. 1) then
            call y2dnorthsouthevalp_fast(nleg,eps,
     1          nd,beta,cellpars,pwexpn,pwexps,mterms,
     1          nt,targ,pottarg)
         elseif (ifpghtarg .eq. 2) then         
            call y2dnorthsouthevalg_fast(nleg,eps,
     1          nd,beta,cellpars,pwexpn,pwexps,mterms,
     1          nt,targ,pottarg,gradtarg)
         elseif (ifpghtarg .eq. 3) then         
            call y2dnorthsouthevalh_fast(nleg,eps,
     1          nd,beta,cellpars,pwexpn,pwexps,mterms,
     1          nt,targ,pottarg,gradtarg,hesstarg)
         endif
      else
         if (ifpgh .eq. 1) then
            call y2dnorthsouthevalp(
     1          nd,beta,cellpars,pwexpn,pwexps,mterms,
     1          ns,sources,pot)
         elseif (ifpgh .eq. 2) then
            call y2dnorthsouthevalg(
     1          nd,beta,cellpars,pwexpn,pwexps,mterms,
     1          ns,sources,pot,grad)
         elseif (ifpgh .eq. 3) then
            call y2dnorthsouthevalh(
     1          nd,beta,cellpars,pwexpn,pwexps,mterms,
     1          ns,sources,pot,grad,hess)
         endif

         if (ifpghtarg .eq. 1) then
            call y2dnorthsouthevalp(
     1          nd,beta,cellpars,pwexpn,pwexps,mterms,
     1          nt,targ,pottarg)
         elseif (ifpghtarg .eq. 2) then         
            call y2dnorthsouthevalg(
     1          nd,beta,cellpars,pwexpn,pwexps,mterms,
     1          nt,targ,pottarg,gradtarg)
         elseif (ifpghtarg .eq. 3) then         
            call y2dnorthsouthevalh(
     1          nd,beta,cellpars,pwexpn,pwexps,mterms,
     1          nt,targ,pottarg,gradtarg,hesstarg)
         endif
      endif


      if (ifsmallbeta .eq. 1) then
         if (ifpgh .eq. 1) then
            call y2dnorthsouthevalauxp(nd,beta,cellpars,pw0,pw1,
     1           ns,sources,pot)
         endif
         if (ifpgh .eq. 2) then
            call y2dnorthsouthevalauxg(nd,beta,cellpars,pw0,pw1,
     1           ns,sources,pot,grad)
         endif
         if (ifpgh .eq. 3) then
            call y2dnorthsouthevalauxh(nd,beta,cellpars,pw0,pw1,
     1           ns,sources,pot,grad,hess)
         endif
         if (ifpghtarg .eq. 1) then
            call y2dnorthsouthevalauxp(nd,beta,cellpars,pw0,pw1,
     1           nt,targ,pottarg)
         endif
         if (ifpghtarg .eq. 2) then
            call y2dnorthsouthevalauxg(nd,beta,cellpars,pw0,pw1,
     1           nt,targ,pottarg,gradtarg)
         endif
         if (ifpghtarg .eq. 3) then
            call y2dnorthsouthevalauxh(nd,beta,cellpars,pw0,pw1,
     1           nt,targ,pottarg,gradtarg,hesstarg)
         endif
      endif
      
      call cpu_time(t2)
      
c$    t2 = omp_get_wtime()      

      write(*,*) 'eval time north south ', t2-t1
      endif
c     
cc	  
c     east and west together
c
c
c     Note: the quadrature has to be accurate for tbeta, not beta!!!
c
      tbeta = beta*d
      print *, 'tbeta=', tbeta, 'iper=', iper
      if (iper.eq.2) then
         call y2dpw(xnodes,weights,nquad)
		 call yquad12(ier,tbeta,nquad,xnodes,weights)
         if (eps.lt.1d-10) then
cccc            call yquad15(ier,tbeta,nquad,xnodes,weights)
cccc         else
cccc            call yquad12(ier,tbeta,nquad,xnodes,weights)
         endif
         call y2dp1quad(eps,tbeta,d,eta,xnodes,weights,nquad)
      else
         call y2dp1quad(eps,tbeta,d,eta,xnodes,weights,nquad)
      endif
ccc	  call yquad12(ier,tbeta,nquad,xnodes,weights)
      call prinf('nquad=*',nquad,1)
c
      allocate(pwwp(nquad,nd),pwwm(nquad,nd))
      allocate(pwep(nquad,nd),pwem(nquad,nd))

      call p2dnufftterms(eps,beta,nleg)
      iffast = 1
      if (nleg .gt. nquad) iffast = 0
      call prinf('iffast=*',iffast,1)
      call cpu_time(t1)
      if (iffast.eq.0) then
         call y2dmpformeastwest(nd,tbeta,m0,cellpars,iper,nquad,xnodes,
     1       pwwp,pwwm,pwep,pwem,ns,sources,nterms,mpole)
      elseif (iffast.eq.1) then
         call y2dmpformeastwest_fast(nleg,eps,
     1       nd,tbeta,m0,cellpars,iper,nquad,xnodes,
     2       pwwp,pwwm,pwep,pwem,ns,sources,nterms,mpole)
      endif
      call cpu_time(t2)
      call prin2('time on y2dformeastwest=*',t2-t1,1)

      call cpu_time(t1)
      if (iffast .eq. 0) then
         if (ifpgh .eq. 1) then      
            call y2deastwestevalp(nd,tbeta,cellpars,
     1          pwwp,pwwm,pwep,pwem,
     2          nquad,xnodes,weights,ns,sources,pot)
         elseif (ifpgh .eq. 2) then      
            call y2deastwestevalg(nd,tbeta,cellpars,
     1          pwwp,pwwm,pwep,pwem,
     2          nquad,xnodes,weights,ns,sources,pot,grad)
         elseif (ifpgh .eq. 3) then      
            call y2deastwestevalh(nd,tbeta,cellpars,
     1          pwwp,pwwm,pwep,pwem,
     2          nquad,xnodes,weights,ns,sources,pot,grad,hess)
         endif

         if (ifpghtarg .eq. 1) then      
            call y2deastwestevalp(nd,tbeta,cellpars,
     1          pwwp,pwwm,pwep,pwem,
     2          nquad,xnodes,weights,nt,targ,pottarg)
         elseif (ifpghtarg .eq. 2) then      
            call y2deastwestevalg(nd,tbeta,cellpars,
     1          pwwp,pwwm,pwep,pwem,
     2          nquad,xnodes,weights,nt,targ,pottarg,gradtarg)
         elseif (ifpghtarg .eq. 3) then      
            call y2deastwestevalh(nd,tbeta,cellpars,
     1          pwwp,pwwm,pwep,pwem,
     2          nquad,xnodes,weights,nt,targ,pottarg,gradtarg,hesstarg)
         endif
      elseif (iffast.eq.1) then
         if (ifpgh .eq. 1) then      
            call y2deastwestevalp_fast(nleg,eps,nd,tbeta,cellpars,
     1          pwwp,pwwm,pwep,pwem,
     2          nquad,xnodes,weights,ns,sources,pot)
         elseif (ifpgh .eq. 2) then      
            call y2deastwestevalg_fast(nleg,eps,nd,tbeta,cellpars,
     1          pwwp,pwwm,pwep,pwem,
     2          nquad,xnodes,weights,ns,sources,pot,grad)
         elseif (ifpgh .eq. 3) then      
            call y2deastwestevalh_fast(nleg,eps,nd,tbeta,cellpars,
     1          pwwp,pwwm,pwep,pwem,
     2          nquad,xnodes,weights,ns,sources,pot,grad,hess)
         endif

         if (ifpghtarg .eq. 1) then      
            call y2deastwestevalp_fast(nleg,eps,nd,tbeta,cellpars,
     1          pwwp,pwwm,pwep,pwem,
     2          nquad,xnodes,weights,nt,targ,pottarg)
         elseif (ifpghtarg .eq. 2) then      
            call y2deastwestevalg_fast(nleg,eps,nd,tbeta,cellpars,
     1          pwwp,pwwm,pwep,pwem,
     2          nquad,xnodes,weights,nt,targ,pottarg,gradtarg)
         elseif (ifpghtarg .eq. 3) then      
            call y2deastwestevalh_fast(nleg,eps,nd,tbeta,cellpars,
     1          pwwp,pwwm,pwep,pwem,
     2          nquad,xnodes,weights,nt,targ,pottarg,gradtarg,hesstarg)
         endif
      endif         
      call cpu_time(t2)
      call prin2('time on y2deastwesteval=*',t2-t1,1)
      
      return
      end
c
c
c
c
      subroutine addpotentialz(nd,nt,ifpgh,pot,grad,hess,
     1    zpot,zgrad,zhess)
      implicit real *8 (a-h,o-z)
c
      complex *16 pot(nd,*),grad(nd,2,*),hess(nd,3,*)
      complex *16 zpot(nd,*),zgrad(nd,2,*),zhess(nd,3,*)
c
      if (ifpgh .ge. 1) then
         do i=1,nt
         do ind=1,nd
            pot(ind,i)=pot(ind,i)+zpot(ind,i)
         enddo
         enddo
      endif

      if (ifpgh .ge. 2) then
         do i=1,nt
         do ind=1,nd
            grad(ind,1,i) = grad(ind,1,i)+zgrad(ind,1,i)
            grad(ind,2,i) = grad(ind,2,i)+zgrad(ind,2,i)
         enddo
         enddo
      endif

      if (ifpgh .eq. 3) then
         do i=1,nt
         do ind=1,nd
            hess(ind,1,i) = hess(ind,1,i)+zhess(ind,1,i)
            hess(ind,2,i) = hess(ind,2,i)+zhess(ind,2,i)
            hess(ind,3,i) = hess(ind,3,i)+zhess(ind,3,i)
         enddo
         enddo
      endif

      return
      end
c
c
c
