ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c      
c     Last modified by Shidong Jiang on 08/25/2021
c
c     Periodic FMM for the Laplace kernel in R^2.
c      
c     evaluate all pairwise particle interactions (ignoring self-interaction)
c     and interactions with targets.
c
c     We use log(r) for the Green's function.
c   
c     charge and dipstr are complex valued.
c
c     It is user's resposibility to ensure that if charges are present,
c     then they must satisfy the charge neutral condition:
c
c                    sum_j charge_j = 0.
c
c
c     Compute the potential
c
c     P(t_i) = \sum_m \sum_n \sum_j charge_j \log |t_i-s_j-m e_1-n e_2|
c     + dipstr_j (dipvec_j \dot \grad_j log|t_i-s_j-m e_1 - n e_2|)
c
c     or equivalently,
c
c     P(t_i) = \sum_m \sum_n charge_j \sum_j \log |t_i-s_j-m e_1-n e_2|
c     + dipstr_j (dipvec_j \dot (t_i-s_j-m e_1 - n e_2))
c     * (-1/|t_i-s_j-m e_1 - n e_2|^2)
c
c     gradient = (P_x, P_y),
c     hessian = (P_xx, P_xy, P_yy).
c
c     Here e_1 = (d,0), e_2 = (xi,eta) are vectors specifying the fundamental
c     unit cell, t_i are target locations, s_j are
c     source locations.
c
c     The cell is oriented in such a way that xi^2+eta^2 <= d^2, i.e.,
c     the long side is parallel to the x-axis.
c      
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c
c
c    This file contains a set of subroutines for the Laplace periodic 
c    FMM. It contains several subroutines that are 
c    user-callable. Following is a brief description of these 
c    subroutines.
c
c    lpfmm2d - periodic FMM for the Laplace kernel in R^2.
c          almost the same user interface as lfmm2d except that
c          the parameters describing the fundamental unit cell
c          are added.
c
c    l2dlatsum - compute the remaining lattice sum using the plane
c          wave expansion for a given set of charges and dipoles.
c
c    loglatsum - compute the remaining lattice sum using the plane
c          wave expansion for the logarithmic potential log|r|.
c          Note that the logarithmic potential is real.
c      
c    l2dlatsuml - compute the remaining lattice sum using the plane
c          wave expansion for the l-th order multipole 1/z^l, l>=1.
c
c-----------------------------------------------------------------------

      subroutine lpfmm2d(nd,eps,cellpars,iper,ifnear,
     1    ns,sources,ifcharge,charge,ifdipole,dipstr,dipvec,
     2    ifpgh,pot,grad,hess,
     3    nt,targ,ifpghtarg,pottarg,gradtarg,hesstarg,ier)
      implicit real *8 (a-h,o-z)
c       
c      
c     INPUT PARAMETERS:
c     nd : number of FMMs (same source and target locations, different charge, dipole strengths)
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
      real *8, allocatable :: dipvec1(:,:,:)
      complex *16, allocatable :: pot1(:,:)
      complex *16, allocatable :: grad1(:,:,:)
      complex *16, allocatable :: hess1(:,:,:)
      complex *16, allocatable :: pottarg1(:,:)
      complex *16, allocatable :: gradtarg1(:,:,:)
      complex *16, allocatable :: hesstarg1(:,:,:)
c
      integer nterms
c	  
      complex *16 ima
      data ima/(0.0d0,1.0d0)/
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
cccc      m0=4
      call prinf('m0=*',m0,1)

      if (iper .eq. 1) then
         n0 = 0
      elseif (iper .eq. 2) then
         n0 = 1
      endif
c     
c     ncell is the total number of image cells excluded from the lattice sum
      ncell = (2*m0-1)*(2*n0+1)
c     nsim is the total number of image sources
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
c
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
      call cpu_time(t1)
      call l2dlatsum(nd,eps,m0,cellpars,iper,
     1    ns,sources,ifcharge,charge,ifdipole,dipstr,dipvec,
     2    ifpgh,pot,grad,hess,
     3    nt,targ,ifpghtarg,pottarg,gradtarg,hesstarg,ier)
      call cpu_time(t2)

      call prin2('time on lattice sum (sec)=*', t2-t1,1)
      tper=t2-t1
c
c
c      
      
c    
c     call the FMM with sources in the center (2m0-1)x3 image cells
c     and treat sources in the fundamental unit cell as target if ifpgh>=1
c
      if (ifnear.eq.1) then
      iper1=0
      ifpgh1=0
      ifpghtarg1=ifpgh
      if (ifpghtarg .gt. ifpgh) ifpghtarg1=ifpghtarg

      call cpu_time(t1)
C$        t1=omp_get_wtime()
      call lfmm2d(nd,eps,nsim,sim,ifcharge,charge1,
     1    ifdipole,dipstr1,dipvec1,iper1,
     2    ifpgh1,pot1,grad1,hess1,
     2    ntot,targets,ifpghtarg1,pottarg1,gradtarg1,
     3    hesstarg1,ier)
      call cpu_time(t2)
C$        t2=omp_get_wtime()
      tfmm=t2-t1
      endif
c       
c
cccc      iw=70
cccc 4800 format(2x, '&', 2x, F6.2, 2x,'&', 2x, F6.2, 2x)
cccc      write(iw,4800,advance="no") tper, tfmm
      
      call prin2('after fmm, time (sec)=*',t2-t1,1)
      if (ifpgh .gt. 0) then
         k=0
         if (ifpghtarg .gt. 0) then
            k=k+nt
         endif
         if (ifpgh .ge. 1) then
            do i=1,ns
               do j=1,nd
                  pot1(j,i)=pottarg1(j,k+i)
               enddo
            enddo
         endif
         if (ifpgh .ge. 2) then
            do i=1,ns
               do j=1,nd
                  grad1(j,1,i)=gradtarg1(j,1,k+i)
                  grad1(j,2,i)=gradtarg1(j,2,k+i)
               enddo
            enddo
         endif
         if (ifpgh .eq. 3) then
            do i=1,ns
               do j=1,nd
                  hess1(j,1,i)=hesstarg1(j,1,k+i)
                  hess1(j,2,i)=hesstarg1(j,2,k+i)
                  hess1(j,3,i)=hesstarg1(j,3,k+i)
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
      subroutine l2dlatsum(nd,eps,m0,cellpars,iper,
     1    ns,sources,ifcharge,charge,ifdipole,dipstr,dipvec,
     2    ifpgh,pot,grad,hess,
     3    nt,targ,ifpghtarg,pottarg,gradtarg,hesstarg,ier)
      implicit real *8 (a-h,o-z)
c       
c     Periodizing operator for the Laplace kernel in two dimensions:
c     evaluate all pairwise particle interactions
c     and interactions with targets.
c
c     We use log(r) for the Green's function.
c   
c     charge and dipstr are complex valued.
c
c     Compute the potential
c
c     P(t_i) = \sum_m\sum_n \sum_j charge_j \log |t_i-s_j-m e_1-n e_2|
c     + dipstr_j (dipvec_j \dot \grad_j log|t_i-s_j-m e_1 - n e_2|)
c
c     or equivalently,
c
c     P(t_i) = \sum_m\sum_n \sum_j charge_j \log |t_i-s_j-m e_1-n e_2|
c     + dipstr_j (dipvec_j \dot (t_i-s_j-m e_1 - n e_2))
c     * (-1/|t_i-s_j-m e_1 - n e_2|^2)
c
c     gradient = (P_x, P_y),
c     hessian = (P_xx, P_xy, P_yy).
c
c     Here e_1 = (d,0), e_2 = (xi,eta) are vectors specifying the fundamental
c     unit cell, t_i are target locations, s_j are source locations, 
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
c     nd : number of FMMs 
c     eps: requested precision 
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
      real *8 cellpars(*)
      real *8 sources(2,*)
      complex *16 charge(nd,*)
      complex *16 dipstr(nd,*)
      real *8 dipvec(nd,2,*)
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
      complex *16, allocatable :: dipstr1(:,:)
      complex *16, allocatable :: pot1(:,:)
      complex *16, allocatable :: grad1(:,:,:)
      complex *16, allocatable :: hess1(:,:,:)
      complex *16, allocatable :: pottarg1(:,:)
      complex *16, allocatable :: gradtarg1(:,:,:)
      complex *16, allocatable :: hesstarg1(:,:,:)
c
      data ima/(0.0d0,1.0d0)/
c
c
      if( ifdipole .eq. 1 ) then
         allocate(dipstr1(nd,ns))
      else
         allocate(dipstr1(nd,1))
      endif
c
      if( ifpgh .ge. 1 ) then
         allocate(pot1(nd,ns))
         do i=1,ns
         do j=1,nd
            pot(j,i)=0
         enddo
         enddo
      else
         allocate(pot1(nd,1))
      endif
c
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
c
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
c
      if( ifpghtarg .ge. 1 ) then
         allocate(pottarg1(nd,nt))
         do i=1,nt
         do j=1,nd
            pottarg(j,i)=0
         enddo
         enddo
      else
         allocate(pottarg1(nd,1))
      endif
c
      if( ifpghtarg .ge. 2 ) then
         allocate(gradtarg1(nd,2,nt))
         do i=1,nt
         do j=1,nd
            gradtarg(j,1,i)=0
            gradtarg(j,2,i)=0
         enddo
         enddo
      else
         allocate(gradtarg1(nd,2,1))
      endif
c
      if( ifpghtarg .eq. 3 ) then
         allocate(hesstarg1(nd,3,nt))
         do i=1,nt
         do j=1,nd
            hesstarg(j,1,i)=0
            hesstarg(j,2,i)=0
            hesstarg(j,3,i)=0
         enddo
         enddo
      else
         allocate(hesstarg1(nd,3,1))
      endif
c
c
c     compute the charge contribution
c      
      if (ifcharge .eq. 1) then
         call loglatsum(nd,eps,m0,cellpars,iper,
     1       ns,sources,charge,ifpgh,pot1,grad1,hess1,
     3       nt,targ,ifpghtarg,pottarg1,gradtarg1,
     4       hesstarg1,ier)
         call addpotentialz(nd,ns,ifpgh,pot,grad,hess,
     1       pot1,grad1,hess1)
         call addpotentialz(nd,nt,ifpghtarg,pottarg,gradtarg,hesstarg,
     1       pottarg1,gradtarg1,hesstarg1)
      endif
c
c
c     compute the dipole contribution
c    
      if( ifdipole .eq. 1 ) then
c
c     need to call 1/z subroutines twice to get the dipole potential
c     first call
c
      do i=1,ns
      do j=1,nd      
         dipstr1(j,i)=-dble(dipstr(j,i))
     1       *(dipvec(j,1,i)+ima*dipvec(j,2,i))
      enddo
      enddo
      
      l=1
      call l2dlatsuml(nd,eps,l,m0,cellpars,iper,
     1    ns,sources,dipstr1,
     2    ifpgh,pot1,grad1,hess1,
     3    nt,targ,ifpghtarg,pottarg1,gradtarg1,
     4    hesstarg1,ier)
      call addpotentialr(nd,ns,ifpgh,pot,grad,hess,
     1    pot1,grad1,hess1)
      call addpotentialr(nd,nt,ifpghtarg,pottarg,gradtarg,hesstarg,
     1    pottarg1,gradtarg1,hesstarg1)
c
c     second call with different dipole strength
c
      do i=1,ns
      do j=1,nd
         dipstr1(j,i)=-aimag(dipstr(j,i))
     1       *(dipvec(j,1,i)+ima*dipvec(j,2,i))
      enddo
      enddo
      
      call l2dlatsuml(nd,eps,l,m0,cellpars,iper,
     1    ns,sources,dipstr1,
     2    ifpgh,pot1,grad1,hess1,
     3    nt,targ,ifpghtarg,pottarg1,gradtarg1,
     4    hesstarg1,ier)
      call addpotentiali(nd,ns,ifpgh,pot,grad,hess,
     1    pot1,grad1,hess1)
      call addpotentiali(nd,nt,ifpghtarg,pottarg,gradtarg,hesstarg,
     1    pottarg1,gradtarg1,hesstarg1)
c     end of the dipole if statement
      endif

      
      return
      end
c
c
c
      subroutine loglatsum(nd,eps,m0,cellpars,iper,
     1    ns,sources,charge,
     2    ifpgh,pot,grad,hess,
     3    nt,targ,ifpghtarg,pottarg,gradtarg,
     4    hesstarg,ier)
      implicit real *8 (a-h,o-z)
c       
c     Periodizing operator for the Laplace kernel in two dimensions:
c     evaluate all pairwise particle interactions
c     and interactions with targets.
c
c     Compute the logarithmic potential
c
c     P(t_i) = \sum_m\sum_n \sum_j charge_j log|t_i-s_j-m e_1-n e_2|
c
c     gradient = (P_x, P_y),
c     hessian = (P_xx, P_xy, P_yy).
c
c     Here e_1 = (d,0), e_2 = (xi,eta) are vectors specifying the fundamental
c     unit cell, t_i are target locations, s_j are source locations, 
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
c     nd : number of FMMs 
c     eps:  requested precision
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
c     charge: complex *16 (nd,ns): charge strengths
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
      real *8 cellpars(*)
      real *8 sources(2,*)
      complex *16 charge(nd,*)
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
      complex *16,allocatable:: pwpw(:,:), pwmw(:,:)
      complex *16,allocatable:: pwpe(:,:), pwme(:,:)
      real *8 xnodes(1000 000),weights(1000 000)
      complex *16, allocatable :: pwn(:,:),pws(:,:)
c
      data ima/(0.0d0,1.0d0)/
c
c
      if( ifpgh .ge. 1 ) then
         do i=1,ns
         do j=1,nd
            pot(j,i)=0
         enddo
         enddo
      endif
c
      if( ifpgh .ge. 2 ) then
         do i=1,ns
         do j=1,nd
            grad(j,1,i)=0
            grad(j,2,i)=0
         enddo
         enddo
      endif
c
      if( ifpgh .eq. 3 ) then
         do i=1,ns
         do j=1,nd
            hess(j,1,i)=0
            hess(j,2,i)=0
            hess(j,3,i)=0
         enddo
         enddo
      endif
c
      if( ifpghtarg .ge. 1 ) then
         do i=1,nt
         do j=1,nd
            pottarg(j,i)=0
         enddo
         enddo
      endif
c
      if( ifpghtarg .ge. 2 ) then
         do i=1,nt
         do j=1,nd
            gradtarg(j,1,i)=0
            gradtarg(j,2,i)=0
         enddo
         enddo
      endif
c
      if( ifpghtarg .eq. 3 ) then
         do i=1,nt
         do j=1,nd
            hesstarg(j,1,i)=0
            hesstarg(j,2,i)=0
            hesstarg(j,3,i)=0
         enddo
         enddo
      endif
c

c     needs to fix this so that mterms depends on the required precision
c      
      pi = 4*datan(1.0d0)
      
      d = cellpars(1)
      eta = cellpars(2)

      if (iper.eq.2) then
      mterms = ceiling(d/eta/2/pi*log(1/eps))+5
      call prinf('mterms=*',mterms,1)
c
c
      allocate(pwn(-mterms:mterms,nd))
      allocate(pws(-mterms:mterms,nd))
c     
c     NORTH and SOUTH
c
      call p2dnufftterms(eps,beta,nleg)

      iffast = 1
      if (nleg .gt. 2*(mterms+1)) iffast=0
      
      call cpu_time(t1)
      if (iffast.eq.1) then
         call logformnorthsouth_fast(nleg,eps,
     1       nd,cellpars,pwn,pws,mterms,
     1       ns,sources,charge)
      else
         call logformnorthsouth(nd,cellpars,pwn,pws,mterms,
     1       ns,sources,charge)
      endif

      if (iffast.eq.1) then
         if (ifpgh.eq.1) then
            call lognorthsouthevalp_fast(nleg,eps,nd,cellpars,
     1          pwn,pws,mterms,ns,sources,pot)
         elseif (ifpgh.eq.2) then
            call lognorthsouthevalg_fast(nleg,eps,nd,cellpars,
     1          pwn,pws,mterms,ns,sources,pot,grad)
         elseif (ifpgh.eq.3) then
            call lognorthsouthevalh_fast(nleg,eps,nd,cellpars,
     1          pwn,pws,mterms,ns,sources,pot,grad,hess)
         endif
c         
         if (ifpghtarg.eq.1) then
            call lognorthsouthevalp_fast(nleg,eps,nd,cellpars,
     1          pwn,pws,mterms,nt,targ,pottarg)
         elseif (ifpghtarg.eq.2) then
            call lognorthsouthevalg_fast(nleg,eps,nd,cellpars,
     1          pwn,pws,mterms,nt,targ,pottarg,gradtarg)
         elseif (ifpghtarg.eq.3) then
            call lognorthsouthevalh_fast(nleg,eps,nd,cellpars,
     1          pwn,pws,mterms,nt,targ,pottarg,gradtarg,hesstarg)
         endif
      else
         if (ifpgh.eq.1) then
            call lognorthsouthevalp(nd,cellpars,pwn,pws,mterms,
     1          ns,sources,pot)
         elseif (ifpgh.eq.2) then
            call lognorthsouthevalg(nd,cellpars,pwn,pws,mterms,
     1          ns,sources,pot,grad)
         elseif (ifpgh.eq.3) then
            call lognorthsouthevalh(nd,cellpars,pwn,pws,mterms,
     1          ns,sources,pot,grad,hess)
         endif
c         
         if (ifpghtarg.eq.1) then
            call lognorthsouthevalp(nd,cellpars,pwn,pws,mterms,
     1          nt,targ,pottarg)
         elseif (ifpghtarg.eq.2) then
            call lognorthsouthevalg(nd,cellpars,pwn,pws,mterms,
     1          nt,targ,pottarg,gradtarg)
         elseif (ifpghtarg.eq.3) then
            call lognorthsouthevalh(nd,cellpars,pwn,pws,mterms,
     1          nt,targ,pottarg,gradtarg,hesstarg)
         endif
      endif
      call cpu_time(t2)
      call prin2('time on lognorthsouth=*',t2-t1,1)
      endif
c
c	  
c     EAST and WEST
c
      l=1
      if (iper.eq.2) then
cccc  call l2dpw(l,eps,xnodes,weights,nquad,ier)
         ier = int(log10(1/eps))+1
         call lquad(ier,nquad,xnodes,weights)
      else
         call l2dp1quad(eps,d,eta,xnodes,weights,nquad)
      endif
      call prinf('nquad=*',nquad,1)
c
      call p2dnufftterms(eps,beta,nleg)

      iffast = 1
      if (nleg .gt. nquad .or. iper.eq.2) iffast = 0      
      
      call prinf('iffast=*',iffast,1)
      allocate(pwpw(nd,nquad),pwmw(nd,nquad))
      allocate(pwpe(nd,nquad),pwme(nd,nquad))
      call cpu_time(t1)
      if (iffast.eq.0) then
         call logformeastwest(nd,m0,cellpars,iper,nquad,xnodes,
     1       pwpw,pwmw,pwpe,pwme,ns,sources,charge)
      elseif (iffast .eq. 1) then
         call logformeastwest_fast(nleg,eps,
     1       nd,m0,cellpars,iper,nquad,xnodes,
     2       pwpw,pwmw,pwpe,pwme,ns,sources,charge)
      endif
      call cpu_time(t2)
      call prin2('time on logformeastwest=*',t2-t1,1)

      
      call cpu_time(t1)
      if (iffast.eq.0) then
         if (ifpgh.eq.1) then
            call logeastwestevalp(nd,cellpars,pwpw,pwmw,pwpe,pwme,
     1          nquad,xnodes,weights,
     2          ns,sources,pot)
         elseif (ifpgh.eq.2) then
            call logeastwestevalg(nd,cellpars,pwpw,pwmw,pwpe,pwme,
     1          nquad,xnodes,weights,
     2          ns,sources,pot,grad)
         elseif (ifpgh.eq.3) then
            call logeastwestevalh(nd,cellpars,pwpw,pwmw,pwpe,pwme,
     1          nquad,xnodes,weights,
     2          ns,sources,pot,grad,hess)
         endif
c     
         if (ifpghtarg.eq.1) then      
            call logeastwestevalp(nd,cellpars,pwpw,pwmw,pwpe,pwme,
     1          nquad,xnodes,weights,
     2          nt,targ,pottarg)
         elseif (ifpghtarg.eq.2) then
            call logeastwestevalg(nd,cellpars,pwpw,pwmw,pwpe,pwme,
     1          nquad,xnodes,weights,
     2          nt,targ,pottarg,gradtarg)
         elseif (ifpghtarg.eq.3) then
            call logeastwestevalh(nd,cellpars,pwpw,pwmw,pwpe,pwme,
     1          nquad,xnodes,weights,
     2          nt,targ,pottarg,gradtarg,hesstarg)
         endif
      else
         if (ifpgh.eq.1) then
            call logeastwestevalp_fast(nleg,eps,
     1          nd,cellpars,pwpw,pwmw,pwpe,pwme,
     1          nquad,xnodes,weights,
     2          ns,sources,pot)
         elseif (ifpgh.eq.2) then
            call logeastwestevalg_fast(nleg,eps,
     1          nd,cellpars,pwpw,pwmw,pwpe,pwme,
     1          nquad,xnodes,weights,
     2          ns,sources,pot,grad)
         elseif (ifpgh.eq.3) then
            call logeastwestevalh_fast(nleg,eps,
     1          nd,cellpars,pwpw,pwmw,pwpe,pwme,
     1          nquad,xnodes,weights,
     2          ns,sources,pot,grad,hess)
         endif
c     
         if (ifpghtarg.eq.1) then      
            call logeastwestevalp_fast(nleg,eps,
     1          nd,cellpars,pwpw,pwmw,pwpe,pwme,
     1          nquad,xnodes,weights,
     2          nt,targ,pottarg)
         elseif (ifpghtarg.eq.2) then
            call logeastwestevalg_fast(nleg,eps,
     1          nd,cellpars,pwpw,pwmw,pwpe,pwme,
     1          nquad,xnodes,weights,
     2          nt,targ,pottarg,gradtarg)
         elseif (ifpghtarg.eq.3) then
            call logeastwestevalh_fast(nleg,eps,
     1          nd,cellpars,pwpw,pwmw,pwpe,pwme,
     1          nquad,xnodes,weights,
     2          nt,targ,pottarg,gradtarg,hesstarg)
         endif
      endif
      
      call cpu_time(t2)
      call prin2('time on logeastwesteval=*',t2-t1,1)
      
c
c
      return
      end
c
c
c
      subroutine l2dlatsuml(nd,eps,l,m0,cellpars,iper,
     1    ns,sources,charge,ifpgh,pot,grad,hess,
     3    nt,targ,ifpghtarg,pottarg,gradtarg,hesstarg,ier)
      implicit real *8 (a-h,o-z)
c       
c     Periodizing operator for the higher order multipoles of the
c     Laplace kernel in two dimensions:
c     evaluate all pairwise particle interactions
c     and interactions with targets.
c
c     Compute the potential
c
c     P(t_i) = \sum_m \sum_n \sum_j charge_j /(t_i-s_j-m e_1-n e_2)^l
c
c     gradient = (P_x, P_y),
c     hessian = (P_xx, P_xy, P_yy).
c
c     Here e_1 = (d,0), e_2 = (xi,eta) are vectors specifying the fundamental
c     unit cell, t_i are target locations, s_j are source locations, 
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
c     nd : number of FMMs 
c     eps:  requested precision
c
c     l: integer, multipole order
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
c     charge: complex *16 (nd,ns): multipole strengths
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
      complex *16 pot(nd,*)
      complex *16 grad(nd,2,*)
      complex *16 hess(nd,3,*)
c
      real *8 targ(2,*)
      complex *16 pottarg(nd,*)
      complex *16 gradtarg(nd,2,*)        
      complex *16 hesstarg(nd,3,*)
c
      complex *16,allocatable:: pwn(:,:),pws(:,:)
      complex *16,allocatable:: pww(:,:),pwe(:,:)
      real *8 xnodes(10 000),weights(10 000)
c
      complex *16 ima
      data ima/(0.0d0,1.0d0)/
c
c
      if( ifpgh .ge. 1 ) then
         do i=1,ns
         do j=1,nd
            pot(j,i)=0
         enddo
         enddo
      endif
c
      if( ifpgh .ge. 2 ) then
         do i=1,ns
         do j=1,nd
            grad(j,1,i)=0
            grad(j,2,i)=0
         enddo
         enddo
      endif
c
      if( ifpgh .eq. 3 ) then
         do i=1,ns
         do j=1,nd
            hess(j,1,i)=0
            hess(j,2,i)=0
            hess(j,3,i)=0
         enddo
         enddo
      endif
c
      if( ifpghtarg .ge. 1 ) then
         do i=1,nt
         do j=1,nd
            pottarg(j,i)=0
         enddo
         enddo
      endif
c
      if( ifpghtarg .ge. 2 ) then
         do i=1,nt
         do j=1,nd
            gradtarg(j,1,i)=0
            gradtarg(j,2,i)=0
         enddo
         enddo
      endif
c
      if( ifpghtarg .eq. 3 ) then
         do i=1,nt
         do j=1,nd
            hesstarg(j,1,i)=0
            hesstarg(j,2,i)=0
            hesstarg(j,3,i)=0
         enddo
         enddo
      endif
c

c     needs to fix this so that mterms depends on the required precision
c      
      pi = 4*datan(1.0d0)

      d = cellpars(1)
      eta = cellpars(2)

      if (iper.eq.2) then
      mterms = ceiling(d/eta/2/pi*log(1/eps))
      call prinf('mterms=*',mterms,1)
c
c
c     
c     NORTH and SOUTH
c
      allocate(pwn(0:mterms,nd))
      allocate(pws(0:mterms,nd))

      beta = 0
      call p2dnufftterms(eps,beta,nleg)

      iffast = 1
      if (nleg .gt. mterms+1) iffast=0

      call cpu_time(t1)
      if (iffast.eq. 1) then
         call l2dformnorthsouth_fast(nleg,eps,
     1       nd,l,cellpars,pwn,pws,mterms,
     2       ns,sources,charge)
      else
         call l2dformnorthsouth(
     1       nd,l,cellpars,pwn,pws,mterms,
     2       ns,sources,charge)
      endif
      
      if (iffast.eq. 1) then
         if (ifpgh.eq.1) then
            call l2dnorthsouthevalp_fast(nleg,eps,
     1          nd,l,cellpars,pwn,pws,mterms,
     2          ns,sources,pot)
         elseif (ifpgh.eq.2) then
            call l2dnorthsouthevalg_fast(nleg,eps,
     1          nd,l,cellpars,pwn,pws,mterms,
     2          ns,sources,pot,grad)
         elseif (ifpgh.eq.3) then
            call l2dnorthsouthevalh_fast(nleg,eps,
     1          nd,l,cellpars,pwn,pws,mterms,
     2          ns,sources,pot,grad,hess)
         endif

         if (ifpghtarg.eq.1) then
            call l2dnorthsouthevalp_fast(nleg,eps,
     1          nd,l,cellpars,pwn,pws,mterms,
     2          nt,targ,pottarg)
         elseif (ifpghtarg.eq.2) then
            call l2dnorthsouthevalg_fast(nleg,eps,
     1          nd,l,cellpars,pwn,pws,mterms,
     2          nt,targ,pottarg,gradtarg)
         elseif (ifpghtarg.eq.3) then
            call l2dnorthsouthevalh_fast(nleg,eps,
     1          nd,l,cellpars,pwn,pws,mterms,
     2          nt,targ,pottarg,gradtarg,hesstarg)
         endif
      else
         if (ifpgh.eq.1) then
            call l2dnorthsouthevalp(
     1          nd,l,cellpars,pwn,pws,mterms,
     2          ns,sources,pot)
         elseif (ifpgh.eq.2) then
            call l2dnorthsouthevalg(
     1          nd,l,cellpars,pwn,pws,mterms,
     2          ns,sources,pot,grad)
         elseif (ifpgh.eq.3) then
            call l2dnorthsouthevalh(
     1          nd,l,cellpars,pwn,pws,mterms,
     2          ns,sources,pot,grad,hess)
         endif
         
         if (ifpghtarg.eq.1) then
            call l2dnorthsouthevalp(
     1          nd,l,cellpars,pwn,pws,mterms,
     2          nt,targ,pottarg)
         elseif (ifpghtarg.eq.2) then
            call l2dnorthsouthevalg(
     1          nd,l,cellpars,pwn,pws,mterms,
     2          nt,targ,pottarg,gradtarg)
         elseif (ifpghtarg.eq.3) then
            call l2dnorthsouthevalh(
     1          nd,l,cellpars,pwn,pws,mterms,
     2          nt,targ,pottarg,gradtarg,hesstarg)
         endif
      endif
      call cpu_time(t2)
      call prin2('time on l2dnorthsouth=*',t2-t1,1)
      endif
c	  
c     WEST and EAST
c
      if (iper.eq.2) then
         call l2dpw(l,eps,xnodes,weights,nquad,ier)
      else
         call l2dp1quad(eps,d,eta,xnodes,weights,nquad)
      endif
      
      call prinf('nquad=*',nquad,1)
c
      beta = 0
      call p2dnufftterms(eps,beta,nleg)

      iffast = 1
      if (nleg .gt. nquad) iffast=0

      call prinf('iffast=*',iffast,1)
      
      allocate(pww(nquad,nd),pwe(nquad,nd))
      call cpu_time(t1)
      if (iffast.eq.0) then
         call l2dformeastwest(nd,l,m0,cellpars,iper,nquad,xnodes,
     1       pww,pwe,ns,sources,charge)
      elseif (iffast .eq. 1) then
         call l2dformeastwest_fast(nleg,eps,
     1       nd,l,m0,cellpars,iper,nquad,xnodes,
     1       pww,pwe,ns,sources,charge)
      endif
      call cpu_time(t2)
      call prin2('time on l2dformeastwest=*',t2-t1,1)

      call cpu_time(t1)
      if (iffast.eq.0) then
         if (ifpgh.eq.1) then
            call l2deastwestevalp(nd,cellpars,pww,pwe,
     1          nquad,xnodes,weights,ns,sources,pot)
         elseif (ifpgh.eq.2) then
            call l2deastwestevalg(nd,cellpars,pww,pwe,
     1          nquad,xnodes,weights,ns,sources,pot,grad)
         elseif (ifpgh.eq.3) then
            call l2deastwestevalh(nd,cellpars,pww,pwe,
     1          nquad,xnodes,weights,ns,sources,pot,grad,hess)
         endif
c     
         if (ifpghtarg.eq.1) then      
            call l2deastwestevalp(nd,cellpars,pww,pwe,
     1          nquad,xnodes,weights,nt,targ,pottarg)
         elseif (ifpghtarg.eq.2) then
            call l2deastwestevalg(nd,cellpars,pww,pwe,
     1          nquad,xnodes,weights,nt,targ,pottarg,gradtarg)
         elseif (ifpghtarg.eq.3) then
            call l2deastwestevalh(nd,cellpars,pww,pwe,
     1          nquad,xnodes,weights,nt,targ,pottarg,gradtarg,hesstarg)
         endif
      else
         if (ifpgh.eq.1) then
            call l2deastwestevalp_fast(nleg,eps,nd,cellpars,pww,pwe,
     1          nquad,xnodes,weights,ns,sources,pot)
         elseif (ifpgh.eq.2) then
            call l2deastwestevalg_fast(nleg,eps,nd,cellpars,pww,pwe,
     1          nquad,xnodes,weights,ns,sources,pot,grad)
         elseif (ifpgh.eq.3) then
            call l2deastwestevalh_fast(nleg,eps,nd,cellpars,pww,pwe,
     1          nquad,xnodes,weights,ns,sources,pot,grad,hess)
         endif
c     
         if (ifpghtarg.eq.1) then      
            call l2deastwestevalp_fast(nleg,eps,nd,cellpars,pww,pwe,
     1          nquad,xnodes,weights,nt,targ,pottarg)
         elseif (ifpghtarg.eq.2) then
            call l2deastwestevalg_fast(nleg,eps,nd,cellpars,pww,pwe,
     1          nquad,xnodes,weights,nt,targ,pottarg,gradtarg)
         elseif (ifpghtarg.eq.3) then
            call l2deastwestevalh_fast(nleg,eps,nd,cellpars,pww,pwe,
     1          nquad,xnodes,weights,nt,targ,pottarg,gradtarg,hesstarg)
         endif
      endif
      
      call cpu_time(t2)
      call prin2('time on l2deastwesteval=*',t2-t1,1)
c     
      return
      end
c
c
c
      subroutine addpotentialz(nd,nt,ifpgh,pot,grad,hess,
     1    zpot,zgrad,zhess)
      implicit real *8 (a-h,o-z)
c
      complex *16 pot(nd,*),grad(nd,2,*),hess(nd,3,*)
      complex *16 zpot(nd,*),zgrad(nd,2,*),zhess(nd,3,*)

      if (ifpgh .ge. 1) then
         do i=1,nt
         do j=1,nd
            pot(j,i)=pot(j,i)+zpot(j,i)
         enddo
         enddo
      endif

      if (ifpgh .ge. 2) then
         do i=1,nt
         do j=1,nd
            grad(j,1,i) = grad(j,1,i)+zgrad(j,1,i)
            grad(j,2,i) = grad(j,2,i)+zgrad(j,2,i)
         enddo
         enddo
      endif

      if (ifpgh .eq. 3) then
         do i=1,nt
         do j=1,nd
            hess(j,1,i) = hess(j,1,i)+zhess(j,1,i)
            hess(j,2,i) = hess(j,2,i)+zhess(j,2,i)
            hess(j,3,i) = hess(j,3,i)+zhess(j,3,i)
         enddo
         enddo
      endif

      return
      end
c
c
c
      subroutine addpotentialr(nd,nt,ifpgh,pot,grad,hess,
     1    zpot,zgrad,zhess)
      implicit real *8 (a-h,o-z)
c
      complex *16 pot(nd,*),grad(nd,2,*),hess(nd,3,*)
      complex *16 zpot(nd,*),zgrad(nd,2,*),zhess(nd,3,*)

      if (ifpgh .ge. 1) then
         do i=1,nt
         do j=1,nd
            pot(j,i)=pot(j,i)+dble(zpot(j,i))
         enddo
         enddo
      endif

      if (ifpgh .ge. 2) then
         do i=1,nt
         do j=1,nd
            grad(j,1,i) = grad(j,1,i)+dble(zgrad(j,1,i))
            grad(j,2,i) = grad(j,2,i)+dble(zgrad(j,2,i))
         enddo
         enddo
      endif

      if (ifpgh .eq. 3) then
         do i=1,nt
         do j=1,nd
            hess(j,1,i) = hess(j,1,i)+dble(zhess(j,1,i))
            hess(j,2,i) = hess(j,2,i)+dble(zhess(j,2,i))
            hess(j,3,i) = hess(j,3,i)+dble(zhess(j,3,i))
         enddo
         enddo
      endif

      return
      end
c
c
c
      subroutine addpotentiali(nd,nt,ifpgh,pot,grad,hess,
     1    zpot,zgrad,zhess)
      implicit real *8 (a-h,o-z)
c
      complex *16 pot(nd,*),grad(nd,2,*),hess(nd,3,*)
      complex *16 zpot(nd,*),zgrad(nd,2,*),zhess(nd,3,*)
      complex *16 ima
      data ima/(0.0d0,1.0d0)/
      
      if (ifpgh .ge. 1) then
         do i=1,nt
         do j=1,nd
            pot(j,i)=pot(j,i)+ima*dble(zpot(j,i))
         enddo
         enddo
      endif

      if (ifpgh .ge. 2) then
         do i=1,nt
         do j=1,nd
            grad(j,1,i) = grad(j,1,i)+ima*dble(zgrad(j,1,i))
            grad(j,2,i) = grad(j,2,i)+ima*dble(zgrad(j,2,i))
         enddo
         enddo
      endif

      if (ifpgh .eq. 3) then
         do i=1,nt
         do j=1,nd
            hess(j,1,i) = hess(j,1,i)+ima*dble(zhess(j,1,i))
            hess(j,2,i) = hess(j,2,i)+ima*dble(zhess(j,2,i))
            hess(j,3,i) = hess(j,3,i)+ima*dble(zhess(j,3,i))
         enddo
         enddo
      endif

      return
      end
