c
c     Minimal single-thread benchmark for lpfmm2d on a 2D Laplace log
c     kernel, fully periodic (iper=2), with 100K random neutral charges
c     in a 1x1 unit cell. Prints wall times at eps = 1e-3, 1e-6, 1e-9.
c
c     No targets beyond the source set — pot at source locations only
c     (ifpgh=1).
c
      implicit real *8 (a-h,o-z)
      real *8 cellpars(10)
      real *8, allocatable :: sources(:,:)
      complex *16, allocatable :: charge(:,:)
      complex *16, allocatable :: dipstr(:,:)
      real *8,    allocatable :: dipvec(:,:,:)
      complex *16, allocatable :: pot(:,:)
      complex *16, allocatable :: grad(:,:,:)
      complex *16, allocatable :: hess(:,:,:)
      real *8, allocatable :: targ(:,:)
      complex *16, allocatable :: pottarg(:,:)
      complex *16, allocatable :: gradtarg(:,:,:)
      complex *16, allocatable :: hesstarg(:,:,:)
      complex *16 ima, zc
      real *8 epsvals(3), tmin, ttest
      data ima /(0.0d0,1.0d0)/

      call prini(6,13)

c     Unit cell: d = eta = 1, xi = 0  (square, doubly periodic)
      cellpars(1) = 1.0d0
      cellpars(2) = 1.0d0
      cellpars(3) = 0.0d0

      ns = 100000
      nd = 1

      allocate(sources(2,ns))
      allocate(charge(nd,ns), dipstr(nd,ns), dipvec(nd,2,ns))
      allocate(pot(nd,ns), grad(nd,2,ns), hess(nd,3,ns))

c     Dummies — no separate target set; ifpghtarg=0
      nt = 1
      allocate(targ(2,nt))
      allocate(pottarg(nd,nt), gradtarg(nd,2,nt), hesstarg(nd,3,nt))
      targ(1,1) = 0.0d0
      targ(2,1) = 0.0d0

c     Random neutral-charge sources in [-d/2, d/2] x [-eta/2, eta/2]
      zc = (0.0d0, 0.0d0)
      do i = 1, ns
         sources(1,i) = (hkrand(0) - 0.5d0) * cellpars(1)
         sources(2,i) = (hkrand(0) - 0.5d0) * cellpars(2)
         charge(1,i) = dcmplx(hkrand(0)-0.5d0, hkrand(0)-0.5d0)
         zc = zc + charge(1,i)
      enddo
c     Neutralize
      do i = 1, ns
         charge(1,i) = charge(1,i) - zc/dcmplx(ns,0)
      enddo

      write(*,*) 'ns=', ns, '  nd=', nd, '  cell=1x1 (iper=2)'

      epsvals(1) = 1.0d-3
      epsvals(2) = 1.0d-6
      epsvals(3) = 1.0d-9

      iper    = 2
      ifnear  = 1
      ifcharge= 1
      ifdipole= 0
      ifpgh   = 1
      ifpghtarg = 0

      do iprec = 1, 3
         eps = epsvals(iprec)
c
c        warm-up + 3 timed runs — report min
c
         call cpu_time(tw1)
         call lpfmm2d(nd,eps,cellpars,iper,ifnear,
     1        ns,sources,ifcharge,charge,ifdipole,dipstr,dipvec,
     2        ifpgh,pot,grad,hess,
     3        nt,targ,ifpghtarg,pottarg,gradtarg,hesstarg,ier)
         call cpu_time(tw2)
         tmin = 1.0d99
         do itry = 1, 3
            call cpu_time(t1)
            call lpfmm2d(nd,eps,cellpars,iper,ifnear,
     1           ns,sources,ifcharge,charge,ifdipole,dipstr,dipvec,
     2           ifpgh,pot,grad,hess,
     3           nt,targ,ifpghtarg,pottarg,gradtarg,hesstarg,ier)
            call cpu_time(t2)
            ttest = t2 - t1
            if (ttest .lt. tmin) tmin = ttest
         enddo

         write(*,2000) iprec, eps, tw2-tw1, tmin, ier
 2000    format(' prec=',i1,' eps=',d9.2,'  warm=',f8.3,
     1        '  min_time=',f8.3,'s  ier=',i3)
      enddo

      end
