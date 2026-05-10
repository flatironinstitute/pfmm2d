c
c     Testing code for the Yukawa PFMM - tests perodicity for charges and dipoles 
c     generating figure 1 in the paper
      
c     Input testing parameters:
c	  - ratio = eta/d = 1.0d-2
c	  - angle = xi/d = 0
c	  - iper = 2 for singly peridic or doubly periodic
c	  - eps = 1d-6,1d-9,1d-12
c	  - ifcharge = 1
c	  - ifpgh = 1
c	  
c	  output parameters:
c	  - rerr for computed relative error
c	  
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
      implicit real *8 (a-h,o-z)
      real *8 epsvals(5)
      real *8 ratios(5)
      real *8 angles(3)
      integer nsource(10)
c  
      call prini(6,13)

      pi = 4*atan(1.0d0)
      
      epsvals(1) = 1d-3
      epsvals(2) = 1d-6
      epsvals(3) = 1d-9
      epsvals(4) = 1d-12
      epsvals(5) = 1d-14
c
      do i=1,10
         nsource(i)=2**(16+i-1)
      enddo
c
c  
c     test all parameters
c
      iw = 70
      open(iw, file='figure1data.txt', position='append')
      
      iper=2
      ifpgh=1
      ifpghtarg = ifpgh
      angle=0
      ratio=100.0d0
      ifcharge=1
      ifdipole=0
      do iprec=2,4
         eps = epsvals(iprec)
      
         do isource=1,5
            ns=nsource(isource)
c
            call testyukawa(angle,ratio,iper,eps,ifcharge,ifdipole,
     2          ifpgh,ifpghtarg,ns,tper,tfmm0,rerr)

            write(iw,*) ns, tper, tfmm0
            print *, ns, tper, tfmm0
         enddo  
      enddo
c
      close(iw)

cccc      stop

      end
c
c
c
      subroutine testyukawa(angle,ratio,iper,eps,ifcharge,ifdipole,
     1          ifpgh,ifpghtarg,ns,tper,tfmm0,rerr)
c
      implicit real *8 (a-h,o-z)
      real *8 cellpars(10)
      real *8 sources(2,2 000 000)
      complex *16,allocatable:: charge(:,:)
      complex *16,allocatable:: dipstr(:,:)
      real *8,allocatable:: dipvec(:,:,:)
      complex *16,allocatable:: pot(:,:)
      complex *16,allocatable:: grad(:,:,:)
      complex *16,allocatable:: hess(:,:,:)
c       
      real *8 targ(2,2 000 000)
      complex *16,allocatable:: pottarg(:,:)
      complex *16,allocatable:: gradtarg(:,:,:)
      complex *16,allocatable:: hesstarg(:,:,:)
c
      complex *16 ima,zc,zbeta
      data ima/(0.0d0,1.0d0)/

      ifnear=0
c     
c     SET ALL PARAMETERS
c     
c
      beta = 1.0d0
      zbeta = ima*beta
c      
c     lattice translation vector parameters, must satisfy xi^2+eta^2 <= d^2.
c
      eta = 1.0d0
      d = eta*ratio
      xi = 0.0d0

      cellpars(1) = d
      cellpars(2) = eta
      cellpars(3) = xi

      print *, 'd,eta,xi=',d,eta,xi
c     
c     construct equispaced tensor product source points 
c     in the fundamental unit cell
c
      do k=1,ns
         sources(1,k)=-d/2+d*hkrand(0)
         sources(2,k)=-eta/2+eta*hkrand(0)
      enddo

      nd=1
      allocate(charge(nd,ns),dipstr(nd,ns),dipvec(nd,2,ns))
      allocate(pot(nd,ns),grad(nd,2,ns),hess(nd,3,ns))
c
      nt=1
      allocate(pottarg(nd,nt),gradtarg(nd,2,nt),hesstarg(nd,3,nt))
c       
c
c
      if( ifpghtarg .eq. 0) nt=0
c
      dd=hkrand(0)
      if (ifcharge .eq. 1 ) then
         ns2=ns/2
         do i=1,ns2
         do ind=1,nd
            charge(ind,i)=hkrand(0)+ima*hkrand(0)
c            charge(i)=hkrand(0)
         enddo
         enddo
         do i=ns2+1,ns
         do ind=1,nd
cccc            charge(ind,i)=-hkrand(0)-ima*hkrand(0)
            charge(ind,i)=-charge(ind,i-ns2)
         enddo
         enddo
      endif
c       
      if (ifdipole .eq. 1) then
         do i=1,ns
         do ind=1,nd
            dipstr(ind,i)=hkrand(0)+ima*hkrand(0)
ccc            dipstr(i)=ima*hkrand(0)
ccc   dipstr(i)=1+ima
            dipvec(ind,1,i)=hkrand(0)
ccc            dipvec(1,i)=0
            dipvec(ind,2,i)=hkrand(0)
ccc            dipvec(2,i)=0
         enddo
         enddo
      endif
c
c
c
      iper0=0
      call cpu_time(t1)
C$    t1=omp_get_wtime()
c
      call hfmm2d(nd,eps,zbeta,
     1    ns,sources,ifcharge,charge,ifdipole,dipstr,dipvec,
     2    iper0,ifpgh,pot,grad,hess,
     3    nt,targ,ifpghtarg,pottarg,gradtarg,hesstarg,ier)
c       
      call cpu_time(t2)
C$    t2=omp_get_wtime()
      call prin2('fmm time on the fundamental cell (sec)=*',t2-t1,1)

      tfmm0=t2-t1
C$        t2=omp_get_wtime()
      call cpu_time(t1)
C$    t1=omp_get_wtime()
c
      call ypfmm2d(nd,eps,beta,cellpars,iper,ifnear,
     1    ns,sources,ifcharge,charge,ifdipole,dipstr,dipvec,
     2    ifpgh,pot,grad,hess,
     3    nt,targ,ifpghtarg,pottarg,gradtarg,hesstarg,ier)
c       
      call cpu_time(t2)
C$    t2=omp_get_wtime()
      call prin2('after pfmm, time (sec)=*',t2-t1,1)

      tper=t2-t1

C$        t2=omp_get_wtime()
c       
c
      m=min(ns,20)
cccc      m=nt
c
c
      ifprint=1
      if (ifprint .eq. 1) then
         if( ifpgh.ge.1 ) call prin2('after pfmm, pot=*',pot,2*m)
         if( ifpgh.ge.2 ) call prin2('after pfmm, grad=*',grad,2*2*m)
         if( ifpgh.ge.2 ) call prin2('after pfmm, hess=*',hess,2*3*m)
c
         call prin2('after pfmm, speed (points+targets/sec)=*',
     $       (ns+nt)/(t2-t1),1)
c     
c
      endif

c       
c       
      return
      end
c
c
c
c
c
      subroutine l2derror(pot1,pot2,n,ae,re)
      implicit real *8 (a-h,o-z)
c
c     evaluate absolute and relative errors
c
      complex *16 pot1(n),pot2(n)
c
      d=0
      a=0
c       
      do i=1,n
         d=d+abs(pot1(i)-pot2(i))**2
         a=a+abs(pot1(i))**2
      enddo
c       
      d=d/n
      d=sqrt(d)
      a=a/n
      a=sqrt(a)
c       
      ae=d
      re=d/a
c       
      return
      end
c
c
c
c
c
