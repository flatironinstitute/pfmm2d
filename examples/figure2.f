c
c     testing code for the Laplace PFMM - tests perodicity for charges and dipoles 
c
c     Input testing parameters:
c	  - ratio = eta/d = 1.0d-1,1.0d-2,1.0d-3,1.0d-4
c	  - angle = xi/d = 0,4.0d-1,8.0d-1
c	  - iper = 1,2 for singly peridic or doubly periodic
c	  - eps = 1d-3,1d-6,1d-9,1d-12,1d-15 for precision level
c	  - ifcharge = 0,1
c	  - ifdipole = 0,1
c	  - ifpgh = 1,2,3
c	  - ifpghtarg = 1,2,3 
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
      open(iw, file='figure2data.txt', position='append')
      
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

            call testlaplace(angle,ratio,iper,eps,ifcharge,ifdipole,
     2          ifpgh,ifpghtarg,ns,tper,tfmm0,rerr)

            write(iw,*) ns, tper, tfmm0
            print *, ns, tper, tfmm0
         enddo  
      enddo


c
      close(iw)

      end
c
c
c
      subroutine testlaplace(angle,ratio,iper,eps,ifcharge,ifdipole,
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
      complex *16 ima,zc,csum(100)
      data ima/(0.0d0,1.0d0)/
c
c     SET ALL PARAMETERS
c     
      ifnear=0
c
c
c     lattice translation vector parameters, must satisfy xi^2+eta^2 <= d^2.
c
      eta = 1.0d0
      d = eta*ratio
      xi = 0.0d0

      cellpars(1) = d
      cellpars(2) = eta
      cellpars(3) = xi

c
c     construct equispaced tensor product source points 
c     in the fundamental unit cell
c
      do k=1,ns
         sources(1,k)=-d/2+d*hkrand(0)
         sources(2,k)=-eta/2+eta*hkrand(0)
      enddo

      call prinf('ns=*',ns,1)

      nd=1
      allocate(charge(nd,ns),dipstr(nd,ns),dipvec(nd,2,ns))
      allocate(pot(nd,ns),grad(nd,2,ns),hess(nd,3,ns))
c
c     construct equispaced target points on the boundary of 
c     fundamental unit cell to check the periodicity
c
      nt=1
      call prinf('nt=*',nt,1)

cccc      sources(1,1)=targ(1,1)+1d-6
cccc      sources(2,1)=targ(2,1)+1d-6
      
      allocate(pottarg(nd,nt),gradtarg(nd,2,nt),hesstarg(nd,3,nt))
cccc      call prin2('targ=*',targ,2*nt)
c       
c
c       
      call prin2('eps=*',eps,1)
c       
      if( ifpghtarg .eq. 0) nt=0
c
      dd=hkrand(0)
      if (ifcharge .eq. 1 ) then
         ns2=ns/2
         do i=1,ns2
         do j=1,nd
            charge(j,i)=hkrand(0)+ima*hkrand(0)
cccc  charge(j,i)=hkrand(0)
            charge(j,i)=1.0d0
            csum(j)=csum(j)+charge(j,i)
         enddo
         enddo
         do i=ns2+1,2*ns2
         do j=1,nd
            charge(j,i)=-charge(j,i-ns2)
            charge(j,i)=-1.5d0
cccc            charge(j,i)=hkrand(0)+ima*hkrand(0)
            csum(j)=csum(j)+charge(j,i)
         enddo
         enddo
         do j=1,nd
            charge(j,1)=charge(j,1)-csum(j)
         enddo
         if (ns .gt. 2*ns2) then
            do j=1,nd
               charge(j,ns)=0
               charge(j,ns)=1.0d0
            enddo
         endif
         
         do j=1,nd
            zc=0
            do i=1,ns
               zc=zc+charge(j,i)
            enddo
            call prin2('total charge=*',zc,2)
         enddo
      endif
c       
      if (ifdipole .eq. 1) then
         do i=1,ns
         do j=1,nd
            dipstr(j,i)=hkrand(0)+ima*hkrand(0)

            dipvec(j,1,i)=hkrand(0)
            dipvec(j,2,i)=hkrand(0)
         enddo
         enddo
      endif
c
c
c
      iper0=0
      call cpu_time(t1)
C$        t1=omp_get_wtime()
c
      call lfmm2d(nd,eps,
     1    ns,sources,ifcharge,charge,ifdipole,dipstr,dipvec,
     2    iper0,ifpgh,pot,grad,hess,
     3    nt,targ,ifpghtarg,pottarg,gradtarg,hesstarg,ier)
c       
      call cpu_time(t2)
C$        t2=omp_get_wtime()
      call prin2('fmm time on a single cell (sec)=*',t2-t1,1)
      tfmm0=t2-t1

      call cpu_time(t1)
C$        t1=omp_get_wtime()
c
      call lpfmm2d(nd,eps,cellpars,iper,ifnear,
     1    ns,sources,ifcharge,charge,ifdipole,dipstr,dipvec,
     2    ifpgh,pot,grad,hess,
     3    nt,targ,ifpghtarg,pottarg,gradtarg,hesstarg,ier)
c       
      call cpu_time(t2)
C$        t2=omp_get_wtime()
c       
c
      tper=t2-t1
      
      m=min(ns,20)
cccc      m=nt*nd
c
c
      ifprint=0
      if (ifprint .eq. 1) then
         if( ifpgh.ge.1 ) call prin2('after pfmm, pot=*',pot,2*m)
         if( ifpgh.ge.2 ) call prin2('after pfmm, grad=*',grad,2*2*m)
         if( ifpgh.ge.2 ) call prin2('after pfmm, hess=*',hess,2*3*m)
      endif
c
c
c
      call prin2('after pfmm, time (sec)=*',t2-t1,1)
ccc        call prin2('after fmm, speed (points/sec)=*',nsource/(t2-t1),1)
      call prin2('after pfmm, speed (points+targets/sec)=*',
     $     (ns+nt)*nd/(t2-t1),1)
c     
c
      call prinf('ns=*',ns,1)
      call prinf('nt2=*',nt2,1)
      call prinf('nt=*',nt,1)

      ifprint=1
c       
c       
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
