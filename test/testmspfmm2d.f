c
c     testing code for the modified Stokeslet - tests perodicity
c
c
      implicit real *8 (a-h,o-z)
      real *8 cellpars(10)
      real *8 sources(2,2 000 000)
      complex *16,allocatable:: charge(:,:,:)
      complex *16,allocatable:: dipstr(:,:)
      real *8,allocatable:: dipvec(:,:,:)
      complex *16,allocatable:: pot(:,:,:)
      complex *16,allocatable:: grad(:,:,:)
      complex *16,allocatable:: hess(:,:,:)
c       
      real *8 targ(2,2 000 000)
      complex *16,allocatable:: pottarg(:,:,:)
      complex *16,allocatable:: gradtarg(:,:,:)
      complex *16,allocatable:: hesstarg(:,:,:)
c
      complex *16 ima,zc
      data ima/(0.0d0,1.0d0)/
c
c     SET ALL PARAMETERS
c     
      call prini(6,13)
c
      beta = 5.0d0
c      
      nx = 10
c
c
      call prinf('nx=*',nx,1)
c
c     lattice translation vector parameters, must satisfy xi^2+eta^2 <= d^2.
c      
      iper = 1

      d = 5.0d-1
      xi = 4.0d-1
      eta = 3.0d1

      if (iper .eq. 1) xi = 0
      
      cellpars(1) = d
      cellpars(2) = eta
      cellpars(3) = xi
c
c     construct equispaced tensor product source points 
c     in the fundamental unit cell
c
      h=1.0d0/(nx+1)

      k=0
      do j=1,nx
         do i=1,nx
            k=k+1
            sources(1,k)=-d/2+d*i*h-xi/2+xi*j*h
            sources(2,k)=-eta/2+eta*j*h
         enddo
      enddo
      ns=k
      call prinf('ns=*',ns,1)
      nd=2

      allocate(charge(nd,2,ns))
      allocate(pot(nd,2,ns))
c
c     construct equispaced target points on the boundary of 
c     fundamental unit cell to check the periodicity
c
      k=0
c     left side
      do i=1,nx
         k=k+1
         targ(1,k)=-d/2-xi/2+xi*i*h
         targ(2,k)=-eta/2+eta*i*h
      enddo

      if (iper.eq.2) then
c     bottom side
         do i=1,nx
            k=k+1
            targ(1,k)=-d/2-xi/2+d*i*h
            targ(2,k)=-eta/2
         enddo
      endif
c
      nt2=k
      call prinf('nt2=*',nt2,1)

c     right side
      do i=1,nx
         k=k+1
         targ(1,k)=targ(1,k-nt2)+d
         targ(2,k)=targ(2,k-nt2)
      enddo

      if (iper.eq.2) then
c     top side
         do i=1,nx
            k=k+1
            targ(1,k)=targ(1,k-nt2)+xi
            targ(2,k)=targ(2,k-nt2)+eta
         enddo
      endif
      
      nt=k
      call prinf('nt=*',nt,1)
cccc      call prin2('targ=*',targ,2*nt)
      allocate(pottarg(nd,2,nt))
c       
c
      ifcharge=1
c
      ifpot=0
c
      ifpottarg=1
c
      if( ifpottarg .eq. 0) nt = 0
c
      dd=hkrand(0)
      if (ifcharge .eq. 1 ) then
         ns2=ns/2
         do i=1,ns2
            do j=1,2
            do ind=1,nd
               charge(ind,j,i)=hkrand(0)+ima*hkrand(0)
            enddo
            enddo
         enddo
         do i=ns2+1,ns
            do j=1,2
            do ind=1,nd
               charge(ind,j,i)=-hkrand(0)-ima*hkrand(0)
            enddo
            enddo
         enddo
      endif
c       
c
c
      eps=1d-15
      call cpu_time(t1)
C$        t1=omp_get_wtime()
c
      call mspfmm2d(nd,eps,beta,cellpars,iper,
     1    ns,sources,ifcharge,charge,
     2    ifpot,pot,
     3    nt,targ,ifpottarg,pottarg,ier)
c       
      call cpu_time(t2)
C$        t2=omp_get_wtime()
c       
c
      m=min(ns,12)
c
c
      ifprint=1
      if (ifprint .eq. 1) then
         call prin2('after pfmm, pot=*',pot,4*m)
      endif
c
c
c
      call prin2('after pfmm, time (sec)=*',t2-t1,1)
ccc        call prin2('after fmm, speed (points/sec)=*',nsource/(t2-t1),1)
      call prin2('after pfmm, speed (points+targets/sec)=*',
     $     (ns+nt)/(t2-t1),1)
c     
c
      call prinf('ns=*',ns,1)
      call prinf('nt2=*',nt2,1)
      call prinf('nt=*',nt,1)

      ifprint=1
      if (ifprint .eq. 1) then
         if (ifpottarg .eq. 1) 
     $       call prin2('after pfmm, pottarg=*',pottarg,4*nt)
      endif
c
      
      if (ifpottarg .eq. 1) then
         call v2derror(nd*2,pottarg,pottarg(1,1,nt2+1),nt2,aerr,rerr)
ccc   call prin2('absolute L2 error in potential=*',aerr,1)
         call prin2
     1     ('relative L2 error in velocity periodicity test=*',rerr,1)
      endif
c
c       
      end
c
c
c
c
c
      subroutine v2derror(nd,pot1,pot2,n,ae,re)
      implicit real *8 (a-h,o-z)
c
c     evaluate absolute and relative errors
c
      complex *16 pot1(nd,n),pot2(nd,n)
c
      d=0
      a=0
c       
      do i=1,n
         do j=1,nd
            d=d+abs(pot1(j,i)-pot2(j,i))**2
            a=a+abs(pot1(j,i))**2
         enddo
      enddo
c       
      d=d/n/nd
      d=sqrt(d)
      a=a/n/nd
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
