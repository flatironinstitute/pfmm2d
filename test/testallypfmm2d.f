c
c     Testing code for the Yukawa PFMM - tests perodicity for charges and dipoles 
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
c  
      call prini(6,13)

      pi = 4*atan(1.0d0)
      
      epsvals(1) = 1d-3
      epsvals(2) = 1d-6
      epsvals(3) = 1d-9
      epsvals(4) = 1d-12
      epsvals(5) = 1d-14
c
      ratios(1) = 1.0d0
      ratios(2) = 1.0d-1
      ratios(3) = 1.0d-2
      ratios(4) = 1.0d-3
      ratios(5) = 1.0d-4
c
      angles(1) = 0.0d0
      angles(2) = 1/tan(pi/3)
      angles(3) = 1/tan(pi/16)
      angles(3) = 0.8
c
c  
c     test all parameters
c
      iw = 70
      open(iw, file='results.tex', position='append')
      
      do iper=2,2
cccc      do ifpgh=3,3
      do ifpgh=3,3
      ifpghtarg = ifpgh
cccc      do iprec=1,5
      do iprec=1,1
      eps = epsvals(iprec)
      eps = 1.0d-14

      ianglemax=3
      if (iper.eq.1) ianglemax=1
ccc      do iang=1,ianglemax
      do iang=3,3
      angle=angles(iang)
         
      write(iw,*) 'iper=',iper,' eps=',eps,' angle=',angle

cccc      do irat=1,5
      do irat=1,1
      if (iper .eq. 1) then
         ratio=1/ratios(irat)
      else
         ratio=ratios(irat)
      endif

      if (iper.eq.2.and.irat.eq.1.and.iang.gt.1) ratio = ratio/2
      
cccc      do ifchargedip=1,3
      do ifchargedip=1,1
         if (ifchargedip .eq. 1) then
            ifcharge=1
            ifdipole=0
         elseif (ifchargedip .eq. 2) then
            ifcharge=0
            ifdipole=1
         elseif (ifchargedip .eq. 3) then
            ifcharge=1
            ifdipole=1
         endif
c
 2000    format(2x, i8, 2x)
         if (ratio .le. 1) then
            write(iw,2000,advance="no") nint(1/ratio)
         else
            write(iw,2000,advance="no") nint(ratio)
         endif
         
         call testyukawa(angle,ratio,iper,eps,ifcharge,ifdipole,
     2       ifpgh,ifpghtarg,rerr)

 4800    format(2x,'&',2x,D8.2,1x,'\\')
         write(iw,4800) rerr
c     
         if (isnan(rerr) .or. rerr.gt.eps) then               
            call prinf('iper=*',iper,1)
            call prinf('ifpgh=*',ifpgh,1)
            call prinf('ifpghtarg=*',ifpghtarg,1)
            call prin2('eps=*',eps,1)
            call prin2('ratio=*',ratio,1)
            call prin2('angle=*',angle,1)
            call prinf('ifcharge=*',ifcharge,1)
            call prinf('ifdipole=*',ifdipole,1)
cccc            pause
         endif
c     
      enddo  
      enddo
      enddo
      enddo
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
     1          ifpgh,ifpghtarg,rerr)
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
c
c     SET ALL PARAMETERS
c     
c
      beta = 3.0d-6
      zbeta = ima*beta
c      
c      print *, 'ENTER nx'
c      read *, nx
c
c      call prinf('nx=*',nx,1)

      nx = 100
c     lattice translation vector parameters, must satisfy xi^2+eta^2 <= d^2.
c
      
      d = 1.0d0
      eta = d*ratio
      xi = eta*angle
      xi = d*angle
      eta = 0.3d0
      xi = 0.0d0

      if (ratio .gt. 1) then
         d=d/ratio
         xi=xi/ratio
         eta=eta/ratio
      endif
      
      if (iper .eq. 1) xi = 0
      
      cellpars(1) = d
      cellpars(2) = eta
      cellpars(3) = xi

      print *, 'd,eta,xi=',d,eta,xi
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

            c1=hkrand(0)
            c2=hkrand(0)
            sources(1,k)=d*(c1-0.5d0)+xi*(c2-0.5d0)
            sources(2,k)=eta*(c2-0.5d0)
         enddo
      enddo

      ns=k
c      call prinf('ns=*',ns,1)
      nd=1
      allocate(charge(nd,ns),dipstr(nd,ns),dipvec(nd,2,ns))
      allocate(pot(nd,ns),grad(nd,2,ns),hess(nd,3,ns))
c
c     construct equispaced target points on the boundary of 
c     fundamental unit cell to check the periodicity
c
      nx=500
      h=1.0d0/(nx+1)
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
c      call prinf('nt2=*',nt2,1)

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
cccc            targ(2,k)=targ(2,k-nt2)+eta
            targ(2,k)=eta/2
         enddo
      endif
      
      nt=k
c      call prinf('nt=*',nt,1)
cccc      call prin2('targ=*',targ,2*nt)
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
c     iper0=0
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
      ifnear=1
      call ypfmm2d(nd,eps,beta,cellpars,iper,ifnear,
     1    ns,sources,ifcharge,charge,ifdipole,dipstr,dipvec,
     2    ifpgh,pot,grad,hess,
     3    nt,targ,ifpghtarg,pottarg,gradtarg,hesstarg,ier)
c       
      call cpu_time(t2)
C$    t2=omp_get_wtime()
      call prin2('after pfmm, time (sec)=*',t2-t1,1)

      tpfmm=t2-t1

      iw=70
 4800 format(2x, '&', 2x, F6.2, 2x,'&', 2x, F6.2, 2x)
      write(iw,4800,advance="no") tpfmm, tfmm0
      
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
c
c     
ccc        call prin2('after fmm, speed (points/sec)=*',nsource/(t2-t1),1)
         call prin2('after pfmm, speed (points+targets/sec)=*',
     $       (ns+nt)/(t2-t1),1)
c     
c
         call prinf('ns=*',ns,1)
         call prinf('nt2=*',nt2,1)
         call prinf('nt=*',nt,1)
      endif

      if (ifprint .eq. 1) then
         if (ifpghtarg .ge. 1) 
     $       call prin2('after pfmm, pottarg=*',pottarg,2*m)
         if( ifpghtarg .ge. 2) 
     $       call prin2('after pfmm, gradtarg=*',gradtarg,2*2*m)
         if( ifpghtarg .eq. 3) 
     $       call prin2('after pfmm, hesstarg=*',hesstarg,2*3*m)
      endif
c
      if (ifpghtarg .ge. 1) then
         call l2derror(pottarg,pottarg(1,nt2+1),nt2*nd,aerr,rerr)
ccc   call prin2('absolute L2 error in potential=*',aerr,1)
         call prin2
     1     ('relative L2 error in potential periodicity test=*',rerr,1)
      endif
c
      if (ifpghtarg .ge. 2) then
         call l2derror(gradtarg,gradtarg(1,1,nt2+1),2*nt2*nd,aerr,rerr)
ccc         call prin2('absolute L2 error in gradient=*',aerr,1)
         call prin2
     1     ('relative L2 error in gradient periodicity test=*',rerr,1)
      endif
c       
      if (ifpghtarg .eq. 3) then
         call l2derror(hesstarg,hesstarg(1,1,nt2+1),3*nt2*nd,aerr,rerr)
ccc         call prin2('absolute L2 error in hessian=*',aerr,1)
         call prin2
     1     ('relative L2 error in hessian periodicity test=*',rerr,1)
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
