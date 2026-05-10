c
c     testing code for the Stokeslet - tests perodicity
c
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
      angles(3) = 1/tan(pi/6)
      angles(3) = 0.8d0
c
c
c     test all parameters
c
      iw = 70
      open(iw, file='stokesresults.tex', position='append')
      
      do iper=1,2
cccc      do iprec=1,5
      do iprec=1,1
      eps = epsvals(iprec)
      eps = 1.0d-14

      ianglemax=3
cccc      if (iper.eq.1) ianglemax=1
      do iang=1,ianglemax
cccc      do iang=1,1
      angle=angles(iang)
         
      write(iw,*) 'iper=',iper,' eps=',eps,' angle=',angle

      do irat=1,2
      if (iper .eq. 1) then
         ratio=1/ratios(irat)
      else
         ratio=ratios(irat)
      endif

      if (iper.eq.2.and.irat.eq.1.and.iang.gt.1) ratio = ratio/2
      
c
 2000 format(2x, i8, 2x)
      if (ratio .le. 1) then
         write(iw,2000,advance="no") nint(1/ratio)
      else
         write(iw,2000,advance="no") nint(ratio)
      endif
      
      call teststokes(angle,ratio,iper,eps,rerr)
      
 4800 format(2x,'&',2x,D8.2,1x,'\\')
      write(iw,4800) rerr
c     
      if (isnan(rerr) .or. rerr.gt.eps) then               
         call prinf('iper=*',iper,1)
         call prin2('eps=*',eps,1)
         call prin2('ratio=*',ratio,1)
         call prin2('angle=*',angle,1)
cccc  pause
      endif
c     
      enddo
      enddo
      enddo
      enddo
c
      close(iw)

      end
c
c
c
      subroutine teststokes(angle,ratio,iper,eps,rerr)
c
      implicit real *8 (a-h,o-z)
      real *8 cellpars(10)
      real *8 sources(2,2 000 000)
      complex *16,allocatable:: stoklet(:,:,:)
      real *8,allocatable:: stoklet1(:,:,:)
      
      real *8,allocatable:: strslet(:,:,:),strsvec(:,:,:)
      complex *16,allocatable:: pot(:,:,:),pres(:,:)
      complex *16,allocatable:: grad(:,:,:,:)
c       
      real *8 targ(2,2 000 000)
      complex *16,allocatable:: pottarg(:,:,:),prestarg(:,:)
      complex *16,allocatable:: gradtarg(:,:,:,:)

      real *8,allocatable:: pot1(:,:,:),pres1(:,:)
      real *8,allocatable:: grad1(:,:,:,:)
c       
      real *8,allocatable:: pottarg1(:,:,:),prestarg1(:,:)
      real *8,allocatable:: gradtarg1(:,:,:,:)      
c
      complex *16 ima
      data ima/(0.0d0,1.0d0)/
c
c     SET ALL PARAMETERS
c     
c      print *, 'ENTER nx'
c      read *, nx
      nx = 20
c
c
      call prinf('nx=*',nx,1)
c
c     lattice translation vector parameters, must satisfy xi^2+eta^2 <= d^2.
c
      
      d = 1.0d0
      eta = d*ratio
      xi = eta*angle
      xi = d*angle

      if (ratio .gt. 1) then
         d=d/ratio
         xi=xi/ratio
         eta=eta/ratio
      endif
      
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

            c1=hkrand(0)
            c2=hkrand(0)
            sources(1,k)=d*(c1-0.5d0)+xi*(c2-0.5d0)
            sources(2,k)=eta*(c2-0.5d0)
         enddo
      enddo

      ns=k
      call prinf('ns=*',ns,1)
      nd=1

      allocate(stoklet(nd,2,ns))
      allocate(strslet(nd,2,ns))
      allocate(strsvec(nd,2,ns))
      allocate(pot(nd,2,ns))
      allocate(pres(nd,ns))
      allocate(grad(nd,2,2,ns))

      allocate(stoklet1(nd,2,ns))
      allocate(pot1(nd,2,ns))
      allocate(pres1(nd,ns))
      allocate(grad1(nd,2,2,ns))
      
c
c     construct equispaced target points on the boundary of 
c     fundamental unit cell to check the periodicity
c
      nx=10
      h=1.0d0/(nx+1)
      k=0
c     left side
      do i=1,nx
         k=k+1
         targ(1,k)=-d/2-xi/2+xi*i*h
         targ(2,k)=-eta/2+eta*i*h
      enddo

      if (iper.eq.2)then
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
      allocate(prestarg(nd,nt))
      allocate(gradtarg(nd,2,2,nt))

      allocate(pottarg1(nd,2,nt))
      allocate(prestarg1(nd,nt))
      allocate(gradtarg1(nd,2,2,nt))
c     
c
      ifstoklet=1
c
      ifppreg = 1
c
      ifppregtarg=1
c
      if( ifppregtarg .eq. 0) nt = 0
c
      if (ifstoklet .eq. 1 ) then
         ns2=ns/2
c     uncomment this line to get stoklet neutral condition
         do i=1,ns2
cccc         do i=1,ns
            do j=1,2
            do ind=1,nd
c               stoklet(ind,j,i)=hkrand(0)+ima*hkrand(0)
               stoklet(ind,j,i)=hkrand(0)
            enddo
            enddo
         enddo
c     uncomment following lines to get stoklet neutral condition
         do i=ns2+1,2*ns2
            do j=1,2
            do ind=1,nd
               stoklet(ind,j,i)=-stoklet(ind,j,i-ns2)
cccc               stoklet(ind,j,i)=hkrand(0)
            enddo
            enddo
         enddo

         if (ns .gt. 2*ns2) then
            do ind=1,nd
               stoklet(ind,1,ns)=0
               stoklet(ind,2,ns)=0
            enddo
         endif
      endif


      do i=1,ns
         do j=1,2
            do ind=1,nd
               stoklet1(ind,j,i)=dble(stoklet(ind,j,i))
            enddo
         enddo
      enddo
      
      ifstoklet=1
      ifstrslet=1

      do i=1,ns
         do j=1,2
            do ind=1,nd
               strslet(ind,j,i) = hkrand(0)
               strsvec(ind,j,i) = hkrand(0)
            enddo
         enddo
      enddo
c       
c
c
      call cpu_time(t1)
C$        t1=omp_get_wtime()
      call stfmm2d(nd, eps, 
     $    ns, sources,
     $    ifstoklet, stoklet1, ifstrslet, strslet, strsvec,
     $    ifppreg, pot1, pres1, grad1, nt, targ, 
     $    ifppregtarg, pottarg1, prestarg1, gradtarg1,ier)
      call cpu_time(t2)
C$        t2=omp_get_wtime()
      tfmm0=t2-t1
      
      call cpu_time(t1)
C$        t1=omp_get_wtime()
c
      ifnear=1
      call spfmm2d(nd,eps,cellpars,iper,ifnear,
     1    ns,sources,ifstoklet,stoklet,ifstrslet,strslet,strsvec,
     2    ifppreg,pot,pres,grad,
     3    nt,targ,ifppregtarg,pottarg,prestarg,gradtarg,ier)
c       
      call cpu_time(t2)
C$        t2=omp_get_wtime()
c       
c
      call prin2('after spfmm, time (sec)=*',t2-t1,1)
      tpfmm=t2-t1

      iw=70
 4800 format(2x, '&', 2x, F6.2, 2x,'&', 2x, F6.2, 2x)
      write(iw,4800,advance="no") tpfmm, tfmm0
      
      
ccc        call prin2('after fmm, speed (points/sec)=*',nsource/(t2-t1),1)
      call prin2('after pfmm, speed (points+targets/sec)=*',
     $     (ns+nt)*nd/(t2-t1),1)
c     
c
      call prinf('ns=*',ns,1)
      call prinf('nt2=*',nt2,1)
      call prinf('nt=*',nt,1)

      m=min(nt,12)
c
c
      ifprint=0
      if (ifprint .eq. 1) then
         call prin2('after spfmm, pot=*',pot,4*m)
      endif
c
c
c
      ifprint=1
      if (ifprint .eq. 1) then
         if (ifppregtarg .ge. 1) 
     $       call prin2('after spfmm, pottarg=*',pottarg,4*m)
         if (ifppregtarg .ge. 2) 
     $       call prin2('after spfmm, prestarg=*',prestarg,2*m)
      endif
c
      
      if (ifppregtarg .ge. 1) then
         call v2derror(nd*2,pottarg,pottarg(1,1,nt2+1),nt2,aerr,rerr)
ccc   call prin2('absolute L2 error in potential=*',aerr,1)
         call prin2
     1     ('relative L2 error in velocity periodicity test=*',rerr,1)
      endif
      
      if (ifppregtarg .ge. 2) then
         call v2derror(nd,prestarg,prestarg(1,nt2+1),nt2,aerr,rerr)
ccc   call prin2('absolute L2 error in potential=*',aerr,1)
         call prin2
     1     ('relative L2 error in pressure periodicity test=*',rerr,1)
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
