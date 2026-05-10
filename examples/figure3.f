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
      open(iw, file='figure3data.txt', position='append')
      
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
            call teststokes(angle,ratio,iper,eps,ns,tper,tfmm0,rerr)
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
      subroutine teststokes(angle,ratio,iper,eps,ns,tper,tfmm0,rerr)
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
      ifnear=0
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
      nt=1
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
      ifppregtarg=0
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
      ifstrslet=0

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
      tper=t2-t1
      
ccc        call prin2('after fmm, speed (points/sec)=*',nsource/(t2-t1),1)
      call prin2('after pfmm, speed (points+targets/sec)=*',
     $     (ns+nt)*nd/(t2-t1),1)
c     
c
      ifprint=0
      if (ifprint .eq. 1) then
         call prin2('after spfmm, pot=*',pot,4*m)
      endif
c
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
