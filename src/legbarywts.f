c      test another interpolation formula
c      implicit real *8 (a-h,o-z)
c      real *8 ts(20),ws(20),umat(20,20),vmat(20,20)
c      real *8 coefs(20),tmp(20),lam(20),coefs2(20)
      
c      itype=2
c      n=20
c      call legeexps(itype,n,ts,umat,vmat,ws)
c      call legbarywts(n,ts,ws,lam)
c      yy=0.22d0
c      call legbarycoefs(n,ts,lam,yy,coefs)

c      call legepols(yy,n-1,tmp)
c      do i=1,n
c         dd=0
c         do j=1,n
c           dd=dd+umat(j,i)*tmp(j)
c         enddo
c         coefs2(i)=dd
c      enddo

c      rerr=0
c      do i=1,n
c         rerr=rerr+(coefs(i)-coefs2(i))**2
c      enddo
c      rerr=sqrt(rerr)
c      print *, rerr

c      stop
c      end
c     
c
c
c      
      subroutine legbarywts(n,t,w,lam)
c
c     form the legendre barycentric interpolation
c     weights, i.e. weights lambda_i such that
c
c     p(t) = [sum_j f_j lam_j/(t-t_j)] /
c        [ sum_j lam_j/(t-t_j)]
c
c     is the polynomial interpolant of the values
c     f_1,...,f_n at the nodes t_1,...t_n
c
c     these weights are given by the formula
c
c     lam(j) = (-1)**j*sqrt( (1-t(j)^2)*w(j) )
c
c     input:
c
c     n - integer, number of nodes/weights
c     t - real*8(n), Legendre nodes
c     w - real*8(n), Legendre weights
c
c     output:
c
c     lam - real*8(n), the weights lam(i) above
c      
      implicit real *8 (a-h,o-z)
      real *8 t(*), w(*), lam(*)

      isign = -1
      do i = 1,n
         tt = t(i)
         ww = w(i)
         lam(i) = isign*sqrt((1-tt**2)*ww)
         isign = -isign
      enddo

      return
      end
c
c
c
c      
      subroutine legbarycoefs(n,ts,lam,yy,coefs)
c     calculate the coefficients of barycentric interpolation, i.e.,
c     coef(j) such that
c
c     f(yy) = \sum_{j=1}^n coefs(j) f(ts(j)),
c
c     where ts are the interpolation nodes.
c
c     input parameters:
c
c     n : integer, number of interpolation nodes/weights
c     ts: real*8 (n), interpolation nodes
c     lam: real*8 (n), interpolation weights
c     yy: the value of the independent variable of the give function f
c     
c     output parameters:
c
c     coefs: real*8 (n), interpolation coefficients 
c
c
c
c
      implicit real *8 (a-h,o-z)
      real *8 ts(n),lam(n),coefs(n)

      eps=1d-16
      
      den = 0
      do j = 1,n
         if (abs(yy-ts(j)).lt.eps) then
            do k=1,n
               coefs(k)=0
            enddo
            coefs(j)=1.0d0
            return
         else
            cc = lam(j)/(yy-ts(j))
            coefs(j) = cc
            den = den + cc
         endif
      enddo
      
      do j = 1,n
         coefs(j) = coefs(j)/den
      enddo

      return
      end
c
c
c
