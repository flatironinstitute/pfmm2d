      subroutine p2dnufftterms(eps,beta,nleg)
      implicit real *8 (a-h,o-z)
c
c     returns to the user the number of Gauss-Legendre nodes needed  
c     in nufft interpolation/anterpolation for a given precision eps
c
c     input parameters:
c     eps - the desired precision
c     beta - the paramter for the modified Helmholtz and modified Stokes kernels
c            0 means the Laplace and the Stokes kernels
c      
c     output parameters:
c     nleg - the number of Gauss-Legendre nodes for nufft interpolation/anterpolation
c
c
      c=3+sqrt(8.0d0)
cccc      c=2+sqrt(3.0d0)
      nleg = int(log(1/eps)/log(c))+4

      return
      end
c      
c
c
c      
c      
c
c      
c      
c
c
c      
c      
c
c      
c      
c                  
