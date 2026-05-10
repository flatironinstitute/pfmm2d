c**********************************************************************
      subroutine mspotgrid(nd,beta,cellpars,ns,sources,charge,
     1    n1,n2,m1,m2,nt,targ,pot)
c**********************************************************************
c
c     This subroutine calculates the potential of modified Stokeslets
c     due to a collection of charge vectors at SOURCE(2,ns) at all image
c     cells centered at (i,j), with i in [m1,m2], j in [n1,n2].
c      
c
c     
c---------------------------------------------------------------------
c     INPUT:
c
c     beta          : parameter for modified Stokeslet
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
c      
c     ns            : number of sources
c     sources(2,*)  : location of the sources
c     charge(2,*)   : charge strengths
c     n1,n2         : range in x
c     m1,m2         : range in y
c     nt            : number of target points
c     targ(2,*)     : location of the targets
c
c---------------------------------------------------------------------
c     OUTPUT:
c
c     pot(2,*)   (complex *16) : calculated potential
c---------------------------------------------------------------------
      implicit real *8 (a-h,o-z)
      real *8 cellpars(*)
      real *8 sources(2,ns),targ(2,nt),sim(2),target(2)
      complex *16 charge(nd,2,ns),mu(2)
      
      complex *16 pot(nd,2,nt)
      complex *16 eye,zvel(2),stress(2,2),zk
      data eye/(0.0d0,1.0d0)/
c
      pi = 4.0d0*datan(1.0d0)

      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)
      
      zk = eye*beta
c
      ifstress = 0
      
      do j = 1,nt
         do i=1,2
         do ind=1,nd
            pot(ind,i,j)=0.0d0
         enddo
         enddo
      enddo
c
      do k=1,nt
        target(1)=targ(1,k)
        target(2)=targ(2,k)
        do i = 1,ns
          do ii = n1,n2
             do jj = m1,m2
               sim(1) = sources(1,i) + ii*d + jj*xi
               sim(2) = sources(2,i) + jj*eta
               do ind=1,nd
               mu(1)=charge(ind,1,i)
               mu(2)=charge(ind,2,i)
               call zhelmstokeslet(zk,sim,target,mu,
     1             zvel,ifstress,stress)
               pot(ind,1,k)=pot(ind,1,k)-zvel(1)
               pot(ind,2,k)=pot(ind,2,k)-zvel(2)
               enddo
            enddo
          enddo
        enddo
      enddo
c
c      
      return
      end
c
