c**********************************************************************
      subroutine spotgrid(nd,cellpars,ns,sources,charge,
     1    n1,n2,m1,m2,nt,targ,pot,ifpres,pres)
c**********************************************************************
c
c     This subroutine calculates the potential of Stokeslets
c     due to a collection of charge vectors at SOURCE(2,ns) at all image
c     cells centered at (i,j), with i in [n1,n2], j in [m1,m2].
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
      
      complex *16 pot(nd,2,nt),pres(nd,nt)
      complex *16 eye,zvel(2),stress(2,2),pressure
      data eye/(0.0d0,1.0d0)/
c
      pi = 4.0d0*datan(1.0d0)
      
      d = cellpars(1)
      eta = cellpars(2)
      xi = cellpars(3)
            
c
      do j = 1,nt
         do i=1,2
         do ind=1,nd
            pot(ind,i,j)=0.0d0
         enddo
         enddo
      enddo

      if (ifpres .eq. 1) then
         do j=1,nt
         do ind=1,nd
            pres(ind,j)=0
         enddo
         enddo
      endif
      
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
                  call zstokeslet(sim,target,mu,zvel,ifpres,pressure)
                  pot(ind,1,k)=pot(ind,1,k)+zvel(1)
                  pot(ind,2,k)=pot(ind,2,k)+zvel(2)
                  if (ifpres.eq.1) pres(ind,k)=pres(ind,k)+pressure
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
c
c
c
      subroutine zstokeslet(source,targ,mu,zvel,ifpres,pressure)
      implicit real *8 (a-h,o-z)
      real *8 source(2),targ(2)
      complex *16 mu(2),pressure
      
      complex *16 zvel(2)

      pi2 =  1/(8*datan(1.0d0))
      pi4 = -pi2/2
      
      x=targ(1)-source(1)
      y=targ(2)-source(2)
      r2=x**2+y**2
      rl=log(r2)/2

      zvel(1)=( (rl-x*x/r2)*mu(1)-x*y/r2*mu(2) )*pi4
      zvel(2)=( (rl-y*y/r2)*mu(2)-x*y/r2*mu(1) )*pi4

      if (ifpres .gt. 0) then
         pressure = (mu(1)*x/r2+mu(2)*y/r2)*pi2
      endif
c      zvel(1)= rl*mu(1)*pi2
c      zvel(2)= rl*mu(2)*pi2

      return
      end
      
      
