
      subroutine dexpm1(x,y)
c
c     this subroutine evaluates exp(x)-1 stably
c     when x is small.
c      
c     inputs
c
c     x - real *8, the argument x
c     
c     output
c
c     y - real *8 exp(x)-1
c     
      implicit none
      real *8 x,y,xp
      integer i

      if (abs(x) .lt. 0.5d0) then
         xp = 1
         y = 0
         do i = 1,19
            xp = xp*x/i
            y = y + xp
         enddo
      else
         y = exp(x)-1.0d0
      endif
      return
      end
      

      subroutine dexpm1x(x,y)
c
c     this subroutine evaluates exp(x)-1-x stably
c     when x is small.
c      
c     inputs
c
c     x - real *8, the argument x
c     
c     output
c
c     y - real *8 exp(x)-1-x
c     
      implicit none
      real *8 x,y,xp
      integer i

      if (abs(x) .lt. 0.5d0) then
         xp = x
         y = 0
         do i = 2,19
            xp = xp*x/i
            y = y + xp
         enddo
      else
         y = exp(x)-1.0d0-x
      endif
      return
      end
      
