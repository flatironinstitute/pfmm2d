	
	subroutine y2dpw(xs,ws,n)
	implicit real*8 (a-h,o-z)
	dimension ws(*),xs(*)	
c
c       This routine returns a set of Gaussian nodes and weights for
c       calculating the integrals
c
c	\int_0^\infty (rfac-lambda)^l e^{-rfac*x +i*lambda*y}
c	/rfac/(1-e^{-rfac) d \lambda
c
c       with rfac = \sqrt{lambda^2+beta^2}
c	
c       They work for  x in [1,7], y in [-2,2], beta in [0.05,0.2], and l = 2
c	with about 12-digit accuracy.
c       
c
c------------------------------------------------------------------------
c
c	
c
c       The new quadrature is obtained by running the code in 
c	pfmm/code/ggq/examples/testy2dpwexp.f (simply type "make")
c 
c       quadrature for a range of values of l, other range of beta,
c	and other accuracies can be obtained similarly.  
c
c	
c       Output arguments:
c	w - weights
c	x - nodes
c       n - number of weights and nodes in the quadrature.
c
c------------------------------------------------------------------------
c
	
	dimension w0(28),x0(28)
c	x0,w0 works only for beta=1.0d0
	dimension w2(16),x2(16)
c	x2,w2 works only for beta=1.0d0, |y|<1d-2
	dimension w1(32),x1(32)
c        
c  Data for  16 nodes
c        
c        Nodes:
c        
	data x2/
     1  0.2101837701059371D-01,0.1083655041159622D+00,
     2  0.2582315597757294D+00,0.4654136386152407D+00,
     3  0.7317993899613039D+00,0.1068048934400778D+01,
     4  0.1492568993511953D+01,0.2030147671015174D+01,
     5  0.2711874835939730D+01,0.3577086982450782D+01,
     6  0.4677707037995431D+01,0.6085735171393081D+01,
     7  0.7906369158679087D+01,0.1030495449932333D+02,
     8  0.1357843448358124D+02,0.1843893114155369D+02/
c        
c        Weights:
c
	data w2/
     1  0.5364222528895949D-01,0.1198387512116861D+00,
     2  0.1789241700654297D+00,0.2357313809181427D+00,
     3  0.2988401894324722D+00,0.3767532800328007D+00,
     4  0.4764210422877999D+00,0.6038861406218606D+00,
     5  0.7660533216144917D+00,0.9729046769177645D+00,
     6  0.1240132051575847D+01,0.1593060120554975D+01,
     7  0.2074794720896431D+01,0.2768680678625342D+01,
     8  0.3879468065143873D+01,0.6217465566442097D+01/
c        

c       
c  Data for  28 nodes
c        
c        Nodes:
c
	data x0/
     1  0.1637013982756799D-01,0.8478129165299454D-01,
     2  0.2030086340635555D+00,0.3664202521414550D+00,
     3  0.5735202642506708D+00,0.8273494077779031D+00,
     4  0.1134959315617990D+01,0.1505923639475381D+01,
     5  0.1950817109060334D+01,0.2480145877373277D+01,
     6  0.3103772319515703D+01,0.3830644597600352D+01,
     7  0.4668625859255553D+01,0.5624320254606937D+01,
     8  0.6702907981655602D+01,0.7908067288118902D+01,
     9  0.9242057860327332D+01,0.1070598725031656D+02,
     *  0.1230022719290796D+02,0.1402492746360713D+02,
     1  0.1588059575619638D+02,0.1786875897361773D+02,
     2  0.1999279022458069D+02,0.2225910390970803D+02,
     3  0.2467918671161184D+02,0.2727368258987149D+02,
     4  0.3008244623463702D+02,0.3319779062800762D+02/
c        
c        Weights:
c        
	data w0/
     1  0.4183101388157724D-01,0.9420652227769271D-01,
     2  0.1414150656006077D+00,0.1851361615539481D+00,
     3  0.2295821083062188D+00,0.2792786311073795D+00,
     4  0.3375632737833365D+00,0.4061456624086142D+00,
     5  0.4854013424302035D+00,0.5749038963635075D+00,
     6  0.6738429490493125D+00,0.7812150828210825D+00,
     7  0.8958510974319485D+00,0.1016402558942551D+01,
     8  0.1141384598010811D+01,0.1269306092649677D+01,
     9  0.1398852563170437D+01,0.1529059523862078D+01,
     *  0.1659435689348390D+01,0.1790038631301161D+01,
     1  0.1921539089728955D+01,0.2055330581770975D+01,
     2  0.2193769526580167D+01,0.2340711211973948D+01,
     3  0.2502754262818494D+01,0.2692476040225082D+01,
     4  0.2939051702395444D+01,0.3352509672977651D+01/
c        
c        
c  Data for  32 nodes
c        
c        Nodes:
c
	data x1/
     1  0.1370992844629612D-02,0.7030252984967501D-02,
     2  0.1666164053823595D-01,0.3000714553295116D-01,
     3  0.4753755699442658D-01,0.7063676915303692D-01,
     4  0.1017506578306866D+00,0.1447872559931994D+00,
     5  0.2059030985707189D+00,0.2945208707466686D+00,
     6  0.4238613944910194D+00,0.6099587767110918D+00,
     7  0.8691984313496930D+00,0.1216063101602198D+01,
     8  0.1662449788878926D+01,0.2218200595865709D+01,
     9  0.2891807002945764D+01,0.3690709328711447D+01,
     *  0.4621171316056527D+01,0.5687959897488116D+01,
     1  0.6894087484162547D+01,0.8240805769068992D+01,
     2  0.9727920666992384D+01,0.1135437018145534D+02,
     3  0.1311894720386277D+02,0.1502108522971937D+02,
     4  0.1706171931805908D+02,0.1924436194671027D+02,
     5  0.2157674089992890D+02,0.2407384891245827D+02,
     6  0.2676486018691247D+02,0.2972142121773664D+02/


c        
c        Weights:
c
	data w1/
     1  0.3493687715750736D-02,0.7730543748986842D-02,
     2  0.1148077571022589D-01,0.1528648560115640D-01,
     3  0.2000322094714619D-01,0.2659653204805318D-01,
     4  0.3626926566356554D-01,0.5081136489110673D-01,
     5  0.7297872974802852D-01,0.1064762720528419D+00,
     6  0.1549233631405848D+00,0.2200438601682862D+00,
     7  0.3008590400970614D+00,0.3948412989081168D+00,
     8  0.4995593562689243D+00,0.6133526192998262D+00,
     9  0.7351029725789150D+00,0.8637516144697014D+00,
     *  0.9979716154162276D+00,0.1136107893948956D+01,
     1  0.1276350474685397D+01,0.1417043791162016D+01,
     2  0.1556996741620958D+01,0.1695688031254150D+01,
     3  0.1833357554340030D+01,0.1971057116788162D+01,
     4  0.2110770975638456D+01,0.2255756070816004D+01,
     5  0.2411400565328939D+01,0.2587398773779715D+01,
     6  0.2803745976583324D+01,0.3180400737838513D+01/
c        
	n=32
	do i=1,n
	   ws(i)=w1(i)
	   xs(i)=x1(i)
	enddo

	n=28
	do i=1,n
	   ws(i)=w0(i)
	   xs(i)=x0(i)
	enddo

c	n=16
c	do i=1,n
c	   ws(i)=w2(i)
c	   xs(i)=x2(i)
c	enddo

	return
	end
c	
c	
c	
c	
	subroutine y2dp1quad(eps,beta,d,eta,xs,ws,n)
	implicit real *8 (a-h,o-z)

ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c     This routine returns a set of quadrature nodes and weights 
c     for singly periodic case of all 2d kernels
c
c     \int_0^\infty lambda^{l-1} e^{-\lambda z}/(1-e^{-\lambda}) d \lambda
c
c     They work for complex z=x+iy where x is in [d,2d] and y is
c     in [-eta,eta] and l = 2.
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     Input arguments: 
c       eps - the desired precision
c	beta - the Yukawa kernel parameter
c	d - the width of the cell
c	eta - the height of the cell
c	
c	
c     Output arguments:
c       xs - quadrature nodes
c       ws - quadrature weights
c       n - number of weights and nodes in the quadrature.
c
c----------------------------------------------------------------------
c
c
c
	dimension xs(*),ws(*)
c       
	dimension t(100),w(100)
	dimension t1(100),w1(100)
	
	pi = 4*atan(1.0d0)

	dmax = log(1/eps)

	if (dmax .lt. beta) then
	   itype = 1
	   n = 30
	   call legeexps(itype,n,t,u,v,w)
	   c0 = dmax/2
	   c1 = dmax/2
	   do i=1,n
	      xs(i) = c0+c1*t(i)
	      ws(i) = c1*w(i)
	   enddo
	   
	   return
	endif
	
	dmax = sqrt( dmax**2-beta**2 )

ccc	if (beta .gt. 2.0d0) then
c       when beta is sufficiently large, use the midpoint rule
ccc	   dlam = 2*pi*d/eta

ccc	   h = dlam/(20+4.2d0*log10(1/eps))
ccc	   if (dlam .lt. dmax) h=dmax/(20+4.2d0*log10(1/eps))
	   
ccc	   n = nint(dlam/h)+1
ccc	   if (dlam.lt.dmax) n = nint(dmax/h)+1
	   
ccc	   do i=1,n
ccc	      xs(i)=(i-0.5d0)*h
ccc	      ws(i)=h
ccc	   enddo
ccc	   return
ccc	else
	dlam = 2*pi*d/eta
	if (dlam.gt.dmax) dlam=dmax
	levelmax = int(log(dlam/beta)/log(2.0d0))+1
	
	if (levelmax.lt.0) levelmax=3
	print *, 'levelmax=',levelmax, 'dlam=',dlam, 'dmax=',dmax
	itype = 1
cccc    npts = 16
	npts = 1-int(log10(eps))
	npts0=npts
	if (levelmax.eq.0) npts0=30
	print *, npts, npts0
	call legeexps(itype,npts0,t,u,v,w)
c	   
c       adaptive refinement towards the origin to deal with the near singularity
c       at the origin
c       
	a = 0
	b = dlam/2.0d0**levelmax
cccc	   print *, 'b=',b,'beta=',beta
	ind=0
	do ilevel=0,levelmax
	   c0 = (b+a)/2
	   c1 = (b-a)/2
	   do i=1,npts0
	      ind=ind+1
	      xs(ind) = c0+c1*t(i)
	      ws(ind) = c1*w(i)
	   enddo
	   a = b
	   b = b*2
	enddo
cccc	   print *, 'b=',b,'dlam=',dlam

c       scale and translate the nodes and weights to [0,dlam]
	if (levelmax.eq.0) call legeexps(itype,npts,t,u,v,w)
	c0 = dlam/2
	c1 = dlam/2
	do i=1,npts
	   t1(i) = c0+c1*t(i)
	   w1(i) = c1*w(i)
	enddo

	k = int(dmax/dlam)+1
	print *, 'k=',k
c       subintervals of length dlam [(j-1)*dlam, j*dlam]
	do j=2,k
	   do i=1,npts
	      ind=ind+1
	      xs(ind) = t1(i)+(j-1)*dlam
	      ws(ind) = w1(i)
	   enddo
	enddo

cccc	   c0 = (dmax+k*dlam)/2
cccc	   c1 = (dmax-k*dlam)/2
cccc	   do i=1,npts
cccc	      ind=ind+1
cccc	      xs(ind) = c0+c1*t(i)
cccc	      ws(ind) = c1*w(i)
cccc	   enddo
	n = ind
	return
ccc	endif
	   
	
	end
	
