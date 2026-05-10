c
	subroutine l2dpw(l,reps,xs,ws,n,ier)
	implicit real *8 (a-h,o-z)

ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c     This routine returns a set of generalized Gaussian nodes and weights 
c     for calculating the integrals
c
c     \int_0^\infty lambda^{l-1} e^{-\lambda z}/(1-e^{-\lambda}) d \lambda
c
c     They work for complex z=x+iy where x is in [1,7] and y is
c     in [-2,2] and l = 1,...,10 with about 14-digit accuracy.
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     The new quadrature is obtained by running the code in 
c     pfmm/code/ggq/examples/testl2dpwexp.f (make -f l2d.make)
c 
c     quadrature for higher l and other accuracies can be obtained 
c     by changing testl2dpwexp.f
c---------------------------------------------------------------------
c       
c     Input arguments: (not implemented yet)
c	l - multipole expansion order
c       reps - the desired precision for the GGQ
c	
c     Output arguments:
c       xs - GGQ nodes
c       ws - GGQ weights
c       n - number of weights and nodes in the quadrature.
c       ier - error return code. 
c             ier=0 means that the subroutine found quadratures for the given 
c                   multipole order l and precision reps.
c             ier=2 means that the multipole order l is out of the range 
c                   currently implemented in this subroutine
c             
c             ier=32 means that the desired precision reps is not covered 
c              
c              
c             ier=64 means that neither l nor reps is covered 
c
c              This is a fatal error.
c----------------------------------------------------------------------
c
c
c
	dimension xs(*),ws(*)
c       
	dimension xs01(30),ws01(30),xs11(49),ws11(49)

c        
c  Data for  30 nodes, valid for l in [1,3]
c        
c        Nodes:
c
        data xs01/
     1  0.2357324258956177D-01,0.1243308201587607D+00,
     2  0.3061225093113835D+00,0.5699249933919318D+00,
     3  0.9171758721554022D+00,0.1349853187639458D+01,
     4  0.1870487971502930D+01,0.2482105047182532D+01,
     5  0.3188069815801210D+01,0.3991835672190707D+01,
     6  0.4896618945294077D+01,0.5905066132826874D+01,
     7  0.7018998828009839D+01,0.8239303277334054D+01,
     8  0.9565979974802511D+01,0.1099831795055584D+02,
     9  0.1253513689592112D+02,0.1417504855734625D+02,
     *  0.1591671022963473D+02,0.1775906357927402D+02,
     1  0.1970156706414724D+02,0.2174444200778928D+02,
     2  0.2388896564563954D+02,0.2613786615501172D+02,
     3  0.2849591807097539D+02,0.3097093375079536D+02,
     4  0.3357559029684718D+02,0.3633124014851132D+02,
     5  0.3927742995631101D+02,0.4250407719880219D+02/
c        
c        Weights:
c
	data ws01/
     1  0.6051067874804788D-01,0.1411420049804720D+00,
     2  0.2226000741120398D+00,0.3052434161813372D+00,
     3  0.3895877487775678D+00,0.4761896472175091D+00,
     4  0.5655865920640418D+00,0.6582127296864272D+00,
     5  0.7542979518088908D+00,0.8537755832341785D+00,
     6  0.9562364723589304D+00,0.1060963377985253D+01,
     7  0.1167048795151135D+01,0.1273557132484655D+01,
     8  0.1379673611679821D+01,0.1484801201712189D+01,
     9  0.1588601075001942D+01,0.1690994504356371D+01,
     *  0.1792148624926298D+01,0.1892463792441635D+01,
     1  0.1992575303914530D+01,0.2093381088319298D+01,
     2  0.2196111379058176D+01,0.2302469780068165D+01,
     3  0.2414907917474639D+01,0.2537179499447541D+01,
     4  0.2675560343968776D+01,0.2841960603040176D+01,
     5  0.3064305628586582D+01,0.3458197112050093D+01/
c        
	
c        
c  Data for  49 nodes, valid for l in [1,10]
c        
c        Nodes:
c
	data xs11/
     1  0.1674265462154683D-01,0.8822260881793196D-01,
     2  0.2168537308360658D+00,0.4027460087103003D+00,
     3  0.6460696651722990D+00,0.9471189659268870D+00,
     4  0.1306353358057374D+01,0.1724426934492276D+01,
     5  0.2202200574220234D+01,0.2740730418058856D+01,
     6  0.3341227810918102D+01,0.4004990021070903D+01,
     7  0.4733308010318754D+01,0.5527364991281243D+01,
     8  0.6388143545165144D+01,0.7316356967510442D+01,
     9  0.8312413152227584D+01,0.9376410585460064D+01,
     *  0.1050815974939948D+02,0.1170722092623036D+02,
     1  0.1297295020274932D+02,0.1430454769018050D+02,
     2  0.1570110424985300D+02,0.1716164476007270D+02,
     3  0.1868516711156149D+02,0.2027067682677492D+02,
     4  0.2191721762492037D+02,0.2362389851453128D+02,
     5  0.2538991815993192D+02,0.2721458738200982D+02,
     6  0.2909735075057408D+02,0.3103780833420691D+02,
     7  0.3303573882369668D+02,0.3509112547245442D+02,
     8  0.3720418665022583D+02,0.3937541335781554D+02,
     9  0.4160561691792189D+02,0.4389599143964689D+02,
     *  0.4624819790409992D+02,0.4866448048641022D+02,
     1  0.5114783227501639D+02,0.5370223944670380D+02,
     2  0.5633305581609351D+02,0.5904760671789159D+02,
     3  0.6185622669217385D+02,0.6477420026515146D+02,
     4  0.6782585099499954D+02,0.7105489156854611D+02,
     *  0.7456107318075231D+02/
c        
c        Weights:
c
	data ws11/
     1  0.4296774572644824D-01,0.1000364897869585D+00,
     2  0.1572412824590662D+00,0.2145707886755588D+00,
     3  0.2721248786038124D+00,0.3300497913468560D+00,
     4  0.3885277903754586D+00,0.4477630216571596D+00,
     5  0.5079609459456848D+00,0.5693018018109085D+00,
     6  0.6319107666068601D+00,0.6958305497813057D+00,
     7  0.7610042184988632D+00,0.8272746715160054D+00,
     8  0.8944019185630363D+00,0.9620929575008682D+00,
     9  0.1030035446814064D+01,0.1097927183246535D+01,
     *  0.1165497077372543D+01,0.1232517145176483D+01,
     1  0.1298807309874238D+01,0.1364235419002204D+01,
     2  0.1428714529994609D+01,0.1492198896072174D+01,
     3  0.1554679552652564D+01,0.1616180047895499D+01,
     4  0.1676752645765075D+01,0.1736475204772532D+01,
     5  0.1795448865492478D+01,0.1853796647333022D+01,
     6  0.1911663052557138D+01,0.1969214801700818D+01,
     7  0.2026642882421895D+01,0.2084166192266553D+01,
     8  0.2142037212518373D+01,0.2200550397775895D+01,
     9  0.2260054363449363D+01,0.2320969610408550D+01,
     *  0.2383814650990293D+01,0.2449245407352465D+01,
     1  0.2518116506179773D+01,0.2591580510952148D+01,
     2  0.2671256788907916D+01,0.2759537520347332D+01,
     3  0.2860189018039616D+01,0.2979668841763401D+01,
     4  0.3130503826754813D+01,0.3342662116032618D+01,
     *  0.3746076507148695D+01/
c        

	if(l.gt.10) stop 'l out of bounds in l2dpw()'

	if (l .ge. 1 .and. l .le. 3) then
	   n = 30
	   do i=1,n
	      xs(i)=xs01(i)
	      ws(i)=ws01(i)
	   enddo
	elseif (l .gt. 3 .and. l .le. 10) then
	   n = 49
	   do i=1,n
	      xs(i)=xs11(i)
	      ws(i)=ws11(i)
	   enddo
	   
	endif
c
	return
	end
c
c
c
	subroutine l2dp1quad(eps,d,eta,xs,ws,n)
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

	dlam = 2*pi*d/eta

	if (dmax.le.dlam) then
	   itype = 1
	   npts = 16+4*int(log10(1/eps))
	   call legeexps(itype,npts,t,u,v,w)

	   c0 = dmax/2
	   c1 = c0
	   do i=1,npts
	      xs(i) = c0 + c1*t(i)
	      ws(i) = w(i)*c0
	   enddo
	   n = npts
	   return
	else
	   itype = 1
cccc	   npts = 16
	   npts = 1-int(log10(eps))	   
	   npts = 10-int(log10(eps))	   
	   call legeexps(itype,npts,t,u,v,w)
c       scale and translate the nodes and weights to [0,dlam]
	   c0 = dlam/2
	   c1 = dlam/2
	   do i=1,npts
	      t1(i) = c0+c1*t(i)
	      w1(i) = c0*w(i)
	   enddo
	   
	   k = int(dmax/dlam)+1
	   ind=0
	   do j=1,k
	      do i=1,npts
		 ind=ind+1
		 xs(ind) = t1(i)+(j-1)*dlam
		 ws(ind) = w1(i)
	      enddo
	   enddo

c	   c0 = (dmax+k*dlam)/2
c	   c1 = (dmax-k*dlam)/2
c	   do i=1,npts
c	      ind=ind+1
c	      xs(ind) = c0+c1*t(i)
c	      ws(ind) = c1*w(i)
c	   enddo
	   n = ind
	   return
	endif

	end
	
