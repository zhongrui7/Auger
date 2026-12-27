program rcvvaug
  !
  ! **********************************************************
  ! CALCULATE RELATIVISTIC CORE-VALENCE-VALENCE AUGER SPECTRA
  ! **********************************************************
  !
  ! Preliminary: non-relativistic version by G. Hoermandinger 1988-1989
  !
  ! written by L. Szunyogh  Oct 1991
  !
  implicit double precision (a-h,o-z)

  parameter (nemax=500,nemax2=1000,n1m=300,nemf=15,nemf2=30)
  parameter (km=3,kmtot=28)

  character(len=50) :: name, filen
  character(len=78) :: title
  character(len=10) :: namorb

  dimension e1(n1m),e(nemax),efile(nemf),efile2(nemf2), &
            e2(nemax2),irange(nemf,nemf2)
  dimension z(-km-1:km),udos(nemax,-km-1:km),dos(nemax,-km-1:km)
  dimension crsfile(nemf,nemf2,-km-1:km,-km-1:km), &
            crs(nemax,-km-1:km,-km-1:km)
  dimension p(nemax2,kmtot),psum(kmtot)
  dimension pdiag(nemax2),ptot(nemax2)
  dimension iord(kmtot),ikap(kmtot),ikapp(kmtot)
  dimension y(nemax),phelp(n1m)
  dimension p1(n1m,4),p1tot(n1m),p1diag(n1m)

  data pi/3.1415926536/,efac/13.606/,tiny/1.0d-5/

  !
  !  open i/o files  *****************
  !
  in=1
  jdos=2
  jmat=3
  jprt=7
  jspect=8

  open(unit=in,file='rcvvaug.in')

  !
  ! dos file
  !
  read(in,1) filen
  write(*,1) filen
  open(unit=jdos,file=filen)

  !
  ! matrix element file
  !
  read(in,1) filen
  write(*,1) filen
  open(unit=jmat,file=filen)

  !
  ! print file
  !
  read(in,1) filen
  write(*,1) filen
  open(unit=jprt,file=filen)

  !
  ! spectrum file
  !
  read(in,1) filen
  write(*,1) filen
  open(unit=jspect,file=filen)

  ! ******************************

  read(in,2) title
  write(*,2) title

  !
  ! spectrometer resolution (fwhm in eV)
  !
  read(in,*) hws
  write(*,*) hws

  !
  ! valence band lifetime broadening (fwhm in eV)
  ! (DOS will be broadened before convolution,
  !  i.e. valence band holes are considered to be independent)
  !
  read(in,*) hwlev
  write(*,*) hwlev
  hwlr=hwlev/efac

  !
  ! core hole lifetime broadening (fwhm in eV)
  !
  read(in,*) hwc
  write(*,*) hwc

  !
  ! two-hole final state lifetime broadening (fwhm in eV)
  !
  read(in,*) hwlf
  write(*,*) hwlf

  !
  ! relativistic or nonrelativistic densities of states (1/0)
  !
  read(in,*) krel
  write(*,*) krel

  !
  ! shift the unbroadened spectrum downwards
  !
  read(in,*) u
  write(*,*) u

  !
  ! ***********  read in matrixelements ***************
  !
  read(jmat,*)
  read(jmat,1) name
  read(jmat,*)
  read(jmat,3) namorb
  read(jmat,*)
  read(jmat,*) ecore
  read(jmat,*)
  read(jmat,*) e0,de,nume
  read(jmat,*)
  read(jmat,*) lmax
  read(jmat,*)
  read(jmat,*) a0
  read(jmat,*)
  read(jmat,*)

  write(jprt,*) ' Matrixelements'
  write(jprt,1) name
  write(jprt,3) namorb
  write(jprt,4) ((kap,kapp,kapp=-lmax-1,kap),kap=-lmax-1,-1), &
       ((kap,kapp,kapp=-lmax-1,-1), &
        (kap,kapp,kapp=1,kap),kap=1,lmax)

  write(jspect,2) title
  write(jspect,1) name
  write(jspect,10) hws,hwlev,hwc,hwlf

  conv=2.0*pi/a0
  conv=conv*conv
  if(krel.eq.0) conv=1.0

  nume2=2*nume-1
  necount=nume*nume
  do 100 i=1,nume
    efile(i)=e0+de*(i-1)
100 continue

  et0=2.0*e0-ecore
  do 105 i=1,nume2
    efile2(i)=et0+de*(i-1)
    do 106 j=1,nume
      jp=i+1-j
      irange(j,i)=1
      if(jp.lt.1.or.jp.gt.nume) then
        irange(j,i)=0
        goto 106
      endif

      read(jmat,*) ii,jj,dum,eep,ee, &
           ((crsfile(jj,ii,kap,kapp),kapp=-lmax-1,kap), &
             kap=-lmax-1,-1), &
           ((crsfile(jj,ii,kap,kapp),kapp=-lmax-1,-1), &
            (crsfile(jj,ii,kap,kapp),kapp=1,kap),kap=1,lmax)

      write(jprt,5) i,j,efile2(i),efile(jp),efile(j), &
           ((crsfile(j,i,kap,kapp),kapp=-lmax-1,kap), &
             kap=-lmax-1,-1), &
           ((crsfile(j,i,kap,kapp),kapp=-lmax-1,-1), &
            (crsfile(j,i,kap,kapp),kapp=1,kap),kap=1,lmax)

      if(ii.ne.i.or.jj.ne.j.or.abs(eep-efile(jp)).gt.tiny.or. &
         abs(ee-efile(j)).gt.tiny) then
        write(6,*) i,j,efile(jp),efile(j)
        write(6,*) ii,jj,eep,ee
        stop ' shit happened'
      endif
106 continue
105 continue

  !
  ! ***************  read in densities of states  ***************
  !
  read(jdos,1) name
  read(jdos,*)
  read(jdos,*) ef
  ef=conv*ef
  read(jdos,*) lmax
  read(jdos,*) maxd
  read(jdos,*)

  ii=0
  do 110 i=1,maxd

    if(krel.eq.0) then
      read(jdos,*) energy,(z(l),l=0,lmax),bla
      if(bla.lt.tiny.and.ii.eq.0) goto 110
      ii=ii+1
      e(ii)=energy*conv
      udos(ii,-1)=z(0)
      do 115 l=1,lmax
        fl=dble(2*l+1)
        fl=fl+fl
        fl1=dble(2*l)
        fl2=dble(2*l+2)
        fl1=fl1/fl
        fl2=fl2/fl
        udos(ii,l)=z(l)*fl1
        udos(ii,-l-1)=z(l)*fl2
115   continue
    else
      read(jdos,*) energy,bla,z(-1), &
                   (z(l),z(-l-1),l=1,lmax)
      if(bla.lt.tiny.and.ii.eq.0) goto 110
      ii=ii+1
      e(ii)=energy*conv
      do 116 k=-lmax-1,lmax
        udos(ii,k)=z(k)
116   continue
    endif

110 continue
  ne=ii

  write(jprt,*)
  write(jprt,*) ' Densities of states'
  do 120 i=1,ne
    write(jprt,6) e(i),udos(i,-1), &
                 (udos(i,l),udos(i,-l-1),l=1,lmax)
120 continue

  nef=iright(e,ne,ef)

  ! check energy ranges:
  if(e(1).lt.efile(1).or.e(nef).gt.efile(nume)) then
    write(6,*) ' energy range of matrix elements must exceed', &
               ' that of DOS!'
    stop
  endif

  !
  !  life time broadening of DOS **********************
  !
  call dosbroad(ef,nef,e,udos,hwlr,dos,lmax)

  write(jprt,*)
  write(jprt,*) ' Densities of states after broadening'
  do 125 i=1,nef
    write(jprt,6) e(i),dos(i,-1), &
                 (dos(i,l),dos(i,-l-1),l=1,lmax)
125 continue

  ii=0
  do 127 k=-lmax-1,lmax
    if(k.eq.0) goto 127
    do 128 kp=-lmax-1,k
      if(kp.eq.0) goto 128
      ii=ii+1
      ikap(ii)=k
      ikapp(ii)=kp
128 continue
127 continue

  ktot=ii
  write(6,*) ' ktot=',ktot

  !
  ! determine boundaries for energy loop ***************
  !
  e1ryd=ecore
  e2min=2.0*e(1)-e1ryd
  e2max=2.0*e(nef)-e1ryd

  ! set up final energy scale e2 (double grid has been set for array e2)
  de=e(2)-e(1)
  de2=e(3)-e(1)
  ne2=int((e2max-e2min)/de2)+1
  ee=e2min-de2
  do 130 i=1,ne2
    ee=ee+de2
    e2(i)=ee
130 continue

  ! index values for test output of matrix elements:
  ktest=ne2/6

  !
  ! start loop over final energies *********************
  !
  do 150 ie2=1,ne2
    write(6,*) ie2,(e2(ie2)+e1ryd)/2.

    !
    ! valence band energy boundaries for this final energy:
    !
    emax=min(e1ryd+e2(ie2)-e(1),e(nef))
    emin=max(e1ryd+e2(ie2)-e(nef),e(1))
    ilast=iright(e,nef,emax)
    ifst=leftind(e,nef,emin)
    nval=ilast-ifst+1

    ! ********************************************************************
    ! interpolate matrix elements to DOS energy grid for this final energy
    ! ********************************************************************

    ! documentation:
    idoc=0
    if(mod(ie2,ktest).eq.0) idoc=1
    if(ie2.eq.1.or.ie2.eq.2) idoc=1
    if(ie2.eq.ne2-1.or.ie2.eq.ne2) idoc=1

    call matinter(crsfile,efile,nume,efile2,nume2, &
         nemf,nemf2,lmax,irange,e2(ie2),emin,emax,e,nemax,crs, &
         ifst,ilast,idoc,jprt)

    ! *******************************************************************
    !                   put together spectrum:
    ! *******************************************************************

    ii=0
    do 160 k=-lmax-1,lmax
      if(k.eq.0) goto 160

      do 165 kp=-lmax-1,k
        if(kp.eq.0) goto 165

        ii=ii+1
        do 170 i=ifst,ilast
          ip=ilast+ifst-i
          y(i)=crs(i,k,kp)*dos(i,k)*dos(ip,kp)
170     continue
        p(ie2,ii)=simpson(y(ifst),nval,de)

165   continue
160 continue

    !
    ! sum up diagonal contributions and total spectrum:
    !
    pdiagg=0.
    ptott=0.
    do 180 ii=1,ktot
      if(ikap(ii).eq.ikapp(ii)) pdiagg=pdiagg+p(ie2,ii)
      ptott=ptott+p(ie2,ii)
180 continue
    pdiag(ie2)=pdiagg
    ptot(ie2)=ptott

150 continue

  !
  ! end of loop over final energies **********************************
  !

  !
  ! determine relative magnitudes of partial spectra:
  !
  psumtot=0.
  do 190 ie2=1,ne2
    psumtot=psumtot+ptot(ie2)
190 continue

  do 200 ii=1,ktot
    psumma=0.
    do 201 ie2=1,ne2
      psumma=psumma+p(ie2,ii)
201 continue
    psum(ii)=psumma/psumtot
200 continue

  !
  ! maximum of total unbroadened spectrum:
  !
  pmax=0.
  do 205 i=1,ne2
    if(ptot(i).gt.pmax) pmax=ptot(i)
205 continue

  !
  ! ordering of partial spectra according to magnitude:
  !
  call order(psum(1),ktot,iord)

  ! ********************************************************************
  ! BROADENING DUE TO LIFE TIME OF CORE HOLE AND SPECTROMETER RESOLUTION
  ! ********************************************************************
  ! (only the most important contributions are broadened)

  snorm=0.
  write(6,*) ' broad'
  call broad(e2(1),ptot,nemax2,ne2,iminb, &
       e1(1),p1tot,phelp,n1m,n1,snorm,smax,hws,hwlf,hwc,u)

  do 210 i=1,4
    write(6,*) ' broad'
    call broad(e2(1),p(1,iord(i)),nemax2,ne2,iminb, &
         e1(1),p1(1,i),phelp,n1m,n1,snorm,dummy,hws,hwlf,hwc,u)
210 continue

  write(6,*) ' broad'
  call broad(e2(1),pdiag,nemax2,ne2,iminb, &
       e1(1),p1diag,phelp,n1m,n1,snorm,dummy,hws,hwlf,hwc,u)

  ! ********************************************************************
  !                      OUTPUT OF SPECTRA
  ! ********************************************************************

  e2maxev=e2max*efac

  !
  ! unbroadened spectra
  !
  write(jprt,*) ' unbroadened spectra'
  write(jprt,7) (ikap(iord(i)),ikapp(iord(i)),i=1,4)
  write(jprt,8) (e2(i)-e2max,ptot(i), &
                 (p(i,iord(ii)),ii=1,4),pdiag(i),i=1,ne2)

  !
  ! broadened spectra
  !
  write(jspect,3) namorb
  write(jspect,6) ecore*efac
  write(jspect,7) (ikap(iord(i)),ikapp(iord(i)),i=1,4)
  write(jspect,8) (e1(i)-e2maxev,p1tot(i)/snorm, &
                   (p1(i,ii)/snorm,ii=1,4),p1diag(i)/snorm,i=iminb,n1)

  write(jspect,9) (ikap(iord(i)),ikapp(iord(i)),i=1,4)
  write(jspect,6) (e1(i)-e2maxev,p1tot(i), &
                   (p1(i,ii),ii=1,4),p1diag(i),i=iminb,n1)

1  format(a50)
2  format(a78)
3  format(a10)
4  format(/1x,'i2',2x,'i',3x,'e2',4x,'ep',4x,'e',2x, &
          28(i6,i3,'    ')/)
5  format(2i3,3f6.2,28d13.5)
6  format(f11.5,6f9.3)
7  format(4x,'e2',5x,5x,'Total',3x,4(5x,i2,1x,i2,3x),5x,'Diag.')
8  format(f11.5,6e13.5)
9  format(4x,'e2',5x,4x,'Total',4(4x,i2,1x,i2),4x,'Diag.')
10 format('   HWS=',f5.2,' eV','    HWL=',f5.2,' eV', &
          '   HWC=',f5.2,' eV','   HWLF=',f5.2,' eV')

  stop ' FORTRAN stop'
end program rcvvaug


subroutine dosbroad(ef,nef,e,udos,hwlr,dos,lmax)
  ! ====================================================
  implicit double precision (a-h,o-z)

  !
  ! life-time broadening of valence band states with Lorentzian
  ! only states below Efermi enter the integral
  ! DOS is required on an equidistant energy mesh!
  !
  parameter (nemax=500)
  parameter (km=3)

  dimension e(nemax),udos(nemax,-km-1:km),dos(nemax,-km-1:km)
  dimension a(nemax)

  data pi/3.141596/,ilor/2/,hwlr0/0.1/

  write(6,*) ' I am in dosbroad'
  if(hwlr.lt.hwlr0) then
    do 200 k=-lmax-1,lmax
      if(k.eq.0) goto 200
      do 201 j=1,nef
        dos(j,k)=udos(j,k)
201   continue
200 continue
    write(6,*) ' I am out of dosbroad'
    return
  endif

  estep=e(2)-e(1)
  do 100 k=-lmax-1,lmax
    if(k.eq.0) goto 100
    do 90 i=1,nef
      do 80 j=1,nef
        a(j)=udos(j,k)
80    continue
      if(ilor.eq.1) then
        ! halfwidth of Lor. increases linearly with binding E.:
        gam=hwlr*(ef-e(i))/(ef-e(1))/2.0e0
      endif
      if(ilor.eq.2) then
        ! halfwidth of Lor. increases quadr.:
        gam=hwlr*((ef-e(i))/(ef-e(1)))**2/2.0e0
      endif
      dos(i,k)=convlo(gam,a(1),i,estep,1,nef,pi)
90  continue
100 continue

  write(6,*) ' Out of dosbroad'
  return
end subroutine dosbroad


subroutine broad(ein,a0,n0,max0,mine1, &
                 e1,a1,ai,n1m,n1,snorm,smax,hws,hwl,hwc,u)
  ! ==============================================================
  !
  !     interpolate to plot-grid and convolute with lorentzian
  !     for life-time broadening of core hole + valence band holes
  !     and gaussian spectrometer resolution
  !
  implicit double precision (a-h,o-z)
  parameter (ngc=100,nmax=500)
  dimension ein(n0),a0(n0),e0(nmax),e1(n1m),a1(n1m),ai(n1m)
  dimension gc(-ngc:ngc),ah(-ngc:ngc)
  data hwc0/5.e-03/,cfac/13.606/
  data estep/0.05e0/
  data ix0/201/,pi/3.141596/

  !
  !     convert from rydberg to ev:
  !
  write(6,*) ' I am in broad'
  do i=1,max0
    e0(i)=ein(i)*cfac-u
  end do

  de0=e0(2)-e0(1)
  e0max=e0(max0)
  e00=e0max
  do i=max0+1,nmax
    e00=e00+de0
    e0(i)=e00
    a0(i)=0.0
    if(e00-e0max.gt.u) goto 10
  end do
10 max=i

  !udo  this next line is not in the orginal program
  nlst=n1

  if(snorm.gt.0.e0) goto 200

  evmin=e0(1)-1.
  evmax=e0(max)+1.
5 n1=nint((evmax-evmin)/estep)+1
  if(n1.gt.n1m) then
    estep=estep+estep
    goto 5
  endif

  ! create nice numbers for energy:
  i0=nint(evmin/estep)
  evmin=i0*estep

  !
  !     set up plot-grid and determine min-energy
  !
  nlst=n1
  write(6,*) ' I know what nlst is:',nlst
  do 20 i=1,n1
    e1(i)=evmin+(i-1)*estep
    if(e1(i).gt.e0(max).and.nlst.eq.n1) nlst=i
20 continue
22 continue

  do 25 i=1,n0
    if(a0(i).gt.0.e0) goto 27
25 continue
27 emin0=e0(i)

  do 30 i=1,n1
    if(e1(i).gt.emin0) goto 40
30 continue
40 mine1=i

200 continue

  !
  !     interpolate
  !
  do 50 i=mine1,nlst
    j=0
45  j=j+1
    if(e0(j).lt.e1(i).and.j.lt.max) goto 45
    j=j-2
    if(j.lt.1) j=1
    if(j.gt.max-3) j=max-3
    call inter(e0(j),a0(j),4,e1(i),ai(i))
50 continue

  do i=1,mine1-1
    ai(i)=0.
  end do
  do i=nlst+1,n1
    ai(i)=0.
  end do

  do 90 i=mine1,n1
    !
    !     determine halfwidth for life-time broadening
    !     (2 final valence holes + 1 initial core hole)
    !
    dele=(e1(nlst)-e1(i))/(e1(nlst)-e1(mine1))
    gam=(hwl*dele*dele+hwc)/2.0e0

    !
    !     convolute now
    !
    a1(i)=convlo(gam,ai,i,estep,mine1,n1,pi)
90 continue

  !
  !     overwrite unbroadened data in ai with life-time
  !     broadened spectrum
  !
  do 95 i=1,n1
    ai(i)=a1(i)
95 continue

  if(hws.ne.0.) then
    !
    !        set up gaussian convolution function
    !
    afac=-log(0.5d0)/(hws/2.0e0)**2
    bfac=sqrt(afac/pi)
    do 80 i=-ngc,ngc
      gc(i)=exp(-afac*(i*estep)**2)*bfac
80  continue

    !
    !        convolute now
    !
    do 85 i=mine1,n1
      a1(i)=convgau(ai,i,gc,ah,estep,ngc,n1)
85  continue
  endif

  if(snorm.gt.0.e0) goto 300

  !
  !     determine maximum and set equal to 100.
  !
  smax=0.e0
  do 100 i=mine1,n1
    if(a1(i).gt.smax) smax=a1(i)
100 continue
  snorm=100.d0/smax

300 continue

  do 110 i=mine1,n1
    a1(i)=a1(i)*snorm
110 continue

  write(6,*) ' Out of broad'
  return
end subroutine broad


double precision function convlo(gam,a1,ind,estep,mine1,n1,pi)
  ! ==================================================================
  implicit double precision (a-h,o-z)

  !
  !     do the convolution integral by trapezoidal rule
  !
  dimension a1(n1)
  write(6,*) ' Out of convlo'
  sum=0.0
  do 10 i=mine1,n1
    atp=atan(estep*((i-ind)+0.5)/gam)
    atm=atan(estep*((i-ind)-0.5)/gam)
    sum=sum+a1(i)*(atp-atm)
10 continue

  convlo=sum/pi
  write(6,*) ' Out of convlo'
  return
end function convlo


double precision function convgau(a1,ind,gc,ah,estep,ngc,n1)
  ! ================================================================
  implicit double precision (a-h,o-z)

  !
  !     do the convolution integral by trapezoidal rule
  !
  dimension a1(n1),gc(-ngc:ngc),ah(-ngc:ngc)

  write(6,*) ' In convgau'
  do 10 i=-ngc,ngc
    ah(i)=0.d0
10 continue

  do 20 i=0,ngc
    imx=ind+i
    if(imx.gt.n1) goto 30
    ah(i)=a1(imx)*gc(i)
20 continue

30 do 40 i=-1,-ngc,-1
    imx=ind+i
    if(imx.lt.1) goto 50
    ah(i)=a1(imx)*gc(i)
40 continue

50 sum=0.d0
  do 60 i=-ngc,ngc
    sum=sum+ah(i)
60 continue

  convgau=sum*estep
  write(6,*) ' Out of convgau'
  return
end function convgau


subroutine matinter(crsfile,efile,nume,efile2,nume2, &
                    nemf,nemf2,km,irange,e2,emin,emax,e,nemax,crs, &
                    ifst,ilast,idoc,jprt)
  ! ========================================================
  implicit double precision (a-h,o-z)

  !
  ! interpolation of CVV matrix elements on DOS energy grid for
  ! a special final state energy
  !
  ! input: crsfile      matrix elements in the of input file
  !        efile        valence band energy of input file
  !        nume         number of VB energies actually read in
  !        efile2       final state energy of input file
  !        nume2        number of FS energies read in
  !        nemf,nemf2   array dimensions
  !        irange       =1, if crs has been calculated at a special
  !                     e and e2; 0 otherwise
  !        e2           final state energy
  !        e            DOS energy grid
  !        nemax        dimension of e
  !        ifst, ilast  indices of e between which crs should be
  !                     interpolated
  !        idoc         if =1: documentation
  !
  ! output: crs
  !
  parameter(kml=3,nm=50)

  dimension crsfile(nemf,nemf2,-kml-1:kml,-kml-1:kml), &
            efile(nemf),efile2(nemf2), &
            irange(nemf,nemf2),e(nemax), &
            crs(nemax,-kml-1:kml,-kml-1:kml)
  dimension ehelp(nm),chelp(nm),crs1(nm,-kml-1:kml,-kml-1:kml)

  write(6,*) ' In matinter'

  !
  ! find efile2 points immediately left and right
  ! of the actual e2 (if2l,if2r):
  !
  if2l=leftind(efile2,nume2,e2)
  if2r=iright(efile2,nume2,e2)

  !
  ! valence band energy range: find efile points immediately
  ! left of emin and right of emax (ifl,ifr):
  !
  ifl=leftind(efile,nume,emin)
  ifr=iright(efile,nume,emax)

  !
  ! for interpolation lateron, we may have to calculate the boundary
  ! values of the crs in a different way (to understand the whole
  ! thing, draw a diagram e vs. e2)
  !
  insleft=0
  insright=0
  if(irange(ifl,if2r).eq.0) insleft=1
  if(irange(ifr,if2l).eq.0) insright=1

  !
  ! now calculate the crs's for e2 and all values of efile
  ! between ifl and ifr and store them in crs1:
  !
  ! boundary values (interpolation along boundaries of e/e2 range):
  !
  nint=5
  if(nume.lt.nint) nint=nume
  if(insleft.eq.1) then
    ebar=(efile2(nume2)+efile2(1))/2.
295 ehelp(ifl)=e2-ebar+efile(1)
    !        if(ehelp(ifl).ge.emin)then
    !          ifl=ifl+1
    !          goto 295
    !        endif

    do 305 l=-km-1,km
      if(l.eq.0) goto 305
      do 304 lp=-km-1,l
        if(lp.eq.0) goto 304
        do 300 i=nume,1,-1
          i2=nume2-nume+i
          chelp(i)=crsfile(i,i2,l,lp)
300     continue
        call lagrange(efile(1),chelp(1),nume,nint,ehelp(ifl), &
                      crs1(ifl,l,lp),iextra)
304   continue
305 continue

    if(idoc.eq.1) write(jprt,307)
307 format(' non-grid value for lower e boundary')
  endif

  if(insright.eq.1) then
297 ehelp(ifr)=e2-efile2(1)+efile(1)
    !        if(ehelp(ifr).le.emax)then
    !          ifl=ifl-1
    !          goto 297
    !        endif

    do 315 l=-km-1,km
      if(l.eq.0) goto 315
      do 314 lp=-km-1,l
        if(lp.eq.0) goto 314
        do 310 i=1,nume
          chelp(i)=crsfile(i,i,l,lp)
310     continue
        call lagrange(efile(1),chelp(1),nume,nint,ehelp(ifr), &
                      crs1(ifr,l,lp),iextra)
314   continue
315 continue

    if(idoc.eq.1) write(jprt,317)
317 format(' non-grid value for upper e boundary')
  endif

  if(idoc.eq.1) write(jprt,320) ifl,ifr
320 format(' ifl,ifr: ',2i4)

  !
  ! get the rest of crs1:
  !
  do 202 if=ifl,ifr
    if(if.eq.ifl.and.insleft.eq.1) goto 202
    if(if.eq.ifr.and.insright.eq.1) goto 202
    ehelp(if)=efile(if)

    do 201 l=-km-1,km
      if(l.eq.0) goto 201
      do 200 lp=-km-1,l
        if(lp.eq.0) goto 200
        do 190 i=if,if+nume-1
          chelp(i)=crsfile(if,i,l,lp)
190     continue
        call lagrange(efile2(if),chelp(if),nume,nint, &
                      e2,crs1(if,l,lp),iextra)
200   continue
201 continue
202 continue

  if(idoc.eq.1) then
    write(jprt,204)
204 format(' crs1:')
    do 207 i=ifl,ifr
      write(jprt,206) i,ehelp(i), &
           ((crs1(i,l,lp),lp=-km-1,l),l=-km-1,-1), &
           ((crs1(i,l,lp),lp=-km-1,-1), &
            (crs1(i,l,lp),lp=1,l),l=1,km)
207 continue
206 format(i3,f10.5,28e13.5)
  endif

  !
  ! now we have a function crs1 on a mesh efile and we want a function
  ! crs on a mesh e and that's all
  !
  nf=ifr-ifl+1
  nint=6
  if(nint.gt.nf) nint=nf
  do 210 ie=ifst,ilast
    do 209 l=-km-1,km
      if(l.eq.0) goto 209
      do 208 lp=-km-1,l
        if(lp.eq.0) goto 208
        do 205 i=ifl,ifr
          chelp(i)=crs1(i,l,lp)
205     continue
        call lagrange(efile(ifl),chelp(ifl),nf,nint,e(ie), &
                      crs(ie,l,lp),iextra)

        if(iextra.eq.1.and.idoc.eq.1) write(jprt,220) ie,e(ie), &
             ((crs(ie,k,kp),kp=-km-1,k),k=-km-1,-1), &
             ((crs(ie,k,kp),kp=-km-1,-1), &
              (crs(ie,k,kp),kp=1,k),k=1,km)
208   continue
209 continue
210 continue

220 format(' extrapolation: crs, ie=',i3,' e(ie)=',f10.5/28e13.5)

  !
  ! test output:
  !
  if(idoc.eq.1) then
    write(jprt,230) e2
    do 225 ie=ifst,ilast
      write(jprt,250) ie,e(ie), &
           ((crs(ie,l,lp),lp=-km-1,l),l=-km-1,-1), &
           ((crs(ie,l,lp),lp=-km-1,-1), &
            (crs(ie,l,lp),lp=1,l),l=1,km)
225 continue
    write(jprt,260)
  endif

230 format(' e2: ',f10.5)
250 format(i3,f10.5,28e13.4)
260 format(120('-'))

  write(6,*) ' out of matinter'
  return
end subroutine matinter


subroutine lagrange(x,y,ndim,npkt,xval,yinter,iextra)
  ! =========================================================
  implicit double precision (a-h,o-z)
  dimension x(ndim),y(ndim)

  !
  ! Interpolation mit Komfort
  ! iextra = 0, wenn keine Extrapolation
  !          1, wenn Extrapolation nach oben
  !         -1, wenn Extrapolation nach unten
  !
  write(6,*) ' in lagrange'
  iextra=0
  if(xval.lt.x(1)) iextra=-1
  if(xval.gt.x(ndim)) iextra=1

  !
  ! Suche 1. Punkt rechts von xval, falls es ihn gibt:
  !
  igr=0
10 igr=igr+1
  if(x(igr).eq.xval) then
    yinter=y(igr)
    return
  endif
  if(x(igr).lt.xval.and.igr.lt.ndim) goto 10

  !
  ! Bestimme 1. Punkt f. Interpolation
  !
  ileft=npkt/2
  if(mod(npkt,2).ne.0) ileft=ileft+1
  ifst=igr-ileft

  if(ifst.le.0) ifst=1
  if(ifst.gt.ndim-npkt+1) ifst=ndim-npkt+1

  !
  ! Lasst uns interpolieren:
  !
  call inter(x(ifst),y(ifst),npkt,xval,yinter)

  ! Und das war's dann auch schon, Leute!
  write(6,*) ' Out of Lagrange'
  return
end subroutine lagrange


subroutine inter(r,p,n,rs,ps)
  ! =================================
  implicit double precision (a-h,o-z)

  !
  !     interpolate via lagrange
  !
  dimension r(n),p(n)
  write(6,*) ' In inter'
  ps=0.e0
  do 1 j=1,n
    term=1.e0
    denom=1.e0
    do 2 i=1,n
      if(i.eq.j) goto 2
      denom=denom*(r(j)-r(i))
      term=term*(rs-r(i))
2   continue
    ps=ps+term*p(j)/denom
1 continue

  write(6,*) ' Out of inter'
  return
end subroutine inter


integer function leftind(field,ndim,value)
  ! ==============================================
  ! index of the field element immediately left of value
  ! if value is lower than field(1), 1 is returned
  !      implict real*8 (a-h,o-z)
  double precision field,value
  dimension field(ndim)

  do 10 i=ndim,1,-1
    if(field(i).lt.value) goto 20
10 continue
20 leftind=i

  if(leftind.lt.1) leftind=1
  return
end function leftind


integer function iright(field,ndim,value)
  ! =============================================
  ! index of the field element immediately right of value
  ! if value is greater than fieldhndim), ndim is returned
  !      implict real*8 (a-h,o-z)
  double precision field,value
  dimension field(ndim)

  do 10 i=1,ndim
    if(field(i).gt.value) goto 20
10 continue
20 iright=i

  if(iright.gt.ndim) iright=ndim
  return
end function iright


double precision function simpson(fct,n,dx)
  ! ===============================================
  implicit double precision (a-h,o-z)

  ! integration of fct using simpson integration
  ! equidistant point mesh
  dimension fct(n)
  sum=0.
  x0=fct(1)

  do 100 i=3,n,2
    x1=fct(i-1)
    x2=fct(i)
    sum=sum+dx*(x0+4*x1+x2)
    x0=x2
100 continue

  simpson=sum/3.
  if(mod(n,2).eq.0) simpson=simpson+(fct(n)+fct(n-1))*dx/2.
  return
end function simpson


subroutine order(f,n,ior)
  ! =============================
  implicit double precision (a-h,o-z)
  dimension f(n),ior(n)

  !
  ! f is to be arranged in decreasing order
  !
  do 10 i=1,n
    ior(i)=i
10 continue

  do 20 i=1,n-1
    do 30 j=i+1,n
      if(f(j).gt.f(i)) then
        g=f(j)
        f(j)=f(i)
        f(i)=g
        l=ior(j)
        ior(j)=ior(i)
        ior(i)=l
      endif
30  continue
20 continue

  return
end subroutine order
