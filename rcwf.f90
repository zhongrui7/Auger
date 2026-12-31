program rcore
!
implicit double precision (a-h,o-z)
!
parameter(noat=2)
parameter(nrad=400)
parameter(iorb=30)
!
common/bla/den(iorb),dq1(iorb),dfl(iorb),nqn(iorb),nql(iorb), nk(iorb),nmax(iorb),nel(iorb),norb,icore
common/dira/dv(nrad),dr(nrad),dp(nrad),dq(nrad),dpas,z,nstop, nes,tets,np,nuc
character(len=4) titre(iorb)
common/ps2/titre,bar(10),test,testv
common/shoot/dgc(nrad,iorb),dpc(nrad,iorb)
common/ajf/icoul
common/oo/ xx(nrad),yy(nrad)
common/eee/ ra(noat,nrad)
common/ee/ za(noat,nrad)
common/xmesh/stval,delx
common/dd/ nt(noat),nz(noat),nnk(noat),nrc(noat),rc(noat), vc(noat)
common/atom/itot,iex,iscfat,nitpot,itatom
common/ay/rhotot(nrad,noat),char(nrad,noat),rhoc(nrad,noat), rhoold(nrad,noat)
common/short/iskip
common/tom/thfpot(nrad)
common/files/iunit8,iunt14
common/kiva/iturn,itcore,jturn,itval,iemode
common/ws/rws,nrws(noat)
common/ws1/rws1,nrws1(noat)
common/eshift/vcc(noat)
common/ewald/vew(noat)
common/sumec/icone
common/etot/tcore(noat)
dimension cwf(iorb)
character aa*20, potin*20, potout*20,rcwf_out*20
!
!     ***************************************************************
!     * calculate fully relativistically one-electron orbitals and  *
!     * total energy for free atoms or core one-electron orbitals   *
!     * and core charge density                                     *
!     * calculate kinetic energy contribution from the core         *
!     ***************************************************************
!
write(*,*) ' input?'
read(*,80) aa
open(unit=3,file=aa,status='old')
!
read(3,80) potin
80 format(a80)
open(unit=8,file=potin,status='old')
read(3,80) aa
open(unit=6,file=potout,status='unknown')
read(3,80) rcwf_out
open(unit=7,file=rcwf_out,status='unknown')
!
read(3,5) ipot,iskip,moat
!
if(iunit8.eq.1) go to 9
!
if(ipot.eq.0) call cpain
if(ipot.eq.1) call apwin
if(ipot.eq.2) call kkrin
!
9 natom=moat
!
call insld(natom)
!
wa=-1.0d00
z=nz(natom)
itatom=0
if(iscfat.eq.0) norb=icore
!
8 do 10 i=1,nrad
rr=dexp(stval+(i-1)*delx)
rhotot(i,natom)=0.0d00
rhoc(i,natom)=0.0d00
dr(i)=rr
thfpot(i)=0.0d00
if(ipot.lt.0)   dv(i)=fpot(rr,z,wa)
10 continue
!
!     add tail to the muffin-tin potential
!
if(ipot.lt.0)   go to 25
!
do 11 i=1,nrad
11 dp(i)=rhoold(i,natom)
!
12 if(iemode.ne.0) go to 13
last=nrc(natom)
rlast=rc(natom)
qval=rsimp(dp,dr,rc(natom),nrc(natom))
go to 15
!
13 if(iemode.eq.2) go to 14
last=nrws1(natom)
rlast=rws1
qval=rsimp3(dp,dr,rws1,nrws1(natom))
go to 15
!
14 last=nrws(natom)
rlast=rws
qval=rsimp3(dp,dr,rws,nrws(natom))
!
15 if(icoul.eq.2) qval=0.0d00
if(icoul.eq.0) go to 18
!
!              ..  V(r)/2  -Vc/2               r < R
!     Vat(r) = |
!     [a.u.]   |
!              |   0                                   icoul = 0
!              |  -(Z-Q)[ 1/r + 1/R ]          r > R   icoul = 1
!              .. -Z[ 1/r + 1/R]                       icoul = 0
!
do 17 i=1,nrad
17 thfpot(i)= -(nz(natom)-qval)/dr(i)
!
18 tail= 0.0d00
!
if(icoul.ne.0) tail=(nz(natom)-qval)/rlast
!
last1=last+1
!
do 19 i=1,last
dv(i) = za(natom,i)/2.0d00 -vc(natom)/2.d00 -vcc(natom)/2.0d00
19 continue
!
!
do 20 i=last1,nrad
dv(i) = thfpot(i) + tail
20 continue
!
write(6,'( '' Potential for type'',i2)') natom
write(6,'(4d20.10)') (dr(k),dv(k),k=1,nrad)
!
!     now do core part
!
25 do 27 i=1,nrad
xx(i)=0.0d00
!
do 27 j=1,norb
dgc(i,j)=0.0d00
dpc(i,j)=0.0d00
27 continue
!
imax0=0
np=nrad
!
do 100  j=1,norb
tets=test
30 do 31 kk=1,nrad
dp(kk)=0.0d00
31 dq(kk)=0.0d00
!
call resld (nqn(j),nql(j),nk(j),imax,den(j),dfl(j),dq1(j),j, natom )
!
if(imax.gt.imax0) imax0=imax
!
if (nstop.eq.0) go to 40
tets=test*10.0d00
go to 30
!
!     calculate (core) charge density
!
40 dp(1)=0.0d00
dq(1)=0.0d00
!
do 50  i=1,imax
dgc(i,j)=dp(i)
dpc(i,j)=dq(i)
xx(i)=xx(i)+nel(j)*(dp(i)*dp(i)+dq(i)*dq(i))
if(ipot.lt.0) rhotot(i,natom)=xx(i)
if(j.gt.icore) go to 50
rhoc(i,natom)=xx(i)
50 continue
!
100 continue
!
!     solve atomic problem selfconsistently, if wanted
!
np=imax0

if(iscfat.eq.0) go to 300
!
!
call poisat(natom)
if(nstop.eq.0) go to 25
!
!     write out the precious results
!
300 rinf=dr(np-1)
!
if(iskip.eq.0) go to 425
write(6,1)
do 420 i=1,norb
420 write(6,2) nqn(i),titre(i),den(i)
!
!     orthonormality relations
!
write(6,3)
425 do 450 i=1,norb
do 450 j=i,norb
if(nql(i).ne.nql(j)) go to 450
if(nk(i).ne.nk(j)) go to 450
!
do 440 k=1,np
yy(k)=dpc(k,i)*dpc(k,j)+dgc(k,i)*dgc(k,j)
440 continue
!
if(iemode.eq.0) anorm=rsimp(yy,dr,rc(natom),nrc(natom))
if(iemode.eq.1) anorm=rsimp3(yy,dr,rws1,nrws1(natom))
if(iemode.eq.2) anorm=rsimp3(yy,dr,rws,nrws(natom))
!
if(i.eq.j) cwf(i)=anorm
!
if(iskip.eq.0) go to 450
!
bnorm=rsimp(yy,dr,rinf,np)
write(6,4) nqn(i),titre(i),nqn(j),titre(j),bnorm,anorm
!
450 continue
!
!     calculate number of core electrons
!
do 460 k=1,np
460 xx(k)=rhoc(k,natom)
!
if(iemode.eq.0) anorm=rsimp(xx,dr,rc(natom),nrc(natom))
if(iemode.eq.1) anorm=rsimp3(xx,dr,rws1,nrws1(natom))
if(iemode.eq.2) anorm=rsimp3(xx,dr,rws,nrws(natom))
if(iturn.lt.itcore) go to 465
if(jturn.lt.itval) go to 465
write(6,6) anorm
!
465 if(iscfat.eq.0) go to 500
!
!     calculate total energy for free atom
!
call totec(natom)
go to 1000
!
!     calculate core part of total energy
!
500 eone=0.d00
!
do 700 i=1,icore
anorm=1.0d00
if(icone.eq.1) anorm=cwf(i)
700 eone = eone + anorm*nel(i)*den(i)
eone = 2.0d00*eone
!
dq(1)=0.0d00
nkk1=nnk(natom)
do 750 k=1,nkk1
dp(k) = (za(natom,k)-vc(natom)-vcc(natom))*rhoc(k,natom)
750 continue
!
if(iemode.eq.0) ev = rsimp(dp,dr,rc(natom),nrc(natom))
if(iemode.eq.1) ev = rsimp3(dp,dr,rws1,nrws1(natom))
!
evcor=0.0d00
if(icoul.eq.0) go to 800
!
do 760 i=last1,nrad
if(rhoc(i,natom).eq.0.) go to 770
760 continue
770 iend=i-1
!
do 780 i=last1,iend
780 evcor = evcor + (dv(i-1)+dv(i))*(dr(i)-dr(i-1))
!
800 tcore(natom) = eone - ev - evcor
!
if(iskip.eq.0) go to 1000
write(6,7) eone,ev,evcor,tcore(natom)
!
!
!  write out core charge densities
!
!      do j=1,nnk(natom)
!        write(7,6010) dr(j),rhoc(j,natom)
!      end do
  write(7,'(4d20.12)') (rhoc(j,natom),j=1,nnk(natom))
!
!
!  write out core wavefunctions
!
!
do 6000 i=1,norb
write(7,6008) nqn(i),titre(i)
write(7,6009) den(i)
write(7,5) nk(i)
write(7,5) nnk(natom)
do 6001 j=1,nnk(natom)
write(7,6010) dr(j),dgc(j,i),dpc(j,i)
6001 continue
6000 continue
!
!
1000 continue
!
stop
!
1 format('1',10x,'one electron energies'//)
2 format(10x,i2,a4,5x,e15.8)
3 format(10x//10x,'orthogonality relations'//)
4 format(10x,'(',i2,a4,',',i2,a4,')',3x,2e15.8)
5 format(5i4)
6 format(10x//10x,'number of core-electrons in atomic sphere = ', e15.8)
7 format(15x,'e-one core ',e20.12/15x,'pot -term ',e20.12/ 15x,' <V-correction> ',e20.12/ 15x,' <e-c> ',e20.12/)
6008 format(i1,a4)
6009 format(e15.8)
6010 format(3e20.10)
end
subroutine apwin
!
!     ******************************
!     * potential input apw type   *
!     ******************************
!
implicit double precision (a-h,o-z)

parameter(noat=2)
parameter(nrad=400)
parameter(irep=7)
!
integer u
complex(kind=kind(1.0d0)) sctamp
common/short/iskip
common/dolly/sctamp(irep),conc
common/samfac/confac
common/dd/nt(noat),nz(noat),nk(noat),nrc(noat),rc(noat), vc(noat)
common/ee/za(noat,nrad)
common/eee/ra(noat,nrad)
common/oo/p(nrad),r(nrad)
common/xmesh/stval,xdel
common/lat/aa,conc1
common/tit/title
common/files/iunit8,iunt14
common/ws/rws,nrws(noat)
common/ws1/rws1,nrws1(noat)
!
dimension title(20)
!
iunit8=1
imode=0
!
read(8,1) title
read(8,2) aa,conc,ilat
read(8,2) stval,xdel
!
if(stval.eq.0.) stval=-8.8d00
if(xdel.eq.0.) xdel=0.05d00
!
conc1=conc
u=0
if(iskip.eq.0) go to 50
write(6,8)title
write(6,9) aa,conc
!
!
50 do 120 n=1,noat
read(8,3) nz(n),nk(n),rc(n),vc(n)
if(iskip.ne.0) write(6,10) nz(n),nk(n),rc(n),vc(n)
kx=nk(n)
read(8,4) (ra(n,i),za(n,i),i=1,kx)
120 continue
!
call fitrad(imode)
!
do 190 n=1,noat
k1=nrc(n)
190 rc(n)=ra(n,k1)
!
call mike(ilat)

!
do n=1,noat
kmax=nk(n)
do k=1,kmax
   if(ra(n,k).gt.rws) exit
end do
nrws(n)=k-1
nk(n)=k
do k=1,kmax
   if(ra(n,k).gt.rws1) exit
end do
nrws1(n)=k-1
end do
!
vbar=conc*vc(1)+(1-conc)*vc(2)
vc(1)=vbar
vc(2)=vbar
!
if(iskip.eq.0) go to 350
!
write(6,5)
do n=1,noat
kmax=nk(n)
write(6,6)
write(6,7) (i,(ra(n,i+j),za(n,i+j),j=u,3),i=1,kmax,4)
end do
350 return
!
!
1 format(20a4)
2 format(2f10.5,i4)
3 format(2i4,2f10.5)
4 format(4e20.8)
5 format('1',10x/10x///'-----new input'///)
6 format(72x/12x,4('r',14x,'v',14x))
7 format(1x,i3,8e15.7)
8 format('1',20x,20a4//)
9 format(10x,'a0 = ',f10.5,' conc = ',f10.5/)
10 format(10x,'z = ',i4,' nk = ',i4,' rc = ',f10.5,' vc = ',f10.5/)
end
subroutine cpain
!
!     ****************************************************************
!     *       input routine for potentials in the cpa mode           *
!     ****************************************************************
!
implicit double precision (a-h,o-z)
!
parameter(irep=7)
parameter(noat=2)
parameter(nrad=400)
!
complex(kind=kind(1.0d0)) sctamp
!
common/dd/nt(noat),nz(noat),nk(noat),nrc(noat),rc(noat), vc(noat)
common/ee/za(noat,nrad)
common/eee/ra(noat,nrad)
common/samfac/confac
common/dolly/sctamp(irep),conc
common/short/iskip
common/lat/aa,conc1
common/tit/title
common/xmesh/stval,xdel
common/files/iunit8,iunt14
common/ws/rws,nrws(noat)
common/ws1/rws1,nrws1(noat)
!
!      dimension nsymbl(noat)
dimension title(20)
!
iunit8=1
!
read(8,1) title
read(8,2) aa,conc,ilat
read(8,2) stval,xdel
!
if(stval.eq.0.) stval=-8.8d00
if(xdel.eq.0.) xdel=0.05d00
!
conc1=conc
do n=1,noat
nt(n)=n
read(8,3) nz(n),nk(n),nrc(n),rc(n),vc(n)
kmax=nk(n)
read(8,4) (za(n,i),i=1,kmax)
!
do i=1,kmax
ra(n,i)=dexp(stval+ xdel*(i-1))
za(n,i)=za(n,i)/ra(n,i)
end do
end do
!
call mike(ilat)
!
do n=1,noat
kmax=nk(n)
do k=1,kmax
   if(ra(n,k).gt.rws) exit
end do
nrws(n)=k-1
nk(n)=k
do k=1,kmax
   if(ra(n,k).gt.rws1) exit
end do
nrws1(n)=k-1
end do
!
vbar=conc*vc(1)+(1-conc)*vc(2)
!
vc(1)=vbar
vc(2)=vbar
!
if(iskip.lt.2) go to 300
!
write(6,5) title
ii=0
write(6,6) aa,conc,vc(1)
write(6,10) confac
ii=0
do n=1,noat
write(6,7) n
write(6,8)
kmax=nk(n)
write(6,9) (i,(ra(n,i+j),za(n,i+j),j=ii,3),i=1,kmax,4)
end do
300 return
!
1 format(20a4)
2 format(2f10.5,i4)
3 format(4x,3i4,2f11.7)
4 format(5d15.8)
5 format('1',10x, 20a4//)
6 format(10x,'lattice constant ',f10.5/ &
10x,'concentration ',f10.5/10x,'muffin tin zero ',f10.5//)
7 format('1',10x,'potential for scatterer ',i4//)
8 format(72x/12x,4('r',14x,'v',14x))
9 format(1x,i3,8e15.7)
10 format(10x,'conversion factor to rydberg ',f10.5/)
end

function fpot(r,z,wa)
!
!     *************************************************
!     *  thomas fermi potential at the radial point r *
!     *  z          -  atomic number                  *
!     *  wa         -  ionicity - 1                   *
!     *************************************************
!
implicit double precision (a-h,o-z)
wc=dsqrt((r*(z+wa)**(1./3.))/0.8853)
wd=wc*(0.60112*wc+1.81061)+1.
we=wc*(wc*(wc*(wc*(0.04793*wc+0.21465)+0.77112)+1.39515)+1.81061)+ &
   1.
wc=(z+wa)*(wd/we)**2-wa
fpot=-wc/r
return
end
subroutine inouh (dp,dq,dr,dq1,dfl,dv,z,test,nuc,nstop,jc)
!
!     ****************************************
!     * start values for outward integration *
!     ****************************************
!
implicit double precision (a-h,o-z)
parameter(iorb=30)
parameter(nrad=400)
!
common/ps1/dep(10),deq(10),dd,dvc,dsal,dk,dm
common/trois/ dpno(4,iorb),dqno(4,iorb)
dimension dp(nrad),dq(nrad),dr(nrad)
!
do 3 i=1,10
dp(i)=0.0d00
3 dq(i)=0.0d00
!
if (nuc) 5,5,21
!
5 dval=z/dvc
deva1=-dval
deva2=dv/dvc+dval/dr(1)-dd
deva3=0.0d00
!
if (dk) 9,9,11
!
9 dbe=(dk-dfl)/dval
go to 15
11 dbe=dval/(dk+dfl)
!
15 dq(10)=dq1
dp(10)=dbe*dq1
go to 39
!
21 dval=dv+z*(3.0d00-dr(1)*dr(1)/(dr(nuc)*dr(nuc))) /(dr(nuc)+dr(nuc))
deva1=0.0d00
deva2=(dval-3.0d00*z/(dr(nuc)+dr(nuc)))/dvc-dd
deva3=z/(dr(nuc)*dr(nuc)*dr(nuc)*dsal)
!
if (dk) 33,33,35
!
33 dp(10)=dq1
go to 39
!
35 dq(10)=dq1
!
39 do 40 i=1,5
dp(i)=dp(10)
dq(i)=dq(10)
dep(i)=dp(i)*dfl
40 deq(i)=dq(i)*dfl
!
m=1
41 dm=m+dfl
dsum=dm*dm-dk*dk+deva1*deva1
dqr=(dsal-deva2)*dq(m+9)-deva3*dq(m+7)
dpr=deva2*dp(m+9)+deva3*dp(m+7)
dval=((dm-dk)*dqr-deva1*dpr)/dsum
dsum=((dm+dk)*dpr+deva1*dqr)/dsum
!
j=-1
!
do 44 i=1,5
dpr=dr(i)**m
dqr=dsum*dpr
dpr=dval*dpr
!
if (m.eq.1) go to 43
if (dabs(dpr/dp(i)).le.test.and.abs(dqr/dq(i)).le.test) j=1
!
43 dp(i)=dp(i)+dpr
dq(i)=dq(i)+dqr
dep(i)=dep(i)+dpr*dm
44 deq(i)=deq(i)+dqr*dm
!
if (j.eq.1) go to 99
dp(m+10)=dval
dq(m+10)=dsum
m=m+1
!
if (m.le.20) go to 41
!
nstop=45
99 do 101 i=1,4
dpno(i,jc)=dp(i+9)
101 dqno(i,jc)=dq(i+9)
999 return
end
subroutine insld(natom)
!
!     ************************************
!     * input subroutine for core-module *
!     ************************************
!
implicit double precision (a-h,o-z)
parameter(noat=2)
parameter(nrad=400)
parameter(iorb=30)
!
!     z        -  atomic number
!     norb     -  number of orbitals
!     icore    -  number of core orbitals
!     nitoe    -  number of iterations to adjust one electron
!                 energies (default=15)
!     itot     -  : 0 no total energy for atom and core
!                 : 1 total energy for atom and core
!     iex      -  : 0 gunnarsson-lunqvist exchange-correlation
!              -  : 1 kohn-sham exchange
!     iscfat   -  : 0 atomic problem is n o t solved selfconsistently
!                     during rkkr-cpa-scf iterations
!                 : 1 atomic problem is solved selfconsistently
!                     to start rkkr-cpa-scf
!     nitpot   -  number of iterations for the atomic potential,
!                 (default=100)
!     dpas     -  logarithmic increment
!     test     -  precission for one electron energies
!     den      -  one electron energy [a.u.]
!     nqn      -  principal quantum number
!     nk       -  kapa
!     nel      -  orbital occupation
!
common/bla/den(iorb),dq1(iorb),dfl(iorb),nqn(iorb),nql(iorb), nk(iorb),nmax(iorb),nel(iorb),norb,icore
common/dira/dv(nrad),dr(nrad),dp(nrad),dq(nrad),dpas,z, nstop,nes,tets,np,nuc
character(len=4) titre(iorb)
common/ps2/ titre,bar(10),test,testv
common/atom/itot,iex,iscfat,nitpot,itatom
common/xmesh/stval,delx
common/ee/za(noat,nrad)
common/dd/nt(noat),nz(noat),nkk(noat),nrc(noat),rc(noat), vc(noat)
common/short/iskip
common/ajf/icoul
character(len=4) oplus(4),ominus(3)
!
data oplus/'s1/2','p3/2','d5/2','f7/2'/
data ominus/'p1/2','d3/2','f5/2'/
!
!
dpas = delx
nes=150
testv=1.e-07
test=1.e-10
nuc=0
dval=0.0d00
!
read(3,1000) (bar(i),i=1,10)
read(3,1001) norb,icore,nitoe,itot,iex,iscfat,nitpot,icoul
!
if(nitoe.eq.0) nes=nitoe
if(nitpot.eq.0) nitpot=100
z=nz(natom)
np= nrad
itatom=0
!
if(iskip.eq.0) go to 10
if(icoul.eq.0) write(6,1007) natom
if(icoul.eq.1) write(6,1008) natom
if(icoul.eq.2) write(6,1009) natom
write(6,1002) natom
write(6,1005) norb,icore
!
!     read orbital information
!
10 do 50 i=1,norb
!
read(3,1003) den(i),nqn(i),nk(i),nel(i)
!
nql(i)=iabs(nk(i))
if (nk(i).lt.0) nql(i)=nql(i)-1
dfl(i)=nk(i)*nk(i)
dfl(i)=dsqrt(dfl(i)-dval)
if(nk(i).lt.0) go to 25
!
!     j  = l - 1/2
!
do 20 ll=1,3
if(ll.ne.nk(i)) go to 20
titre(i)=ominus(ll)
go to 40
20 continue
!
!     j = l + 1/2
!
25 do 30 ll=1,4
lp1=-ll
if(lp1.ne.nk(i)) go to 30
titre(i)=oplus(ll)
go to 40
30 continue
40 if(iskip.ne.0) write (6,1004) nqn(i),nk(i),titre(i),nel(i),den(i)
50 continue
!
ielec=0
do 100 i=1,norb
ielec=ielec+nel(i)
nmax(i)=np
l=1
j=nqn(i)-nql(i)
if((j-2*(j/2)).eq.0) l=-l
dq1(i)=l*nk(i)/iabs(nk(i))
100 continue
if(iscfat.eq.0) go to 200
if(ielec.ne.nz(natom)) go to 300
!
200 return
300 write(6,1006) nz(natom),ielec
stop 'input screwed up'
!
1000 format(20a4)
1001 format(8i4)
1002 format('1',' atomic calculation for scatterer',i4//)
1003 format(e15.8,3i4)
1004 format(2i6,5x,a4,i5,e15.8)
1005 format(10x,'number of orbitals:',i4/ 10x,'number of core orbitals:',i4//)
1006 format(10x,'get the input right, dummy!'/ 10x,' z = ',i4,' number of electrons ',i4//)
1007 format(10x,'atom ',i4,' no tail'/)
1008 format(10x,'atom ',i4,' screened coulomb tail'/)
1009 format(10x,'atom ',i4,' unscreened coulomb tail'/)
end
subroutine inth (dp,dq,dv,dr)
!
!     *****************************************************
!     * integration of the dirac equation using a 5 point *
!     * adams method                                      *
!     *****************************************************
!
implicit double precision (a-h,o-z)
common/ps1/dep(10),deq(10),db,dvc,dsal,dk,dm
!     dpas    -    delx, logarithmic increment for radius
!     dm      -    dpas/720
!     dkoef1  -    475/502
!     dkoef2  -    27/502
!
dkoef1 = 475.0d00/502.0d00
dkoef2 = 27.0d00/502.0d00
!
dpr=dp+dm*((251.0d00*dep(1)+2616.0d00*dep(3)+1901.0d00*dep(5)) -(1274.0d00*dep(2)+2774.0d00*dep(4)))
dqr=dq+dm*((251.0d00*deq(1)+2616.0d00*deq(3)+1901.0d00*deq(5)) -(1274.0d00*deq(2)+2774.0d00*deq(4)))
!
do 13 i=2,5
dep(i-1)=dep(i)
13 deq(i-1)=deq(i)
!
dsum=(db-dv/dvc)*dr
dep(5)=-dk*dpr+(dsal*dr+dsum)*dqr
deq(5)=dk*dqr-dsum*dpr
!
dp=dp+dm*((106.0d00*dep(2)+646.0d00*dep(4)+251.0d00*dep(5)) -(19.0d00*dep(1)+264.0d00*dep(3)))
dq=dq+dm*((106.0d00*deq(2)+646.0d00*deq(4)+251.0d00*deq(5)) -(19.0d00*deq(1)+264.0d00*deq(3)))
!
dp=dkoef1*dp+dkoef2*dpr
dq=dkoef1*dq+dkoef2*dqr
dep(5)=-dk*dp+(dsal*dr+dsum)*dq
deq(5)=dk*dq-dsum*dp
!
return
end
subroutine kkrin
!
!     ******************************************************************
!     *                                                                *
!     * read in kkr-type potential input                               *
!     *                                                                *
!     ******************************************************************
!
implicit double precision (a-h,o-z)
!
parameter(noat=2)
parameter(nrad=400)
parameter(irep=7)
!
complex(kind=kind(1.0d0)) sctamp
common/dolly/sctamp(irep),conc
common/samfac/confac
common/dd/nt(noat),nz(noat),nk(noat),nrc(noat),rc(noat), vc(noat)
common/ee/za(noat,nrad)
common/eee/ra(noat,nrad)
common/lat/aa,conc1
common/xmesh/stval,xdel
common/tit/title
common/files/iunit8,iunt14
common/ws/rws,nrws(noat)
common/ws1/rws1,nrws1(noat)
common/eshift/vcc(noat)
common/kitty/avol,ec,ilat
!
dimension title(20),rtemp(3),vtemp(3)
!
write(6,*) ' enter kkrin!'
iunit8=1
!
read(8,10005) title
read(8,*) aa,conc,ilat,iform,iemode,iold
read(8,*) stval,xdel
!
write(6,10005) title
write(6,*) aa,conc,ilat,iform,iemode,iold
write(6,*) stval,xdel
!
if(stval.eq.0.) stval=-8.8d00
if(xdel.eq.0.) xdel=0.05d00
!
conc1=conc
!
call mike(ilat)
!
do 105 n=1,noat
read(8,*) nt(n),nz(n),nk(n),nrc(n),rc(n),vc(n),vcc(n)
write(6,*) nt(n),nz(n),nk(n),nrc(n),rc(n),vc(n),vcc(n)
nnk=nk(n)
nnc=nrc(n)
!
!     generate radius and read in potential
!
if(iform.eq.1) read(8,10015) (za(n,k),k=1,nnc)
if(iform.eq.0) read(8,10016) (za(n,k),k=1,nnc)
if(iform.eq.2) read(8,*) (za(n,k),k=1,nnc)
!
xrc=dlog(rc(n))
x0=xrc-(nnc-1)*xdel
stval=x0
if(iold.gt.0) go to 102
!
if(iemode.eq.0) xdel=(-stval+dlog(rws1))/(nnk-6)
!
102 do 103 k=1,nnk
ra(n,k)=dexp(x0)
za(n,k)=za(n,k)/ra(n,k)
103 x0=x0+xdel
if(iold.ge.2) goto 105
do k=nnc+1,nnk
  do kk=1,3
    rtemp(kk)=ra(n,k-4+kk)
    vtemp(kk)=za(n,k-4+kk)
  end do
  call interp(rtemp,vtemp,3,ra(n,k),za(n,k),dps,.false.)
end do
105 continue
!
vbar=conc*vc(1)+(1-conc)*vc(2)
vc(1)=vbar
vc(2)=vbar
!
do 150 n=1,noat
kmax=nk(n)
do 120 k=1,kmax
if(ra(n,k).gt.rws) go to 130
120 continue
130 nrws(n)=k-1
!
if(iemode.eq.0) go to 147
!
nk(n)=k
do 140 k=1,kmax
if(ra(n,k).gt.rws1) go to 145
140 continue
145 nrws1(n)=k    - 1
go to 150
!
147 nrws1(n)=nrc(n)
rws1=rc(n)
!
150 continue
!
write(6,*) ' kkrin left!'
return
!
10005 format(20a4)
10007 format(f11.6,f9.5,4i4)
10014 format(4i4,3f11.7)
10015 format(4d15.8)
10016 format(4d20.12)
end
subroutine poisat(natom)
!
!     ***************************************
!     *    calculation of atomic potential  *
!     ***************************************
!
implicit double precision (a-h,o-z)
!
parameter(noat=2)
parameter(nrad=400)
parameter(iorb=30)
!
common/atom/itot,iex,iscfat,nitpot,itatom
common/dira/dv(nrad),dr(nrad),dp(nrad),dq(nrad),dpas,z,nstop, nes,tets,np,nuc
character(len=4) titre(iorb)
common/ps2/titre,bar(10),test,testv
common/oo/d(nrad),vold(nrad)
common/ay/rhotot(nrad,noat),char(nrad,noat),rhoc(nrad,noat), rhoold(nrad,noat)
common/eee/ra(noat,nrad)
common/ee/za(noat,nrad)
common/dd/nt(noat),nz(noat),nk(noat),nrc(noat),rc(noat),vc(noat)
common/short/iskip
dimension s1(nrad),s2(nrad)
!
!     set functions for gunnarsson-lundquvist exchange-correlation
!     phys.rev.b13, 4274 (1976)
!
beta(rs)=1.0d00 + 0.0545d00*rs *dlog(1.0d00 + 11.4d00/rs)
!
!
pi=datan(1.0d00)*4.0d00
pi4=4.0d00*pi
third=1.0d00/3.0d00
twoth=2.0d00*third
!
xsl= -6.0d00*( 3.0d00/(8.0d00*pi) )**third
!
!     coulomb potential with poisson equation
!
do 4 i=1,np
vold(i)=dv(i)
s1(i)=0.0d00
s2(i)=0.0d00
4 continue
!
do 3 i=3,np
if(rhotot(i,natom).eq.0.0) go to 5
3 continue
5 np1=i-1
!
do 16 i=1,np1
16 s1(i)=rhotot(i,natom)/dr(i)
!
mft=np1-1
do 6 i=2,mft
l=mft-i+1
s2(l)=s2(l+1)+(s1(l)+s1(l+1))*(dr(l+1)-dr(l))
6 continue
!
9 s3=rhotot(1,natom)*dr(1)
za(natom,1)=s2(1)+(s3-2.0d00*z)/dr(1)
!
do 10 i=2,np1
s3=s3+(rhotot(i,natom)+rhotot(i-1,natom))*(dr(i)-dr(i-1))
za(natom,i)=s2(i)+(s3-2.0d00*z)/dr(i)
10 continue
!
np11=np1+1
do 15 i=np11,np
15 za(natom,i)=(s3-2.0d00*z)/dr(i)
!
!     exchange-correlation potential
!
do 40 i=2,np1
rhos=rhotot(i,natom)/(dr(i)*dr(i)*pi4)
rhox=rhos**third
rs=(3.0d00/(pi4*rhos))**third
vexks=twoth*xsl*rhox
vex= vexks*beta(rs)
if(iex.ne.0) vex=vexks
za(natom,i)= za(natom,i) + vex
40 continue
!
do 42 i=1,np
dv(i)=za(natom,i)/2.0d00
dl0=-1.0d00/dr(i)
if(dv(i).gt.dl0) dv(i)=dl0
42 continue
!
!     check potential
!
nstop=1
itatom=itatom+1
if(itatom.gt.nitpot) go to 60
!
del0=dabs( (dv(1)-vold(1))/dv(1) )
do 45 i=2,np
del1= dabs( (dv(i)-vold(i))/dv(i) )
if(del1.le.del0) go to 45
del0=del1
45 continue
!
alpha=0.75
!
if(iskip.ne.0) write(6,1) itatom,del0
1 format(10x,'iteration ',i4,' delta V-max ',e15.8)
!
if(del0.gt.testv) nstop=0
do 50 i=1,np
dv(i)=alpha*vold(i)+(1.-alpha)*dv(i)
50 continue
if(nstop.eq.0) go to 60
write(6,1) itatom,del0
60 return
!
end
subroutine resld (nqn,nql,nk,imax,de,dfl,dq1,jc,natom)
!
!     *************************
!     * dirac equation [a.u.] *
!     *************************
!
implicit double precision (a-h,o-z)
parameter(noat=2)
parameter(nrad=400)
parameter(iorb=30)
common/dira/dv(nrad),dr(nrad),dp(nrad),dq(nrad),dpas,z, nstop,nes,test,np,nuc
common/ps1/dep(10),deq(10),db,dvc,dsal,dk,dm
common/trois/ dpno(4,iorb),dqno(4,iorb)
common/ee/za(noat,nrad)
common/eee/ra(noat,nrad)
common/dd/nt(noat),nz(noat),nnk(noat),nrc(noat),rc(noat), vc(noat)
common/atom/itot,iex,iscfat,nitpot,itatom
common/short/iskip
!
!
dkoef=1.0d00/720.0d00
!
nstop=0
dvc=137.0373
dsal=dvc+dvc
!
epriv=de
imm=0
ies=0
dk=nk
lll=(nql*(nql+1))/2
nd=0
nodes=nqn-nql
if (lll.ne.0) go to 11
!
elim=-z*z/(1.5d00*nqn*nqn)
!
go to 19
11 elim=dv(1)+lll/(dr(1)*dr(1))
!
do 15 i=2,np
val=dv(i)+lll/(dr(i)*dr(i))
if (val.le.elim) elim=val
15 continue
!
if(elim) 19,17,17
!
17 nstop=17
write(6,1000) nstop
1000 format(5x,'nstop = ',i4,'  2*v+l*(l+1)/r**2 is positive'/)
stop 'in resld'
!
19 if(iskip.ge.2) write(6,'('' de='',d20.10,''elim='',d20.10)') de,elim
if(de.le.elim) de=elim*0.5d00
21 if (imm.eq.1) go to 35
!
do 25 i=7,np,2
imat=np+1-i
if ((dv(imat)+lll/(dr(imat)*dr(imat))-de).le.0.) go to 26
25 continue
26 if (imat.gt.5) go to 35
!
de=de*0.5d00
if(de.lt.-test.and.nd.le.nodes) go to 21
28 nstop=28
write(6,1001) nstop
1001 format(5x,'nstop = ',i4,' 2*v+l*(l+1)/r**2-2*e is positive'/)
return
!
!     get start values for outward integration
!
35 if(iskip.ge.2) write(6,'('' de='',d20.10)') de
db=de/dvc
call inouh (dp,dq,dr,dq1,dfl,dv(1),z,test,nuc,nstop,jc)
if (nstop) 36,47,36
36 nstop=36
write(6,1002) nstop
1002 format(5x,'nstop = ',i4, ' dexpansion at the origin does not converge'/)
return
!
!     calculate number of nodes for the large component
!
47 nd=1
!
do 51 i=1,5
dval=dr(i)**dfl
if (i.eq.1) go to 50
if (dp(i-1).eq.0.0d00) go to 50
if ((dp(i)/dp(i-1)).gt.0.0d00) go to 50
nd=nd+1
50 continue
!
dp(i)=dp(i)*dval
dq(i)=dq(i)*dval
dep(i)=dep(i)*dval
51 deq(i)=deq(i)*dval
k=-1+2*(nodes-2*(nodes/2))
if ((dp(1)*k).gt.0.) go to 54
53 nstop=53
write(6,1003) nstop
1003 format(5x,'nstop ',i4,' dexpansion error at the origin'/)
return
!
54 if ((k*nk*dq(1)).lt.0.) go to 53
dm=dpas*dkoef
!
!     do now outward integration
!
do 195 i=6,imat
dp(i)=dp(i-1)
dq(i)=dq(i-1)
!
call inth (dp(i),dq(i),dv(i),dr(i))
!
if (dp(i-1).eq.0.0d00) go to 195
if ((dp(i)/dp(i-1)).gt.0.0d00) go to 195
nd=nd+1
if(nd.gt.nodes) go to 209
195 continue
!
if (nd.eq.nodes) go to 240
de=0.8*de
if(de.lt.-test) go to 21
206 nstop=206
write(6,1004) nstop
1004 format(5x,'nstop = ',i4,' number of nodes is too small'/)
return
!
209 de=1.2*de
if(de.gt.elim) go to 21
210 nstop=210
write(6,1005) nstop
1005 format(5x,'nstop = ',i4,' number of nodes is too large'/)
return
!
!     start values for inward integration, use descleaux's
!     magic boundary: 300
!
240 dqm=dq(imat)
dpm=dp(imat)
if (imm.eq.1) go to 258
!
do 255 i=1,np,2
imax=np+1-i
if (((dv(imax)-de)*dr(imax)*dr(imax)).le.300.) go to 258
255 continue
!
258 dd=dsqrt(-de*(2.0d00+db/dvc))
!
dpq=-dd/(dsal+db)
dm=-dm
do 277 i=1,5
j=imax+1-i
dp(j)=dexp(-dd*dr(j))
dep(i)=-dd*dp(j)*dr(j)
dq(j)=dpq*dp(j)
277 deq(i)=dpq*dep(i)
m=imax-5
!
!     do now inward integration
!
do 301 i=imat,m
j=m+imat-i
dp(j)=dp(j+1)
dq(j)=dq(j+1)
301 call inth (dp(j),dq(j),dv(j),dr(j))
!
!     check left and right large components
!
dval=dpm/dp(imat)
if (dval.gt.0.) go to 313
nstop=312
write(6,1006) nstop
1006 format(5x,'nstop = ',i4,' sign error for the large component'/)
return
!
313 do 315 i=imat,imax
dp(i)=dp(i)*dval
315 dq(i)=dq(i)*dval
!
!     calculate the norm
!
dsum=0.0d00
if(dp(1).eq.0.0) go to 332
dsum=3.0d00*dr(1)*(dp(1)**2+dq(1)**2)/(dpas*(dfl+dfl+1.))
!
332 do 333 i=3,imax,2
333 dsum=dsum+dr(i)*(dp(i)**2+dq(i)**2)+4.*dr(i-1)*(dp(i-1)**2+dq(i-1)**2) &
     +dr(i-2)*(dp(i-2)**2+dq(i-2)**2)
dsum=dpas*(dsum+dr(imat)*(dqm*dqm-dq(imat)*dq(imat)))/3.0d00
!
!     modify one-electron energy
!
dbe=dp(imat)*(dqm-dq(imat))*dvc/dsum
imm=0
val=dabs(dbe/de)
if (val.le.test) go to 365
340 dval=de+dbe
!
if(dval.lt.0.) go to 360
dbe=dbe*0.5d00
val=val*0.5d00
if (val.gt.test) go to 340
345 nstop=345
write(6,1007) nstop
1007 format(5x,'nstop = ',i4,' energy converged to zero'/)
return
!
360 de=dval
if(dabs(de-epriv).lt.test) go to 365
epriv=de
if(iskip.eq.2) write(6,1009) jc,ies,test,epriv,de
1009 format(' orbital = ',i3,'iteration ',i3,' test',d13.5, 3x,'e0 = ',e15.8,3x,'e1 = ',e15.8)
if (val.le.0.1) imm=1
ies=ies+1
if(ies.le.nes) go to 21
362 nstop=362
write(6,1008) nstop
1008 format(5x,'nstop = ',i4,'number of iterations is too large'/)
write(6,*) ies,nes
stop
!      return
!
!     renormalize wavefunction
!
365 dsum=dsqrt(dsum)
dq1=dq1/dsum
!
do 367 i=1,imax
dp(i)=dp(i)/dsum
367 dq(i)=dq(i)/dsum
!
do 368 i=1,4
dpno(i,jc)=dpno(i,jc)/dsum
368 dqno(i,jc)=dqno(i,jc)/dsum
!
if(imax.eq.np) go to 398
j=imax+1
!
do 371 i=j,np
dp(i)=0.0d00
371 dq(i)=0.0d00
!
398 nstop=0
399 return
end
subroutine totec(natom)
implicit double precision (a-h,o-z)
!
parameter(noat=2)
parameter(iorb=30)
parameter(nrad=400)
!
!     ***********************************************
!     *  total energy for free atoms                *
!     *        in  [ryd]   !!!                      *
!     ***********************************************
!
common/oo/xx(nrad),yy(nrad)
common/ee/za(noat,nrad)
common/bla/den(iorb),dq1(iorb),dfl(iorb),nqn(iorb),nql(iorb), nk(iorb),nmax(iorb),nel(iorb),norb,icore
common/eee/ra(noat,nrad)
common/tit/title(20)
character(len=4) titre(iorb)
common/ps2/titre,bar(10),test,testv
common/dd/nt(noat),nz(noat),nkk(noat),nrc(noat),rc(noat), vc(noat)
common/ay/rhotot(nrad,noat),char(nrad,noat),rhoc(nrad,noat), rhoold(nrad,noat)
common/etot/tcore(noat)
common/atom/itot,iex,iscfat,nitpot,itatom
common/short/iskip
common/ws/rws,nrws(noat)
common/ws1/rws1,nrws1(noat)
common/kiva/iturn,itcore,jturn,itval,iemode
common/sumec/icone
common/eshift/vcc(noat)
common/ewald/vew(noat)
!
common/dira/dv(nrad),dr(nrad),dp(nrad),dq(nrad),dpas,z,nstop, nes,tets,np,nuc
!
!
!     set functions for local density functional:
!     gunnarson-lundqvist, phys.rev.b13, 4274 (1976)
!
beta(rs) = 1.0d00 + 0.0545d00*rs*dlog(1.0d00 + 11.4d00/rs)
eps(rs) = - 0.0666d00*( (1.0d00 + (rs/11.4d00)**3) &
        *dlog(1.0d00 + 11.4d00*rs) + 0.5d00*rs/11.4d00 &
        - (rs/11.4d00)**2 - 1.0d00/3.0d00)
!
pi=datan(1.0d00)*4.0d00
pi4=4.0d00*pi
third=1.0d00/3.0d00
xks=-4.0d00*( 3.0d00/(8.0d00*pi) )**third
!
!     ****************************************************
!     *      atomic reference total energy               *
!     ****************************************************
!
write(6,1) natom
if(iex.ne.0) write(6,2)
if(iex.eq.0) write(6,3)
!
do 20 i=3,np
if(rhotot(i,natom).eq.0.) go to 25
20 continue
25 inf1=i-1
rinf1=dr(inf)
inf=np
rinf=dr(inf)
!
eone=0.0d00
do 40 i=1,norb
40 eone = eone+nel(i)*den(i)
eone = eone*2.0d00
!
ecore=0.0d00
do 45 i=1,icore
45 ecore = ecore+nel(i)*den(i)
ecore = 2.0d00*ecore
!
do 50 i=1,np
dq(i) = dv(i)*rhoc(i,natom)
50 dp(i) = dv(i)*rhotot(i,natom)
!
ucore = 2.0d00*rsimp(dq,dr,rinf,inf)
u1 = 2.0d00*rsimp(dp,dr,rinf,inf)
t = eone - u1
tcore(natom) = ecore - ucore
!

do 52 i=2,np
52 dp(i) = rhotot(i,natom)/dr(i)
!
u2 = -2.0d00*nz(natom)*rsimp(dp,dr,rinf,inf)
!
!     exchange-correlation terms
!
iprint=0
!
do 60 i=2,inf
rho=rhotot(i,natom)/(pi4*dr(i)*dr(i))
rhox=rho**third
rs = (3.0d00/(pi4*rho))**third
!     if(dr(i).gt.rc(natom)) go to 53
if(rs.lt.9.0) go to 51
if(iprint.eq.0) write(6,7) dr(i),rs
7 format(10x,'cut-off at =',f10.5,' rs = ',e13.5//)
iprint=1
go to 53
!
51 if(iex.eq.0) go to 55
!
!     kohn-sham exchange
!
53 vxc=xks*rhox
epsxc=0.75d00*vxc
go to 57
!
!     gunnarsson-lundquvist exchange-correlation
!
55 vxc=xks*rhox*beta(rs)
epsxc=0.75d00*xks*rhox + eps(rs)
!
57 dp(i)=vxc*rhotot(i,natom)
dq(i)=epsxc*rhotot(i,natom)
60 continue
!
!
envxc=rsimp(dp,dr,rinf1,inf1)
enexc=rsimp(dq,dr,rinf1,inf1)
!
!
u = (u1 + u2 - envxc)/2.0d00
!
eatom = t + u + enexc
!
write(6,4) eatom,t,tcore(natom),u,enexc,envxc
!
if(iskip.eq.0) go to 200
write(6,5)
do 80 i=1,norb
80 write(6,6) nqn(i),titre(i),den(i)
200 return
!
1 format(10x///10x,'separated atom total energy for scatterer [ryd]',i4/)
2 format(10x,'kohn-sham exchange'//)
3 format(10x,'hedin-lundqvist exchange-correlation'/)
4 format(15x,'<E>       ',e20.10/ 15x,'<t>       ',e20.10/ 15x,'<t-core>  ',e20.10/ 15x,'<u>       ',e20.10/ 15x,'<E-xc>    ',e20.10/ 15x,'<Vxc>     ',e20.10//)
5 format(10x,'one electron energies '///)
6 format(15x,i2,a4,e20.8)
end
function rsimp(f,r,rn,irn)
implicit double precision (a-h,o-z)
parameter(nrad=400)
!
!     **************************************
!     *   radial integration via simpson   *
!     **************************************
!
common/xmesh/stval,xdel
!
!     deltax=0.05 for r in logar. scale
!
dimension f(nrad),r(nrad)
!
dx=xdel
!
isw=0
rsimp=0.0d00
if(irn.le.2) return
ieven=(irn/2)*2
if(ieven.eq.irn) isw=1
np=irn-isw
s=f(1)*r(1)+f(np)*r(np)
nl=np-1
do 5 i=2,nl,2
5 s=s+4.0d00*f(i)*r(i)
nl=nl-1
if(nl.lt.3) goto 15
do 10 i=3,nl,2
10 s=s+2.0d00*f(i)*r(i)
15 s=s*dx/3.0d00
if(isw.eq.1) goto 30
rsimp=s
return
30 rsimp=s+(f(irn)*r(irn)+f(irn-1)*r(irn-1))*0.5d00*dx
return
end
function rsimp3(f,r,rn,jrn)
implicit double precision (a-h,o-z)
parameter(nrad=400)
!
!     **************************************
!     *   radial integration via simpson   *
!     *   with interpolation               *
!     **************************************
!
common/xmesh/stval,xdel
dimension rad(7),x1(7)
!
!     deltax for r in logar. scale
!
dimension f(nrad),r(nrad)
!
dx=xdel
!
do 50 iturn=1,7
irn= jrn+iturn-6
x1(iturn)=r(irn)
!
isw=0
rsimp3=0.0d00
if(irn.le.2) return
if(irn/2*2.eq.irn) isw=1
np=irn-isw
s=f(1)*r(1)+f(np)*r(np)
nl=np-1
do 5 i=2,nl,2
5 s=s+4.0d00*f(i)*r(i)
nl=nl-1
if(nl.lt.3) go to 15
do 10 i=3,nl,2
10 s=s+2.0d00*f(i)*r(i)
15 s=s*dx/3.0d00
if(isw.eq.1) go to 17
rad(iturn)=s
go to 50
17 rad(iturn)=s+(f(irn)*r(irn)+f(irn-1)*r(irn-1))*0.5d00*dx
50 continue
!
call interp(x1,rad,7,rn,val,val1,.false.)
!
rsimp3=val
return
end
subroutine fitrad(np)
!
!     ******************************************************************
!     *                                                                *
!     * fits apw. radius to logarithmic scale                          *
!     *                                                                *
!     ******************************************************************
!
implicit double precision (a-h,o-z)
!
parameter(noat=2)
parameter(nrad=400)
!
common/dd/nt(noat),nz(noat),nk(noat),nrc(noat),rc(noat), vc(noat)
common/ee/za(noat,nrad)
common/eee/ra(noat,nrad)
common/oo/p(nrad),r(nrad)
common/xmesh/stval,xdel
common/ws/rws,nrws(noat)
!
delx=xdel
!
do 250 n=1,noat
kmax=nk(n)
kmax1=kmax+1
kmax3=kmax1-7
!
r(1)=0.
p(1)=-2.0d00*nz(n)
!
do 50 l=1,kmax
p(l+1)=za(n,l)*ra(n,l)
50 r(l+1)=ra(n,l)
!
i=0
!
x=stval-delx
60 x=x+delx
i=i+1
t=dexp(x)
if(i.gt.np) go to 250
!
do 70 k=1,kmax1
if(r(k).gt.t) go to 80
70 continue
!      go to 150
go to 105
80 if(k-4) 90,90,100
90 kk=1
go to 110
100 if(k.ge.kmax3) go to 105
kk=k-3
go to 110
105 kk=kmax3
!
110 call interp(r(kk),p(kk),7,t,za(n,i),dps,.false.)
!
!     if(t.gt.rws) za(n,i)=0.0d00
za(n,i)= za(n,i)/t
go to 60
250 continue
!
500 return
end
subroutine mike(ilat)
implicit double precision (a-h,o-z)
parameter(noat=2)
common/ws/rws,nrws(noat)
common/ws1/rws1,nrws1(noat)
common/kitty/avol,ec,lattyp
common/lat/a0,conc
common/samfac/confac
!
!     ec is the ewald constant as listed in:
!         j.f.janak, phys.rev.b9, 3985 (1974)
!     avol volume of unit cell
!
third=1.0d00/3.0d00
pi=datan(1.0d00)*4.0d00
tofp=3.0d00/(4.0d00*pi)
!
lattyp=ilat
if(lattyp.eq.1) go to 10
if(lattyp.eq.2) go to 20
!
!     lattyp=0, simple cubic
!
avol=a0**3.0d00
ec=3.1166857d00
rws1=a0/2.0d00
write(6,1)
go to 30
!
!     lattyp=1, fcc
!
10 avol=(a0**3.0d00)/4.0d00
ec=4.8320664d00
rws1=a0/dsqrt(8.0d00)
write(6,2)
go to 30
!
!     lattyp=2, bcc
!
20 avol=(a0**3.0d00)/4.0d00
ec=4.085521d00
rws1=a0*dsqrt(3.0d00/16.0d00)
write(6,3)
!
!     set wigner-seitz-radius and conversion factor
!     for dimensionless units [d.u.]
!
30 rws=(tofp*avol)**third
confac=(2.0d00*pi/a0)**2.0d00
!
return
1 format(10x,'simple cubic lattice'/)
2 format(10x,'fcc lattice'/)
3 format(10x,'bcc lattice'/)
end
subroutine interp(r,p,n,rs,ps,dps,deriv)
!
!     ****************************
!     *                          *
!     * interpolate via lagrange *
!     *                          *
!     ****************************
!
implicit double precision (a-h,o-z)
logical deriv,nodriv
dimension r(n),p(n)
nodriv=.not.deriv
ps=0.d00
dps=0.d00
do 1 j=1,n
term=1.d00
denom=1.d00
dterm=0.d00
do 2 i=1,n
if(i.eq.j) go to 2
denom=denom*(r(j)-r(i))
term=term*(rs-r(i))
if(nodriv) go to 2
dterm1=1.d00
do 3 k=1,n
if(k.eq.j.or.k.eq.i) go to 3
dterm1=dterm1*(rs-r(k))
3 continue
dterm=dterm+dterm1
2 continue
if(nodriv) go to 1
dps=dps+dterm*p(j)/denom
1 ps=ps+term *p(j)/denom
return
end
