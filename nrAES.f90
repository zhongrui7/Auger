!*==nraes.f   processed by SPAG 8.04RB 10:05 10 Dec 2024
subroutine NRAES(TSST,MSST,SSST,MEZZ,MEZJ,GCOR,FCOR,ECOR,SZCOR, &
     &KAPCOR,MM05COR,NKPCOR,IKMCOR,IZERO,ITXRAY,BCOR, &
     &BCORS,NCSTMAX)
!   ********************************************************************
!   *                                                                  *
!   *       calculation of  spin-resolved  NR-CVV-AES - spectra        *
!   *                                                                  *
!   *                                                                  *
!   * NOTE: NL, NLT, VT and BT  in  MODULES  temporarily overwritten   *
!   *                                                                  *
!   ********************************************************************
!
use MOD_FILES,only:IPRINT
use MOD_ENERGY,only:ETAB,NEMAX,EMAX,EFERMI
use MOD_RMESH,only:R,NRMAX,JRWS,R2DRDI
use MOD_CALCMODE,only:IREL
use MOD_SITES,only:NQ
use MOD_ANGMOM,only:TXT_L,NMEMAX,NKMMAX,NLMAX,NL,NSPIN
use MOD_FILES,only:DATSET,INFO,system,LDATSET,IFILCBWF, &
     &IFILBUILDBOT,WRBUILDBOT,RECLNGWF
use MOD_TYPES,only:NTMAX,LCXRAY,NCXRAY,BT,VT,IMT,NT,TXT_T,NLT
use MOD_CONSTANTS,only:RY_EV,PI
implicit none
!
! PARAMETER definitions rewritten by SPAG
!
character(len=40) ROUTINE
parameter (ROUTINE='NRAES')
integer NEMEMAX
parameter (NEMEMAX=20)
double precision TWOPIOVHBAR,FOURPIE,FOURPIESQ
parameter (TWOPIOVHBAR=2D0*PI,FOURPIE=4D0*PI**2*2D0, &
     &FOURPIESQ=FOURPIE**2)
!
! Dummy argument declarations rewritten by SPAG
!
integer ITXRAY,NCSTMAX
double precision BCOR(NTMAX),BCORS(NTMAX),ECOR(NCSTMAX), &
     &FCOR(NRMAX,2,NCSTMAX),GCOR(NRMAX,2,NCSTMAX),SZCOR(NCSTMAX)
integer IKMCOR(NCSTMAX,2),IZERO(NCSTMAX),KAPCOR(NCSTMAX), &
     &MM05COR(NCSTMAX),NKPCOR(NCSTMAX)
complex(kind=8) MEZJ(NKMMAX,NKMMAX,NTMAX,NMEMAX), &
     &MEZZ(NKMMAX,NKMMAX,NTMAX,NMEMAX), &
     &MSST(NKMMAX,NKMMAX,NTMAX),SSST(NKMMAX,NKMMAX,NTMAX), &
     &TSST(NKMMAX,NKMMAX,NTMAX)
!
! Local variable declarations rewritten by SPAG
!
double precision AESINT,BS(:,:),BT0(:,:),DE,DEBOT1,DECIAES(:,:,:,:,:),DEF1, &
     &DEL,DEME,DOS(:,:,:,:),E1,E3,E4,EBOT,EFIN,EONSET,HEADER, &
     &IAES(:,:,:),MD(:,:,:,:,:,:,:),MDXME,ME(:,:,:,:,:,:,:),P3, &
     &Q4,REME,RINT(:),RNORM,RPW(:,:),RSUM,SDD(:,:,:,:,:,:), &
     &SDE(:,:,:,:,:,:),SEE(:,:,:,:,:,:),SG(:),SIGNIS,SL(:), &
     &TDD(:,:,:,:),TDE(:,:,:,:),TEE(:,:,:,:),TG(:),TL(:),VGL, &
     &VS(:,:),VT0(:,:),W1W3R2,W1W4R2,WA,WB,WC,WD,WE,WF,WF1(:), &
     &WF2(:),WF3(:),WF4(:),WGTE3,WLS(:,:,:,:),XNORM(2)
logical CALCLS,FND,OUTGNU
complex(kind=8) CDUM1,CINT(:),CNORM,CTGDEL,EDOS,EME(NEMEMAX),ERYD,P, &
     &WRCA(:,:,:)
character(len=2) CL
character(len=80) FILNAM,FILNAMDEC,SPEC
integer I,IA_ERR,ICST,IE,IE2,IE3,IE4,IEME,IEME30,IEME40,IFIL, &
     &IFIL34WF,IFILLEED,IL,IL2,IL3,IL4,ILA,ILAM,ILAMP,ILB,ILM, &
     &ILP,im,IQP,IR,IREC,IRELIN,IRTOP,is,IS1,IS13,IS14,IS2,IS23, &
     &IS24,IS3,ISA,ISB,ISP,IT,ITP,JCST,JS,K,KGT,L1,L2,L3,L4,LAM, &
     &LAMP,LFN,LP,N,NCST,NE,NEBOT,NEINT,NEME,NL0,NLLEED,NLP, &
     &NLT0(:),NLTLEED(:),NSOLP,NTXRSGRP
integer INDIL
character(len=6) INT_TO_STR6
character(len=1) SHELL(5),TXTS(2)
character(len=3) STR3,SUBSH(0:4),SUBSHP(0:4)
logical TRIANGLE
double precision WIG_3J,WIG_6J_RACAH
external CORE,CRADINT,INPUT_FIND_SECTION,NRSSITE,RINIT,RRADINT, &
     &RRADINT_R,RVECCOP,SECTION_FIND_KEYWORD, &
     &SECTION_GET_CORE_LEVEL_INFO,SECTION_SET_INTEGER, &
     &STOP_MESSAGE,STOP_REGULAR,WRHEAD
!
! End of declarations rewritten by SPAG
!
allocatable IAES,CINT,WRCA,RINT,MD,ME,SG,TG,SL,TL,WF1,WF2,WF3
allocatable WF4,SDD,SDE,DECIAES,SEE,TDD,TDE,TEE,DOS,WLS
allocatable RPW,BS,VS,VT0,BT0
allocatable NLTLEED,NLT0
!
data SHELL/'K','L','M','N','O'/
data SUBSH/'1  ','2,3','4,5','6,7','8,9'/
data SUBSHP/'1  ','23 ','45 ','67 ','89 '/
data TXTS/'U','D'/
!
TRIANGLE(L1,L2,L3) = (L1.GE.abs(L3-L2)) .AND. (L1.LE.(L3+L2)) &
     &.AND. (mod((L1+L2+L3),2).EQ.0)
!
INDIL(IL3,IL4) = IL3 + NLMAX*(IL4-1)
!
allocate (BT0(NRMAX,NTMAX),BS(NRMAX,NTMAX))
allocate (VT0(NRMAX,NTMAX),VS(NRMAX,NTMAX))
allocate (IAES(2*NEMAX-1,0:NLMAX,0:2),CINT(NRMAX))
allocate (WRCA(NRMAX,2,2),RINT(NRMAX))
allocate (MD(NLMAX,NLMAX**2,2*NLMAX,2,2,NEMEMAX,NEMEMAX))
allocate (ME(NLMAX,NLMAX**2,2*NLMAX,2,2,NEMEMAX,NEMEMAX))
!
allocate (SG(NRMAX),TG(NRMAX),SL(NRMAX),TL(NRMAX))
allocate (WF1(NRMAX),WF2(NRMAX),WF3(NRMAX),WF4(NRMAX))
allocate (SDD(NLMAX,NLMAX,2,2,NEMEMAX,NEMEMAX))
allocate (SDE(NLMAX,NLMAX,2,2,NEMEMAX,NEMEMAX))
allocate (DECIAES(2*NEMAX-1,NLMAX,NLMAX,2,2))
allocate (SEE(NLMAX,NLMAX,2,2,NEMEMAX,NEMEMAX))
allocate (TDD(NLMAX,NLMAX,2,2),TDE(NLMAX,NLMAX,2,2))
allocate (TEE(NLMAX,NLMAX,2,2),DOS(NEMAX,NLMAX,2,NTMAX))
allocate (WLS(NLMAX,NLMAX,2,2))
allocate (NLT0(NTMAX),NLTLEED(NTMAX))
allocate (RPW(NRMAX,2*NLMAX),stat=IA_ERR)
if ( IA_ERR.NE.0 ) call STOP_MESSAGE(ROUTINE,'ALLOC: NLTLEED')
!
NEME = min(NEMEMAX,20)
!
IFILLEED = 85
open (unit=IFILLEED,status='SCRATCH',form='UNFORMATTED', &
     &access='DIRECT',recl=RECLNGWF)
IFIL34WF = 86
open (unit=IFIL34WF,status='SCRATCH',form='UNFORMATTED', &
     &access='DIRECT',recl=RECLNGWF)
open (unit=IFILCBWF,status='SCRATCH',form='UNFORMATTED', &
     &access='DIRECT',recl=RECLNGWF)
!
! ======================================================================
write (6,99001)
!
call INPUT_FIND_SECTION('TASK',1)
!
call SECTION_SET_INTEGER('IT',ITXRAY,1,0)
IT = ITXRAY
!
call SECTION_GET_CORE_LEVEL_INFO(CL,NCXRAY(IT),LCXRAY(IT))
!
im = IMT(IT)
IRTOP = JRWS(im)
!
do IR = 1,NRMAX
RPW(IR,1) = R(IR,im)
do IL = 2,2*NLMAX
RPW(IR,IL) = RPW(IR,IL-1)*R(IR,im)
end do
end do
!
if ( LDATSET.NE.0 ) then
FILNAM = trim(DATSET)//'.'//trim(TXT_T(IT))//'.'
else
FILNAM = trim(TXT_T(IT))//'.'
end if
!
FILNAM = trim(FILNAM)//SHELL(NCXRAY(IT))
SPEC = '  '//SHELL(NCXRAY(IT))
!
if ( NCXRAY(IT).NE.1 ) then
SPEC = trim(SPEC)//SUBSH(LCXRAY(IT))
FILNAM = trim(FILNAM)//SUBSHP(LCXRAY(IT))
end if
LFN = len_trim(FILNAM)
!
FILNAM = trim(FILNAM)//'.aes'
SPEC = trim(SPEC)//' - NR-AES spectrum of '//TXT_T(IT)//' in  '// &
     &trim(system)
!
open (unit=7,file=trim(FILNAM))
write (6,'(10X,A,A,/)') 'SPEC-FILE :  ',FILNAM
!
write (6,'(A)') SPEC
write (6,99008) IT,NCXRAY(IT),LCXRAY(IT)
!
!-----------------------------------------------------------------------
!
CALCLS = .FALSE.
call SECTION_FIND_KEYWORD('CALCLS',FND)
if ( FND ) CALCLS = .TRUE.
!
OUTGNU = .FALSE.
call SECTION_FIND_KEYWORD('OUTGNU',FND)
if ( FND ) OUTGNU = .TRUE.
!
write (6,*)
write (6,'(10X,A)') '********************************************'
write (6,'(10x,a,L2)') 'GNUPLOT files output                 = ', &
     &OUTGNU
write (6,'(10X,A,L2)') '(l,s) - resolved spectra calculation = ', &
     &CALCLS
write (6,'(10X,A)') '********************************************'
write (6,*)
!
rewind 10
do I = 1,6
read (10,99003)
end do
read (10,99004) NE
!
call WRHEAD(7,FILNAM,'NRAES      ',NE)
!
if ( IREL.GT.1 ) call STOP_MESSAGE(ROUTINE,'IREL.GT.1')
!
NTXRSGRP = 1
write (7,99016) 'NTXRSGRP  ',NTXRSGRP
write (7,99018) 'SPECTRUM  ',trim(SPEC)
write (7,99016) 'IT        ',IT
write (7,99016) 'NCXRAY    ',NCXRAY(IT)
write (7,99016) 'LCXRAY    ',LCXRAY(IT)
!
! ======================================================================
!                                                               read DOS
!
rewind 10
write (6,'(/,5X,A)') 'reading spin-polarized DOS from file 10'
!
read (10,99003)
read (10,99003) HEADER
read (10,99003) system
read (10,99004) NQ
read (10,99004) NT
read (10,99004)
read (10,99004) NE
read (10,99004) IRELIN
read (10,99005) EFIN
read (10,99003) INFO
read (10,99003)
!
write (6,99002) HEADER,system,NQ,NT,NSPIN,NE,IRELIN,EFIN,INFO
!
! ----------------------------------------------------------------------
read (10,99003)
do IQP = 1,NQ
read (10,99003)
end do
! ----------------------------------------------------------------------
read (10,99003)
do ITP = 1,NT
read (10,99003)
end do
!
read (10,99003)
!
do IE = 1,NE
!
read (10,99006) EDOS, &
     &(((DOS(IE,IL,is,ITP),IL=1,NL),is=1,2),ITP=1,NT)
ETAB(IE,1) = EDOS
end do
!
DE = dreal(ETAB(2,1)-ETAB(1,1))
!
write (6,99007) NE,dreal(ETAB(1,1)),dreal(ETAB(1,1))*RY_EV, &
     &dreal(ETAB(NE,1)),dreal(ETAB(NE,1))*RY_EV,DE, &
     &DE*RY_EV
!
!
EBOT = dreal(ETAB(1,1))
EMAX = EFERMI
DEME = (EMAX-EBOT)/dble(NEME-1)
!
! ======================================================================
!                                                     prepare core state
NCST = 4*LCXRAY(IT) + 2
!
if ( NCST.GT.NCSTMAX ) &
     &call STOP_MESSAGE(ROUTINE,'LCXRAY='//INT_TO_STR6(LCXRAY(IT)) &
     &//'   too large for NCSTMAX='//INT_TO_STR6(NCSTMAX))
!
call CORE(IPRINT,GCOR,FCOR,ECOR,SZCOR,KAPCOR,MM05COR,NKPCOR, &
     &IKMCOR,IZERO,ITXRAY,BCOR,BCORS,NCSTMAX)
!
do IFIL = 6,7
write (IFIL,99009) NCST,(NKPCOR(ICST),ICST=1,NCST)
write (IFIL,99010)
end do
!
E1 = -1D+10
do JCST = 1,NCST
if ( ECOR(JCST).GT.E1 ) then
E1 = ECOR(JCST)
ICST = JCST
end if
end do
!
DEF1 = EFERMI - E1
!
DEBOT1 = EBOT - E1
!
VGL = 0D0
do K = 1,NKPCOR(ICST)
do N = 1,JRWS(im)
RINT(N) = R2DRDI(N,im)*(GCOR(N,K,ICST)**2+FCOR(N,K,ICST)**2)
end do
call RRADINT(im,RINT,XNORM(K))
if ( XNORM(K).GT.VGL ) KGT = K
end do
!
do IR = 1,IRTOP
RINT(IR) = R2DRDI(IR,im)*GCOR(IR,KGT,ICST)**2
end do
!
call RRADINT(im,RINT,RSUM)
!
RNORM = 1D0/sqrt(RSUM)
!
do IR = 1,IRTOP
WF1(IR) = GCOR(IR,KGT,ICST)*RNORM
end do
!
do IFIL = 6,7
write (IFIL,99011) ICST,NCXRAY(IT),LCXRAY(IT),KAPCOR(ICST), &
     &(2*MM05COR(ICST)+1),IKMCOR(ICST,1),XNORM(1), &
     &ECOR(ICST),ECOR(ICST)*RY_EV,SZCOR(ICST), &
     &IZERO(ICST)
if ( NKPCOR(ICST).EQ.2 ) write (IFIL,99012) IKMCOR(ICST,2), &
     &XNORM(2)
end do
!
write (6,*) ' CORE :',ICST,KGT,RNORM,E1,DEF1,DEBOT1
!
! ======================================================================
!                                set up energy table for matrix elements
!                          calculate and store normalized wave functions
!
!LLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLL
! ----------------------------- increase angular momentum expansion by 1
! --------------------- to deal with final states with l_fin = l_ini + 1
NLLEED = NL + 1
NL0 = NL
if ( NLLEED.GT.NLMAX ) call STOP_MESSAGE(ROUTINE,'NLLEED > NLMAX')
!
NLTLEED(IT) = NLT(IT) + 1
NLT0(IT) = NLT(IT)
!
call RVECCOP(NRMAX*NT,VT,VT0)
call RVECCOP(NRMAX*NT,BT,BT0)
!
VS(:,:) = 0.0D0
BS(:,:) = 0.0D0
!
!-------------------------------------------------------------------- IS
do is = 1,2
!
SIGNIS = 2.0D0*(dble(is)-1.5D0)
do IR = 1,IRTOP
VS(IR,IT) = VT(IR,IT) - SIGNIS*BT(IR,IT)
BS(IR,IT) = 0D0
end do
!
!-------------------------------------------------------------------- IE
do IE = 1,NEME
!
EME(IE) = EBOT + DEME*dble(IE-1)
!
!----------------------------------------- deal with states close the EF
ERYD = EME(IE)
!
P = sqrt(ERYD)
!
NL = NLLEED
NLT(IT) = NLTLEED(IT)
call RVECCOP(NRMAX*NT,VS,VT)
call RVECCOP(NRMAX*NT,BS,BT)
!
IREL = 0
call NRSSITE(1,0,IFILCBWF,ERYD,P,IPRINT,TSST,MSST,SSST,MEZZ, &
     &MEZJ)
!
NL = NL0
NLT(IT) = NLT0(IT)
call RVECCOP(NRMAX*NT,VT0,VT)
call RVECCOP(NRMAX*NT,BT0,BT)
!
do IL = 1,NLLEED
read (IFILCBWF,rec=IL+(IT-1)*NLLEED) ITP,LP,NLP,NSOLP, &
     &STR3,((WRCA(IR,1,1),IR=1,IRTOP),JS=1,NSOLP)
!
if ( STR3.NE.'NRR' .OR. IT.NE.ITP ) then
write (6,*) '##### ITP,LP,NLP:',ITP,LP,NLP,NSOLP,STR3, &
     &WRCA(1,1,1)
call STOP_MESSAGE(ROUTINE,'TROUBLE reading WF')
end if
!
do N = 1,JRWS(im)
CINT(N) = R2DRDI(N,im)*WRCA(N,1,1)**2
end do
!
call CRADINT(im,CINT,CDUM1)
!
CNORM = 1.0D0/CDUM1
!
IREC = 2*((IE-1)*NLLEED+(IL-1)) + is
write (IFIL34WF,rec=IREC) IT,IL,is, &
     &(dreal(WRCA(IR,1,1)*CNORM),IR=1,IRTOP)
end do
end do
!
do IE3 = 1,NEME
do IE4 = 1,NEME
IE2 = IE3 + IE4 - 1
ERYD = EBOT + DEME*dble(IE2-1) + DEBOT1
!----------------------------------------------- deal with LEED - states
!            ERYD = DREAL( EME(IE) + DEBOT1 )
!
P = sqrt(ERYD)
!
NL = NLLEED
NLT(IT) = NLTLEED(IT)
call RVECCOP(NRMAX*NT,VS,VT)
call RVECCOP(NRMAX*NT,BS,BT)
!
IREL = 0
call NRSSITE(1,0,IFILCBWF,ERYD,P,IPRINT,TSST,MSST,SSST, &
     &MEZZ,MEZJ)
!
NL = NL0
NLT(IT) = NLT0(IT)
call RVECCOP(NRMAX*NT,VT0,VT)
call RVECCOP(NRMAX*NT,BT0,BT)
!
do IL = 1,NLLEED
read (IFILCBWF,rec=IL+(IT-1)*NLLEED) ITP,LP,NLP,NSOLP, &
     &STR3,((WRCA(IR,1,1),IR=1,IRTOP),JS=1,NSOLP)
!
ILM = IL**2
CTGDEL = -1D0/(P*TSST(ILM,ILM,IT)) + dcmplx(0D0,1D0)
DEL = atan(1D0/dreal(CTGDEL))
CNORM = TSST(ILM,ILM,IT)*cdexp(-dcmplx(0D0,DEL))
!
IREC = 2*((IE2-1)*NLLEED+(IL-1)) + is
write (IFILLEED,rec=IREC) IT,IL,is, &
     &(dreal(WRCA(IR,1,1)*CNORM),IR=1,IRTOP)
end do
!
end do
end do
!
!-------------------------------------------------------------------- IE
write (6,99013) is,NEME
!
end do
!
!-------------------------------------------------------------------- IS
!
write (6,99014) EBOT,EBOT*RY_EV,EMAX,EMAX*RY_EV,DEME,DEME*RY_EV, &
     &DEBOT1,DEBOT1*RY_EV,DEF1,DEF1*RY_EV
!
! ======================================================================
!                   calculate matrix elements
!
!       MD =  W3J(L1,LAM,L3) * W3J(L2,LAM,L4) * I(1,2,LAM,3,4)
!       ME =  W3J(L1,LAM,L4) * W3J(L2,LAM,L3) * I(1,2,LAM,4,3)
!
!                      sum up matrix elements
!
!       SDD =  SUM(L2,LAM)      1/(2L3+1) ....  MD**2
!       SEE =  SUM(L2,LAM)      1/(2L3+1) ....  ME**2
!
call RINIT(NLMAX*NLMAX*NLMAX*2*NLMAX*2*2*NEMEMAX*NEMEMAX,MD)
call RINIT(NLMAX*NLMAX*NLMAX*2*NLMAX*2*2*NEMEMAX*NEMEMAX,ME)
call RINIT(NLMAX*NLMAX*2*2*NEMEMAX*NEMEMAX,SDD)
call RINIT(NLMAX*NLMAX*2*2*NEMEMAX*NEMEMAX,SEE)
call RINIT(NLMAX*NLMAX*2*2*NEMEMAX*NEMEMAX,SDE)
!
L1 = LCXRAY(IT)
!
!-------------------------------------------------------------------- MD
!
do IS13 = 1,2
do IS24 = 1,2
!
do IE3 = 1,NEME
do IE4 = 1,NEME
IE2 = IE3 + IE4 - 1
!
do IL4 = 1,NL
L4 = IL4 - 1
IREC = 2*((IE4-1)*NLLEED+(IL4-1)) + IS24
read (IFIL34WF,rec=IREC) ITP,ILP,ISP, &
     &(WF4(IR),IR=1,IRTOP)
!
do IL3 = 1,NL
L3 = IL3 - 1
IREC = 2*((IE3-1)*NLLEED+(IL3-1)) + IS13
read (IFIL34WF,rec=IREC) ITP,ILP,ISP, &
     &(WF3(IR),IR=1,IRTOP)
!
do IL2 = 1,NLLEED
L2 = IL2 - 1
IREC = 2*((IE2-1)*NLLEED+(IL2-1)) + IS24
read (IFILLEED,rec=IREC) ITP,ILP,ISP, &
     &(WF2(IR),IR=1,IRTOP)
!
do LAM = abs(L3-L1),(L3+L1),2
if ( TRIANGLE(L2,LAM,L4) ) then
ILAM = LAM + 1
!
do IR = 1,IRTOP
W1W3R2 = WF1(IR)*WF3(IR) &
     &*R2DRDI(IR,im)
TL(IR) = W1W3R2*RPW(IR,ILAM)
TG(IR) = W1W3R2/RPW(IR,ILAM+1)
end do
!
call RRADINT_R(im,TL,SL)
call RRADINT_R(im,TG,SG)
!
! ------------------------------------ add prefactor 1/r**(L+1) and r**L
do IR = 1,IRTOP
TL(IR) = SL(IR)/RPW(IR,ILAM+1) &
     &+ (SG(IRTOP)-SG(IR))*RPW(IR,ILAM)
end do
!
do IR = 1,IRTOP
RINT(IR) = WF2(IR)*WF4(IR)*TL(IR) &
     &*R2DRDI(IR,im)
end do
!
call RRADINT(im,RINT,AESINT)
!
MD(IL2,INDIL(IL3,IL4),ILAM,IS13,IS24, &
     &IE3,IE4) &
     &= WIG_3J(dble(L1),dble(LAM),dble(L3) &
     &,0D0,0D0,0D0) &
     &*WIG_3J(dble(L2),dble(LAM),dble(L4), &
     &0D0,0D0,0D0)*AESINT
!
SDD(IL3,IL4,IS13,IS24,IE3,IE4) &
     &= SDD(IL3,IL4,IS13,IS24,IE3,IE4) &
     &+ (dble((2*L1+1)*(2*L2+1)) &
     &/dble(2*LAM+1)) &
     &*(MD(IL2,INDIL(IL3,IL4),ILAM,IS13, &
     &IS24,IE3,IE4)**2)
!
end if
!-------------------------------------- triangle l2,lam,l4
end do
!
end do
!
SDD(IL3,IL4,IS13,IS24,IE3,IE4) &
     &= FOURPIESQ*SDD(IL3,IL4,IS13,IS24,IE3,IE4)
!
end do
end do
!
end do
!---------------------------------------------------- IE4
end do
!-------------------------------------------------------- IE3
end do
end do
!
!-------------------------------------------------------------------- MD
!
!
!-------------------------------------------------------------------- ME
!---------------------- compared with MD:  interchange indices  3  and 4
!
!
do IS14 = 1,2
do IS23 = 1,2
!
do IE4 = 1,NEME
do IE3 = 1,NEME
!
IE2 = IE3 + IE4 - 1
!
!
do IL3 = 1,NL
L3 = IL3 - 1
IREC = 2*((IE3-1)*NLLEED+(IL3-1)) + IS23
read (IFIL34WF,rec=IREC) ITP,ILP,ISP, &
     &(WF3(IR),IR=1,IRTOP)
!
do IL4 = 1,NL
L4 = IL4 - 1
IREC = 2*((IE4-1)*NLLEED+(IL4-1)) + IS14
read (IFIL34WF,rec=IREC) ITP,ILP,ISP, &
     &(WF4(IR),IR=1,IRTOP)
!
do IL2 = 1,NLLEED
L2 = IL2 - 1
IREC = 2*((IE2-1)*NLLEED+(IL2-1)) + IS23
read (IFILLEED,rec=IREC) ITP,ILP,ISP, &
     &(WF2(IR),IR=1,IRTOP)
!
do LAM = abs(L4-L1),(L4+L1),2
if ( TRIANGLE(L2,LAM,L3) ) then
ILAM = LAM + 1
!
do IR = 1,IRTOP
W1W4R2 = WF1(IR)*WF4(IR) &
     &*R2DRDI(IR,im)
TL(IR) = W1W4R2*RPW(IR,ILAM)
TG(IR) = W1W4R2/RPW(IR,ILAM+1)
end do
!
call RRADINT_R(im,TL,SL)
call RRADINT_R(im,TG,SG)
!
! ------------------------------------ add prefactor 1/r**(L+1) and r**L
do IR = 1,IRTOP
TL(IR) = SL(IR)/RPW(IR,ILAM+1) &
     &+ (SG(IRTOP)-SG(IR))*RPW(IR,ILAM)
end do
!
do IR = 1,IRTOP
RINT(IR) = WF2(IR)*WF3(IR)*TL(IR) &
     &*R2DRDI(IR,im)
end do
!
call RRADINT(im,RINT,AESINT)
!
ME(IL2,INDIL(IL4,IL3),ILAM,IS14,IS23, &
     &IE4,IE3) &
     &= WIG_3J(dble(L1),dble(LAM),dble(L4) &
     &,0D0,0D0,0D0) &
     &*WIG_3J(dble(L2),dble(LAM),dble(L3), &
     &0D0,0D0,0D0)*AESINT
!
SEE(IL4,IL3,IS14,IS23,IE4,IE3) &
     &= SEE(IL4,IL3,IS14,IS23,IE4,IE3) &
     &+ (dble((2*L1+1)*(2*L2+1)) &
     &/dble(2*LAM+1)) &
     &*(ME(IL2,INDIL(IL4,IL3),ILAM,IS14, &
     &IS23,IE4,IE3)**2)
!
end if
!-------------------------------------- triangle l2,lam,l3
end do
!
end do
!
SEE(IL4,IL3,IS14,IS23,IE4,IE3) &
     &= FOURPIESQ*SEE(IL4,IL3,IS14,IS23,IE4,IE3)
!
end do
end do
!
end do
!---------------------------------------------------- IE3
end do
!-------------------------------------------------------- IE4
!
end do
end do
!
!
! ======================================================================
!                      sum up matrix elements
!
!       SDE =  SUM(L2,LAM,LAM') 1/(2L3+1) ....  MD * ME
!
!
L1 = LCXRAY(IT)
!
!------------------------------------------------------------------- SDE
do is = 1,2
!
do IE3 = 1,NEME
do IE4 = 1,NEME
!
do IL4 = 1,NL
L4 = IL4 - 1
!
do IL3 = 1,NL
L3 = IL3 - 1
!
do IL2 = 1,NLLEED
L2 = IL2 - 1
!
do LAM = abs(L3-L1),(L3+L1),2
if ( TRIANGLE(L2,LAM,L4) ) then
ILAM = LAM + 1
!
do LAMP = abs(L4-L1),(L4+L1),2
if ( TRIANGLE(L2,LAMP,L3) ) then
ILAMP = LAMP + 1
!
MDXME = MD(IL2,INDIL(IL3,IL4),ILAM, &
     &is,is,IE3,IE4) &
     &*ME(IL2,INDIL(IL4,IL3),ILAMP,is, &
     &is,IE4,IE3)
!
!
SDE(IL3,IL4,is,is,IE3,IE4) &
     &= SDE(IL3,IL4,is,is,IE3,IE4) &
     &+ dble((2*L1+1)*(2*L2+1)) &
     &*dble((-1)**(L3+LAMP+L1)) &
     &*WIG_6J_RACAH(dble(L3),dble(LAMP) &
     &,dble(L2),dble(L4),dble(LAM), &
     &dble(L1))*MDXME
!
!
end if
!-------------------------------------- triangle l2,lamp,l3
end do
!
end if
!-------------------------------------- triangle l2,lam,l4
end do
!
end do
!
SDE(IL3,IL4,is,is,IE3,IE4) &
     &= FOURPIESQ*SDE(IL3,IL4,is,is,IE3,IE4)
!
end do
end do
!
end do
!---------------------------------------------------- IE4
end do
!-------------------------------------------------------- IE3
!
end do
!
!
!
! ======================================================================
!  GNU OUTPUT D, E, DE and W
!
if ( OUTGNU ) then
call RINIT(NLMAX*NLMAX*2*2,WLS)
write (6,*) '  GNUPLOT - input files will be created '
!
do IS14 = 1,2
do IS23 = 1,2
do IL4 = 1,NL
!
do IL3 = 1,NL
!
FILNAMDEC = 'D'//TXT_L(IL3)//TXT_L(IL4)//TXTS(IS23) &
     &//TXTS(IS14)
open (51,file=trim(FILNAMDEC))
!
FILNAMDEC = 'E'//TXT_L(IL3)//TXT_L(IL4)//TXTS(IS23) &
     &//TXTS(IS14)
open (52,file=trim(FILNAMDEC))
!
FILNAMDEC = 'DE'//TXT_L(IL3)//TXT_L(IL4) &
     &//TXTS(IS23)//TXTS(IS14)
open (53,file=trim(FILNAMDEC))
!
FILNAMDEC = 'W'//TXT_L(IL3)//TXT_L(IL4)//TXTS(IS23) &
     &//TXTS(IS14)
open (54,file=trim(FILNAMDEC))
!
do IE4 = 1,NEME
!
E4 = dreal(EME(IE4))
!
do IE3 = 1,NEME
!
E3 = dreal(EME(IE3))
!
write (51,99015) E3,E4, &
     &SDD(IL3,IL4,IS23,IS14,IE3,IE4)
write (52,99015) E3,E4, &
     &SEE(IL3,IL4,IS23,IS14,IE3,IE4)
write (53,99015) E3,E4, &
     &SDE(IL3,IL4,IS23,IS14,IE3,IE4)
!
! ======================================================================
!                      Compute the cross sections W(L3,L4,IS3,IS4,E3,E4)
!
WLS(IL3,IL4,IS23,IS14) &
     &= SDD(IL4,IL3,IS14,IS23,IE4,IE3) &
     &+ SEE(IL3,IL4,IS23,IS14,IE3,IE4)
!
if ( IS23.EQ.IS14 ) WLS(IL3,IL4,IS23,IS23) &
     &= WLS(IL3,IL4,IS23,IS23) &
     &- 2D0*SDE(IL4,IL3,IS23,IS23,IE4,IE3)
!
!
if ( WLS(IL3,IL4,IS23,IS14).LT.0D0 ) then
write (6,'(A)') &
     &' NEGATIVE AES CROSS-SECTION ? '
write (6,99017) E3,E4,IL3,IL4,IS23,IS14, &
     &WLS(IL3,IL4,IS23,IS14)
end if
!
write (54,99015) E3,E4,WLS(IL3,IL4,IS23,IS14)
!
!
end do
!
write (51,99015)
write (52,99015)
write (53,99015)
write (54,99015)
!
!
end do
!
end do
end do
end do
end do
!
close (51)
close (52)
close (53)
close (54)
!
end if
!
!  GNU OUTPUT D, E, DE and W
! ======================================================================
!
! ======================================================================
!                      CALCULATE AES - SPECTRUM
!
!
! ======================================================================
!
call RINIT(NEMAX*(1+NLMAX)*(1+2),IAES)
if ( CALCLS ) then
call RINIT((2*NEMAX-1)*NLMAX*NLMAX*2*2,DECIAES)
call RINIT(NLMAX*NLMAX*2*2,WLS)
end if
!
do IE2 = 1,2*NE - 1
if ( IE2.LE.NE ) then
NEBOT = 1
NEINT = IE2
else if ( IE2.GT.NE ) then
NEBOT = IE2 + 1 - NE
NEINT = NE
end if
!     iecieciecieciecieciecieciecieciecieciecieciecieciecieciecieciecie
do IE3 = NEBOT,NEINT
IE4 = IE2 + 1 - IE3
if ( (IE3.EQ.NEBOT) .OR. (IE3.EQ.NEINT) ) then
WGTE3 = DE*TWOPIOVHBAR
else
WGTE3 = 2D0*DE*TWOPIOVHBAR
end if
E3 = EBOT + (IE3-1)*DE
E4 = EBOT + (IE4-1)*DE
!
!
!----------------------- interpolate SDD, SEE, SDE from coarse ME E-mesh
!----------------------------------------------- to the finer DOS E-mesh
IEME30 = NEME
IEME40 = NEME
do IEME = 1,NEME
REME = dreal(EME(IEME))
if ( (IEME30.EQ.NEME) .AND. (REME.GT.E3) ) &
     &IEME30 = max(2,IEME-1)
if ( (IEME40.EQ.NEME) .AND. (REME.GT.E4) ) &
     &IEME40 = max(2,IEME-1)
end do
IEME30 = min(IEME30,NEME-1)
IEME40 = min(IEME40,NEME-1)
!
P3 = (E3-dreal(EME(IEME30)))/DEME
Q4 = (E4-dreal(EME(IEME40)))/DEME
!
WA = Q4*(Q4-1D0)/2D0
WB = P3*(P3-1D0)/2D0
WC = 1D0 + P3*Q4 - P3**2 - Q4**2
WD = P3*(P3-2D0*Q4+1D0)/2D0
WE = Q4*(Q4-2D0*P3+1D0)/2D0
WF = P3*Q4
!
do ISB = 1,2
do ISA = 1,2
do ILB = 1,NL
do ILA = 1,NL
!
TDD(ILA,ILB,ISA,ISB) &
     &= SDD(ILA,ILB,ISA,ISB,IEME30+0,IEME40-1) &
     &*WA + SDD(ILA,ILB,ISA,ISB,IEME30-1,IEME40+0) &
     &*WB + SDD(ILA,ILB,ISA,ISB,IEME30+0,IEME40+0) &
     &*WC + SDD(ILA,ILB,ISA,ISB,IEME30+1,IEME40+0) &
     &*WD + SDD(ILA,ILB,ISA,ISB,IEME30+0,IEME40+1) &
     &*WE + SDD(ILA,ILB,ISA,ISB,IEME30+1,IEME40+1) &
     &*WF
!
TEE(ILA,ILB,ISA,ISB) &
     &= SEE(ILA,ILB,ISA,ISB,IEME40-1,IEME30+0) &
     &*WA + SEE(ILA,ILB,ISA,ISB,IEME40+0,IEME30-1) &
     &*WB + SEE(ILA,ILB,ISA,ISB,IEME40+0,IEME30+0) &
     &*WC + SEE(ILA,ILB,ISA,ISB,IEME40+0,IEME30+1) &
     &*WD + SEE(ILA,ILB,ISA,ISB,IEME40+1,IEME30+0) &
     &*WE + SEE(ILA,ILB,ISA,ISB,IEME40+1,IEME30+1) &
     &*WF
!
TDE(ILA,ILB,ISA,ISB) &
     &= SDE(ILA,ILB,ISA,ISB,IEME30+0,IEME40-1) &
     &*WA + SDE(ILA,ILB,ISA,ISB,IEME30-1,IEME40+0) &
     &*WB + SDE(ILA,ILB,ISA,ISB,IEME30+0,IEME40+0) &
     &*WC + SDE(ILA,ILB,ISA,ISB,IEME30+1,IEME40+0) &
     &*WD + SDE(ILA,ILB,ISA,ISB,IEME30+0,IEME40+1) &
     &*WE + SDE(ILA,ILB,ISA,ISB,IEME30+1,IEME40+1) &
     &*WF
!
end do
end do
end do
end do
!
!----------------------------- CALCLS
if ( CALCLS ) then
do ILA = 1,NL
do ILB = 1,NL
do ISA = 1,2
do ISB = 1,2
!
WLS(ILA,ILB,ISA,ISB) = TDD(ILA,ILB,ISA,ISB) &
     &+ TEE(ILB,ILA,ISB,ISA)
!
if ( ISA.EQ.ISB ) WLS(ILA,ILB,ISA,ISA) &
     &= WLS(ILA,ILB,ISA,ISA) &
     &- 2D0*TDE(ILA,ILB,ISA,ISA)
if ( abs(WLS(ILA,ILB,ISA,ISB)).LT.1D-14 ) &
     &WLS(ILA,ILB,ISA,ISB) = 0D0
end do
end do
end do
end do
end if
!----------------------------- CALCLS
do IL = 1,NL
do IS2 = 1,2
!
IL4 = IL
!
do IL3 = 1,NL
do IS3 = 1,2
IAES(IE2,IL,IS2) = IAES(IE2,IL,IS2) &
     &+ WGTE3*DOS(IE4,IL4,IS2,IT) &
     &*DOS(IE3,IL3,IS3,IT)*TDD(IL3,IL4,IS3,IS2)
!
end do
end do
!
do IL3 = 1,NL
do IS3 = 1,2
IAES(IE2,IL,IS2) = IAES(IE2,IL,IS2) &
     &+ WGTE3*DOS(IE4,IL4,IS3,IT) &
     &*DOS(IE3,IL3,IS2,IT)*TEE(IL4,IL3,IS3,IS2)
!
end do
end do
!
do IL3 = 1,NL
IAES(IE2,IL,IS2) = IAES(IE2,IL,IS2) &
     &- 2D0*WGTE3*DOS(IE4,IL4,IS2,IT) &
     &*DOS(IE3,IL3,IS2,IT) &
     &*TDE(IL3,IL4,IS2,IS2)
!
end do
!
end do
end do
!
!----------------------------- CALCLS
if ( CALCLS ) then
do IL = 1,NL
do ILP = 1,NL
do is = 1,2
do ISP = 1,2
DECIAES(IE2,IL,ILP,is,ISP) &
     &= DECIAES(IE2,IL,ILP,is,ISP) &
     &+ WGTE3*DOS(IE3,IL,is,IT) &
     &*DOS(IE4,ILP,ISP,IT)*WLS(IL,ILP,is,ISP)
end do
end do
end do
end do
end if
!----------------------------- CALCLS
end do
end do
!
! ======================================================================
!                            fill up arrays
do IE2 = 1,2*NE - 1
do IL = 1,NL
do is = 1,2
IAES(IE2,0,is) = IAES(IE2,0,is) + IAES(IE2,IL,is)
end do
IAES(IE2,IL,0) = IAES(IE2,IL,1) + IAES(IE2,IL,2)
end do
IAES(IE2,0,0) = IAES(IE2,0,1) + IAES(IE2,0,2)
end do
!
! ======================================================================
!                            write spectrum
! the onset corresponds to EFIN-EFERMI = EFERMI-E1
!
!
EONSET = 2.D0*EFERMI - E1
do IE = 1,2*NE - 1
EFIN = (2.D0*EBOT-E1+(IE-1)*DE) - EONSET
write (7,'(30E12.5)') EFIN*RY_EV,(IAES(IE,0,is),is=0,2), &
     &((IAES(IE,IL,is),IL=1,NL),is=0,2)
!bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb BUILDBOT
if ( WRBUILDBOT .AND. IE.LE.3 ) write (IFILBUILDBOT,99019) &
     &trim(ROUTINE),IT,IE,EFIN*RY_EV,(IAES(IE,0,is),is=0,2), &
     &((IAES(IE,IL,is),IL=1,NL),is=0,2)
!bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb BUILDBOT
end do
close (7)
!
!
if ( CALCLS ) then
write (6,*) '  Output of (l,s)-decomposed spectra '
!
do IL3 = 1,NL
do IL4 = 1,NL
FILNAMDEC = FILNAM(1:LFN+4)//'.'//TXT_L(IL3)//TXT_L(IL4)
open (unit=7,file=trim(FILNAMDEC))
!
call WRHEAD(7,FILNAMDEC,'NRAESDEC  ',NE)
!
NTXRSGRP = 1
write (7,99016) 'NTXRSGRP  ',NTXRSGRP
write (7,99018) 'SPECTRUM  ',trim(SPEC)//'_'//TXT_L(IL3) &
     &//TXT_L(IL4)
write (7,99016) 'IT        ',IT
write (7,99016) 'NCXRAY    ',NCXRAY(IT)
write (7,99016) 'LCXRAY    ',LCXRAY(IT)
write (7,99009) NCST,(NKPCOR(ICST),ICST=1,NCST)
write (7,99010)
E1 = -1D+10
do JCST = 1,NCST
if ( ECOR(JCST).GT.E1 ) then
E1 = ECOR(JCST)
ICST = JCST
end if
end do
write (7,99011) ICST,NCXRAY(IT),LCXRAY(IT),KAPCOR(ICST), &
     &(2*MM05COR(ICST)+1),IKMCOR(ICST,1), &
     &XNORM(1),ECOR(ICST),ECOR(ICST)*RY_EV, &
     &SZCOR(ICST),IZERO(ICST)
if ( NKPCOR(ICST).EQ.2 ) write (7,99012) IKMCOR(ICST,2), &
     &XNORM(2)
!
do IE3 = 1,2*NE - 1
EFIN = (2.D0*EBOT-E1+dble(IE3-1)*DE) - EONSET
write (7,'(30E12.5)') EFIN*RY_EV, &
     &((DECIAES(IE3,IL3,IL4,IS1,IS2), &
     &IS1=1,2),IS2=1,2)
end do
close (7)
!
end do
end do
end if
!
deallocate (IAES,CINT,WRCA,RINT,MD,ME,SG,TG,SL,TL,WF1,WF2)
deallocate (WF4,SDD,SDE,DECIAES,SEE,TDD,TDE,TEE,DOS,WLS)
deallocate (RPW,BS,VS,WF3)
!
call STOP_REGULAR(ROUTINE,'AES calculation done')
!
99001 format (' ',//,10X,62('*'),/,10X,'*',60X,'*',/,10X, &
     &'*       *    *  *****            ***    *****    ****        *' &
     &,/,10X, &
     &'*       **   *  *    *          *   *   *       *    *       *' &
     &,/,10X, &
     &'*       * *  *  *    *         *     *  *       *            *' &
     &,/,10X, &
     &'*       *  * *  *****    ***   *******  *****    ****        *' &
     &,/,10X, &
     &'*       *   **  *  *           *     *  *            *       *' &
     &,/,10X, &
     &'*       *    *  *   *          *     *  *       *    *       *' &
     &,/,10X, &
     &'*       *    *  *    *         *     *  *****    ****        *' &
     &,/,10X,'*',60X,'*',/,10X,62('*'),//)
99002 format (A,/,A,/,5X,'NQ=',I3,'  NT=',I3,'  NS=',I3,'  NE=',I3,/,5X, &
     &'IREL=',I3,'  EFERMI=',F7.4,/,A)
99003 format (10X,A80)
99004 format (10X,I10)
99005 format (10X,F10.5)
99006 format (8E10.4,:,/,(10X,7E10.4))
99007 format (' DOS:  number of energies read in  NE=',I3,/, &
     &'       from   E(1)  =',F8.3,' Ry    (',F8.3,' eV)',/, &
     &'       to     E(NE) =',F8.3,' Ry    (',F8.3,' eV)',/, &
     &'       with   DE    =',F8.3,' Ry    (',F8.3,' eV)')
99008 format (/,4X,' CORE QUANTUM-NUMBERS  FOR  IT=',I2,':   N=',I2, &
     &'  L=',I2,/)
99009 format (//,' CORE STATES :',//,' NCST:  ',I4,/,' NKPCOR:',20I4)
99010 format (/,' ICST  N   L  KAP  MUE  IKM     NORM   ', &
     &'     E(Ry)       E(eV)    <SIGMA_z>  I0')
99011 format (5I4,'/2',I4,F12.6,F12.4,F12.3,F12.4,I5)
99012 format (22X,I4,F12.6)
99013 format (' ME:   IS=',I2,' wave functions calculated for NEME=',I3, &
     &' energies')
99014 format (' ME:   from   EMIN   =',F8.3,' Ry    (',F8.3,' eV)',/, &
     &'       to     EMAX   =',F8.3,' Ry    (',F8.3,' eV)',/, &
     &'       with   DEME   =',F8.3,' Ry    (',F8.3,' eV)',/, &
     &'              DEBOT1 =',F8.3,' Ry    (',F8.3,' eV)',/, &
     &'       and    DEF1   =',F8.3,' Ry    (',F8.3,' eV)')
99015 format (2(F7.4,1x),E12.5)
99016 format (A10,I10)
99017 format (' E3 = ',F8.3,' E4 = ',F8.3,' IL3 = ',I2,' IL4 = ',I2, &
     &' IS3 = ',I2,' IS4 = ',I2,/, &
     &'              W(LS,L''S'') = ',F16.10,/, &
     &' *************************************************')
99018 format (A10,A)
99019 format ('# BUILDBOT: ',A,': AES intensity for IT =',I5,/,'#',10X, &
     &'energy  IE =',I5,' EFIN = ',2F10.6,/,(1PE22.14))
end
