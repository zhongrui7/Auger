!*==nraes.f   processed by SPAG 8.04RB 10:05 10 Dec 2024
SUBROUTINE NRAES(TSST,MSST,SSST,MEZZ,MEZJ,GCOR,FCOR,ECOR,SZCOR, &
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
USE MOD_FILES,ONLY:IPRINT
USE MOD_ENERGY,ONLY:ETAB,NEMAX,EMAX,EFERMI
USE MOD_RMESH,ONLY:R,NRMAX,JRWS,R2DRDI
USE MOD_CALCMODE,ONLY:IREL
USE MOD_SITES,ONLY:NQ
USE MOD_ANGMOM,ONLY:TXT_L,NMEMAX,NKMMAX,NLMAX,NL,NSPIN
USE MOD_FILES,ONLY:DATSET,INFO,SYSTEM,LDATSET,IFILCBWF, &
     &IFILBUILDBOT,WRBUILDBOT,RECLNGWF
USE MOD_TYPES,ONLY:NTMAX,LCXRAY,NCXRAY,BT,VT,IMT,NT,TXT_T,NLT
USE MOD_CONSTANTS,ONLY:RY_EV,PI
IMPLICIT NONE
!
! PARAMETER definitions rewritten by SPAG
!
CHARACTER(LEN=40) ROUTINE
PARAMETER (ROUTINE='NRAES')
INTEGER NEMEMAX
PARAMETER (NEMEMAX=20)
DOUBLE PRECISION TWOPIOVHBAR,FOURPIE,FOURPIESQ
PARAMETER (TWOPIOVHBAR=2D0*PI,FOURPIE=4D0*PI**2*2D0, &
     &FOURPIESQ=FOURPIE**2)
!
! Dummy argument declarations rewritten by SPAG
!
INTEGER ITXRAY,NCSTMAX
DOUBLE PRECISION BCOR(NTMAX),BCORS(NTMAX),ECOR(NCSTMAX), &
     &FCOR(NRMAX,2,NCSTMAX),GCOR(NRMAX,2,NCSTMAX),SZCOR(NCSTMAX)
INTEGER IKMCOR(NCSTMAX,2),IZERO(NCSTMAX),KAPCOR(NCSTMAX), &
     &MM05COR(NCSTMAX),NKPCOR(NCSTMAX)
COMPLEX(KIND=8) MEZJ(NKMMAX,NKMMAX,NTMAX,NMEMAX), &
     &MEZZ(NKMMAX,NKMMAX,NTMAX,NMEMAX), &
     &MSST(NKMMAX,NKMMAX,NTMAX),SSST(NKMMAX,NKMMAX,NTMAX), &
     &TSST(NKMMAX,NKMMAX,NTMAX)
!
! Local variable declarations rewritten by SPAG
!
DOUBLE PRECISION AESINT,BS(:,:),BT0(:,:),DE,DEBOT1,DECIAES(:,:,:,:,:),DEF1, &
     &DEL,DEME,DOS(:,:,:,:),E1,E3,E4,EBOT,EFIN,EONSET,HEADER, &
     &IAES(:,:,:),MD(:,:,:,:,:,:,:),MDXME,ME(:,:,:,:,:,:,:),P3, &
     &Q4,REME,RINT(:),RNORM,RPW(:,:),RSUM,SDD(:,:,:,:,:,:), &
     &SDE(:,:,:,:,:,:),SEE(:,:,:,:,:,:),SG(:),SIGNIS,SL(:), &
     &TDD(:,:,:,:),TDE(:,:,:,:),TEE(:,:,:,:),TG(:),TL(:),VGL, &
     &VS(:,:),VT0(:,:),W1W3R2,W1W4R2,WA,WB,WC,WD,WE,WF,WF1(:), &
     &WF2(:),WF3(:),WF4(:),WGTE3,WLS(:,:,:,:),XNORM(2)
LOGICAL CALCLS,FND,OUTGNU
COMPLEX(KIND=8) CDUM1,CINT(:),CNORM,CTGDEL,EDOS,EME(NEMEMAX),ERYD,P, &
     &WRCA(:,:,:)
CHARACTER(LEN=2) CL
CHARACTER(LEN=80) FILNAM,FILNAMDEC,SPEC
INTEGER I,IA_ERR,ICST,IE,IE2,IE3,IE4,IEME,IEME30,IEME40,IFIL, &
     &IFIL34WF,IFILLEED,IL,IL2,IL3,IL4,ILA,ILAM,ILAMP,ILB,ILM, &
     &ILP,IM,IQP,IR,IREC,IRELIN,IRTOP,IS,IS1,IS13,IS14,IS2,IS23, &
     &IS24,IS3,ISA,ISB,ISP,IT,ITP,JCST,JS,K,KGT,L1,L2,L3,L4,LAM, &
     &LAMP,LFN,LP,N,NCST,NE,NEBOT,NEINT,NEME,NL0,NLLEED,NLP, &
     &NLT0(:),NLTLEED(:),NSOLP,NTXRSGRP
INTEGER INDIL
CHARACTER(LEN=6) INT_TO_STR6
CHARACTER(LEN=1) SHELL(5),TXTS(2)
CHARACTER(LEN=3) STR3,SUBSH(0:4),SUBSHP(0:4)
LOGICAL TRIANGLE
DOUBLE PRECISION WIG_3J,WIG_6J_RACAH
EXTERNAL CORE,CRADINT,INPUT_FIND_SECTION,NRSSITE,RINIT,RRADINT, &
     &RRADINT_R,RVECCOP,SECTION_FIND_KEYWORD, &
     &SECTION_GET_CORE_LEVEL_INFO,SECTION_SET_INTEGER, &
     &STOP_MESSAGE,STOP_REGULAR,WRHEAD
!
! End of declarations rewritten by SPAG
!
ALLOCATABLE IAES,CINT,WRCA,RINT,MD,ME,SG,TG,SL,TL,WF1,WF2,WF3
ALLOCATABLE WF4,SDD,SDE,DECIAES,SEE,TDD,TDE,TEE,DOS,WLS
ALLOCATABLE RPW,BS,VS,VT0,BT0
ALLOCATABLE NLTLEED,NLT0
!
DATA SHELL/'K','L','M','N','O'/
DATA SUBSH/'1  ','2,3','4,5','6,7','8,9'/
DATA SUBSHP/'1  ','23 ','45 ','67 ','89 '/
DATA TXTS/'U','D'/
!
TRIANGLE(L1,L2,L3) = (L1.GE.ABS(L3-L2)) .AND. (L1.LE.(L3+L2)) &
     &.AND. (MOD((L1+L2+L3),2).EQ.0)
!
INDIL(IL3,IL4) = IL3 + NLMAX*(IL4-1)
!
ALLOCATE (BT0(NRMAX,NTMAX),BS(NRMAX,NTMAX))
ALLOCATE (VT0(NRMAX,NTMAX),VS(NRMAX,NTMAX))
ALLOCATE (IAES(2*NEMAX-1,0:NLMAX,0:2),CINT(NRMAX))
ALLOCATE (WRCA(NRMAX,2,2),RINT(NRMAX))
ALLOCATE (MD(NLMAX,NLMAX**2,2*NLMAX,2,2,NEMEMAX,NEMEMAX))
ALLOCATE (ME(NLMAX,NLMAX**2,2*NLMAX,2,2,NEMEMAX,NEMEMAX))
!
ALLOCATE (SG(NRMAX),TG(NRMAX),SL(NRMAX),TL(NRMAX))
ALLOCATE (WF1(NRMAX),WF2(NRMAX),WF3(NRMAX),WF4(NRMAX))
ALLOCATE (SDD(NLMAX,NLMAX,2,2,NEMEMAX,NEMEMAX))
ALLOCATE (SDE(NLMAX,NLMAX,2,2,NEMEMAX,NEMEMAX))
ALLOCATE (DECIAES(2*NEMAX-1,NLMAX,NLMAX,2,2))
ALLOCATE (SEE(NLMAX,NLMAX,2,2,NEMEMAX,NEMEMAX))
ALLOCATE (TDD(NLMAX,NLMAX,2,2),TDE(NLMAX,NLMAX,2,2))
ALLOCATE (TEE(NLMAX,NLMAX,2,2),DOS(NEMAX,NLMAX,2,NTMAX))
ALLOCATE (WLS(NLMAX,NLMAX,2,2))
ALLOCATE (NLT0(NTMAX),NLTLEED(NTMAX))
ALLOCATE (RPW(NRMAX,2*NLMAX),STAT=IA_ERR)
IF ( IA_ERR.NE.0 ) CALL STOP_MESSAGE(ROUTINE,'ALLOC: NLTLEED')
!
NEME = MIN(NEMEMAX,20)
!
IFILLEED = 85
OPEN (UNIT=IFILLEED,STATUS='SCRATCH',FORM='UNFORMATTED', &
     &ACCESS='DIRECT',RECL=RECLNGWF)
IFIL34WF = 86
OPEN (UNIT=IFIL34WF,STATUS='SCRATCH',FORM='UNFORMATTED', &
     &ACCESS='DIRECT',RECL=RECLNGWF)
OPEN (UNIT=IFILCBWF,STATUS='SCRATCH',FORM='UNFORMATTED', &
     &ACCESS='DIRECT',RECL=RECLNGWF)
!
! ======================================================================
WRITE (6,99001)
!
CALL INPUT_FIND_SECTION('TASK',1)
!
CALL SECTION_SET_INTEGER('IT',ITXRAY,1,0)
IT = ITXRAY
!
CALL SECTION_GET_CORE_LEVEL_INFO(CL,NCXRAY(IT),LCXRAY(IT))
!
IM = IMT(IT)
IRTOP = JRWS(IM)
!
DO IR = 1,NRMAX
RPW(IR,1) = R(IR,IM)
DO IL = 2,2*NLMAX
RPW(IR,IL) = RPW(IR,IL-1)*R(IR,IM)
END DO
END DO
!
IF ( LDATSET.NE.0 ) THEN
FILNAM = TRIM(DATSET)//'.'//TRIM(TXT_T(IT))//'.'
ELSE
FILNAM = TRIM(TXT_T(IT))//'.'
END IF
!
FILNAM = TRIM(FILNAM)//SHELL(NCXRAY(IT))
SPEC = '  '//SHELL(NCXRAY(IT))
!
IF ( NCXRAY(IT).NE.1 ) THEN
SPEC = TRIM(SPEC)//SUBSH(LCXRAY(IT))
FILNAM = TRIM(FILNAM)//SUBSHP(LCXRAY(IT))
END IF
LFN = LEN_TRIM(FILNAM)
!
FILNAM = TRIM(FILNAM)//'.aes'
SPEC = TRIM(SPEC)//' - NR-AES spectrum of '//TXT_T(IT)//' in  '// &
     &TRIM(SYSTEM)
!
OPEN (UNIT=7,FILE=TRIM(FILNAM))
WRITE (6,'(10X,A,A,/)') 'SPEC-FILE :  ',FILNAM
!
WRITE (6,'(A)') SPEC
WRITE (6,99008) IT,NCXRAY(IT),LCXRAY(IT)
!
!-----------------------------------------------------------------------
!
CALCLS = .FALSE.
CALL SECTION_FIND_KEYWORD('CALCLS',FND)
IF ( FND ) CALCLS = .TRUE.
!
OUTGNU = .FALSE.
CALL SECTION_FIND_KEYWORD('OUTGNU',FND)
IF ( FND ) OUTGNU = .TRUE.
!
WRITE (6,*)
WRITE (6,'(10X,A)') '********************************************'
WRITE (6,'(10x,a,L2)') 'GNUPLOT files output                 = ', &
     &OUTGNU
WRITE (6,'(10X,A,L2)') '(l,s) - resolved spectra calculation = ', &
     &CALCLS
WRITE (6,'(10X,A)') '********************************************'
WRITE (6,*)
!
REWIND 10
DO I = 1,6
READ (10,99003)
END DO
READ (10,99004) NE
!
CALL WRHEAD(7,FILNAM,'NRAES      ',NE)
!
IF ( IREL.GT.1 ) CALL STOP_MESSAGE(ROUTINE,'IREL.GT.1')
!
NTXRSGRP = 1
WRITE (7,99016) 'NTXRSGRP  ',NTXRSGRP
WRITE (7,99018) 'SPECTRUM  ',TRIM(SPEC)
WRITE (7,99016) 'IT        ',IT
WRITE (7,99016) 'NCXRAY    ',NCXRAY(IT)
WRITE (7,99016) 'LCXRAY    ',LCXRAY(IT)
!
! ======================================================================
!                                                               read DOS
!
REWIND 10
WRITE (6,'(/,5X,A)') 'reading spin-polarized DOS from file 10'
!
READ (10,99003)
READ (10,99003) HEADER
READ (10,99003) SYSTEM
READ (10,99004) NQ
READ (10,99004) NT
READ (10,99004)
READ (10,99004) NE
READ (10,99004) IRELIN
READ (10,99005) EFIN
READ (10,99003) INFO
READ (10,99003)
!
WRITE (6,99002) HEADER,SYSTEM,NQ,NT,NSPIN,NE,IRELIN,EFIN,INFO
!
! ----------------------------------------------------------------------
READ (10,99003)
DO IQP = 1,NQ
READ (10,99003)
END DO
! ----------------------------------------------------------------------
READ (10,99003)
DO ITP = 1,NT
READ (10,99003)
END DO
!
READ (10,99003)
!
DO IE = 1,NE
!
READ (10,99006) EDOS, &
     &(((DOS(IE,IL,IS,ITP),IL=1,NL),IS=1,2),ITP=1,NT)
ETAB(IE,1) = EDOS
END DO
!
DE = DREAL(ETAB(2,1)-ETAB(1,1))
!
WRITE (6,99007) NE,DREAL(ETAB(1,1)),DREAL(ETAB(1,1))*RY_EV, &
     &DREAL(ETAB(NE,1)),DREAL(ETAB(NE,1))*RY_EV,DE, &
     &DE*RY_EV
!
!
EBOT = DREAL(ETAB(1,1))
EMAX = EFERMI
DEME = (EMAX-EBOT)/DBLE(NEME-1)
!
! ======================================================================
!                                                     prepare core state
NCST = 4*LCXRAY(IT) + 2
!
IF ( NCST.GT.NCSTMAX ) &
     &CALL STOP_MESSAGE(ROUTINE,'LCXRAY='//INT_TO_STR6(LCXRAY(IT)) &
     &//'   too large for NCSTMAX='//INT_TO_STR6(NCSTMAX))
!
CALL CORE(IPRINT,GCOR,FCOR,ECOR,SZCOR,KAPCOR,MM05COR,NKPCOR, &
     &IKMCOR,IZERO,ITXRAY,BCOR,BCORS,NCSTMAX)
!
DO IFIL = 6,7
WRITE (IFIL,99009) NCST,(NKPCOR(ICST),ICST=1,NCST)
WRITE (IFIL,99010)
END DO
!
E1 = -1D+10
DO JCST = 1,NCST
IF ( ECOR(JCST).GT.E1 ) THEN
E1 = ECOR(JCST)
ICST = JCST
END IF
END DO
!
DEF1 = EFERMI - E1
!
DEBOT1 = EBOT - E1
!
VGL = 0D0
DO K = 1,NKPCOR(ICST)
DO N = 1,JRWS(IM)
RINT(N) = R2DRDI(N,IM)*(GCOR(N,K,ICST)**2+FCOR(N,K,ICST)**2)
END DO
CALL RRADINT(IM,RINT,XNORM(K))
IF ( XNORM(K).GT.VGL ) KGT = K
END DO
!
DO IR = 1,IRTOP
RINT(IR) = R2DRDI(IR,IM)*GCOR(IR,KGT,ICST)**2
END DO
!
CALL RRADINT(IM,RINT,RSUM)
!
RNORM = 1D0/SQRT(RSUM)
!
DO IR = 1,IRTOP
WF1(IR) = GCOR(IR,KGT,ICST)*RNORM
END DO
!
DO IFIL = 6,7
WRITE (IFIL,99011) ICST,NCXRAY(IT),LCXRAY(IT),KAPCOR(ICST), &
     &(2*MM05COR(ICST)+1),IKMCOR(ICST,1),XNORM(1), &
     &ECOR(ICST),ECOR(ICST)*RY_EV,SZCOR(ICST), &
     &IZERO(ICST)
IF ( NKPCOR(ICST).EQ.2 ) WRITE (IFIL,99012) IKMCOR(ICST,2), &
     &XNORM(2)
END DO
!
WRITE (6,*) ' CORE :',ICST,KGT,RNORM,E1,DEF1,DEBOT1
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
IF ( NLLEED.GT.NLMAX ) CALL STOP_MESSAGE(ROUTINE,'NLLEED > NLMAX')
!
NLTLEED(IT) = NLT(IT) + 1
NLT0(IT) = NLT(IT)
!
CALL RVECCOP(NRMAX*NT,VT,VT0)
CALL RVECCOP(NRMAX*NT,BT,BT0)
!
VS(:,:) = 0.0D0
BS(:,:) = 0.0D0
!
!-------------------------------------------------------------------- IS
DO IS = 1,2
!
SIGNIS = 2.0D0*(DBLE(IS)-1.5D0)
DO IR = 1,IRTOP
VS(IR,IT) = VT(IR,IT) - SIGNIS*BT(IR,IT)
BS(IR,IT) = 0D0
END DO
!
!-------------------------------------------------------------------- IE
DO IE = 1,NEME
!
EME(IE) = EBOT + DEME*DBLE(IE-1)
!
!----------------------------------------- deal with states close the EF
ERYD = EME(IE)
!
P = SQRT(ERYD)
!
NL = NLLEED
NLT(IT) = NLTLEED(IT)
CALL RVECCOP(NRMAX*NT,VS,VT)
CALL RVECCOP(NRMAX*NT,BS,BT)
!
IREL = 0
CALL NRSSITE(1,0,IFILCBWF,ERYD,P,IPRINT,TSST,MSST,SSST,MEZZ, &
     &MEZJ)
!
NL = NL0
NLT(IT) = NLT0(IT)
CALL RVECCOP(NRMAX*NT,VT0,VT)
CALL RVECCOP(NRMAX*NT,BT0,BT)
!
DO IL = 1,NLLEED
READ (IFILCBWF,REC=IL+(IT-1)*NLLEED) ITP,LP,NLP,NSOLP, &
     &STR3,((WRCA(IR,1,1),IR=1,IRTOP),JS=1,NSOLP)
!
IF ( STR3.NE.'NRR' .OR. IT.NE.ITP ) THEN
WRITE (6,*) '##### ITP,LP,NLP:',ITP,LP,NLP,NSOLP,STR3, &
     &WRCA(1,1,1)
CALL STOP_MESSAGE(ROUTINE,'TROUBLE reading WF')
END IF
!
DO N = 1,JRWS(IM)
CINT(N) = R2DRDI(N,IM)*WRCA(N,1,1)**2
END DO
!
CALL CRADINT(IM,CINT,CDUM1)
!
CNORM = 1.0D0/CDUM1
!
IREC = 2*((IE-1)*NLLEED+(IL-1)) + IS
WRITE (IFIL34WF,REC=IREC) IT,IL,IS, &
     &(DREAL(WRCA(IR,1,1)*CNORM),IR=1,IRTOP)
END DO
END DO
!
DO IE3 = 1,NEME
DO IE4 = 1,NEME
IE2 = IE3 + IE4 - 1
ERYD = EBOT + DEME*DBLE(IE2-1) + DEBOT1
!----------------------------------------------- deal with LEED - states
!            ERYD = DREAL( EME(IE) + DEBOT1 )
!
P = SQRT(ERYD)
!
NL = NLLEED
NLT(IT) = NLTLEED(IT)
CALL RVECCOP(NRMAX*NT,VS,VT)
CALL RVECCOP(NRMAX*NT,BS,BT)
!
IREL = 0
CALL NRSSITE(1,0,IFILCBWF,ERYD,P,IPRINT,TSST,MSST,SSST, &
     &MEZZ,MEZJ)
!
NL = NL0
NLT(IT) = NLT0(IT)
CALL RVECCOP(NRMAX*NT,VT0,VT)
CALL RVECCOP(NRMAX*NT,BT0,BT)
!
DO IL = 1,NLLEED
READ (IFILCBWF,REC=IL+(IT-1)*NLLEED) ITP,LP,NLP,NSOLP, &
     &STR3,((WRCA(IR,1,1),IR=1,IRTOP),JS=1,NSOLP)
!
ILM = IL**2
CTGDEL = -1D0/(P*TSST(ILM,ILM,IT)) + DCMPLX(0D0,1D0)
DEL = ATAN(1D0/DREAL(CTGDEL))
CNORM = TSST(ILM,ILM,IT)*CDEXP(-DCMPLX(0D0,DEL))
!
IREC = 2*((IE2-1)*NLLEED+(IL-1)) + IS
WRITE (IFILLEED,REC=IREC) IT,IL,IS, &
     &(DREAL(WRCA(IR,1,1)*CNORM),IR=1,IRTOP)
END DO
!
END DO
END DO
!
!-------------------------------------------------------------------- IE
WRITE (6,99013) IS,NEME
!
END DO
!
!-------------------------------------------------------------------- IS
!
WRITE (6,99014) EBOT,EBOT*RY_EV,EMAX,EMAX*RY_EV,DEME,DEME*RY_EV, &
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
CALL RINIT(NLMAX*NLMAX*NLMAX*2*NLMAX*2*2*NEMEMAX*NEMEMAX,MD)
CALL RINIT(NLMAX*NLMAX*NLMAX*2*NLMAX*2*2*NEMEMAX*NEMEMAX,ME)
CALL RINIT(NLMAX*NLMAX*2*2*NEMEMAX*NEMEMAX,SDD)
CALL RINIT(NLMAX*NLMAX*2*2*NEMEMAX*NEMEMAX,SEE)
CALL RINIT(NLMAX*NLMAX*2*2*NEMEMAX*NEMEMAX,SDE)
!
L1 = LCXRAY(IT)
!
!-------------------------------------------------------------------- MD
!
DO IS13 = 1,2
DO IS24 = 1,2
!
DO IE3 = 1,NEME
DO IE4 = 1,NEME
IE2 = IE3 + IE4 - 1
!
DO IL4 = 1,NL
L4 = IL4 - 1
IREC = 2*((IE4-1)*NLLEED+(IL4-1)) + IS24
READ (IFIL34WF,REC=IREC) ITP,ILP,ISP, &
     &(WF4(IR),IR=1,IRTOP)
!
DO IL3 = 1,NL
L3 = IL3 - 1
IREC = 2*((IE3-1)*NLLEED+(IL3-1)) + IS13
READ (IFIL34WF,REC=IREC) ITP,ILP,ISP, &
     &(WF3(IR),IR=1,IRTOP)
!
DO IL2 = 1,NLLEED
L2 = IL2 - 1
IREC = 2*((IE2-1)*NLLEED+(IL2-1)) + IS24
READ (IFILLEED,REC=IREC) ITP,ILP,ISP, &
     &(WF2(IR),IR=1,IRTOP)
!
DO LAM = ABS(L3-L1),(L3+L1),2
IF ( TRIANGLE(L2,LAM,L4) ) THEN
ILAM = LAM + 1
!
DO IR = 1,IRTOP
W1W3R2 = WF1(IR)*WF3(IR) &
     &*R2DRDI(IR,IM)
TL(IR) = W1W3R2*RPW(IR,ILAM)
TG(IR) = W1W3R2/RPW(IR,ILAM+1)
END DO
!
CALL RRADINT_R(IM,TL,SL)
CALL RRADINT_R(IM,TG,SG)
!
! ------------------------------------ add prefactor 1/r**(L+1) and r**L
DO IR = 1,IRTOP
TL(IR) = SL(IR)/RPW(IR,ILAM+1) &
     &+ (SG(IRTOP)-SG(IR))*RPW(IR,ILAM)
END DO
!
DO IR = 1,IRTOP
RINT(IR) = WF2(IR)*WF4(IR)*TL(IR) &
     &*R2DRDI(IR,IM)
END DO
!
CALL RRADINT(IM,RINT,AESINT)
!
MD(IL2,INDIL(IL3,IL4),ILAM,IS13,IS24, &
     &IE3,IE4) &
     &= WIG_3J(DBLE(L1),DBLE(LAM),DBLE(L3) &
     &,0D0,0D0,0D0) &
     &*WIG_3J(DBLE(L2),DBLE(LAM),DBLE(L4), &
     &0D0,0D0,0D0)*AESINT
!
SDD(IL3,IL4,IS13,IS24,IE3,IE4) &
     &= SDD(IL3,IL4,IS13,IS24,IE3,IE4) &
     &+ (DBLE((2*L1+1)*(2*L2+1)) &
     &/DBLE(2*LAM+1)) &
     &*(MD(IL2,INDIL(IL3,IL4),ILAM,IS13, &
     &IS24,IE3,IE4)**2)
!
END IF
!-------------------------------------- triangle l2,lam,l4
END DO
!
END DO
!
SDD(IL3,IL4,IS13,IS24,IE3,IE4) &
     &= FOURPIESQ*SDD(IL3,IL4,IS13,IS24,IE3,IE4)
!
END DO
END DO
!
END DO
!---------------------------------------------------- IE4
END DO
!-------------------------------------------------------- IE3
END DO
END DO
!
!-------------------------------------------------------------------- MD
!
!
!-------------------------------------------------------------------- ME
!---------------------- compared with MD:  interchange indices  3  and 4
!
!
DO IS14 = 1,2
DO IS23 = 1,2
!
DO IE4 = 1,NEME
DO IE3 = 1,NEME
!
IE2 = IE3 + IE4 - 1
!
!
DO IL3 = 1,NL
L3 = IL3 - 1
IREC = 2*((IE3-1)*NLLEED+(IL3-1)) + IS23
READ (IFIL34WF,REC=IREC) ITP,ILP,ISP, &
     &(WF3(IR),IR=1,IRTOP)
!
DO IL4 = 1,NL
L4 = IL4 - 1
IREC = 2*((IE4-1)*NLLEED+(IL4-1)) + IS14
READ (IFIL34WF,REC=IREC) ITP,ILP,ISP, &
     &(WF4(IR),IR=1,IRTOP)
!
DO IL2 = 1,NLLEED
L2 = IL2 - 1
IREC = 2*((IE2-1)*NLLEED+(IL2-1)) + IS23
READ (IFILLEED,REC=IREC) ITP,ILP,ISP, &
     &(WF2(IR),IR=1,IRTOP)
!
DO LAM = ABS(L4-L1),(L4+L1),2
IF ( TRIANGLE(L2,LAM,L3) ) THEN
ILAM = LAM + 1
!
DO IR = 1,IRTOP
W1W4R2 = WF1(IR)*WF4(IR) &
     &*R2DRDI(IR,IM)
TL(IR) = W1W4R2*RPW(IR,ILAM)
TG(IR) = W1W4R2/RPW(IR,ILAM+1)
END DO
!
CALL RRADINT_R(IM,TL,SL)
CALL RRADINT_R(IM,TG,SG)
!
! ------------------------------------ add prefactor 1/r**(L+1) and r**L
DO IR = 1,IRTOP
TL(IR) = SL(IR)/RPW(IR,ILAM+1) &
     &+ (SG(IRTOP)-SG(IR))*RPW(IR,ILAM)
END DO
!
DO IR = 1,IRTOP
RINT(IR) = WF2(IR)*WF3(IR)*TL(IR) &
     &*R2DRDI(IR,IM)
END DO
!
CALL RRADINT(IM,RINT,AESINT)
!
ME(IL2,INDIL(IL4,IL3),ILAM,IS14,IS23, &
     &IE4,IE3) &
     &= WIG_3J(DBLE(L1),DBLE(LAM),DBLE(L4) &
     &,0D0,0D0,0D0) &
     &*WIG_3J(DBLE(L2),DBLE(LAM),DBLE(L3), &
     &0D0,0D0,0D0)*AESINT
!
SEE(IL4,IL3,IS14,IS23,IE4,IE3) &
     &= SEE(IL4,IL3,IS14,IS23,IE4,IE3) &
     &+ (DBLE((2*L1+1)*(2*L2+1)) &
     &/DBLE(2*LAM+1)) &
     &*(ME(IL2,INDIL(IL4,IL3),ILAM,IS14, &
     &IS23,IE4,IE3)**2)
!
END IF
!-------------------------------------- triangle l2,lam,l3
END DO
!
END DO
!
SEE(IL4,IL3,IS14,IS23,IE4,IE3) &
     &= FOURPIESQ*SEE(IL4,IL3,IS14,IS23,IE4,IE3)
!
END DO
END DO
!
END DO
!---------------------------------------------------- IE3
END DO
!-------------------------------------------------------- IE4
!
END DO
END DO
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
DO IS = 1,2
!
DO IE3 = 1,NEME
DO IE4 = 1,NEME
!
DO IL4 = 1,NL
L4 = IL4 - 1
!
DO IL3 = 1,NL
L3 = IL3 - 1
!
DO IL2 = 1,NLLEED
L2 = IL2 - 1
!
DO LAM = ABS(L3-L1),(L3+L1),2
IF ( TRIANGLE(L2,LAM,L4) ) THEN
ILAM = LAM + 1
!
DO LAMP = ABS(L4-L1),(L4+L1),2
IF ( TRIANGLE(L2,LAMP,L3) ) THEN
ILAMP = LAMP + 1
!
MDXME = MD(IL2,INDIL(IL3,IL4),ILAM, &
     &IS,IS,IE3,IE4) &
     &*ME(IL2,INDIL(IL4,IL3),ILAMP,IS, &
     &IS,IE4,IE3)
!
!
SDE(IL3,IL4,IS,IS,IE3,IE4) &
     &= SDE(IL3,IL4,IS,IS,IE3,IE4) &
     &+ DBLE((2*L1+1)*(2*L2+1)) &
     &*DBLE((-1)**(L3+LAMP+L1)) &
     &*WIG_6J_RACAH(DBLE(L3),DBLE(LAMP) &
     &,DBLE(L2),DBLE(L4),DBLE(LAM), &
     &DBLE(L1))*MDXME
!
!
END IF
!-------------------------------------- triangle l2,lamp,l3
END DO
!
END IF
!-------------------------------------- triangle l2,lam,l4
END DO
!
END DO
!
SDE(IL3,IL4,IS,IS,IE3,IE4) &
     &= FOURPIESQ*SDE(IL3,IL4,IS,IS,IE3,IE4)
!
END DO
END DO
!
END DO
!---------------------------------------------------- IE4
END DO
!-------------------------------------------------------- IE3
!
END DO
!
!
!
! ======================================================================
!  GNU OUTPUT D, E, DE and W
!
IF ( OUTGNU ) THEN
CALL RINIT(NLMAX*NLMAX*2*2,WLS)
WRITE (6,*) '  GNUPLOT - input files will be created '
!
DO IS14 = 1,2
DO IS23 = 1,2
DO IL4 = 1,NL
!
DO IL3 = 1,NL
!
FILNAMDEC = 'D'//TXT_L(IL3)//TXT_L(IL4)//TXTS(IS23) &
     &//TXTS(IS14)
OPEN (51,FILE=TRIM(FILNAMDEC))
!
FILNAMDEC = 'E'//TXT_L(IL3)//TXT_L(IL4)//TXTS(IS23) &
     &//TXTS(IS14)
OPEN (52,FILE=TRIM(FILNAMDEC))
!
FILNAMDEC = 'DE'//TXT_L(IL3)//TXT_L(IL4) &
     &//TXTS(IS23)//TXTS(IS14)
OPEN (53,FILE=TRIM(FILNAMDEC))
!
FILNAMDEC = 'W'//TXT_L(IL3)//TXT_L(IL4)//TXTS(IS23) &
     &//TXTS(IS14)
OPEN (54,FILE=TRIM(FILNAMDEC))
!
DO IE4 = 1,NEME
!
E4 = DREAL(EME(IE4))
!
DO IE3 = 1,NEME
!
E3 = DREAL(EME(IE3))
!
WRITE (51,99015) E3,E4, &
     &SDD(IL3,IL4,IS23,IS14,IE3,IE4)
WRITE (52,99015) E3,E4, &
     &SEE(IL3,IL4,IS23,IS14,IE3,IE4)
WRITE (53,99015) E3,E4, &
     &SDE(IL3,IL4,IS23,IS14,IE3,IE4)
!
! ======================================================================
!                      Compute the cross sections W(L3,L4,IS3,IS4,E3,E4)
!
WLS(IL3,IL4,IS23,IS14) &
     &= SDD(IL4,IL3,IS14,IS23,IE4,IE3) &
     &+ SEE(IL3,IL4,IS23,IS14,IE3,IE4)
!
IF ( IS23.EQ.IS14 ) WLS(IL3,IL4,IS23,IS23) &
     &= WLS(IL3,IL4,IS23,IS23) &
     &- 2D0*SDE(IL4,IL3,IS23,IS23,IE4,IE3)
!
!
IF ( WLS(IL3,IL4,IS23,IS14).LT.0D0 ) THEN
WRITE (6,'(A)') &
     &' NEGATIVE AES CROSS-SECTION ? '
WRITE (6,99017) E3,E4,IL3,IL4,IS23,IS14, &
     &WLS(IL3,IL4,IS23,IS14)
END IF
!
WRITE (54,99015) E3,E4,WLS(IL3,IL4,IS23,IS14)
!
!
END DO
!
WRITE (51,99015)
WRITE (52,99015)
WRITE (53,99015)
WRITE (54,99015)
!
!
END DO
!
END DO
END DO
END DO
END DO
!
CLOSE (51)
CLOSE (52)
CLOSE (53)
CLOSE (54)
!
END IF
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
CALL RINIT(NEMAX*(1+NLMAX)*(1+2),IAES)
IF ( CALCLS ) THEN
CALL RINIT((2*NEMAX-1)*NLMAX*NLMAX*2*2,DECIAES)
CALL RINIT(NLMAX*NLMAX*2*2,WLS)
END IF
!
DO IE2 = 1,2*NE - 1
IF ( IE2.LE.NE ) THEN
NEBOT = 1
NEINT = IE2
ELSE IF ( IE2.GT.NE ) THEN
NEBOT = IE2 + 1 - NE
NEINT = NE
END IF
!     iecieciecieciecieciecieciecieciecieciecieciecieciecieciecieciecie
DO IE3 = NEBOT,NEINT
IE4 = IE2 + 1 - IE3
IF ( (IE3.EQ.NEBOT) .OR. (IE3.EQ.NEINT) ) THEN
WGTE3 = DE*TWOPIOVHBAR
ELSE
WGTE3 = 2D0*DE*TWOPIOVHBAR
END IF
E3 = EBOT + (IE3-1)*DE
E4 = EBOT + (IE4-1)*DE
!
!
!----------------------- interpolate SDD, SEE, SDE from coarse ME E-mesh
!----------------------------------------------- to the finer DOS E-mesh
IEME30 = NEME
IEME40 = NEME
DO IEME = 1,NEME
REME = DREAL(EME(IEME))
IF ( (IEME30.EQ.NEME) .AND. (REME.GT.E3) ) &
     &IEME30 = MAX(2,IEME-1)
IF ( (IEME40.EQ.NEME) .AND. (REME.GT.E4) ) &
     &IEME40 = MAX(2,IEME-1)
END DO
IEME30 = MIN(IEME30,NEME-1)
IEME40 = MIN(IEME40,NEME-1)
!
P3 = (E3-DREAL(EME(IEME30)))/DEME
Q4 = (E4-DREAL(EME(IEME40)))/DEME
!
WA = Q4*(Q4-1D0)/2D0
WB = P3*(P3-1D0)/2D0
WC = 1D0 + P3*Q4 - P3**2 - Q4**2
WD = P3*(P3-2D0*Q4+1D0)/2D0
WE = Q4*(Q4-2D0*P3+1D0)/2D0
WF = P3*Q4
!
DO ISB = 1,2
DO ISA = 1,2
DO ILB = 1,NL
DO ILA = 1,NL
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
END DO
END DO
END DO
END DO
!
!----------------------------- CALCLS
IF ( CALCLS ) THEN
DO ILA = 1,NL
DO ILB = 1,NL
DO ISA = 1,2
DO ISB = 1,2
!
WLS(ILA,ILB,ISA,ISB) = TDD(ILA,ILB,ISA,ISB) &
     &+ TEE(ILB,ILA,ISB,ISA)
!
IF ( ISA.EQ.ISB ) WLS(ILA,ILB,ISA,ISA) &
     &= WLS(ILA,ILB,ISA,ISA) &
     &- 2D0*TDE(ILA,ILB,ISA,ISA)
IF ( ABS(WLS(ILA,ILB,ISA,ISB)).LT.1D-14 ) &
     &WLS(ILA,ILB,ISA,ISB) = 0D0
END DO
END DO
END DO
END DO
END IF
!----------------------------- CALCLS
DO IL = 1,NL
DO IS2 = 1,2
!
IL4 = IL
!
DO IL3 = 1,NL
DO IS3 = 1,2
IAES(IE2,IL,IS2) = IAES(IE2,IL,IS2) &
     &+ WGTE3*DOS(IE4,IL4,IS2,IT) &
     &*DOS(IE3,IL3,IS3,IT)*TDD(IL3,IL4,IS3,IS2)
!
END DO
END DO
!
DO IL3 = 1,NL
DO IS3 = 1,2
IAES(IE2,IL,IS2) = IAES(IE2,IL,IS2) &
     &+ WGTE3*DOS(IE4,IL4,IS3,IT) &
     &*DOS(IE3,IL3,IS2,IT)*TEE(IL4,IL3,IS3,IS2)
!
END DO
END DO
!
DO IL3 = 1,NL
IAES(IE2,IL,IS2) = IAES(IE2,IL,IS2) &
     &- 2D0*WGTE3*DOS(IE4,IL4,IS2,IT) &
     &*DOS(IE3,IL3,IS2,IT) &
     &*TDE(IL3,IL4,IS2,IS2)
!
END DO
!
END DO
END DO
!
!----------------------------- CALCLS
IF ( CALCLS ) THEN
DO IL = 1,NL
DO ILP = 1,NL
DO IS = 1,2
DO ISP = 1,2
DECIAES(IE2,IL,ILP,IS,ISP) &
     &= DECIAES(IE2,IL,ILP,IS,ISP) &
     &+ WGTE3*DOS(IE3,IL,IS,IT) &
     &*DOS(IE4,ILP,ISP,IT)*WLS(IL,ILP,IS,ISP)
END DO
END DO
END DO
END DO
END IF
!----------------------------- CALCLS
END DO
END DO
!
! ======================================================================
!                            fill up arrays
DO IE2 = 1,2*NE - 1
DO IL = 1,NL
DO IS = 1,2
IAES(IE2,0,IS) = IAES(IE2,0,IS) + IAES(IE2,IL,IS)
END DO
IAES(IE2,IL,0) = IAES(IE2,IL,1) + IAES(IE2,IL,2)
END DO
IAES(IE2,0,0) = IAES(IE2,0,1) + IAES(IE2,0,2)
END DO
!
! ======================================================================
!                            write spectrum
! the onset corresponds to EFIN-EFERMI = EFERMI-E1
!
!
EONSET = 2.D0*EFERMI - E1
DO IE = 1,2*NE - 1
EFIN = (2.D0*EBOT-E1+(IE-1)*DE) - EONSET
WRITE (7,'(30E12.5)') EFIN*RY_EV,(IAES(IE,0,IS),IS=0,2), &
     &((IAES(IE,IL,IS),IL=1,NL),IS=0,2)
!bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb BUILDBOT
IF ( WRBUILDBOT .AND. IE.LE.3 ) WRITE (IFILBUILDBOT,99019) &
     &TRIM(ROUTINE),IT,IE,EFIN*RY_EV,(IAES(IE,0,IS),IS=0,2), &
     &((IAES(IE,IL,IS),IL=1,NL),IS=0,2)
!bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb BUILDBOT
END DO
CLOSE (7)
!
!
IF ( CALCLS ) THEN
WRITE (6,*) '  Output of (l,s)-decomposed spectra '
!
DO IL3 = 1,NL
DO IL4 = 1,NL
FILNAMDEC = FILNAM(1:LFN+4)//'.'//TXT_L(IL3)//TXT_L(IL4)
OPEN (UNIT=7,FILE=TRIM(FILNAMDEC))
!
CALL WRHEAD(7,FILNAMDEC,'NRAESDEC  ',NE)
!
NTXRSGRP = 1
WRITE (7,99016) 'NTXRSGRP  ',NTXRSGRP
WRITE (7,99018) 'SPECTRUM  ',TRIM(SPEC)//'_'//TXT_L(IL3) &
     &//TXT_L(IL4)
WRITE (7,99016) 'IT        ',IT
WRITE (7,99016) 'NCXRAY    ',NCXRAY(IT)
WRITE (7,99016) 'LCXRAY    ',LCXRAY(IT)
WRITE (7,99009) NCST,(NKPCOR(ICST),ICST=1,NCST)
WRITE (7,99010)
E1 = -1D+10
DO JCST = 1,NCST
IF ( ECOR(JCST).GT.E1 ) THEN
E1 = ECOR(JCST)
ICST = JCST
END IF
END DO
WRITE (7,99011) ICST,NCXRAY(IT),LCXRAY(IT),KAPCOR(ICST), &
     &(2*MM05COR(ICST)+1),IKMCOR(ICST,1), &
     &XNORM(1),ECOR(ICST),ECOR(ICST)*RY_EV, &
     &SZCOR(ICST),IZERO(ICST)
IF ( NKPCOR(ICST).EQ.2 ) WRITE (7,99012) IKMCOR(ICST,2), &
     &XNORM(2)
!
DO IE3 = 1,2*NE - 1
EFIN = (2.D0*EBOT-E1+DBLE(IE3-1)*DE) - EONSET
WRITE (7,'(30E12.5)') EFIN*RY_EV, &
     &((DECIAES(IE3,IL3,IL4,IS1,IS2), &
     &IS1=1,2),IS2=1,2)
END DO
CLOSE (7)
!
END DO
END DO
END IF
!
DEALLOCATE (IAES,CINT,WRCA,RINT,MD,ME,SG,TG,SL,TL,WF1,WF2)
DEALLOCATE (WF4,SDD,SDE,DECIAES,SEE,TDD,TDE,TEE,DOS,WLS)
DEALLOCATE (RPW,BS,VS,WF3)
!
CALL STOP_REGULAR(ROUTINE,'AES calculation done')
!
99001 FORMAT (' ',//,10X,62('*'),/,10X,'*',60X,'*',/,10X, &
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
99002 FORMAT (A,/,A,/,5X,'NQ=',I3,'  NT=',I3,'  NS=',I3,'  NE=',I3,/,5X, &
     &'IREL=',I3,'  EFERMI=',F7.4,/,A)
99003 FORMAT (10X,A80)
99004 FORMAT (10X,I10)
99005 FORMAT (10X,F10.5)
99006 FORMAT (8E10.4,:,/,(10X,7E10.4))
99007 FORMAT (' DOS:  number of energies read in  NE=',I3,/, &
     &'       from   E(1)  =',F8.3,' Ry    (',F8.3,' eV)',/, &
     &'       to     E(NE) =',F8.3,' Ry    (',F8.3,' eV)',/, &
     &'       with   DE    =',F8.3,' Ry    (',F8.3,' eV)')
99008 FORMAT (/,4X,' CORE QUANTUM-NUMBERS  FOR  IT=',I2,':   N=',I2, &
     &'  L=',I2,/)
99009 FORMAT (//,' CORE STATES :',//,' NCST:  ',I4,/,' NKPCOR:',20I4)
99010 FORMAT (/,' ICST  N   L  KAP  MUE  IKM     NORM   ', &
     &'     E(Ry)       E(eV)    <SIGMA_z>  I0')
99011 FORMAT (5I4,'/2',I4,F12.6,F12.4,F12.3,F12.4,I5)
99012 FORMAT (22X,I4,F12.6)
99013 FORMAT (' ME:   IS=',I2,' wave functions calculated for NEME=',I3, &
     &' energies')
99014 FORMAT (' ME:   from   EMIN   =',F8.3,' Ry    (',F8.3,' eV)',/, &
     &'       to     EMAX   =',F8.3,' Ry    (',F8.3,' eV)',/, &
     &'       with   DEME   =',F8.3,' Ry    (',F8.3,' eV)',/, &
     &'              DEBOT1 =',F8.3,' Ry    (',F8.3,' eV)',/, &
     &'       and    DEF1   =',F8.3,' Ry    (',F8.3,' eV)')
99015 FORMAT (2(F7.4,1x),E12.5)
99016 FORMAT (A10,I10)
99017 FORMAT (' E3 = ',F8.3,' E4 = ',F8.3,' IL3 = ',I2,' IL4 = ',I2, &
     &' IS3 = ',I2,' IS4 = ',I2,/, &
     &'              W(LS,L''S'') = ',F16.10,/, &
     &' *************************************************')
99018 FORMAT (A10,A)
99019 FORMAT ('# BUILDBOT: ',A,': AES intensity for IT =',I5,/,'#',10X, &
     &'energy  IE =',I5,' EFIN = ',2F10.6,/,(1PE22.14))
END
