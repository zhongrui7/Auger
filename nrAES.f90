!*==nraes.f   processed by SPAG 8.04RB 10:05 10 Dec 2024
subroutine nraes(tsst,msst,ssst,mezz,mezj,gcor,fcor,ecor,szcor, &
        &kapcor,mm05cor,nkpcor,ikmcor,izero,itxray,bcor, &
        &bcors,ncstmax)
    !   ********************************************************************
    !   *                                                                  *
    !   *       calculation of  spin-resolved  NR-CVV-AES - spectra        *
    !   *                                                                  *
    !   *                                                                  *
    !   * NOTE: NL, NLT, VT and BT  in  MODULES  temporarily overwritten   *
    !   *                                                                  *
    !   ********************************************************************
    !
    use mod_files,only:iprint
    use mod_energy,only:etab,nemax,emax,efermi
    use mod_rmesh,only:r,nrmax,jrws,r2drdi
    use mod_calcmode,only:irel
    use mod_sites,only:nq
    use mod_angmom,only:txt_l,nmemax,nkmmax,nlmax,nl,nspin
    use mod_files,only:datset,info,system,ldatset,ifilcbwf, &
        &ifilbuildbot,wrbuildbot,reclngwf
    use mod_types,only:ntmax,lcxray,ncxray,bt,vt,imt,nt,txt_t,nlt
    use mod_constants,only:ry_ev,pi
    implicit none
    !
    ! PARAMETER definitions rewritten by SPAG
    !
    character(len=40) routine
    parameter (routine='NRAES')
    integer nememax
    parameter (nememax=20)
    double precision twopiovhbar,fourpie,fourpiesq
    parameter (twopiovhbar=2D0*pi,fourpie=4D0*pi**2*2D0, &
        &fourpiesq=fourpie**2)
    !
    ! Dummy argument declarations rewritten by SPAG
    !
    integer itxray,ncstmax
    double precision bcor(ntmax),bcors(ntmax),ecor(ncstmax), &
        &fcor(nrmax,2,ncstmax),gcor(nrmax,2,ncstmax),szcor(ncstmax)
    integer ikmcor(ncstmax,2),izero(ncstmax),kapcor(ncstmax), &
        &mm05cor(ncstmax),nkpcor(ncstmax)
    complex(kind=8) mezj(nkmmax,nkmmax,ntmax,nmemax), &
        &mezz(nkmmax,nkmmax,ntmax,nmemax), &
        &msst(nkmmax,nkmmax,ntmax),ssst(nkmmax,nkmmax,ntmax), &
        &tsst(nkmmax,nkmmax,ntmax)
    !
    ! Local variable declarations rewritten by SPAG
    !
    double precision aesint,bs(:,:),bt0(:,:),de,debot1,deciaes(:,:,:,:,:),def1, &
        &del,deme,dos(:,:,:,:),e1,e3,e4,ebot,efin,eonset,header, &
        &iaes(:,:,:),md(:,:,:,:,:,:,:),mdxme,me(:,:,:,:,:,:,:),p3, &
        &q4,reme,rint(:),rnorm,rpw(:,:),rsum,sdd(:,:,:,:,:,:), &
        &sde(:,:,:,:,:,:),see(:,:,:,:,:,:),sg(:),signis,sl(:), &
        &tdd(:,:,:,:),tde(:,:,:,:),tee(:,:,:,:),tg(:),tl(:),vgl, &
        &vs(:,:),vt0(:,:),w1w3r2,w1w4r2,wa,wb,wc,wd,we,wf,wf1(:), &
        &wf2(:),wf3(:),wf4(:),wgte3,wls(:,:,:,:),xnorm(2)
    logical calcls,fnd,outgnu
    complex(kind=8) cdum1,cint(:),cnorm,ctgdel,edos,eme(nememax),eryd,p, &
        &wrca(:,:,:)
    character(len=2) cl
    character(len=80) filnam,filnamdec,spec
    integer i,ia_err,icst,ie,ie2,ie3,ie4,ieme,ieme30,ieme40,ifil, &
        &ifil34wf,ifilleed,il,il2,il3,il4,ila,ilam,ilamp,ilb,ilm, &
        &ilp,im,iqp,ir,irec,irelin,irtop,is,is1,is13,is14,is2,is23, &
        &is24,is3,isa,isb,isp,it,itp,jcst,js,k,kgt,l1,l2,l3,l4,lam, &
        &lamp,lfn,lp,n,ncst,ne,nebot,neint,neme,nl0,nlleed,nlp, &
        &nlt0(:),nltleed(:),nsolp,ntxrsgrp
    integer indil
    character(len=6) int_to_str6
    character(len=1) shell(5),txts(2)
    character(len=3) str3,subsh(0:4),subshp(0:4)
    logical triangle
    double precision wig_3j,wig_6j_racah
    external core,cradint,input_find_section,nrssite,rinit,rradint, &
        &rradint_r,rveccop,section_find_keyword, &
        &section_get_core_level_info,section_set_integer, &
        &stop_message,stop_regular,wrhead
    !
    ! End of declarations rewritten by SPAG
    !
    allocatable iaes,cint,wrca,rint,md,me,sg,tg,sl,tl,wf1,wf2,wf3
    allocatable wf4,sdd,sde,deciaes,see,tdd,tde,tee,dos,wls
    allocatable rpw,bs,vs,vt0,bt0
    allocatable nltleed,nlt0
    !
    data shell/'K','L','M','N','O'/
    data subsh/'1  ','2,3','4,5','6,7','8,9'/
    data subshp/'1  ','23 ','45 ','67 ','89 '/
    data txts/'U','D'/
    !
    triangle(l1,l2,l3) = (l1.ge.abs(l3-l2)) .and. (l1.le.(l3+l2)) &
        &.and. (mod((l1+l2+l3),2).eq.0)
    !
    indil(il3,il4) = il3 + nlmax*(il4-1)
    !
    allocate (bt0(nrmax,ntmax),bs(nrmax,ntmax))
    allocate (vt0(nrmax,ntmax),vs(nrmax,ntmax))
    allocate (iaes(2*nemax-1,0:nlmax,0:2),cint(nrmax))
    allocate (wrca(nrmax,2,2),rint(nrmax))
    allocate (md(nlmax,nlmax**2,2*nlmax,2,2,nememax,nememax))
    allocate (me(nlmax,nlmax**2,2*nlmax,2,2,nememax,nememax))
    !
    allocate (sg(nrmax),tg(nrmax),sl(nrmax),tl(nrmax))
    allocate (wf1(nrmax),wf2(nrmax),wf3(nrmax),wf4(nrmax))
    allocate (sdd(nlmax,nlmax,2,2,nememax,nememax))
    allocate (sde(nlmax,nlmax,2,2,nememax,nememax))
    allocate (deciaes(2*nemax-1,nlmax,nlmax,2,2))
    allocate (see(nlmax,nlmax,2,2,nememax,nememax))
    allocate (tdd(nlmax,nlmax,2,2),tde(nlmax,nlmax,2,2))
    allocate (tee(nlmax,nlmax,2,2),dos(nemax,nlmax,2,ntmax))
    allocate (wls(nlmax,nlmax,2,2))
    allocate (nlt0(ntmax),nltleed(ntmax))
    allocate (rpw(nrmax,2*nlmax),stat=ia_err)
    if ( ia_err.ne.0 ) call stop_message(routine,'ALLOC: NLTLEED')
    !
    neme = min(nememax,20)
    !
    ifilleed = 85
    open (unit=ifilleed,status='SCRATCH',form='UNFORMATTED', &
        &access='DIRECT',recl=reclngwf)
    ifil34wf = 86
    open (unit=ifil34wf,status='SCRATCH',form='UNFORMATTED', &
        &access='DIRECT',recl=reclngwf)
    open (unit=ifilcbwf,status='SCRATCH',form='UNFORMATTED', &
        &access='DIRECT',recl=reclngwf)
    !
    ! ======================================================================
    write (6,99001)
    !
    call input_find_section('TASK',1)
    !
    call section_set_integer('IT',itxray,1,0)
    it = itxray
    !
    call section_get_core_level_info(cl,ncxray(it),lcxray(it))
    !
    im = imt(it)
    irtop = jrws(im)
    !
    do ir = 1,nrmax
        rpw(ir,1) = r(ir,im)
        do il = 2,2*nlmax
            rpw(ir,il) = rpw(ir,il-1)*r(ir,im)
        end do
    end do
    !
    if ( ldatset.ne.0 ) then
        filnam = trim(datset)//'.'//trim(txt_t(it))//'.'
    else
        filnam = trim(txt_t(it))//'.'
    end if
    !
    filnam = trim(filnam)//shell(ncxray(it))
    spec = '  '//shell(ncxray(it))
    !
    if ( ncxray(it).ne.1 ) then
        spec = trim(spec)//subsh(lcxray(it))
        filnam = trim(filnam)//subshp(lcxray(it))
    end if
    lfn = len_trim(filnam)
    !
    filnam = trim(filnam)//'.aes'
    spec = trim(spec)//' - NR-AES spectrum of '//txt_t(it)//' in  '// &
        &trim(system)
    !
    open (unit=7,file=trim(filnam))
    write (6,'(10X,A,A,/)') 'SPEC-FILE :  ',filnam
    !
    write (6,'(A)') spec
    write (6,99008) it,ncxray(it),lcxray(it)
    !
    !-----------------------------------------------------------------------
    !
    calcls = .false.
    call section_find_keyword('CALCLS',fnd)
    if ( fnd ) calcls = .true.
    !
    outgnu = .false.
    call section_find_keyword('OUTGNU',fnd)
    if ( fnd ) outgnu = .true.
    !
    write (6,*)
    write (6,'(10X,A)') '********************************************'
    write (6,'(10x,a,L2)') 'GNUPLOT files output                 = ', &
        &outgnu
    write (6,'(10X,A,L2)') '(l,s) - resolved spectra calculation = ', &
        &calcls
    write (6,'(10X,A)') '********************************************'
    write (6,*)
    !
    rewind 10
    do i = 1,6
        read (10,99003)
    end do
    read (10,99004) ne
    !
    call wrhead(7,filnam,'NRAES      ',ne)
    !
    if ( irel.gt.1 ) call stop_message(routine,'IREL.GT.1')
    !
    ntxrsgrp = 1
    write (7,99016) 'NTXRSGRP  ',ntxrsgrp
    write (7,99018) 'SPECTRUM  ',trim(spec)
    write (7,99016) 'IT        ',it
    write (7,99016) 'NCXRAY    ',ncxray(it)
    write (7,99016) 'LCXRAY    ',lcxray(it)
    !
    ! ======================================================================
    !                                                               read DOS
    !
    rewind 10
    write (6,'(/,5X,A)') 'reading spin-polarized DOS from file 10'
    !
    read (10,99003)
    read (10,99003) header
    read (10,99003) system
    read (10,99004) nq
    read (10,99004) nt
    read (10,99004)
    read (10,99004) ne
    read (10,99004) irelin
    read (10,99005) efin
    read (10,99003) info
    read (10,99003)
    !
    write (6,99002) header,system,nq,nt,nspin,ne,irelin,efin,info
    !
    ! ----------------------------------------------------------------------
    read (10,99003)
    do iqp = 1,nq
        read (10,99003)
    end do
    ! ----------------------------------------------------------------------
    read (10,99003)
    do itp = 1,nt
        read (10,99003)
    end do
    !
    read (10,99003)
    !
    do ie = 1,ne
        !
        read (10,99006) edos, &
            &(((dos(ie,il,is,itp),il=1,nl),is=1,2),itp=1,nt)
        etab(ie,1) = edos
    end do
    !
    de = dreal(etab(2,1)-etab(1,1))
    !
    write (6,99007) ne,dreal(etab(1,1)),dreal(etab(1,1))*ry_ev, &
        &dreal(etab(ne,1)),dreal(etab(ne,1))*ry_ev,de, &
        &de*ry_ev
    !
    !
    ebot = dreal(etab(1,1))
    emax = efermi
    deme = (emax-ebot)/dble(neme-1)
    !
    ! ======================================================================
    !                                                     prepare core state
    ncst = 4*lcxray(it) + 2
    !
    if ( ncst.gt.ncstmax ) &
        &call stop_message(routine,'LCXRAY='//int_to_str6(lcxray(it)) &
        &//'   too large for NCSTMAX='//int_to_str6(ncstmax))
    !
    call core(iprint,gcor,fcor,ecor,szcor,kapcor,mm05cor,nkpcor, &
        &ikmcor,izero,itxray,bcor,bcors,ncstmax)
    !
    do ifil = 6,7
        write (ifil,99009) ncst,(nkpcor(icst),icst=1,ncst)
        write (ifil,99010)
    end do
    !
    e1 = -1D+10
    do jcst = 1,ncst
        if ( ecor(jcst).gt.e1 ) then
            e1 = ecor(jcst)
            icst = jcst
        end if
    end do
    !
    def1 = efermi - e1
    !
    debot1 = ebot - e1
    !
    vgl = 0D0
    do k = 1,nkpcor(icst)
        do n = 1,jrws(im)
            rint(n) = r2drdi(n,im)*(gcor(n,k,icst)**2+fcor(n,k,icst)**2)
        end do
        call rradint(im,rint,xnorm(k))
        if ( xnorm(k).gt.vgl ) kgt = k
    end do
    !
    do ir = 1,irtop
        rint(ir) = r2drdi(ir,im)*gcor(ir,kgt,icst)**2
    end do
    !
    call rradint(im,rint,rsum)
    !
    rnorm = 1D0/sqrt(rsum)
    !
    do ir = 1,irtop
        wf1(ir) = gcor(ir,kgt,icst)*rnorm
    end do
    !
    do ifil = 6,7
        write (ifil,99011) icst,ncxray(it),lcxray(it),kapcor(icst), &
            &(2*mm05cor(icst)+1),ikmcor(icst,1),xnorm(1), &
            &ecor(icst),ecor(icst)*ry_ev,szcor(icst), &
            &izero(icst)
        if ( nkpcor(icst).eq.2 ) write (ifil,99012) ikmcor(icst,2), &
            &xnorm(2)
    end do
    !
    write (6,*) ' CORE :',icst,kgt,rnorm,e1,def1,debot1
    !
    ! ======================================================================
    !                                set up energy table for matrix elements
    !                          calculate and store normalized wave functions
    !
    !LLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLLL
    ! ----------------------------- increase angular momentum expansion by 1
    ! --------------------- to deal with final states with l_fin = l_ini + 1
    nlleed = nl + 1
    nl0 = nl
    if ( nlleed.gt.nlmax ) call stop_message(routine,'NLLEED > NLMAX')
    !
    nltleed(it) = nlt(it) + 1
    nlt0(it) = nlt(it)
    !
    call rveccop(nrmax*nt,vt,vt0)
    call rveccop(nrmax*nt,bt,bt0)
    !
    vs(:,:) = 0.0D0
    bs(:,:) = 0.0D0
    !
    !-------------------------------------------------------------------- IS
    do is = 1,2
        !
        signis = 2.0D0*(dble(is)-1.5D0)
        do ir = 1,irtop
            vs(ir,it) = vt(ir,it) - signis*bt(ir,it)
            bs(ir,it) = 0D0
        end do
        !
        !-------------------------------------------------------------------- IE
        do ie = 1,neme
            !
            eme(ie) = ebot + deme*dble(ie-1)
            !
            !----------------------------------------- deal with states close the EF
            eryd = eme(ie)
            !
            p = sqrt(eryd)
            !
            nl = nlleed
            nlt(it) = nltleed(it)
            call rveccop(nrmax*nt,vs,vt)
            call rveccop(nrmax*nt,bs,bt)
            !
            irel = 0
            call nrssite(1,0,ifilcbwf,eryd,p,iprint,tsst,msst,ssst,mezz, &
                &mezj)
            !
            nl = nl0
            nlt(it) = nlt0(it)
            call rveccop(nrmax*nt,vt0,vt)
            call rveccop(nrmax*nt,bt0,bt)
            !
            do il = 1,nlleed
                read (ifilcbwf,rec=il+(it-1)*nlleed) itp,lp,nlp,nsolp, &
                    &str3,((wrca(ir,1,1),ir=1,irtop),js=1,nsolp)
                !
                if ( str3.ne.'NRR' .or. it.ne.itp ) then
                    write (6,*) '##### ITP,LP,NLP:',itp,lp,nlp,nsolp,str3, &
                        &wrca(1,1,1)
                    call stop_message(routine,'TROUBLE reading WF')
                end if
                !
                do n = 1,jrws(im)
                    cint(n) = r2drdi(n,im)*wrca(n,1,1)**2
                end do
                !
                call cradint(im,cint,cdum1)
                !
                cnorm = 1.0D0/cdum1
                !
                irec = 2*((ie-1)*nlleed+(il-1)) + is
                write (ifil34wf,rec=irec) it,il,is, &
                    &(dreal(wrca(ir,1,1)*cnorm),ir=1,irtop)
            end do
        end do
        !
        do ie3 = 1,neme
            do ie4 = 1,neme
                ie2 = ie3 + ie4 - 1
                eryd = ebot + deme*dble(ie2-1) + debot1
                !----------------------------------------------- deal with LEED - states
                !            ERYD = DREAL( EME(IE) + DEBOT1 )
                !
                p = sqrt(eryd)
                !
                nl = nlleed
                nlt(it) = nltleed(it)
                call rveccop(nrmax*nt,vs,vt)
                call rveccop(nrmax*nt,bs,bt)
                !
                irel = 0
                call nrssite(1,0,ifilcbwf,eryd,p,iprint,tsst,msst,ssst, &
                    &mezz,mezj)
                !
                nl = nl0
                nlt(it) = nlt0(it)
                call rveccop(nrmax*nt,vt0,vt)
                call rveccop(nrmax*nt,bt0,bt)
                !
                do il = 1,nlleed
                    read (ifilcbwf,rec=il+(it-1)*nlleed) itp,lp,nlp,nsolp, &
                        &str3,((wrca(ir,1,1),ir=1,irtop),js=1,nsolp)
                    !
                    ilm = il**2
                    ctgdel = -1D0/(p*tsst(ilm,ilm,it)) + dcmplx(0D0,1D0)
                    del = atan(1D0/dreal(ctgdel))
                    cnorm = tsst(ilm,ilm,it)*cdexp(-dcmplx(0D0,del))
                    !
                    irec = 2*((ie2-1)*nlleed+(il-1)) + is
                    write (ifilleed,rec=irec) it,il,is, &
                        &(dreal(wrca(ir,1,1)*cnorm),ir=1,irtop)
                end do
                !
            end do
        end do
        !
        !-------------------------------------------------------------------- IE
        write (6,99013) is,neme
        !
    end do
    !
    !-------------------------------------------------------------------- IS
    !
    write (6,99014) ebot,ebot*ry_ev,emax,emax*ry_ev,deme,deme*ry_ev, &
        &debot1,debot1*ry_ev,def1,def1*ry_ev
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
    call rinit(nlmax*nlmax*nlmax*2*nlmax*2*2*nememax*nememax,md)
    call rinit(nlmax*nlmax*nlmax*2*nlmax*2*2*nememax*nememax,me)
    call rinit(nlmax*nlmax*2*2*nememax*nememax,sdd)
    call rinit(nlmax*nlmax*2*2*nememax*nememax,see)
    call rinit(nlmax*nlmax*2*2*nememax*nememax,sde)
    !
    l1 = lcxray(it)
    !
    !-------------------------------------------------------------------- MD
    !
    do is13 = 1,2
        do is24 = 1,2
            !
            do ie3 = 1,neme
                do ie4 = 1,neme
                    ie2 = ie3 + ie4 - 1
                    !
                    do il4 = 1,nl
                        l4 = il4 - 1
                        irec = 2*((ie4-1)*nlleed+(il4-1)) + is24
                        read (ifil34wf,rec=irec) itp,ilp,isp, &
                            &(wf4(ir),ir=1,irtop)
                        !
                        do il3 = 1,nl
                            l3 = il3 - 1
                            irec = 2*((ie3-1)*nlleed+(il3-1)) + is13
                            read (ifil34wf,rec=irec) itp,ilp,isp, &
                                &(wf3(ir),ir=1,irtop)
                            !
                            do il2 = 1,nlleed
                                l2 = il2 - 1
                                irec = 2*((ie2-1)*nlleed+(il2-1)) + is24
                                read (ifilleed,rec=irec) itp,ilp,isp, &
                                    &(wf2(ir),ir=1,irtop)
                                !
                                do lam = abs(l3-l1),(l3+l1),2
                                    if ( triangle(l2,lam,l4) ) then
                                        ilam = lam + 1
                                        !
                                        do ir = 1,irtop
                                            w1w3r2 = wf1(ir)*wf3(ir) &
                                                &*r2drdi(ir,im)
                                            tl(ir) = w1w3r2*rpw(ir,ilam)
                                            tg(ir) = w1w3r2/rpw(ir,ilam+1)
                                        end do
                                        !
                                        call rradint_r(im,tl,sl)
                                        call rradint_r(im,tg,sg)
                                        !
                                        ! ------------------------------------ add prefactor 1/r**(L+1) and r**L
                                        do ir = 1,irtop
                                            tl(ir) = sl(ir)/rpw(ir,ilam+1) &
                                                &+ (sg(irtop)-sg(ir))*rpw(ir,ilam)
                                        end do
                                        !
                                        do ir = 1,irtop
                                            rint(ir) = wf2(ir)*wf4(ir)*tl(ir) &
                                                &*r2drdi(ir,im)
                                        end do
                                        !
                                        call rradint(im,rint,aesint)
                                        !
                                        md(il2,indil(il3,il4),ilam,is13,is24, &
                                            &ie3,ie4) &
                                            &= wig_3j(dble(l1),dble(lam),dble(l3) &
                                            &,0D0,0D0,0D0) &
                                            &*wig_3j(dble(l2),dble(lam),dble(l4), &
                                            &0D0,0D0,0D0)*aesint
                                        !
                                        sdd(il3,il4,is13,is24,ie3,ie4) &
                                            &= sdd(il3,il4,is13,is24,ie3,ie4) &
                                            &+ (dble((2*l1+1)*(2*l2+1)) &
                                            &/dble(2*lam+1)) &
                                            &*(md(il2,indil(il3,il4),ilam,is13, &
                                            &is24,ie3,ie4)**2)
                                        !
                                    end if
                                    !-------------------------------------- triangle l2,lam,l4
                                end do
                                !
                            end do
                            !
                            sdd(il3,il4,is13,is24,ie3,ie4) &
                                &= fourpiesq*sdd(il3,il4,is13,is24,ie3,ie4)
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
    do is14 = 1,2
        do is23 = 1,2
            !
            do ie4 = 1,neme
                do ie3 = 1,neme
                    !
                    ie2 = ie3 + ie4 - 1
                    !
                    !
                    do il3 = 1,nl
                        l3 = il3 - 1
                        irec = 2*((ie3-1)*nlleed+(il3-1)) + is23
                        read (ifil34wf,rec=irec) itp,ilp,isp, &
                            &(wf3(ir),ir=1,irtop)
                        !
                        do il4 = 1,nl
                            l4 = il4 - 1
                            irec = 2*((ie4-1)*nlleed+(il4-1)) + is14
                            read (ifil34wf,rec=irec) itp,ilp,isp, &
                                &(wf4(ir),ir=1,irtop)
                            !
                            do il2 = 1,nlleed
                                l2 = il2 - 1
                                irec = 2*((ie2-1)*nlleed+(il2-1)) + is23
                                read (ifilleed,rec=irec) itp,ilp,isp, &
                                    &(wf2(ir),ir=1,irtop)
                                !
                                do lam = abs(l4-l1),(l4+l1),2
                                    if ( triangle(l2,lam,l3) ) then
                                        ilam = lam + 1
                                        !
                                        do ir = 1,irtop
                                            w1w4r2 = wf1(ir)*wf4(ir) &
                                                &*r2drdi(ir,im)
                                            tl(ir) = w1w4r2*rpw(ir,ilam)
                                            tg(ir) = w1w4r2/rpw(ir,ilam+1)
                                        end do
                                        !
                                        call rradint_r(im,tl,sl)
                                        call rradint_r(im,tg,sg)
                                        !
                                        ! ------------------------------------ add prefactor 1/r**(L+1) and r**L
                                        do ir = 1,irtop
                                            tl(ir) = sl(ir)/rpw(ir,ilam+1) &
                                                &+ (sg(irtop)-sg(ir))*rpw(ir,ilam)
                                        end do
                                        !
                                        do ir = 1,irtop
                                            rint(ir) = wf2(ir)*wf3(ir)*tl(ir) &
                                                &*r2drdi(ir,im)
                                        end do
                                        !
                                        call rradint(im,rint,aesint)
                                        !
                                        me(il2,indil(il4,il3),ilam,is14,is23, &
                                            &ie4,ie3) &
                                            &= wig_3j(dble(l1),dble(lam),dble(l4) &
                                            &,0D0,0D0,0D0) &
                                            &*wig_3j(dble(l2),dble(lam),dble(l3), &
                                            &0D0,0D0,0D0)*aesint
                                        !
                                        see(il4,il3,is14,is23,ie4,ie3) &
                                            &= see(il4,il3,is14,is23,ie4,ie3) &
                                            &+ (dble((2*l1+1)*(2*l2+1)) &
                                            &/dble(2*lam+1)) &
                                            &*(me(il2,indil(il4,il3),ilam,is14, &
                                            &is23,ie4,ie3)**2)
                                        !
                                    end if
                                    !-------------------------------------- triangle l2,lam,l3
                                end do
                                !
                            end do
                            !
                            see(il4,il3,is14,is23,ie4,ie3) &
                                &= fourpiesq*see(il4,il3,is14,is23,ie4,ie3)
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
    l1 = lcxray(it)
    !
    !------------------------------------------------------------------- SDE
    do is = 1,2
        !
        do ie3 = 1,neme
            do ie4 = 1,neme
                !
                do il4 = 1,nl
                    l4 = il4 - 1
                    !
                    do il3 = 1,nl
                        l3 = il3 - 1
                        !
                        do il2 = 1,nlleed
                            l2 = il2 - 1
                            !
                            do lam = abs(l3-l1),(l3+l1),2
                                if ( triangle(l2,lam,l4) ) then
                                    ilam = lam + 1
                                    !
                                    do lamp = abs(l4-l1),(l4+l1),2
                                        if ( triangle(l2,lamp,l3) ) then
                                            ilamp = lamp + 1
                                            !
                                            mdxme = md(il2,indil(il3,il4),ilam, &
                                                &is,is,ie3,ie4) &
                                                &*me(il2,indil(il4,il3),ilamp,is, &
                                                &is,ie4,ie3)
                                            !
                                            !
                                            sde(il3,il4,is,is,ie3,ie4) &
                                                &= sde(il3,il4,is,is,ie3,ie4) &
                                                &+ dble((2*l1+1)*(2*l2+1)) &
                                                &*dble((-1)**(l3+lamp+l1)) &
                                                &*wig_6j_racah(dble(l3),dble(lamp) &
                                                &,dble(l2),dble(l4),dble(lam), &
                                                &dble(l1))*mdxme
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
                        sde(il3,il4,is,is,ie3,ie4) &
                            &= fourpiesq*sde(il3,il4,is,is,ie3,ie4)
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
    if ( outgnu ) then
        call rinit(nlmax*nlmax*2*2,wls)
        write (6,*) '  GNUPLOT - input files will be created '
        !
        do is14 = 1,2
            do is23 = 1,2
                do il4 = 1,nl
                    !
                    do il3 = 1,nl
                        !
                        filnamdec = 'D'//txt_l(il3)//txt_l(il4)//txts(is23) &
                            &//txts(is14)
                        open (51,file=trim(filnamdec))
                        !
                        filnamdec = 'E'//txt_l(il3)//txt_l(il4)//txts(is23) &
                            &//txts(is14)
                        open (52,file=trim(filnamdec))
                        !
                        filnamdec = 'DE'//txt_l(il3)//txt_l(il4) &
                            &//txts(is23)//txts(is14)
                        open (53,file=trim(filnamdec))
                        !
                        filnamdec = 'W'//txt_l(il3)//txt_l(il4)//txts(is23) &
                            &//txts(is14)
                        open (54,file=trim(filnamdec))
                        !
                        do ie4 = 1,neme
                            !
                            e4 = dreal(eme(ie4))
                            !
                            do ie3 = 1,neme
                                !
                                e3 = dreal(eme(ie3))
                                !
                                write (51,99015) e3,e4, &
                                    &sdd(il3,il4,is23,is14,ie3,ie4)
                                write (52,99015) e3,e4, &
                                    &see(il3,il4,is23,is14,ie3,ie4)
                                write (53,99015) e3,e4, &
                                    &sde(il3,il4,is23,is14,ie3,ie4)
                                !
                                ! ======================================================================
                                !                      Compute the cross sections W(L3,L4,IS3,IS4,E3,E4)
                                !
                                wls(il3,il4,is23,is14) &
                                    &= sdd(il4,il3,is14,is23,ie4,ie3) &
                                    &+ see(il3,il4,is23,is14,ie3,ie4)
                                !
                                if ( is23.eq.is14 ) wls(il3,il4,is23,is23) &
                                    &= wls(il3,il4,is23,is23) &
                                    &- 2D0*sde(il4,il3,is23,is23,ie4,ie3)
                                !
                                !
                                if ( wls(il3,il4,is23,is14).lt.0D0 ) then
                                    write (6,'(A)') &
                                        &' NEGATIVE AES CROSS-SECTION ? '
                                    write (6,99017) e3,e4,il3,il4,is23,is14, &
                                        &wls(il3,il4,is23,is14)
                                end if
                                !
                                write (54,99015) e3,e4,wls(il3,il4,is23,is14)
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
    call rinit(nemax*(1+nlmax)*(1+2),iaes)
    if ( calcls ) then
        call rinit((2*nemax-1)*nlmax*nlmax*2*2,deciaes)
        call rinit(nlmax*nlmax*2*2,wls)
    end if
    !
    do ie2 = 1,2*ne - 1
        if ( ie2.le.ne ) then
            nebot = 1
            neint = ie2
        else if ( ie2.gt.ne ) then
            nebot = ie2 + 1 - ne
            neint = ne
        end if
        !     iecieciecieciecieciecieciecieciecieciecieciecieciecieciecieciecie
        do ie3 = nebot,neint
            ie4 = ie2 + 1 - ie3
            if ( (ie3.eq.nebot) .or. (ie3.eq.neint) ) then
                wgte3 = de*twopiovhbar
            else
                wgte3 = 2D0*de*twopiovhbar
            end if
            e3 = ebot + (ie3-1)*de
            e4 = ebot + (ie4-1)*de
            !
            !
            !----------------------- interpolate SDD, SEE, SDE from coarse ME E-mesh
            !----------------------------------------------- to the finer DOS E-mesh
            ieme30 = neme
            ieme40 = neme
            do ieme = 1,neme
                reme = dreal(eme(ieme))
                if ( (ieme30.eq.neme) .and. (reme.gt.e3) ) &
                    &ieme30 = max(2,ieme-1)
                if ( (ieme40.eq.neme) .and. (reme.gt.e4) ) &
                    &ieme40 = max(2,ieme-1)
            end do
            ieme30 = min(ieme30,neme-1)
            ieme40 = min(ieme40,neme-1)
            !
            p3 = (e3-dreal(eme(ieme30)))/deme
            q4 = (e4-dreal(eme(ieme40)))/deme
            !
            wa = q4*(q4-1D0)/2D0
            wb = p3*(p3-1D0)/2D0
            wc = 1D0 + p3*q4 - p3**2 - q4**2
            wd = p3*(p3-2D0*q4+1D0)/2D0
            we = q4*(q4-2D0*p3+1D0)/2D0
            wf = p3*q4
            !
            do isb = 1,2
                do isa = 1,2
                    do ilb = 1,nl
                        do ila = 1,nl
                            !
                            tdd(ila,ilb,isa,isb) &
                                &= sdd(ila,ilb,isa,isb,ieme30+0,ieme40-1) &
                                &*wa + sdd(ila,ilb,isa,isb,ieme30-1,ieme40+0) &
                                &*wb + sdd(ila,ilb,isa,isb,ieme30+0,ieme40+0) &
                                &*wc + sdd(ila,ilb,isa,isb,ieme30+1,ieme40+0) &
                                &*wd + sdd(ila,ilb,isa,isb,ieme30+0,ieme40+1) &
                                &*we + sdd(ila,ilb,isa,isb,ieme30+1,ieme40+1) &
                                &*wf
                            !
                            tee(ila,ilb,isa,isb) &
                                &= see(ila,ilb,isa,isb,ieme40-1,ieme30+0) &
                                &*wa + see(ila,ilb,isa,isb,ieme40+0,ieme30-1) &
                                &*wb + see(ila,ilb,isa,isb,ieme40+0,ieme30+0) &
                                &*wc + see(ila,ilb,isa,isb,ieme40+0,ieme30+1) &
                                &*wd + see(ila,ilb,isa,isb,ieme40+1,ieme30+0) &
                                &*we + see(ila,ilb,isa,isb,ieme40+1,ieme30+1) &
                                &*wf
                            !
                            tde(ila,ilb,isa,isb) &
                                &= sde(ila,ilb,isa,isb,ieme30+0,ieme40-1) &
                                &*wa + sde(ila,ilb,isa,isb,ieme30-1,ieme40+0) &
                                &*wb + sde(ila,ilb,isa,isb,ieme30+0,ieme40+0) &
                                &*wc + sde(ila,ilb,isa,isb,ieme30+1,ieme40+0) &
                                &*wd + sde(ila,ilb,isa,isb,ieme30+0,ieme40+1) &
                                &*we + sde(ila,ilb,isa,isb,ieme30+1,ieme40+1) &
                                &*wf
                            !
                        end do
                    end do
                end do
            end do
            !
            !----------------------------- CALCLS
            if ( calcls ) then
                do ila = 1,nl
                    do ilb = 1,nl
                        do isa = 1,2
                            do isb = 1,2
                                !
                                wls(ila,ilb,isa,isb) = tdd(ila,ilb,isa,isb) &
                                    &+ tee(ilb,ila,isb,isa)
                                !
                                if ( isa.eq.isb ) wls(ila,ilb,isa,isa) &
                                    &= wls(ila,ilb,isa,isa) &
                                    &- 2D0*tde(ila,ilb,isa,isa)
                                if ( abs(wls(ila,ilb,isa,isb)).lt.1D-14 ) &
                                    &wls(ila,ilb,isa,isb) = 0D0
                            end do
                        end do
                    end do
                end do
            end if
            !----------------------------- CALCLS
            do il = 1,nl
                do is2 = 1,2
                    !
                    il4 = il
                    !
                    do il3 = 1,nl
                        do is3 = 1,2
                            iaes(ie2,il,is2) = iaes(ie2,il,is2) &
                                &+ wgte3*dos(ie4,il4,is2,it) &
                                &*dos(ie3,il3,is3,it)*tdd(il3,il4,is3,is2)
                            !
                        end do
                    end do
                    !
                    do il3 = 1,nl
                        do is3 = 1,2
                            iaes(ie2,il,is2) = iaes(ie2,il,is2) &
                                &+ wgte3*dos(ie4,il4,is3,it) &
                                &*dos(ie3,il3,is2,it)*tee(il4,il3,is3,is2)
                            !
                        end do
                    end do
                    !
                    do il3 = 1,nl
                        iaes(ie2,il,is2) = iaes(ie2,il,is2) &
                            &- 2D0*wgte3*dos(ie4,il4,is2,it) &
                            &*dos(ie3,il3,is2,it) &
                            &*tde(il3,il4,is2,is2)
                        !
                    end do
                    !
                end do
            end do
            !
            !----------------------------- CALCLS
            if ( calcls ) then
                do il = 1,nl
                    do ilp = 1,nl
                        do is = 1,2
                            do isp = 1,2
                                deciaes(ie2,il,ilp,is,isp) &
                                    &= deciaes(ie2,il,ilp,is,isp) &
                                    &+ wgte3*dos(ie3,il,is,it) &
                                    &*dos(ie4,ilp,isp,it)*wls(il,ilp,is,isp)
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
    do ie2 = 1,2*ne - 1
        do il = 1,nl
            do is = 1,2
                iaes(ie2,0,is) = iaes(ie2,0,is) + iaes(ie2,il,is)
            end do
            iaes(ie2,il,0) = iaes(ie2,il,1) + iaes(ie2,il,2)
        end do
        iaes(ie2,0,0) = iaes(ie2,0,1) + iaes(ie2,0,2)
    end do
    !
    ! ======================================================================
    !                            write spectrum
    ! the onset corresponds to EFIN-EFERMI = EFERMI-E1
    !
    !
    eonset = 2.D0*efermi - e1
    do ie = 1,2*ne - 1
        efin = (2.D0*ebot-e1+(ie-1)*de) - eonset
        write (7,'(30E12.5)') efin*ry_ev,(iaes(ie,0,is),is=0,2), &
            &((iaes(ie,il,is),il=1,nl),is=0,2)
        !bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb BUILDBOT
        if ( wrbuildbot .and. ie.le.3 ) write (ifilbuildbot,99019) &
            &trim(routine),it,ie,efin*ry_ev,(iaes(ie,0,is),is=0,2), &
            &((iaes(ie,il,is),il=1,nl),is=0,2)
        !bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb BUILDBOT
    end do
    close (7)
    !
    !
    if ( calcls ) then
        write (6,*) '  Output of (l,s)-decomposed spectra '
        !
        do il3 = 1,nl
            do il4 = 1,nl
                filnamdec = filnam(1:lfn+4)//'.'//txt_l(il3)//txt_l(il4)
                open (unit=7,file=trim(filnamdec))
                !
                call wrhead(7,filnamdec,'NRAESDEC  ',ne)
                !
                ntxrsgrp = 1
                write (7,99016) 'NTXRSGRP  ',ntxrsgrp
                write (7,99018) 'SPECTRUM  ',trim(spec)//'_'//txt_l(il3) &
                    &//txt_l(il4)
                write (7,99016) 'IT        ',it
                write (7,99016) 'NCXRAY    ',ncxray(it)
                write (7,99016) 'LCXRAY    ',lcxray(it)
                write (7,99009) ncst,(nkpcor(icst),icst=1,ncst)
                write (7,99010)
                e1 = -1D+10
                do jcst = 1,ncst
                    if ( ecor(jcst).gt.e1 ) then
                        e1 = ecor(jcst)
                        icst = jcst
                    end if
                end do
                write (7,99011) icst,ncxray(it),lcxray(it),kapcor(icst), &
                    &(2*mm05cor(icst)+1),ikmcor(icst,1), &
                    &xnorm(1),ecor(icst),ecor(icst)*ry_ev, &
                    &szcor(icst),izero(icst)
                if ( nkpcor(icst).eq.2 ) write (7,99012) ikmcor(icst,2), &
                    &xnorm(2)
                !
                do ie3 = 1,2*ne - 1
                    efin = (2.D0*ebot-e1+dble(ie3-1)*de) - eonset
                    write (7,'(30E12.5)') efin*ry_ev, &
                        &((deciaes(ie3,il3,il4,is1,is2), &
                        &is1=1,2),is2=1,2)
                end do
                close (7)
                !
            end do
        end do
    end if
    !
    deallocate (iaes,cint,wrca,rint,md,me,sg,tg,sl,tl,wf1,wf2)
    deallocate (wf4,sdd,sde,deciaes,see,tdd,tde,tee,dos,wls)
    deallocate (rpw,bs,vs,wf3)
    !
    call stop_regular(routine,'AES calculation done')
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
    99002 format (a,/,a,/,5X,'NQ=',i3,'  NT=',i3,'  NS=',i3,'  NE=',i3,/,5X, &
        &'IREL=',i3,'  EFERMI=',f7.4,/,a)
    99003 format (10X,a80)
    99004 format (10X,i10)
    99005 format (10X,f10.5)
    99006 format (8E10.4,:,/,(10X,7E10.4))
    99007 format (' DOS:  number of energies read in  NE=',i3,/, &
        &'       from   E(1)  =',f8.3,' Ry    (',f8.3,' eV)',/, &
        &'       to     E(NE) =',f8.3,' Ry    (',f8.3,' eV)',/, &
        &'       with   DE    =',f8.3,' Ry    (',f8.3,' eV)')
    99008 format (/,4X,' CORE QUANTUM-NUMBERS  FOR  IT=',i2,':   N=',i2, &
        &'  L=',i2,/)
    99009 format (//,' CORE STATES :',//,' NCST:  ',i4,/,' NKPCOR:',20i4)
    99010 format (/,' ICST  N   L  KAP  MUE  IKM     NORM   ', &
        &'     E(Ry)       E(eV)    <SIGMA_z>  I0')
    99011 format (5i4,'/2',i4,f12.6,f12.4,f12.3,f12.4,i5)
    99012 format (22X,i4,f12.6)
    99013 format (' ME:   IS=',i2,' wave functions calculated for NEME=',i3, &
        &' energies')
    99014 format (' ME:   from   EMIN   =',f8.3,' Ry    (',f8.3,' eV)',/, &
        &'       to     EMAX   =',f8.3,' Ry    (',f8.3,' eV)',/, &
        &'       with   DEME   =',f8.3,' Ry    (',f8.3,' eV)',/, &
        &'              DEBOT1 =',f8.3,' Ry    (',f8.3,' eV)',/, &
        &'       and    DEF1   =',f8.3,' Ry    (',f8.3,' eV)')
    99015 format (2(f7.4,1x),e12.5)
    99016 format (a10,i10)
    99017 format (' E3 = ',f8.3,' E4 = ',f8.3,' IL3 = ',i2,' IL4 = ',i2, &
        &' IS3 = ',i2,' IS4 = ',i2,/, &
        &'              W(LS,L''S'') = ',f16.10,/, &
        &' *************************************************')
    99018 format (a10,a)
    99019 format ('# BUILDBOT: ',a,': AES intensity for IT =',i5,/,'#',10X, &
        &'energy  IE =',i5,' EFIN = ',2F10.6,/,(1pe22.14))
end
