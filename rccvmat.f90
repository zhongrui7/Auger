program rccvmat
    !
    ! ********************************************************************
    !   RELATIVISTIC MATRIXELEMENTS FOR CORE-CORE-VALENCE AUGER SPECTRA
    ! ********************************************************************
    !
    ! The highest possible values for momentum indices, l are set in l.par
    ! for core-core-valence lmax=2*lcore+lvmax+2
    !
    implicit double precision (a-h,o-z)
    !
    integer, parameter :: nrad=250
    integer, parameter :: nemax=50
    ! include 'l.par'
    integer, parameter :: lvmax = 2
    integer, parameter :: lcore = 2
    integer, parameter :: lmax = 2*lcore + lvmax + 2
    integer, parameter :: lmax2 = 2*lmax
    !
    dimension v(nrad),rs(nrad),xs(nrad),earr(nemax)
    !
    dimension gc1(nrad),fc1(nrad),gc3(nrad),fc3(nrad)
    dimension gvwf(nrad,-lmax-1:lmax),fvwf(nrad,-lmax-1:lmax)
    dimension gcwf(nrad,-lmax-1:lmax),fcwf(nrad,-lmax-1:lmax)
    !
    dimension sd(-lvmax-1:lvmax,nemax),se(-lvmax-1:lvmax,nemax)
    dimension sde(-lvmax-1:lvmax,nemax),ssum(-lvmax-1:lvmax,nemax)
    !
    dimension zd(-lvmax-1:lvmax,nemax),ze(-lvmax-1:lvmax,nemax)
    dimension zde(-lvmax-1:lvmax,nemax),zsum(-lvmax-1:lvmax,nemax)
    !
    double precision idgg(-lmax-1:lmax,0:lmax)
    double precision idgf(-lmax-1:lmax,0:lmax)
    double precision idfg(-lmax-1:lmax,0:lmax)
    double precision idff(-lmax-1:lmax,0:lmax)
    double precision iegg(-lmax-1:lmax,0:lmax)
    double precision iegf(-lmax-1:lmax,0:lmax)
    double precision iefg(-lmax-1:lmax,0:lmax)
    double precision ieff(-lmax-1:lmax,0:lmax)
    !
    dimension cdgg(-lmax-1:lmax,0:lmax), cdgf(-lmax-1:lmax,0:lmax), &
        & cdfg(-lmax-1:lmax,0:lmax), cdff(-lmax-1:lmax,0:lmax), &
        & cegg(-lmax-1:lmax,0:lmax), cegf(-lmax-1:lmax,0:lmax), &
        & cefg(-lmax-1:lmax,0:lmax), ceff(-lmax-1:lmax,0:lmax)
    !
    integer rl(-lmax-1:lmax),rlb(-lmax-1:lmax),rj(-lmax-1:lmax)
    dimension triad(-lmax-1:lmax,-lmax-1:lmax,0:lmax2)
    dimension w6j(0:lvmax,0:lmax,0:lmax,0:lmax)
    !
    integer in, wf, po, mat, pun, zatom
    !
    character(len=1) name(5),norb1(5),norb3(5),norb(5)
    character(len=30) file
    !
    data tiny, small, half/1.d-10,0.01d0,0.5d0/
    data pi/3.1415926535897932d0/
    data ev/13.606/
    data csmall/274.0746/,chuge/1.d+08/
    !
    ! ********************************************************************
    !
    in=1
    wf=2
    po=3
    mat=7
    pun=8
    !
    open(in,file='rccvmat.in')
    open(9,file='rccvmat.err')
    !
    read(in,250) file
    open(pun,file=file)
    !
    !
    !  fill up fields for the relativistic quantum numbers
    !
    !
    do 1 kap=-lmax-1,-1
        l=-kap-1
        rl(kap) =l
        rlb(kap)=l+1
        rj(kap) =2*l+1
        1 continue
        do 2 kap=1,lmax
            l=kap
            rl(kap) =l
            rlb(kap)=l-1
            rj(kap) =2*l-1
            2 continue
            !
            !  control parameter for Wigner coefficients
            !
            read(in,*) iwigtes
            !
            if(iwigtes.eq.1) then
                read(in,*) lval,kap1,kap3
                goto 499
            endif
            !
            !
            ! read in maximum angular momentum quantum number for valence states
            !
            read(in,*) lval
            write(pun,200) lval
            200 format(1x,'LVAL=',t20,i4/)
            !
            !
            ! read in starting energy, increment for the energy panel, number of
            ! energy points and set up the energy panel
            ! (with respect to the muffin tin zero)
            ! The energy is measured in ryd
            !
            read(in,*) e0,de,ne
            do 5 nei=1,ne
                5 earr(nei)=e0+(nei-1)*de
                write(pun,201) (earr(nei),nei=1,ne)
                201 format(1x,'ENERGY ARRAY:'/(10f7.2)/)
                !
                !
                ! check facility for non-relativistic limit
                !
                read(in,*) nonrel
                if(nonrel.eq.1) then
                    clight=chuge
                else
                    clight=csmall
                endif
                !
                !  normalization of the valence wavefunctions :
                !                  norm eq 0  within the muffin tin
                !                  norm eq 1  within the Wigner-Seitz sphere
                !
                read(in,*) norm
                write(pun,202) norm
                202 format(1x,'NORMALIZATION OF VALENCE WF. (0 FOR MT, 1 FOR WS):', &
                    & i4/)
                !
                !
                ! read in identifiers of core states
                !
                read(in,251) (norb1(i),i=1,5)
                read(in,251) (norb3(i),i=1,5)
                !
                !
                ! read in the name of the species,
                !         the atomic number,
                !         the first point on the logarithmic mesh,
                !         the increment on the log. mesh,
                !         the number of point corresponding to the muffin tin zero,
                !         the Wigner-Seitz radius,
                !         the lattice constant
                !         the value of the muffin tin zero and
                !         the potential in the form of r*V(r)
                !
                read(in,250) file
                250 format(a30)
                open(po,file=file)
                !
                read(po,251) (name(i),i=1,5)
                251 format(5a1)
                read(po,*) zatom,x0,nmt,dx,rws,a0,zeromt
                read(po,*) (v(j),j=1,nmt)
                !
                coef=2.*zatom/clight
                coef=coef*coef
                !
                !
                ! set up the logarithmic and radial mesh
                ! transform the potential data to v(R)
                !
                x=x0
                xs(1)=x0
                rs(1)=dexp(x)
                signv=1.
                if(v(1).gt.0.) signv=-1.
                v(1)=signv*v(1)/rs(1)-zeromt
                !
                do 10 j=2,nmt
                    x=x+dx
                    xs(j)=x
                    rs(j)=dexp(x)
                    10 v(j)=signv*v(j)/rs(j)-zeromt
                    rmt=rs(nmt)
                    !
                    nws=0
                    do 15 j=nmt+1,nrad
                        x=x+dx
                        xs(j)=x
                        rs(j)=dexp(x)
                        if(nws.eq.0.and.rws.lt.rs(j)) nws=j
                        v(j)=0.d0
                        15 continue
                        !
                        write(pun,203) zatom, x0, dx, nmt, rmt, nws, rws, zeromt
                        203 format(1x,' ZATOM =',t20,i4/ &
                            & 1x,'    X0 =',t20,f5.1/ &
                            & 1x,'    DX =',t20,f10.7/ &
                            & 1x,'   NMT =',t20,i4/ &
                            & 1x,'   RMT =',t20,f10.7/ &
                            & 1x,'   NWS =',t20,i4/ &
                            & 1x,'   RWS =',t20,f10.7/ &
                            & 1x,'ZEROMT =',t20,f5.1// &
                            & 1x,'RADIAL MESH AND POTENTIAL*R'/)
                        write(pun,204) (rs(j),v(j)*rs(j),j=1,nws)
                        204 format(4d20.10)
                        !
                        ! read in the core wavefunctions as r*WF(r) and core energies (hartree)
                        ! (the same radial mesh is supposed to be used as for the potential)
                        !
                        read(in,250) file
                        open(wf,file=file)
                        !
                        21 continue
                        read(wf,251) (norb(i),i=1,5)
                        read(wf,*) ec1
                        read(wf,*) kap1
                        read(wf,*) nwf
                        do 20 i=1,nwf
                            if(nonrel.eq.1) then
                                read(wf,*) dummy,gc1(i)
                                fc1(i)=0.d0
                            else
                                read(wf,*) dummy,gc1(i),fc1(i)
                            endif
                            20 continue
                            do 23 l=1,5
                                if(norb(l).ne.norb1(l)) goto 21
                                23 continue
                                22 continue
                                read(wf,251) (norb(i),i=1,3)
                                read(wf,*) ec3
                                read(wf,*) kap3
                                read(wf,*) nwf
                                do 25 i=1,nwf
                                    if(nonrel.eq.1) then
                                        read(wf,*) dummy,gc3(i)
                                        fc3(i)=0.d0
                                    else
                                        read(wf,*) dummy,gc3(i),fc3(i)
                                    endif
                                    25 continue
                                    do 24 l=1,5
                                        if(norb(l).ne.norb3(l)) goto 22
                                        24 continue
                                        !
                                        write(pun,205) ec1,kap1
                                        205 format(//1x,' EC1 =',t20,f12.6/ &
                                            & 1x,'KAP1 =',t20,i4// &
                                            & 1x,'CORE WAVEFUNCTION NO. 1'/)
                                        write(pun,206) (rs(j),gc1(j),fc1(j),j=1,nws)
                                        206 format(3d20.10)
                                        write(pun,207) ec3,kap3
                                        207 format(//1x,' EC3 =',t20,f12.6/ &
                                            & 1x,'KAP3 =',t20,i4// &
                                            & 1x,'CORE WAVEFUNCTION NO. 3'/)
                                        write(pun,206) (rs(j),gc3(j),fc3(j),j=1,nws)
                                        !
                                        read(in,250) file
                                        open(mat,file=file)
                                        !
                                        !
                                        write(pun,208)
                                        208 format(//' ****************** END INPUT *******************'//)
                                        !
                                        !
                                        !  initialize the angular integration coefficients
                                        499 continue
                                        l1=rl(kap1)
                                        l3=rl(kap3)
                                        j1=rj(kap1)
                                        j3=rj(kap3)
                                        jj1=j1+1
                                        jj3=j3+1
                                        xj1=j1*half
                                        xj3=j3*half
                                        y1=dsqrt(kap1*kap1-coef)
                                        y3=dsqrt(kap3*kap3-coef)
                                        if(nonrel.eq.1) y1=dble(l1+1)
                                        if(nonrel.eq.1) y3=dble(l3+1)
                                        !
                                        if(iwigtes.eq.1) write(pun,500)
                                        500 format(/'TEST FOR TRIADS'//)
                                        !
                                        call triadini(triad,rl,rlb,rj,pun,iwigtes)
                                        !
                                        if(iwigtes.eq.1) write(pun,501)
                                        501 format(//'TEST FOR WIGNER 6J SYMBOLS'//)
                                        !
                                        call wigini(w6j,xj1,xj3,pun,iwigtes)
                                        !
                                        if(iwigtes.eq.1) stop ' w3j, w6j test o.k.'
                                        !
                                        !
                                        !
                                        !         ***********************
                                        !         * loop for the energy *
                                        !         ***********************
                                        dec=2.0*(ec3-ec1)
                                        !
                                        do 30 nei=1,ne
                                            write(6,*) nei
                                            !
                                            ! compute valence wavefunctions
                                            !
                                            e=earr(nei)
                                            write(pun,*) ' valence wavefunctions'
                                            write(pun,*) ' energy=',e
                                            call wafu(e,rl,rlb,rj,v,rs,x0,dx,rmt,nmt,rws,nws,gvwf,fvwf, &
                                                & norm,1,nonrel,pun,lval,coef)
                                            !
                                            ! compute continuum wavefunctions
                                            !
                                            e2=e+dec
                                            write(pun,*) ' continuum wavefunctions'
                                            write(pun,*) ' energy=',e2
                                            call wafu(e2,rl,rlb,rj,v,rs,x0,dx,rmt,nmt,rws,nws,gcwf,fcwf, &
                                                & norm,2,nonrel,pun,lval,coef)
                                            !
                                            !
                                            !         ******************
                                            !         * loop for kappa *
                                            !         ******************
                                            do 35 kap=-lval-1,lval
                                                if(kap.eq.0) goto 35
                                                y=dsqrt(kap*kap-coef)
                                                if(nonrel.eq.1) y=dble(rl(kap)+1)
                                                jj=rj(kap)+1
                                                l=idint(jj*0.5+small)-1
                                                lkap=rl(kap)
                                                !
                                                write(pun,*) ' kappa=',kap
                                                !
                                                !
                                                !  compute coulomb and exchange integrals for non-vanishing angular
                                                !  integration coefficients
                                                !
                                                do 36 lam=0,lmax
                                                    do 36 kap2=-lmax-1,lmax
                                                        idgg(kap2,lam)=0.
                                                        idfg(kap2,lam)=0.
                                                        idgf(kap2,lam)=0.
                                                        idff(kap2,lam)=0.
                                                        iegg(kap2,lam)=0.
                                                        iefg(kap2,lam)=0.
                                                        iegf(kap2,lam)=0.
                                                        ieff(kap2,lam)=0.
                                                        cdgg(kap2,lam)=0.
                                                        cdfg(kap2,lam)=0.
                                                        cdgf(kap2,lam)=0.
                                                        cdff(kap2,lam)=0.
                                                        cegg(kap2,lam)=0.
                                                        cefg(kap2,lam)=0.
                                                        cegf(kap2,lam)=0.
                                                        ceff(kap2,lam)=0.
                                                        36 continue
                                                        !
                                                        !
                                                        do 40 lam=0,lmax
                                                            !
                                                            t13=triad(kap1,kap3,lam)
                                                            tm1m3=triad(-kap1,-kap3,lam)
                                                            t1v=triad(kap1,kap,lam)
                                                            tm1mv=triad(-kap1,-kap,lam)
                                                            !
                                                            !$omp parallel do default(shared) schedule(dynamic) &
                                                                !$omp& private(y2,tv2,tmvm2,t32,tm3m2,result)
                                                            do 45 kap2=-lmax-1,lmax
                                                                if(kap2.eq.0) cycle
                                                                y2=dsqrt(kap2*kap2-coef)
                                                                if(nonrel.eq.1) y2=dble(rl(kap2)+1)
                                                                !
                                                                tv2=triad(kap,kap2,lam)
                                                                tmvm2=triad(-kap,-kap2,lam)
                                                                t32=triad(kap3,kap2,lam)
                                                                tm3m2=triad(-kap3,-kap2,lam)
                                                                !
                                                                if(dabs(t13*tv2).gt.tiny) then
                                                                    call cei(gc1,gc3,gvwf(1,kap),gcwf(1,kap2),rs,nws,lam, &
                                                                        & y1,y3,y,y2,dx,rws,result)
                                                                    idgg(kap2,lam)=result
                                                                    cdgg(kap2,lam)=t13*tv2
                                                                endif
                                                                !
                                                                if(dabs(t13*tmvm2).gt.tiny) then
                                                                    call cei(gc1,gc3,fvwf(1,kap),fcwf(1,kap2),rs,nws,lam, &
                                                                        & y1,y3,y,y2,dx,rws,result)
                                                                    idgf(kap2,lam)=result
                                                                    cdgf(kap2,lam)=t13*tmvm2
                                                                endif
                                                                !
                                                                if(dabs(tm1m3*tv2).gt.tiny) then
                                                                    call cei(fc1,fc3,gvwf(1,kap),gcwf(1,kap2),rs,nws,lam, &
                                                                        & y1,y3,y,y2,dx,rws,result)
                                                                    idfg(kap2,lam)=result
                                                                    cdfg(kap2,lam)=tm1m3*tv2
                                                                endif
                                                                !
                                                                if(dabs(tm1m3*tmvm2).gt.tiny) then
                                                                    call cei(fc1,fc3,fvwf(1,kap),fcwf(1,kap2),rs,nws,lam, &
                                                                        & y1,y3,y,y2,dx,rws,result)
                                                                    idff(kap2,lam)=result
                                                                    cdff(kap2,lam)=tm1m3*tmvm2
                                                                endif
                                                                !
                                                                if(dabs(t1v*t32).gt.tiny) then
                                                                    call cei(gc1,gvwf(1,kap),gc3,gcwf(1,kap2),rs,nws,lam, &
                                                                        & y1,y,y3,y2,dx,rws,result)
                                                                    iegg(kap2,lam)=result
                                                                    cegg(kap2,lam)=t1v*t32
                                                                endif
                                                                !
                                                                if(dabs(t1v*tm3m2).gt.tiny) then
                                                                    call cei(gc1,gvwf(1,kap),fc3,fcwf(1,kap2),rs,nws,lam, &
                                                                        & y1,y,y3,y2,dx,rws,result)
                                                                    iegf(kap2,lam)=result
                                                                    cegf(kap2,lam)=t1v*tm3m2
                                                                endif
                                                                !
                                                                if(dabs(tm1mv*t32).gt.tiny) then
                                                                    call cei(fc1,fvwf(1,kap),gc3,gcwf(1,kap2),rs,nws,lam, &
                                                                        & y1,y,y3,y2,dx,rws,result)
                                                                    iefg(kap2,lam)=result
                                                                    cefg(kap2,lam)=tm1mv*t32
                                                                endif
                                                                !
                                                                if(dabs(tm1mv*tm3m2).gt.tiny) then
                                                                    call cei(fc1,fvwf(1,kap),fc3,fcwf(1,kap2),rs,nws,lam, &
                                                                        & y1,y,y3,y2,dx,rws,result)
                                                                    ieff(kap2,lam)=result
                                                                    ceff(kap2,lam)=tm1mv*tm3m2
                                                                endif
                                                                !
                                                                45 continue
                                                                !$omp end parallel do
                                                                40 continue
                                                                !
                                                                !
                                                                ! ************* sum up for the direct and exchange terms *************
                                                                sigd=0.
                                                                sige=0.
                                                                !
                                                                do 50 lam=0,lmax
                                                                    llam=2*lam+1
                                                                    !
                                                                    do 55 kap2=-lmax-1,lmax
                                                                        if(kap2.eq.0) goto 55
                                                                        jj2=rj(kap2)+1
                                                                        !
                                                                        sum1=idgg(kap2,lam)*cdgg(kap2,lam)+idgf(kap2,lam)*cdgf(kap2,lam)+ &
                                                                            & idfg(kap2,lam)*cdfg(kap2,lam)+idff(kap2,lam)*cdff(kap2,lam)
                                                                        sum2=iegg(kap2,lam)*cegg(kap2,lam)+iegf(kap2,lam)*cegf(kap2,lam)+ &
                                                                            & iefg(kap2,lam)*cefg(kap2,lam)+ieff(kap2,lam)*ceff(kap2,lam)
                                                                        !
                                                                        sigd=sigd+jj1*jj2*jj3*sum1*sum1/llam
                                                                        sige=sige+jj1*jj2*jj3*sum2*sum2/llam
                                                                        !
                                                                        if(nonrel.eq.1.and.nei.eq.1) then
                                                                            if(dabs(sum1).gt.tiny) then
                                                                                write(pun,*)  ' nonzero for direct term'
                                                                                write(pun,*)  lam, kap2, idgg(kap2,lam)
                                                                            endif
                                                                            if(dabs(sum2).gt.tiny) then
                                                                                write(pun,*)  ' nonzero for exchange term'
                                                                                write(pun,*)  lam, kap2, iegg(kap2,lam)
                                                                            endif
                                                                        endif
                                                                        !
                                                                        55 continue
                                                                        50 continue
                                                                        !
                                                                        sd(kap,nei)=sigd
                                                                        se(kap,nei)=sige
                                                                        !
                                                                        !
                                                                        ! ************* sum up for the cross term *************
                                                                        sigde=0.
                                                                        !
                                                                        do 60 lam=0,lmax
                                                                            llam=2*lam+1
                                                                            !
                                                                            do 60 lamp=0,lmax
                                                                                llamp=2*lam+1
                                                                                !
                                                                                do 65 kap2=-lmax-1,lmax
                                                                                    if(kap2.eq.0) goto 65
                                                                                    jj2=rj(kap2)+1
                                                                                    l2=idint(jj2*0.5+small)-1
                                                                                    !
                                                                                    sum1=idgg(kap2,lam)*cdgg(kap2,lam)+idgf(kap2,lam)*cdgf(kap2,lam)+ &
                                                                                        & idfg(kap2,lam)*cdfg(kap2,lam)+idff(kap2,lam)*cdff(kap2,lam)
                                                                                    sum2=iegg(kap2,lamp)*cegg(kap2,lamp)+ &
                                                                                        & iegf(kap2,lamp)*cegf(kap2,lamp)+ &
                                                                                        & iefg(kap2,lamp)*cefg(kap2,lamp)+ &
                                                                                        & ieff(kap2,lamp)*ceff(kap2,lamp)
                                                                                    !
                                                                                    contr=jj1*jj2*jj3*sum1*sum2*w6j(l,l2,lam,lamp)
                                                                                    sigde=sigde+contr
                                                                                    !
                                                                                    if(nonrel.eq.1.and.nei.eq.1) then
                                                                                        if(dabs(contr).gt.tiny) then
                                                                                            write(pun,*)  ' nonzero for cross term'
                                                                                            write(pun,*)  lam, lamp, kap2
                                                                                            write(pun,*)  idgg(kap2,lam),iegg(kap2,lamp)
                                                                                        endif
                                                                                    endif
                                                                                    !
                                                                                    65 continue
                                                                                    60 continue
                                                                                    !
                                                                                    sde(kap,nei)=sigde
                                                                                    !
                                                                                    ssum(kap,nei)=sigd+sige-2.0*sigde
                                                                                    !
                                                                                    !  easy check for the non-relativistic limit if nonrel eq 1 and
                                                                                    !  if kap1=kap3=-1
                                                                                    !
                                                                                    if(nonrel.eq.1.and.kap1.eq.-1.and.kap3.eq.-1) then
                                                                                        call cei(gc1,gc3,gvwf(1,kap),gcwf(1,kap),rs,nws,0, &
                                                                                            & y1,y3,y,y,dx,rws,result1)
                                                                                        zd(kap,nei)=2.d0*result1*result1
                                                                                        !
                                                                                        call cei(gc1,gvwf(1,kap),gc3,gcwf(1,kap),rs,nws,lkap, &
                                                                                            & y1,y,y3,y,dx,rws,result2)
                                                                                        ze(kap,nei)=2.d0*result2*result2/(2.*lkap+1.)**2
                                                                                        !
                                                                                        zde(kap,nei)=result1*result2/(2.*lkap+1.)
                                                                                        !
                                                                                        zsum(kap,nei)=zd(kap,nei)+ze(kap,nei)-2.d0*zde(kap,nei)
                                                                                    endif
                                                                                    !
                                                                                    35 continue
                                                                                    !
                                                                                    !         *************************
                                                                                    !         * end of loop for kappa *
                                                                                    !         *************************
                                                                                    !
                                                                                    30 continue
                                                                                    !
                                                                                    !         ******************************
                                                                                    !         * end of loop for the energy *
                                                                                    !         ******************************
                                                                                    !
                                                                                    !
                                                                                    !
                                                                                    if(nonrel.eq.1.and.kap1.eq.-1.and.kap3.eq.-1) then
                                                                                        !
                                                                                        write(pun,209)
                                                                                        209 format(//1x,'CHECK NON-RELATIVISTIC LIMIT'/)
                                                                                        write(pun,210)
                                                                                        write(pun,221) (kap,kap=-lval-1,-1),(kap,kap=1,lval)
                                                                                        do 70 i=1,ne
                                                                                            write(pun,222) earr(i),(zd(kap,i),kap=-lval-1,-1), &
                                                                                                & (zd(kap,i),kap=1,lval)
                                                                                            70 continue
                                                                                            !
                                                                                            !
                                                                                            write(pun,211)
                                                                                            write(pun,221) (kap,kap=-lval-1,-1),(kap,kap=1,lval)
                                                                                            do 75 i=1,ne
                                                                                                write(pun,222) earr(i),(ze(kap,i),kap=-lval-1,-1), &
                                                                                                    & (ze(kap,i),kap=1,lval)
                                                                                                75 continue
                                                                                                !
                                                                                                !
                                                                                                write(pun,212)
                                                                                                write(pun,221) (kap,kap=-lval-1,-1),(kap,kap=1,lval)
                                                                                                do 80 i=1,ne
                                                                                                    write(pun,222) earr(i),(zde(kap,i),kap=-lval-1,-1), &
                                                                                                        & (zde(kap,i),kap=1,lval)
                                                                                                    80 continue
                                                                                                    write(pun,*)
                                                                                                    !
                                                                                    endif
                                                                                    !
                                                                                    !
                                                                                    write(pun,210)
                                                                                    210 format(//1x,'DIRECT TERM'/)
                                                                                    write(pun,221) (kap,kap=-lval-1,-1),(kap,kap=1,lval)
                                                                                    do 85 i=1,ne
                                                                                        write(pun,222) earr(i),(sd(kap,i),kap=-lval-1,-1), &
                                                                                            & (sd(kap,i),kap=1,lval)
                                                                                        85 continue
                                                                                        !
                                                                                        !
                                                                                        write(pun,211)
                                                                                        211 format(//1x,'EXCHANGE TERM'/)
                                                                                        write(pun,221) (kap,kap=-lval-1,-1),(kap,kap=1,lval)
                                                                                        do 90 i=1,ne
                                                                                            write(pun,222) earr(i),(se(kap,i),kap=-lval-1,-1), &
                                                                                                & (se(kap,i),kap=1,lval)
                                                                                            90 continue
                                                                                            !
                                                                                            !
                                                                                            write(pun,212)
                                                                                            212 format(//1x,'CROSS TERM'/)
                                                                                            write(pun,221) (kap,kap=-lval-1,-1),(kap,kap=1,lval)
                                                                                            do 95 i=1,ne
                                                                                                write(pun,222) earr(i),(sde(kap,i),kap=-lval-1,-1), &
                                                                                                    & (sde(kap,i),kap=1,lval)
                                                                                                95 continue
                                                                                                !
                                                                                                !
                                                                                                write(mat,220) (name(i),i=1,5),(norb1(i),i=1,5), &
                                                                                                    & (norb3(i),i=1,5),dec,lval,a0
                                                                                                220 format(1x,'RELATIVISTIC CORE-CORE-VALENCE AUGER MATRIXELEMENTS'/ &
                                                                                                    & 5a1/ &
                                                                                                    & 1x,'FINAL CORE STATE'/ &
                                                                                                    & 5a1/ &
                                                                                                    & 1x,'INITIAL CORE STATE'/ &
                                                                                                    & 5a1/ &
                                                                                                    & 1x,'TRANSITION ENERGY'/ &
                                                                                                    & f12.5/ &
                                                                                                    & 1x,'MAXIMAL L QUANTUMNUMBER FOR VALENCE STATES'/ &
                                                                                                    & i1/ &
                                                                                                    & 1x,'LATTICE CONSTANT'/ &
                                                                                                    & f10.6/)
                                                                                                write(mat,221) (kap,kap=-lval-1,-1),(kap,kap=1,lval)
                                                                                                221 format(3x,'e',2x,12(6x,i2,5x))
                                                                                                do 99 i=1,ne
                                                                                                    write(mat,222) earr(i),(ssum(kap,i),kap=-lval-1,-1), &
                                                                                                        & (ssum(kap,i),kap=1,lval)
                                                                                                    99 continue
                                                                                                    222 format(f6.2,12d13.5)
                                                                                                    !
                                                                                                    !
                                                                                                    stop
end
!
subroutine triadini(triad,rl,rlb,rj,pun,iwigtes)
    ! ====================================================
    !
    implicit double precision (a-h,o-z)
    !
    parameter (ndim=100)
    include 'l.par'
    !
    integer rl(-lmax-1:lmax),rlb(-lmax-1:lmax),rj(-lmax-1:lmax)
    dimension triad(-lmax-1:lmax,-lmax-1:lmax,0:lmax2)
    dimension thrcof(ndim),sixcof(ndim)
    double precision nul,j1,j2
    integer pun
    !
    data nul,tiny,small,half/0.d0,1.d-10,0.01d0,0.5d0/
    !
    !
    !
    !                       < kappa1 lambda kappa2 >
    ! for kappa1 = -lmax-1,-lmax,...,lmax-1,lmax
    ! for kappa2 = -lmax-1,-lmax,...,lmax-1,lmax
    !
    ! convention for storage :  triad(kappa1,kappa2,lambda)
    !
    !
    do 5 kap1=-lmax-1,lmax
        do 5 kap2=-lmax-1,lmax
            do 5 lam =0,lmax2
                5 triad(kap1,kap2,lam)=nul
                !
                do 10 kap1=-lmax-1,lmax
                    if(kap1.eq.0) goto 10
                    l1=rl(kap1)
                    xl1=dble(l1)
                    j1=rj(kap1)*half
                    do 15 kap2=kap1,lmax
                        if(kap2.eq.0) goto 15
                        l2=rl(kap2)
                        xl2=dble(l2)
                        j2=rj(kap2)*half
                        !
                        fact=dsqrt((2.*xl1+1.)*(2.*xl2+1.))
                        !
                        call rec3jj(thrcof,xl1,xl2,nul,nul,xlmi1,xlma1,xlmat,ndim,ier)
                        if(ier.lt.0) goto 15
                        !
                        call rec6j(sixcof,xl1,xl2,half,j2,j1,xlmi2,xlma2,xlmat,ndim,ier)
                        if(ier.lt.0) goto 15
                        !
                        lami1=idint(xlmi1+small)
                        lami2=idint(xlmi2+small)
                        lama1=idint(xlma1+small)
                        lama2=idint(xlma2+small)
                        lami=max(lami1,lami2)
                        lama=min(lama1,lama2)
                        !
                        do 20 lam=lami,lama
                            if(mod(lam-lami1,2).eq.1) goto 20
                            i1=lam-lami1+1
                            i2=lam-lami2+1
                            result=fact*thrcof(i1)*sixcof(i2)
                            triad(kap1,kap2,lam)=result
                            triad(kap2,kap1,lam)=result
                            !
                            if(iwigtes.eq.1) then
                                write(pun,100) kap1,l1,j1,kap2,l2,j2,lam,result*result
                            endif
                            !
                            20 continue
                            !
                            if(iwigtes.eq.1) &
                                & write(pun,*) '               *****************'
                            !
                            15 continue
                            !
                            if(iwigtes.eq.1) &
                                & write(pun,*) '   ******************************************** '
                            !
                            10 continue
                            !
                            100 format(2i4,f5.1,5x,2i4,f5.1,5x,i4,10x,d17.10)
                            !
                            return
end
!
subroutine wigini(w6j,j1,j3,pun,iwigtes)
    ! ================================================
    !
    implicit double precision (a-h,o-z)
    !
    parameter (ndim=100)
    include 'l.par'
    !
    dimension w6j(0:lvmax,0:lmax,0:lmax,0:lmax)
    dimension sixcof(ndim)
    integer pun
    double precision nul,j,j1,j2,j3
    !
    data nul, tiny, small, half/0.d0,1.d-10,0.01d0,0.5d0/
    !
    !
    !  Wigner 6j coefficients
    !
    !            j3  lambda'  j2         lambda'  j1  j
    !                               =
    !            j   lambda   j1         lambda   j2  j3
    !
    ! multiplied by (-)**(lambda+lambda'+1)
    !
    !
    ! for given j1,j3
    !
    ! convention for storage : w6j(l,l2,lambda,lambda') ,
    !
    !  with  j=(2*l+1)/2        l=0,1,...,lvmax
    !        j2=(2*l2+1)/2      l2=0,1,...,lmax
    !
    !
    do 5 l=0,lvmax
        do 5 l2=0,lmax
            do 5 lam=0,lmax
                do 5 lamp=0,lmax
                    5 w6j(l,l2,lam,lamp)=nul
                    !
                    lami1=idint(dabs(j1-j3)+small)
                    lama1=idint(j1+j3+small)
                    !
                    do 10 l=0,lvmax
                        j=(2.*l+1.)*half
                        do 15 l2=0,lmax
                            j2=(2.*l2+1.)*half
                            lami2=idint(dabs(j-j2)+small)
                            lama2=idint(j+j2+small)
                            lami=max(lami1,lami2)
                            lama=min(lama1,lama2)
                            do 20 lam=0,lmax
                                if(lam.lt.lami.or.lam.gt.lama) goto 20
                                xlam=dble(lam)
                                !
                                call rec6j(sixcof,j1,j,xlam,j2,j3,xlammi,xlamma,xlmat,ndim,ier)
                                if(ier.lt.0) goto 20
                                !
                                lammi=idint(xlammi+small)
                                lamma=idint(xlamma+small)
                                !
                                do 25 lamp=lammi,lamma
                                    n=lam+lamp+1
                                    am=dble(mod(n,2))
                                    result=sixcof(lamp-lammi+1)
                                    w6j(l,l2,lam,lamp)=(1.0-2.0*am)*result
                                    !
                                    if(iwigtes.eq.1) then
                                        write(pun,100) lamp,j1,j,lam,j2,j3,result
                                    endif
                                    25 continue
                                    !
                                    20 continue
                                    15 continue
                                    10 continue

                                    !
                                    100 format(i4,2f5.1,5x,i4,2f5.1,10x,d17.10)
                                    !
                                    return
end
!
subroutine wafu(en,rl,rlb,rj,v,rs,x0,dx,rmt,nmt,rws,nws, &
        & p,q,norm,nval,nonrel,pun,lval,coef)
    !================================================
    !
    implicit double precision (a-h,o-z)
    !
    parameter (nrad=250)
    include 'l.par'
    !
    dimension v(nrad),rs(nrad)
    !
    dimension p(nrad,-lmax-1:lmax),q(nrad,-lmax-1:lmax)
    dimension rr(nrad),vint(-lmax-1:lmax),eta(-lmax-1:lmax)
    dimension tanx(-lmax-1:lmax),ratx(-lmax-1:lmax)
    dimension fb(0:lmax+1),fn(0:lmax+1),fb1(0:lmax+1),fn1(0:lmax+1)
    !
    integer rl(-lmax-1:lmax),rlb(-lmax-1:lmax),rj(-lmax-1:lmax)
    integer pun
    !
    data csmall/274.0746/,chuge/1.d+08/
    !
    !
    if(nonrel.eq.1) then
        clight=chuge
    else
        clight=csmall
    endif
    !
    if(en.gt.0) then
        sign=1.
        ekappa = dsqrt ( en )
    else
        sign=-1.
        ekappa = dsqrt ( -en )
    endif
    !
    call sbf1(en,rmt,fb,fn)
    !
    if(nval.eq.1) lact=lval
    if(nval.eq.2) lact=lmax
    !
    do 10 kap=-lact-1,lact
        if(kap.eq.0) goto 10
        !
        l=rl(kap)
        lb=rlb(kap)
        if(kap.gt.0)  sk= ekappa
        if(kap.lt.0)  sk= - sign * ekappa
        yk=dsqrt(kap*kap-coef)
        !
        if(nonrel.eq.1) then
            yk=dble(l+1)
            lb=l+1
            sk=-sign*ekappa
        endif
        !
        yk2=yk+yk
        !
        call comdir(en,kap,v,nmt,nws,dx,x0,q(1,kap),p(1,kap),ratfg, &
            & nonrel)
        !
        tane=(ratfg*fb(l)-sk*fb(lb)) / (ratfg*fn(l)-sk*fn(lb))
        ratx(kap)=ratfg
        tanx(kap)=tane
        !
        ! valence or continuum normalization
        !
        if(nval.eq.1) then
            a1=sk*ekappa*(fn(lb) - fb(lb)/tane)*rmt/q(nmt,kap)/clight
            b1=   ekappa*(fn(l ) - fb(l )/tane)*rmt/p(nmt,kap)
        else
            eta(kap)=datan(tane)
            310 cose=dcos(eta(kap))
            sine=dsin(eta(kap))
            a1=sk*(cose*fb(lb)-sine*fn(lb))*rmt/q(nmt,kap)/clight
            b1=   (cose*fb(l )-sine*fn(l ))*rmt/p(nmt,kap)
            !     if(b1.lt.0.) then
            !       if(eta(kap).gt.pi) then
            !       eta(kap)=eta(kap)-pi
            !       else
            !       eta(kap)=eta(kap)+pi
            !       endif
            !       goto 310
            !     endif
        endif
        !
        !
        do 15 i=1,nmt
            p(i,kap)=p(i,kap)*b1
            q(i,kap)=q(i,kap)*a1
            rr(i)=p(i,kap)*p(i,kap)+q(i,kap)*q(i,kap)
            15 continue
            !
            !
            !  set up the wavefunctions beyond the muffin tin radius
            !
            do 20 i=nmt+1,nws+1
                r=rs(i)
                call sbf1(en,r,fb1,fn1)
                if(nval.eq.1) then
                    q(i,kap)=sk*ekappa*(fn1(lb) - fb1(lb)/tane)*r/clight
                    p(i,kap)=   ekappa*(fn1(l ) - fb1(l )/tane)*r
                else
                    q(i,kap)=sk*(cose*fb1(lb) - sine*fn1(lb))*r/clight
                    p(i,kap)=   (cose*fb1(l ) - sine*fn1(l ))*r
                endif
                rr(i)=p(i,kap)*p(i,kap)+q(i,kap)*q(i,kap)
                20 continue
                !
                !
                if(nval.eq.2) goto 10
                !
                ! normalize valence wavefuntions according to norm
                !
                if(norm.eq.0) then
                    vint(kap)=sintg(yk2,rr,rs,dx,nmt)
                else
                    x1=sintg(yk2,rr,rs,dx,nws-1)
                    x2=sintg(yk2,rr,rs,dx,nws)
                    vint(kap)=x1+(x2-x1)*(rws-rs(nws-1))/(rs(nws)-rs(nws-1))
                endif
                qint=dsqrt(1./vint(kap))
                do 25 i=1,nrad
                    p(i,kap)=p(i,kap)*qint
                    q(i,kap)=q(i,kap)*qint
                    25 continue
                    !
                    !
                    10 continue
                    !
                    !
                    if(nval.eq.1) then
                        !
                        write(pun,90)
                        90 format(/1x,'CF/G RATIO'/)
                        write(pun,101) (kap,kap=-lact-1,-1),(kap,kap=1,lact)
                        write(pun,102) (ratx(kap),kap=-lact-1,-1), &
                            & (ratx(kap),kap=1,lact)
                        write(pun,100)
                        100 format(/1x,'TANGENT PHASESHIFTS'/)
                        write(pun,101) (kap,kap=-lact-1,-1),(kap,kap=1,lact)
                        101 format(2x,12(5x,i3,5x))
                        write(pun,102) (tanx(kap),kap=-lact-1,-1), &
                            & (tanx(kap),kap=1,lact)
                        102 format(2x,12d13.5)
                        !
                    else
                        !
                        write(pun,90)
                        write(pun,101) (kap,kap=-1,-lact-1,-1)
                        write(pun,102) (ratx(kap),kap=-1,-lact-1,-1)
                        write(pun,104) (kap,kap=1,lact)
                        write(pun,105) (ratx(kap),kap=1,lact)
                        write(pun,103)
                        103 format(/1x,'PHASESHIFTS'/)
                        write(pun,101) (kap,kap=-1,-lact-1,-1)
                        write(pun,102) (eta(kap),kap=-1,-lact-1,-1)
                        write(pun,104) (kap,kap=1,lact)
                        write(pun,105) (eta(kap),kap=1,lact)
                        104 format(15x,11(6x,i2,5x))
                        105 format(15x,11d13.5)
                        !
                    endif
                    !
                    return
end
!
subroutine comdir(e1,kappa,za,nrc,nnk,dx,x0,q,p,ratfg,nonrel)
    !======================================================================
    !
    !   integration of relativistic radial dirac equations by milne
    !   method and calculation of ratio cf/g
    !
    implicit double precision (a-h,o-z)
    !
    parameter (nrad=250)
    !
    dimension bgx(nrad),sxk(4),sxm(4),p(nrad),q(nrad), &
        & pp(nrad),qp(nrad),za(nrad)
    integer pun
    data test/1.e+05/,pun/99/
    data csmall/274.0746/,chuge/1.d+16/
    !
    do 200 i=1,nnk
        bgx(i)=za(i)
        200 continue
        kap=kappa
        xk=dble(kap)
        jri=nrc
        e=e1
        stval = x0
        z2=-bgx(1)*exp(stval)
        tc=dexp(stval)
        !
        if(nonrel.eq.1) then
            if(kap.lt.0) lkap=-kap-1
            if(kap.gt.0) lkap=kap
            kap=-lkap-1
            xk=dble(kap)
            u=-0.5*z2/(lkap+1.0)
            p(1)=1.e-20
            q(1)=u*1.e-20
            !
        else
            !
            c=csmall
            cin=1./(c*c)
            !
            hoc=z2/c
            if (dabs(hoc/xk)-0.05) 5,5,6
            5 u=(xk+dabs(xk))/hoc-0.5*hoc/dabs(xk)
            go to 7
            6 u=(xk+dsqrt(xk*xk-hoc*hoc))/hoc
            7 p(1)=1.0e-20
            q(1)=c*u*1.0e-20
            !
        endif
        !
        !
        !     eq. 4.92
        if(nonrel.ne.1) then
            pp(1)=tc*(cin*(e-bgx(1))+1.)*q(1)-xk*p(1)
        else
            pp(1)=tc*q(1)-xk*p(1)
        endif
        !
        !     eq. 4.90
        qp(1)=xk*q(1)-tc*(e-bgx(1))*p(1)
        !
        !     eq. 4.91
        !     runge-kutta method
        !
        11 x=stval
        n=1
        25 ik=0
        xc=x
        bgc=bgx(n)
        wc=q(n)
        uc=p(n)
        20 ik=ik+1
        t=dexp(xc)
        12 continue
        !
        if(nonrel.ne.1) then
            sxk(ik)=dx*(-xk*uc+t*wc*(cin*(e-bgc)+1.))
        else
            sxk(ik)=dx*(-xk*uc+t*wc)
        endif
        !
        sxm(ik)=dx*(xk*wc-t*(e-bgc)*uc)
        15 go to (16,17,18,19),ik
        16 xc=xc+0.5*dx
        uc=uc+0.5*sxk(1)
        wc=wc+0.5*sxm(1)
        bgc=0.5*(bgc+bgx(n+1))
        go to 20
        17 uc=uc+0.5*(sxk(2)-sxk(1))
        wc=wc+0.5*(sxm(2)-sxm(1))
        go to 20
        18 xc=xc+0.5*dx
        uc=uc+sxk(3)-0.5*sxk(2)
        wc=wc+sxm(3)-0.5*sxm(2)
        bgc=bgx(n+1)
        go to 20
        19 q(n+1) = q(n)+(sxm(1)+2.0*sxm(2)+2.0*sxm(3) &
            & +sxm(4))/6.0
        p(n+1) = p(n)+(sxk(1)+2.0*sxk(2)+2.0*sxk(3) &
            & +sxk(4))/6.0
        !
        if(nonrel.ne.1) then
            pp(n+1)= t*q(n+1)*(cin*(e-bgc)+1.0)-xk*p(n+1)
        else
            pp(n+1)= t*q(n+1)-xk*p(n+1)
        endif
        !
        qp(n+1)= xk*q(n+1)-t*(e-bgc)*p(n+1)
        24 x=x+dx
        n=n+1
        if (n-6) 25,26,26
        !
        !     milne method
        !
        26 x=x+dx
        t=dexp(x)
        !
        27 unp = p(n-5)+0.3*dx*(11.*pp(n)-14.*pp(n-1) &
            & +26.*pp(n-2)-14.*pp(n-3)+11.0*pp(n-4))
        !
        wnp = q(n-5)+0.3*dx*(11.0*qp(n)-14.0*qp(n-1) &
            & +26.0*qp(n-2)-14.0*qp(n-3)+11.0*qp(n-4))
        nit=0
        !
        33 continue
        !
        if(nonrel.ne.1) then
            pp(n+1)=t*(cin*(e-bgx(n+1))+1.0)*wnp-xk*unp
        else
            pp(n+1)=t*wnp-xk*unp
        endif
        !
        qp(n+1)=xk*wnp-t*(e-bgx(n+1))*unp
        !
        unp2 = p(n-3)+(7.0*pp(n+1)+32.0*pp(n) &
            & +12.0*pp(n-1)+32.0*pp(n-2) &
            & +7.0*pp(n-3))*2.0*dx/45.0
        !
        wnp2 = q(n-3)+(7.0*qp(n+1)+32.0*qp(n) &
            & +12.0*qp(n-1)+32.0*qp(n-2) &
            & +7.0*qp(n-3))*2.0*dx/45.0
        !
        if(dabs(test*(unp2-unp))-dabs(unp2)) 30,30,31
        30 if(dabs(test*(wnp2-wnp))-dabs(wnp2)) 32,32,31
        !
        31 if (nit-5) 81,32,81
        81 nit=nit+1
        wnp=wnp2
        unp=unp2
        go to 33
        !
        32 q(n+1)=wnp2
        p(n+1)=unp2
        n=n+1
        if (n-nnk) 26,34,34
        34 ratfg=q(jri)/p(jri)
        !
        return
end
!
subroutine cei(f2,f4,f1,f3,r,n,lambda,l2,l4,l1,l3,dx,rws,result)
    ! ====================================================================
    implicit double precision (a-h,o-z)
    !
    !     calculate coulomb and exchange integrals
    !     (not too) closely following Zare, Wood, and Company
    !
    !        P. Marksteiner
    !
    !  result = int( int( f2(R) *f4(R) * R_<**lambda/R_>**(lambda+1) *
    !                     f1(R')*f3(R') ))
    !
    parameter (nrad=250,ndim=nrad)
    !
    dimension rl(ndim),rmlp1(ndim)
    dimension arg1(ndim),arg2(ndim),arg3(ndim),arg4(ndim)
    !
    dimension f1(1),f2(1),f3(1),f4(1),r(1)
    !
    double precision l1,l2,l3,l4,ll
    !
    m=n
    do 1 i=1,m
        rl(i)=r(i)**lambda
        rmlp1(i)=1./(rl(i)*r(i))
        arg1(i)=f2(i)*f4(i)*rl(i)
        1 continue
        !
        ll=l2+l4+lambda
        call dintg(ll,1,arg1,arg2,r,dx,m,rws)
        ! arg2 contains int from r=0 to r(i)
        ll=ll+1
        !
        do 2 i=1,m
            arg2(i)=arg2(i)*f1(i)*f3(i)*rmlp1(i)
            2 continue
            !
            ll=ll+l1+l3-lambda-1
            !
            do 3 i=1,m
                arg3(i)=f2(i)*f4(i)*rmlp1(i)
                3 continue
                !
                ll=l2+l4-lambda-1
                call dintg(ll,-1,arg3,arg4,r,dx,m,rws)
                ! arg4 contains int. from r(i) to rws
                ll=ll+1
                !
                do 4 i=1,m
                    arg4(i)=arg4(i)*f1(i)*f3(i)*rl(i)
                    4 continue
                    !
                    ll=ll+l1+l3+lambda
                    do 5 i=1,m
                        arg2(i)=arg2(i)+arg4(i)
                        5 continue
                        ! ll = l1+l2+l3+l4 for both arg2 and arg4
                        result=sintg(ll,arg2,r,dx,m)
                        !
                        return
end
!
double precision function sintg(ll,fct,r,dx,n)
    ! ========================================
    !
    ! integration of fct over r using Simpson integration
    ! r(i)=r0*exp(dx*(i-1))
    !
    implicit double precision (a-h,o-z)
    !
    dimension fct(1),r(1)
    double precision ll
    !
    data tiny/1.0d-20/
    !
    if(ll+1.0.le.tiny)then
        !$omp critical(rccvmat_error_io)
        write(9,*) ' sintg: ll+1=',ll+1
        !$omp end critical(rccvmat_error_io)
        sum=0.
    else
        rll=r(1)**ll
        if(rll.le.tiny)then
            sum=0.
        else
            fact=fct(1)/rll
            sum=fact*(r(1)**(ll+1))/(ll+1)
        endif
    endif
    !
    x0=fct(1)*r(1)
    do 100 i=3,n,2
        x1=fct(i-1)*r(i-1)
        x2=fct(i)*r(i)
        sum=sum+dx*(x0+4.d0*x1+x2)
        x0=x2
        100 continue
        sintg=sum/3.d0
        if(mod(n,2).eq.0)then
            sintg=sintg+(fct(n)+fct(n-1))/2.d0*(r(n)-r(n-1))
        endif
        return
end
!
subroutine dintg(ll,idir,fct,yint,r,dx,n,rws)
    ! =================================================
    ! integration of fct(i) to yield yint(i)
    ! r(i)=r0*exp(dx*(i-1))
    !
    implicit double precision (a-h,o-z)
    !
    dimension fct(1),yint(1),r(1)
    double precision ll
    !
    data tiny/1.0d-20/
    !
    if(idir.gt.0)then
        !
        if(ll+1.0.le.tiny)then
            !$omp critical(rccvmat_error_io)
            write(9,*) ' dintg: ll+1=',ll+1
            !$omp end critical(rccvmat_error_io)
            sum=0.
        else
            rll=r(1)**ll
            if(rll.le.tiny)then
                sum=0.
            else
                fact=fct(1)/rll
                sum=fact*(r(1)**(ll+1))/(ll+1)
            endif
        endif
        yint(1)=sum
        !
        x0=fct(1)*r(1)
        do 100 i=2,n
            x1=fct(i)*r(i)
            ! trapezoidal rule:
            sum=sum+dx*(x0+x1)/2.d0
            yint(i)=sum
            x0=x1
            100 continue
            !
        else
            !
            yint(n)=0.
            sum=0.
            x1=fct(n)*r(n)
            !
            do 500 i=n-1,1,-1
                x0=fct(i)*r(i)
                sum=sum+dx*(x0+x1)/2.d0
                yint(i)=sum
                if(i.eq.n-3)then
                    call inter1(r(n-3),yint(n-3),4,1,rws,corr)
                    sum=sum-corr
                    do 490 j=n-3,n
                        490 yint(j)=yint(j)-corr
                endif
                x1=x0
                500 continue
                !
    endif
    return
end
!
subroutine inter1(r,p,n,id,rs,ps)
    ! =====================================
    implicit double precision (a-h,o-z)
    !
    !     interpolate via Lagrange
    !
    dimension r(n),p(n)
    ps=0.d0
    do 1 j=1,n,id
        term=1.d0
        denom=1.d0
        do 2 i=1,n,id
            if(i.eq.j) go to 2
            denom=denom*(r(j)-r(i))
            term=term*(rs-r(i))
            2 continue
            1 ps=ps+term *p(j)/denom
            return
end
!
subroutine sbf(e,r,fb,fn)
    ! =============================
    ! spherical Bessel and Neuman functions for            e > 0
    ! modified spherical Bessel and Neuman functions for   e < 0
    !
    implicit double precision (a-h,o-z)
    include 'l.par'
    !
    complex(kind=kind(0d0)) cfb(0:lmax+1),cfn(0:lmax+1)
    complex(kind=kind(0d0)) ecompl,eroot,x1,x2,sinx,cosx,cimmi
    dimension  fb(0:lmax+1),fn(0:lmax+1)
    !
    data cimmi/(0.0d0,-1.0d0)/
    !
    ecompl=cmplx(e,0.d0,kind=kind(0d0))
    eroot=sqrt(ecompl)
    x1=eroot*r
    x2=x1*x1
    sinx=sin(x1)
    cosx=cos(x1)
    !
    cfb(0)= sinx/x1
    cfb(1)= sinx/x2 - cosx/x1
    cfn(0)=-cosx/x1
    cfn(1)=-cosx/x2 - sinx/x1
    !
    do 5 l=2,lmax+1
        tl=dble(2*l-1)
        cfb(l)=tl*cfb(l-1)/x1-cfb(l-2)
        5 cfn(l)=tl*cfn(l-1)/x1-cfn(l-2)
        !
        if(e.lt.0.) then
            cfn(0)=cfn(0)*cimmi
            do 10 l=1,lmax+1
                cfb(l)=cfb(l)*cimmi**l
                10 cfn(l)=cfn(l)*cimmi**(l+1)
        endif
        !
        do 15 l=0,lmax+1
            fb(l)=real(cfb(l))
            15 fn(l)=real(cfn(l))
            !
            return
end
!
subroutine sbf1(e,r,fb,fn)
    ! =============================
    ! spherical Bessel and Neuman functions for            e > 0
    ! modified spherical Bessel and Neuman functions for   e < 0
    !
    implicit double precision (a-h,o-z)
    include 'l.par'
    !
    dimension  fb(0:lmax+1),fn(0:lmax+1)
    !
    !
    if(e.gt.0.) then
        !
        eroot=dsqrt(e)
        x1=eroot*r
        x2=x1*x1
        sinx=dsin(x1)
        cosx=dcos(x1)
        !
        fb(0)= sinx/x1
        fb(1)= sinx/x2 - cosx/x1
        fn(0)=-cosx/x1
        fn(1)=-cosx/x2 - sinx/x1
        !
        do 5 l=2,lmax+1
            tl=dble(2*l-1)
            fb(l)=tl*fb(l-1)/x1-fb(l-2)
            5 fn(l)=tl*fn(l-1)/x1-fn(l-2)
            !
        else
            !
            eroot=dsqrt(-e)
            x1=eroot*r
            x2=x1*x1
            sinx=dsinh(x1)
            cosx=dcosh(x1)
            !
            fb(0)= sinx/x1
            fb(1)=-sinx/x2 + cosx/x1
            fn(0)= cosx/x1
            fn(1)=-cosx/x2 + sinx/x1
            !
            do 10 l=2,lmax+1
                tl=dble(2*l-1)
                fb(l)=-tl*fb(l-1)/x1+fb(l-2)
                10 fn(l)=-tl*fn(l-1)/x1+fn(l-2)
                !
    endif
    !
    return
end
!
subroutine rec3jj(thrcof,l2,l3,m2,m3,l1min,l1max,lmatch,ndim,ier)
    ! =====================================================================
    !  j1-recursion of 3j-coefficients
    ! recursive evaluation of 3j- and
    ! 6j-coefficients.  K. Schulten, R.G. Gordon.
    ! ref. in Comp. Phys. Commun. 11 (1976) 269
    !
    !
    implicit double precision  (a-h)
    implicit double precision  (o-z)
    double precision   l1, l2, l3, m1, m2, m3, l1min, l1max, newfac, lmatch
    dimension thrcof(ndim)
    !
    data  zero, eps, half, one /0d0,0.01d0,0.5d0,1d0/
    data two, three /2d0,3d0/
    !
    !  routine to generate set of 3j-coefficients   l1  l2  l3
    !                                               m1  m2  m3
    !  by recursion from l1min = max0(/l2-l3/,/m1/)
    !                 to l1max =       l2+l3
    !
    !  the resulting 3j-coefficients are stored as thrcof(l1-l1min+1)
    !
    !  for a discussion of the recursion equation used see K. Schulten
    !  and R.G. Gordon, J. Math. Phys. 16, 1961-1970 (1975), ibid. 16,
    !  1971-1988 (1975)
    !  for the sake of numerical stability the recursion will proceed
    !  simultaneously forwards and backwards, starting from l1min and
    !  l1max, respectively.
    !  lmatch is the l1-value at which forward and backward recursion are
    !  matched.
    !  ndim is the length of the array thrcof.
    !
    !  ier is set to -1 if l2-/m2/ or l3-/m3/ less than zero or not
    !                   integer, in which case all 3j-coefficients
    !                   vanish.
    !  ier is set to -2 if number of possible 3j-coefficients exceeds ndim
    !  ier is set to non-negative number otherwise (0 + times of rescaling)
    !
    !  tiny should be set close to the smallest positive floating point
    !  number which is representable on the computer.  srtiny is square
    !  root of tiny.
    !
    data tiny, srtiny  /1.0d-10,1.0d-05/
    !
    !  huge should be set close to the largest positive floating point
    !  number which is representable on the computer.  srhuge is
    !  square root of huge.
    !
    data  huge, srhuge /1.0d10,1.0d05/
    !
    lmatch = zero
    m1 = - m2 - m3
    !
    !  check relative magnitude of l- and m-values
    if(l2-dabs(m2)+eps) 5,1,1
    1 if(l3-dabs(m3)+eps) 5,2,2
    2 if(dmod(l2+dabs(m2)+eps,one).ge.eps+eps)   go to 5
    if(dmod(l3+dabs(m3)+eps,one).ge.eps+eps)   go to 5
    !
    !
    !
    !  limits for l1
    !
    l1min = dmax1(dabs(l2-l3),dabs(m1))
    l1max = l2 + l3
    if(l1min.lt.l1max-eps)   go to 20
    if(l1min.lt.l1max+eps)   go to 10
    !
    !
    !  this is reached if l2-/m2/ and l3-/m3/  less than zero or not integer
    !
    5 ier = - 1
    write(9,51) l2, l3, m1, m2, m3
    51 format(///1x,'3j-coefficients',9x,'l1',2f7.1/20x,3f7.1,4x, &
        & 'do not satisfy the condition l2-/m2/ and l3-/m3/ ge zero ', &
        & 'and integer')
    return
    !
    !
    !  this is reached in case that l1 can take only one value,
    !  i.e. l1min = l1max
    !
    10 ier = 0
    thrcof(1) = (-one) ** idint(dabs(l2+m2-l3+m3)+eps) / &
        & dsqrt(l1min + l2 + l3 + one)
    l1cmin = l1min
    l1cmax = l1max
    return
    !
    !
    !
    20 ier = 0
    nfin = idint(l1max-l1min+one+eps)
    if(ndim-nfin)  21, 23, 23
    !
    !  dimension of thrcof not large enough to hold all the coefficients
    !  required
    !
    21 ier = - 2
    write(9,22)  l2, l3, m1, m2, m3, nfin, ndim
    22 format(///1x,'3j-coefficients',9x,'l1',2f7.1/20x,3f7.1,4x, &
        & 'exceed storage provided  (',i4,',',i4,')')
    return
    !
    !
    !  starting forward recursion from l1min taking nstep1 steps
    !
    23 l1 = l1min
    thrcof(1) = srtiny
    sum1 = (l1+l1+one) * tiny
    !
    !
    lstep = 1
    30 lstep = lstep + 1
    l1 = l1 + one
    !
    !
    oldfac = newfac
    a1 = (l1+l2+l3+one) * (l1-l2+l3) * (l1+l2-l3) * (-l1+l2+l3+one)
    a2 = (l1+m1) * (l1-m1)
    newfac = dsqrt(a1*a2)
    if(l1.lt.one+eps)   go to 40
    !
    !
    dv = - l2*(l2+one) * m1 + l3*(l3+one) * m1 + l1*(l1-one) * (m3-m2)
    denom = (l1-one) * newfac
    !
    if(lstep-2)  32, 32, 31
    !
    31 c1old = dabs(c1)
    32 c1 = - (l1+l1-one) * dv / denom
    go to 50
    !
    !  if l1 = 1  (l1-1) has to be factored out of dv, hence
    !
    40 c1 = - (l1+l1-one) * l1 * (m3-m2) / newfac
    !
    50 if(lstep.gt.2)   go to 60
    !
    !
    !  if l1 = l1min + 1  the third term in the recursion equation vanishes
    !  , hence
    x = srtiny * c1
    thrcof(2) = x
    sum1 = sum1 + tiny * (l1+l1+one) * c1*c1
    if(lstep.eq.nfin)   go to 220
    go to 30
    !
    !
    60 c2 = - l1 * oldfac / denom
    !
    !  recursion to the next 3j-coefficient x
    !
    x = c1 * thrcof(lstep-1) + c2 * thrcof(lstep-2)
    thrcof(lstep) = x
    sumfor = sum1
    sum1 = sum1 + (l1+l1+one) * x*x
    if(lstep.eq.nfin)   go to 100
    !
    !  see if last unnormalized 3j-coefficient exceeds srhuge
    !
    if(dabs(x).lt.srhuge)   go to 80
    !
    !  this is reached if last 3j-coefficient larger than srhuge
    !  so that the recursion series thrcof(1), ... , thrcof(lstep)
    !  has to be rescaled to prevent overflow
    !
    ier = ier + 1
    do 70 i=1,lstep
        if(dabs(thrcof(i)).lt.srtiny)   thrcof(i) = zero
        70 thrcof(i) = thrcof(i) / srhuge
        sum1 = sum1 / huge
        sumfor = sumfor / huge
        x = x / srhuge
        !
        !  as long as /c1/ is decreasing the recursion proceeds towards
        !  increasing 3j-values and, hence, is numerically stable.  once
        !  an increase of /c1/ is detected the recursion direction is
        !  reversed.
        !
        80 if(c1old-dabs(c1))   100, 100, 30
        !
        !
        !  keep three 3j-coefficients around lmatch for the comparision with
        !  backward recursion.
        !
        100 lmatch = l1 - 1
        x1 = x
        x2 = thrcof(lstep-1)
        x3 = thrcof(lstep-2)
        nstep2 = nfin - lstep + 3
        !
        !
        !  starting backward recursion from l1max taking nstep2 steps, so
        !  that the forward and backward recursion overlap at three points
        !  l1 = lmatch+1, lmatch, lmatch-1.
        !
        nfinp1 = nfin + 1
        nfinp2 = nfin + 2
        nfinp3 = nfin + 3
        l1 = l1max
        thrcof(nfin) = srtiny
        sum2 = tiny * (l1+l1+one)
        !
        l1 = l1 + two
        lstep = 1
        110 lstep = lstep + 1
        l1 = l1 - one
        !
        oldfac = newfac
        a1s = (l1+l2+l3)*(l1-l2+l3-one)*(l1+l2-l3-one)*(-l1+l2+l3+two)
        a2s = (l1+m1-one) * (l1-m1-one)
        newfac = dsqrt(a1s*a2s)
        !
        dv = - l2*(l2+one) * m1 + l3*(l3+one) * m1 + l1*(l1-one) * (m3-m2)
        !
        denom = l1 * newfac
        c1 = - (l1+l1-one) * dv / denom
        if(lstep.gt.2)   go to 120
        !
        !  if l1 = l1max + 1  the third term in the recursion formula vanishes
        !
        y = srtiny * c1
        thrcof(nfin-1) = y
        sumbac = sum2
        sum2 = sum2 + tiny * (l1+l1-three) * c1*c1
        !
        go to 110
        !
        !
        120 c2 = - (l1 - one) * oldfac / denom
        !
        !  recursion to the next 3j-coefficient y
        !
        y = c1 * thrcof(nfinp2-lstep) + c2 * thrcof(nfinp3-lstep)
        !
        if(lstep.eq.nstep2)   go to 200
        !
        thrcof(nfinp1-lstep) = y
        sumbac = sum2
        sum2 = sum2 + (l1+l1-three) * y*y
        !
        !  see if last unnormalized 3j-coefficient exceeds srhuge
        !
        if(dabs(y).lt.srhuge)   go to 110
        !
        !  this is reached if the last 3j-coefficient larger than srhuge
        !  so that the recursion series thrcof(nfin), ... ,thrcof(nfin-lstep+1)
        !  has to be rescaled to prevent overflow
        !
        ier = ier + 1
        do 130 i=1,lstep
            index = nfin - i + 1
            if(dabs(thrcof(index)).lt.srtiny)   thrcof(index) = zero
            130 thrcof(index) = thrcof(index) / srhuge
            sum2 = sum2 / huge
            sumbac = sumbac / huge
            !
            !
            go to 110
            !
            !
            !  the forward recursion 3j-coefficients x1, x2, x3 are to be matched
            !  with the corresponding backward recursion values y1, y2, y3.
            !
            200 y3 = y
            y2 = thrcof(nfinp2-lstep)
            y1 = thrcof(nfinp3-lstep)
            !
            !
            !  determine now ratio such that yi = ratio * xi  (i=1,2,3) holds
            !  with minimal error.
            !
            ratio = ( x1*y1 + x2*y2 + x3*y3 ) / ( x1*x1 + x2*x2 + x3*x3 )
            nlim = nfin - nstep2 + 1
            !
            if(dabs(ratio).lt.one)   go to 211
            !
            do 210 n=1,nlim
                210 thrcof(n) = ratio * thrcof(n)
                sumuni = ratio * ratio * sumfor + sumbac
                go to 230
                !
                211 nlim = nlim + 1
                ratio = one / ratio
                do 212 n=nlim,nfin
                    212 thrcof(n) = ratio * thrcof(n)
                    sumuni = sumfor + ratio*ratio*sumbac
                    go to 230
                    !
                    220 sumuni = sum1
                    !
                    !
                    !  normalize 3j-coefficients
                    !
                    230 cnorm = one / dsqrt(sumuni)
                    !
                    !  sign convention for the last 3j-coefficient determines overall phase
                    !
                    sign1 = dsign(one,thrcof(nfin))
                    sign2 = (-one) ** idint(dabs(l2+m2-l3+m3)+eps)
                    if(sign1*sign2) 235,235,236
                    235 cnorm = - cnorm
                    !
                    236 if(dabs(cnorm).lt.one)   go to 250
                    !
                    do 240 n=1,nfin
                        240 thrcof(n) = cnorm * thrcof(n)
                        return
                        !
                        250 thresh = tiny / dabs(cnorm)
                        do 251 n=1,nfin
                            if(dabs(thrcof(n)).lt.thresh)   thrcof(n) = zero
                            251 thrcof(n) = cnorm * thrcof(n)
                            !
                            return
end
!
subroutine rec6j(sixcof,l2,l3,l4,l5,l6,l1min,l1max,lmatch,ndim, &
        & ier)
    ! ===================================================================
    !  j1-recursion of 6j-coefficients
    ! recursive evaluation of 3j- and
    ! 6j-coefficients.  K. Schulten, R.G. Gordon.
    ! ref. in Comp. Phys. Commun. 11 (1976) 269
    !
    !
    implicit double precision  (a-h)
    implicit double precision  (o-z)
    double precision l1,l2,l3,l4,l5,l6,l1min,l1max,newfac,lmatch
    dimension sixcof(ndim)
    !
    data  zero, eps, half, one /0d0,0.01d0,0.5d0,1d0/
    data  two, three /2d0,3d0/
    !
    !  routine to generate the set of 6j-coefficients    l1 l2 l3
    !                                                    l4 l5 l6
    !  by recursion from l1min = max0(/l2-l3/,/l5-l6/)
    !                 to l1max = min0( l2+l3 , l5+l6 )
    !
    !  the resulting 6j-coefficients are stored as sixcof(l1-l1min+1).
    !
    !  for a discussion of the recursion equation used see K. Schulten
    !  and R.G. Gordon, J. Math. Phys. 16, 1961-1970 (1975), ibid. 16,
    !  1971-1988 (1975)
    !  for the sake of numerical stability the recursion will proceed
    !  simultaneously forward and backwards, starting at l1min and
    !  l1max, respectively.
    !  lmatch is the l1-value at which forward and backward recursion
    !  are matched.  Its value will be returned, though it is not of
    !  actual use.
    !
    !  ndim is the length of the array sixcof.
    !
    !  ier is set to -1 if either no 6j-coefficient satisfies triangular
    !                  condition or if l2+l3+l5+l6 or l2+l4+l6 not
    !                  integer, in which case all 6j-coefficients
    !                  vanish.
    !  ier is set to -2 if the number of possible 6j-coefficients exceeds ndim
    !
    !  tiny should be set close to the smallest positive floating point
    !  number which is representable on the computer.  srtiny is square
    !  root of tiny.
    !
    data  tiny, srtiny  /1.0d-10, 1.0d-05/
    !
    !  huge should be set close to the largest positive floating point
    !  number which is representable on the computer.  srhuge is
    !  square root of huge.
    data  huge, srhuge  /1.0d10, 1.0d05/
    !
    lmatch = zero
    !
    !
    !
    !  check if 6j-coefficients obey selection rules
    !
    if(dmod(l2+l3+l5+l6+eps,one).ge.eps+eps)   go to 7
    if(dmod(l4+l2+l6+eps,one).ge.eps+eps)   go to 7
    !
    if( l4+l2-l6)  7,1,1
    1 if( l4-l2+l6)  7,2,2
    2 if(-l4+l2+l6)  7,3,3
    !
    3 if( l4+l3-l5)  7,4,4
    4 if( l4-l3+l5)  7,5,5
    5 if(-l4+l3+l5)  7,6,6
    !
    !  limits for l1
    !
    6 l1min = dmax1(dabs(l2-l3),dabs(l5-l6))
    l1max = dmin1(l2+l3,l5+l6)
    if(l1min.lt.l1max-eps)   go to 20
    if(l1min.lt.l1max+eps)   go to 10
    !
    !
    !  this is reached if the triangular condition not satisfied
    !  or if l2+l3+l5+l6 or l2+l4+l6 not integer
    !
    7 ier = - 1
    write(9,71) l2, l3, l4, l5, l6
    71 format(///1x,'6j-coefficients',9x,'l1',2f7.1,4x, &
        & 'do not satisfy triangular conditions or'/20x,3f7.1,4x, &
        & 'l2+l3+l5+l6 or l2+l4+l6 not integer')
    return
    !
    !
    !  this is reached in case that l1 can take only one value
    !
    10 ier = 0
    sixcof(1) = (-one) ** idint(l2+l3+l5+l6+eps) / &
        & dsqrt((l1min+l1min+one)*(l4+l4+one))
    l1cmin = l1min
    l1cmax = l1max
    return
    !
    !
    20 ier = 0
    nfin = idint(l1max-l1min+one+eps)
    if(ndim-nfin)   21, 23, 23
    !
    !  this is reached if array sixcof not large enough to hold all
    !  6j - coefficients required
    !
    21 ier = - 2
    write(9,22)  l2, l3, l4, l5, l6, nfin, ndim
    22 format(///1x,'6j-coefficients',9x,'l1',2f7.1/20x,3f7.1,4x, &
        & 'exceed storage provided  (',i4,',',i4,')')
    return
    !
    !
    !  start of forward recursion
    23 l1 = l1min
    sixcof(1) = srtiny
    sum1 = (l1+l1+one) * tiny
    !
    lstep = 1
    30 lstep = lstep + 1
    l1 = l1 + one
    !
    oldfac = newfac
    a1 = (l1+l2+l3+one) * (l1-l2+l3) * (l1+l2-l3) * (-l1+l2+l3+one)
    a2 = (l1+l5+l6+one) * (l1-l5+l6) * (l1+l5-l6) * (-l1+l5+l6+one)
    newfac = dsqrt(a1*a2)
    !
    if(l1.lt.one+eps)   go to 40
    !
    dv = two * ( l2*(l2+one)*l5*(l5+one) + l3*(l3+one)*l6*(l6+one) &
        & - l1*(l1-one)*l4*(l4+one) ) &
        & - (l2*(l2+one) + l3*(l3+one) - l1*(l1-one)) &
        & * (l5*(l5+one) + l6*(l6+one) - l1*(l1-one))
    !
    denom = (l1-one) * newfac
    !
    if(lstep-2)  32, 32, 31
    !
    31 c1old = dabs(c1)
    32 c1 = - (l1+l1-one) * dv / denom
    go to 50
    !
    !  if l1 = 1   (l1 - 1) has to be factored out of dv, hence
    !
    40 c1 = - two * ( l2*(l2+one) + l5*(l5+one) - l4*(l4+one) ) &
        & / newfac
    !
    50 if(lstep.gt.2)   go to 60
    !
    !  if l1 = l1min + 1 the third term in the recursion equation vanishes
    !
    x = srtiny * c1
    sixcof(2) = x
    sum1 = sum1 + tiny * (l1+l1+one) * c1 * c1
    !
    if(lstep.eq.nfin)   go to 220
    go to 30
    !
    !
    60 c2 = - l1 * oldfac / denom
    !
    !  recursion to the next 6j - coefficient x
    !
    x = c1 * sixcof(lstep-1) + c2 * sixcof(lstep-2)
    sixcof(lstep) = x
    !
    sumfor = sum1
    sum1 = sum1 + (l1+l1+one) * x * x
    if(lstep.eq.nfin)   go to 100
    !
    !  see if last unnormalized 6j-coefficient exceeds srhuge
    !
    if(dabs(x).lt.srhuge)   go to 80
    !
    !  this is reached if the last 6j-coefficient larger than srhuge
    !  so that the recursion series sixcof(1), ... ,sixcof(lstep)
    !  has to be rescaled to prevent overflow
    !
    ier = ier + 1
    do 70 i=1,lstep
        if(dabs(sixcof(i)).lt.srtiny)   sixcof(i) = zero
        70 sixcof(i) = sixcof(i) / srhuge
        sum1 = sum1 / huge
        sumfor = sumfor / huge
        x = x / srhuge
        !
        !
        !  as long as the coefficient /c1/ is decreasing the recursion proceeds
        !  towards increasing 6j-values and, hence, is numerically stable.
        !  once an increase of /c1/ is detected, the recursion direction is
        !  reversed.
        !
        80 if(c1old-dabs(c1))   100, 100, 30
        !
        !
        !  keep three 6j-coefficients around lmatch for the comparision later
        !  with backward recursion.
        !
        100 lmatch = l1 - 1
        x1 = x
        x2 = sixcof(lstep-1)
        x3 = sixcof(lstep-2)
        !
        !  starting backward recursion from l1max taking nstep2 steps, so
        !  that the forward and backward recursion overlap at the three points
        !  l1 = lmatch+1, lmatch, lmatch-1.
        !
        nfinp1 = nfin + 1
        nfinp2 = nfin + 2
        nfinp3 = nfin + 3
        nstep2 = nfin - lstep + 3
        l1 = l1max
        !
        sixcof(nfin) = srtiny
        sum2 = (l1+l1+one) * tiny
        !
        !
        l1 = l1 + two
        lstep = 1
        110 lstep = lstep + 1
        l1 = l1 - one
        !
        oldfac = newfac
        a1s = (l1+l2+l3)*(l1-l2+l3-one)*(l1+l2-l3-one)*(-l1+l2+l3+two)
        a2s = (l1+l5+l6)*(l1-l5+l6-one)*(l1+l5-l6-one)*(-l1+l5+l6+two)
        newfac = dsqrt(a1s*a2s)
        !
        dv = two * ( l2*(l2+one)*l5*(l5+one) + l3*(l3+one)*l6*(l6+one) &
            & - l1*(l1-one)*l4*(l4+one) ) &
            & - (l2*(l2+one) + l3*(l3+one) - l1*(l1-one)) &
            & * (l5*(l5+one) + l6*(l6+one) - l1*(l1-one))
        !
        denom = l1 * newfac
        c1 = - (l1+l1-one) * dv / denom
        if(lstep.gt.2)   go to 120
        !
        !  if l1 = l1max + 1 the third term in the recursion equation vanishes
        !
        y = srtiny * c1
        sixcof(nfin-1) = y
        if(lstep.eq.nstep2)   go to 200
        sumbac = sum2
        sum2 = sum2 + (l1+l1-three) * c1 * c1 * tiny
        go to 110
        !
        !
        120 c2 = - (l1-one) * oldfac / denom
        !
        !  recursion to the next 6j - coefficient y
        !
        y = c1 * sixcof(nfinp2-lstep) + c2 * sixcof(nfinp3-lstep)
        if(lstep.eq.nstep2)   go to 200
        sixcof(nfinp1-lstep) = y
        sumbac = sum2
        sum2 = sum2 + (l1+l1-three) * y * y
        !
        !  see if last unnormalized 6j-coefficient exceeds srhuge
        !
        if(dabs(y).lt.srhuge)   go to 110
        !
        !  this is reached if the last 6j-coefficient larger than srhuge
        !  so that the recursion series sixcof(nfin), ... ,sixcof(nfin-lstep+1)
        !  has to be rescaled to prevent overflow
        !
        ier = ier + 1
        do 130 i=1,lstep
            index = nfin-i+1
            if(dabs(sixcof(index)).lt.srtiny)   sixcof(index) = zero
            130 sixcof(index) = sixcof(index) / srhuge
            sumbac = sumbac / huge
            sum2 = sum2 / huge
            !
            go to 110
            !
            !
            !  the forward recursion 6j-coefficients x1, x2, x3 are to be matched
            !  with the corresponding backward recursion values y1, y2, y3.
            !
            200 y3 = y
            y2 = sixcof(nfinp2-lstep)
            y1 = sixcof(nfinp3-lstep)
            !
            !
            !  determine now ratio such that yi = ratio * xi  (i=1,2,3) holds
            !  with minimal error.
            !
            ratio = ( x1*y1 + x2*y2 + x3*y3 ) / ( x1*x1 + x2*x2 + x3*x3 )
            nlim = nfin - nstep2 + 1
            !
            if(dabs(ratio).lt.one)   go to 211
            !
            do 210 n=1,nlim
                210 sixcof(n) = ratio * sixcof(n)
                sumuni = ratio * ratio * sumfor + sumbac
                go to 230
                !
                211 nlim = nlim + 1
                ratio = one / ratio
                do 212 n=nlim,nfin
                    212 sixcof(n) = ratio * sixcof(n)
                    sumuni = sumfor + ratio*ratio*sumbac
                    go to 230
                    !
                    220 sumuni = sum1
                    !
                    !
                    !  normalize 6j-coefficients
                    !
                    230 cnorm = one / dsqrt((l4+l4+one)*sumuni)
                    !
                    !  sign convention for last 6j-coeff. determines the overall phase
                    !
                    sign1 = dsign(one,sixcof(nfin))
                    sign2 = (-one) ** idint(l2+l3+l5+l6+eps)
                    if(sign1*sign2) 235,235,236
                    235 cnorm = - cnorm
                    !
                    236 if(dabs(cnorm).lt.one)   go to 250
                    !
                    do 240 n=1,nfin
                        240 sixcof(n) = cnorm * sixcof(n)
                        return
                        !
                        250 thresh = tiny / dabs(cnorm)
                        do 251 n=1,nfin
                            if(dabs(sixcof(n)).lt.thresh)   sixcof(n) = zero
                            251 sixcof(n) = cnorm * sixcof(n)
                            !
                            return
end
