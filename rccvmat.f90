module rcvvmat_module
  implicit none

  integer, parameter :: dp = selected_real_kind(15, 307)
  integer, parameter :: nrad = 250
  integer, parameter :: nemax = 15, nemax2 = 2*nemax
  integer, parameter :: lvmax = 2
  integer, parameter :: lcore = 2
  integer, parameter :: lmax = lcore + 2*lvmax + 2
  integer, parameter :: lmax2 = 2*lmax

  real(dp), parameter :: tiny = 1.0e-10_dp
  real(dp), parameter :: small = 0.01_dp
  real(dp), parameter :: half = 0.5_dp
  real(dp), parameter :: csmall = 274.0746_dp
  real(dp), parameter :: chuge = 1.0e8_dp

contains

  recursive subroutine wafu(en, rl, rlb, rj, v, rs, x0, dx, &
                            rmt, nmt, rws, nws, p, q, norm, &
                            nval, nonrel, pun, lval, coef, kout)
    ! ================================================
    real(dp), intent(in) :: en, v(nrad), rs(nrad)
    real(dp), intent(in) :: x0, dx, rmt, rws, coef
    integer, intent(in) :: rl(-lmax-1:lmax)
    integer, intent(in) :: rlb(-lmax-1:lmax)
    integer, intent(in) :: rj(-lmax-1:lmax)
    integer, intent(in) :: nmt, nws, norm, nval
    integer, intent(in) :: nonrel, pun, lval, kout
    real(dp), intent(out) :: p(nrad,-lmax-1:lmax)
    real(dp), intent(out) :: q(nrad,-lmax-1:lmax)

    real(dp) :: rr(nrad)
    real(dp) :: vint(-lmax-1:lmax), eta(-lmax-1:lmax)
    real(dp) :: tanx(-lmax-1:lmax), ratx(-lmax-1:lmax)
    real(dp) :: fb(0:lmax+1), fn(0:lmax+1)
    real(dp) :: fb1(0:lmax+1), fn1(0:lmax+1)
    real(dp) :: clight, esign, ekappa, sk, yk, yk2
    real(dp) :: ratfg, tane, a1, b1, cose, sine
    real(dp) :: r, x1, x2, qint
    integer :: lact, kap, l, lb, i

    ! Initialize entries beyond the computed radial range.
    p = 0.0_dp
    q = 0.0_dp
    rr = 0.0_dp
    vint = 0.0_dp
    eta = 0.0_dp
    tanx = 0.0_dp
    ratx = 0.0_dp

    if (nonrel == 1) then
      clight = chuge
    else
      clight = csmall
    end if

    if (en == 0.0_dp) then
      write(9,*) 'wafu: zero-energy Bessel limit is not implemented.'
      stop 1
    end if

    if (en > 0.0_dp) then
      esign = 1.0_dp
      ekappa = sqrt(en)
    else
      esign = -1.0_dp
      ekappa = sqrt(-en)
    end if

    call sbf1(en, rmt, fb, fn)

    if (nval == 1) then
      lact = lval
    else
      lact = lmax
    end if

    do kap = -lact-1, lact
      if (kap == 0) cycle

      l = rl(kap)
      lb = rlb(kap)

      if (kap > 0) then
        sk = ekappa
      else
        sk = -esign*ekappa
      end if

      yk = sqrt(real(kap*kap,dp)-coef)

      if (nonrel == 1) then
        yk = real(l+1,dp)
        lb = l+1
        sk = -esign*ekappa
      end if

      yk2 = 2.0_dp*yk

      call comdir(en, kap, v, nmt, nws, dx, x0, &
                  q(:,kap), p(:,kap), ratfg, nonrel)

      tane = (ratfg*fb(l)-sk*fb(lb)) / &
             (ratfg*fn(l)-sk*fn(lb))
      ratx(kap) = ratfg
      tanx(kap) = tane

      ! valence or continuum normalization
      if (nval == 1) then
        a1 = sk*ekappa*(fn(lb)-fb(lb)/tane)*rmt / &
             q(nmt,kap)/clight
        b1 = ekappa*(fn(l)-fb(l)/tane)*rmt/p(nmt,kap)
      else
        eta(kap) = atan(tane)
        cose = cos(eta(kap))
        sine = sin(eta(kap))
        a1 = sk*(cose*fb(lb)-sine*fn(lb))*rmt / &
             q(nmt,kap)/clight
        b1 = (cose*fb(l)-sine*fn(l))*rmt/p(nmt,kap)

        ! Original disabled phase-adjustment code:
        ! if(b1.lt.0.) then
        !   if(eta(kap).gt.pi) then
        !     eta(kap)=eta(kap)-pi
        !   else
        !     eta(kap)=eta(kap)+pi
        !   endif
        !   goto 310
        ! endif
      end if

      do i = 1, nmt
        p(i,kap) = p(i,kap)*b1
        q(i,kap) = q(i,kap)*a1
        rr(i) = p(i,kap)**2 + q(i,kap)**2
      end do

      ! set up the wavefunctions beyond the muffin tin radius
      do i = nmt+1, nws+1
        r = rs(i)
        call sbf1(en, r, fb1, fn1)

        if (nval == 1) then
          q(i,kap) = sk*ekappa*(fn1(lb)-fb1(lb)/tane)*r/clight
          p(i,kap) = ekappa*(fn1(l)-fb1(l)/tane)*r
        else
          q(i,kap) = sk*(cose*fb1(lb)-sine*fn1(lb))*r/clight
          p(i,kap) = (cose*fb1(l)-sine*fn1(l))*r
        end if

        rr(i) = p(i,kap)**2 + q(i,kap)**2
      end do

      if (nval == 2) cycle

      ! normalize valence wavefuntions according to norm
      if (norm == 0) then
        vint(kap) = sintg(yk2, rr, rs, dx, nmt)
      else
        x1 = sintg(yk2, rr, rs, dx, nws-1)
        x2 = sintg(yk2, rr, rs, dx, nws)
        vint(kap) = x1 + (x2-x1)*(rws-rs(nws-1)) / &
                    (rs(nws)-rs(nws-1))
      end if

      if (vint(kap) <= 0.0_dp) then
        write(9,*) 'wafu: nonpositive normalization, kappa=',kap
        stop 1
      end if

      qint = sqrt(1.0_dp/vint(kap))
      p(:,kap) = p(:,kap)*qint
      q(:,kap) = q(:,kap)*qint
    end do

    if (kout == 1) then
      write(pun,90)

      if (nval == 1) then
        write(pun,101) (kap,kap=-lact-1,-1), (kap,kap=1,lact)
        write(pun,102) (ratx(kap),kap=-lact-1,-1), &
                       (ratx(kap),kap=1,lact)
        write(pun,100)
        write(pun,101) (kap,kap=-lact-1,-1), (kap,kap=1,lact)
        write(pun,102) (tanx(kap),kap=-lact-1,-1), &
                       (tanx(kap),kap=1,lact)
      else
        write(pun,101) (kap,kap=-1,-lact-1,-1)
        write(pun,102) (ratx(kap),kap=-1,-lact-1,-1)
        write(pun,104) (kap,kap=1,lact)
        write(pun,105) (ratx(kap),kap=1,lact)
        write(pun,103)
        write(pun,101) (kap,kap=-1,-lact-1,-1)
        write(pun,102) (eta(kap),kap=-1,-lact-1,-1)
        write(pun,104) (kap,kap=1,lact)
        write(pun,105) (eta(kap),kap=1,lact)
      end if
    end if

90  format(/1x,'CF/G RATIO'/)
100 format(/1x,'TANGENT PHASESHIFTS'/)
101 format(2x,12(5x,i3,5x))
102 format(2x,12d13.5)
103 format(/1x,'PHASESHIFTS'/)
104 format(15x,11(6x,i2,5x))
105 format(15x,11d13.5)
  end subroutine wafu


  recursive subroutine comdir(e1, kappa, za, nrc, nnk, dx, x0, &
                             q, p, ratfg, nonrel)
    ! ======================================================================
    !
    ! integration of relativistic radial dirac equations by milne
    ! method and calculation of ratio cf/g
    real(dp), intent(in) :: e1, za(nrad), dx, x0
    integer, intent(in) :: kappa, nrc, nnk, nonrel
    real(dp), intent(out) :: q(nrad), p(nrad), ratfg

    real(dp) :: bgx(nrad), sxk(4), sxm(4)
    real(dp) :: pp(nrad), qp(nrad)
    real(dp) :: xk, e, stval, z2, tc, u, c, cin, hoc
    real(dp) :: x, xc, bgc, wc, uc, t
    real(dp) :: unp, wnp, unp2, wnp2
    real(dp), parameter :: test = 1.0e5_dp
    integer :: kap, jri, lkap, n, ik, nit

    p = 0.0_dp
    q = 0.0_dp
    pp = 0.0_dp
    qp = 0.0_dp
    bgx = 0.0_dp
    bgx(1:nnk) = za(1:nnk)

    kap = kappa
    xk = real(kap,dp)
    jri = nrc
    e = e1
    stval = x0
    z2 = -bgx(1)*exp(stval)
    tc = exp(stval)
    cin = 0.0_dp

    if (nonrel == 1) then
      if (kap < 0) then
        lkap = -kap-1
      else
        lkap = kap
      end if

      kap = -lkap-1
      xk = real(kap,dp)
      u = -0.5_dp*z2/real(lkap+1,dp)
      p(1) = 1.0e-20_dp
      q(1) = u*1.0e-20_dp
    else
      c = csmall
      cin = 1.0_dp/(c*c)
      hoc = z2/c

      if (abs(hoc/xk) <= 0.05_dp) then
        u = (xk+abs(xk))/hoc - 0.5_dp*hoc/abs(xk)
      else
        u = (xk+sqrt(xk*xk-hoc*hoc))/hoc
      end if

      p(1) = 1.0e-20_dp
      q(1) = c*u*1.0e-20_dp
    end if

    ! eq. 4.92
    if (nonrel /= 1) then
      pp(1) = tc*(cin*(e-bgx(1))+1.0_dp)*q(1)-xk*p(1)
    else
      pp(1) = tc*q(1)-xk*p(1)
    end if

    ! eq. 4.90
    qp(1) = xk*q(1)-tc*(e-bgx(1))*p(1)

    ! eq. 4.91
    ! runge-kutta method
    x = stval
    n = 1

    do while (n < 6)
      ik = 0
      xc = x
      bgc = bgx(n)
      wc = q(n)
      uc = p(n)

      do
        ik = ik+1
        t = exp(xc)

        if (nonrel /= 1) then
          sxk(ik) = dx*(-xk*uc+t*wc*(cin*(e-bgc)+1.0_dp))
        else
          sxk(ik) = dx*(-xk*uc+t*wc)
        end if
        sxm(ik) = dx*(xk*wc-t*(e-bgc)*uc)

        select case (ik)
        case (1)
          xc = xc+0.5_dp*dx
          uc = uc+0.5_dp*sxk(1)
          wc = wc+0.5_dp*sxm(1)
          bgc = 0.5_dp*(bgc+bgx(n+1))
        case (2)
          uc = uc+0.5_dp*(sxk(2)-sxk(1))
          wc = wc+0.5_dp*(sxm(2)-sxm(1))
        case (3)
          xc = xc+0.5_dp*dx
          uc = uc+sxk(3)-0.5_dp*sxk(2)
          wc = wc+sxm(3)-0.5_dp*sxm(2)
          bgc = bgx(n+1)
        case (4)
          exit
        end select
      end do

      q(n+1) = q(n)+(sxm(1)+2.0_dp*sxm(2) + &
                    2.0_dp*sxm(3)+sxm(4))/6.0_dp
      p(n+1) = p(n)+(sxk(1)+2.0_dp*sxk(2) + &
                    2.0_dp*sxk(3)+sxk(4))/6.0_dp

      if (nonrel /= 1) then
        pp(n+1) = t*q(n+1)*(cin*(e-bgc)+1.0_dp)-xk*p(n+1)
      else
        pp(n+1) = t*q(n+1)-xk*p(n+1)
      end if
      qp(n+1) = xk*q(n+1)-t*(e-bgc)*p(n+1)

      x = x+dx
      n = n+1
    end do

    ! milne method
    do while (n < nnk)
      x = x+dx
      t = exp(x)

      unp = p(n-5)+0.3_dp*dx*(11.0_dp*pp(n) - &
            14.0_dp*pp(n-1)+26.0_dp*pp(n-2) - &
            14.0_dp*pp(n-3)+11.0_dp*pp(n-4))

      wnp = q(n-5)+0.3_dp*dx*(11.0_dp*qp(n) - &
            14.0_dp*qp(n-1)+26.0_dp*qp(n-2) - &
            14.0_dp*qp(n-3)+11.0_dp*qp(n-4))

      nit = 0
      do
        if (nonrel /= 1) then
          pp(n+1) = t*(cin*(e-bgx(n+1))+1.0_dp)*wnp-xk*unp
        else
          pp(n+1) = t*wnp-xk*unp
        end if
        qp(n+1) = xk*wnp-t*(e-bgx(n+1))*unp

        unp2 = p(n-3)+(7.0_dp*pp(n+1)+32.0_dp*pp(n) + &
               12.0_dp*pp(n-1)+32.0_dp*pp(n-2) + &
               7.0_dp*pp(n-3))*2.0_dp*dx/45.0_dp

        wnp2 = q(n-3)+(7.0_dp*qp(n+1)+32.0_dp*qp(n) + &
               12.0_dp*qp(n-1)+32.0_dp*qp(n-2) + &
               7.0_dp*qp(n-3))*2.0_dp*dx/45.0_dp

        if (abs(test*(unp2-unp)) <= abs(unp2)) then
          if (abs(test*(wnp2-wnp)) <= abs(wnp2)) exit
        end if

        ! Preserve the original iteration-limit behavior:
        ! accept after five corrections.
        if (nit == 5) exit
        nit = nit+1
        wnp = wnp2
        unp = unp2
      end do

      q(n+1) = wnp2
      p(n+1) = unp2
      n = n+1
    end do

    ratfg = q(jri)/p(jri)
  end subroutine comdir


  recursive subroutine cei(f2, f4, f1, f3, r, n, lambda, &
                           l2, l4, l1, l3, dx, rws, result)
    ! ====================================================================
    !
    ! calculate coulomb and exchange integrals
    ! (not too) closely following zare, wood and company
    !
    ! p. marksteiner
    !
    ! result = int( int( f2(R)*f4(R)*R_<**lambda/R_>**(lambda+1) *
    !                   f1(R')*f3(R') ))
    integer, intent(in) :: n, lambda
    real(dp), intent(in) :: f1(n), f2(n), f3(n), f4(n), r(n)
    real(dp), intent(in) :: l1, l2, l3, l4, dx, rws
    real(dp), intent(out) :: result

    real(dp) :: rl(n), rmlp1(n)
    real(dp) :: arg1(n), arg2(n), arg3(n), arg4(n)
    real(dp) :: ll
    integer :: i

    do i = 1, n
      rl(i) = r(i)**lambda
      rmlp1(i) = 1.0_dp/(rl(i)*r(i))
      arg1(i) = f2(i)*f4(i)*rl(i)
    end do

    ll = l2+l4+real(lambda,dp)
    call dintg(ll, 1, arg1, arg2, r, dx, n, rws)
    ! arg2 contains int from r=0 to r(i)

    do i = 1, n
      arg2(i) = arg2(i)*f1(i)*f3(i)*rmlp1(i)
      arg3(i) = f2(i)*f4(i)*rmlp1(i)
    end do

    ll = l2+l4-real(lambda,dp)-1.0_dp
    call dintg(ll, -1, arg3, arg4, r, dx, n, rws)
    ! arg4 contains int. from r(i) to rws

    do i = 1, n
      arg4(i) = arg4(i)*f1(i)*f3(i)*rl(i)
      arg2(i) = arg2(i)+arg4(i)
    end do

    ! ll = l1+l2+l3+l4 for both arg2 and arg4
    ll = l1+l2+l3+l4
    result = sintg(ll, arg2, r, dx, n)
  end subroutine cei


  recursive function sintg(ll, fct, r, dx, n) result(value)
    ! ========================================
    !
    ! integration of fct over r using simpson integration
    ! r(i)=r0*exp(dx*(i-1))
    integer, intent(in) :: n
    real(dp), intent(in) :: ll, fct(n), r(n), dx
    real(dp) :: value
    real(dp), parameter :: integration_tiny = 1.0e-20_dp
    real(dp) :: total, rll, fact, x0, x1, x2
    integer :: i

    if (ll+1.0_dp <= integration_tiny) then
      !$omp critical(rcvvmat_error_io)
      write(9,*) ' sintg: ll+1=',ll+1.0_dp
      !$omp end critical(rcvvmat_error_io)
      total = 0.0_dp
    else
      rll = r(1)**ll
      if (rll <= integration_tiny) then
        total = 0.0_dp
      else
        fact = fct(1)/rll
        total = fact*r(1)**(ll+1.0_dp)/(ll+1.0_dp)
      end if
    end if

    x0 = fct(1)*r(1)
    do i = 3, n, 2
      x1 = fct(i-1)*r(i-1)
      x2 = fct(i)*r(i)
      total = total+dx*(x0+4.0_dp*x1+x2)
      x0 = x2
    end do

    ! Preserve the original treatment of the origin contribution.
    value = total/3.0_dp

    if (mod(n,2) == 0) then
      value = value+(fct(n)+fct(n-1))*0.5_dp*(r(n)-r(n-1))
    end if
  end function sintg


  recursive subroutine dintg(ll, idir, fct, yint, r, dx, n, rws)
    ! =================================================
    !
    ! integration of fct(i) to yield yint(i)
    ! r(i)=r0*exp(dx*(i-1))
    integer, intent(in) :: idir, n
    real(dp), intent(in) :: ll, fct(n), r(n), dx, rws
    real(dp), intent(out) :: yint(n)

    real(dp), parameter :: integration_tiny = 1.0e-20_dp
    real(dp) :: total, rll, fact, x0, x1, corr
    integer :: i, j

    if (idir > 0) then
      if (ll+1.0_dp <= integration_tiny) then
        !$omp critical(rcvvmat_error_io)
        write(9,*) ' dintg: ll+1=',ll+1.0_dp
        !$omp end critical(rcvvmat_error_io)
        total = 0.0_dp
      else
        rll = r(1)**ll
        if (rll <= integration_tiny) then
          total = 0.0_dp
        else
          fact = fct(1)/rll
          total = fact*r(1)**(ll+1.0_dp)/(ll+1.0_dp)
        end if
      end if

      yint(1) = total
      x0 = fct(1)*r(1)

      do i = 2, n
        x1 = fct(i)*r(i)
        ! trapezoidal rule:
        total = total+dx*(x0+x1)*0.5_dp
        yint(i) = total
        x0 = x1
      end do
    else
      yint(n) = 0.0_dp
      total = 0.0_dp
      x1 = fct(n)*r(n)

      do i = n-1, 1, -1
        x0 = fct(i)*r(i)
        total = total+dx*(x0+x1)*0.5_dp
        yint(i) = total

        if (i == n-3) then
          call inter1(r(n-3:n), yint(n-3:n), 4, 1, rws, corr)
          total = total-corr
          do j = n-3, n
            yint(j) = yint(j)-corr
          end do
        end if

        x1 = x0
      end do
    end if
  end subroutine dintg


  recursive subroutine inter1(r, p, n, id, rs, ps)
    ! =====================================
    !
    ! interpolate via lagrange
    integer, intent(in) :: n, id
    real(dp), intent(in) :: r(n), p(n), rs
    real(dp), intent(out) :: ps
    real(dp) :: term, denom
    integer :: i, j

    ps = 0.0_dp
    do j = 1, n, id
      term = 1.0_dp
      denom = 1.0_dp
      do i = 1, n, id
        if (i == j) cycle
        denom = denom*(r(j)-r(i))
        term = term*(rs-r(i))
      end do
      ps = ps+term*p(j)/denom
    end do
  end subroutine inter1


  recursive subroutine sbf(e, r, fb, fn)
    ! =============================
    !
    ! spherical bessel and neuman functions for            e > 0
    ! modified spherical bessel and neuman functions for   e < 0
    real(dp), intent(in) :: e, r
    real(dp), intent(out) :: fb(0:lmax+1), fn(0:lmax+1)
    complex(dp) :: cfb(0:lmax+1), cfn(0:lmax+1)
    complex(dp) :: eroot, x1, x2, sinx, cosx
    complex(dp), parameter :: cimmi = (0.0_dp,-1.0_dp)
    real(dp) :: tl
    integer :: l

    if (e == 0.0_dp) stop 'sbf: zero energy is unsupported'

    eroot = sqrt(cmplx(e,0.0_dp,kind=dp))
    x1 = eroot*r
    x2 = x1*x1
    sinx = sin(x1)
    cosx = cos(x1)

    cfb(0) = sinx/x1
    cfb(1) = sinx/x2-cosx/x1
    cfn(0) = -cosx/x1
    cfn(1) = -cosx/x2-sinx/x1

    do l = 2, lmax+1
      tl = real(2*l-1,dp)
      cfb(l) = tl*cfb(l-1)/x1-cfb(l-2)
      cfn(l) = tl*cfn(l-1)/x1-cfn(l-2)
    end do

    if (e < 0.0_dp) then
      cfn(0) = cfn(0)*cimmi
      do l = 1, lmax+1
        cfb(l) = cfb(l)*cimmi**l
        cfn(l) = cfn(l)*cimmi**(l+1)
      end do
    end if

    fb = real(cfb,kind=dp)
    fn = real(cfn,kind=dp)
  end subroutine sbf


  recursive subroutine sbf1(e, r, fb, fn)
    ! =============================
    !
    ! spherical bessel and neuman functions for            e > 0
    ! modified spherical bessel and neuman functions for   e < 0
    real(dp), intent(in) :: e, r
    real(dp), intent(out) :: fb(0:lmax+1), fn(0:lmax+1)
    real(dp) :: eroot, x1, x2, sinx, cosx, tl
    integer :: l

    ! shyp(x)=0.5d0*(dexp(x)-dexp(-x))
    ! chyp(x)=0.5d0*(dexp(x)+dexp(-x))

    if (e == 0.0_dp) stop 'sbf1: zero energy is unsupported'

    eroot = sqrt(abs(e))
    x1 = eroot*r
    x2 = x1*x1

    if (e > 0.0_dp) then
      sinx = sin(x1)
      cosx = cos(x1)

      fb(0) = sinx/x1
      fb(1) = sinx/x2-cosx/x1
      fn(0) = -cosx/x1
      fn(1) = -cosx/x2-sinx/x1

      do l = 2, lmax+1
        tl = real(2*l-1,dp)
        fb(l) = tl*fb(l-1)/x1-fb(l-2)
        fn(l) = tl*fn(l-1)/x1-fn(l-2)
      end do
    else
      sinx = sinh(x1)
      cosx = cosh(x1)

      fb(0) = sinx/x1
      fb(1) = -sinx/x2+cosx/x1
      fn(0) = cosx/x1
      fn(1) = -cosx/x2+sinx/x1

      do l = 2, lmax+1
        tl = real(2*l-1,dp)
        fb(l) = -tl*fb(l-1)/x1+fb(l-2)
        fn(l) = -tl*fn(l-1)/x1+fn(l-2)
      end do
    end if
  end subroutine sbf1


  pure function factorial(n) result(value)
    integer, intent(in) :: n
    real(dp) :: value
    integer :: i

    value = 1.0_dp
    do i = 2, n
      value = value*real(i,dp)
    end do
  end function factorial


  pure function phase(n) result(value)
    integer, intent(in) :: n
    real(dp) :: value

    if (mod(abs(n),2) == 0) then
      value = 1.0_dp
    else
      value = -1.0_dp
    end if
  end function phase


  pure logical function triangle(a, b, c)
    real(dp), intent(in) :: a, b, c
    real(dp), parameter :: tol = 1.0e-8_dp

    triangle = .false.
    if (min(a,b,c) < 0.0_dp) return
    if (c > a+b+tol .or. c < abs(a-b)-tol) return
    if (abs(a+b+c-real(nint(a+b+c),dp)) > tol) return
    triangle = .true.
  end function triangle


  pure function delta(a, b, c) result(value)
    real(dp), intent(in) :: a, b, c
    real(dp) :: value

    value = 0.0_dp
    if (.not. triangle(a,b,c)) return

    value = sqrt(factorial(nint(a+b-c)) * &
                 factorial(nint(a-b+c)) * &
                 factorial(nint(-a+b+c)) / &
                 factorial(nint(a+b+c+1.0_dp)))
  end function delta


  pure function wigner3j(a, b, c, ma, mb, mc) result(value)
    ! Direct factorial-sum formula, replacing rec3jj.
    ! Suitable for the small angular momenta in this program.
    real(dp), intent(in) :: a, b, c, ma, mb, mc
    real(dp) :: value, prefactor, total, denominator
    integer :: z, zmin, zmax
    integer :: t1, t2, t3, t4, t5
    real(dp), parameter :: tol = 1.0e-8_dp

    value = 0.0_dp
    if (.not. triangle(a,b,c)) return
    if (abs(ma+mb+mc) > tol) return
    if (abs(ma) > a+tol .or. abs(mb) > b+tol .or. &
        abs(mc) > c+tol) return

    if (abs(a+ma-real(nint(a+ma),dp)) > tol) return
    if (abs(b+mb-real(nint(b+mb),dp)) > tol) return
    if (abs(c+mc-real(nint(c+mc),dp)) > tol) return

    prefactor = phase(nint(a-b-mc))*delta(a,b,c)* &
      sqrt(factorial(nint(a+ma))*factorial(nint(a-ma)) * &
           factorial(nint(b+mb))*factorial(nint(b-mb)) * &
           factorial(nint(c+mc))*factorial(nint(c-mc)))

    t1 = nint(a+b-c)
    t2 = nint(a-ma)
    t3 = nint(b+mb)
    t4 = nint(c-b+ma)
    t5 = nint(c-a-mb)

    zmin = max(0,-t4,-t5)
    zmax = min(t1,t2,t3)
    total = 0.0_dp

    do z = zmin, zmax
      denominator = factorial(z)*factorial(t1-z) * &
                    factorial(t2-z)*factorial(t3-z) * &
                    factorial(t4+z)*factorial(t5+z)
      total = total+phase(z)/denominator
    end do

    value = prefactor*total
  end function wigner3j


  pure function wigner6j(a, b, c, d, e, f) result(value)
    ! Direct Racah factorial-sum formula, replacing rec6j.
    real(dp), intent(in) :: a, b, c, d, e, f
    real(dp) :: value, prefactor, total, denominator
    integer :: t1, t2, t3, t4, u1, u2, u3
    integer :: z, zmin, zmax

    value = 0.0_dp
    if (.not. triangle(a,b,c)) return
    if (.not. triangle(a,e,f)) return
    if (.not. triangle(d,b,f)) return
    if (.not. triangle(d,e,c)) return

    prefactor = delta(a,b,c)*delta(a,e,f) * &
                delta(d,b,f)*delta(d,e,c)

    t1 = nint(a+b+c)
    t2 = nint(a+e+f)
    t3 = nint(d+b+f)
    t4 = nint(d+e+c)
    u1 = nint(a+b+d+e)
    u2 = nint(a+c+d+f)
    u3 = nint(b+c+e+f)

    zmin = max(t1,t2,t3,t4)
    zmax = min(u1,u2,u3)
    total = 0.0_dp

    do z = zmin, zmax
      denominator = factorial(z-t1)*factorial(z-t2) * &
                    factorial(z-t3)*factorial(z-t4) * &
                    factorial(u1-z)*factorial(u2-z)*factorial(u3-z)
      total = total+phase(z)*factorial(z+1)/denominator
    end do

    value = prefactor*total
  end function wigner6j


  subroutine wig3j(w3j, pun)
    ! ===================================
    !
    !                               j1  lambda  j2
    ! < kappa1 lambda kappa2 > = (                  )
    !                              1/2    0    -1/2
    !
    !                               lambda  j2   j1
    !                          = (                  )
    !                                 0    -1/2  1/2
    !
    ! convention for storage : w3j(kappa1,kappa2,lambda)
    real(dp), intent(out) :: &
      w3j(-lmax-1:lmax,-lmax-1:lmax,0:lmax2)
    integer, intent(in) :: pun
    real(dp) :: j1, j2
    integer :: kap1, kap2, lam, lamin

    w3j = 0.0_dp

    do kap1 = -lmax-1, lmax
      if (kap1 == 0) cycle
      j1 = real(abs(kap1),dp)-half

      do kap2 = -lmax-1, lmax
        if (kap2 == 0) cycle
        j2 = real(abs(kap2),dp)-half
        lamin = nint(abs(j1-j2))

        do lam = lamin, min(lmax2,nint(j1+j2))
          ! Preserve the original alternating-lambda selection.
          if (mod(lam-lamin,2) == 1) cycle
          w3j(kap1,kap2,lam) = wigner3j( &
            j1, real(lam,dp), j2, half, 0.0_dp, -half)
        end do
      end do
    end do
  end subroutine wig3j


  subroutine wig6j(w6j, j1, pun)
    ! ================================
    !
    ! wigner 6j coefficients
    !
    !       j'  lambda'  j2         lambda'  j1  j
    !     [                 ]  =  [                 ]
    !       j   lambda   j1         lambda   j2  j'
    !
    ! multiplied by (-)**(lambda+lambda'+1)
    !
    ! for given j1
    !
    ! convention for storage : w6j(l,l',l2,lambda,lambda')
    !
    ! with j =(2*l +1)/2        l =0,1,...,lvmax
    !      j'=(2*l'+1)/2        l'=0,1,...,lvmax
    !      j2=(2*l2+1)/2        l2=0,1,...,lmax
    real(dp), intent(out) :: w6j(0:lvmax,0:lvmax,0:lmax,0:lmax,0:lmax)
    real(dp), intent(in) :: j1
    integer, intent(in) :: pun
    real(dp) :: j, jp, j2
    integer :: l, lp, l2, lam, lamp

    w6j = 0.0_dp

    do l = 0, lvmax
      j = real(l,dp)+half
      do lp = 0, lvmax
        jp = real(lp,dp)+half
        do l2 = 0, lmax
          j2 = real(l2,dp)+half
          do lam = 0, lmax
            do lamp = 0, lmax
              w6j(l,lp,l2,lam,lamp) = phase(lam+lamp+1) * &
                wigner6j(real(lamp,dp),j1,j,real(lam,dp),j2,jp)
            end do
          end do
        end do
      end do
    end do
  end subroutine wig6j

end module rcvvmat_module


program rcvvmat
  !
  ! ********************************************************************
  ! RELATIVISTIC MATRIXELEMENTS FOR CORE-VALENCE-VALENCE AUGER SPECTRA
  ! ********************************************************************
  !
  ! the highest possible values for momentum, l are set above
  !                   (lmax=2*lvmax+lcore+2)
  !
  use rcvvmat_module
  implicit none

  real(dp) :: v(nrad), rs(nrad), xs(nrad)
  real(dp) :: earr(nemax), earr2(nemax2)
  integer :: irange(nemax,nemax2)

  real(dp) :: gc1(nrad), fc1(nrad)
  real(dp) :: gvwf(nrad,-lmax-1:lmax), fvwf(nrad,-lmax-1:lmax)
  real(dp) :: gvwfp(nrad,-lmax-1:lmax), fvwfp(nrad,-lmax-1:lmax)
  real(dp) :: gcwf(nrad,-lmax-1:lmax), fcwf(nrad,-lmax-1:lmax)

  real(dp) :: sd(-lvmax-1:lvmax,-lvmax-1:lvmax)
  real(dp) :: sde(-lvmax-1:lvmax,-lvmax-1:lvmax)
  real(dp) :: ssum(-lvmax-1:lvmax,-lvmax-1:lvmax,nemax)
  real(dp) :: crsecs(-lvmax-1:lvmax,-lvmax-1:lvmax,nemax,nemax2)

  real(dp) :: idgg(-lmax-1:lmax,0:lmax)
  real(dp) :: idgf(-lmax-1:lmax,0:lmax)
  real(dp) :: idfg(-lmax-1:lmax,0:lmax)
  real(dp) :: idff(-lmax-1:lmax,0:lmax)
  real(dp) :: iegg(-lmax-1:lmax,0:lmax)
  real(dp) :: iegf(-lmax-1:lmax,0:lmax)
  real(dp) :: iefg(-lmax-1:lmax,0:lmax)
  real(dp) :: ieff(-lmax-1:lmax,0:lmax)

  integer :: rl(-lmax-1:lmax), rlb(-lmax-1:lmax)
  integer :: rj(-lmax-1:lmax)
  real(dp) :: w3j(-lmax-1:lmax,-lmax-1:lmax,0:lmax2)
  real(dp) :: w6j(0:lvmax,0:lvmax,0:lmax,0:lmax,0:lmax)

  integer, parameter :: inunit = 1, wf = 2, po = 3
  integer, parameter :: mat = 7, pun = 8
  character(len=1) :: name(40), norb1(5), norb(5)
  character(len=50) :: filen

  integer :: ios, zatom, lval, ne, ne2, nonrel, norm
  integer :: nmt, nws, nwf, kap1, kap, kapp, kap2
  integer :: i, j, ii, jp, ip, i2, nei, nei2, neip
  integer :: l, lp, l1, l2, j1, jj1, jj2
  integer :: lam, lamp, llam, kout, kout1

  real(dp) :: e0, de, clight, x0, dx, rws, a0, zeromt
  real(dp) :: coef, x, signv, rmt, ec1, dummy, emin2
  real(dp) :: xj1, y1, y, yp, y2, e2, e, ep
  real(dp) :: w1v, w1vp, wv2, wvp2, result
  real(dp) :: sigd, sigde, sum1, sum2, contr

  open(inunit,file='rcvvmat.in',status='old',action='read')
  open(9,file='rcvvmat.err',status='unknown')

  dataset_loop: do
    read(inunit,250,iostat=ios) filen
    if (ios < 0) exit dataset_loop
    if (ios > 0) stop 'Cannot read output filename'
    open(pun,file=trim(filen),status='unknown')

    read(inunit,250) filen
    open(po,file=trim(filen),status='old',action='read')

    read(inunit,250) filen
    open(wf,file=trim(filen),status='old',action='read')

    read(inunit,250) filen
    open(mat,file=trim(filen),status='unknown')

    v = 0.0_dp
    rs = 0.0_dp
    xs = 0.0_dp
    gc1 = 0.0_dp
    fc1 = 0.0_dp
    sd = 0.0_dp
    sde = 0.0_dp
    ssum = 0.0_dp
    crsecs = 0.0_dp
    irange = 0

    ! fill up fields for the relativistic quantumnumbers
    rl = 0
    rlb = 0
    rj = 0
    do kap = -lmax-1, -1
      l = -kap-1
      rl(kap) = l
      rlb(kap) = l+1
      rj(kap) = 2*l+1
    end do
    do kap = 1, lmax
      l = kap
      rl(kap) = l
      rlb(kap) = l-1
      rj(kap) = 2*l-1
    end do

    ! read in maximum angular momentum quantumnumber for valence states
    read(inunit,*) lval
    if (lval < 0 .or. lval > lvmax) stop 'lval is outside allowed range'
    write(pun,200) lval

    ! read in starting energy, increment for the energy panel, number of
    ! energy points for valence band
    ! (with respect to the muffin tin zero)
    ! the energy is measured in ryd
    read(inunit,*) e0, de, ne
    if (ne < 1 .or. ne > nemax) stop 'ne is outside allowed range'

    ! check facility for non-relativistic limit
    read(inunit,*) nonrel
    if (nonrel == 1) then
      clight = chuge
    else
      clight = csmall
    end if

    ! normalization of the valence wavefunctions :
    !                  norm eq 0  within the muffin tin
    !                  norm eq 1  within the wigner-seitz sphere
    read(inunit,*) norm
    if (norm /= 0 .and. norm /= 1) stop 'norm must be 0 or 1'
    write(pun,202) norm

    ! read in identifier of core state
    read(inunit,251) norb1
    read(inunit,*)

    ! read in the name of the species,
    !         the atomic number,
    !         the first point on the logarithmic mesh,
    !         the increment on the log. mesh,
    !         the number of point corresponding to the muffin tin zero,
    !         the wigner-seitz radius,
    !         the lattice constant
    !         the value of the muffin tin zero and
    !         the potential in form of r*V(r)
    read(po,251) name
    read(po,*) zatom, x0, nmt, dx, rws, a0, zeromt

    if (nmt < 6 .or. nmt >= nrad) stop 'Invalid nmt'
    if (dx <= 0.0_dp) stop 'dx must be positive'
    read(po,*) v(1:nmt)

    coef = (2.0_dp*real(zatom,dp)/clight)**2
    if (coef >= 1.0_dp) stop 'Invalid relativistic exponent for |kappa|=1'

    ! set up the logarithmic and radial mesh
    ! transform the potential data to v(R)
    x = x0
    xs(1) = x0
    rs(1) = exp(x)
    signv = 1.0_dp
    if (v(1) > 0.0_dp) signv = -1.0_dp
    v(1) = signv*v(1)/rs(1)-zeromt

    do j = 2, nmt
      x = x+dx
      xs(j) = x
      rs(j) = exp(x)
      v(j) = signv*v(j)/rs(j)-zeromt
    end do
    rmt = rs(nmt)

    nws = 0
    do j = nmt+1, nrad
      x = x+dx
      xs(j) = x
      rs(j) = exp(x)
      if (nws == 0 .and. rws < rs(j)) nws = j
      v(j) = 0.0_dp
    end do

    if (rws < rmt) stop 'rws must not be smaller than rmt'
    if (nws < 7 .or. nws >= nrad) stop 'Invalid nws or insufficient mesh'

    write(*,251) name
    write(pun,251) name
    write(pun,*)
    write(pun,203) zatom, x0, dx, nmt, rmt, nws, rws, zeromt
    write(pun,204) (rs(j),v(j)*rs(j),j=1,nws)

    ! read in the core wavefunctions as r*WF(r) and core energies (hartree)
    ! (the same radial mesh is supposed to be used as for the potential)
    core_loop: do
      read(wf,251,iostat=ios) norb
      if (ios /= 0) stop 'Requested core state not found'

      read(wf,*) ec1
      ec1 = 2.0_dp*ec1
      read(wf,*) kap1
      read(wf,*) nwf
      if (nwf < 1 .or. nwf > nrad) stop 'Invalid core-wavefunction length'

      gc1 = 0.0_dp
      fc1 = 0.0_dp
      if (nonrel == 1) then
        do i = 1, nwf
          read(wf,*) dummy, gc1(i)
          fc1(i) = 0.0_dp
        end do
      else
        do i = 1, nwf
          read(wf,*) dummy, gc1(i), fc1(i)
        end do
      end if

      if (all(norb(1:3) == norb1(1:3))) exit core_loop
    end do core_loop

    if (nwf < nws) stop 'Core wavefunction does not cover integration mesh'
    if (kap1 == 0 .or. kap1 < -lmax-1 .or. kap1 > lmax) then
      stop 'Invalid core kappa'
    end if

    write(pun,205) norb, ec1, kap1
    write(pun,206) (rs(j),gc1(j),fc1(j),j=1,nws)
    write(pun,208)

    ! set up energy panel for valence band : earr
    !            and       for continuum  : earr2
    ii = 0
    do i = 1, ne
      earr(i) = e0+real(i-1,dp)*de
    end do
    ne2 = 2*ne-1
    emin2 = 2.0_dp*e0-ec1
    write(pun,201) earr(1:ne)

    do i = 1, ne2
      earr2(i) = emin2+real(i-1,dp)*de
      do j = 1, ne
        jp = i+1-j
        if (jp >= 1 .and. jp <= ne) then
          ii = ii+1
          irange(j,i) = ii
        else
          irange(j,i) = 0
        end if
      end do
      write(pun,220) earr2(i),irange(1:ne,i)
    end do
    write(pun,*)

    ! initialize the angular integration coefficients
    l1 = rl(kap1)
    j1 = rj(kap1)
    xj1 = real(j1,dp)*half
    jj1 = j1+1
    y1 = sqrt(real(kap1*kap1,dp)-coef)
    if (nonrel == 1) y1 = real(l1+1,dp)

    call wig3j(w3j,pun)
    call wig6j(w6j,xj1,pun)

    ! ************************************
    ! * loop for the energy in continuum *
    ! ************************************
    do nei2 = 1, ne2
      write(*,*) nei2

      ! compute continuum wavefunctions
      e2 = earr2(nei2)
      kout = 0
      if (nei2 == ne) kout = 1

      write(pun,270) e2
      if (kout == 1) then
        write(pun,*)
        write(pun,*) ' continuum wavefunctions'
      end if

      call wafu(e2,rl,rlb,rj,v,rs,x0,dx,rmt,nmt,rws,nws, &
                gcwf,fcwf,norm,2,nonrel,pun,lval,coef,kout)

      ! ***************************************
      ! * loop for the energy in valence band *
      ! ***************************************
      do nei = 1, ne
        neip = nei2+1-nei
        if (irange(nei,nei2) == 0) cycle

        kout1 = 0
        if (nonrel == 1 .and. irange(nei,nei2) == ne*ne) kout1 = 1

        ! compute valence wavefunctions
        e = earr(nei)
        ep = earr(neip)

        if (kout == 1) then
          write(pun,*)
          write(pun,*) ' valence wavefunctions'
        end if
        write(pun,271) e

        call wafu(e,rl,rlb,rj,v,rs,x0,dx,rmt,nmt,rws,nws, &
                  gvwf,fvwf,norm,1,nonrel,pun,lval,coef,kout)
        call wafu(ep,rl,rlb,rj,v,rs,x0,dx,rmt,nmt,rws,nws, &
                  gvwfp,fvwfp,norm,1,nonrel,pun,lval,coef,0)

        ! ******************
        ! * loop for kappa *
        ! ******************
        do kap = -lval-1, lval
          if (kap == 0) cycle
          y = sqrt(real(kap*kap,dp)-coef)
          if (nonrel == 1) y = real(rl(kap)+1,dp)
          l = abs(kap)-1

          if (kout1 == 1) write(pun,*) ' kappa=',kap

          ! *******************
          ! * loop for kappa' *
          ! *******************
          do kapp = -lval-1, lval
            if (kapp == 0) cycle
            yp = sqrt(real(kapp*kapp,dp)-coef)
            if (nonrel == 1) yp = real(rl(kapp)+1,dp)
            lp = abs(kapp)-1

            if (kout1 == 1) write(pun,*) ' kappa"=',kapp

            ! compute coulomb and exchange integrals for non-vanishing
            ! angular integration coefficients
            idgg = 0.0_dp
            idgf = 0.0_dp
            idfg = 0.0_dp
            idff = 0.0_dp
            iegg = 0.0_dp
            iegf = 0.0_dp
            iefg = 0.0_dp
            ieff = 0.0_dp

            ! Each lambda iteration writes a different array column.
            ! Computational work arrays in cei/dintg/sintg are local.
            !$omp parallel do default(none) schedule(static) &
            !$omp& shared(w3j,kap1,kap,kapp,coef,nonrel,rl, &
            !$omp& gc1,fc1,gvwf,fvwf,gvwfp,fvwfp,gcwf,fcwf, &
            !$omp& rs,nws,y1,y,yp,dx,rws, &
            !$omp& idgg,idgf,idfg,idff,iegg,iegf,iefg,ieff) &
            !$omp& private(lam,kap2,y2,w1v,w1vp,wv2,wvp2,result)
            do lam = 0, lmax
              w1v = w3j(kap1,kap,lam)
              w1vp = w3j(kap1,kapp,lam)

              do kap2 = -lmax-1, lmax
                if (kap2 == 0) cycle
                y2 = sqrt(real(kap2*kap2,dp)-coef)
                if (nonrel == 1) y2 = real(rl(kap2)+1,dp)

                wv2 = w3j(kap,kap2,lam)
                wvp2 = w3j(kapp,kap2,lam)

                if (abs(w1v*wvp2) > tiny) then
                  call cei(gc1,gvwf(:,kap),gvwfp(:,kapp), &
                    gcwf(:,kap2),rs,nws,lam,y1,y,yp,y2,dx,rws,result)
                  idgg(kap2,lam) = result

                  call cei(gc1,gvwf(:,kap),fvwfp(:,kapp), &
                    fcwf(:,kap2),rs,nws,lam,y1,y,yp,y2,dx,rws,result)
                  idgf(kap2,lam) = result

                  call cei(fc1,fvwf(:,kap),gvwfp(:,kapp), &
                    gcwf(:,kap2),rs,nws,lam,y1,y,yp,y2,dx,rws,result)
                  idfg(kap2,lam) = result

                  call cei(fc1,fvwf(:,kap),fvwfp(:,kapp), &
                    fcwf(:,kap2),rs,nws,lam,y1,y,yp,y2,dx,rws,result)
                  idff(kap2,lam) = result
                end if

                if (abs(w1vp*wv2) > tiny) then
                  call cei(gc1,gvwfp(:,kapp),gvwf(:,kap), &
                    gcwf(:,kap2),rs,nws,lam,y1,yp,y,y2,dx,rws,result)
                  iegg(kap2,lam) = result

                  call cei(gc1,gvwfp(:,kapp),fvwf(:,kap), &
                    fcwf(:,kap2),rs,nws,lam,y1,yp,y,y2,dx,rws,result)
                  iegf(kap2,lam) = result

                  call cei(fc1,fvwfp(:,kapp),gvwf(:,kap), &
                    gcwf(:,kap2),rs,nws,lam,y1,yp,y,y2,dx,rws,result)
                  iefg(kap2,lam) = result

                  call cei(fc1,fvwfp(:,kapp),fvwf(:,kap), &
                    fcwf(:,kap2),rs,nws,lam,y1,yp,y,y2,dx,rws,result)
                  ieff(kap2,lam) = result
                end if
              end do
            end do
            !$omp end parallel do

            ! ************* sum up for the direct term
            sigd = 0.0_dp
            do lam = 0, lmax
              llam = 2*lam+1
              w1v = w3j(kap1,kap,lam)**2

              do kap2 = -lmax-1, lmax
                if (kap2 == 0) cycle
                jj2 = rj(kap2)+1
                wvp2 = w3j(kapp,kap2,lam)**2

                sum1 = idgg(kap2,lam)+idgf(kap2,lam) + &
                       idfg(kap2,lam)+idff(kap2,lam)
                sigd = sigd+real(jj1*jj2,dp)*w1v*wvp2 * &
                       sum1*sum1/real(llam,dp)

                if (kout1 == 1 .and. abs(sum1) > tiny) then
                  write(pun,*) ' nonzero for direct term'
                  write(pun,*) lam,kap2,sum1
                end if
              end do
            end do
            sd(kap,kapp) = sigd

            ! ************* sum up for the cross term
            sigde = 0.0_dp
            do lam = 0, lmax
              w1v = w3j(kap1,kap,lam)

              do lamp = 0, lmax
                w1vp = w3j(kap1,kapp,lamp)

                do kap2 = -lmax-1, lmax
                  if (kap2 == 0) cycle
                  jj2 = rj(kap2)+1
                  l2 = abs(kap2)-1
                  wv2 = w3j(kap,kap2,lamp)
                  wvp2 = w3j(kapp,kap2,lam)

                  sum1 = idgg(kap2,lam)+idgf(kap2,lam) + &
                         idfg(kap2,lam)+idff(kap2,lam)
                  sum2 = iegg(kap2,lamp)+iegf(kap2,lamp) + &
                         iefg(kap2,lamp)+ieff(kap2,lamp)

                  contr = real(jj1*jj2,dp)*w1v*w1vp*wv2*wvp2 * &
                          sum1*sum2*w6j(l,lp,l2,lam,lamp)
                  sigde = sigde+contr

                  if (kout1 == 1 .and. abs(contr) > tiny) then
                    write(pun,*) ' nonzero for cross term'
                    write(pun,*) lam,lamp,kap2,sum1*sum2
                  end if
                end do
              end do
            end do

            sde(kap,kapp) = sigde
            ssum(kap,kapp,nei) = 2.0_dp*(sigd-sigde)
          end do
        end do

        ! ***************************
        ! * end of loop for kappa's *
        ! ***************************
        if (kout1 == 1) then
          write(pun,*)
          write(pun,*) ' DIRECT TERM'
          do kap = -lval-1, lval
            if (kap == 0) cycle
            write(pun,230) (kap,kapp,kapp=-lval-1,-1), &
                           (kap,kapp,kapp=1,lval)
            write(pun,231) (sd(kap,kapp),kapp=-lval-1,-1), &
                           (sd(kap,kapp),kapp=1,lval)
          end do

          write(pun,*)
          write(pun,*) ' CROSS TERM'
          do kap = -lval-1, lval
            if (kap == 0) cycle
            write(pun,230) (kap,kapp,kapp=-lval-1,-1), &
                           (kap,kapp,kapp=1,lval)
            write(pun,231) (sde(kap,kapp),kapp=-lval-1,-1), &
                           (sde(kap,kapp),kapp=1,lval)
          end do
        end if
      end do

      ! ************************************
      ! construct symmetrized cross sections
      ! ************************************
      do i = 1, ne
        ip = nei2+1-i
        if (irange(i,nei2) == 0) cycle

        do kap = -lval-1, lval
          if (kap == 0) cycle
          crsecs(kap,kap,i,nei2) = &
            (ssum(kap,kap,i)+ssum(kap,kap,ip))*half

          do kapp = -lval-1, kap-1
            if (kapp == 0) cycle
            crsecs(kap,kapp,i,nei2) = &
              ssum(kap,kapp,i)+ssum(kapp,kap,ip)
          end do
        end do
      end do
    end do

    ! ********************************
    ! * end of loop for the energies *
    ! ********************************
    write(mat,225) name,norb1,ec1,e0,de,ne,lval,a0

    write(mat,221) &
      ((kap,kapp,kapp=-lval-1,kap),kap=-lval-1,-1), &
      ((kap,kapp,kapp=-lval-1,-1), &
       (kap,kapp,kapp=1,kap),kap=1,lval)

    do i2 = 1, ne2
      do i = 1, ne
        ip = i2+1-i
        if (irange(i,i2) == 0) cycle

        write(mat,222) i2,i,earr2(i2),earr(ip),earr(i), &
          ((crsecs(kap,kapp,i,i2),kapp=-lval-1,kap),kap=-lval-1,-1), &
          ((crsecs(kap,kapp,i,i2),kapp=-lval-1,-1), &
           (crsecs(kap,kapp,i,i2),kapp=1,kap),kap=1,lval)
      end do
    end do

    close(pun)
    close(po)
    close(wf)
    close(mat)
  end do dataset_loop

  close(inunit)
  close(9)

250 format(a50)
200 format(1x,'LVAL=',t20,i4/)
202 format(1x,'NORMALIZATION OF VALENCE WF. (0 FOR MT, 1 FOR WS):',i4/)
251 format(40a1)
203 format(1x,' ZATOM =',t20,i4/ &
           1x,'    X0 =',t20,f5.1/ &
           1x,'    DX =',t20,f10.7/ &
           1x,'   NMT =',t20,i4/ &
           1x,'   RMT =',t20,f10.7/ &
           1x,'   NWS =',t20,i4/ &
           1x,'   RWS =',t20,f10.7/ &
           1x,'ZEROMT =',t20,f5.1// &
           1x,'RADIAL MESH AND POTENTIAL*R'/)
204 format(4d20.10)
205 format(//1x,'CORE WAVEFUNCTION'/ &
           1x,'ORB. =',t20,5a1/ &
           1x,' EC1 =',t20,f12.6/ &
           1x,'KAP1 =',t20,i4//)
206 format(3d20.10)
208 format(//' ****************** END INPUT *******************'//)
201 format(1x,'ENERGY PLANE'//(7x,15f7.2)/)
220 format(f7.2,15(2x,i3,2x))
270 format(' e2=',f15.5)
271 format(t20,' e =',f15.5)
230 format(7(4x,i2,1x,i2,4x))
231 format(7d13.5)
225 format(1x,'RELATIVISTIC CORE-VALENCE-VALENCE AUGER MATRIXELEMENTS'/ &
           40a1/ &
           1x,'CORE STATE'/ &
           5a1/ &
           1x,'ENERGY OF THE CORE STATE'/ &
           f12.5/ &
           1x,'E0, DE, NE FOR VALENCE BAND'/ &
           2f6.2,i5/ &
           1x,'MAXIMAL L QUANTUMNUMBER FOR VALENCE STATES'/ &
           i1/ &
           1x,'LATTICE CONSTANT'/ &
           f10.6/)
221 format(1x,'i2',2x,'i',3x,'e2',4x,'ep',4x,'e',2x, &
           28(i6,i3,'    '))
222 format(2i3,3f6.2,28d13.5)

end program rcvvmat
