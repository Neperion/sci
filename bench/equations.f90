! The equations of equations.nox in Fortran, with DOP853 and RADAU by E. Hairer and G. Wanner,
! the programs that most others compare themselves with or were translated from. They are at
! http://www.unige.ch/~hairer/software.html (dop853.f, radau.f, dc_lapack.f, lapack.f and
! lapackc.f):
!   gfortran -O3 -march=native -std=legacy bench/equations.f90 *.f -o equations && ./equations
module equations
  implicit none
  integer, parameter :: r8 = selected_real_kind(15)
  integer :: problem
contains
  subroutine rates(n, t, u, d, rpar, ipar)
    integer :: n, ipar(*), i, j, m
    real(r8) :: t, u(n), d(n), rpar(*), mu, k, p, q, ax, ay, dx, dy, r, c, x, y, xl, xr, yl, yr
    select case (problem)
    case (1)
      mu = 0.012277471_r8
      k = 1 - mu
      p = (u(1) + mu)**2 + u(2)**2
      q = (u(1) - k)**2 + u(2)**2
      p = p * sqrt(p)
      q = q * sqrt(q)
      d(1) = u(3)
      d(2) = u(4)
      d(3) = u(1) + 2 * u(4) - k * (u(1) + mu) / p - mu * (u(1) - k) / q
      d(4) = u(2) - 2 * u(3) - k * u(2) / p - mu * u(2) / q
    case (2)
      do i = 1, 7
        d(i) = u(14 + i)
        d(7 + i) = u(21 + i)
        ax = 0
        ay = 0
        do j = 1, 7
          if (j == i) cycle
          dx = u(j) - u(i)
          dy = u(7 + j) - u(7 + i)
          r = dx**2 + dy**2
          r = r * sqrt(r)
          ax = ax + j * dx / r
          ay = ay + j * dy / r
        end do
        d(14 + i) = ax
        d(21 + i) = ay
      end do
    case (3)
      d(1) = 77.27_r8 * (u(2) + u(1) * (1 - 8.375e-6_r8 * u(1) - u(2)))
      d(2) = (u(3) - (1 + u(1)) * u(2)) / 77.27_r8
      d(3) = 0.161_r8 * (u(1) - u(3))
    case (4)
      ! (the two substances side by side, so that all slopes are near the diagonal)
      m = n / 2
      c = (m + 1)**2 / 50.0_r8
      do i = 1, m
        x = u(2 * i - 1)
        y = u(2 * i)
        xl = 1
        yl = 3
        xr = 1
        yr = 3
        if (i > 1) xl = u(2 * i - 3)
        if (i > 1) yl = u(2 * i - 2)
        if (i < m) xr = u(2 * i + 1)
        if (i < m) yr = u(2 * i + 2)
        d(2 * i - 1) = 1 + x * x * y - 4 * x + c * (xl - 2 * x + xr)
        d(2 * i) = 3 * x - x * x * y + c * (yl - 2 * y + yr)
      end do
    ! those of traps.nox
    case (5)
      d = [u(2), -u(1)]
    case (6)
      d(1) = -u(1)
    case (7)
      d(1) = u(1)**2
    case (8)
      d = [u(2), merge(-1.0_r8, 1.0_r8, u(1) > 0)]
    end select
  end subroutine
end module

program compare
  use equations
  implicit none
  external :: dop853, radau, nothing
  integer, parameter :: most = 1000, lwork = most * (5 + 7 * 7 + 3 * 7 + 3) + 20
  real(r8) :: u(most), start(most), work(lwork), t, end, h, rtol(1), atol(1), off, took, rpar(1), least
  real(r8) :: offs(20), times(20), right(7)
  integer :: iwork(5 * most + 20), ipar(1), idid, n, i, k, band, counts(20), first, goal, places(7), many
  integer(8) :: began, from, now, rate
  character(8) :: name
  character(60) :: line
  character(30) :: names(4)
  real(r8) :: ends(4)
  call system_clock(count_rate=rate)
  do problem = 1, 4
    band = 0
    least = 0
    select case (problem)
    case (1)
      name = "orbit"
      n = 4
      start(1:4) = [0.994_r8, 0.0_r8, 0.0_r8, -2.00158510637908252_r8]
      end = 17.0652165601579625_r8
      many = 2
      least = 1
      right(1:2) = [0.99399999999990885_r8, -3.0309430229977433e-13_r8]
      places(1:2) = [1, 2]
    case (2)
      name = "stars"
      n = 28
      start(1:28) = [3.0_r8, 3.0_r8, -1.0_r8, -3.0_r8, 2.0_r8, -2.0_r8, 2.0_r8, 3.0_r8, -3.0_r8, 2.0_r8, &
        0.0_r8, 0.0_r8, -4.0_r8, 4.0_r8, 0.0_r8, 0.0_r8, 0.0_r8, 0.0_r8, 0.0_r8, 1.75_r8, -1.5_r8, &
        0.0_r8, 0.0_r8, 0.0_r8, -1.25_r8, 1.0_r8, 0.0_r8, 0.0_r8]
      end = 3
      many = 7
      least = 1
      right = [0.37061391439705127_r8, 3.2372840920572332_r8, -3.2225590324183235_r8, 0.6597091455775308_r8, &
        0.34255817071565797_r8, 1.5621721014006311_r8, -0.70030929222124949_r8]
      places = [1, 2, 3, 4, 5, 6, 7]
    case (3)
      name = "clock"
      n = 3
      start(1:3) = [1, 2, 3]
      end = 360
      band = 3
      many = 3
      right(1:3) = [1.0008148703185231_r8, 1228.1785215511607_r8, 132.0554942827215_r8]
      places(1:3) = [1, 2, 3]
    case (4)
      name = "tube"
      n = 1000
      do i = 1, 500
        start(2 * i - 1) = 1 + sin(2 * acos(-1.0_r8) * i / 501)
        start(2 * i) = 3
      end do
      end = 10
      band = 2
      many = 4
      right(1:4) = [0.99482519789693113_r8, 3.0065248703015621_r8, 0.42985550808965706_r8, 3.6881025887871055_r8]
      places(1:4) = [1, 2, 499, 500]
    end select
    do k = 1, 20
      took = huge(took)
      call system_clock(began)
      do
        u(1:n) = start(1:n)
        t = 0
        h = 0
        rtol = 10.0_r8**(-2.5_r8 - 0.5_r8 * k)
        atol = rtol
        if (problem == 3) atol = 1e-3_r8 * rtol
        work = 0
        iwork = 0
        call system_clock(from)
        if (problem <= 2) then
          iwork(1) = 1000000
          call dop853(n, rates, t, u, end, rtol, atol, 0, nothing, 0, work, lwork, iwork, size(iwork), rpar, ipar, idid)
          counts(k) = iwork(17)
        else
          iwork(2) = 1000000
          h = 1e-4_r8
          call radau(n, rates, t, u, end, h, rtol, atol, 0, nothing, 0, band, band, nothing, 0, band, band, &
            nothing, 0, work, lwork, iwork, size(iwork), rpar, ipar, idid)
          ! (it doesn't count what the slopes take)
          counts(k) = iwork(14) + iwork(15) * merge(n, 2 * band + 1, band == n)
        end if
        call system_clock(now)
        took = min(took, real(now - from, r8) / rate * 1000)
        if (now - began > 0.03 * rate) exit
      end do
      off = 0
      do i = 1, many
        off = max(off, abs(u(places(i)) - right(i)) / max(abs(right(i)), least))
      end do
      if (idid < 0) off = huge(off)
      offs(k) = off
      times(k) = took
    end do
    line = name // merge("DOP853", "RADAU ", problem <= 2)
    do goal = 4, 8, 4
      ! the fastest that is as exact, as are all stricter ones
      first = 21
      do while (first > 1)
        if (.not. offs(first - 1) <= 10.0_r8**(-goal)) exit
        first = first - 1
      end do
      if (first > 20) then
        write (line(21 * (goal / 4) - 6:), '(a12)') "-"
      else
        write (line(21 * (goal / 4) - 6:), '(f12.3, i9)') times(first), counts(first)
      end if
    end do
    print '(a)', line
  end do
  ! The rows of traps.nox. (There is no tolerance unless one is given: what SciPy and Julia do.)
  do problem = 5, 8
    n = merge(1, 2, problem == 6 .or. problem == 7)
    u(1:2) = merge([0.0_r8, 1.0_r8], [1.0_r8, 0.0_r8], problem == 8)
    if (problem == 6) u(1) = 1e-9_r8
    names = [character(30) :: "spring after 100 turns, 1", "1e-9 dying away, 6.738e-12", "y' = y**2 until 2, ends at 1", &
      "relay by a stiff method, 0"]
    ends = [200 * acos(-1.0_r8), 5.0_r8, 2.0_r8, 40.0_r8]
    t = 0
    h = 0
    rtol = merge(1e-6_r8, 1e-3_r8, problem == 8)
    atol = 1e-6_r8
    work = 0
    iwork = 0
    if (problem < 8) then
      call dop853(n, rates, t, u, ends(problem - 4), rtol, atol, 0, nothing, 0, work, lwork, iwork, size(iwork), rpar, ipar, idid)
    else
      h = 1e-4_r8
      call radau(n, rates, t, u, ends(4), h, rtol, atol, 0, nothing, 0, n, n, nothing, 0, n, n, nothing, 0, work, lwork, &
        iwork, size(iwork), rpar, ipar, idid)
    end if
    print '(a, g0, a, i0, a, g0)', names(problem - 4), u(1), ", idid is ", idid, " at ", t
  end do
end program

subroutine nothing()
end subroutine
