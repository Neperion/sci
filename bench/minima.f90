! Fits, a lowest point and equations with the Fortran libraries that others are built on: MINPACK
! (1980; https://github.com/fortran-lang/minpack) and L-BFGS-B 3.0. SciPy calls the same ones, so
! only what shows how fast they are without Python in between is here (see minima.nox).
!
!   nox run -O fast bench/minima.nox -- curves > curves.txt
!   gfortran -O3 -march=native -o minima minpack.f90 bench/minima.f90 lbfgsb.f linpack.f timer.f -lblas -llapack
!   ./minima curves.txt
module curves
  implicit none
  integer, parameter :: dp = kind(1d0)
  character(16) :: name
  real(dp) :: x(300), z(300), y(300)
  integer :: asked = 0
contains
  subroutine offs(m, n, b, off, flag)
    integer, intent(in) :: m, n
    real(dp), intent(in) :: b(n)
    real(dp), intent(out) :: off(m)
    integer, intent(inout) :: flag
    real(dp), parameter :: pi = acos(-1d0)
    associate (x => x(:m), z => z(:m))
      select case (name)
      case ("Bennett5"); off = b(1) * (b(2) + x)**(-1 / b(3))
      case ("BoxBOD", "Misra1a"); off = b(1) * (1 - exp(-b(2) * x))
      case ("Chwirut1", "Chwirut2"); off = exp(-b(1) * x) / (b(2) + b(3) * x)
      case ("DanWood"); off = b(1) * x**b(2)
      case ("ENSO")
        off = b(1) + b(2) * cos(2 * pi * x / 12) + b(3) * sin(2 * pi * x / 12) + b(5) * cos(2 * pi * x / b(4)) &
            + b(6) * sin(2 * pi * x / b(4)) + b(8) * cos(2 * pi * x / b(7)) + b(9) * sin(2 * pi * x / b(7))
      case ("Eckerle4"); off = b(1) / b(2) * exp(-0.5d0 * ((x - b(3)) / b(2))**2)
      case ("Gauss1", "Gauss2", "Gauss3")
        off = b(1) * exp(-b(2) * x) + b(3) * exp(-((x - b(4)) / b(5))**2) + b(6) * exp(-((x - b(7)) / b(8))**2)
      case ("Hahn1", "Thurber"); off = (b(1) + x * (b(2) + x * (b(3) + x * b(4)))) / (1 + x * (b(5) + x * (b(6) + x * b(7))))
      case ("Kirby2"); off = (b(1) + x * (b(2) + x * b(3))) / (1 + x * (b(4) + x * b(5)))
      case ("Lanczos1", "Lanczos2", "Lanczos3"); off = b(1) * exp(-b(2) * x) + b(3) * exp(-b(4) * x) + b(5) * exp(-b(6) * x)
      case ("MGH09"); off = b(1) * (x * x + x * b(2)) / (x * x + x * b(3) + b(4))
      case ("MGH10"); off = b(1) * exp(b(2) / (x + b(3)))
      case ("MGH17"); off = b(1) + b(2) * exp(-x * b(4)) + b(3) * exp(-x * b(5))
      case ("Misra1b"); off = b(1) * (1 - (1 + b(2) * x / 2)**(-2))
      case ("Misra1c"); off = b(1) * (1 - (1 + 2 * b(2) * x)**(-0.5d0))
      case ("Misra1d"); off = b(1) * b(2) * x / (1 + b(2) * x)
      case ("Nelson"); off = b(1) - b(2) * x * exp(-b(3) * z)
      case ("Rat42"); off = b(1) / (1 + exp(b(2) - b(3) * x))
      case ("Rat43"); off = b(1) / (1 + exp(b(2) - b(3) * x))**(1 / b(4))
      case ("Roszman1"); off = b(1) - b(2) * x - atan(b(3) / (x - b(4))) / pi
      case default; flag = -1
      end select
    end associate
    off = off - y(:m)
    asked = asked + 1
  end subroutine

  ! A string between two walls.
  subroutine string(n, x, off, flag)
    integer, intent(in) :: n
    real(dp), intent(in) :: x(n)
    real(dp), intent(out) :: off(n)
    integer, intent(inout) :: flag
    integer :: i
    real(dp) :: h
    h = 1d0 / (n + 1)
    do i = 1, n
      off(i) = 2 * x(i) + h * h * (x(i) + i * h + 1)**3 / 2
      if (i > 1) off(i) = off(i) - x(i - 1)
      if (i < n) off(i) = off(i) - x(i + 1)
    end do
    if (off(1) /= off(1)) flag = -1
    asked = asked + 1
  end subroutine
end module

program minima
  use curves
  use minpack_module, only: lmdif, hybrd1
  implicit none
  call timed("lmdif, 27 curves, 2 starts", 54, fits)
  call timed("L-BFGS-B, 1000 numbers, slopes", 1, with_slopes)
  call timed("hybrd1, 100 equations", 1, equations)
contains
  subroutine timed(what, of, run)
    character(*), intent(in) :: what
    integer, intent(in) :: of
    interface
      integer function run()
      end function
    end interface
    integer(8) :: began, now, rate, best
    integer :: turn, right
    best = huge(best)
    do turn = 1, 5
      asked = 0
      call system_clock(began, rate)
      right = run()
      call system_clock(now)
      best = min(best, now - began)
    end do
    print "(a34, i4, ' of ', i4, i8, ' asked', f10.3, ' ms')", adjustl(what // repeat(" ", 34)), right, of, asked, 1d3 * best / rate
  end subroutine

  integer function fits() result(right)
    character(200) :: path
    integer :: file, n, m, stat, turn, info, calls, places(9), i
    real(dp) :: starts(9, 2), best(9), b(9), off(300), slopes(300, 9), work(9, 5), rest(300)
    right = 0
    call get_command_argument(1, path)
    open (newunit = file, file = path, status = "old")
    do
      read (file, *, iostat = stat) name, n, m
      if (stat /= 0) exit
      read (file, *) starts(:n, 1), starts(:n, 2), best(:n), (x(i), z(i), y(i), i = 1, m)
      do turn = 1, 2
        b(:n) = starts(:n, turn)
        call lmdif(offs, m, n, b, off, 1.49d-8, 1.49d-8, 0d0, 200 * (n + 1), 0d0, work(:, 1), 1, 100d0, 0, info, calls, &
                   slopes, 300, places, work(:, 2), work(:, 3), work(:, 4), work(:, 5), rest)
        if (all(abs(b(:n) / best(:n) - 1) < 1d-6)) right = right + 1
      end do
    end do
    close (file)
  end function

  integer function with_slopes() result(right)
    integer, parameter :: n = 1000, m = 10
    real(dp) :: at(n), low(n), high(n), slopes(n), work(2 * m * n + 5 * n + 11 * m * m + 8 * m), f, numbers(29)
    integer :: kinds(n), places(3 * n), whole(44), i
    character(60) :: task, more
    logical :: flags(4)
    at = [(-1.2d0 + 0.1d0 * modulo(i, 7), i = 0, n - 1)]
    kinds = 0
    task = "START"
    do
      call setulb(n, m, at, low, high, kinds, f, slopes, 0d0, 1d-8, work, places, task, -1, more, flags, whole, numbers, 20)
      if (task(1:2) == "FG") then
        asked = asked + 1
        f = 0
        do i = 1, n, 2
          f = f + 100 * (at(i + 1) - at(i)**2)**2 + (1 - at(i))**2
          slopes(i) = -400 * (at(i + 1) - at(i)**2) * at(i) - 2 * (1 - at(i))
          slopes(i + 1) = 200 * (at(i + 1) - at(i)**2)
        end do
      else if (task(1:5) /= "NEW_X") then
        exit
      end if
    end do
    right = merge(1, 0, all(abs(at - 1) < 1d-6))
  end function

  integer function equations() result(right)
    integer, parameter :: n = 100
    real(dp) :: at(n), off(n), work(n * (3 * n + 13) / 2)
    integer :: info
    at = 0
    call hybrd1(string, n, at, off, 1.49d-8, info, work, size(work))
    right = merge(1, 0, all(abs(off) < 1d-9))
  end function
end program
