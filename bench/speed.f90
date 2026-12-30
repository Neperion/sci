! The same as speed.nox in Fortran, with nothing but the language:
!   gfortran -O3 -march=native bench/speed.f90 -o speed && ./speed
! (What it has no procedure for is left to LAPACK, which NumPy and Julia call.)
program speed
  implicit none
  integer, parameter :: n = 1000
  real(8), allocatable :: a(:,:), b(:,:), c(:,:), out(:,:), small(:,:), small_out(:,:), v(:), w(:)
  real(4), allocatable :: a4(:,:), out4(:,:)
  real(8) :: t
  integer(8) :: started, ended, best, began, rate
  integer :: runs, k
  character(28) :: name
  allocate(a(n,n), b(n,n), c(n,n), out(n,n), v(n), w(n))
  call random_number(a)
  b = 1 - a
  c = a * 0.5d0
  a4 = real(a, 4)
  allocate(out4(n,n))
  small = a(1:100, 1:100)
  allocate(small_out(100,100))
  v = a(:, 1)
  t = 0
  call system_clock(count_rate=rate)
  do k = 1, 13
    best = huge(best)
    runs = 0
    call system_clock(began)
    do
      call system_clock(started)
      select case (k)
      case (1); name = "a + 2b - c"; out = a + 2 * b - c
      case (2); name = "a + b"; out = a + b
      case (3); name = "a + b, b turned"; out = a + transpose(b)
      case (4); name = "sum"; t = t + sum(a)
      case (5); name = "sum of each column"; w = sum(a, dim=2)
      case (6); name = "sum of each row"; w = sum(a, dim=1)
      case (7); name = "largest"; t = t + maxval(a)
      case (8); name = "dot"; t = t + sum(a * b)
      case (9); name = "norm"; t = t + norm2(a)
      case (10); name = "matrix by vector"; w = matmul(a, v)
      case (11); name = "matrix by matrix, 100"; small_out = matmul(small, small)
      case (12); name = "matrix by matrix"; out = matmul(a, a)
      case (13); name = "matrix by matrix, f32"; out4 = matmul(a4, a4)
      end select
      call system_clock(ended)
      best = min(best, ended - started)
      runs = runs + 1
      if (runs >= 5 .and. ended - began > rate / 4) exit
    end do
    print '(a28,f10.4)', name, best * 1000d0 / rate
  end do
  print *, t, sum(w), sum(out), sum(small_out), sum(out4)
end program
