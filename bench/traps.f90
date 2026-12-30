! The mistakes of traps.nox, in Fortran, which has no procedure that solves:
!   gfortran -O2 bench/traps.f90 -o traps && ./traps
module sums
contains
  ! with shapes that aren't checked against each other
  subroutine add(a, b)
    real(8), intent(inout) :: a(:)
    real(8), intent(in) :: b(:)
    a = a + b
  end subroutine
  ! `out` and `from` may not be the same array: nothing says so when they are
  subroutine shift(out, from, n)
    integer, intent(in) :: n
    real(8), intent(out) :: out(n)
    real(8), intent(in) :: from(n)
    integer :: i
    do i = 1, n
      out(i) = from(n + 1 - i)
    end do
  end subroutine
end module
program traps
  use sums
  implicit none
  real(8) :: a(8), b(5), x(6)
  real(4), allocatable :: tall(:,:)
  integer(1) :: bytes(100)
  real(8) :: few(4)
  real(4) :: so_far
  integer :: i
  a = 0; b = 1
  call add(a, b)
  print '(a34, 8es11.2)', 'eight numbers + five', a
  allocate(tall(2, 10000000)); tall = 0.1
  print '(a34, 2f12.1)', 'sum of 1e7 f32 of 0.1, each row', sum(tall, dim=2)
  bytes = 100
  print '(a34, i0)', 'sum of 100 i8 of 100 ', sum(bytes)
  x = [1, 2, 3, 4, 5, 6]
  call shift(x, x, 6)
  print '(a34, 6f5.1)', 'reversed onto itself', x
  few = [4, 7, 13, 16] + 1d9
  print '(a34, g0)', 'variance, by the squares', sum(few**2) / 4 - (sum(few) / 4)**2
  so_far = 0
  do i = 1, 10000000
    so_far = so_far + tall(1, i)
  end do
  print '(a34, f12.1)', 'running sum of 1e7 f32 of 0.1', so_far
end program
