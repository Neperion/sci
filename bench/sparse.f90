! The same as sparse.nox in Fortran with MUMPS, for the matrices that
! `sparse.nox -- write DIRECTORY` leaves there (Debian: libmumps-seq-dev):
!   gfortran -O3 -march=native -I/usr/include bench/sparse.f90 -ldmumps_seq -o sparse
!   OPENBLAS_NUM_THREADS=1 ./sparse DIRECTORY
! Without a directory it does the two mistakes of traps.nox with sparse matrices.
program sparse
  implicit none
  include 'dmumps_struc.h'
  type(dmumps_struc) :: id
  character(12) :: names(7) = [character(12) :: 'flat', 'body', 'solid', 'windy_flat', 'windy_body', 'circuit', 'plant']
  character(200) :: directory
  integer(8) :: n, items, start, stop, rate, k
  integer(4), allocatable :: rows(:), columns(:), starts(:)
  real(8), allocatable :: x(:), b(:), y(:)
  real(8) :: factors, again, solve, vector
  integer :: which, run, order
  call get_command_argument(1, directory)
  if (directory == '') then
    call mistakes()
    stop
  end if
  call system_clock(count_rate=rate)
  print '(a12,2a9,2a10,a9,2a10,a12)', 'ms          ', &
     'unknowns', 'items', 'factors', &
    'again', 'solve', 'wrong by', '. vector', 'in factors'
  do which = 1, 7
    open(10, file=trim(directory)//'/'//trim(names(which)), access='stream', form='unformatted')
    read(10) n, items
    allocate(rows(items), columns(items), x(items), b(n), y(n), starts(n + 1))
    read(10) rows, columns, x
    close(10)
    ! (they come row by row)
    starts = 0
    do k = 1, items
      starts(rows(k) + 2) = starts(rows(k) + 2) + 1
    end do
    starts(1) = 1
    do k = 1, n
      starts(k + 1) = starts(k + 1) + starts(k)
    end do
    rows = rows + 1
    columns = columns + 1
    y = 1
    vector = huge(vector)
    do run = 1, 20
      call system_clock(start)
      call times(int(n), starts, columns, x, y, b)
      call system_clock(stop)
      vector = min(vector, 1d3 * (stop - start) / rate)
    end do
    id%comm = 0
    id%par = 1
    ! 1: positive definite, whose items on and above the diagonal are enough
    id%sym = merge(1, 0, which <= 3)
    id%job = -1
    call dmumps(id)
    id%icntl(1:4) = 0
    id%n = int(n)
    if (id%sym == 1) then
      id%nnz = count(columns >= rows)
      allocate(id%irn(id%nnz), id%jcn(id%nnz), id%a(id%nnz))
      id%irn = pack(rows, columns >= rows)
      id%jcn = pack(columns, columns >= rows)
      id%a = pack(x, columns >= rows)
    else
      id%nnz = items
      allocate(id%irn(items), id%jcn(items), id%a(items))
      id%irn = rows
      id%jcn = columns
      id%a = x
    end if
    allocate(id%rhs(n))
    call system_clock(start)
    id%job = 4
    call dmumps(id)
    call system_clock(stop)
    factors = 1d3 * (stop - start) / rate
    call system_clock(start)
    id%job = 2
    call dmumps(id)
    call system_clock(stop)
    again = 1d3 * (stop - start) / rate
    id%rhs = b
    call system_clock(start)
    id%job = 3
    call dmumps(id)
    call system_clock(stop)
    solve = 1d3 * (stop - start) / rate
    if (id%infog(1) < 0) print *, 'error', id%infog(1:2)
    print '(a12,2i9,2f10.1,f9.1,1pe10.1,0pf10.2,i12)', names(which), n, items, factors, again, solve, &
      maxval(abs(id%rhs - 1)), vector, id%infog(29)
    id%job = -2
    deallocate(id%irn, id%jcn, id%a, id%rhs)
    nullify(id%irn, id%jcn, id%a, id%rhs)
    call dmumps(id)
    deallocate(rows, columns, x, b, y, starts)
  end do
contains
  subroutine mistakes()
    type(dmumps_struc) :: id
    integer :: i, which
    do which = 1, 2
      id%comm = 0
      id%par = 1
      id%sym = 0
      id%job = -1
      call dmumps(id)
      id%icntl(1:4) = 0
      if (which == 1) then
        id%n = 50
        id%nnz = 150
        allocate(id%irn(150), id%jcn(150), id%a(150), id%rhs(50))
        id%irn = [([i, i, i], i = 1, 50)]
        id%jcn = [([merge(50, i - 1, i == 1), i, merge(1, i + 1, i == 50)], i = 1, 50)]
        id%a = [([-1d0, 2d0, -1d0], i = 1, 50)]
        id%rhs = 0
        id%rhs(1) = 1
      else
        id%n = 400
        id%nnz = 799
        allocate(id%irn(799), id%jcn(799), id%a(799), id%rhs(400))
        id%irn = [(i, i = 1, 400), (i, i = 2, 400)]
        id%jcn = [(i, i = 1, 400), (i, i = 1, 399)]
        id%a = [(1d0, i = 1, 400), (-10.1d0, i = 1, 399)]
        id%rhs = 0.1d0 - 10.1d0 * 0.1d0
        id%rhs(1) = 0.1d0
      end if
      id%job = 6
      call dmumps(id)
      print '(a34,2es11.3,a,i0)', merge('50 pipes in a ring, 1 flows in    ', 'each 10.1 times the last, all .1  ', which == 1), &
        id%rhs(1), id%rhs(id%n), ', infog(1) is ', id%infog(1)
      deallocate(id%irn, id%jcn, id%a, id%rhs)
      nullify(id%irn, id%jcn, id%a, id%rhs)
      id%job = -2
      call dmumps(id)
    end do
  end subroutine
  subroutine times(n, starts, columns, x, y, out)
    integer, intent(in) :: n, starts(:), columns(:)
    real(8), intent(in) :: x(:), y(:)
    real(8), intent(out) :: out(:)
    real(8) :: sum_so_far
    integer :: i, k
    do i = 1, n
      sum_so_far = 0
      do k = starts(i), starts(i + 1) - 1
        sum_so_far = sum_so_far + x(k) * y(columns(k))
      end do
      out(i) = sum_so_far
    end do
  end subroutine
end program
