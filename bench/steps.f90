! The same as steps.nox in Fortran with hypre, for the matrices that `steps.nox -- write DIRECTORY`
! leaves there (Debian: libhypre-dev):
!   mpifort -O3 -march=native -fallow-argument-mismatch bench/steps.f90 -lHYPRE -o steps
!   OMP_NUM_THREADS=1 ./steps DIRECTORY
! Without a directory it does the two mistakes of traps.nox with steps.
program steps
  use mpi
  implicit none
  integer, parameter :: parcsr = 5555, amg = 2
  character(8) :: names(5) = [character(8) :: 'heat', 'ground', 'solid', 'wind', 'flat']
  character(200) :: directory, only
  integer(8) :: n8, count8, start, stop, rate, k
  integer(4), allocatable :: rows(:), columns(:), lengths(:), numbers(:)
  real(8), allocatable :: items(:), b(:), x(:), answer(:)
  real(8) :: left
  integer(8) :: matrix, m, mh, bv, bh, xv, xh, layers, solver
  integer :: which, e, n, taken
  call mpi_init(e)
  call hypre_init(e)
  call get_command_argument(1, directory)
  call get_command_argument(2, only)
  if (directory == '') then
    call mistakes()
    stop
  end if
  call system_clock(count_rate=rate)
  print '(a8,4a10,a7)', '        ', 'unknowns', 'items', 'ms', 'wrong by', 'steps'
  do which = 1, 5
    if (only /= '' .and. only /= names(which)) cycle
    open(10, file=trim(directory)//'/'//trim(names(which)), access='stream', form='unformatted')
    read(10) n8, count8
    n = int(n8)
    allocate(rows(count8), columns(count8), items(count8), lengths(n), numbers(n), b(n), x(n), answer(n))
    read(10) rows, columns, items
    close(10)
    lengths = 0
    b = 0
    do k = 1, n8
      answer(k) = mod((k - 1) * 7919, 1000_8) / 1000d0
      numbers(k) = int(k) - 1
    end do
    do k = 1, count8
      lengths(rows(k) + 1) = lengths(rows(k) + 1) + 1
      b(rows(k) + 1) = b(rows(k) + 1) + items(k) * answer(columns(k) + 1)
    end do
    x = 0
    call system_clock(start)
    call hypre_ijmatrixcreate(mpi_comm_self, 0, n - 1, 0, n - 1, m, e)
    call hypre_ijmatrixsetobjecttype(m, parcsr, e)
    call hypre_ijmatrixsetrowsizes(m, lengths, e)
    call hypre_ijmatrixinitialize(m, e)
    call hypre_ijmatrixsetvalues(m, n, lengths, numbers, columns, items, e)
    call hypre_ijmatrixassemble(m, e)
    call hypre_ijmatrixgetobject(m, mh, e)
    call vector(b, bv, bh)
    call vector(x, xv, xh)
    call hypre_boomeramgcreate(layers, e)
    call hypre_boomeramgsettol(layers, 0d0, e)
    call hypre_boomeramgsetmaxiter(layers, 1, e)
    ! (what its manual advises for grids in space, for symmetric systems and for solids)
    call hypre_boomeramgsetstrongthrshld(layers, merge(0.25d0, 0.5d0, names(which) == 'flat'), e)
    if (names(which) /= 'wind') call hypre_boomeramgsetrelaxtype(layers, 8, e)
    if (names(which) == 'solid') call hypre_boomeramgsetnumfunctions(layers, 3, e)
    if (names(which) == 'wind') then
      call hypre_parcsrgmrescreate(mpi_comm_self, solver, e)
      call hypre_parcsrgmressetkdim(solver, 40, e)
      call hypre_parcsrgmressetmaxiter(solver, 1000, e)
      call hypre_parcsrgmressettol(solver, 1d-13, e)
      call hypre_parcsrgmressetprecond(solver, amg, layers, e)
      call hypre_parcsrgmressetup(solver, mh, bh, xh, e)
      call hypre_parcsrgmressolve(solver, mh, bh, xh, e)
      call hypre_parcsrgmresgetnumiteratio(solver, taken, e)
      call hypre_parcsrgmresdestroy(solver, e)
    else
      call hypre_parcsrpcgcreate(mpi_comm_self, solver, e)
      call hypre_parcsrpcgsettwonorm(solver, 1, e)
      call hypre_parcsrpcgsetmaxiter(solver, 1000, e)
      call hypre_parcsrpcgsettol(solver, 1d-13, e)
      call hypre_parcsrpcgsetprecond(solver, amg, layers, e)
      call hypre_parcsrpcgsetup(solver, mh, bh, xh, e)
      call hypre_parcsrpcgsolve(solver, mh, bh, xh, e)
      call hypre_parcsrpcggetnumiterations(solver, taken, e)
      call hypre_parcsrpcggetfinalrelative(solver, left, e)
      call hypre_parcsrpcgdestroy(solver, e)
    end if
    call hypre_ijvectorgetvalues(xv, n, numbers, x, e)
    call system_clock(stop)
    print '(a8,2i10,f10.0,es10.1,i7)', names(which), n8, count8, 1d3 * (stop - start) / rate, maxval(abs(x - answer)), taken
    call hypre_boomeramgdestroy(layers, e)
    call hypre_ijmatrixdestroy(m, e)
    call hypre_ijvectordestroy(bv, e)
    call hypre_ijvectordestroy(xv, e)
    deallocate(rows, columns, items, lengths, numbers, b, x, answer)
  end do
  call hypre_finalize(e)
  call mpi_finalize(e)
contains
  ! With hypre's own tolerance, and nothing that makes the steps few.
  subroutine mistakes()
    real(8) :: ease(0:29), k, flow
    integer :: i, j, row, side, problem
    integer(8) :: handle, s
    do problem = 1, 2
      n = merge(900, 1000, problem == 1)
      call hypre_ijmatrixcreate(mpi_comm_self, 0, n - 1, 0, n - 1, matrix, e)
      call hypre_ijmatrixsetobjecttype(matrix, parcsr, e)
      call hypre_ijmatrixinitialize(matrix, e)
      allocate(b(n), x(n), numbers(n))
      b = 0
      x = 0
      ease = [(merge(1d-4, 1d0, mod(row / 10, 2) == 1), row = 0, 29)]
      do i = 0, n - 1
        numbers(i + 1) = i
        if (problem == 2) then
          call put(i, i, 2d0)
          if (i > 0) call put(i, i - 1, -1.5d0)
          if (i < n - 1) call put(i, i + 1, -0.5d0)
          cycle
        end if
        row = i / 30
        k = ease(row)
        do side = 1, 4
          flow = k
          j = i + merge(1, -1, side == 1)
          if (side == 1 .and. mod(i, 30) == 29 .or. side == 2 .and. mod(i, 30) == 0 .or. side == 3 .and. row == 29) cycle
          if (side > 2) then
            j = i + merge(30, -30, side == 3)
            flow = 2 * k
            if (j >= 0) flow = 2 * k * ease(j / 30) / (k + ease(j / 30))
          end if
          call put(i, i, flow)
          if (j >= 0) call put(i, j, -flow)
        end do
      end do
      call hypre_ijmatrixassemble(matrix, e)
      call hypre_ijmatrixgetobject(matrix, handle, e)
      call vector(b, bv, bh)
      call vector(x, xv, xh)
      call hypre_parcsrpcgcreate(mpi_comm_self, s, e)
      call hypre_parcsrpcgsettwonorm(s, 1, e)
      call hypre_parcsrpcgsetup(s, handle, bh, xh, e)
      call hypre_parcsrpcgsolve(s, handle, bh, xh, e)
      call hypre_ijvectorgetvalues(xv, n, numbers, x, e)
      print '(a34,2es11.3,a,i0)', merge('above layers of felt, 1           ', 'not symmetric, 1 at both ends     ', problem == 1), &
        x(1), x(n), ', the error flag is ', e
      deallocate(b, x, numbers)
    end do
  end subroutine
  ! (b is what the matrix makes of ones)
  subroutine put(i, j, item)
    integer, intent(in) :: i, j
    real(8), intent(in) :: item
    call hypre_ijmatrixaddtovalues(matrix, 1, [1], [i], [j], [item], e)
    b(i + 1) = b(i + 1) + item
  end subroutine
  subroutine vector(values, v, handle)
    real(8), intent(in) :: values(:)
    integer(8), intent(out) :: v, handle
    call hypre_ijvectorcreate(mpi_comm_self, 0, n - 1, v, e)
    call hypre_ijvectorsetobjecttype(v, parcsr, e)
    call hypre_ijvectorinitialize(v, e)
    call hypre_ijvectorsetvalues(v, n, numbers, values, e)
    call hypre_ijvectorassemble(v, e)
    call hypre_ijvectorgetobject(v, handle, e)
  end subroutine
end program
