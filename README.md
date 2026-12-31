# sci

Scientific computing for [Nox](https://github.com/Neperion/nox), written in Nox:
arrays, linear algebra, sparse matrices, eigenvalues, Fourier transforms, differential
equations, fitting curves, finding lowest points and zeros, and NumPy's files. No BLAS, no
LAPACK, no FFTW, no C compiler.

```nox
std := import("std.nox");
using std.prelude;
sci := import("sci");
Matrix := sci.Matrix;
Vector := sci.Vector;

main := proc() -> Result(sci.Error) {
    a := std.heap.allocator;
    // 2x + y = 5, x + 3y = 10
    m := try Matrix(f64).from_rows(a, [[2.0, 1.0], [1.0, 3.0]]&);
    defer m mut&.drop(a);
    b := try Vector(f64).from(a, [2], [5.0, 10.0]&);
    defer b mut&.drop(a);
    x := try m.solve(a, b);
    defer x mut&.drop(a);
    println(f"{x&.fmt()}");                  // [1.0, 3.0]
    return .ok;
};
```

- **As fast as the usual C libraries, or close**, on one thread: a product of
  two 1000 by 1000 matrices takes 31 ms, with NumPy 29; the Fourier transform of a
  million numbers 14 ms, with NumPy 28. The program asks the
  processor for AVX2 and AVX-512 as it runs, so that it is fast on a new one and
  still runs on an old one. [Every timing](docs/design.md#speed), beside NumPy,
  Julia and Fortran, the slower ones too.
- **An answer that means nothing is an error.** `solve` says that a matrix is
  singular where NumPy and Julia answer with noise.
- **Differential equations without choosing a method**: it finds out whether they are
  stiff, which numbers depend on which, and where the rates jump. A relay that SciPy
  sends to 848114 comes back to 0.
- **Curves, lowest points and equations without options to get right**: all 54 fits of NIST's
  collection come out as they should from the starts that come with it, where SciPy's `curve_fit`
  finds 29. One that can't be found is an error, not a number with a flag beside it.
- **Sparse matrices are solved the best way for each**, which it finds by itself: a circuit
  of 200,000 nodes takes 0.9 s, with SciPy 20 s and with Fortran's MUMPS 1.9 s. The heat in a
  body of a million points takes 3.7 s, with hypre 6.6, which has to be told how.
- **Nothing is copied, stretched or started that you didn't write**: no hidden
  copies, no repeated rows, no threads but those you pass.
- **The same bits** with any number of threads, and on every processor for those
  who ask.

[Why it is the way it is](docs/design.md) has each choice, what it avoids, and
the same mistakes made in NumPy, Julia and Fortran.

## Getting started

sci needs a Nox newer than its last release, built from the repository; for now
from its branch `claude/sci-needs`, until what sci needs is merged
([383](https://github.com/Neperion/nox/pull/383),
[384](https://github.com/Neperion/nox/pull/384),
[398](https://github.com/Neperion/nox/pull/398) and
[418](https://github.com/Neperion/nox/pull/418) with those before it). In a folder of your
program:

```
nox fetch --save sci https://github.com/Neperion/sci/archive/main.tar.gz
nox run program.nox
```

with the program above as `program.nox`.

## What it does

| To | write | |
|---|---|---|
| make an array | `Matrix(f64).from_rows`, `Vector(f64).from`, `Array(f32, 3).full`, `build`, `evenly`, `identity` | [arrays](examples/arrays.nox) |
| look at a part, without a copy | `m.row(i)`, `m.column(j)`, `m.transpose()`, `m.diagonal()`, `m.slice(...)`, `m.part(axis, from, to)` | [arrays](examples/arrays.nox) |
| compute with each item | `add`, `sub`, `mul_each`, `div_each`, `scale`, `map`, `zip`, `combine` | [arrays](examples/arrays.nox) |
| sum up, all or along an axis | `sum`, `mean`, `min`, `max`, `norm`, `dot`, `fold`, `sum_axis`, `index_of_max` | [arrays](examples/arrays.nox) |
| multiply matrices | `m.mul(a, other)` | [threads](examples/threads.nox) |
| solve a system | `m.solve(a, b)`, or `m.lu(a)` to solve several; `m.cholesky(a)` for a symmetric one, twice as fast | [solve](examples/solve.nox) |
| solve one with many unknowns, each of which has to do with only a few others | `Sparse(f64).from_entries(a, shape, entries)`, then `m.solve(a, b)`, or `m.factor(a)` to solve several and `renew` for new numbers | [plate](examples/plate.nox) |
| the same with hundreds of thousands of unknowns, for points in space | the same `m.solve(a, b)`, which then goes step by step, or `m.solver(a)` to solve several | [wall](examples/wall.nox) |
| solve one whose matrix is too large to write down | `sci.solve_by_steps(a, b, multiply)` | |
| compute with such a matrix | `m.mul(a, x)`, `m.mul_sparse(a, other)`, `add_scaled`, `transpose`, `take`, `filter`, `kronecker` | [plate](examples/plate.nox) |
| fit a curve, and see how sure its parameters are | `sci.fit(a, places, values, start, curve)` | [coffee](examples/coffee.nox) |
| the same where the unknowns only multiply something: no start is needed | `m.least_squares(a, b)` | [fit](examples/fit.nox) |
| find the lowest point of a function of many numbers | `sci.minimize(a, start, height)`, `minimize_with_slopes` if you know them, `minimize_squares` for a sum of squares | [warehouse](examples/warehouse.nox) |
| find the lowest point of a function of one number | `sci.find_lowest(from, to, f)` | |
| find where a function is 0 | `sci.find_zero(from, to, f)`, `sci.find_zeros(a, from, to, f)` for all of them | [coffee](examples/coffee.nox) |
| solve equations that aren't lines | `sci.solve_equations(a, start, offs)` | [vinegar](examples/vinegar.nox) |
| find eigenvalues of a symmetric matrix | `m.eigen_symmetric(a)`, or `m.eigenvalues_symmetric(a)` without the vectors | [springs](examples/springs.nox) |
| find eigenvalues of any other square matrix, which may be complex | `m.eigen(a)`, or `m.eigenvalues(a)` without the vectors | [population](examples/population.nox) |
| find singular values, the rank, the main directions of data | `m.svd(a)`, `m.singular_values(a)` | [directions](examples/directions.nox) |
| solve what has no answer or many | `m.svd(a)`, then its `solve` | [directions](examples/directions.nox) |
| invert, find a determinant | `m.inverse(a)`, `m.determinant(a)` | [solve](examples/solve.nox) |
| find the frequencies of a signal, or of a picture | `x.rfft(a)` and back with `irfft(a, n)`, `z.fft(a)` and `ifft` for complex numbers, `fft_axis` along one axis, `rfft_frequencies` | [tones](examples/tones.nox) |
| the same for sound as it comes in | `sci.Fourier(f32).new(a, 1024)`, then its `rfft` for each block, without new memory | [tones](examples/tones.nox) |
| smooth, sharpen, look for a pattern | `x.convolve(a, weights)`, `x.correlate(a, weights)` | [tones](examples/tones.nox) |
| say how numbers are spread | `x.variance()`, `x.standard_deviation()`, `x.median(a)`, `x.quantile(a, 0.95)`, `x.histogram(a, 20)`, and `variance_axis`, `median_axis` for each column or row | [measurements](examples/measurements.nox) |
| see what goes together | `m.correlation(a)`, `m.covariance(a)` for all columns of a table, `x.correlation(y)` for two | [measurements](examples/measurements.nox) |
| sort, and pick by place | `x.sorted(a)`, `x.order(a)`, `m.take(a, 0, places)` | [measurements](examples/measurements.nox) |
| sum up as it grows, take differences | `x.running_sum(a, 0)`, `x.differences(a, 0)` | [measurements](examples/measurements.nox) |
| see how something changes over time: a differential equation | `sci.solve_ode(a, start, times, rates)`, and `sci.ode_error` for how far off that is | [epidemic](examples/epidemic.nox) |
| the same until something happens, or with changes on the way | `sci.Ode.new(a, t, start)`, then `until`, `go_to`, `step` | [ball](examples/ball.nox) |
| compute with complex numbers | `std.math.Complex(f64)`, and of an array of them `z.real()`, `z.imaginary()`, without a copy | [tones](examples/tones.nox) |
| share arrays with Python | `npy.load`, `npy.save` | [numpy_files](examples/numpy_files.nox) |

Every operation that makes an array has a twin that writes to one that exists:
`add_into`, `mul_into`, `map_into`.

Three rules hold everywhere:

- What takes an allocator makes new memory, which `drop` frees. What doesn't is a
  view of the same items.
- Shapes that don't fit are an error in every build. An index out of range is a
  bug, and panics in `debug` and `safe` builds as a slice's does.
- An array prints as `f"{m&.fmt()}"`.

Build programs that compute with `-O fast`.

## Systems

| | |
|---|---|
| Linux, x86-64 and 64-bit Arm | tested with every change |
| Windows, x86-64 | tested with every change |
| macOS, Apple's processors | tested with every change |

## What isn't there yet

There are no systems of equations with complex numbers, and nothing on the graphics card.
[The whole list](docs/design.md#what-isnt-there), and what is slower than it
should be.

## Licence

MIT, see [LICENSE](LICENSE).
