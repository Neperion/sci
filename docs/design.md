# Why sci is the way it is

sci is for programs that compute with arrays of numbers: a system of equations
solved, a curve fitted, a table summed. This page says which choices were made,
which mistakes of other libraries they avoid, and which test or timing shows it.

It was compared with NumPy 2.5 and SciPy 1.18 (Python), Julia 1.13, Fortran
(gfortran 13), and to a lesser degree MATLAB, Rust's ndarray and faer.

## The same mistakes in four languages

`bench/traps.nox`, `traps.py`, `traps.jl` and `traps.f90` make the same
mistakes. This is what came out:

| | sci | NumPy | Julia | Fortran |
|---|---|---|---|---|
| solve with a singular matrix (0.1 to 0.9) | error | -4.5e15 | -4.5e15 | nothing to solve with |
| solve with a Hilbert matrix of 15, right answer all 1 | error | -922 to 702 | -1739 to 1321 | |
| symmetric eigenvalues of (1 2, 3 4) | error | those of (1 3, 3 4) | right, the slow way | |
| the same with a NaN above the diagonal | error | -0.85, 5.85 | error | |
| eigenvalues of (1 2, 3 4), then of (0 -1, 1 0) | complex, complex | complex, complex | real, complex | |
| a column plus a row | error | 3 by 3 | 3 by 3 with `.+` | |
| 8 numbers plus 5 | error | error | error | reads past the end |
| 0.1 added ten million times (f32), by row | 1000000.0 | 1000000.0 | 1088000 | 1087937 |
| the same, by column | 1000000.0 | 1087900 | 1000000 | 1000000 |
| 100 bytes of 100 added up | 10000 | 10000 | 10000 | 16 |
| the transform of 5 numbers and back | asks how many | 4 numbers | asks how many | |
| 5 numbers smoothed with 8 weights, "same" length | 5 numbers | 8 numbers | | |
| a product written over a part of its own operand | error | right | **wrong** | not checked |
| a part of an array copied onto itself, one further | error | right | right | not checked |

And with differential equations (SciPy's `solve_ivp`, Julia's DifferentialEquations.jl, and in
Fortran DOP853 and RADAU by Hairer and Wanner), with the tolerance that is there when none
is given. Fortran has none; it got SciPy's:

| | right | sci | SciPy | Julia | Fortran |
|---|---|---|---|---|---|
| a spring after 100 turns | 1 | 1.000000007 | 0.975 | 1.024 | 0.955 |
| 1e-9 of something that dies away, after 5 | 6.738e-12 | 6.738e-12 | 1.2e-9 | 9.4e-11 | 4.9e-12 |
| y' = y², which ends at 1, asked for at 2 | none | error | 4.8e14, and a flag | 5.4e15, and a flag | 3.1e14, and a flag |
| a relay by a method for stiff equations, to 1e-6 | 0 | -0.000005 | **848114** | -0.006 | **-948** |

And with lowest points, zeros and curves (SciPy's `optimize`, Julia's Optim, LsqFit,
NonlinearSolve and Roots), again as they come:

| | right | sci | SciPy | Julia |
|---|---|---|---|---|
| the lowest place of e^-x | none | error | 12.01, success | 18.9, converged |
| of cos x, from 0, which is the top | 3.14159 | 3.14159 | 0, success | 0, converged |
| of 1e-9 (x - 3)², from 0 | 3 | 3 | 0, success | 0, converged |
| of (x / 1e6 - 3)², from 1e6 | 3e6 | 3e6 | 1e6, success | 3e6 |
| slopes given with a wrong sign, lowest at (1, 2) | none | error | (0, 0), success | (0, 0), and a flag |
| the zero of tan between 1 and 2 | none | error | 1.5708 | 1.5708 |
| x² + 1 = 0, from 1 | none | error | 0, and a warning | 0, and a flag |
| the curve 2.5e-9 e^(-1.3 x) + 5e-10, nothing below 0 | 2.5e-9, 1.3, 5e-10 | right | 1e-9, 1, 1e-9 | 1.04e-9, 1, 9.8e-10 |
| the curve 2.5 e^(-1.3 x) + 0.5, computed in f32 | 2.5, 1.3, 0.5 | right | 1.47, 1.17, 0.67, and a warning | error |
| a curve that doesn't depend on its fourth parameter | none | error | 1, and a warning | right without errors |
| errors of the parameters when the measurements get ten times as inexact | ten times | ten times | the same | ten times |

And with sparse matrices (SciPy's SuperLU, Julia's CHOLMOD and UMFPACK, Fortran's MUMPS; for the
last two the steps of SciPy's `cg`, Krylov.jl's and hypre's, and `solve_by_steps`):

| | right | sci | SciPy | Julia | Fortran |
|---|---|---|---|---|---|
| 50 pipes in a ring, where water flows in and nowhere out | none | error | 1.5e15 | 9.5e15 | 1.5e15 |
| 400 unknowns, each 10.1 times the one before, the last | not to be told | error | NaN, and a warning | -Inf | NaN |
| a symmetric grid of which one item is off by its last digit | Cholesky's way | Cholesky's | LU, as for all | LU | what it is told |
| the warmth above layers of felt, by steps | 1 | 1.0000000000001 | 0.000001, and a flag that says success | 0.99999998 | 1.000 |
| the steps for symmetric matrices with one that isn't | 1 and 1 | 1 and 1 | -1.7 and -0.6, and a flag | -1.4 and -0.5, and a flag | -0.4 and -0.1, and a flag |

NumPy does the last two of the first table right with a copy it doesn't mention. sci says that the
memory is shared and leaves the copy to the program.

## The choices

### One type, whose dimensions the compiler knows

`Array(T, N)` is an owner, a view, a row and a transpose. Rust's ndarray has a
type for each kind of owner, and every procedure that takes an array has to say
which it wants. NumPy has one type, but the number of dimensions is only known
as the program runs, so that a mistake there is found late or never:
[I don't like NumPy](https://dynomight.substack.com/p/numpy) is about little
else. Here `m.row(0).row(0)` doesn't compile.

An array is a pointer, a shape and strides, passed by value like a slice.
Dropping a view does nothing, since only the owner has something to free.

### The allocator says what is new

What takes an allocator makes new memory. What doesn't is a view. In NumPy
`a[1:3]` is a view and `a[[1, 2]]` a copy, and `reshape` is one or the other as
it happens. In Julia `a[1:3]` copies, and
[its own advice on speed](https://docs.julialang.org/en/v1/manual/performance-tips)
is to write `@view` before it. A Fortran compiler makes
[copies nobody wrote](https://www.intel.com/content/www/us/en/docs/fortran-compiler/developer-guide-reference/2025-2/implications-for-array-copies.html)
when a slice is passed on, on the stack, which may overflow.

Here `reshape` of items that aren't in one run is an error, and `copy` is the
only thing that copies.

### Shapes are never stretched

NumPy and Julia repeat a row until it fits a matrix, and a column until it fits
a row. A forgotten transpose then gives a large matrix instead of an error.
Here different shapes are `.shape_mismatch`, and the one that shall be repeated
says so: `days.sub(a, try means.repeat(0, 4))`. `repeat` copies nothing.

### An answer that means nothing is an error

NumPy and Julia only refuse a matrix whose elimination meets an exact zero.
Rounding almost always leaves something else, and they answer with noise. MATLAB
and SciPy print a warning. Here every factorization has a `condition`: how much
a mistake in the numbers can grow. When it is so large that no digit of the
answer is right, `solve` returns `.singular`.

The number is estimated with a few extra solutions, as LAPACK's own expert
procedure does (Hager 1984, Higham 1988). It takes 5 of the 22 ms at 1000
equations, and a smaller part of larger ones. Rows and columns are scaled for it
first, so that equations in other units aren't taken for singular ones.

### Factorizations are values

`m.lu(a)` can be kept, and solves for as many right sides as there are. In NumPy
each `solve` starts from nothing, which leads people to compute the inverse, and
that is slower and less exact.

### Which solution is the caller's word

Asking for the singular values answers what `solve` and `least_squares` refuse: a
matrix whose columns say the same twice. `m.svd(a)` has the `rank`, and its `solve`
gives the shortest of the best answers. MATLAB's and Julia's `\` choose a way by
looking at the numbers of the matrix, so that a last digit can change which
procedure runs and what an answer that isn't the only one looks like. Here the
name says the way.

### Symmetric is said, and checked

`eigen_symmetric` is for symmetric matrices, and gives real values in order and
vectors at right angles. NumPy's `eigh` and SciPy's take the lower half of whatever
they get, so that a mistake in the other half is never seen, not even
[a NaN](https://github.com/numpy/numpy/issues/20280). Julia's `eigen` looks whether
the matrix is symmetric to the last bit, and goes the general way when a sum was
rounded another way: four times slower, to vectors that aren't quite at right angles.
Here a matrix whose two halves differ by more than rounding is `.not_symmetric`, for
`cholesky` too, a last digit is forgiven, and an infinity or a NaN is
`.not_finite` (`test_mistakes`).

### Vectors point one way

An eigenvector turned round is one too, and which of the two comes out depends
on the library, its version and the processor. A plot is mirrored after an update,
and a test fails. scikit-learn turns them
[after the fact](https://scikit-learn.org/stable/modules/generated/sklearn.utils.extmath.svd_flip.html)
for that reason. Here the first large item of each is above 0, whatever was
computed on the way.

The singular vectors are in columns on both sides, `left` and `right`. NumPy
returns the right ones in rows, as `Vh`, which isn't what a formula from a book means
by V.

### Sums are exact enough in every direction

Adding ten million equal numbers one by one loses a tenth of an f32's sum.
Adding in halves loses nothing worth naming, at the same speed. NumPy does so
only along the axis that lies side by side in memory, Julia only along the
other. Here it is done along every axis (`test_sums`).

Sums of small integers are 64 bits wide, so that 100 bytes of 100 are 10000.

### No operators

`a + b` can't call a procedure in Nox, so that it can't hide one that takes
memory, and can fail. Where that is long, `combine` takes the formula as it is
written on paper and goes over the items once, without the memory for steps in
between that `a + 2 * b - c` takes in NumPy:

```
r := try Matrix(f64).combine(a, [x, y, z]&, proc(v:) -> { return v[0] + 2.0 * v[1] - v[2] });
```

It is the idea of Julia's dots and of Fortran's array expressions, whose speed
it has (1.2 ms for a million items each, NumPy 1.8).

### Threads are given, not found

OpenBLAS has threads of its own beside the program's, and how many is one
setting for everything. In Julia, products made inside a threaded loop took
[19.4 ms, and 8.1 with that setting tuned](https://discourse.julialang.org/t/matrix-multiplication-is-slower-when-multithreading-in-julia/56227/12).
Here nothing starts a thread. A program that wants more passes its pool, and the
result is the same to the last bit with any number of threads
(`tests/threads_test.nox`).

What the threads do is made of parts that depend on the matrix alone, never on how many
threads there are. Who does a part is another matter, and decides how fast it goes:

- **Nobody waits for a round to end.** LU and Cholesky cut the matrix in strips of columns
  (`strips.nox`). Each strip hears of all strips before it, then it is factored. While one thread
  factors the next strip, the others tell those further right about the last ones. (When
  only the products inside LAPACK's way have threads, all but one wait while the next columns
  are factored.)
- **Everybody does the same parts each time.** The way to eigenvalues and singular values
  needs a product of what is left of the matrix with a vector for each column: a thousand
  rounds of 50 µs. To wake threads takes as long as that, and if each then takes the next
  part that is free, it finds its rows in another processor's cache. So they stay awake
  between rounds, and each has parts of its own (`team.nox`). Who finds nothing to do for a
  millisecond leaves.

### The processor is asked, not the user

A Fortran program has to be compiled for the processor it runs on to be fast,
and doesn't run on an older one then. NumPy and Julia bring OpenBLAS, which has
a version for each processor, written in assembly.

sci asks the processor as it runs and takes the widest registers it has:
AVX-512, AVX2 with FMA, or the 16 bytes that every one has. The call is the same,
and so is the program. Each version is tested against a plain loop on every
processor that has it (`tests/kernels_test.nox`).

Wider versions round once where others round twice, so that products and what is
made of them differ in the last digits from one processor to another. With
`.same_everywhere = true` they don't, and take two to six times as long. The
test has the bits, and x86-64 and 64-bit Arm give the same. Everything that
isn't a product gives the same bits anyway: sums, dots, norms, `combine`.

### Files run nothing

An `.npy` file can hold Python objects, and reading them runs what they say.
NumPy has refused that unless asked
[since 1.16.3](https://numpy.org/doc/2.0/release/1.16.3-notes.html). sci has no
way to ask. What a
file claims about its size is held against its real size before any memory is
taken, and a type that would lose digits is an error.

### Eigenvalues by halves

The matrix becomes one with three diagonals (or two, for singular values), 32
columns at a time, as in LAPACK. That one is cut in two, both halves are solved,
and joined (Cuppen 1981). Joining is where this went wrong at first: computed
roots that are right to the last digit gave vectors that weren't at right
angles. The way out (Gu and Eisenstat 1994, 1995) is to take the roots as they are
and to look for the matrix that has exactly these. Most of the work is then
products of matrices, and the rest shrinks as roots that are close together are done
at once.

LAPACK falls back to a slower way when its iterations don't end. Here each root
lies in an interval that is halved when a step doesn't help, so that it always
ends (`secular.nox`).

`tests/eigen_test.nox` holds the results against the matrix they came from, for
ten kinds of matrices: noise, all equal, numbers that double with each row until f32
ends, values that come twice. The vectors are at right angles to within a few last
digits times the number of rows in every one.

### Eigenvalues of any matrix are complex

A matrix that turns the plane leaves no direction as it is: its eigenvalues are ±i. In
Julia the type of `eigvals(m)` depends on the numbers in `m`, `Float64` one day and
`ComplexF64` the next. Here `m.eigen(a)` and `m.eigenvalues(a)` always give complex
numbers, and `eigen_symmetric` real ones, because the caller knows that it is symmetric.

They are sorted by their real and then by their imaginary parts, as in Julia: NumPy and
SciPy give them in the order in which they were found. A vector has the length 1, and
its first large item is a real number above 0, so that two programs get the same one.

How it works:

- **Rows and columns are weighed against each other first**, and what is a triangle already
  is put aside. It is a gain nearly always: of 1954 matrices of numbers between 1e-15 and
  1e15, in 66 of 100 the worst eigenvalue came out more than a hundred times as
  precise with LAPACK's routines, and in 4 of 100 that much less. The harm is known for matrices
  in which rounding errors stand where zeros should be. The weights go by the
  lengths of rows and columns rather than by sums (James, Langou and Lowery
  2014), and MATLAB's example of the harm comes out right (`test_hard`).
- **Many chases follow each other closely**, and what they do together is written down in
  one small matrix, so that nearly all the work is products of matrices. The end of the
  matrix is solved on the side in each round, which finds eigenvalues long before the
  numbers below the diagonal have vanished (Braman, Byers and Mathias 2002). LAPACK
  works like this too, from 75 rows on.
- **The vectors come from the triangle in blocks**, in real numbers also for complex
  ones, and are multiplied at the end.

Such an iteration may go round in circles, or stop at a wrong answer. Five faults were
found by some forty million small matrices of a few whole numbers, of many equal
eigenvalues, or with their transpose their negative, and fifty thousand large ones, held
against sums that have to be right. Two of them: the smallest floats have hardly any
digits, and a reflection made of them doesn't keep lengths; and an eigenvalue that is there
several times is moved by every round as far as its copies are apart, so that it takes
luck to find it, and patience. (The longest search took 250 rounds. After 1000 it is an
error.) Those matrices are now in `tests/eigen_any_test.nox`.

A matrix may have fewer directions than rows. As in the other libraries, some of the
vectors are then the same but for rounding; `m.eigen(a)` doesn't say so.

### Fourier transforms without a planner

FFTW, which Julia and most Fortran programs use, tries out many ways of doing a
transform and keeps the best as a plan. The price is on the caller: while it tries, it
[overwrites the numbers](https://fftw.org/doc/Complex-One_002dDimensional-DFTs.html), and
[only one thread may plan at a time](https://fftw.org/doc/Thread-safety.html). A plan that
is made without trying is not faster than what is here.

Here there is one way for each size, taken by looking at the memory rather than at the
count of operations:

- **The real and the imaginary parts are apart** while it works, so that every
  register holds one kind and nothing is shuffled inside a pass.
- **Up to 16 signals are transformed side by side.** Reading a matrix by columns is then
  as fast as by rows, where one column at a time waits for the memory at every
  number.
- **Signals beyond the caches are taken as a matrix** (Bailey 1990): columns, then rows, and
  the memory is gone over three times instead of once for each pass. A million numbers
  take half as long as with NumPy, SciPy and FFTW.
- **Large arrays ask for large pages** on Linux, as NumPy's do. That alone halved the
  time of a long transform.
- Any length works. Those with a prime factor above 31 go by a longer transform
  (Bluestein 1970).

Every operation is the same whatever the width of the registers, so that the
result has the same bits on every processor and with any number of threads
(`test_same_on_every_level`).

What it takes from others, and what not:

- `fft` transforms every axis, as in Julia, and `fft_axis` one. NumPy's `fft` does the
  last axis only, of a picture too, and `fftn` all of them.
- `irfft` has to be told how many numbers there were. NumPy guesses an even count: five
  numbers transformed and back are four others.
- Real numbers have `rfft`, with half the work and half the result. `fft` of them
  gives all frequencies, so that code from a book works as written.
- The way back divides by n, as in all four languages.
- `sci.Fourier` is a plan for one length, for sound as it comes in: after `new` it
  asks for no memory.

### A convolution picks its way

NumPy's `convolve` always sums up n · m products. SciPy has several to choose
from (`convolve`, `fftconvolve`, `oaconvolve`, `ndimage.convolve`). Here
there is one: it sums up short weights, takes a long signal in blocks through Fourier
transforms for longer ones, and counts beforehand which is faster.

Transforms spread their rounding errors over all items: next to a sum of 1e10, one of
600 comes out as 600.0000002. `.exact = true` sums up each item by itself.

The parts have names (`.whole`, `.same`, `.inside`), and `.same` is as long as the
signal. In NumPy it is as long as the longer of the two, and "valid" exchanges them
when the weights are longer; that is an error here.

`correlate` doesn't turn the weights round, as filters for pictures are written.

### A spread is of a sample, or says that it isn't

`variance` divides by n - 1, as in Julia, R, MATLAB and pandas. NumPy divides by n
unless it is told `ddof=1`, so that the same column of a table has two standard
deviations in one Python program,
[depending on who is asked](https://towardsdatascience.com/a-tale-of-two-variances-why-numpy-and-pandas-give-different-answers/).
Here the other one has a name: `x.variance(.population)`.

The formula that takes the fewest steps, the mean of the squares less the square of the
mean, has no digits left when the numbers are large next to their spread: for
4, 7, 13 and 16 with a billion added it gives -128, in Fortran as anywhere. The
textbook's two passes read the memory twice. Here each run of 256 numbers has its own
mean, and the runs are joined two by two (Chan, Golub and LeVeque 1983): one pass, and
the 30 that is right.

### Columns are variables

`m.covariance(a)` of 1000 days and 3 sensors is 3 by 3, as in Julia, R and pandas. NumPy
takes each row for a variable, and answers with a matrix of 1000 by 1000.

A column that never changes goes together with nothing: there is no number to say.
Its mean is rounded, though, so that a column of 0.1 leaves a noise of 1e-17, and NumPy
and Julia divide one noise by another. Here it is the error `.constant`.

### Quantiles without sorting

Which quantile is meant between two numbers has nine definitions in the literature
(Hyndman and Fan 1996). Here it is the one that NumPy, Julia, R and spreadsheets take
unless they are told otherwise.

Nothing is sorted for one. A sample of 2048 numbers says between which two the answer
almost certainly is; one pass counts what is below and keeps the few that are
between. The median of a million takes a fifth of NumPy's time and half of Julia's.
`quantiles` finds several, and sorts only when more than eight are asked for. The
result is the same as from sorted numbers, to the last bit (`test_quantiles`).

A NaN among the numbers gives NaN. It is the caller who knows whether it may be left out.

### Histograms count what they leave out

A bin holds what is from its edge up to the next one, and the edges decide. NumPy
computes the bin and corrects it, but its edge next to 0.3 is
0.30000000000000004, so that ten bins from 0 to 1 count 0.3 as one of those between
0.2 and 0.3. Here that edge is 0.3.

Numbers beyond the ends, and NaNs, vanish in NumPy and in Julia. Here
`below`, `above` and `nan` have them, so that the counts always sum up to all.

### Sums that grow keep their digits

`running_sum` keeps what each addition rounds away and gives it back
(Knuth 1969). The last of ten million f32 of 0.1 is a million. In NumPy and Fortran it is
1087937, in Julia 999999.5.

### Order is stable, NaNs are last

`order` gives the places that would sort the numbers, equal ones in the order they
came in. NumPy's `argsort` leaves that open unless it is asked for `kind="stable"`,
and small arrays hide it.

### Differential equations: one call, which finds out the rest

`sci.solve_ode(a, start, times, rates)` is all that most programs need. SciPy has six
methods to choose from, Julia more than a hundred, and the usual advice is to try one and to
take another if it is slow. What a user would choose is found out here, on the way:

- **The method.** Equations are stiff when something in them is driven back at once, as in
  chemistry, circuits and heat: the usual methods then take millions of tiny steps. sci
  has one method for each kind, of the highest order that pays: Verner's of order 8 with 13
  stages, and Radau IIA with 5 stages, of order 9. It begins with the first, and
  changes when what would be driven back is faster than the steps can be, or much faster than the
  answer itself moves; and it changes back. LSODA does this too, from Adams' methods to BDF.
  (Fourteen methods were compared on ten of the usual test problems: these need the
  fewest rates from about three digits on.)
- **Which number depends on which.** A stiff method needs to know how each rate changes with
  each number. For a tube with 1000 numbers SciPy asks for the rates a thousand times
  in each round, unless it is told which depend on which. Here halves of the numbers are moved, then
  quarters, and so on: 78 questions, once, and 133 for 100,000 numbers. After that six are
  enough, and the numbers are put in an order in which the systems to solve are narrow.
- **The first step, all others, and how many.** There is no limit to the number of steps.
- **Where the rates jump.** See below.

**The tolerance is 1e-8, for each number, by its own size.** The others take 1e-3 when nothing
is said: a spring is off by 2% after a hundred turns, and few programs say anything. They
also have a second, absolute tolerance, 1e-6: whatever is smaller than that isn't
computed at all. Here a number is held to a part of the largest that it has been lately (each step
forgets a tenth), so that a trace of 1e-9 is as exact as a ton, and one that goes through 0
doesn't ask for the impossible. The largest error of all numbers counts, not their mean: in
a mean of a thousand numbers one may be off by thirty times what was asked for.

**What was asked for is the error of a step, and `ode_error` says that of the answer.** No
solver can promise the second one: it depends on the equation. Most don't mention it.
`ode_error(a, answer, times, rates)` solves once more, a hundred times as exact, and gives the
difference for every number at every time.

**The error of a stiff step is guessed anew.** The usual way, from RADAU, takes a method of
lower order beside it. That tells much for loose tolerances, and too little where the method
falls short of its order, which stiff equations make it do: compared with steps that were cut into
many, some were off by up to 700 times what was allowed. The way through the stages obeys the
equation at each of them; by how much it fails to at the beginning of the step says how far
off the end is, once it went through the same systems that the step is solved with. That costs
no rates, and the answers became 20 to 1000 times as exact with the same work.

**Jumps are found.** Rates that jump, because a lamp is lit or a number crosses a line, are
the rule outside of textbooks. A step across the jump is wrong in a way that its error
doesn't always show, and that is how a relay gets to 848114. When steps fail one after the other
sci looks for a jump, by halves, down to the last float. If the time makes it, a step ends there and
the next one begins behind it. If a number crossing a line does, it goes up to the line and over it
in a tiny step. On 2000 random systems with 3420 crossings, compared with the same solved
piece by piece, one was missed: a number that was over the line only for a moment inside a
step. If the numbers can't leave the line any more, as a box that friction stops, it is an
error, `.endless`: the equation has no answer there that a computer can step along. (Who
knows the times of the jumps gives them as `.jumps`, which costs nothing.)

**What happens in between is seen.** `Ode.until(a, end, rates, crossing)` stops where something
becomes 0: a ball hits the ground, a tank is empty. SciPy and Julia look for a change of sign
from step to step (Julia at ten places inside), and steps are long: what goes below 0 and comes
back is missed. Here there are seven places in each step and a search where the value came near 0
and went away again. It stops at the time itself, the numbers may be changed there, and it goes
on: SciPy's answer to a bouncing ball is a loop around `solve_ivp`. The ball that bounces less
and less, and would do so without end before it rests, is `.endless` too instead of falling
through the floor.

**Failing is an error.** An equation whose answer ends, as y' = y², gives `.too_steep`. SciPy and
Julia return numbers of 1e14 with a flag beside them that has to be read.

### Lowest points, curves and equations: what they answer is one

`minimize`, `minimize_with_slopes`, `minimize_squares`, `fit`, `solve_equations`, `find_zero`,
`find_zeros` and `find_lowest` are eight names for eight questions. SciPy's `minimize` has 15
methods, `root` ten, `curve_fit` three, `root_scalar` eight, and each with its own options for when
to stop, which decide whether the answer is right: with them as they come BFGS finds 14 of the 22
lowest points below, and 17 with the strictest. Here there is one method for each
question, and it stops where the numbers don't tell more.

**Nothing is taken to be about 1.** That is what most of the wrong answers above come from: a
slope of 1e-9 counts as flat, a step of 1e-8 as small, and 1e6 starts with a step of 1. sci asks at
the start how far each number has to move to matter, and measures everything else in that. So a
problem in metres and the same one in nanometres have the same answer (`test_every_size`).

**Noise is measured.** The slopes come from differences between places close by. Too close, and
they are the noise of the function; too far, and its bend is in them. How much noise there is
shows in the differences of differences (Moré and Wild 2011), which takes a few calls, and where
it is so coarse that it shows only farther apart, a few more (`test_kinds_of_noise`,
`test_rounded_curves`). That sets how far apart the places are, and tells when it can't
get any lower. So the lowest point of a simulation that is right to a few digits is found, as well
as these digits tell, where the usual step of 1e-8 finds slopes that aren't there.

**A lowest point is one.** Where it got flat it looks beside it, along the ways that change
nothing, before it says so: a top, a ridge or a saddle is as flat, and `minimize` of cos x that
begins at 0 goes down to π. Ground that goes down without end is `.no_minimum`; one where the last
steps still made a difference `.no_convergence`. Slopes that aren't those of the function, the most
common mistake of all with them, are found where it starts: `.wrong_slopes`.

**Heights:** L-BFGS with the last 50 steps (20 with more than 200 numbers), with a scale for each
number. L-BFGS-B keeps 10, from when memory was dear.

**Curves and squares:** Levenberg's and Marquardt's way with trust regions, as MINPACK, and more
of what was found out since: the slopes are measured only when what each step teaches about them
isn't enough any more (Broyden 1965), a step that was wrong because the ground bends is tried
again along the bend (Transtrum and Sethna 2012), and the bend is learned where the curve
doesn't get close to the data (NL2SOL, 1981). At first no parameter moves by more than its own size:
MINPACK's first step may be a hundred times as long, and a curve that is sent to where the data
says nothing never comes back. Limits hold at every step, with no variant for them.

NIST has 27 sets of data whose best curves are known to 11 digits, with two starts each, one of
them bad. `fit` finds all 54, to six digits or more, as they come. MINPACK finds 29 that way, SciPy's
other method at most 43, and Julia's LsqFit 49.

**The errors of a fit are what was asked.** `errors` in the options are how far off each value may
be, and `Fit.errors` follow from them. `curve_fit` takes them only as weights unless it is told
`absolute_sigma=True`, so that measurements ten times as bad give parameters as sure as before. A
parameter that the data says nothing about is `.undetermined`, and so are more parameters than
values.

**Equations:** every one counts as much as the others, by how much it changes, so that one in
1e10 and one in 1e-10 can stand side by side. Where that ends at a place that is no solution it is
tried again with the numbers as they are, then from around the start. An answer
is checked: each equation must be 0 beside the numbers it is the difference of, there, not where it
started. Of 20 systems of the usual collection (Moré, Garbow and Hillstrom 1981), from their
start and from ten and a hundred times as far, it solves 55 of 60, MINPACK 47, and Julia 59: it
computes the slopes to the last digit from the program itself, which Nox can't.

**Zeros:** Chandrupatla's search (1997), which takes a third of the calls of Brent's or less where
the function is flat. When the two ends differ much in size, the middle is that of the exponents:
a zero between 1e-300 and 1e300 takes 21 calls.
A pole changes its sign too, and is an error. `find_zeros` finds those
between two ends, and those where the function only touches 0.

**What it can't know.** There may be a lower point elsewhere: all but `find_lowest` go
down from where they start, as those of the others do.

### Sparse matrices: one kind, and one way to solve

**One kind.** `Sparse(T)` holds its rows one after the other, the columns of each in order.
SciPy has seven kinds, each good at something else, and a warning for programs that do what the
one at hand is slow at; `*` is the matrix product of some and multiplies each item of others.
Here a matrix is made at once, from entries in any order (`from_entries`). Those for the same
place are added up: a spring or a resistor adds its four numbers and needn't know what else is
there. A new item needs a new matrix, and `item` says so with a `null`, so that no loop puts
them in one by one without its author seeing what that takes. The places of a sum or a product
don't depend on the numbers: a 0 that comes out is held, until `filter` leaves it out. Only
`to_matrix` makes room for all the zeros.

**One way to solve.** `m.solve(a, b)`, or `m.factor(a)` for several right sides. SciPy's
`spsolve` takes every matrix as one that isn't symmetric, and Cholesky's way is in packages that
have to be found first; MUMPS is told with a number what the matrix is. sci looks: a matrix that
is its own mirror image but for rounding is solved Cholesky's way, and when that fails halfway,
as any other. `is_definite` of the factors says which it was. Julia looks too, but one last
digit that differs costs it twice the time.

**The order decides everything.** Solving for one unknown ties its neighbours to each other, and
a bad order ties all to all. The 200,000 nodes of the circuit below take SciPy 20 seconds,
because it looks for an order that is good whichever rows are exchanged later (COLAMD), and sci
0.85. sci takes the unknown with the fewest neighbours next (Amestoy, Davis and Duff 1996). For
bodies in space that is up to three times the work of cutting them in halves again and again
(George 1973); for flat nets and circuits the cuts win little and take their time. So it counts
the work of the first, tries the second only if there is much to win, and keeps the better one.
CHOLMOD does that too, with METIS, a library of its own. The cuts of `cuts.nox` lead to 1 to 21
% more work than those of METIS on the bodies and grids below, and take half of its time or
less.

**Large items on the diagonal first.** A matrix that isn't symmetric needs its rows exchanged,
so that nothing is divided by next to nothing, and exchanges spoil the order. So each unknown
gets a row of its own before that, all together those with the largest product (Olschowka and
Neumaier 1996; Duff and Koster 2001), and rows and columns are scaled so that no item is larger
than those on the diagonal. After that nearly all exchanges stay within a small block, and an
unknown that finds no good row there waits for a later one. All this is left out when the
diagonal is good as it is. Groups of unknowns that depend on others but not the other way round
are solved for one after the other.

**Blocks, not items.** Unknowns with the same neighbours are solved for together, as a small
full matrix (Duff and Reid 1983), by the procedures that multiply full matrices. With a pool the
parts between the cuts are done side by side, and the large blocks at the end by all threads
together. The parts don't depend on how many threads there are, and so neither do the bits of
the answer (`test_large`).

**New numbers at the same places** are most of the work of a simulation: `factors.renew(a, m)`
keeps the order and the memory. When the new numbers make the old order a bad one, it looks for
another by itself.

**Every answer is checked.** It is put into the equations, and corrected as long as that helps.
Where the condition says that maybe no digit is right, one more system is solved to see how far
off the answer is, and only if really none is right it is `.singular`. The condition alone would
refuse systems whose unknowns are in very different units, and a look at the diagonal alone,
which is how the others know, misses the chain above, on whose diagonal everything is 1. 24,000
small random matrices, among them singular ones, empty rows and wild scales, end as the dense
solver says, both as they come and with the exchange of rows for all.

### The largest systems: step by step, when that is faster

**Nobody has to know.** The factors of a matrix fill up: for a cube of 100 x 100 x 100 points they
have more than a hundred times its items and don't fit into 15 GB, while steps towards the answer
take 4 seconds and 0.8 GB.
For a flat grid of as many points it is the other way round. SciPy has ten kinds of steps
and Julia's Krylov.jl thirty, and they leave it to their user to know that these exist, which one
may be used for the matrix at hand, what to put before it so that the steps are few, which package
has that, and when to stop. `m.solve(a, b)` looks at the matrix and does what is faster. For
several right sides that come one after the other there is `m.solver(a)`; `m.factor(a)` always
takes the matrix apart, for what only that can do.

**The guess.** It walks through the unknowns from one end to the other, neighbours first. How many
are on the way at once in the middle says how large the largest full block of the factors will
be, and with that how long they take; this costs a hundredth of the time that the steps take. The guess
is within a third of the truth on the grids, meshes and bodies tried. The steps have to look 1.5
times as fast, as nobody knows how many there will be.

**What makes the steps few.** Conjugate gradients (Hestenes and Stiefel 1952) for a matrix that is
symmetric and positive definite, GMRES (Saad and Schultz 1986) for others. By themselves they need
a step for each point between one end and the other, and thousands where what flows meets very
different ground. So each step first solves the system roughly: neighbours that depend on each
other much are joined into groups of ten or so, the groups again, until at most 500 are left,
which are solved for exactly; and on the way back each layer is swept through (smoothed aggregation:
Vaněk, Mandel and Brezina 1996). Then 15 to 30 steps do for a grid of any size. In detail:

- *What counts as much* is measured against the largest links of both rows, not against the
  diagonal: layers and lumps of other ground, and grids that are long one way, need nothing said.
- *How far a group's numbers are spread* is decided for each row, not for the whole matrix, so that
  one bad triangle in a mesh doesn't slow down all others.
- *Bodies that bend* have three unknowns for each point. pyamg and hypre have to be told; without
  that pyamg needs three times the steps. Here the matrix shows it: points have items for all their
  numbers or none, side by side or all x first, also when some of them are held.
- *Units* that differ from unknown to unknown are taken out first, by powers of 2.
- *Wind* carries more one way than the other. Where one of two neighbours would get less because
  the other has more, as much is mixed as it takes that it doesn't (Kuzmin and Turek 2002), in the
  layers only: the steps themselves work on the matrix as it is.
- *The layers are held as f32*, half the memory to go through. What rounding does to them costs at
  most a step.

**When to stop** is not a question either. SciPy's `cg` stops when what is left of the right side
is 1e-5 of it. Above ten rows of felt, in the table at the top, that is so with 0.000001 for an
answer of 1, and the flag says that all is well. sci goes on until
nothing is left but what rounding makes, and computes what is left from the matrix itself, not
from what the steps believe. That takes 1.5 times the steps of eight digits. The answer is as
right as that of the factors, whichever way was taken: a program doesn't change what it says
because a grid became larger.

**When it doesn't work** the matrix is taken apart after all: when after a few dozen steps it looks
as if they won't get there in the time that the factors take. The user sees nothing of it but the
time. It is a system with a strong wind in circles, as a rule.

**No answer stays an error.** A body that is free to turn around its hinge has answers for a load
that doesn't turn it, any number of them, and the steps find one without a sign that anything is
amiss. SciPy with pyamg gives one. So where the matrix doesn't show that it can't be singular, a second right
side with something of everything is solved to a few digits first, and if its answer grows without
bounds, the factors decide. For bodies this is a quarter of the time. 26,000 random systems, among
them bodies held at a point, on a line or at a few corners, jumps of 10,000 and winds of all kinds
end as the factors say, or are left to them.

**The same bits** come out with any number of threads: sums are added up in pieces of 4096 numbers,
and the sweeps go through blocks that depend on the matrix alone.

**A matrix that is nowhere written down.** `solve_by_steps(a, b, multiply)` needs only a procedure
that says what the matrix makes of a vector. Whether it is symmetric it finds out from two vectors.
Nothing makes the steps few there but the diagonal, if it is known, so that they may be thousands;
`tolerance` stops them earlier, and `.no_convergence` says when the answer wasn't found.

## Speed

The machine is a cloud server (Xeon at 2.1 GHz with AVX-512, 4 processors), the
times are milliseconds, the best of several runs, for matrices of 1000 by 1000
f64 unless it says otherwise. NumPy 2.5 and Julia 1.13 call OpenBLAS. Fortran is
what the language itself has, compiled with `gfortran -O3 -march=native`.

One thread:

| | sci | NumPy | Julia | Fortran |
|---|---|---|---|---|
| a + 2b - c | 1.18 | 1.83 | 1.16 | 1.16 |
| a + b | 0.86 | 0.87 | 0.87 | 0.86 |
| a + b, b transposed | 1.28 | 1.72 | 1.14 | 1.19 |
| sum | 0.32 | 0.28 | 0.19 | 0.69 |
| sum of each column | 0.32 | 0.24 | 0.19 | 0.77 |
| sum of each row | 0.34 | 0.27 | 0.20 | 0.64 |
| largest | 0.19 | 0.19 | 0.34 | 1.40 |
| dot | 0.47 | 0.42 | 0.38 | 0.69 |
| norm | 0.36 | 0.25 | 0.42 | 1.41 |
| matrix by vector | 0.36 | 0.19 | 0.17 | 0.23 |
| matrix by matrix, 100 by 100 | 0.041 | 0.026 | 0.025 | 0.082 |
| matrix by matrix | 31.4 | 29.2 | 28.3 | 58.5 |
| matrix by matrix, f32 | 15.0 | 13.9 | 13.3 | 38.3 |
| solve one system | 23.1 | 20.0 | 23.6 | |
| inverse | 72 | 84 | 59 | |
| Cholesky | 15.7 | 14.4 | 12.7 | |
| QR | 39.0 | 39.4 | 35.9 | |
| least squares, 1000 by 100 | 2.1 | 3.7 | 2.2 | |
| eigenvalues and vectors, symmetric | 183 | 181 | 231 | |
| eigenvalues alone, symmetric | 99 | 93 | 88 | |
| eigenvalues and vectors, any matrix | 735 | 765 | 770 | |
| eigenvalues alone, any matrix | 437 | 529 | 538 | |
| singular values and vectors | 439 | 479 | 467 | |
| singular values alone | 291 | 285 | 287 | |
| singular values and vectors, 1000 by 100 | 5.2 | 5.7 | 5.4 | |

Fourier transforms and convolution, one thread. (Julia uses FFTW 3.3.11 and DSP.jl.
Fortran programs use FFTW too. Each call makes its own plan, in Julia and in sci.)

| | sci | NumPy | SciPy | Julia |
|---|---|---|---|---|
| 1000 complex numbers | 0.0086 | 0.0115 | 0.0090 | 0.0168 |
| 1000 real numbers | 0.0049 | 0.0084 | 0.0079 | 0.0283 |
| 1024 complex numbers | 0.0062 | 0.0110 | 0.0092 | 0.0088 |
| 1024 real numbers | 0.0052 | 0.0073 | 0.0074 | 0.0317 |
| 1009 complex numbers (a prime) | 0.043 | 0.064 | 0.039 | 0.088 |
| 1009 real numbers | 0.044 | 0.064 | 0.041 | 0.158 |
| 1048576 complex numbers | 14.5 | 28.2 | 30.5 | 31.0 |
| 1048576 real numbers | 6.9 | 14.9 | 13.4 | 8.3 |
| 1000 by 1000, complex | 13.3 | 20.3 | 13.8 | 23.1 |
| 1000 by 1000, real | 6.8 | 8.0 | 5.8 | 9.8 |
| the way back from that | 7.1 | 7.1 | 7.4 | 10.4 |
| 100000 numbers convolved with 31 | 0.20 | 1.43 | 1.18 | 0.65 |
| 100000 numbers convolved with 1000 | 1.14 | 7.91 | 1.65 | 1.17 |

Statistics of a million numbers, or of a matrix of 1000 by 1000, one thread. (Julia uses
StatsBase.jl for the histogram. Fortran has loops written by the definitions.)

| | sci | NumPy | Julia | Fortran |
|---|---|---|---|---|
| variance | 0.52 | 1.55 | 0.56 | 1.41 |
| variance of each column | 0.88 | 1.80 | 0.52 | 1.15 |
| variance of each row | 0.51 | 1.88 | 0.55 | 1.37 |
| median | 2.5 | 11.2 | 5.1 | |
| three quantiles | 7.3 | 20.3 | 114 | |
| median of each column | 5.3 | 16.7 | 7.7 | |
| median of each row | 4.9 | 14.2 | 6.8 | |
| correlation of two | 1.57 | 5.6 | 1.09 | 3.6 |
| covariance of 1000 columns | 18.6 | 17.7 | 19.1 | 285 |
| correlation of 1000 columns | 19.5 | 20.9 | 20.1 | |
| histogram of 100 bins | 5.8 | 7.8 | 14.6 | |
| running sum | 1.54 | 3.18 | 0.67 | 0.69 |
| running sum of each column | 2.28 | 0.55 | 0.70 | |
| sorted | 32 | 7.5 | 33 | |
| the order to sort by, stable | 53 | 11.3 | 78 | |

Four threads:

| | sci | NumPy | Julia |
|---|---|---|---|
| matrix by matrix | 8.7 | 7.4 | 7.3 |
| matrix by matrix, f32 | 4.6 | 3.6 | 3.6 |
| solve one system | 18.2 | 9.1 | 11.1 |
| inverse | 38 | 28 | 24 |
| Cholesky | 10.7 | 7.9 | 4.8 |
| QR | 27 | 27 | 16 |
| least squares, 1000 by 100 | 2.1 | 6.4 | 4.6 |
| eigenvalues and vectors, symmetric | 122 | 87 | 162 |
| eigenvalues alone, symmetric | 79 | 50 | 44 |
| eigenvalues and vectors, any matrix | 486 | 605 | 596 |
| eigenvalues alone, any matrix | 314 | 441 | 447 |
| singular values and vectors | 298 | 300 | 270 |
| singular values alone | 222 | 191 | 185 |
| singular values and vectors, 1000 by 100 | 5.1 | 12.7 | 11.3 |
| correlation of 1000 columns | 10.4 | 12.5 | 10.0 |
| Fourier transform, 1048576 complex numbers | 4.7 | | 10.2 |
| Fourier transform, 1000 by 1000, complex | 3.8 | | 16.9 |

sci's times to solve, for the inverse and for Cholesky include the condition,
which the others don't compute.

`bench/speed.nox`, `speed.py`, `speed.jl` and `speed.f90` make these tables.

Differential equations, milliseconds until 4 digits are right / until 8 are, and how often
the rates were asked for. Of SciPy's and of Julia's methods it is the fastest one of each
column:

| | sci | SciPy | Julia | Fortran |
|---|---|---|---|---|
| a satellite of earth and moon, 4 numbers | 0.037 / 0.098 | 4.4 / 9.5 | 0.110 / 0.229 | 0.035 / 0.098 |
| | 905 / 2355 | 1059 / 2319 | 1003 / 2095 | 952 / 2785 |
| seven stars, 28 numbers | 0.35 / 0.79 | 13.4 / 34.7 | 0.22 / 0.53 | 0.34 / 0.90 |
| | 1490 / 3146 | 1485 / 3665 | 1222 / 2994 | 1491 / 3934 |
| a chemical clock, 3 numbers, stiff | 0.66 / 0.96 | 17.3 / 85.9 | 0.51 / 1.52 | 0.45 / 1.11 |
| | 7150 / 10238 | 4699 / 22601 | 4450 / 10020 | 4770 / 12430 |
| a tube, 1000 numbers, stiff | 14.1 / 25.1 | 12.8 / 90.5 | 9.7 / 36.7 | 7.8 / 18.9 |
| | 1083 / 1425 | 277 / 1851 | 588 / 1102 | 409 / 970 |

SciPy, Julia and Fortran were told which method to take, and which numbers of the tube depend on
which. sci found out both. (SciPy doesn't count the rates that the slopes take.) `bench/equations.nox`, `equations.py`, `equations.jl` and
`equations.f90` make this table.

Lowest points, curves and equations: how many were right, how often the function was asked, and
milliseconds for all. An answer that brings slopes counts once, as those of Julia's do, which
computes them from the program. SciPy and Julia with the method that found the most:

| | sci | SciPy | Julia | Fortran |
|---|---|---|---|---|
| 27 curves of NIST from two starts | 54 of 54 | 43 | 49 | 29 |
| | 6655, 14.6 ms | 14584, 589 ms | 12906, 49.7 ms | 8059, 8.7 ms |
| 22 sums of squares | 21 of 22 | 20 | 21 | |
| | 3368, 1.9 ms | 4408, 91 ms | 1730, 3.9 ms | |
| the same as heights alone | 21 of 22 | 17 | 18 | |
| | 12325, 3.8 ms | 17520, 494 ms | 30015, 7.3 ms | |
| 20 systems of equations from three starts | 55 of 60 | 47 | 59 | |
| | 43048, 24.8 ms | 5068, 118 ms | 6241, 17.9 ms | |
| 1000 numbers with slopes | 163, 3.8 ms | 178, 13.9 ms | 233, 3.2 ms | 246, 14.7 ms |
| 100 equations | 122, 0.85 ms | 108, 1.6 ms | 1053, 1.9 ms | 106, 0.55 ms |
| 6 zeros | 147, 0.004 ms | 244, 7.9 ms | 134, 0.005 ms | |

(The calls for systems include those where there was no way: sci begins seven times before it says
so.) Fortran is MINPACK and L-BFGS-B, which SciPy calls too.
`bench/minima.nox`, `minima.py`, `minima.jl` and `minima.f90` make this table.

Sparse systems, one thread, milliseconds: the factors / the factors again with new numbers at the
same places / one solution. SciPy has no way to do the second:

| | sci | SciPy | Julia | Fortran, MUMPS |
|---|---|---|---|---|
| a grid of 1000 x 1000 points | 1631 / 1069 / 148 | 13284 / 285 | 2037 / 1373 / 162 | 4896 / 1733 / 231 |
| of 50 x 50 x 50 | 2763 / 1936 / 64 | 138654 / 346 | 3736 / 3579 / 90 | 3973 / 2862 / 122 |
| an elastic cube, 56,862 unknowns | 2276 / 1922 / 66 | 42964 / 194 | 4708 / 4306 / 87 | 2708 / 2423 / 74 |
| a grid of 700 x 700 with a wind, not symmetric | 1798 / 1513 / 83 | 6397 / 129 | 4488 / 3521 / 92 | 3084 / 1522 / 116 |
| of 45 x 45 x 45 with a wind | 2468 / 1827 / 43 | 118245 / 234 | 6057 / 5654 / 149 | 2975 / 2279 / 71 |
| a circuit of 200,000 nodes | 851 / 411 / 121 | 20176 / 140 | 2864 / 1921 / 77 | 1883 / 390 / 52 |
| a plant of 90,000 unknowns, zeros on the diagonal | 262 / 94 / 10 | 320 / 14 | 416 / 264 / 7 | 787 / 119 / 20 |

sci's times have the condition and the check of each answer in them; Julia's circuit is off by
1e-4, sci's and MUMPS' by less than 1e-6. MUMPS and Julia were told which ones are symmetric. MUMPS
calls OpenBLAS here, Julia its own.

Four threads:

| | sci | Julia | Fortran, MUMPS |
|---|---|---|---|
| a grid of 1000 x 1000 points | 1130 / 607 | 2034 / 1391 | 4646 / 1356 |
| of 50 x 50 x 50 | 1339 / 776 | 3819 / 3573 | 2592 / 1456 |
| an elastic cube | 1107 / 829 | 4831 / 4560 | 1548 / 1256 |
| a grid of 700 x 700 with a wind | 961 / 679 | 4629 / 3598 | 2623 / 1053 |
| of 45 x 45 x 45 with a wind | 1173 / 736 | 6180 / 5748 | 2061 / 1270 |
| a circuit | 644 / 226 | 2903 / 1971 | 1911 / 399 |
| a plant | 220 / 56 | 408 / 266 | 796 / 114 |

Products, one thread: with a vector / with itself. MUMPS has none, Fortran's column is a loop:

| | sci | SciPy | Julia | Fortran |
|---|---|---|---|---|
| a grid of 1000 x 1000 points | 8.9 / 184 | 8.02 / 182 | 5.1 / 131 | 4.3 |
| of 50 x 50 x 50 | 0.55 / 33 | 0.58 / 33 | 0.75 / 28 | 0.56 |
| an elastic cube | 2.25 / 381 | 2.88 / 822 | 2.97 / 542 | 2.91 |
| a grid of 700 x 700 with a wind | 1.60 / 77 | 1.73 / 86 | 2.09 / 57 | 2.10 |
| of 45 x 45 x 45 with a wind | 0.39 / 23 | 0.43 / 24 | 0.53 / 21 | 0.40 |
| a circuit | 2.21 / 154 | 2.23 / 289 | 2.74 / 301 | 2.29 |
| a plant | 1.10 / 37 | 1.07 / 100 | 1.32 / 64 | 1.12 |

`bench/sparse.nox`, `sparse.py`, `sparse.jl` and `sparse.f90` make these tables.

The largest systems, from the matrix to one answer, in milliseconds. sci was only told `m.solve(a, b)`.
The others were given the steps for each kind of matrix, and what makes them few: SciPy the layers
of pyamg, Julia those of AlgebraicMultigrid.jl, Fortran those of hypre (BoomerAMG), which all were
told that the cube has three unknowns for each point. Where Julia's layers didn't help, with wind,
it is without them. They stop at 1e-13 of the right side, sci at what rounding leaves:

| | sci | four threads | SciPy, pyamg | Julia | Fortran, hypre |
|---|---|---|---|---|---|
| heat in 100 x 100 x 100 points | 3693 | 1943 | 8362 | 4773 | 6598 |
| in ground of layers and lumps, 60 x 60 x 60 | 690 | 383 | 4592 | 2102 | 1310 |
| an elastic cube, 201,720 unknowns | 5646 | 2497 | 11859 | 13358 | 8010 |
| wind through 60 x 60 x 60 points | 1309 | 662 | 5386 | 4934 | 3996 |
| a flat grid of 1000 x 1000 | 2058 | 1161 | 4993 | 3049 | 2505 |

All answers are right to nine digits or more. hypre, SciPy and Julia are on one thread.
`bench/steps.nox`, `steps.py`, `steps.jl` and `steps.f90` make this table.

What is slower than it should be:

- **Solving with threads** gains little below 2000 equations: the columns that
  are being worked on are done by one thread.
- **Symmetric eigenvalues with threads**: half of the way to three diagonals goes
  over the whole matrix once for each column, and waits for the memory.
- **A matrix by a vector, sums and dots** take up to twice as long as the best:
  they do the same operations in the same order on every processor.
- **Sorting** compares two numbers at a time. NumPy sorts with AVX-512, eight at a
  time, which belongs in Nox's `std.sort`, for everybody.
- **Running sums** cost up to four times a plain one: that is the price of their
  digits.
- **A large sparse matrix by a vector** takes twice as long once it is larger than the
  processor's cache: Nox's heap lets all large blocks begin at the same place of a page, so that
  they get in each other's way. 64 bytes between them would do (measured: 3.2 ms for 8.9).
- **The circuit's solution** is corrected once, which MUMPS doesn't do by itself.
- **Small products** (24 to 100 rows) take up to 1.6 times as long.
- **Stiff equations to a few digits** take up to twice as long as with RADAU, which goes
  down to an order of 5 for them.
- **On Arm** the 16 byte registers are used without FMA, which its processors
  have.

## What isn't there

- of a matrix that isn't symmetric: its Schur form, how much each eigenvalue hangs on the
  digits of the matrix, eigenvalues between two matrices
- distributions and tests, ranks, weights for each number, histograms of two
  variables, statistics that leave out NaNs
- matrices of complex numbers beyond the Fourier transform: products, solving
- cosine and sine transforms, windows, spectrograms, filters
- convolution that mirrors or repeats the signal beyond its ends: it counts as 0
- only some of the eigenvalues, or of the singular values
- of sparse matrices: eigenvalues, least squares, complex numbers, and Matrix Market's files
- steps for the largest systems that are symmetric but not positive definite (flows that can't be
  pressed together, waves) or that a strong wind blows in circles through: they are taken apart,
  or, when the matrix is only a procedure, may end as `.no_convergence`
- symmetric sparse matrices that aren't positive definite (flows, conditions between the
  unknowns) are solved as any other, which is twice the work or more of a way of their own
- differential equations with conditions that hold all the time (a pendulum in x and y), with
  delays, with noise, or that keep an energy for millions of turns; stiff ones of tens of
  thousands of numbers that all depend on many others
- a pulse of the rates that is far shorter than a step while nothing else happens isn't seen,
  here as elsewhere: `.jumps` or `.longest` tell of it
- the lowest of all points where there are many, whole numbers, conditions between the numbers
  (only a least and a most for each), curves that ignore what is far off
- the slopes of a program from the program itself
- systems of more than a few hundred equations of which each has only a few unknowns
- graphics cards: a package of its own later, on top of `gpu`
- `.npz`, several arrays in one file
