# Why sci is the way it is

sci is for programs that compute with arrays of numbers: a system of equations
solved, a curve fitted, a table summed. This page says which choices were made,
which mistakes of other libraries they avoid, and which test or timing shows it.

It was compared with NumPy 2.5 and SciPy (Python), Julia 1.13, Fortran
(gfortran 13), and to a lesser degree MATLAB, Rust's ndarray and faer.

## The same mistakes in four languages

`bench/traps.nox`, `traps.py`, `traps.jl` and `traps.f90` make the same
mistakes. This is what came out:

| | sci | NumPy | Julia | Fortran |
|---|---|---|---|---|
| solve with a singular matrix (0.1 to 0.9) | error | -4.5e15 | -4.5e15 | nothing to solve with |
| solve with a Hilbert matrix of 15, right answer all 1 | error | -922 to 702 | -1739 to 1321 | |
| a column plus a row | error | 3 by 3 | 3 by 3 with `.+` | |
| 8 numbers plus 5 | error | error | error | reads past the end |
| 0.1 added ten million times (f32), by row | 1000000.0 | 1000000.0 | 1088000 | 1087937 |
| the same, by column | 1000000.0 | 1087900 | 1000000 | 1000000 |
| 100 bytes of 100 added up | 10000 | 10000 | 10000 | 16 |
| a product written over a part of its own operand | error | right | **wrong** | not checked |
| a part of an array copied onto itself, one further | error | right | right | not checked |

NumPy does the last two right with a copy it doesn't mention. sci says that the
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
(`test_factorizations_with_threads`).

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

sci's times to solve, for the inverse and for Cholesky include the condition,
which the others don't compute.

`bench/speed.nox`, `speed.py`, `speed.jl` and `speed.f90` make these tables.

What is slower than it should be:

- **Solving with threads** gains little below 2000 equations: the columns that
  are being worked on are done by one thread.
- **A matrix by a vector, sums and dots** take up to twice as long as the best:
  they do the same operations in the same order on every processor.
- **Small products** (24 to 100 rows) take up to 1.6 times as long.
- **On Arm** the 16 byte registers are used without FMA, which its processors
  have.

## What isn't there

- eigenvalues, singular values, Fourier transforms and statistics: next
- complex numbers
- sparse and banded matrices, and systems solved step by step
- graphics cards: a package of its own later, on top of `gpu`
- `.npz`, several arrays in one file
