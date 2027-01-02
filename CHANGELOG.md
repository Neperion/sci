# Changelog

## Not released yet

- Arrays of 1 to 16 dimensions: views, steps, arithmetic, sums along any axis,
  printing.
- Products of matrices, LU, Cholesky, QR, least squares, inverse, determinant,
  with the condition of each, for f64 and f32.
- Eigenvalues and eigenvectors of any square matrix, as complex numbers.
- Eigenvalues and eigenvectors of symmetric matrices, singular values and their
  vectors, and with them the rank and the best answer to any system.
- Fourier transforms of complex and of real numbers, of any length and along any axis,
  their frequencies, and `sci.Fourier` for one block after the other.
- Convolution and correlation in any number of dimensions.
- Variance, standard deviation, median and quantiles, of all numbers or along an axis.
- Covariance and correlation of two rows of numbers and of all columns of a matrix.
- Histograms, sorted numbers and the order that sorts them, running sums, differences.
- The real and the imaginary parts of an array of complex numbers
  (`std.math.Complex`), without a copy, and such arrays as text.
- Differential equations: `solve_ode` for the numbers at given times, `ode_error` for how
  far off they are, and `Ode` to go on step by step, to the time at which something happens
  (`until`), or with other numbers from there on. Stiff ones and those whose rates jump
  need nothing said.
- `fit` for a curve through measurements, with the errors of its parameters; `minimize`,
  `minimize_with_slopes` and `minimize_squares` for the lowest point of a function of many
  numbers, within limits if there are any; `solve_equations` for systems of equations; and
  of functions of one number `find_zero`, `find_zeros` and `find_lowest`.
- Sparse matrices: `Sparse`, made from entries in any order or from diagonals; products with
  vectors, matrices and each other; `solve`, `factor` and `renew` for systems with up to millions of
  unknowns, symmetric or not.
- The largest systems are solved step by step where that is faster, which `Sparse.solve` finds out
  by itself: heat, flows and bodies in space of a million unknowns in a few seconds. `solver` gets
  ready for many right sides, and `solve_by_steps` needs no matrix, only a procedure that says
  what it makes of a vector.
- NumPy's `.npy` files, read and written.
- `cholesky` says `.not_symmetric` when the two halves of the matrix differ.
- QR of f32 matrices whose columns are almost the same: columns that rounding
  leaves next to nothing of came out at no right angle to the others.
- A result and an operand of items of two sizes that lie next to each other in memory no
  longer count as overlapping, and a real overlap is always seen.
- Several threads are worth two to three times as much as before for solving, Cholesky, QR, and
  the eigenvalues and singular values of a matrix. On one thread, sums, products of a matrix and
  a vector, products of small matrices, `inverse` and Cholesky take about two thirds of the
  time.
- `.same_everywhere` has other last digits than before for `solve`, `cholesky` and
  `least_squares`: still the same on every processor.
- With threads, a product or a solution asks the allocator for memory from one thread at a time,
  so that an arena or a test's allocator will do.
