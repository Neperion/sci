# Contributing

Bugs and wishes go in issues. A bug report needs the matrix, or the program that
makes it, and what the right answer is.

To work on sci, build [Nox](https://github.com/Neperion/nox) and put it on the
`PATH`:

```
for t in tests/*_test.nox; do nox test -O safe $t; done
nox fmt --check .
```

- What reads bytes has a fuzz test, and what takes memory is in
  `tests/memory_test.nox`, which lets it run out at every step.
- A faster way for some processors gives the same bits as the common one, or is
  only taken without `.same_everywhere`. Both are tested against a plain loop.
- A claim about speed comes with a line in `bench/speed.nox`, and the same line
  for NumPy, Julia and Fortran.
- A choice that another library made in another way is explained in
  `docs/design.md`.
