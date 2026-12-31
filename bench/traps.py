# The mistakes of traps.nox, with NumPy: python3 bench/traps.py
import numpy as np

def say(what, f):
    try:
        print(f"{what:<34}{f()}")
    except Exception as e:
        print(f"{what:<34}{type(e).__name__}: {e}")

np.set_printoptions(linewidth=200, precision=4)
singular = np.array([[0.1, 0.2, 0.3], [0.4, 0.5, 0.6], [0.7, 0.8, 0.9]])
say("solve, singular", lambda: np.linalg.solve(singular, [1.0, 2.0, 4.0]))
hilbert = np.array([[1 / (i + j + 1) for j in range(15)] for i in range(15)])
say("solve, Hilbert 15 (all 1)", lambda: np.linalg.solve(hilbert, hilbert @ np.ones(15)))
slanted = np.array([[1.0, 2.0], [3.0, 4.0]])
say("symmetric eigenvalues, it isn't", lambda: np.linalg.eigvalsh(slanted))
say("eigenvalues of (1 2, 3 4)", lambda: np.linalg.eigvals(slanted))
say("eigenvalues of (0 -1, 1 0)", lambda: np.linalg.eigvals(np.array([[0.0, -1.0], [1.0, 0.0]])))
slanted[0, 1] = np.nan
say("the same with a NaN above", lambda: np.linalg.eigvalsh(slanted))
say("column + row", lambda: (np.ones((3, 1)) + np.ones((1, 3))).shape)
say("sum of 1e7 f32 of 0.1, each row", lambda: np.full((2, 10_000_000), 0.1, np.float32).sum(axis=1))
say("the same, each column", lambda: np.full((10_000_000, 2), 0.1, np.float32).sum(axis=0))
say("sum of 100 i8 of 100", lambda: np.full(100, 100, np.int8).sum())
x = np.array([1.0, 2, 3, 4, 5])
x[1:5] = x[0:4]
say("x[1..5] = x[0..4]", lambda: x)
m = np.array([[(i * 7 + j * 13) % 11 for j in range(300)] for i in range(300)], float)
right = m[50:250, 50:250] @ m[50:250, 50:250]
np.matmul(m[50:250, 50:250], m[50:250, 50:250], out=m[:200, :200])
say("product over its own operand", lambda: "right" if np.array_equal(m[:200, :200], right) else "wrong")
x = np.array([1.0, 2, 3, 4, 5])
say("irfft of rfft of 5 numbers", lambda: np.fft.irfft(np.fft.rfft(x)))
say("5 numbers by 8 weights, inside", lambda: np.convolve(x, np.ones(8), "valid"))
say("the same, as many as before", lambda: f"{len(np.convolve(x, np.ones(8), 'same'))} numbers")
few = np.array([4, 7, 13, 16]) + 1e9
say("variance of 4, 7, 13, 16 + 1e9", lambda: few.var())
say("running sum of 1e7 f32 of 0.1", lambda: np.full(10_000_000, 0.1, np.float32).cumsum()[-1])
steps = [0.1, 0.2, 0.3, 0.3, 0.6, 0.7, 1.0]
say(".1 .2 .3 .3 .6 .7 1, by tenths", lambda: np.histogram(steps, 10, (0, 1))[0])
say("1, 2, NaN, 9 between 0 and 4", lambda: np.histogram([1, 2, np.nan, 9], 4, (0, 4))[0])
waves = np.sin(np.arange(1000.0))
say("correlation with 0.1 everywhere", lambda: np.corrcoef(np.full(1000, 0.1), waves)[0, 1])
say("covariance of 1000 days, 3 sensors", lambda: np.cov(np.outer(waves, [0, 1, 2])).shape)
# (with SciPy)
from scipy.integrate import solve_ivp

def ode(f, start, end, **options):
    s = solve_ivp(f, (0, end), start, **options)
    return f"{s.y[0, -1]:.6g}" + ("" if s.success else f", success is False: {s.message}")

say("spring after 100 turns, 1", lambda: ode(lambda t, y: [y[1], -y[0]], [1, 0], 200 * np.pi))
say("1e-9 dying away, 6.738e-12", lambda: ode(lambda t, y: -y, [1e-9], 5))
say("y' = y² until 2, ends at 1", lambda: ode(lambda t, y: y**2, [1], 2))
say("relay by a stiff method, 0", lambda: ode(lambda t, y: [y[1], -1 if y[0] > 0 else 1], [0, 1], 40, method="Radau", rtol=1e-6, atol=1e-6))
