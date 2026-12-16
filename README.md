# Digit lift

Lift an integer-polynomial system from a root modulo a small prime to a root
modulo a power of that prime. Pure Python 3.10+, no third-party dependencies.

```python
>>> from digit_lift import lift
>>> f = lambda x: (x[0]**2 - 2, x[0] + x[1] - 1)
>>> root = lift(f, (3, -2), prime=7, digits=20)
>>> tuple(v % 7 for v in root)
(3, 5)
>>> tuple(v % (7**20) for v in f(root))
(0, 0)

```

The callable accepts a tuple and returns a fixed nonempty sequence of signed
integers. Supply a polynomial map with integer coefficients, not a function
involving rounding, division or branching. The implementation computes Jacobian
columns once by exact finite differences at step size equal to the prime.
For integer polynomials the higher-order terms vanish after division and
reduction modulo the base. Each step uses finite-field elimination and checks
the resulting residual. Coordinates lie in the canonical nonnegative range.
For more variables than equations, free **correction digits** are set to zero.
A rank-deficient Jacobian raises ValueError when a correction is needed, even
if a different algorithm could lift the seed. One digit only checks the seed.
Primality is validated by trial division; choose small primes.

Run `python -m unittest -q` and `python -m doctest README.md` locally.
