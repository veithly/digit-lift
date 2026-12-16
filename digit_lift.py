"""Lift a nonsingular modular root of an integer polynomial system."""
from math import isqrt


def _integers(values, size=None):
    out = tuple(values)
    if (not out or (size is not None and len(out) != size)
            or any(type(v) is not int for v in out)):
        raise ValueError("expected a fixed nonempty vector of integers")
    return out


def _solve(matrix, rhs, prime):
    """A full-row-rank rectangular solve; free variables are zero."""
    rows = [list(a) + [b] for a, b in zip(matrix, rhs)]
    width = len(matrix[0])
    pivots = []
    for j in range(width):
        k = len(pivots)
        if k == len(rows):
            break
        i = next((i for i in range(k, len(rows)) if rows[i][j] % prime), None)
        if i is None:
            continue
        rows[k], rows[i] = rows[i], rows[k]
        inverse = pow(rows[k][j], -1, prime)
        rows[k] = [v * inverse % prime for v in rows[k]]
        for i, row in enumerate(rows):
            if i != k and row[j] % prime:
                c = row[j]
                rows[i] = [(a - c * b) % prime for a, b in zip(row, rows[k])]
        pivots.append(j)
    if len(pivots) != len(rows):
        raise ValueError("modular derivative lacks full row rank")
    out = [0] * width
    for j, row in zip(pivots, rows):
        out[j] = row[-1]
    return out


def lift(system, seed, prime, digits):
    """Return a tuple solving system(x) == 0 mod prime**digits.

    The callable must be a deterministic integer-polynomial vector. Derivative
    columns are recovered by exact differences; no symbolic data is required.
    At one digit the normalized seed is returned without a derivative test.
    """
    if type(prime) is not int or prime < 2 or any(
            prime % d == 0 for d in range(2, isqrt(prime) + 1)):
        raise ValueError("expected a prime base")
    if type(digits) is not int or digits < 1:
        raise ValueError("expected a positive digit count")
    x = tuple(v % prime for v in _integers(seed))
    values = _integers(system(x))
    if any(v % prime for v in values):
        raise ValueError("seed is not a root modulo the base")
    if digits == 1:
        return x
    columns = []
    for j in range(len(x)):
        bumped = x[:j] + (x[j] + prime,) + x[j + 1:]
        delta = [a - b for a, b in zip(
            _integers(system(bumped), len(values)), values)]
        if any(v % prime for v in delta):
            raise ValueError("inconsistent modular differences")
        columns.append(tuple(v // prime % prime for v in delta))
    matrix = list(zip(*columns))
    mod = prime
    for _ in range(1, digits):
        rhs = [(-v // mod) % prime for v in values]
        step = _solve(matrix, rhs, prime)
        x = tuple(v + mod * d for v, d in zip(x, step))
        mod *= prime
        values = _integers(system(x), len(values))
        if any(v % mod for v in values):
            raise ValueError("system did not satisfy the polynomial lifting rule")
    return x
