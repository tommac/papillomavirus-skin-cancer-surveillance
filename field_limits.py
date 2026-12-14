"""Hypothetical field allocations only. Do not infer animal identities."""

from fractions import Fraction as Q
from functools import lru_cache


@lru_cache(None)
def profiles(n, m, lo, hi):
    """Every sorted length-m vector of positive group sizes with the given sum."""
    if m == 0:
        return ((),) if n == 0 else ()
    if lo * m > n or hi * m < n:
        return ()
    return tuple(
        (a,) + s
        for a in range(max(lo, n - (m - 1) * hi), min(hi, n // m) + 1)
        for s in profiles(n - a, m - 1, a, hi)
    )


def avg(sorted_values, sizes):
    """Input values are integer millionths of a percentage point."""
    i = 0
    val = Q(0)
    for a in sizes:
        val += Q(sum(sorted_values[i : i + a]), a)
        i += a
    assert i == len(sorted_values)
    return val / (len(sizes) * 10**6)


def bounds(data, prof):
    """Rearrangement bounds, exact (rational) conditional on input precision."""
    z = sorted(data)
    lo = min((avg(z, s), s) for s in prof)
    hi = max((avg(z[::-1], s), s) for s in prof)
    return lo, hi


def sensitivity(data):
    out = []
    for cap in (11, 12):
        values = []
        for key in ("C_pct", "U_pct"):
            v = [round(t * 10**6) for t in data[key]]
            options = profiles(len(v), 6, 1, cap)
            lower, upper = bounds(v, options)
            values.append((lower[0], upper[0]))
        (a, b), (c, d) = values
        out.append([cap, a - d, b - c])
    return out
