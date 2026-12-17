"""Exact reciprocal-series prefixes and one-sided geometric growth certificates.

>>> renewal_prefix([4, -1, 2], 4)
(1, 4, 15, 58, 225)
>>> budget_holds(10, 3, 2, 6)
True
>>> prefix_obstruction([10, -6, -13], 3, 2, 6)
(3, -13, -12)
"""


def _require_int(x, name):
    if type(x) is not int:
        raise TypeError(f"{name} must be an integer")


def renewal_prefix(coefficients, degree):
    """Return coefficients through degree of 1/(1-sum(c_j*x^j)), j >= 1.

    A finite supplied kernel is taken to be zero beyond its last coefficient.
    The output uses arbitrary-precision signed integers and starts with 1.
    """
    _require_int(degree, "degree")
    if degree < 0:
        raise ValueError("degree must be nonnegative")
    kernel = tuple(coefficients)
    for cj in kernel:
        _require_int(cj, "kernel coefficient")
    nonzero = tuple((j, cj) for j, cj in enumerate(kernel, 1) if cj != 0)
    a = [1]
    for m in range(1, degree + 1):
        total = 0
        for j, cj in nonzero:
            if j > m:
                break
            total += cj * a[m - j]
        a.append(total)
    return tuple(a)


def _validate_budget(growth, base, bound):
    _require_int(growth, "growth")
    _require_int(base, "base")
    _require_int(bound, "bound")
    if base < 0 or growth <= base or bound < 0:
        raise ValueError("require growth > base >= 0 and bound >= 0")


def budget_holds(first, growth, base, bound):
    """Check the scalar budget for guaranteeing a[m+1] >= growth*a[m].

    The separate tail premise is c_j >= -bound*base**(j-2) for every j >= 2.
    This function does not check an infinite tail.
    """
    _require_int(first, "first coefficient")
    _validate_budget(growth, base, bound)
    return bound <= (growth - base) * (first - growth) and growth <= first


def prefix_obstruction(coefficients, growth, base, bound):
    """Return (index, coefficient, required_floor) for the first violated premise.

    At index 1 the required floor is growth + ceil(bound/(growth-base)).
    For later indices it is -bound*base**(j-2). A result of `None` is conclusive for a
    zero-padded finite kernel, or certifies only the inspected prefix otherwise.
    The coefficient list can be any finite iterable, but it cannot be empty.
    """
    _validate_budget(growth, base, bound)
    it = iter(coefficients)
    try:
        first = next(it)
    except StopIteration:
        raise ValueError("at least the first coefficient is required") from None
    _require_int(first, "first coefficient")
    delta = growth - base
    required = growth + (bound + delta - 1) // delta
    if first < required:
        return (1, first, required)
    floor = -bound
    for j, cj in enumerate(it, 2):
        _require_int(cj, "kernel coefficient")
        if cj < floor:
            return (j, cj, floor)
        floor *= base
    return None
