"""Finite checks for the class-size distribution. Python 3.9+, no dependencies.

The sign recursion computes subtraction classes directly. The first-passage
formula uses no binary trees. verify.check() is a separate enumeration by
rewrites that checks the equivalence criterion.
"""
from collections import Counter
from functools import lru_cache
from itertools import accumulate
from math import comb
from verify import bounded, catalan, degrees, pairs, trees


@lru_cache(None)
def first(h, length, k):
    """First passage to h with steps 1-r, r in {0,...,k-1}."""
    if length < h:
        return 0
    count, remainder = divmod(h * bounded(length, length-h, k), length)
    assert remainder == 0
    return count


def barrier(a):
    """Number of nondecreasing positive sequences bounded by a."""
    if not a:
        return 1
    row = [1] * a[0]
    for cap in a[1:]:
        row = list(accumulate(row + [0]*(cap - len(row))))
    return sum(row)


def profiles(n, k):
    """Return {class size: multiplicity} by first passages to 1, k+1, ..."""
    result = Counter()

    def extend(times, weight):
        if times and times[-1] == n:
            result[barrier(times[:-1])] += weight
            return
        start = times[-1] if times else 0
        h = k if times else 1
        for end in range(start+h, n+1):
            factor = first(h, end-start, k)
            if factor:
                extend(times + (end,), weight*factor)
    extend((), 1)
    return result


@lru_cache(None)
def signs(n):
    """Split at the root. Subtraction negates the entire right word."""
    if n == 1:
        return Counter({'+': 1})
    c = Counter()
    neg = str.maketrans('+-', '-+')
    for split in range(1, n):
        for left, a in signs(split).items():
            for right, b in signs(n-split).items():
                c[left + right.translate(neg)] += a*b
    return c


def main():
    if not __debug__:
        raise RuntimeError("Run with asserts enabled")
    for n in range(1, 12):
        for k in range(1, 12):
            classes = Counter(tuple(d % k for d in degrees(t)) for t in trees(n))
            assert Counter(classes.values()) == profiles(n, k), (n, k)
    print("All 121 class-size distributions match tree enumeration")
    total = 0
    for n in range(2, 14):
        hist = Counter(signs(n).values())
        assert hist == profiles(n, 2)
        assert sum(hist.values()) == 2**(n-2)
        assert sum(s*f for s, f in hist.items()) == catalan(n-1)
        distinct = sum(s*(s-1)*f for s, f in hist.items())
        assert distinct == pairs(n, 2) - catalan(n-1)
        total += distinct
        print("N =", n, "ordered unequal pairs =", distinct)
        if n in (5, 6):
            print("  (class size, frequency)", sorted(hist.items()))
    print("Sum for 2 <= N <= 13:", total)
    assert total == 68766566  # Woo, arXiv:2612.31624v2, p. 140


if __name__ == '__main__':
    main()
