"""Exact example and independent search over signed CNF formulas. Python 3.9+."""
from itertools import combinations
from functools import lru_cache
from math import comb
from fractions import Fraction


def example():
    s = comb(100, 30)
    first = comb(90, 20)
    second = sum((-1)**i * comb(10, i) * comb(100-10*i, 30)
                 for i in range(11))
    # Count ways to distribute deleted labels over 10 nonempty groups.
    a = [1]+[0]*30
    for _ in range(10):
        a = [sum(comb(10, i)*a[j-i] for i in range(1, min(10,j)+1))
             for j in range(31)]
    assert a[30] == second
    print("Deleting 30 of 100 labels")
    for losses in (first, second):
        print(f"  {losses} losses out of {s}, survival {float(1-Fraction(losses,s)):.9%}")


def signed(d, r):
    # Each bit of a Python integer stands for one of the 2**n assignments.
    # A clause forbids a face of codimension at most d. Every such face
    # can be partitioned into faces of codimension exactly d.
    n = d*r-1
    layers = [sum(1 << x for x in range(1 << n) if bin(x).count("1") == j)
              for j in range(n+1)]
    bad = sum(layers[:r])
    masks = [sum(1 << v for v in group) for group in combinations(range(n),d)]

    @lru_cache(None)
    def choices(x):
        return tuple(sum(1 << y for y in range(1 << n) if ((x ^ y) & m)==0)
                     for m in masks)

    @lru_cache(None)
    def search(excluded):
        left = bad & ~excluded
        if not left:
            return tuple(bin(level & ~excluded).count("1") for level in layers)
        # Some clause must exclude the first uncovered assignment of
        # weight below r. Extra clauses can only lower every layer count.
        x = (left & -left).bit_length()-1
        return tuple(map(max, zip(*(search(excluded | face)
                                    for face in choices(x)))))

    observed = search(0)
    # Independent evaluation by enumerating the proposed block construction.
    X = set(range(d-1))
    v, y = d-1, d
    Z = set(range(d+1, 2*d-1))
    groups = [X | {v}, X | {y}, Z | {v, y}]
    groups.extend(set(range(t,t+d)) for t in range(2*d-1, n, d))
    expected = [0]*(n+1)
    for x in range(1 << n):
        if all(any((x >> i) & 1 for i in group) for group in groups):
            expected[bin(x).count("1")] += 1
    assert tuple(expected) == observed
    print(f"Signed CNF n={n}, d={d}, r={r}: maxima per weight = {observed}")
    search.cache_clear()


if __name__ == "__main__":
    example()
    signed(2, 2)
    signed(3, 2)
