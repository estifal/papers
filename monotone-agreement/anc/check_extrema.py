"""Check agreement without a common reason for monotone Boolean functions.

Run with Python 3.8+ and no dependencies. All probabilities use the same
integer denominator (2q)^n when the independent flip probability is p=r/q.
Only printed ratios are rounded. Exact global enumeration stops at n=5.
For larger n the program evaluates candidates, not global optima.
"""

from argparse import ArgumentParser
from fractions import Fraction
from math import comb


def monotone_tables(n):
    """Bit x of an integer stores f(x). The two halves obey f0 <= f1."""
    levels = [0, 1]
    for i in range(n):
        levels = [lo | (hi << (1 << i)) for lo in levels for hi in levels
                  if lo & hi == lo]
    return levels


def linear(n, r, q):
    """Return scaled point masses, both linear minima, and the two cutoffs."""
    a = [(q-r)**k * (q+r)**(n-k) for k in range(n+1)]
    b = a[::-1]
    u = q**n
    rho_u = (q-2*r) * q**(n-1)
    cost_u = [min(a[k], 2*u+b[k]) for k in range(n+1)]
    cost_b = [min(a[k], 2*rho_u+b[k]) for k in range(n+1)]
    un = sum(comb(n, k) * cost_u[k] for k in range(n+1))
    bn = 2 * sum(comb(n-1, k-1) * cost_b[k] for k in range(1, n+1))
    tu = next(k for k in range(n+1) if a[k] == cost_u[k])
    tb = next(k for k in range(1, n+1) if a[k] == cost_b[k])
    return a, b, u, rho_u, un, bn, tu, tb


def transitions(m, r, q):
    """Given weight i, yield q^m times the probabilities of all output weights.

    Row i consists of the coefficients of
    (r+(q-r)z)^i ((q-r)+rz)^(m-i). Multiplying by the first
    linear polynomial and dividing by the second produces the next row.
    """
    s = q-r
    row = [comb(m, j)*s**(m-j)*r**j for j in range(m+1)]
    yield row
    for _ in range(m):
        nxt = []
        last = 0
        for value in row:
            coef, rem = divmod(r*value + last, s)
            assert rem == 0 and coef >= 0
            nxt.append(coef)
            last = s*value - r*coef
        assert last == 0
        row = nxt
        yield row


def candidates(n, r, q):
    """Evaluate the exact nonlinear deficit 1-H for each threshold rule.

    Each pair of cutoffs tests the weight in the last n-1 positions,
    depending on whether the first bit is zero or one.
    """
    a, b, u, rho_u, un, bn, tu, tb = linear(n, r, q)
    m = n-1
    rules = [(tu, max(0, tu-1)), (n-tb+1, tb-1)]
    shared = [0, 0]
    disagree = [0, 0]
    diff = [0, 0]
    for k, row in enumerate(transitions(m, r, q)):
        mult = comb(m, k)
        assert sum(row) == q**m
        for j, cuts in enumerate(rules):
            below = [sum(row[:t]) for t in cuts]
            for i, cut in enumerate(cuts):
                one = int(k >= cut)
                shared[j] += mult*(a[k+i] if one else b[k+i])
                diff[j] += mult*(one != (i if j else 1))
                if one:
                    # Count 1->0 and use symmetry for 0->1.
                    disagree[j] += 2*mult*((q-r)*below[i] + r*below[1-i])
    assert shared[0] + 2*u*diff[0] == un
    assert shared[1] + 2*rho_u*diff[1] == bn
    base = r*(2*q)**n//q
    cu = shared[0] + disagree[0]
    cb = shared[1] + disagree[1] - base
    assert 0 < cu <= un and 0 < cb <= bn
    return un, bn, tu, tb, cu, cb


def exhaustive(n, r, q, tables):
    """Independent check using individual pairs x,y and their spanning face."""
    a, b, u, rho_u, un, bn, tu, tb = linear(n, r, q)
    total = (2*q)**n
    base = r*total//q
    xs = range(1 << n)
    w = [bin(x).count("1") for x in xs]
    pair = [r**h*(q-r)**(n-h) for h in range(n+1)]
    pairs = [(x, y, x & y, x | y, 2*pair[w[x ^ y]])
             for y in xs for x in range(y)]
    regular = tuple(int(k >= tu) for k in w)
    balanced = tuple(int(w[x] >= tb if x & 1 else n-w[x] < tb) for x in xs)
    assert sum(balanced)*2 == len(xs)
    best_u = best_b = best_lin_u = best_lin_b = total*4
    observed = {}
    count = 0
    for table in tables:
        f = tuple((table >> x) & 1 for x in xs)
        shared = sum(a[w[x]] if f[x] else b[w[x]] for x in xs)
        agree_without = sum(m for x, y, low, high, m in pairs
                            if f[x] == f[y] and f[low] != f[high])
        deficit = total - agree_without
        disagree = sum(m for x, y, _, _, m in pairs if f[x] != f[y])
        assert deficit == shared + disagree
        best_u = min(best_u, deficit)
        best_lin_u = min(best_lin_u, shared+2*u*(len(xs)-sum(f)))
        if 2*sum(f) == len(xs):
            count += 1
            distance = sum(f[x] != (x & 1) for x in xs)
            best_b = min(best_b, deficit-base)
            best_lin_b = min(best_lin_b, shared+2*rho_u*distance)
            assert 0 <= disagree - base <= 2*rho_u*distance
        if f == regular or f == balanced:
            observed[f] = deficit
    assert (best_lin_u, best_lin_b) == (un, bn)
    assert candidates(n, r, q) == (un, bn, tu, tb,
                                   observed[regular], observed[balanced]-base)
    return count, best_u, best_b, observed[regular], observed[balanced]-base


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--p", type=Fraction, nargs="+",
                        default=[Fraction(1, 10), Fraction(1, 4), Fraction(2, 5)])
    parser.add_argument("--n", type=int, nargs="+", default=[16, 64, 256, 512])
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run without -O so assertions are enabled.")
    if any(not 0 < p < Fraction(1, 2) for p in args.p):
        parser.error("Flip probabilities must be in (0, 1/2).")
    if any(n <= 0 for n in args.n):
        parser.error("Dimensions must be positive.")
    print("Exact enumeration. U: deficit 1-H. B: balanced excess 1-H-p.")
    print(" p        n   all   bal     Umin     Ucand       U_n     Bmin     Bcand       B_n")
    for n in range(1, 6):
        tables = monotone_tables(n)
        assert len(tables) == (3, 6, 20, 168, 7581)[n-1]
        for p in args.p:
            r, q = p.numerator, p.denominator
            total = (2*q)**n
            un, bn = linear(n, r, q)[4:6]
            count, ou, ob, cu, cb = exhaustive(n, r, q, tables)
            print(f"{str(p):7} {n:2d} {len(tables):5d} {count:5d}",
                  " ".join(f"{v/total:9.6f}" for v in (ou, cu, un, ob, cb, bn)))
    print("Candidates only. Gaps are 1-Ucand/U_n and 1-Bcand/B_n.")
    print(" p        n    tU   tB         U_n        gapU         B_n        gapB")
    for p in args.p:
        r, q = p.numerator, p.denominator
        for n in args.n:
            un, bn, tu, tb, cu, cb = candidates(n, r, q)
            total = (2*q)**n
            print(f"{str(p):7} {n:4} {tu:5} {tb:4} {un/total:11.4e} "
                  f"{(un-cu)/un:11.4e} {bn/total:11.4e} {(bn-cb)/bn:11.4e}")


if __name__ == "__main__":
    main()
