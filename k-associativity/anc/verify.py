"""Reproduce the finite counts in the paper. Python 3.9+, standard library."""
import argparse
from collections import Counter, defaultdict
from functools import lru_cache
from math import comb, exp, sqrt, pi
from decimal import Decimal, localcontext


def catalan(n):
    return comb(2*n, n) // (n+1)


def bounded(n, total, k):
    """Coefficient of z^total in (1+...+z^(k-1))^n."""
    if total < 0:
        return 0
    return sum((-1)**j * comb(n, j) * comb(n-1+total-k*j, n-1)
               for j in range(min(n, total//k)+1))


def singletons(n, k):
    if n == 1:
        return 1
    return (bounded(n, n-1, k)//n
            + k*bounded(n-1, n-1-k, k)//(n-1))


def layer(n, k, m):
    return comb(n+m-1, m) * bounded(n, n-1-k*m, k)//n


def pairs(n, k):
    """Count all ordered equivalent pairs, including the diagonal.

    After i steps store A_i(x,y) on 0<=x,y<=n-i-1, x=y mod k.
    Grid entries in row x are indexed by y//k. Off this grid A_i=0.
    A_{i+1}(x,y)=P_i(x+1,y+1) for the inclusive rectangle sum P_i.
    Build P_i from P_i(h-1,l-1), the last row, and the last column,
    using symmetry to read the column from the cumulative row sums.
    """
    if n == 1:
        return 1
    # After one step all retained height pairs are reached exactly once.
    a = [[1]*len(range(x % k, n-1, k)) for x in range(n-1)]
    for width in range(n-1, 1, -1):
        for row in a:
            for j in range(1, len(row)):
                row[j] += row[j-1]
        new = []
        # For h=0, P_i(0,l) is already the cumulative row.
        prev = a[0]
        for h in range(1, width):
            row = a[h]
            t = h//k - 1
            r = h % k
            # At l=0 the previous diagonal term is zero.
            out = []
            j = 0
            if r == 0:
                out.append(a[0][h//k])
                j = 1
            for l in range(r or k, width, k):
                v = prev[j - (r == 0)] + row[j]
                if t >= 0:
                    v += a[l][t]
                out.append(v)
                j += 1
            # P_i(h,0) is not part of the shifted grid, but is used above.
            new.append(out[1:] if r == 0 else out)
            prev = out
        a = new
    # The last step to (-1,-1) is forced from (0,0).
    return a[0][0]


@lru_cache(None)
def trees(n):
    if n == 1:
        return (None,)
    return tuple((left, right) for i in range(1, n)
                 for left in trees(i) for right in trees(n-i))


@lru_cache(None)
def degrees(tree):
    if tree is None:
        return (0,)
    a, b = tree
    d = degrees(a)
    return (d[0]+1,) + d[1:] + degrees(b)


def rewrites(tree, k):
    """Apply one forward k-associative rewrite at any subtree."""
    if tree is None:
        return
    a, b = tree
    for other in rewrites(a, k):
        yield (other, b)
    for other in rewrites(b, k):
        yield (a, other)
    spine = []
    node = tree
    for _ in range(k+1):
        if node is None:
            return
        node, right = node
        spine.append(right)
    right = spine.pop()
    while spine:
        right = (right, spine.pop())
    yield (node, right)


def check_rotations(n, k, by_degree):
    """Check Lemma 5 using only the enumerated class sizes.

    Any residue word with a valid lift is an ordered forest. Indeed every
    proper prefix has height at least -km and the total is -1-km. A
    missing word is counted with zero lifts.
    """
    for r in by_degree:
        m = (n-1-sum(r))//k
        if not m:
            continue
        ends = []
        height = 0
        for i, d in enumerate(r, 1):
            height += d-1
            if height == -1:
                ends.append(i)
                height = 0
        assert len(ends) == 1+k*m and ends[-1] == n
        first = ends[0]
        total = 0
        for cut in ends[:-1]:
            word = r[:first] + r[cut:] + r[first:cut]
            total += len(by_degree.get(word, ()))
        assert n*total == k*m*first*comb(n+m-1, m)


def check(n, k):
    """Check the entire rewrite partition, not just its cardinality."""
    ts = trees(n)
    index = {t: i for i,t in enumerate(ts)}
    assert len(ts) == catalan(n-1)
    parent = list(range(len(ts)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i, t in enumerate(ts):
        for other in rewrites(t, k):
            parent[find(i)] = find(index[other])
    blocks = defaultdict(set)
    by_degree = defaultdict(set)
    layers = Counter()
    for i,t in enumerate(ts):
        blocks[find(i)].add(i)
        d = degrees(t)
        by_degree[tuple(x % k for x in d)].add(i)
        layers[sum(x//k for x in d)] += 1
    assert {frozenset(b) for b in blocks.values()} == {
        frozenset(b) for b in by_degree.values()}
    check_rotations(n, k, by_degree)
    assert sum(len(b)**2 for b in blocks.values()) == pairs(n, k)
    assert sum(len(b) == 1 for b in blocks.values()) == singletons(n, k)
    for m in range(1+(n-1)//k):
        assert layers[m] == layer(n, k, m)


def report(n, k):
    c = catalan(n-1)
    a = pairs(n, k)
    d = a-c
    f = singletons(n, k)
    assert sum(layer(n, k, m) for m in range(1+(n-1)//k)) == c
    with localcontext() as ctx:
        ctx.prec = 18
        print(f'N={n}, k={k}')
        print(f'  trees={c}\n  singletons={f}\n  distinct_ordered_equivalent_pairs={d}')
        print('  P(S=1) =', Decimal(f)/c)
        print('  P(S>1) =', Decimal(c-f)/c)
        print('  E[S-1] =', Decimal(d)/c)
        if c > f:
            print('  E[S-1 | S>1] =', Decimal(d)/(c-f))
        if c > 1:
            print('  P(equivalent | distinct) =', Decimal(d)/(c*(c-1)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--large', action='store_true', help='also run N=1024, k=15')
    parser.add_argument('--case', nargs=2, type=int, metavar=('N','K'))
    args = parser.parse_args()
    if args.case:
        if min(args.case) < 1:
            parser.error('N and K must be positive')
        report(*args.case)
        return
    if not __debug__:
        parser.error('enable assertions to run the cross-checks')
    for n in range(1, 12):
        for k in range(1, 12):
            check(n, k)
    print('121 cases passed: N=1..11 and k=1..11')
    for n in (4, 6, 11, 21, 31):
        report(n, 2)
    for r in range(2, 6 if args.large else 5):
        report(4**r, 3*r)
        x = (4**r)**0.25
        term, series = 1.0, 0.0
        for j in range(1, 100):
            term *= (x/j)**2
            series += term
        print('  Bessel series (approx.) =', series)
        print('  leading term (approx.) =', exp(2*x)/sqrt(4*pi*x))
    print('k=2 limiting root =', (71+17*sqrt(17))/256)


if __name__ == '__main__':
    main()
