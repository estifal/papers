"""Exact checks for the fixed-distance majority calculations. Run with Python 3.8+; no external packages."""

from argparse import ArgumentParser
from itertools import product
from math import comb, log, pi


def counts(n):
    """Yield (j, 2^n A_j, 2^n B_j, 2^n U_n(j)) using the two recurrences."""
    m = (n - 1) // 2
    total = 1 << n
    a, b = total, 0
    d = e = 2 * comb(2 * m, m)
    yield 0, a, b, 0
    for j in range(n):
        a -= d
        if j % 2 == 0:
            b += e
            r = j // 2
            if r < m:
                e = e * (2 * r + 1) * (m - r) // ((r + 1) * (2 * (m - r) - 1))
        if j < m:
            d = d * 2 * (m - j) // (2 * m - j)
        else:
            d = 0
        yield j + 1, a, b, total - a - b


def brute_force(n, j):
    """Directly evaluate two majorities and all possible completions of shared votes."""
    a = b = u = 0
    # Every j-subset has the same counts, so the first j positions suffice.
    for x in product((-1, 1), repeat=n):
        y = tuple(-s for s in x[:j]) + x[j:]
        possible = {sum(z + x[j:]) > 0 for z in product((-1, 1), repeat=j)}
        if len(possible) == 1:
            a += 1
        elif (sum(x) > 0) != (sum(y) > 0):
            b += 1
        else:
            u += 1
    return a, b, u


def binomial_count(n, j):
    """Count directly from the independent sums R and T."""
    a = b = u = 0
    for k in range(n - j + 1):
        r_abs = abs(2 * k - (n - j))
        for t in range(j + 1):
            t_abs = abs(2 * t - j)
            weight = comb(n - j, k) * comb(j, t)
            if r_abs > j:
                a += weight
            elif t_abs > r_abs:
                b += weight
            else:
                u += weight
    return a, b, u


def ratio(m, r):
    """Return numerator and denominator of H_r without floating point."""
    if 2 * r > m:
        return 0, 1
    return ((2 * m - 3 * r) * comb(m - r, r) * 4**r,
            (m - r) * comb(m, r) * comb(2 * r, r))


def optima(n):
    """Compute every maximizer and the corresponding counts, stopping after the peak."""
    best = -1
    winners = []
    previous_even = -1
    for j, a, b, u in counts(n):
        if u > best:
            best, winners = u, []
        if u == best:
            winners.append((j, a, b, u))
        if j % 2 == 0:
            if u < previous_even:
                break
            previous_even = u
    return winners


def check():
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are enabled.")
    for n in range(1, 402, 2):
        m = n // 2
        table = list(counts(n))
        assert table[-1] == (n, 0, 1 << n, 0)
        for j, a, b, u in table:
            assert min(a, b, u) >= 0
            if n <= 9:
                assert (a, b, u) == brute_force(n, j), (n, j)
            if n <= 61:
                assert (a, b, u) == binomial_count(n, j), (n, j)
        for r in range(m):
            top, bottom = ratio(m, r)
            step = table[2*r+2][3] - table[2*r][3]
            factor = 2 * comb(2*r, r) * comb(2*(m-r), m-r)
            assert step * bottom == factor * (top - bottom), (n, r)
        peak = max(row[3] for row in table)
        winners = [row for row in table if row[3] == peak]
        assert winners == optima(n)
        positions = [row[0] for row in winners]
        if n == 1:
            assert positions == [0, 1]
        elif n == 5:
            assert positions == [2, 3, 4]
        else:
            k = positions[0]
            assert len(positions) == 1 and k % 2 == 0
            for r in range(m):
                assert (table[2*r+2][3] > table[2*r][3]) == (2*r < k)
    print("OK: all odd n through 9 (truth tables), 61 (binomial sums), "
          "401 (ratios and maximizers).")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int, nargs="*", default=[3, 5, 7, 11, 101, 1001, 10001, 100001])
    args = parser.parse_args()
    if any(n <= 0 or n % 2 == 0 for n in args.n):
        parser.error("Each n must be a positive odd integer.")
    check()
    print("        n        j*       A(j*)       B(j*)       U(j*)    2j*^2/n−log n−log log n")
    for n in args.n:
        for j, a, b, u in optima(n):
            total = 1 << n
            residual = 2*j*j/n - log(n) - log(log(n)) if n > 1 else float("nan")
            print(f"{n:9d} {j:9d} {a/total:11.8f} {b/total:11.8f} {u/total:11.8f} {residual:18.8f}")
    print(f"Limit of the last column: log(2 pi^2) = {log(2*pi*pi):.8f}")


if __name__ == "__main__":
    main()
