"""Exact finite checks for the inverse problem (Python 3.9+, standard library).

Run python3 check_inverse.py from this directory. Results go to stdout.
Only counts and fractions are used in comparisons. Simultaneous permutations
and simultaneous bit flips preserve all reference and subset laws, so it
suffices to fix x=0 and take y with the first d positions equal to one.
"""

from fractions import Fraction
from itertools import combinations, product
from math import comb


def weight(x):
    return bin(x).count("1")


def c(i):
    return Fraction(comb(2 * i, i), 4**i)


def b(i):
    return c(i // 2) * c((i + 1) // 2)


def choose_half(n, twice_index):
    if twice_index % 2 or not 0 <= twice_index <= 2 * n:
        return 0
    return comb(n, twice_index // 2)


def threshold_step(n, d, r, s):
    a = choose_half(d, d + r - s)
    h = choose_half(n - 1 - d, r + s - d)
    return Fraction(a * h, 2**(n - 1))


def bernoulli_weights(n):
    return [weight(x) for x in range(2**n)]


def differences(values):
    return [v - u for u, v in zip(values, values[1:])]


def check_thresholds(n, weights):
    steps = {}
    for r, s in product(range(n + 1), repeat=2):
        probs = []
        for d in range(n + 1):
            y = (1 << d) - 1
            count = sum((weights[z] <= r) != (weights[z ^ y] <= s)
                        for z in range(1 << n))
            probs.append(Fraction(count, 1 << n))
        inc = differences(probs)
        assert inc == [threshold_step(n, d, r, s) for d in range(n)]
        assert all(g == 0 for d, g in enumerate(inc) if (d+r-s) % 2)
        if r == s:
            assert all(probs[d] == probs[d+1] for d in range(1, n, 2))
        steps[r, s] = inc
    if n % 2:
        m = n // 2
        assert steps[m, m] == [0 if d % 2 else c(d//2) * c(m-d//2)
                               for d in range(n)]
    if n == 1:
        return None
    # Compute each column maximum directly over all threshold pairs. The
    # parity constraint bounds every pooled law with even mass lambda by
    # min(lambda*e, (1-lambda)*o); check simultaneous attainment.
    envelope = [max(col) for col in zip(*steps.values())]
    e, o = min(envelope[::2]), min(envelope[1::2])
    m = n // 2
    assert (e, o) == (b(m), b(n-m))
    even = steps[(n-1)//2, (n-1)//2]
    odd = steps[m, m-1]
    assert even[::2] == envelope[::2]
    assert odd[1::2] == envelope[1::2]
    lam = o / (e + o)
    gap = min(lam * u + (1-lam) * v for u, v in zip(even, odd))
    assert gap == e * o / (e + o)
    return gap


def check_subsets(n, weights):
    # Every reference z and every mask S have the same weight. In case of
    # a tie both participants apply the strict-majority rule (answer no).
    words = range(1 << n)
    probs = []
    for d in range(n + 1):
        y = (1 << d) - 1
        count = 0
        for mask in words:
            k = weights[mask]
            for z in words:
                first = 2 * weights[z & mask] < k
                second = 2 * weights[(z ^ y) & mask] < k
                count += first != second
        probs.append(Fraction(count, 4**n))
    inc = differences(probs)
    assert probs[0] == 0
    assert inc == [c(d) * c(n-d) for d in range(n)]
    assert min(inc) == b(n)
    return min(inc)


def check_pair_example():
    n = 40
    print("Pair comparison, n=40:")
    for d in (1, 39):
        x = [0] * n
        y = [int(i < d) for i in range(n)]
        agrees = sum((x[i] == x[j]) == (y[i] == y[j])
                     for i, j in combinations(range(n), 2))
        assert agrees == comb(d, 2) + comb(n-d, 2)
        assert Fraction(agrees, comb(n, 2)) == Fraction(19, 20)
        print(f"  d={d}: {agrees}/{comb(n, 2)} = 95% agreement")


def krawtchouk(n, d, i):
    return sum((-1)**j * comb(i, j) * comb(n-i, d-j)
               for j in range(max(0, d-n+i), min(i, d)+1))


def check_spectrum():
    # The parity character i=n is excluded. Its eigenvalue has modulus 1.
    # At even n the radius n/2 is outside the hypothesis of Yu's bound.
    radii = terms = 0
    for n in range(2, 65):
        for d in range(n+1):
            if 2*d == n:
                continue
            values = [abs(krawtchouk(n, d, i)) for i in range(1, n)]
            assert n * max(values) == abs(n-2*d) * comb(n, d)
            assert values[0] == max(values)
            terms += len(values)
            radii += 1
    print("Yu bound for 2 <= n <= 64, 2d != n, 1 <= i < n:")
    print(f"  {radii} pairs (n,d), {terms} integer coefficients verified")


def check_unknown():
    # Build monotone truth tables by splitting on the last coordinate.
    # A truth table is an integer whose x-th bit is the answer at x.
    tables = [0, 1]
    for n in range(1, 6):
        half = 1 << (n - 1)
        tables = [a | (b << half) for a in tables for b in tables if a & b == a]
        size = 1 << n
        count = 0
        for table in tables:
            f = [(table >> x) & 1 for x in range(size)]
            if any(f[x] == f[-x-1] for x in range(half)):
                continue
            count += 1
            disagree = [0] * (n + 1)
            for x, y in product(range(size), repeat=2):
                disagree[weight(x ^ y)] += f[x] != f[y]
            probs = [Fraction(k, size * comb(n, d)) for d, k in enumerate(disagree)]
            assert probs == sorted(probs)
            for d, prob in enumerate(probs):
                assert probs[n-d] == 1 - prob
                if prob < Fraction(1, 2):
                    assert 2*d < n and d <= (n+1)*prob
                    if n % 2 == 0 or d % 2 or prob <= Fraction(1, 8):
                        assert d <= n*prob
        print(f"  n={n}: {count} monotone self-dual rules")
    # Verify the exceptional parity estimate for a range with d >= 2.
    for n in range(15, 128, 2):
        for d in range(2, (n+1)//8 + 1, 2):
            for j in range(3, n-1):
                assert n*krawtchouk(n, d, j) <= (n-3*d)*comb(n, d)
    # First seven bits: count ordered (uniform input, single disputed bit)
    # pairs directly. Coordinates outside the seven cannot change its vote.
    majority = [weight(x) > 3 for x in range(128)]
    flips = sum(majority[x] != majority[x ^ (1 << i)]
                for x in range(128) for i in range(7))
    mix = Fraction(16, 19)*Fraction(flips, 128*40) + Fraction(3, 19*40)
    assert mix == Fraction(2, 40) == Fraction(1, 20)
    print("  spectral gap through n=127 and 40-position mixture verified")


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are enabled.")
    print("Exact enumeration of thresholds and masks, all d from 0 to n.")
    print("n   pooled gap    subset gap")
    for n in range(1, 9):
        weights = bernoulli_weights(n)
        pooled = check_thresholds(n, weights)
        subset = check_subsets(n, weights)
        print(f"{n}   {str(pooled or '-'):12}  {subset}")
    check_pair_example()
    check_spectrum()
    print("Unknown rules:")
    check_unknown()
    print("All checks passed.")


if __name__ == "__main__":
    main()
