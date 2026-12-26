"""Independent finite checks for the balanced optimum and threshold candidates.
Python 3.8+, run with python3 -B check_models.py in this directory.
"""
from math import comb
from check_extrema import monotone_tables


def bits(x):
    return bin(x).count("1")


def independence():
    # p=1/2. For each monotone function we can test the two extreme
    # completions of the common coordinates instead of enumerating all of Q.
    for n in range(1, 6):
        dim = 1 << n
        inputs = range(dim)
        scores = []
        ties = comb(n, n//2) if n % 2 == 0 else 0
        for table in monotone_tables(n):
            if bits(table) != dim//2:
                continue
            f = [(table >> i) & 1 for i in inputs]
            score = sum(f[x] == f[y] and f[x & y] != f[x | y]
                        for x in inputs for y in inputs)
            is_majority = all(f[x] == int(2*bits(x) > n)
                              for x in inputs if 2*bits(x) != n)
            scores.append((score, is_majority))
        optimum = max(s for s, _ in scores)
        assert all((s == optimum) == maj for s, maj in scores)
        assert sum(maj for _, maj in scores) == comb(ties, ties//2)
        loss = sum(comb(n,k)*3**(n-k)*(2 if 2*k > n else 1)
                   for k in range((n+1)//2, n+1))
        assert optimum == dim**2//2 - loss
        print("p=1/2, n=%d: %d balanced functions, %d maximizers, H=%d/%d"
              % (n, len(scores), comb(ties, ties//2), optimum, dim**2))


def layer_mass(n, k, p_num, p_den):
    """Integer numerator of the common-yes probability of the weight layer."""
    return comb(n, k) * (p_den-p_num)**k * (p_den+p_num)**(n-k)


def positive_candidates(n, r, q):
    """Compare both integer choices in the structure theorem.
    Returns the two deficits with denominator (2q)^n in each problem.
    No unproved assumption that n is already large enough is used.
    """
    from check_extrema import transitions

    assert 0 < 2*r < q
    def nearest(balanced):
        # t=log((1+p)^n/c)/log((1+p)/(1-p)).
        # Compare (1+p)^(2n)/c^2 with ((1+p)/(1-p))^(2k+1).
        cn = 2*(q-2*r) if balanced else 2*q
        return next(k for k in range(n+1)
                    if (q+r)**(2*n)*(q-r)**(2*k+1)
                    <= q**(2*n-2)*cn**2*(q+r)**(2*k+1))

    rules = []
    for balanced in (False, True):
        idx = nearest(balanced)
        for k in (idx-1, idx):
            if k < 0 or 2*k >= n:
                raise ValueError("Increase n so the asymptotic cutoffs are interior.")
            # Cutoffs for the weight on coordinates 2..n, conditional on x1.
            cuts = (n-k, k) if balanced else (k+1, k)
            mass = sum(layer_mass(n, j, r, q) for j in range(k+1, n+1))
            if balanced:
                mass = 2*sum(comb(n-1,j-1)*(q-r)**j*(q+r)**(n-j)
                             for j in range(k+1,n+1)) + 2*sum(
                               comb(n-1,j)*(q-r)**j*(q+r)**(n-j)
                               for j in range(n-k,n))
            else:
                mass += sum(layer_mass(n, j, -r, q) for j in range(k+1))
            rules.append([balanced, k, cuts, mass])

    for j, row in enumerate(transitions(n-1,r,q)):
        for rule in rules:
            balanced, k, (t0,t1), _ = rule
            below0, below1 = sum(row[:t0]), sum(row[:t1])
            count = 0
            if j >= t0:
                count += (q-r)*below0 + r*below1
            if j >= t1:
                count += r*below0 + (q-r)*below1
            rule[3] += 2*comb(n-1,j)*count
    total=(2*q)**n
    for balanced, k, _, deficit in rules:
        excess = deficit - (r*total//q if balanced else 0)
        assert 0 < excess <= total
        print("p=%d/%d n=%d balanced=%s k=%d H=%.12f deficit=%.8g"
              % (r, q, n, balanced, k, (total-deficit)/total, excess/total))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    independence()
    positive_candidates(512, 1, 4)
    positive_candidates(1024, 1, 4)
