"""Additional checks of the logical characterizations and a nonconstant profile."""
from collections import defaultdict
from itertools import product
from math import comb


def verify_sign_changes(n):
    # A complete signed assignment is encoded by the mask of false A_i.
    # Rule b has bit s set precisely for the assignments on which it is false.
    sub = [[i for i in range(1 << n) if (i & j) == i] for j in range(1 << n)]
    seen = defaultdict(int)
    for b in range(0, 1 << (1 << n), 2):
        # A partial assignment with missing set j entails the rule if every
        # completion is true. Count rules by the resulting deletion family.
        bad = sum(1 << j for j, choices in enumerate(sub)
                  if any(b & (1 << i) for i in choices))
        assert b & ~bad == 0
        seen[bad] += 1
    for bad, count in seen.items():
        members = {j for j in range(1 << n) if bad & (1 << j)}
        minimal = {j for j in members
                   if not any(i != j and i in members for i in sub[j])}
        assert count == 2 ** (len(members) - len(minimal))
    print(f"Sign changes n={n}: {sum(seen.values())} rules, {len(seen)} deletion families")


def verify_replacements(n):
    # Exhaust all upward-closed loss families U and all B contained in U.
    # A state (s,m) gives the false set of old variables and the value of M.
    sets = range(1 << n)
    candidates = [s for s in sets if s]
    def upward(family):
        return all(t in family for s in family for t in sets if (t & s) == s)
    ordinary = weakened = 0
    for tags in product(range(3), repeat=len(candidates)):
        u = {j for j,z in zip(candidates, tags) if z}
        b = {j for j,z in zip(candidates, tags) if z == 2}
        if not upward(u):
            continue
        def phi(s, m):
            return s not in u or (m and s not in b)
        weak = upward(b)
        ordinary += 1
        weakened += int(weak)
        for j in sets:
            models = [(s,m) for s in sets if (s & j) == s for m in (False,True)]
            assert (not all(phi(s,m) for s,m in models)) == (j in u)
            changed = [(s,m) for s,m in models if not j or (m and s == j)]
            assert changed and (not all(phi(s,m) for s,m in changed)) == (j in b)
            if weak:
                w = [(s,m) for s,m in models if s == 0 or m]
                assert w and (not all(phi(s,m) for s,m in w)) == (j in b)
    print(f"Replacements n={n}: {ordinary} pairs of families, {weakened} with weakenings")


def heterogeneous():
    # n=8, D=9, sizes 2,3,4. The extremal construction has X={0},
    # v=1, Y={2,3,4}, Z empty and a separate block {5,6,7}.
    n = 8
    blocks = [{0,1},{0,2,3,4},{1,2,3,4},{5,6,7}]
    subsets = [{i for i in range(n) if s & (1 << i)} for s in range(1 << n)]
    losses = [0]*(n+1)
    sizes = [0]*(n+1)
    for s in subsets:
        j = n-len(s)
        eligible = [len(t) for t in blocks if t <= s]
        losses[j] += int(not eligible)
        sizes[j] = max(sizes[j], min(eligible, default=n+1))
    assert sizes[:4] == [2,3,4,9]
    pair = [comb(5,j)-comb(3,j)-2*comb(1,j)+2*comb(0,j) for j in range(6)]
    expected = [sum(pair[k]*comb(3,j-k) for k in range(6) if j>k) for j in range(n+1)]
    assert losses == expected
    print("Nonconstant profile (2,3,4), n=8, loss counts:", losses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable checks.")
    verify_sign_changes(4)
    verify_replacements(3)
    heterogeneous()
