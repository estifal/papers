Sharp bounds for theorem survival under random axiom deletion

Build the manuscript from the parent directory with latexmk -pdf survival.tex.
Run the following checks from inside anc/.

Run the following with a recent GCC or Clang compiler and Python 3.9 or later. No third-party Python packages are used. Leave Python assertions enabled.

```sh
c++ -O3 -std=c++17 check.cpp -o check
./check > local-checks.txt
diff -u checks.txt local-checks.txt
python3 examples.py > local-examples.txt
diff -u examples.txt local-examples.txt
python3 logic_checks.py > local-logic.txt
diff -u logic_checks.txt local-logic.txt
```

No diff is expected. The programs do not use random numbers.

- `check.cpp` uses binary truth tables indexed by the retained set. Splitting on the last coordinate enumerates all monotone rules without iterating over all Boolean functions. The constant false and constant true rules are excluded. For 1 to 6 labelled premises it checks the lower bound (7), the gap bound (12) and the upper bounds (8) and (9) in their respective ranges. It verifies simultaneous attainment, the disjoint-block condition for equality in (8) and the counts of profiles.
- `examples.py` reproduces the example in Section 1 by inclusion–exclusion and by a second, positive-coefficient count. It independently computes maxima for signed CNF formulas of the two small sizes in Section 7. It prunes extensions that can only remove more accepted inputs.
- `logic_checks.py` enumerates the sign-change families on four variables, tests the construction of Proposition 4 with three modifiable variables and one auxiliary variable, and checks a nonconstant profile with eight labels.
- Finite tests cannot establish the theorems for arbitrary n. The proofs in the paper are separate. No formal proof assistant was used.
