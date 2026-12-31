"""Exact walk test on (C2 * C2) x C2 for the permutation average in VIII.

Run python3 walk.py with assertions enabled.  The integer labels 0,1 are the two free involutions.  The central involution is labelled 2."""
from collections import Counter
from fractions import Fraction
from itertools import permutations
from math import comb

def returns(letters, length):
    state = Counter({((), 0): 1})
    values = [1]
    for _ in range(length):
        nxt = Counter()
        for (stack, bit), multiplicity in state.items():
            for i in letters:
                if i == 2:
                    nxt[stack, bit ^ 1] += multiplicity
                else:
                    new = stack[:-1] if stack and stack[-1] == i else stack + (i,)
                    nxt[new, bit] += multiplicity
        state = nxt
        values.append(state[(), 0])
    return values

def residue(x, p):
    return x.numerator * pow(x.denominator, -1, p) % p

def main():
    if not __debug__:
        raise SystemExit("Run without -O so the checks are enabled.")
    # In a free product of two involutions the reduced words form a line. After fixing the initial position, there are two words of any positive reduced length, so the state space used in the test grows only linearly.
    maxn = 40
    fixed = [tuple(i for i, j in enumerate(s) if i == j)
             for s in permutations(range(3))]
    counts = [returns(a, maxn) for a in fixed]
    m = [Fraction(sum(row[n] for row in counts), 6) for n in range(maxn + 1)]
    assert m[0] == 1 and not any(m[1::2])
    for n in range(1, maxn // 2 + 1):
        full = sum(comb(2*n, 2*k) * comb(2*k, k) for k in range(n + 1))
        assert m[2*n] == Fraction(full + 3, 6)
    assert m[2:9:2] == [1, Fraction(11, 3), 24, 185]
    print("Permutation averages agree with the formula through length", maxn)
    print("m2 m4 m6 m8 =", *m[2:9:2])
    p = 5
    a, b, c, d = [residue(x, p) for x in m[2:9:2]]
    assert (a, b, c, d) == (1, 2, 4, 0)
    assert c == (-a) % p and d != (-b) % p
    print("Residues modulo 5 =", a, b, c, d)
    print("Forced shift -1 would give m8 = 3 modulo 5, observed", d)

if __name__ == "__main__":
    main()
