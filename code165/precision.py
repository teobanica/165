"""Exact integer checks of the obstruction precision for finite alphabets."""
from collections import Counter
from functools import lru_cache
from math import factorial


def v(n, p):
    if not n:
        return float("inf")
    d = 0
    while not n % p:
        d += 1
        n //= p
    return d


@lru_cache(None)
def fixed(n):
    # Exactly t fixed letters, by inclusion and exclusion.
    D = [1]
    for j in range(1, n+1):
        D.append(j*D[-1] + (-1)**j)
    c = [D[n]]
    m = 1
    for t in range(1, n+1):
        m = m*(n+1-t)//t
        c.append(m*D[n-t])
    assert sum(c) == factorial(n)
    return c


def obstruction(n, p):
    a, b = [0]*p, [0]*p
    for t, count in enumerate(fixed(n)):
        a[t % p] += (2-t)*count
        b[t % p] += t*count
    den = v(factorial(n), p)
    if p == 2:
        return v(b[0], 2)-den
    return min(v(c, p) for c in [b[0], *b[2:], *a[3:]])-den


def tree(t, q, length, modulus):
    # Independently sample G_t without using derivatives or affine dependence.
    x, power, cat = 1, 1, 1
    row = []
    for j in range(1, q*length+1):
        power = power*(t-1) % modulus
        x = (t*t*x - t*power*cat) % modulus
        if not j % q:
            row.append(x)
        cat = 2*(2*j-1)*cat//(j+1)
    return row


def direct(n, p):
    beta = obstruction(n, p)
    assert beta >= 0
    s = beta+1 if beta != float("inf") else 3
    m = p**s
    q = 1
    while q*p <= n:
        q *= p
    q *= m//p
    h = (p-1)//2
    T = p*(h+1)+h-1 if p > 2 else 3
    den = factorial(n)
    data = [0]*T
    for t, count in enumerate(fixed(n)):
        if count and t:
            for i, value in enumerate(tree(t, q, T, m*den)):
                data[i] += value*count
    assert all(x % den == 0 for x in data)
    Y = [(x//den) % m for x in data]
    if p == 2:
        if beta == float("inf"):
            assert len(set(Y)) == 1
        else:
            assert v(Y[2]-Y[0], 2) == beta
        return
    assert all((x-y) % (m//p) == 0 for x,y in zip(Y[h:], Y))
    assert not any(all((x-a*y) % m == 0 for x,y in zip(Y[h:], Y))
                   for a in range(1, m) if a % p)


if __name__ == "__main__":
    for p in (2, 3, 5, 7):
        s = 3
        samples = [tree(t, p**(s-1), 12, p**s) for t in range(5*p)]
        for t in range(3*p):
            assert all((x-2*y+z) % (p**s) == 0
                       for x,y,z in zip(samples[t], samples[t+p], samples[t+2*p]))
        print("Affine second differences mod", p**s, "centers 0.."+str(3*p-1), "indices 1..12")
    for p, top in [(2,18), (3,26), (5,24), (7,18)]:
        for n in range(2, top+1):
            direct(n, p)
        print("Direct tree check at p =", p, "ranks 2.."+str(top))
    beta3 = [obstruction(n,3) for n in range(13,19)]
    assert beta3 == [1,1,3,1,1,1]
    print("beta at p=3, N=13..18:", *beta3)
    beta5 = obstruction(801,5)
    assert beta5 == 1
    print("beta at p=5, N=801:", beta5)
    totals = Counter(obstruction(n,3) for n in range(2,420))
    assert totals == {0:311, 1:71, 2:23, 3:12, 4:1}
    print("p=3, N=2..419, counts for beta=0..4:", *(totals[i] for i in range(5)))
