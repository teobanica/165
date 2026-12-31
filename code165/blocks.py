"""Finite tests for permutation averages of returns. All counts use exact arithmetic."""
from math import comb, factorial
from functools import lru_cache


def first_layer(p, n):
    b, q = 0, 1
    while q*p <= n:
        b, q = b+1, q*p
    return b, q


def digits(n, p):
    s = 0
    while n:
        n, i = divmod(n, p)
        s += i
    return s


def modular_moments(p, q):
    powers = []
    x = 1
    while x <= q:
        powers.append(x)
        x *= p

    @lru_cache(None)
    def moment(n, k):
        if n < 0:
            return 0
        if not k:
            return 1
        a = sum(comb(k-1, i)*moment(n-1, i) for i in range(k))
        return (a+sum(moment(n-d, k-1) for d in powers[1:])) % p
    return moment


def exceptional(p, n, moment):
    return (p == 3 or digits(n, p) >= p) and all(moment(n-1, i) == 0 for i in range(1, p))


def counts(n):
    # Number of permutations with t fixed letters.
    der = [1, 0]
    for i in range(2, n+1):
        der.append((i-1)*(der[i-1]+der[i-2]))
    return [comb(n, t)*der[n-t] for t in range(n+1)]


def radial(t, steps):
    # Count walks by distance on the tree with t branches at each vertex.
    state = [1]
    result = [1]
    for j in range(2*steps):
        new = [0]*(len(state)+1)
        new[1] = t*state[0]
        for k in range(1, len(state)):
            new[k+1] += (t-1)*state[k]
            new[k-1] += state[k]
        state = new
        if j % 2:
            result.append(state[0])
    return result


def direct(p, nmax):
    h = (p-1)//2
    bound = p*(h+1)+h-1
    qmax = first_layer(p, nmax)[1]
    walks = [radial(t, max(qmax*bound, 108)) for t in range(nmax+1)]
    for n in range(2, nmax+1):
        b, q = first_layer(p, n)
        w = counts(n)

        def average(values):
            value, remainder = divmod(sum(a*x for a, x in zip(w, values)), factorial(n))
            assert remainder == 0
            return value
        moment = modular_moments(p, q)
        for k in range(p):
            assert average([t**(k*q) for t in range(n+1)]) % p == moment(n, k)
        c = [average([r[j*q] for r in walks]) for j in range(bound+1)]
        ok = any(all((c[j+h]-z*c[j]) % p == 0 for j in range(1, bound-h+1))
                 for z in range(1, p))
        assert ok == exceptional(p, n, moment)
        if ok:
            assert all(x % p == p-1 for x in c[1:])
        if p == 3 and n in range(13, 19):
            y = [average([r[k*q*p] for r in walks]) % 9 for k in (1, 2, 4)]
            print('N', n, 'free tau_2, tau_4, tau_8 mod 9', *y)
    print('direct fixed-point counts and radial walks: p', p, 'ranks 2..'+str(nmax))


def rank(rows, p):
    basis = {}
    for a in rows:
        a = a[:]
        for j in range(len(a)):
            t = a[j] % p
            if t:
                if j not in basis:
                    inv = pow(t, -1, p)
                    basis[j] = [(x*inv) % p for x in a]
                    break
                a = [(x-t*y) % p for x, y in zip(a, basis[j])]
    return len(basis)


def linear(p):
    # Sample the kernels 1/sqrt(1-4xz) and z/((1-u^2 z)sqrt(1-4xz)).
    h = (p-1)//2
    top = p*(h+1)+h-1
    columns = []
    for u in range(p):
        if u == 1:
            continue
        a = [comb(2*k, k)*pow(u-1, k, p) % p for k in range(top+1)]
        columns.append(a)
        if u not in (0, 2):
            b = [0]
            for x in a[:-1]:
                b.append((x+u*u*b[-1]) % p)
            columns.append(b)
    rows = [[a[k]-a[k-h] for a in columns] for k in range(h+1, top+1)]
    assert rank(rows, p) == len(columns) == 2*p-4
    for row in rows[-h:]:
        assert all(x % p == 0 for x in row)


def census(p, end):
    q = 0
    cases = []
    for n in range(2, end+1):
        b, r = first_layer(p, n)
        if r != q:
            q = r
            moment = modular_moments(p, q)
        ok = exceptional(p, n, moment)
        test = all(moment(n-1, k) == 0 for k in range(1, p)) and all(
            (moment(n, k)-3*moment(n, k-1)+2*moment(n, k-2)) % p == 0 for k in range(3, p))
        assert ok == test
        if ok:
            cases.append(n)
            if p == 3:
                assert q < n <= 2*q and b % p == 2 and (first_layer(p, n-1-q)[0]+1) % p == 2
    print('digit recursion: p', p, 'ranks 2..'+str(end), 'exceptions', len(cases), 'first', cases[:8])
    return cases


def limit(p):
    from fractions import Fraction
    bell = [1]
    for k in range(1, p):
        bell.append(sum(comb(k-1, i)*bell[i] for i in range(k)) % p)

    def visit(positions, digits, total, mass):
        if total < p-1:
            val = Fraction(0)
            for gap in (range(1, p+1) if positions else [0]):
                e = (positions[-1]-gap) % p if positions else p-1
                factor = Fraction(1, p**gap)/ (1-Fraction(1,p**p)) if positions else Fraction(1,p-1)
                for a in range(1,p):
                    val += visit(positions+[e], digits+[a], total+a, mass*factor)
            return val
        data = [1]
        for e, a in zip(positions[::-1], digits[::-1]):
            poly = [sum(comb(k,j)*bell[j]*(e-1)**(k-j) for j in range(k+1))%p for k in range(p)]
            temp = []
            for k in range(min(p,a+len(data))):
                x = sum(comb(k,j)*poly[k-j] for j in range(min(k+1,a)))
                if k>=a: x += comb(k,a)*data[k-a]
                temp.append(x%p)
            data = temp
        return mass if not any(data[1:]) else Fraction(0)
    return visit([], [], 0, Fraction(1))


if __name__ == '__main__':
    direct(3, 26)
    direct(5, 24)
    direct(7, 18)
    primes = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31)
    for p in primes:
        linear(p)
    print('coefficient systems have rank 2p-4 at all odd primes through 31')
    assert census(3, 80) == list(range(13, 19))
    assert census(5, 3124)[0] == 801
    for p in (3, 5):
        print('limiting fraction: p', p, limit(p))


def lift():
    # Compute mean return counts at N=15 as integers prior to any reduction.
    n = 15
    w = counts(n)
    catalan = [comb(2*k, k)//(k+1) for k in range(486)]
    sums = [0]*487
    for t, multiplicity in enumerate(w):
        previous = power = 1
        for k, c in enumerate(catalan, 1):
            power *= t-1
            previous = t*t*previous-t*power*c
            sums[k] += multiplicity*previous
    assert all(x % factorial(n) == 0 for x in sums)
    a = [x//factorial(n) for x in sums]
    for s in range(1,5):
        d = 3**(s+1)
        pair = [a[d] % 3**s, a[2*d] % 3**s]
        print('N 15, precision', s, 'half-lengths', d, 2*d, 'residues', *pair)
    assert pair == [41, 14]
    assert [a[27*k] % 9 for k in (1, 2, 4)] == [5, 5, 5]


if __name__ == '__main__':
    lift()
