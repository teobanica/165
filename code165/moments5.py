"""Checks for the permutation averages and the two kinds of return counts. Only Python's standard library is required. All arithmetic is exact."""
from math import factorial, comb


def radial(t, length):
    a = [1]
    counts = [1]
    for k in range(2*length):
        b = [0]*(len(a)+1)
        b[1] = t*a[0]
        for j, z in enumerate(a[1:], 1):
            b[j-1] += z
            b[j+1] += (t-1)*z
        a = b
        if k % 2:
            counts.append(a[0])
    return counts


def closed(t, length):
    # The coefficient of z^n in sqrt(1-4(t-1)z) is -2 Cat(n-1) (t-1)^n, n positive.
    seq = [1]
    for n in range(1, length+1):
        seq.append(t*t*seq[-1] - t*(t-1)**n*(comb(2*n-2,n-1)//n))
    return seq


def permutations(n, t):
    return comb(n,t)*sum((-1)**k*(factorial(n-t)//factorial(k))
                           for k in range(n-t+1))


L = 300
free = [closed(t,L) for t in range(13)]
assert free == [radial(t,L) for t in range(13)]
print('free walks checked for 0..12 letters and half-lengths 0..300')
tested = 0
for N in range(2,13):
    free_avg = []
    for i in range(L+1):
        a = sum(permutations(N,t)*free[t][i] for t in range(N+1))
        assert a % factorial(N) == 0
        free_avg.append(a//factorial(N))
    offset = []
    for p in range(N+1, 258):
        if any(p % k == 0 for k in range(2, p)):
            continue
        h = (p-1)//2
        failures = [next(k for k in range(1, L+1-h)
                         if (free_avg[k+h]-e*free_avg[k]) % p)
                    for e in (-1,1)]
        length = 2*(max(failures)+h)
        assert length == p+1 and free_avg[h+1] % p == 0
        tested += 1
        offset.append(length-p)
    print('N',N,'max observed failure length minus p',max(offset))
print('permutation tests',tested)


def cyclic_counts(modulus, letters, steps, p):
    # Z/modulus Z. Return and p-return are independent exact counts.
    b = [1]+[0]*(modulus-1)
    d = modulus
    while d % p == 0:
        d //= p
    for _ in range(steps):
        b = [sum(b[(j-a)%modulus] for a in letters) for j in range(modulus)]
    return b[0], sum(b[::d])


tests = 0
for p in (2,3,5):
    for n in range(1,5):
        m, t = zip(*(cyclic_counts(2*p*p, (1,-1,2), n*p**i, p)
                     for i in range(6)))
        for i in range(4):
            assert (t[i+1]-t[i]) % p**(i+1) == 0
            # Two additional levels kill all p-primary elements.
            assert (m[i+2]-t[i]) % p**(i+1) == 0
            tests += 1
print('torsion tests',tests)


small = 0
for N in range(3, 35):
    for p in (3,5,7,11,13,17,19,23,29,31):
        if p > N:
            continue
        b,q = 0,1
        while p*q <= N:
            q *= p
            b += 1
        k = (p+1)*q//2
        vals = [closed(t,k) for t in range(N+1)]
        x,y = [sum(permutations(N,t)*vals[t][i] for t in range(N+1))
               //factorial(N) % p for i in (q,k)]
        assert x == (2*b+1)%p
        assert y == (b+(q == N))%p
        small += 1
print('small-prime permutation checks',small)
