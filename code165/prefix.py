"""Finite checks of reduction, ranks and normalized dilation tests."""
from fractions import Fraction as F
from math import comb, factorial
from itertools import product
from collections import defaultdict

def rank(M, p):
    M = [[v%p for v in row] for row in M]
    r = 0
    for col in range(len(M[0])):
        j = next((i for i in range(r,len(M)) if M[i][col]),None)
        if j is None:
            continue
        M[r],M[j] = M[j],M[r]
        b = pow(M[r][col],-1,p)
        for i in range(r+1,len(M)):
            c = M[i][col]*b
            M[i] = [(a-c*t)%p for a,t in zip(M[i],M[r])]
        r += 1
    return r

def hankel(seq, l, p):
    return rank([seq[j:j+l+1] for j in range(l+1)],p)

def walk(p, n):
    # Integer position on the dihedral line and Hamming weight in C2^p.
    d = {(0,0):1}
    m = []
    for j in range(n+1):
        m.append(d.get((0,0),0))
        t = defaultdict(int)
        for (pos,w),a in d.items():
            t[pos+1,w]+=a
            t[pos-1,w]+=a
            if w: t[pos,w-1]+=a*w
            if w<p: t[pos,w+1]+=a*(p-w)
        d=t
    return m

def vpint(n,p):
    if n==0: return 10**6
    s=0
    while n%p==0:
        n//=p
        s+=1
    return s

def v(x,p):
    return vpint(x.numerator,p)-vpint(x.denominator,p)

def score(z,p,k):
    # Moments of a point at 1. The nonconstant binomial rows have roots 0..n-1.
    a=F(1)
    r=0
    for i in range(k):
        a*=F(z-i,i+1)
        r=max(r,-v(a,p))
    return r

def perm_average(N,k):
    # Balance positive and negative uses of each label in an alternating word.
    # Count partitions by extracting the block of the first positive position.
    d=[[0]*(N+1) for _ in range(k+1)]
    d[0][0]=1
    for i in range(1,k+1):
        for b in range(1,min(i,N)+1):
            d[i][b]=sum(comb(i-1,u-1)*comb(i,u)*d[i-u][b-1] for u in range(1,i+1))
    return [sum(d[i//2]) if i%2==0 else 0 for i in range(2*k+1)]

def brute(N,k):
    total=0
    for word in product(range(N),repeat=2*k):
        if sorted(word[::2])!=sorted(word[1::2]):
            continue
        total+=factorial(N-len(set(word)))
    assert total%factorial(N)==0
    return total//factorial(N)

for p in [3,5,7,11]:
    seq=walk(p,48)
    for j,x in enumerate(seq):
        assert x%p==(0 if j%2 else comb(j,j//2)%p)
    assert all(hankel(seq,l,p)==l+1 for l in range(25))
    print('Short returns, prime, rank at 24, norm exponent bound:',p,25,vpint(factorial(24),p))
for p in [2,3,5,7]:
    for k in range(1,10):
        roots=[z for z in range(1,k+1) if z==1 or (z<k and z%p)]
        for z in [F(a,b) for a in range(1,12) for b in range(1,10) if -1<=v(F(a,b),p)<=0]:
            closest=max(roots,key=lambda x:v(z-x,p))
            assert score(closest,p,k)<=score(z,p,k)
for N in (2,3,4,5):
    m=perm_average(N,24)
    assert all(m[2*k]==brute(N,k) for k in range(4))
    print('Balanced S_N rank at 24, N =',N,'at 2,3,5,7,11:',*[hankel(m,24,p) for p in (2,3,5,7,11)])
print('Finite tests passed.')
