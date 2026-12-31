"""Rational bounds for rank three and Mahler compatibility under cyclic powers."""
from fractions import Fraction as Q
from math import isqrt, factorial

n = 900
u = Q(9737, 10000)
assert u**26 > Q(1, 2)
s0, s1, s2 = 1/(1-u), u/(1-u)**2, u*(1+u)/(1-u)**3
tail = 128*u**n*(n*s0+s1+(n*n*s0+2*n*s1+s2)/n)
assert tail < Q(4,10000)
log2_lower = 2*(Q(1,3)+Q(1,81))
gap = log2_lower*(Q(1,16)-Q(1,46)-Q(1,26))
assert gap > Q(15,10000)
assert 64*n*u**n < Q(1,2) and 1-u > Q(1,n+1)
good = Q(3,2**13*(n//2+1)**2)*(1-Q(n,2500))
bad = Q(48*n*n,2**(n//16))
assert good > bad and log2_lower/16-Q(1,2500)>Q(4,n)
def prime(p):
    return p>=2 and all(p%i for i in range(2,isqrt(p)+1))
p = next(i for i in range(n+1,1000) if prime(i))
assert p==907 and p**92 < 2**(p-1)
print("Threshold, first prime:", n, p)
print("Upper geometric bound in millionths:", 1+int(tail*10**6))
print("Lower good/bad ratio in thousandths:", int(1000*good/bad))

def val(x,p):
    assert x
    t=0
    while x%p==0:
        x//=p
        t+=1
    return t

checks=0
for p in (3,5,7,11,13,17,19):
    for n in range(2*p,401,2*p):
        # Delta^j(x^n-x^(n/p)) at zero via surjection counts.
        row=[1]+[0]*n
        for i in range(1,n+1):
            for j in range(i,0,-1):
                row[j]=j*(row[j]+row[j-1])
            row[0]=0
            if i==n//p:
                low=row.copy()
        reduced=[a-b for a,b in zip(row,low)]
        h=val(n,p)
        assert all(x%p**(h+j//(p*p))==0 for j,x in enumerate(reduced))
        assert row[-1]==factorial(n)
        assert val(2*n,p)==h
        checks+=len(row)
print("Finite difference checks:",checks)

u=[1]+[0]*12
free={}
for i in range(1,11):
    u=[3*u[1]]+[u[j-1]+2*u[j+1] for j in range(1,12)]+[0]
    if i%2==0:
        assert (u[0]+3)%6==0
        free[i]=(u[0]+3)//6
assert [free[i] for i in [2,4,8,10]]==[1,3,91,591]
assert u[8]==19 and u[10]==1
a,b=free[8]+1,free[10]+u[8]+u[10]
assert not any((a-x*free[2])%7==(b-x*free[4])%7==0 for x in range(7))
print("Rank three, order four, moments at 8 and 10:",a,b)
