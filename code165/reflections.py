"""Multiply three reflections over the integers adjoined with the square root of 2."""
from collections import Counter


def rank_three():
    # Reflections of the triangle with pair orders 4. Each entry is a+b sqrt(2).
    one = tuple((int(i==j),0) for i in range(3) for j in range(3))
    def step(A,i):
        v = list(A)
        for j in range(3):
            a,b = A[3*i+j]
            c,d = A[3*((i+1)%3)+j]
            e,f = A[3*((i+2)%3)+j]
            v[3*i+j] = (-a+2*(d+f),-b+c+e)
        return tuple(v)
    states = Counter({one:1})
    for n in range(1,11):
        out = Counter()
        for A,count in states.items():
            for i in range(3):
                out[step(A,i)] += count
        states = out
        if n in [8,10]:
            assert states[one]=={8:549,10:3663}[n]
            print("VIII. Pair relations only, degree, ordinary returns, character moment",n,states[one],(states[one]+3)//6)
    assert 907**92 < 2**906
    assert all(907 % i for i in range(2,31))


if __name__ == "__main__":
    rank_three()
