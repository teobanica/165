"""Exact enumeration for Theorem 5.6 and Corollary 5.7. No floating point tests."""
from fractions import Fraction
from functools import lru_cache
from math import comb


@lru_cache(None)
def bell(k):
    return sum(comb(k - 1, i) * bell(i) for i in range(k)) if k else 1


def kept(p):
    """Solve the required moments on each successive suffix modulo p."""
    def full(k, d):
        return sum(comb(k, j) * bell(j) * d**(k-j) for j in range(k+1)) % p

    def extend(target, head):
        length = len(target) - 1
        d = (target[1] - 1) % p
        for a in range(1, p):
            if any(full(k, d) != target[k] for k in range(min(a, length)+1)):
                break
            prefix = head + [(a, d)]
            if a >= length:
                yield prefix
                continue
            tail = []
            for k in range(a, length+1):
                old = sum(comb(k, i)*full(k-i, d-1) for i in range(a))
                tail.append((target[k]-old)*pow(comb(k, a), -1, p) % p)
            assert tail[0] == 1
            yield from extend(tail, prefix)
    yield from extend([1]+[0]*(p-1), [])


def test(p, first, initial, expected_limit):
    records = list(kept(p))
    counts = [0]*(2*p)
    limit = Fraction()
    candidates = []
    for row in records:
        a, d = zip(*row)
        s, c = len(row), d[-1]
        gaps = [1+(x-y-1) % p for x, y in zip(d, d[1:])]
        assert (1+c+sum(gaps)) % p == 0
        e = (1+c+sum(gaps))//p
        omit = int(a[-1] == p-1)
        prob = Fraction(1, p-1)
        for g in gaps:
            prob *= Fraction(p**(p-g), p**p-1)
        limit += prob
        # The smallest lift of the positions, with at least one admissible tail.
        pos = c if c or not omit else p
        value = 1+a[-1]*p**pos
        for digit, gap in reversed(list(zip(a[:-1], gaps))):
            pos += gap
            value += digit*p**pos
        candidates.append(value)
        # Fix the last position and distribute the other increments among gaps.
        for j in range(e, len(counts)+1):
            for m in range(j-e+1):
                lifts = comb(j-e-m+s-2, s-2)
                counts[j-1] += lifts*(p**(c+p*m)-omit)
    assert min(candidates) == first
    assert counts[:len(initial)] == initial and limit == expected_limit
    error = [(p-1)*p**(p*j-1)*limit-count for j, count in enumerate(counts, 1)]
    for _ in range(p-2):
        error = [y-x for x, y in zip(error, error[1:])]
    assert all(v == 1 for v in error)
    print('p', p, 'strings', len(records), 'first rank', first)
    print('counts at the first', len(initial), 'positions:', *initial)
    print('limit', limit)
    print('difference of order', p-2, 'is 1 on', len(error), 'windows')


def check_five():
    """Compute M_k from the Stirling recurrence of the second kind, not from the leading strings."""
    p, q = 5, 625
    row = [1]
    cum = []
    for i in range(1, (p-1)*q+1):
        row = [0] + [(row[j-1]+j*row[j]) % p for j in range(1, i)] + [1]
        if i % q == 0:
            sums = [0]
            for a in row[1:]:
                sums.append((sums[-1]+a) % p)
            cum.append(sums)

    def digits(n):
        total = 0
        while n:
            n, a = divmod(n, p)
            total += a
        return total
    valid = [n for n in range(2, p*q) if digits(n) >= p and
             all(r[min(n-1, len(r)-1)] == 0 for r in cum)]
    assert valid == list(range(801, 875))
    print('Stirling check at 5 from rank 2 to 3124: exactly 801 through 874')


if __name__ == '__main__':
    check_five()
    test(5, 801, [74, 237021, 740710840], Fraction(14453125, 476379541))
    test(7, 112747994815, [0, 101134, 83290249675],
         Fraction(65903863802648548941943, 378816392338567509841518971232))
    positions = [54, 53, 52, 44, 35, 24, 23, 14, 11, 4]
    test(11, 1+sum(11**d for d in positions), [0, 0, 0, 0, 146409],
         Fraction(11**49, (11**11-1)**9))
