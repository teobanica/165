"""Check the CUDA census by a separate search on letters and permutation images."""
from pathlib import Path
from itertools import permutations
from json import loads


def census(n):
    counts = [0, 0, 0]
    tables = [bytes.maketrans(b'012', bytes(p)) for p in permutations(b'012')]
    # First two letters are fixed by the free action of label permutations.
    def search(word, a, b):
        j = len(word)
        if j == n:
            if word[-1] == 48:
                return
            counts[0] += 1
            if a or b:
                return
            counts[1] += 1
            # Look for all cyclic matches with translations, forward and backward.
            w = word+word[:-1]
            for t in tables:
                u = word.translate(t)
                if u[::-1] in w or (u in w[1:]):
                    return
            counts[2] += 1
            return
        sign = 1-2*(j&1)
        if word[-1] != 48:
            search(word+b'0',a+sign,b)
        if word[-1] != 49:
            search(word+b'1',a,b+sign)
        if word[-1] != 50:
            search(word+b'2',a,b)
    search(b'01',1,-1)
    return counts


data = loads(Path(__file__).with_name("turns_cuda.json").read_text())
assert data['backend'] == 'cuda'
assert [row[0] for row in data['rows']] == list(range(4,25,2))
print('Length, reduced cycles, balanced, asymmetric, orbits')
for n, total, good, free in data['rows']:
    assert census(n) == [total, good, free]
    assert 6*total == (1<<n)+2 and free % (2*n) == 0
    print(n, total, good, free, free//(2*n))
