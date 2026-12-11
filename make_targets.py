"""Write the two simple targets of Corollary 5 in DIMACS edge format."""
import argparse
from itertools import product, combinations
from pathlib import Path

def states(t, twist):
    for pole in (0, 1):
        for bits in product((0, 1), repeat=t):
            if sum(bits) % 2 == (twist if pole == 0 else 0):
                yield (pole, bits)
    for i in range(t):
        for bit in (0, 1):
            yield (i + 2, (bit, bit))

def adjacent(a, b):
    (r, x), c = a
    (s, y), d = b
    if c == d:
        return False
    if r == s:
        return x == y
    if r > s:
        r, s, x, y = s, r, y, x
    if r < 2 <= s:
        return x[s - 2] == y[r]
    return True

def write_target(t, twist, path):
    q = t + 1
    vertices = list(product(states(t, twist), range(q)))
    n = len(vertices)
    assert n == q * (2**t + 2*t)
    def edges():
        for i, j in combinations(range(n), 2):
            if adjacent(vertices[i], vertices[j]):
                yield i + 1, j + 1
    m = sum(1 for _ in edges())
    with path.open('x', encoding='ascii') as f:
        print(f'c K2,{t}  twist {twist}  colours {q}', file=f)
        print(f'p edge {n} {m}', file=f)
        for u, v in edges():
            print('e', u, v, file=f)
    print(path, n, m)

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('t', type=int, help='at least 3, start small as order grows exponentially')
    parser.add_argument('directory', type=Path)
    args = parser.parse_args()
    if args.t < 3:
        parser.error('t must be at least three')
    args.directory.mkdir(exist_ok=True, parents=True)
    for twist, name in enumerate(('A','B')):
        write_target(args.t, twist, args.directory / f'{name}_{args.t}.col')
