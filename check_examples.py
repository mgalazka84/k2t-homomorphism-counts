"""Check the generated simple targets from their DIMACS files. Python >= 3.10."""
from pathlib import Path
from math import factorial
import sys

def read_graph(path):
    n, m = (None, None)
    seen = set()
    for line in path.read_text(encoding='ascii').splitlines():
        parts = line.split()
        if not parts or parts[0] == 'c':
            continue
        if parts[0] == 'p':
            assert n is None and parts[1] == 'edge'
            n, m = map(int, parts[2:])
            adj = [set() for _ in range(n)]
        else:
            assert parts[0] == 'e' and n is not None
            i,j = (int(z)-1 for z in parts[1:])
            assert 0 <= i < j < n and (i,j) not in seen
            adj[i].add(j)
            adj[j].add(i)
            seen.add((i,j))
    assert n is not None and len(seen) == m
    return adj,m

def gap_test(where, t):
    counts=[]
    for name in ('A','B'):
        graph,m=read_graph(where / f'{name}_{t}.col')
        assert len(graph) == (t+1)*(2**t+2*t)
        count=sum(len(r & s)**t for r in graph for s in graph)
        print(t, name, len(graph), m, count)
        counts.append(count)
    q=t+1
    chrom=q*(q-1)**t + q*(q-1)*(q-2)**t
    assert counts[0]-counts[1] == 2**t*factorial(t)*chrom

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent / 'examples'
    print('t target vertices edges hom_K2t')
    for t in (3,4):
        gap_test(root,t)
    print('Example checks passed')
