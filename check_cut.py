"""Deterministic stress test of the rooted minor construction. Python 3.10+."""
from random import Random
from collections import Counter

rng = Random(20261211)

def subset_of_parity(vertices, parity):
    s = {x for x in vertices[1:] if rng.randrange(2)}
    if (len(s) % 2) != parity:
        s.add(vertices[0])
    return s

def instance(t):
    # Labels 0,1 are poles. Labels 2,...,t+1 correspond to the t colours.
    a, b = rng.randint(1, 7), rng.randint(1, 7)
    labels = [0]*a + [1]*b
    hubs = list(range(a+b))
    odd = subset_of_parity(hubs[:a], 1) | subset_of_parity(hubs[a:], 1)
    adj = [set() for _ in hubs]
    for col in range(2, t+2):
        # Columns of the incidence matrix are even. Their sum over GF(2)
        # is exactly the characteristic vector of the odd poles.
        remainder = odd.copy()
        columns = []
        for _ in range(rng.randrange(6)):
            s = subset_of_parity(hubs, 0)
            columns.append(s)
            remainder ^= s
        columns.append(remainder)
        for s in columns:
            for h in s:
                adj[h].add(len(labels))
            labels.append(col)
            adj.append(s)
    return labels, adj

def validate(t, labels, adj):
    odd = set()
    for v, ns in enumerate(adj):
        r = labels[v]
        valid = range(2, t+2) if r<2 else range(2)
        counts = Counter(labels[w] for w in ns)
        assert set(counts) <= set(valid) and all(v in adj[w] for w in ns)
        bits = {counts[c] % 2 for c in valid}
        assert len(bits)==1
        if bits=={1}:
            odd.add(v)
    counts = Counter(labels[v] for v in odd)
    assert all(counts[c]%2==1 for c in range(t+2))
    return {v for v in odd if labels[v]<2}

def reach(adj, root, allowed):
    reached = {root}
    stack = [root]
    while stack:
        u = stack.pop()
        for v in adj[u]:
            if v in allowed and v not in reached:
                reached.add(v)
                stack.append(v)
    return reached

def check(t, labels, adj, odd, y):
    left = set(range(len(labels))) - adj[y] - {y}
    hits = 0
    while left:
        C = reach(adj, min(left), left)
        left -= C
        if len(C & odd) % 2 == 0:
            continue
        hits += 1
        representatives = {}
        for x in adj[y]:
            if len(adj[x] & C) % 2:
                representatives[labels[x]] = x
        assert set(representatives) == set(range(2,t+2))
        # Recheck the actual branch sets without using the parity formula.
        spokes = set(representatives.values())
        assert len(spokes) == t and not (C & spokes) and y not in C|spokes
        assert C == reach(adj, min(C), C)
        assert all(y in adj[x] and adj[x] & C for x in spokes)
    assert hits % 2 == 1
    return hits

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O to keep assertions enabled.")
    print('t instances odd_roots verified_models')
    for t in [3,4,5,6,8,12,20,40]:
        roots = models = 0
        for _ in range(300):
            lab, adj = instance(t)
            odd = validate(t,lab,adj)
            for y in odd:
                roots += 1
                models += check(t,lab,adj,odd,y)
        print(t,300,roots,models)
