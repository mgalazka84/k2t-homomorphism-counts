"""Exact integer checks of the Propositions 8 and 9."""
from math import comb, factorial
from collections import Counter, deque

def targets(t, b, complete):
    # In a pole vector bit i records the state on the edge to spoke i.
    # A spoke has equal bits on its two edges. The root is pole 0.
    states = [(p, w) for p in range(2) for w in range(1 << t)
              if w.bit_count() % 2 == (b if p == 0 else 0)]
    states.extend((i + 2, w) for i in range(t) for w in (0, 1))
    def linked(x, y):
        (p, s), (j, z) = sorted([x, y])
        if p == j:
            return complete or s == z
        return p >= 2 or j < 2 or ((s >> (j-2)) & 1) == z
    return [[j for j,y in enumerate(states) if linked(x, y)] for x in states]

def walk_matrices(G, maxL):
    # All walks of length L for every ordered pair of endpoints.
    M = [[int(i == j) for j in range(len(G))] for i in range(len(G))]
    for L in range(1, maxL+1):
        M = [[sum(row[k] for k in nb) for nb in G] for row in M]
        yield L, M

def theta_counts(t, b, complete, maxL):
    return {L:sum(w**t for row in M for w in row)
            for L,M in walk_matrices(targets(t,b,complete), maxL)}

def theta_formula(t, L):
    return 2**t * factorial(t) * sum(comb(L, 2*k) * (2**(t-1))**(k-1)
                                    for k in range(1, L//2+1))**t

def graph(t,L,other):
    G=[[],[]]
    def path(a,b):
        start=len(G)
        G.extend([] for _ in range(L-1))
        for i in [*range(start, start+L-1), b]:
            G[a].append(i)
            G[i].append(a)
            a=i
    for _ in range(t-2 if other else t):
        path(0,1)
    if other:
        path(0,0)
        path(1,1)
    assert len(G)==2+t*(L-1)
    return G

def balls(G,d):
    def one(r):
        dist={r:0}
        Q=deque([r])
        while Q:
            v=Q.popleft()
            if dist[v]<d:
                for w in G[v]:
                    if w not in dist:
                        dist[w]=dist[v]+1
                        Q.append(w)
        assert sum(w in dist for v in dist for w in G[v])==2*(len(dist)-1)
        def code(v):
            return tuple(sorted(code(w) for w in G[v] if dist.get(w)==dist[v]+1))
        return code(r)
    return Counter(one(v) for v in range(len(G)))

def traces(G,L):
    return [sum(row[i] for i,row in enumerate(M)) for _,M in walk_matrices(G,L)]

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Re-run without -O")
    print("t L U0_minus_U1 complete0_minus_complete1")
    for t in range(3,7):
        U,V,W,Z=(theta_counts(t,b,old,10) for old in (False, True) for b in (0,1))
        for L in range(2,11):
            gap=U[L]-V[L]
            assert gap == theta_formula(t,L)
            old_gap=0 if L%2 else 2**t * factorial(t) * 2**(t*(t-1)*(L//2-1))
            assert W[L]-Z[L]==old_gap
            if L==3:
                assert gap==6**t*factorial(t)
            print(t,L,gap,W[L]-Z[L])
    print("Proposition 8 gap formulae passed, 36 cases")
    n=0
    for t in range(3,9):
        for L in range(4,17,2):
            P,Q=graph(t,L,False),graph(t,L,True)
            assert balls(P,L//2-1)==balls(Q,L//2-1)
            a,b=traces(P,L),traces(Q,L)
            assert a[:-1]==b[:-1] and b[-1]-a[-1]==4*L
            n+=1
    print("Proposition 9 rooted balls and traces passed,", n, "cases")
