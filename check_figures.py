"""Reconstruct the graphs and counts of Figures 1 and 2 independently."""
from itertools import product
from collections import Counter


def rooted_example():
    # v_i is joined to y through u_i. The other two v's are joined through w_i.
    idx = (1, 2, 3)
    labels = {"y": "a"}
    edges = set()
    for i in idx:
        u, v, w = f"u{i}", f"v{i}", f"w{i}"
        labels[v] = "b"
        labels[u] = labels[w] = f"x{i}"
        edges.update([("y", u), (u, v)])
        edges.update((w, f"v{j}") for j in idx if i != j)
    adj = {v: set() for v in labels}
    for v, w in edges:
        adj[v].add(w)
        adj[w].add(v)
    poles, other = {"a", "b"}, {"x1", "x2", "x3"}
    odd = set()
    for v in labels:
        wanted = other if labels[v] in poles else poles
        counts = Counter(labels[w] for w in adj[v])
        assert counts.keys() <= wanted
        parities = {counts[h] % 2 for h in wanted}
        assert len(parities) == 1
        if parities == {1}:
            odd.add(v)
    assert odd == {"y", "v1", "v2", "v3", "u1", "u2", "u3"}
    assert all(sum(labels[v] == h for v in odd) % 2 for h in poles | other)
    component = set(labels) - adj["y"] - {"y"}
    seen = {"v1"}
    for _ in range(len(component)):
        seen |= component & {w for v in seen for w in adj[v]}
    assert seen == component and len(seen) == 6
    assert all(len(adj[v] & component) == 2 for v in component)
    assert len(component & odd) == 3
    assert {labels[u] for u in adj["y"]} == other
    assert all(len(adj[u] & component) == 1 for u in adj["y"])
    branch = {v: ("C" if v in component else v) for v in labels}
    quotient = {frozenset((branch[v], branch[w])) for v, w in edges
                if branch[v] != branch[w]}
    assert quotient == {frozenset((p, x)) for p in ("C", "y") for x in adj["y"]}
    print("Figure 1: 10 vertices, 12 edges, 7 odd vertices, C is a 6-cycle, quotient K(2,3)")


def triangle_example():
    # Number the vertices of the 4-cycle in cyclic order. A state over a
    # triangle vertex has a bit at each of its two neighbours.
    labels = (1, 2, 3)
    cycle = [(i, (i+1) % 4) for i in range(4)]
    def lifts(twist, complete):
        states = []
        for i in labels:
            for bits in product((0, 1), repeat=2):
                if sum(bits) % 2 == (twist if i == 1 else 0):
                    states.append((i, dict(zip([j for j in labels if j != i], bits))))
        def adjacent(x, y):
            i, u = x
            j, v = y
            if i == j:
                return complete or u == v
            return u[j] == v[i]
        return Counter(tuple(x[0] for x in choice) for choice in product(states, repeat=4)
                       if all(adjacent(choice[i], choice[j]) for i, j in cycle))
    u0, u1, r0, r1 = [lifts(twist, complete) for complete in (False, True)
                      for twist in (0, 1)]
    expected = {f for f in product(labels, repeat=4) if len(set(f)) == 3
                and sum(f[i] == f[j] for i, j in cycle) == 1}
    assert len(expected) == 24 and (1, 1, 2, 3) in expected
    assert all(u0[f] == 2 and not u1[f] for f in expected)
    assert all(u0[f] == u1[f] for f in set(u0) | set(u1) if f not in expected)
    assert r0 == r1
    totals = tuple(sum(x.values()) for x in (u0, u1, r0, r1))
    assert totals == (162, 114, 276, 276)
    print("Figure 2: 24 strict labellings, 2 lifts each at twist 0, counts", *totals)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable assertions.")
    rooted_example()
    triangle_example()
