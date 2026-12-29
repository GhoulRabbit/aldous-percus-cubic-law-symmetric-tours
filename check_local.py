"""Exhaustive finite checks of the local logic in Sections 3, 4 and 6.

These checks test identities. They do not establish limits as n tends to
infinity. Run using Python 3.10 or later with assertions enabled.
"""
from itertools import combinations, product
from math import inf
import sys

if not __debug__:
    sys.exit("Run with assertions enabled.")


def rank(values, b):
    return sorted(values)[b-1]


def test_scores():
    """Five branches, every mixture of four possible (Y,Z) pairs."""
    m = 5
    original = [1 + 3*i for i in range(m)]
    marks = ((-4, -7), (0, 0), (4, 0), (7, 7))
    ntests = ncomparisons = 0
    for b in (1, 2):
        j = b-1
        for price in (0, 1, inf):
            for data in product(marks, repeat=m):
                # X_i=0 on each incoming branch, xi_i=original[i].
                raw = [x-y for x, (y, z) in zip(original, data)]
                charged = [x+price-z for x, (y, z) in zip(original, data)]
                f = charged[:b] + raw[b:]
                g = charged[:j] + raw[j:]
                y, z = rank(f, b), rank(g, b)
                assert z <= y < inf
                for cut in range(m):
                    rest = [i for i in range(m) if i != cut]
                    old = original[cut] < rank([original[i] for i in rest], b)
                    assert old == (cut < b)
                    # Direct effective rank with the old statuses frozen.
                    direct = rank([f[i] for i in rest], b)
                    # Recompute on the omitted list with b or b-1 charges.
                    old_children = set(rest[:b-int(old)])
                    update = rank([charged[i] if i in old_children else raw[i]
                                   for i in rest], b)
                    assert direct == update
                    # For a tie, the strict test selects only strict winners.
                    assert (f[cut] < direct) == (sum(t <= f[cut] for t in f) <= b)
                ntests += 1
                # Test exactly at scores as well as in the intervening gaps.
                for threshold in range(-8, 23):
                    for scores, weak in ((f, False), (g, True)):
                        def passes(t):
                            return t >= threshold if weak else t > threshold
                        lower = sum(passes(t) for t in scores[:j])
                        upper = sum(not passes(t) for t in scores[j+1:])
                        fail = int(not passes(scores[j]))
                        assert passes(rank(scores, b)) == (fail+upper <= lower)
                        ncomparisons += 1
    print("rank configurations", ntests)
    print("strict and weak threshold tests", ncomparisons)


def edge(u, v):
    return (min(u, v), max(u, v))


def paths(n, edges):
    """Return adjacency and the component of every vertex, or None."""
    adj = [set() for _ in range(n)]
    for i, j in edges:
        adj[i].add(j)
        adj[j].add(i)
        if len(adj[i]) > 2 or len(adj[j]) > 2:
            return None
    labels = [-1]*n
    for x in range(n):
        if labels[x] >= 0:
            continue
        stack = [x]
        size = degree_sum = 0
        while stack:
            u = stack.pop()
            if labels[u] >= 0:
                continue
            labels[u] = x
            size += 1
            degree_sum += len(adj[u])
            stack.extend(adj[u])
        if degree_sum != 2*(size-1):
            return None
    return adj, labels


def test_rotations(n=6):
    """All labelled path forests on n vertices, including isolated ends."""
    vertices = range(n)
    pairs = tuple(combinations(vertices, 2))
    counts = dict(forests=0, rotations=0, protected=0, joins=0, closings=0)
    for m in range(n):
        k = n-m
        for es in combinations(pairs, m):
            current = set(es)
            decomposition = paths(n, current)
            if decomposition is None:
                continue
            counts["forests"] += 1
            adj, comp = decomposition
            ends = [i for i in vertices if len(adj[i]) < 2]
            for fixed in [None]+ends:
                moving = [i for i in ends if fixed is None or
                          (i != fixed and (k == 1 or comp[i] != comp[fixed]))]
                assert 2*len(moving) >= k
                for u in moving:
                    for v in vertices:
                        if v == u or v in adj[u]:
                            continue
                        new = current | {edge(u, v)}
                        if v in ends:
                            if comp[u] != comp[v]:
                                assert paths(n, new) is not None and n-len(new) == k-1
                                counts["joins"] += 1
                            elif k == 1:
                                # The added edge closes a connected spanning path.
                                assert len(new) == n and all(
                                    sum(q in e for e in new) == 2 for q in vertices)
                                counts["closings"] += 1
                            continue
                        cuts = []
                        for w in adj[v]:
                            divided = paths(n, current-{edge(v, w)})[1]
                            if comp[u] == comp[v] and divided[w] != divided[u]:
                                continue
                            if (fixed is not None and k > 1 and comp[fixed] == comp[v]
                                    and divided[w] == divided[fixed]):
                                continue
                            cuts.append(w)
                        # There must be a choice, and every permitted cut must work.
                        assert cuts
                        for w in cuts:
                            moved = new-{edge(v, w)}
                            res = paths(n, moved)
                            assert res is not None and n-len(moved) == k
                            aa, cc = res
                            assert len(aa[w]) <= 1
                            if fixed is not None:
                                assert w != fixed and len(aa[fixed]) <= 1
                                assert k == 1 or cc[w] != cc[fixed]
                                counts["protected"] += 1
                            counts["rotations"] += 1
    for label, count in counts.items():
        assert count > 0
        print(label, count)


if __name__ == '__main__':
    test_scores()
    test_rotations()
    print("PASS: finite rank, threshold and path tests.")
