"""Finite checks for the general-degree, price and completion arguments.

Run with standard Python 3.10+ and assertions enabled.  No large arrays,
files or random input are needed.  These checks do not validate any limit.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import factorial
import sys

if not __debug__:
    sys.exit("Enable assertions.")


def boundary_identity():
    # P(N1<b,N2<b)=exp(-G-z) P(G,z).  Compute P - dP/dz
    # as a polynomial in two variables and compare it with the
    # mass of N1=N2=b-1 after dividing out the same exponential.
    def add(tab, a, v, coeff):
        tab[a, v] = tab.get((a, v), Q(0)) + coeff

    def clean(tab):
        return {m: x for m, x in tab.items() if x}

    for b in range(1, 11):
        p, rhs, lhs = {}, {}, {}
        for c in range(b):
            # (G-z)^c / c!
            for d in range(c+1):
                a = c-d
                term = Q((-1)**d, factorial(a)*factorial(d))
                for i in range(b-c):
                    for j in range(b-c):
                        val = term / (factorial(i)*factorial(j))
                        add(p, a, d+i+j, val)
                        if i == j == b-1-c:
                            add(rhs, a, d+i+j, val)
        for (a, v), val in p.items():
            add(lhs, a, v, val)
            if v:
                add(lhs, a, v-1, -v*val)
        assert clean(lhs) == clean(rhs)
    print("Poisson derivative polynomial identities", 10)


def ranks_and_shifts():
    order_cases = 0
    tests = 0
    marks = ((0, 1), (3, -1), (-1, 3), (0, 0))
    scores = (-4, -1, 0, 2, 3, 7)
    # The mark pair gives A=Y-X and Z-X at each branch.  Allow
    # unordered proposals as well as ordered ones.
    for data in product(marks, repeat=len(scores)):
        raw = [x-a for x, (a, z) in zip(scores, data)]
        for price in (0, 1, 4):
            charged = [x+price-z for x, (a, z) in zip(scores, data)]
            for b in range(1, len(scores)+1):
                j = b-1
                f = charged[:b]+raw[b:]
                g = charged[:j]+raw[j:]
                y, z = sorted(f)[j], sorted(g)[j]
                delta = max(z-y, 0)
                cap = max(data[j][1]-data[j][0]-price, 0)
                assert delta <= cap
                if 0 < delta == cap:
                    assert y == charged[j] and z == raw[j]
                order_cases += 1
                for values, cut, weak in ((f, charged[j], False), (g, raw[j], True)):
                    def passes(x):
                        return x >= cut if weak else x > cut
                    fail = int(not passes(values[j]))
                    lo = sum(passes(x) for x in values[:j])
                    up = sum(not passes(x) for x in values[j+1:])
                    assert passes(sorted(values)[j]) == (fail + up <= lo)
                    tests += 1
    shifts = 0
    for n in range(2, 9):
        for s in combinations(range(-4, 6), n):
            for c in (1, 2, 6):
                for b in range(1, n+1):
                    raw = [x+c for x in s]
                    charged = [x-c for x in s]
                    j = b-1
                    assert sorted(charged[:b]+raw[b:])[j] == s[j]-c
                    assert sorted(charged[:j]+raw[j:])[j] == s[j]+c
                    shifts += 1
    print("one-entry order bounds", order_cases)
    print("rank crossing tests, including ties", tests)
    print("zero-price shifts", shifts)


def inverse_prices():
    # For arbitrary costs, compare support prices with interpolation
    # by two attainable distances.  None denotes a skipped distance.
    ncases = 0
    nskips = 0
    for middle in product((None, 0, 1, 3), repeat=3):
        for last in (0, 1, 2, 4):
            costs = (0,) + middle + (last,)
            pc = [(Q(i), Q(c)) for i, c in enumerate(costs) if c is not None]
            prices = {Q(0)}
            for (u, f), (v, g) in combinations(pc, 2):
                if g >= f:
                    prices.add((g-f)/(v-u))
            lines = []
            for price in sorted(prices):
                gain = max(price*d-e for d, e in pc)
                ds = [d for d, e in pc if price*d-e == gain]
                lines.append((price, gain, min(ds), max(ds)))
            assert all(h <= k for (_, _, _, h), (_, _, k, _) in zip(lines, lines[1:]))
            for j in range(1, 8):
                x = Q(j, 2)
                mix = min((f*(v-x)+g*(x-u))/(v-u)
                          for (u, f), (v, g) in combinations(pc, 2) if u <= x <= v)
                active = [(p, g, lo, hi) for p, g, lo, hi in lines if lo <= x <= hi]
                assert active
                assert mix == max(x*p-g for p, g, lo, hi in lines)
                assert all(x*p-g == mix for p, g, lo, hi in active)
                if all(d != x for d, _ in pc):
                    nskips += 1
                ncases += 1
    print("inverse price cases", ncases, "including unattained quotas", nskips)


def edge(i, j):
    return (min(i, j), max(i, j))


def info(n, edges):
    adj = [[] for _ in range(n)]
    for i, j in edges:
        adj[i].append(j)
        adj[j].append(i)
    if max(map(len, adj)) > 2:
        return None
    labels = [-1]*n
    cycles = []
    for i in range(n):
        if labels[i] >= 0:
            continue
        todo = [i]
        vertices = 0
        ends = 0
        while todo:
            u = todo.pop()
            if labels[u] != -1:
                continue
            labels[u] = i
            vertices += 1
            ends += 2-len(adj[u])
            todo.extend(adj[u])
        if ends == 0:
            cycles.append(vertices)
        else:
            assert ends == 2
    return adj, labels, cycles


def projected_moves():
    # Exhaust all simple projections with two copies at four base vertices.
    choices = [[None]+[(2*i+a, 2*j+b) for a in range(2) for b in range(2)]
               for i, j in combinations(range(4), 2)]
    configurations = 0
    moves = 0
    cyclic = 0
    for picks in product(*choices):
        current = {e for e in picks if e is not None}
        state = info(8, current)
        if state is None:
            continue
        adj, labels, cycles = state
        if cycles:
            cyclic += 1
        configurations += 1
        projected = {edge(i//2, j//2) for i, j in current}
        stubs = [2-len(a) for a in adj]
        for u in range(8):
            if not stubs[u]:
                continue
            for v in range(8):
                if u//2 == v//2 or edge(u//2, v//2) in projected or stubs[v]:
                    continue
                ok = False
                for w in adj[v]:
                    broken = current - {edge(v, w)}
                    if labels[u] == labels[v]:
                        label = info(8, broken)[1]
                        if label[u] != label[w]:
                            continue
                    new = broken | {edge(u, v)}
                    newproj = {edge(i//2, j//2) for i, j in new}
                    assert len(newproj) == len(new) == len(current)
                    assert all(i != j for i, j in newproj)
                    result = info(8, new)
                    assert result is not None and len(result[2]) <= len(cycles)
                    assert [2-len(a) for a in result[0]] == [
                        d+(i == w)-(i == u) for i, d in enumerate(stubs)]
                    ok = True
                    moves += 1
                assert ok
    print("two-copy configurations", configurations, "with cycles", cyclic)
    print("projection-preserving moves", moves)


def matching_defect():
    # The number missed by a maximum matching is at most the number
    # of vertices with spare capacity plus a cycle-packing bound.
    @lru_cache(None)
    def match(edges):
        if not edges:
            return 0
        u = edges[0][0]
        rest = tuple(e for e in edges if u not in e)
        opts = [match(rest)]
        for i, j in edges:
            if i == u:
                opts.append(1+match(tuple(e for e in rest if j not in e)))
        return max(opts)
    count = 0
    n = 6
    pairs = tuple(combinations(range(n), 2))
    for z in range(10):
        for es in combinations(pairs, z):
            deg = [sum(i in e for e in es) for i in range(n)]
            if max(deg) > 3:
                continue
            # Cyclic components in a deletion minor each contain
            # at least g vertices when the graph has girth g.
            masks = [0]*n
            for i, j in es:
                masks[i] |= 1 << j
                masks[j] |= 1 << i
            g = n+1
            for u in range(n):
                todo = [(u, -1, 1 << u, 1)]
                while todo:
                    i, prev, seen, depth = todo.pop()
                    if depth >= g:
                        continue
                    for j in range(u, n):
                        if j == prev or not masks[i] & (1 << j):
                            continue
                        if j == u:
                            g = min(g, depth)
                        elif not seen & (1 << j):
                            todo.append((j, i, seen | (1 << j), depth+1))
            assert n-2*match(es) <= sum(d < 3 for d in deg)+n//g
            count += 1
    print("subcubic graphs in matching-deficit check", count)


if __name__ == "__main__":
    boundary_identity()
    ranks_and_shifts()
    inverse_prices()
    matching_defect()
    projected_moves()
    print("PASS. Finite identities and examples only.")
