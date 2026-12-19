"""Independent finite regression tests for the graph family formulas. Standard library only."""
import sys
import time
from itertools import combinations
from math import comb
from collections import deque
from fractions import Fraction


def require(condition, details):
    if not condition:
        raise ValueError(details)


def measured(t, s, leaves):
    # Indices 0,1,2,3 are a1,a2,b1,b2. Grow the adjacency lists by ears.
    adj = [{2}, {3}, {0}, {1}]

    def vertex(*neighbors):
        i = len(adj)
        adj.append(set(neighbors))
        for v in neighbors:
            adj[v].add(i)
        return i

    for _ in range(t):
        p = vertex(0)
        q = vertex(1, p)
        vertex(0, p)
        vertex(1, q)
    for _ in range(s):
        vertex(3, vertex(2))
    for k in range(leaves):
        vertex(k % 2)
    n = len(adj)
    require(all(len(x & y) <= 1 for x, y in combinations(adj, 2)), "C4")
    # Disjoint open hub neighborhoods give both inequalities for gamma_t.
    require(all(len(x & {0, 1, 2, 3}) == 1 for x in adj), "hub partition")
    dist = []
    for v in range(n):
        d = [-1]*n
        d[v] = 0
        q = deque([v])
        while q:
            i = q.popleft()
            for j in adj[i]:
                if d[j] < 0:
                    d[j] = d[i]+1
                    q.append(j)
        require(min(d) == 0, "disconnected")
        dist.append(d)
    ecc = list(map(max, dist))
    center = [i for i in range(n) if ecc[i] == min(ecc)]
    expected = [0, 1, *range(4, n-leaves)] if leaves else list(range(n))
    require(min(ecc) == 4 and center == expected, (t, s, leaves, "center"))
    total = sum(dist[i][j] for i, j in combinations(center, 2))
    return n, len(center), total-3*comb(len(center), 2)


def excess(t, s, plus):
    q = 4*t*s-s*s-3*t*t
    return q-15*t-3*s if plus else q-17*t-9*s-2


def check():
    print(sys.version.split()[0])
    count = 0
    for t in range(1, 7):
        for s in range(1, 7):
            for leaves in (0, 2, 3):
                n, c, e = measured(t, s, leaves)
                require(e == excess(t, s, leaves), (n, c, e))
                count += 1
    print("BFS, t,s=1..6 with 0, 2 or 3 leaves:", count)
    first = {}
    last = Fraction(0)
    checked = 0
    for w in range(3, 1001):
        choices = range(1, (w-1)//2+1)
        vals = {}
        for t in choices:
            s = w-2*t
            for plus in (False, True):
                e = excess(t, s, plus)
                if plus:
                    vals[t] = e
                    rhs = 4*t*t-84*t+9-(2*s-4*t+3)**2
                else:
                    rhs = 4*t*t-140*t+73-(2*s-4*t+9)**2
                require(4*e == rhs, (t, s, plus))
                if e > 0:
                    first.setdefault(plus, 2*w+4+2*plus)
                checked += 1
        if w < 81:
            require(max(vals.values()) <= 0, w)
            continue
        best = max(vals.values())
        r = 8*w-9
        tied = {a for a in choices if vals[a] == best}
        nearest = {a for a in choices if abs(30*a-r) <= 15}
        require(nearest == tied, (w, tied, nearest))
        m = comb(2*w+2, 2)
        ratio = Fraction(best, m)
        require((w == 81 and best == 0) or last < ratio < Fraction(1, 30), w)
        last = ratio
        f60 = lambda j: 4*j*j-324*j+81
        cross = f60(w)*comb(2*w, 2)-f60(w-1)*m
        require(cross == 660*w*w-976*w-409 > 225*comb(2*w, 2), w)
        for t in tied:
            require(60*best == f60(w)-(30*t-r)**2, (w, t))
            if 82 <= w <= 111:
                for leaves in (2, 3):
                    n, c, e = measured(t, w-2*t, leaves)
                    require((n, c, e) == (2*w+4+leaves, 2*w+2, best), w)
                    count += 1
                    if w == 82:
                        print("attainment n,t,s,center,E,Delta:", n,t,w-2*t,c,e,ratio)
    require(first == {True: 170, False: 268}, first)
    print("Both family polynomials, 2t+s <= 1000:", checked)
    print("First positive orders H+, H:", first[True], first[False])
    print("Integer optimizer, ties, cross products: w=81..1000")
    print("BFS cases including all maximizing parameters w=82..111, both parities:", count)
    print("PASS. Graph-wide upper bounds rely on the paper's proof.")


if __name__ == "__main__":
    start = time.perf_counter()
    check()
    print("Seconds:", round(time.perf_counter()-start, 3))
