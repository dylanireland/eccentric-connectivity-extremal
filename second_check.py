#!/usr/bin/env python3
"""Second check of the paper "Maximum eccentric connectivity index of graphs with given order and size".

Run it with  python3 second_check.py  (Python 3.8 or later, no other packages, less than a minute). It shares no code with
verify.py. The last line is CONFIRMED, or the program stops with an error. The numbers of equations and lemmas are those of
the paper.

Part 1. All labelled graphs with 4, 5 and 6 vertices (2^6, 2^10 and 2^15 sets of edges). The index is computed as the sum of
        ecc(u) + ecc(v) over the edges uv, with distances by the Floyd-Warshall rule. For every m the largest index has to be
        that of the theorem. The number of labelled graphs that attain it has to be the sum of n!/|Aut| over the graphs that
        the theorem lists, so no other graph attains it.
Part 2. Every step of the proof, on all connected graphs with 5 vertices and on random graphs with 6 to 16 vertices: the
        identities, the set W of Lemma 3.1, which is built as in the proof, the units of Lemmas 3.2 and 3.3, and the inequalities
        of Sections 4 and 5. The program counts how often each case occurs.
Part 3. The inequalities of Section 4 that contain only numbers, for all values of the parameters in a large range.
Part 4. The largest index for given n alone follows from the theorem if m runs through all values. It has to agree with the
        result of Hauweele, Hertz, Melot, Ries and Devillez (arXiv:1808.10203, Section 3), for n up to 200. (Table 1 there has
        the value 30 for n = 5, but Theorem 3 there gives 28.)
Part 5. A search by small changes for graphs with 9 to 13 vertices that beat the theorem.
"""
import itertools
import random
import time
from collections import Counter
from math import ceil, comb, exp, factorial

BEGIN = time.time()
FAR = 10 ** 6


def report(*words):
    print('%5.1f s ' % (time.time() - BEGIN), *words, flush=True)


def check(truth, name):
    if not truth:
        raise SystemExit('ERROR in ' + name)


def all_distances(n, edge_list):
    dist = [[FAR] * n for _ in range(n)]
    for v in range(n):
        dist[v][v] = 0
    for u, v in edge_list:
        dist[u][v] = dist[v][u] = 1
    for w in range(n):
        by_w = dist[w]
        for v in range(n):
            first = dist[v][w]
            if first < FAR:
                dist[v] = [x if x <= first + y else first + y for x, y in zip(dist[v], by_w)]
    return dist


def index_by_edges(n, edge_list):       # None if the graph is not connected
    ecc = [max(row) for row in all_distances(n, edge_list)]
    return None if ecc[0] >= FAR else sum(ecc[u] + ecc[v] for u, v in edge_list)


def b(n, D):                            # the number of edges of E(n, D, 0)
    return comb(n - D + 1, 2) + D - 1


def pair_Dk(n, m):                      # by search, not by formula (1.1)
    hits = [D for D in range(3, n) if b(n, D) <= m < b(n, D - 1)]
    check(len(hits) == 1, 'the choice of D')
    return hits[0], m - b(n, hits[0])


def loss_of_E(n, D, k):                 # equation (2.4)
    q = n - D - 1
    return 2 * (D * D // 4) + q + k * min(2, D - 2) + k * (q + 2)


def maximum(n, m):
    if m > comb(n - 1, 2):
        return 4 * m - (n - 1) * max(0, n - 2 * (comb(n, 2) - m))
    D, k = pair_Dk(n, m)
    return 2 * D * m - loss_of_E(n, D, k)


def model(n, D, left, right=0):
    # The path 0, 1, ..., D and a clique. 'left' vertices of the clique see 0, 1, 2, 'right' of them D-2, D-1, D, the rest 0, 1.
    clique = list(range(D + 1, n))
    result = [(i, i + 1) for i in range(D)] + list(itertools.combinations(clique, 2))
    for place, v in enumerate(clique):
        if place < left:
            result += [(0, v), (1, v), (2, v)]
        elif place < left + right:
            result += [(D - 2, v), (D - 1, v), (D, v)]
        else:
            result += [(0, v), (1, v)]
    return result


# ------------------------------------------------------------------ part 1

def part1():
    for n in (4, 5, 6):
        pairs = list(itertools.combinations(range(n), 2))
        top = {}
        for chosen in range(1 << len(pairs)):
            edge_list = [e for i, e in enumerate(pairs) if chosen >> i & 1]
            m = len(edge_list)
            if m < n - 1:
                continue
            value = index_by_edges(n, edge_list)
            if value is not None:
                old = top.get(m, (-1, 0))
                if value > old[0]:
                    top[m] = (value, 1)
                elif value == old[0]:
                    top[m] = (value, old[1] + 1)
        for m, (value, labelled) in top.items():
            check(value == maximum(n, m), 'the maximum for n = %d, m = %d' % (n, m))
            if m > comb(n - 1, 2):
                continue
            D, k = pair_Dk(n, m)
            listed = [model(n, D, k)]
            if m == comb(n - 1, 2):
                listed = [model(n, 3, i, n - 4 - i) for i in range(n - 3) if 2 * i >= n - 4]
            expected = 0
            for graph in listed:
                same = {frozenset(e) for e in graph}
                automorphisms = sum(all(frozenset((p[u], p[v])) in same for u, v in graph)
                                    for p in itertools.permutations(range(n)))
                expected += factorial(n) // automorphisms
            check(labelled == expected, 'the number of extremal graphs for n = %d, m = %d' % (n, m))
        report('part 1: n = %d, the maximum and the number of extremal graphs are right for every m' % n)


# ------------------------------------------------------------------ part 2

def shortest_way(near, dist, start, goal, stop, rng):
    # A random shortest path from start towards goal. It ends at the first vertex for which stop is true.
    way = [start]
    while not stop(way[-1]):
        v = way[-1]
        way.append(rng.choice([u for u in near[v] if dist[u][goal] == dist[v][goal] - 1]))
    return way


def lemmas(near, dist, P, i, r, w, on_path, units, seen, rng):
    d, p = len(P) - 1, len(near) - len(P)
    if 2 * i < d:                       # turn the path around, then i >= d/2
        P, i = P[::-1], d - i
    place = {v: c for c, v in enumerate(P)}
    check(w not in place, 'Lemma 3.1, w lies outside the path')
    Q1 = shortest_way(near, dist, w, P[0], place.__contains__, rng)
    Q2 = shortest_way(near, dist, w, P[d], place.__contains__, rng)
    s, t, h1, h2 = place[Q1.pop()], place[Q2.pop()], len(Q1), len(Q2)
    check(h1 + s == dist[w][P[0]] <= d and h2 + d - t == dist[w][P[d]] <= d, 'Lemma 3.1, lengths of the two paths')
    check(s < i < t and h1 >= r + s and h2 >= 2 * i + r - t, '(3.1)')
    y = max(l for l in range(h2) if Q2[l] in Q1)
    check(Q1[y] == Q2[y], 'Lemma 3.1, a common vertex has the same level on both paths')
    W = set(Q1) | set(Q2[y:])
    check(len(W) == h1 + h2 - y - 1 and h1 + h2 - 2 * y >= t - s, 'Lemma 3.1, the size of W')
    check(p >= len(W) >= i + r - 1, 'Lemma 3.1(a)')
    level = Counter(dist[w][v] for v in W)
    check(sorted(level) == list(range(max(h1, h2))) and max(h1, h2) >= 2 * i + r - d and level[0] == 1, 'Lemma 3.1(b)')
    if d < 3:
        return None
    for v in W:
        if dist[w][v] <= r:
            check(len(on_path[v]) <= max(0, dist[w][v] + 2 - r), 'Lemma 3.1(c)')
    check(all(w not in near[v] for v in on_path if len(on_path[v]) == 3), 'Lemma 3.1(d)')
    beta = len(W)
    if r == 1:
        beta = sum(level[x] * level[z] for x in level for z in level if 1 <= x <= z - 2)
    check(units >= p + 1 + beta, 'Lemma 3.2')
    seen['Lemma 3.2 with r = 1' if r == 1 else 'Lemma 3.2 with r = 2' if r == 2 else 'Lemma 3.2 with r > 2'] += 1
    return beta, len(W)


def proof(n, edge_list, seen, rng):
    m = len(edge_list)
    dist = all_distances(n, edge_list)
    ecc = [max(row) for row in dist]
    d = max(ecc)
    if m > comb(n - 1, 2):
        check(d <= 2, 'the remark on larger m')
        return 0
    near = [set() for _ in range(n)]
    for u, v in edge_list:
        near[u].add(v)
        near[v].add(u)
    deg = [len(x) for x in near]
    D, k = pair_Dk(n, m)
    q, a, j = n - D - 1, min(2, D - 2), D - d
    check(2 <= d <= D, 'Lemma 2.1')
    check(2 * m == q * q + 3 * q + 2 * D + 2 * k and 0 <= k <= q, '(2.3)')
    L = sum(deg[v] * (d - ecc[v]) for v in range(n))
    LE = loss_of_E(n, D, k)
    check(2 * d * m - L == sum(ecc[u] + ecc[v] for u, v in edge_list), 'the definition of the loss')

    x, z = rng.choice([(u, v) for u in range(n) for v in range(n) if dist[u][v] == d])
    P = shortest_way(near, dist, x, z, lambda v: v == z, rng)
    place = {v: c for c, v in enumerate(P)}
    O = [v for v in range(n) if v not in place]
    p = len(O)
    on_path = {v: sorted(place[u] for u in near[v] if u in place) for v in O}
    for v in O:
        c = on_path[v]
        check(len(c) <= 3 and (not c or c[-1] - c[0] <= 2), 'neighbors on the path')
    apart = [(u, v) for u, v in itertools.combinations(O, 2) if v not in near[u]]
    units = sum(3 - len(on_path[v]) for v in O) + len(apart)
    check(units == d + 3 * p + comb(p, 2) - m == b(n, d - 1) - 1 - m, '(2.1) and (2.2)')

    delta = {i: max(i, d - i) for i in range(1, d)}
    r = {i: ecc[P[i]] - delta[i] for i in delta}
    S = sum(r.values())
    X = sum((deg[P[i]] - 2) * (d - ecc[P[i]]) for i in delta) + sum(deg[v] * (d - ecc[v]) for v in O)
    check(L == 2 * (d * d // 4) - 2 * S + X and X >= 0, '(2.6)')
    check(all(0 <= r[i] <= min(i, d - i) for i in r), 'the range of r')
    R = max(r.values())
    check(any(r[i] == R and delta[i] == (d + 1) // 2 for i in r), 'the place of the largest r')
    found = {}
    for i in r:
        if r[i] > 0:
            for w in range(n):
                if dist[w][P[i]] == ecc[P[i]]:
                    found[i] = lemmas(near, dist, P, i, r[i], w, on_path, units, seen, rng)

    if d >= 3:
        for v in O:
            if ecc[v] == d and len(on_path[v]) == 3:
                seen['Lemma 3.3'] += 1
                check(units >= p + 1, 'Lemma 3.3')
                for w in range(n):
                    if dist[v][w] == d:
                        check(w in on_path and len(on_path[w]) <= 1 and not near[v] & near[w], 'Lemma 3.3, the vertex w')

    if j > 0:
        check(L > LE - 2 * j * m, '(2.5)')
    if j > 0 and D == 3:
        seen['D = 3, d = 2'] += 1
        check(LE - 2 * m == k * (q + 1) - q * q - 2 * q - 2 <= -q - 2, 'Section 4.1')
    elif j >= 2:
        seen['D > 3, d < D-1'] += 1
        kappa = j * q * q + 3 * j * q - q - k * (q + 4 - 2 * j)
        check(p == q + j and LE - 2 * j * m == 2 * (D * D // 4) - 2 * j * D - kappa, 'Section 4.2, kappa')
        twice_t = 2 * min(d, p + 1) - d
        check(4 * S <= (twice_t ** 2 - d % 2 if twice_t > 0 else 0), 'Section 4.2, the sum of the r')
        check(4 * S < 2 * j * d + 3 * j * j - 1 + 2 * q * q + 10 * q, '(4.1)')
    elif j == 1:
        half, s = d // 2, units - p - 1
        check(p == q + 1 and s == q - k >= 0, 'Section 4.3, s')
        check(LE - 2 * m == 2 * (D * D // 4) - 2 * D - s * (p + 1), 'Section 4.3, the loss of E')
        check(2 * S < 2 * half + 2 + X + s * (p + 1), '(4.2)')
        check(L - LE + 2 * m == 2 * half + 2 + X + s * (p + 1) - 2 * S, '(4.2) is equivalent to (2.5)')
        seen['D > 3, d = D-1, all r = 0' if R == 0 else 'D > 3, d = D-1, R = 1' if R == 1 else 'D > 3, d = D-1, R > 1'] += 1
        if R:
            check(all(s >= beta for beta, _ in found.values()), 'Section 4.3, s >= beta')
        if R > 1:
            c = (d + 1) // 2
            check(S <= R * (d - R) and s >= c + R - 1 and p >= c + R - 1, 'Section 4.3, R > 1')
        if R == 1:
            largest = max(delta[i] for i in r if r[i])
            check(S <= 2 * largest - d + 1 and p >= largest, 'Section 4.3, R = 1')
            check(s > 0 or S <= half, 'Section 4.3, s = 0: the two last cases do not occur')
    else:
        seen['d = D'] += 1
        check(p == q and units == q - k and R == 0, 'Section 5, all r are 0')
        lam = {v: sum(min(c, D - c) for c in on_path[v]) for v in O}
        mu = {v: 3 - len(on_path[v]) for v in O}
        eta = Counter(v for pair in apart for v in pair)
        Y = L - 2 * (D * D // 4)
        check(Y == sum(lam.values()) + sum(deg[v] * (D - ecc[v]) for v in O), 'Section 5, Y')
        check(sum(mu.values()) + len(apart) == q - k and all(deg[v] == q + 2 - mu[v] - eta[v] for v in O), '(5.1)')
        A = [v for v in O if ecc[v] == D]
        B = [v for v in O if ecc[v] < D]
        parts = [sum(mu[v] - 1 for v in A), sum(mu[v] for v in B), len(apart)]
        check(all(mu[v] >= 1 for v in A), 'Section 5.1, a vertex of A has at most two neighbors on the path')
        check(q - k - len(A) == sum(parts) and min(parts) >= 0, '(5.2)')
        check(sum(eta[v] for v in B) <= 2 * len(apart), 'Section 5.1, the sum of eta')
        check(all(lam[v] >= a + 1 - a * mu[v] for v in O), 'Section 5.1, lambda')
        rest = Y - q - k * a - k * (q + 2)
        middle = a * len(apart) + (q - k - len(A)) * (q + 2) - sum(mu[v] + eta[v] for v in B)
        lower = (q + 2) * parts[0] + (q + 1) * parts[1] + (q + a) * parts[2]
        check(rest >= middle >= lower >= 0, 'Section 5.1, the inequality')
        if rest == 0:
            seen['equality'] += 1
            check(not apart and all(mu[v] == (ecc[v] == D) for v in O), 'Section 5.2, equality')
    return 1


def random_graph(n, rng):
    # A path, a cycle, a tree or an extremal graph, made thicker or changed at random. Always connected.
    kind = rng.randrange(5)
    if kind < 3:                        # vertices on the places of a path or a cycle, edges between near places
        places = rng.randint(3, n - 1)
        at = list(range(places)) + [rng.randrange(places) for _ in range(n - places)]
        chance = rng.uniform(0.4, 1)
        result = set()
        for u, v in itertools.combinations(range(n), 2):
            gap = abs(at[u] - at[v])
            if kind > 0:
                gap = min(gap, places - gap)
            if gap <= 1 and (v < places or rng.random() < chance):
                result.add((u, v))
        for v in range(places, n):
            result.add((at[v], v))
        return sorted(result)
    if kind == 3:
        result = {(rng.randint(max(0, v - rng.randint(1, 4)), v - 1), v) for v in range(1, n)}
        for _ in range(rng.randint(0, n)):
            result.add(tuple(sorted(rng.sample(range(n), 2))))
        return sorted(result)
    m = rng.randint(n - 1, comb(n - 1, 2))
    result = set(model(n, *pair_Dk(n, m)))
    for _ in range(rng.randint(0, 4)):
        old = rng.choice(sorted(result))
        new = tuple(sorted(rng.sample(range(n), 2)))
        changed = (result - {old}) | {new}
        if len(changed) == len(result) and index_by_edges(n, sorted(changed)) is not None:
            result = changed
    return sorted(result)


def part2():
    rng, seen, graphs = random.Random(20261224), Counter(), 0
    pairs = list(itertools.combinations(range(5), 2))
    for chosen in range(1 << len(pairs)):
        edge_list = [e for i, e in enumerate(pairs) if chosen >> i & 1]
        if index_by_edges(5, edge_list) is not None:
            graphs += proof(5, edge_list, seen, rng)
    for number in range(12000):
        n = 6 + number % 11
        graphs += proof(n, random_graph(n, rng), seen, rng)
    report('part 2: every step of the proof is right for %d graphs. Cases:' % graphs)
    for name in sorted(seen):
        print('           %6d  %s' % (seen[name], name))
    for name in ('Lemma 3.2 with r = 1', 'Lemma 3.2 with r = 2', 'Lemma 3.2 with r > 2', 'D = 3, d = 2', 'D > 3, d < D-1',
                 'D > 3, d = D-1, R = 1', 'Lemma 3.3', 'equality'):
        check(seen[name] >= 20, 'part 2, too few examples of: ' + name)


# ------------------------------------------------------------------ part 3

def part3():
    for q in range(41):
        for j in range(2, 21):
            for k in range(q + 1):
                check(j * q * q + 3 * j * q - q - k * (q + 4 - 2 * j) >= q * q + 5 * q, 'Section 4.2, the bound for kappa')
            for d in range(2, 61):
                g = min(d, q + j + 1)
                largest = sum(max(0, g - max(i, d - i)) for i in range(1, d))
                twice_t = 2 * g - d
                check(4 * largest == (twice_t ** 2 - d % 2 if twice_t > 0 else 0), 'Section 4.2, the summation')
                check(4 * largest < 2 * j * d + 3 * j * j - 1 + 2 * q * q + 10 * q, '(4.1) for all values')
    for d in range(3, 201):
        c, half = (d + 1) // 2, d // 2
        for R in range(2, half + 1):
            check(sum(min(R, i, d - i) for i in range(1, d)) == R * (d - R), 'Section 4.3, the sum for R > 1')
            check(2 * half + 2 + (c + R - 1) * (c + R) > 2 * R * (d - R), 'Section 4.3, R > 1')
        for delta in range(c, d):
            check(2 * (2 * delta - d + 1) < 2 * half + 3 + delta, 'Section 4.3, R = 1 and s > 0')
        for D, x in ((d + 1, half),):
            check(2 * (d * d // 4) - 2 * (D * D // 4) + 2 * D == 2 * x + 2, 'Section 4.3, the identity before (4.2)')
    report('part 3: the inequalities between numbers in Section 4 hold in the whole range')


# ------------------------------------------------------------------ part 4

def part4():
    small = {4: 16, 5: 28, 6: 48, 7: 68, 8: 96}
    for n in range(4, 201):
        best = max(maximum(n, m) for m in range(n - 1, comb(n, 2) + 1)) if n <= 40 else \
            max(2 * D * (b(n, D) + k) - loss_of_E(n, D, k) for D in range(3, n) for k in range(n - D))
        if n in small:
            check(best == small[n], 'the value for given n = %d' % n)
            continue
        extra = {0: 0, 1: 6 * n + 1, 2: 32, 3: 27, 4: 6 * n + 28, 5: 59}[n % 6]
        check(54 * best == 8 * n ** 3 + 21 * n ** 2 - 36 * n + extra, 'the value for given n = %d' % n)
        D = ceil((n + 1) / 3) + 1
        k = n - D - 1
        check(best == 2 * D * (b(n, D) + k) - loss_of_E(n, D, k), 'the best diameter for given n = %d' % n)
    report('part 4: the largest index for given n agrees with the literature for n up to 200')


# ------------------------------------------------------------------ part 5

def part5():
    rng, reached, runs = random.Random(4), 0, 0
    while runs < 40:
        n = 9 + runs % 5
        m = rng.randint(n - 1, comb(n - 1, 2))
        bound = maximum(n, m)
        current = {(rng.randint(0, v - 1), v) for v in range(1, n)}
        free = [e for e in itertools.combinations(range(n), 2) if e not in current]
        current = sorted(current) + rng.sample(free, m - n + 1)
        value = best = index_by_edges(n, current)
        steps = 2500
        for step in range(steps):
            u, v = sorted(rng.sample(range(n), 2))
            if (u, v) in current:
                continue
            i = rng.randrange(m)
            changed = current[:i] + [(u, v)] + current[i + 1:]
            new = index_by_edges(n, changed)
            heat = 1.5 * n * (1 - step / steps) + 0.05
            if new is not None and (new >= value or rng.random() < exp((new - value) / heat)):
                current, value = changed, new
                best = max(best, value)
                check(best <= bound, 'the theorem: n = %d, m = %d, edges %s' % (n, m, current))
        runs += 1
        reached += best == bound
    check(reached > 0, 'part 5, the search never reached the bound')
    report('part 5: in %d searches the bound was reached %d times and never exceeded' % (runs, reached))


if __name__ == '__main__':
    part1()
    part2()
    part3()
    part4()
    part5()
    print('CONFIRMED')
