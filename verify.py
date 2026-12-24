#!/usr/bin/env python3
"""Checks the theorem of the paper

    Maximum eccentric connectivity index of graphs with given order and size

for all connected graphs with at most 8 vertices, directly from the definitions. Run it with  python3 verify.py
(Python 3.8 or later, no other packages, less than a minute). With  python3 verify.py 9  it also goes through all
connected graphs with 9 vertices, which takes one or two minutes. The last line is CONFIRMED, or the program stops with an
error.

The definitions. The eccentricity of a vertex is its largest distance to a vertex. The index of a connected graph is the
sum of degree times eccentricity over all vertices. E(n, D, k) is a path u_0 u_1 ... u_D together with a complete graph on
n-D-1 further vertices, all of them joined to u_0 and u_1, and k of them also to u_2. F(n, i) is a path u_0 u_1 u_2 u_3
together with a complete graph on n-4 further vertices, i of them joined to u_0, u_1, u_2 and the others to u_1, u_2, u_3.

The theorem. For n >= 4 and n-1 <= m <= (n-1)(n-2)/2 exactly one graph E(n, D, k) has m edges. It has the largest index
among all connected graphs with n vertices and m edges, and no other graph has this index, except that for
m = (n-1)(n-2)/2 all graphs F(n, i) have it. The paper also says what the maximum is for larger m.

What is tested.
1. For n = 4, ..., 8 the program makes all connected graphs with n vertices, computes the index of each of them, and
   compares for every m the largest value and the complete list of the graphs that attain it with the theorem. It also
   tests the question at the end of the paper for these n: whether E(n, D, k) has the largest sum of ecc(u) * ecc(v)
   over all edges uv.
2. For n up to 30 it builds all graphs E(n, D, k) and F(n, i) and compares their numbers of edges, their diameters and
   their indices with the formulas of the paper.
"""
import math
import sys
import time

START = time.time()


def say(text):
    print('[%5.1f s] %s' % (time.time() - START, text), flush=True)


def need(condition, claim):
    if not condition:
        raise SystemExit('ERROR: not true: ' + claim)


# ------------------------------------------------------------------ the definitions
# A graph with the vertices 0, ..., n-1 is a tuple of n numbers. Bit u of the number g[v] says whether v and u are adjacent.

def size(bits):
    return bin(bits).count('1')


def eccentricities(g):
    result = []
    everything = (1 << len(g)) - 1
    for v in range(len(g)):
        seen = border = 1 << v
        distance = 0
        while seen != everything:
            reached = 0
            while border:                       # all neighbors of the vertices that were found last
                low = border & -border
                reached |= g[low.bit_length() - 1]
                border ^= low
            border = reached & ~seen
            if not border:
                raise ValueError('the graph is not connected')
            seen |= border
            distance += 1
        result.append(distance)
    return result


def index(g):
    return sum(size(row) * e for row, e in zip(g, eccentricities(g)))


def sum_of_products(g, ecc):
    return sum(ecc[u] * ecc[v] for v in range(len(g)) for u in range(v) if g[v] >> u & 1)


def edges(g):
    return sum(map(size, g)) // 2


def graph(n, pairs):
    g = [0] * n
    for u, v in pairs:
        g[u] |= 1 << v
        g[v] |= 1 << u
    return tuple(g)


def E(n, D, k):
    others = range(D + 1, n)
    pairs = [(i, i + 1) for i in range(D)]
    pairs += [(v, w) for v in others for w in others if v < w]
    pairs += [(v, u) for v in others for u in (0, 1)]
    pairs += [(v, 2) for v in others[:k]]
    return graph(n, pairs)


def F(n, i):
    others = range(4, n)
    pairs = [(0, 1), (1, 2), (2, 3)]
    pairs += [(v, w) for v in others for w in others if v < w]
    pairs += [(v, u) for v in others[:i] for u in (0, 1, 2)]
    pairs += [(v, u) for v in others[i:] for u in (1, 2, 3)]
    return graph(n, pairs)


# ------------------------------------------------------------------ the formulas of the paper

def formula_Dk(n, m):
    # D is (2n + 1 - sqrt(17 + 8(m - n))) / 2, rounded down. The square root is rounded up first, which gives the same.
    root = math.isqrt(17 + 8 * (m - n) - 1) + 1
    D = (2 * n + 1 - root) // 2
    return D, m - (n - D + 1) * (n - D) // 2 - D + 1


def formula_maximum(n, m):
    if m <= (n - 1) * (n - 2) // 2:
        D, k = formula_Dk(n, m)
        return 2 * D * m - 2 * (D * D // 4) - (n - D - 1) - k * (n - D + 1 + min(2, D - 2))
    c = n * (n - 1) // 2 - m
    return 4 * m - (n - 1) * max(0, n - 2 * c)


# ------------------------------------------------------------------ all connected graphs

def canonical(g):
    # A number that is the same for two graphs with n vertices if and only if they are isomorphic. The vertices are colored,
    # the colors are refined by the colors of the neighbors, and if this does not make all colors different, then every
    # vertex of the first color that is used twice gets a color of its own, one after the other. Every way ends with a
    # numbering of the vertices. The result is the least number that encodes the graph in one of these numberings.
    n = len(g)
    neighbors = [[u for u in range(n) if g[v] >> u & 1] for v in range(n)]
    best = [None]

    def search(color):
        while True:
            keys = [(color[v], tuple(sorted(color[u] for u in neighbors[v]))) for v in range(n)]
            rank = {key: number for number, key in enumerate(sorted(set(keys)))}
            finer = [rank[key] for key in keys]
            if len(rank) == len(set(color)):
                break
            color = finer
        color = finer
        if len(rank) == n:
            code = 0
            for v in range(n):
                for u in neighbors[v]:
                    code |= 1 << (color[v] * n + color[u])
            if best[0] is None or code < best[0]:
                best[0] = code
            return
        first = min(c for c in color if color.count(c) > 1)
        tried = []
        for v in range(n):
            if color[v] == first:
                # If v and an earlier u have the same neighbors apart from each other, then both give the same numbers.
                if all((g[u] ^ g[v]) & ~(1 << u | 1 << v) for u in tried):
                    tried.append(v)
                    search([2 * c + (c == first and u != v) for u, c in enumerate(color)])

    search([0] * n)
    return best[0]


def extensions(smaller):
    # Every connected graph with n > 1 vertices has a vertex whose removal leaves a connected graph (a leaf of a spanning
    # tree). So all of them arise from the connected graphs with n-1 vertices if a new vertex is joined to at least one
    # old vertex in all possible ways. The same graph can come more than once.
    for g in smaller:
        new = len(g)
        for chosen in range(1, 1 << new):
            yield tuple(row | (chosen >> v & 1) << new for v, row in enumerate(g)) + (chosen,)


def check_all(n, graphs):
    best = {}
    products = {}
    count = 0
    for g in graphs:
        count += 1
        m = edges(g)
        ecc = eccentricities(g)
        value = sum(size(row) * e for row, e in zip(g, ecc))
        products[m] = max(products.get(m, 0), sum_of_products(g, ecc))
        if m not in best or value > best[m][0]:
            best[m] = (value, {})
        if value == best[m][0]:
            best[m][1][canonical(g)] = g
    middle = (n - 1) * (n - 2) // 2
    need(sorted(best) == list(range(n - 1, n * (n - 1) // 2 + 1)), 'every m occurs')
    for m, (value, attained) in sorted(best.items()):
        need(value == formula_maximum(n, m), 'the maximum for n = %d, m = %d is %d' % (n, m, formula_maximum(n, m)))
        if m <= middle:
            D, k = formula_Dk(n, m)
            extremal = E(n, D, k)
            need(products[m] == sum_of_products(extremal, eccentricities(extremal)), 'the sum of products is largest too')
            expected = {canonical(extremal)}
            if m == middle:
                need((D, k) == (3, n - 4), 'D = 3 and k = n-4 for the largest m')
                expected |= {canonical(F(n, i)) for i in range(n - 3)}
                need(len(expected) == n // 2 - 1, 'the number of extremal graphs for the largest m')
            need(set(attained) == expected, 'the extremal graphs for n = %d, m = %d are those of the theorem' % (n, m))
            if n == 7:
                print('          n = 7, m = %2d: D = %d, k = %d, largest index %3d, attained by %d graph%s'
                      % (m, D, k, value, len(attained), 's' if len(attained) > 1 else ''))
    return count


def main():
    last = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    known = {1: 1, 2: 1, 3: 2, 4: 6, 5: 21, 6: 112, 7: 853, 8: 11117}      # numbers of connected graphs, OEIS A001349
    level = [(0,)]
    for n in range(2, last):
        level = list({canonical(g): g for g in extensions(level)}.values())
        need(len(level) == known.get(n, len(level)), 'the number of connected graphs with %d vertices is %s' % (n, known.get(n)))
        if n >= 4:
            check_all(n, level)
            say('n = %d: the theorem holds for all %d connected graphs' % (n, len(level)))
    count = check_all(last, extensions(level))
    say('n = %d: the theorem holds for all connected graphs (%d graphs, some of them more than once)' % (last, count))

    built = 0
    for n in range(4, 31):
        middle = (n - 1) * (n - 2) // 2
        found = {}
        for D in range(3, n):
            for k in range(n - D):
                g = E(n, D, k)
                need(edges(g) not in found, 'no two graphs E(n, D, k) have the same number of edges')
                found[edges(g)] = (D, k)
                need(max(eccentricities(g)) == D, 'E(n, D, k) has diameter D')
                need(index(g) == formula_maximum(n, edges(g)), 'the formula for the index of E(n, D, k)')
                built += 1
        need(found == {m: formula_Dk(n, m) for m in range(n - 1, middle + 1)}, 'the formula for D and k')
        for i in range(n - 3):
            need(edges(F(n, i)) == middle and index(F(n, i)) == formula_maximum(n, middle), 'the index of F(n, i)')
            built += 1
    say('the formulas for m, D, k and the index are right for %d graphs E(n, D, k) and F(n, i) with n <= 30' % built)
    print('CONFIRMED')


if __name__ == '__main__':
    main()
