#!/usr/bin/env python3
"""Build the deterministic gap substitution of a compatible irreducible Pisot random substitution and compare its
subtiles with the random subtiles, for random Fibonacci (1 -> {12, 21}, 2 -> 1) and random tribonacci
(1 -> {12, 21}, 2 -> 13, 3 -> 1).

Endpoints are compared through the left Perron vector in 60-digit decimal arithmetic; two distinct integer vectors
never have equal Perron length because the characteristic polynomial is irreducible. Python 3, standard library."""

from decimal import Decimal, getcontext
from itertools import product
import cmath
import sys

getcontext().prec = 60


def matrix(theta, A):
    return [[sum(1 for c in theta[b][0] if c == a) for b in A] for a in A]


def matvec(M, v):
    return tuple(sum(M[i][j] * v[j] for j in range(len(v))) for i in range(len(v)))


def perron_left(M):
    n = len(M)
    x = [Decimal(1)] * n
    lam = Decimal(0)
    for _ in range(4000):
        y = [sum(x[i] * M[i][j] for i in range(n)) for j in range(n)]
        lam = sum(y) / sum(x)
        s = sum(y)
        x = [yi / s for yi in y]
    return lam, x


def psi(word, A):
    return tuple(word.count(a) for a in A)


def add(u, v):
    return tuple(a + b for a, b in zip(u, v))


def sub(u, v):
    return tuple(a - b for a, b in zip(u, v))


def gap_substitution(theta, A):
    M = matrix(theta, A)
    lam, ell = perron_left(M)
    L = lambda v: sum(ell[i] * v[i] for i in range(len(v)))
    e = {a: tuple(1 if b == a else 0 for b in A) for a in A}
    # an eligible seed: a letter on a cycle of the first-letter graph
    first = {a: {u[0] for u in theta[a]} for a in A}
    seed = None
    for a in A:
        seen, frontier = set(), {a}
        for _ in range(len(A) + 1):
            frontier = {c for b in frontier for c in first[b]}
            seen |= frontier
        if a in seen:
            seed = a
            break
    start = (e[seed], frozenset({(seed, (0,) * len(A))}))
    states, order, sigma = {start: 0}, [start], {}
    k = 0
    while k < len(order):
        g, S = order[k]
        tiles = set()
        for b, z in S:
            base = matvec(M, z)
            for u in theta[b]:
                pos = base
                for c in u:
                    tiles.add((c, pos))
                    pos = add(pos, e[c])
        top = matvec(M, g)
        zero = (0,) * len(A)
        ends = {zero, top}
        for c, pos in tiles:
            for p in (pos, add(pos, e[c])):
                if Decimal(0) < L(p) < L(top):
                    ends.add(p)
        ends = sorted(ends, key=L)
        word = []
        for v1, v2 in zip(ends, ends[1:]):
            S2 = frozenset((c, sub(pos, v1)) for c, pos in tiles
                           if L(pos) <= L(v1) and L(add(pos, e[c])) >= L(v2))
            h = (sub(v2, v1), S2)
            if h not in states:
                states[h] = len(order)
                order.append(h)
            word.append(states[h])
        sigma[k] = word
        k += 1
    return M, lam, ell, seed, order, sigma


def terminal_class(sigma):
    n = len(sigma)
    reach = []
    for s in range(n):
        seen, stack = {s}, [s]
        while stack:
            x = stack.pop()
            for y in sigma[x]:
                if y not in seen:
                    seen.add(y)
                    stack.append(y)
        reach.append(seen)
    comps = [s for s in range(n) if all(s in reach[t] for t in reach[s])]
    root = comps[0]
    comp = sorted(reach[root])
    # period by BFS levels
    level = {root: 0}
    queue = [root]
    for x in queue:
        for y in sigma[x]:
            if y not in level:
                level[y] = level[x] + 1
                queue.append(y)
    from math import gcd
    q = 0
    for x in comp:
        for y in sigma[x]:
            q = gcd(q, level[x] + 1 - level[y])
    q = abs(q) or 1
    H = sorted(x for x in comp if level[x] % q == 0)
    return comp, q, H


def power(sigma, q, H):
    tau = {}
    for h in H:
        w = [h]
        for _ in range(q):
            w = [y for x in w for y in sigma[x]]
        tau[h] = w
    return tau


def contracting_functionals(M):
    """Left eigenvectors (complex) for the eigenvalues of modulus < 1, by solving with numpy-free elimination."""
    n = len(M)
    # characteristic polynomial roots via companion power: use simple Durand-Kerner on det(xI - M)
    coeffs = charpoly(M)
    roots = durand_kerner(coeffs)
    out = []
    for r in roots:
        if abs(r) < 1:
            out.append((r, left_null([[complex(M[i][j]) - (r if i == j else 0) for j in range(n)] for i in range(n)])))
    return out


def charpoly(M):
    n = len(M)
    # Faddeev-LeVerrier with integers
    from fractions import Fraction
    I = [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    Mk = [[Fraction(0)] * n for _ in range(n)]
    c = [Fraction(1)]
    A = [[Fraction(M[i][j]) for j in range(n)] for i in range(n)]
    for k in range(1, n + 1):
        Mk = [[sum(A[i][t] * Mk[t][j] for t in range(n)) + (c[-1] * I[i][j]) for j in range(n)] for i in range(n)]
        AM = [[sum(A[i][t] * Mk[t][j] for t in range(n)) for j in range(n)] for i in range(n)]
        c.append(-sum(AM[i][i] for i in range(n)) / k)
    return [float(x) for x in c]


def durand_kerner(c):
    n = len(c) - 1
    roots = [complex(0.4, 0.9) ** k for k in range(n)]
    f = lambda x: sum(c[i] * x ** (n - i) for i in range(n + 1))
    for _ in range(2000):
        new = []
        for i, r in enumerate(roots):
            d = 1
            for j, s in enumerate(roots):
                if i != j:
                    d *= (r - s)
            new.append(r - f(r) / d)
        roots = new
    return roots


def left_null(B):
    n = len(B)
    # solve y B = 0 with y_0 = 1 (generic): transpose system
    T = [[B[j][i] for j in range(n)] for i in range(n)]
    # Gaussian elimination on T y = 0
    rows = [r[:] for r in T]
    piv = []
    r = 0
    for col in range(n):
        p = max(range(r, n), key=lambda i: abs(rows[i][col]), default=None)
        if p is None or abs(rows[p][col]) < 1e-9:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        for i in range(n):
            if i != r:
                f = rows[i][col] / rows[r][col]
                rows[i] = [a - f * b for a, b in zip(rows[i], rows[r])]
        piv.append(col)
        r += 1
    free = [c for c in range(n) if c not in piv][0]
    y = [0j] * n
    y[free] = 1
    for i, col in enumerate(piv):
        y[col] = -rows[i][free] / rows[i][col]
    return y


def random_prefixes(theta, A, M, depth, eligible):
    """Set of (letter, psi(prefix)) for prefixes followed by that letter in words of theta^depth(b), b eligible."""
    memo = {}
    Mp = [tuple(tuple(int(i == j) for j in range(len(A))) for i in range(len(A)))]

    def P(b, n):
        if (b, n) in memo:
            return memo[(b, n)]
        if n == 0:
            res = {(b, (0,) * len(A))}
        else:
            res = set()
            for u in theta[b]:
                pre = (0,) * len(A)
                for c in u:
                    shift = pre
                    for _ in range(n - 1):
                        shift = matvec(M, shift)
                    for (x, v) in P(c, n - 1):
                        res.add((x, add(shift, v)))
                    pre = add(pre, tuple(int(c == a) for a in A))
        memo[(b, n)] = res
        return res

    out = set()
    for b in eligible:
        out |= P(b, depth)
    return out


def run(name, theta, depth_random, depth_det):
    A = sorted(theta)
    M, lam, ell, seed, order, sigma = gap_substitution(theta, A)
    comp, q, H = terminal_class(sigma)
    tau = power(sigma, q, H)
    print(f"{name}: lambda={float(lam):.12f} seed={seed} gap states={len(order)} terminal class={len(comp)} q={q} |H|={len(H)}")
    Hset = set(H)
    assert all(set(w) <= Hset for w in tau.values())
    Ha = {a: [h for h in H if (a, (0,) * len(A)) in order[h][1]] for a in A}
    print(f"  H_a sizes: { {a: len(Ha[a]) for a in A} }")
    funcs = contracting_functionals(M)
    def proj(v):
        return tuple(sum(f[i] * v[i] for i in range(len(v))) for _, f in funcs)
    # deterministic subtiles mapped by F, via pi D psi_H(prefix)
    firstH = {h: tau[h][0] for h in H}
    periodic = [h for h in H if any(_iter(firstH, h, k) == h for k in range(1, len(H) + 1))]
    det = {a: [] for a in A}
    for j in periodic:
        w = [j]
        for _ in range(depth_det):
            w = [y for x in w for y in tau[x]]
        pos = (0,) * len(A)
        for h in w:
            for a in A:
                if h in Ha[a]:
                    det[a].append(proj(pos))
            pos = add(pos, order[h][0])
    elig = eventually_first({b: {u[0] for u in theta[b]} for b in A})
    ran = {a: [] for a in A}
    for (x, v) in random_prefixes(theta, A, M, depth_random, elig):
        ran[x].append(proj(v))
    for a in A:
        d = hausdorff(det[a], ran[a])
        print(f"  subtile {a}: {len(det[a])} deterministic points, {len(ran[a])} random points, Hausdorff distance {d:.3e}")
    return True


def eventually_first(f):
    """Letters that are first letters at infinitely many depths: those reachable from a cycle of f."""
    def reach(b):
        seen, stack = set(), [b]
        while stack:
            x = stack.pop()
            for y in f[x]:
                if y not in seen:
                    seen.add(y)
                    stack.append(y)
        return seen
    R = {b: reach(b) for b in f}
    on_cycle = [b for b in f if b in R[b]]
    return sorted({a for c in on_cycle for a in R[c]})


def _iter(f, h, k):
    x = h
    for _ in range(k):
        x = f[x]
    return x


def hausdorff(P, Q):
    def dist(p, q):
        return sum(abs(a - b) ** 2 for a, b in zip(p, q)) ** 0.5
    def directed(X, Y):
        return max(min(dist(x, y) for y in Y) for x in X)
    return max(directed(P, Q), directed(Q, P))


if __name__ == "__main__":
    run("random Fibonacci", {"1": ["12", "21"], "2": ["1"]}, 14, 10)
    run("random tribonacci", {"1": ["12", "21"], "2": ["13"], "3": ["1"]}, 9, 6)
    print("done")
