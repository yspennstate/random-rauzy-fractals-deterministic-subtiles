#!/usr/bin/env python3
"""Checks for the example section, using gap_substitution.py (same folder). For random Fibonacci and random
tribonacci it prints the gap substitution's size, the period q, the sets H_a, checks DN = M^q D exactly, and compares
F(union of the subtiles R_{tau,h}, h in H_a) with R_{theta,a}, both approximated by prefix points, in the Hausdorff
distance at two depths. A control pairs each deterministic union with the random subtile of a different letter.
Python 3, standard library."""

from gap_substitution import (gap_substitution, terminal_class, power, contracting_functionals, random_prefixes,
                              eventually_first, _iter, hausdorff, matvec, add, charpoly)


def build(theta):
    A = sorted(theta)
    M, lam, ell, seed, order, sigma = gap_substitution(theta, A)
    comp, q, H = terminal_class(sigma)
    tau = power(sigma, q, H)
    Ha = {a: [h for h in H if (a, (0,) * len(A)) in order[h][1]] for a in A}
    # DN = M^q D: the vectors of the letters of tau(h) add up to M^q g_h
    bad = 0
    for h in H:
        lhs = (0,) * len(A)
        for x in tau[h]:
            lhs = add(lhs, order[x][0])
        rhs = order[h][0]
        for _ in range(q):
            rhs = matvec(M, rhs)
        bad += lhs != rhs
    Hidx = {h: i for i, h in enumerate(H)}
    N = [[0] * len(H) for _ in H]
    for h in H:
        for x in tau[h]:
            N[Hidx[x]][Hidx[h]] += 1
    return A, M, lam, seed, order, sigma, comp, q, H, tau, Ha, bad, N


def points(theta, A, M, order, H, tau, Ha, depth_random, depth_det):
    funcs = contracting_functionals(M)

    def proj(v):
        return tuple(sum(f[i] * v[i] for i in range(len(v))) for _, f in funcs)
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
    return det, ran, len(periodic)


def main():
    cases = [("random Fibonacci", {"1": ["12", "21"], "2": ["1"]}, [(10, 6), (14, 9)]),
             ("random tribonacci", {"1": ["12", "21"], "2": ["13"], "3": ["1"]}, [(7, 4), (9, 6)])]
    for name, theta, depths in cases:
        A, M, lam, seed, order, sigma, comp, q, H, tau, Ha, bad, N = build(theta)
        print(f"{name}: lambda={float(lam):.12f} seed={seed} gap states={len(order)} terminal class={len(comp)} "
              f"q={q} |H|={len(H)}")
        print(f"  H_a sizes: { {a: len(Ha[a]) for a in A} }; every letter of H in some H_a: "
              f"{all(any(h in Ha[a] for a in A) for h in H)}")
        print(f"  DN = M^q D fails for {bad} of {len(H)} letters")
        if len(H) <= 10:
            lab = {h: str(i + 1) for i, h in enumerate(H)}
            for h in H:
                g, S = order[h]
                pairs = sorted((b, z) for b, z in S)
                print(f"  letter {lab[h]}: g = {g}, pairs (b, z) = {pairs}, tau = {''.join(lab[x] for x in tau[h])}")
            print(f"  H_a: { {a: [lab[h] for h in Ha[a]] for a in A} }")
        if len(H) <= 40:
            cp = charpoly(N)
            print(f"  characteristic polynomial of N, coefficients (highest first): {[round(c) for c in cp]}")
        for dr, dd in depths:
            det, ran, nper = points(theta, A, M, order, H, tau, Ha, dr, dd)
            for a in A:
                d = hausdorff(det[a], ran[a])
                other = [hausdorff(det[a], ran[b]) for b in A if b != a]
                print(f"  depth random {dr}, deterministic {dd}: subtile {a}: {len(det[a])} / {len(ran[a])} points, "
                      f"Hausdorff distance {d:.3e}; control against the other subtiles: "
                      f"{', '.join(f'{x:.3e}' for x in other)}")
    print("done")


if __name__ == "__main__":
    main()
