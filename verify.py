#!/usr/bin/env python3
"""Exact finite checks for the mixed-norm threshold. Run with python3 -IB.

Only the standard library is needed. The input geometry is tested on two
small arrays, and the centering and cancellation calculations on a complete
2 x 4 Boolean cube. All expectations are cleared of denominators. These
examples do not prove an asymptotic estimate, the Fourier argument for real
exponents, or any assertion about infinite-dimensional embeddings.
"""

from itertools import product
from math import prod
from statistics import median_low


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def geometry(k, d):
    # XOR cancels the base point x. Work with p-th powers before scaling
    # bits by k^(-1/r). Each row contributes Hamming weight to power p/r.
    rows = [(2**k - 1) << (i * k) for i in range(d)]
    symbols = list(product(range(k), repeat=d))
    flips = [sum(1 << (i*k + j) for i, j in enumerate(t)) for t in symbols]
    edges = [[b for b, t in enumerate(symbols) if all(x != y for x, y in zip(s, t))]
             for s in symbols]
    degree = (k - 1)**d
    require(all(len(e) == degree for e in edges), "out-degree")
    require(all(sum(b in e for e in edges) == degree for b in range(k**d)), "marginal")
    for p, r in [(2, 1), (3, 1), (4, 2)]:
        a = p // r
        power = lambda x: sum((x & row).bit_count()**a for row in rows)
        require(max(power(u ^ v) for u in flips for v in flips) == d * 2**a,
                "cluster diameter")
        for row in rows:
            expected = (k - 2)**a + (d - 1) * 2**a
            cross = {power(u ^ row ^ flips[b]) for i, u in enumerate(flips) for b in edges[i]}
            require(cross == {expected}, "single cross distance with exclusion")
            require({power(u ^ row ^ u) for u in flips} == {k**a}, "same symbol")
            # Negative control. Independent choices need not be on one sphere.
            require(len({power(u ^ row ^ v) for u in flips for v in flips}) > 1,
                    "independent symbols should have several cross distances")
    return symbols, flips, edges, rows


def spectrum(k, symbols, edges):
    # Products of 1 and e_j - e_0 form a full basis. With m nonconstant
    # factors the normalized exclusion transition has eigenvalue (-1/(k-1))^m.
    for mode in symbols:
        m = sum(j != 0 for j in mode)
        f = [prod(1 if j == 0 else (v == j) - (v == 0)
                  for v, j in zip(t, mode)) for t in symbols]
        for i, e in enumerate(edges):
            require(sum(f[j] for j in e) * (1-k)**m == len(e) * f[i],
                    "exclusion eigenvalue")


def cubes(k, d, symbols, flips, edges, rows):
    n, degree = len(symbols), len(edges[0])
    cube = range(2**(k*d))
    # A translated, nonadditive scalar output. Large translations must cancel.
    g = [10**12 + (x*x + 17*x + 13*x.bit_count()) % 41 for x in cube]
    values = [[g[x ^ mask] for mask in flips] for x in cube]
    h = list(map(sum, values))  # n times the cluster mean
    centered = [[n*z - h[x] for z in values[x]] for x in cube]
    pairs = [[3 << (i*k+j) for j in range(0, k, 2)] for i in range(d)]
    slots = [[tuple(t for t, s in enumerate(symbols) if s[i] == j)
              for j in range(k)] for i in range(d)]
    strict = 0
    for x, u in enumerate(centered):
        require(sum(u) == 0, "centering")
        radius = n * (max(values[x]) - min(values[x]))
        require(max(map(abs, u)) <= radius, "centered radius")
        delta = {}
        for i in range(d):
            for j in range(k):
                y = x ^ pairs[i][j//2]
                left = [values[x][t] for t in slots[i][j]]
                right = [values[y][t] for t in slots[i][j ^ 1]]
                require(left == right, "conditional laws across paired flips")
                delta[i, j] = k*sum(left) - h[x]
        residual = sum((z - sum(delta[i, j] for i, j in enumerate(s)))**2
                       for z, s in zip(u, symbols))
        energy = sum(a*a for a in delta.values())
        require(n * energy == k * (sum(z*z for z in u) - residual), "Bessel identity")
        strict += residual > 0
        # The q=3 Bessel moment bound, and the finite L3 interpolation bound
        # obtained from the L2 spectral estimate and ||T - mean||_infty <= 2.
        a = sum(abs(z)**3 for z in u)
        require(n*n*energy**3 <= k**3*a*a, "third moment")
        b = sum(abs(sum(u[j] for j in e))**3 for e in edges)
        require((k-1)**2 * b <= 2 * degree**3 * a, "centered transition")
    require(strict > 0 and min(h) != max(h), "nontrivial projections")
    for row, masks in zip(rows, pairs):
        for x in cube:
            if any(x & (m & -m) for m in masks):
                continue  # one representative per orbit
            orbit = [x ^ sum(s) for s in product(*[(0, m) for m in masks])]
            median = median_low([h[y] for y in orbit])
            # q=4 gives an exact signed square with no irrational powers.
            z = {y: (h[y]-median)*abs(h[y]-median) for y in orbit}
            size = len(orbit)
            total = size * sum(v*v for v in z.values())
            variance = total - sum(z.values())**2
            edge = sum((z[y]-z[y ^ m])**2 for m in masks for y in orbit)
            opposite = sum((z[y]-z[y ^ row])**2 for y in orbit)
            require(total <= 2*variance, "median variance")
            require(size*opposite <= 4*variance <= size*edge, "orbit Poincare")
    return centered


def cancellation(k, centered, rows, edges):
    # q=3. For equally sized centered lists u,v set H(t) to the difference
    # of their sums of (z-t)_+. It vanishes off the joint range. Twice
    # integrating by parts gives AA+BB-2AB = 12 integral H(t)^2 dt for
    # unnormalized sums of cubed distances. Integrate its linear pieces.
    def distance(u, v):
        return sum(abs(a-b)**3 for a in u for b in v)

    within = [distance(u, u) for u in centered]
    n, degree = len(edges), len(edges[0])
    strict = changed = 0
    for row in rows:
        for x, u in enumerate(centered):
            y = x ^ row
            v = centered[y]
            support = sorted(set(u + v))
            height = [sum(max(0, z-t) for z in u) - sum(max(0, z-t) for z in v)
                      for t in support]
            integral = 4*sum((b-a)*(l*l + l*r + r*r)
                             for a, b, l, r in zip(support, support[1:], height, height[1:]))
            independent = distance(u, v)
            require(within[x] + within[y] - 2*independent == integral, "cubic cancellation")
            strict += integral > 0
            # Pure powers cancel when passing from independent to excluded
            # symbols. The two couplings have the same uniform marginals.
            coupled = sum(abs(u[i]-v[j])**3 for i, e in enumerate(edges) for j in e)
            kernel = sum(abs(u[i]-v[j])**3 - abs(u[i])**3 - abs(v[j])**3
                         for i, e in enumerate(edges) for j in e)
            pure = sum(abs(z)**3 for z in u + v)
            require(coupled == kernel + degree*pure, "pure-power cancellation")
            # At q=3 add 3ab(|a|+|b|) to the kernel to obtain a positive
            # kernel with diagonal 4|a|^3. The added term has independent
            # mean zero. Check the squared spectral covariance estimate.
            linear = sum(u[i]*v[j]*(abs(u[i])+abs(v[j]))
                         for i, e in enumerate(edges) for j in e)
            correction = n*(kernel + 3*linear) - degree*(independent - n*pure)
            energies = sum(abs(z)**3 for z in u) * sum(abs(z)**3 for z in v)
            require(((k-1)*correction)**2 <= 16*n*n*degree**2*energies,
                    "positive-kernel covariance")
            changed += n*coupled != degree*independent
    require(strict > 0 and changed > 0, "nontrivial cubic examples")
    # Negative controls for different hypotheses.
    require(2*distance([1], [-1]) > distance([1], [1]) + distance([-1], [-1]),
            "uncentered independent comparison must fail here")
    # Two paired samples versus four independent samples.
    require(2*sum(abs(a-b)**3 for a, b in zip([-1, 1], [1, -1]))
            > distance([-1, 1], [-1, 1]), "adversarial coupling must increase the mean")
    return strict, changed


if __name__ == "__main__":
    symbols6, _, edges6, _ = geometry(6, 2)
    spectrum(6, symbols6, edges6)
    symbols, flips, edges, rows = geometry(4, 2)
    spectrum(4, symbols, edges)
    centered = cubes(4, 2, symbols, flips, edges, rows)
    strict, changed = cancellation(4, centered, rows, edges)
    print("PASS  Geometry and transition spectra at k=4,6 and d=2")
    print(f"PASS  {len(centered)} Boolean arrays and {len(centered)*len(rows)} row complements")
    print(f"PASS  {strict} strict cubic comparisons and {changed} nonzero coupling corrections")
    print("PASS  Independent-symbol, missing-centering and adverse-coupling controls")
