# explore_data.sage: the data behind the Local exploration page (animations/explore.qmd).
#
#   sage _scripts/sage/explore_data.sage
#
# Writes, from the repository root (SageMath 10.3 or later):
#
#   assets/js/modpoly.js           the classical modular polynomials Phi_l(X, Y), l = 2, 3,
#                                  5, 7, over Z, as a JavaScript module. The page finds the
#                                  l-isogenous curves of E as the roots of Phi_l(j(E), Y).
#   _tests/fixtures/explore.json   neighbours of supersingular curves, for the tests of
#                                  assets/js/ssgraph.js (_tests/explore.test.mjs).
#
# The fixtures do not use modular polynomials. For a supersingular curve E over F_{p^2}
# with Frobenius +-p, every subgroup of order l is rational, and the neighbours are the
# j-invariants of E/K over the l + 1 kernels K, which are read off the factorisation of the
# l-division polynomial; E/K is computed from the kernel polynomial (Kohel's formulas).
# So the tests compare two methods.
#
# F_{p^2} is F_p[s]/(s^2 - d), with d = -1 (written p - 1) when p = 3 mod 4 and otherwise
# the smallest positive integer that is not a square mod p, as in assets/js/ssgraph.js; an
# element a + b s is written ["a", "b"].

import json
import os
from collections import Counter

ROOT = os.getcwd()
ELLS = [2, 3, 5, 7]
CM_J = [(-3, 0), (-4, 1728), (-7, -3375), (-8, 8000), (-11, -32768), (-19, -884736),
        (-43, -884736000), (-67, -147197952000), (-163, -262537412640768000)]
# The primes offered in the page's menu (see PRESETS in assets/js/explore.js), and small
# primes where j = 0 or 1728 is supersingular, to test loops and multiple edges.
PRIMES = [101, 431, 1009, 2^13 - 1, 2^16 + 1, 2^19 - 1, 10^6 + 3, 2^20 - 3, 2^20 + 7, 2^31 - 1, 2^61 - 1, 2^127 - 1, 2^255 - 19]


def write_modpoly():
    R = PolynomialRing(ZZ, ["X", "Y"])
    lines = ["// The classical modular polynomials Phi_l(X, Y) for l = 2, 3, 5, 7, over Z.",
             "// Written by _scripts/sage/explore_data.sage (from PARI's polmodular); do not edit.",
             "// Each entry [i, k, c] is the term c X^i Y^k with i >= k; Phi_l is symmetric, so",
             "// the term c X^k Y^i is there too when i > k.",
             "export const MODPOLY = {"]
    for l in ELLS:
        P = R(pari.polmodular(l).sage({"x": R.gen(0), "y": R.gen(1)}))
        assert P(R.gen(1), R.gen(0)) == P and P.degree(R.gen(0)) == l + 1
        terms = sorted((e[0], e[1], c) for e, c in P.dict().items() if e[0] >= e[1])
        lines.append("  %d: [" % l)
        lines += ['    [%d, %d, "%s"],' % t for t in terms]
        lines.append("  ],")
    lines.append("};")
    with open(os.path.join(ROOT, "assets", "js", "modpoly.js"), "w") as f:
        f.write("\n".join(lines) + "\n")


def field(p):
    d = p - 1 if p % 4 == 3 else next(d for d in range(2, 1000) if kronecker(d, p) == -1)
    x = polygen(GF(p))
    return GF(p^2, "s", modulus=x^2 - d), d


def curve(F, j):
    """A curve over F = F_{p^2} with this supersingular j-invariant and Frobenius +-p."""
    p = F.characteristic()
    if j == 0:
        E = EllipticCurve(F, [0, 1])          # supersingular over F_p when p = 2 mod 3
    elif j == 1728:
        E = EllipticCurve(F, [1, 0])          # supersingular over F_p when p = 3 mod 4
    else:
        E = EllipticCurve(F, j=j)
    assert E.j_invariant() == j and E.order() in ((p + 1)^2, (p - 1)^2), (p, j)
    return E


def neighbours(F, j, l):
    """The j-invariants of E/K over the l + 1 subgroups K of order l of E, with
    multiplicity. Frobenius is the scalar +-p, so every K is rational and its kernel
    polynomial (of degree 1 for l = 2, (l - 1)/2 otherwise) is a product of irreducible
    factors of the l-division polynomial: for a root t of one factor g, the others are the
    minimal polynomials of x(kP) = m_k(t), k = 2, ..., (l - 1)/2, computed in F[x]/(g)."""
    E = curve(F, j)
    R = PolynomialRing(F, "x")
    factors = {g for g, _ in R(E.division_polynomial(l)).factor()}
    mult = [E.multiplication_by_m(k, x_only=True) for k in range(2, (l - 1) // 2 + 1)]
    out = Counter()
    kernels = 0
    while factors:
        g = next(iter(factors))
        Q = R.quotient(g, "t")
        t = Q.gen()
        parts = {g}
        if g.degree() == 1:
            t0 = -g[0] / g[1]
            parts |= {R.gen() - m(t0) for m in mult}
        else:
            for m in mult:                 # m(t) in F[x]/(g), the inverse by the Euclidean algorithm
                one, u, _ = R(m.denominator()).xgcd(g)
                assert one == 1
                parts.add(Q(R(m.numerator()) * u).minpoly())
        kernel = prod(parts)
        assert parts <= factors and kernel.degree() == max(1, (l - 1) // 2), (F.characteristic(), j, l)
        factors -= parts
        # check=False: Sage's own test of a kernel polynomial fails for p > 2^29 (it calls
        # Singular); the kernel is a subgroup by construction.
        out[E.isogeny(kernel, check=False).codomain().j_invariant()] += 1
        kernels += 1
    assert kernels == l + 1
    return out


def enc(a):
    c = a.polynomial().list() + [0, 0]
    return [str(c[0]), str(c[1])]


def write_fixtures():
    cases = []
    for p in PRIMES:
        assert is_prime(p)
        F, d = field(p)
        j0 = F(next(j for D, j in CM_J if kronecker(D, p) != 1))
        # the start, then three more vertices along a path of 2-isogenies
        js, seen = [j0], {j0}
        while len(js) < 4:
            nxt = [t for t in sorted(neighbours(F, js[-1], 2)) if t not in seen]
            if not nxt:
                break
            js.append(nxt[0])
            seen.add(nxt[0])
        vertices = []
        for j in js:
            nb = {}
            for l in ELLS:
                if l == p:
                    continue
                c = neighbours(F, j, l)
                nb[str(l)] = sorted(enc(t) + [int(m)] for t, m in c.items())
            vertices.append({"j": enc(j), "neighbours": nb})
        cases.append({"p": str(p), "d": str(d), "start": enc(j0), "vertices": vertices})
        print("fixtures: p = %s done" % p, flush=True)
    os.makedirs(os.path.join(ROOT, "_tests", "fixtures"), exist_ok=True)
    with open(os.path.join(ROOT, "_tests", "fixtures", "explore.json"), "w") as f:
        f.write(json.dumps({"ells": [int(l) for l in ELLS], "cases": cases}, separators=(",", ":")) + "\n")


write_modpoly()
write_fixtures()
