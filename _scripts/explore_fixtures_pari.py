#!/usr/bin/env python3
"""explore_fixtures_pari.py: test curves for the Local exploration page, with PARI instead
of SageMath. A port of write_fixtures() in _scripts/sage/explore_data.sage, for when Sage is
not at hand (needs cypari2: pip install cypari2).

    python3 _scripts/explore_fixtures_pari.py --check        # recompute the stored cases, compare
    python3 _scripts/explore_fixtures_pari.py 8191 524287    # add (or replace) these primes

It writes _tests/fixtures/explore.json in the same format, keeping the cases already there.
The method is the Sage script's: for a supersingular curve E over F_{p^2} with Frobenius
+-p, every subgroup of order l is defined over F_{p^2}; its kernel polynomial is read off
the factorisation of the l-division polynomial, and the neighbours are the j-invariants of E/K (Velu, through PARI's ellisogeny). No modular
polynomials are used, so the tests still compare two methods.
"""
import json
import sys
from collections import Counter
from pathlib import Path

import cypari2

pari = cypari2.Pari()
factors = pari("(f) -> factor(f)[, 1]~")    # the irreducible factors, as a vector
pari.allocatemem(2 * 10**9)
ROOT = Path(__file__).resolve().parent.parent
FIXTURES = ROOT / "_tests" / "fixtures" / "explore.json"
ELLS = [2, 3, 5, 7]
CM_J = [(-3, 0), (-4, 1728), (-7, -3375), (-8, 8000), (-11, -32768), (-19, -884736),
        (-43, -884736000), (-67, -147197952000), (-163, -262537412640768000)]


class Field:
    """F_{p^2} = F_p[s]/(s^2 - d), d as in assets/js/ssgraph.js."""

    def __init__(self, p):
        self.p = p
        if p % 4 == 3:
            self.d = p - 1
        else:
            self.d = next(d for d in range(2, 1000) if pari.kronecker(d, p) == -1)
        self.s = pari(f"ffgen(Mod(1,{p})*(s^2-{self.d}),'s)")
        self.one = self.s ** 0

    def el(self, a, b=0):
        return a * self.one + b * self.s

    def enc(self, x):
        pol = pari("(z)->z.pol")(x)
        return [str(pari.polcoef(pol, 0, "s") % self.p), str(pari.polcoef(pol, 1, "s") % self.p)]


def curve(F, j):
    """A short Weierstrass curve with this j-invariant and p^2 + 1 -+ 2p points."""
    p = F.p
    if j == F.el(0):
        E = pari.ellinit([0, 0, 0, 0, F.one])
    elif j == F.el(1728):
        E = pari.ellinit([0, 0, 0, F.one, 0])
    else:
        c = 1728 - j
        E = pari.ellinit([0, 0, 0, 3 * j * c, 2 * j * c * c])
    assert E.j() == j
    if pari.ellcard(E) not in ((p + 1) ** 2, (p - 1) ** 2):
        E = pari.ellinit(pari.elltwist(E))
        assert E.j() == j
    assert pari.ellcard(E) in ((p + 1) ** 2, (p - 1) ** 2), (p, j)
    return E


def neighbours(F, j, l):
    E = curve(F, j)
    x = pari("'x")
    if l == 2:
        fac = factors((x ** 3 + E[3] * x + E[4]) * F.one)
        assert all(pari.poldegree(g) == 1 for g in fac), "2-torsion not rational"
        kernels = [g / pari.polcoef(g, 1) for g in fac]
    else:
        # every subgroup of order l is rational, its points need not be: the kernel
        # polynomial of the subgroup through a root t of a factor g is the product of the
        # minimal polynomials of x(kP) = m_k(t), k = 1, ..., (l - 1)/2, over F_{p^2}
        left = {str(g): g for g in factors(pari.elldivpol(E, l) * F.one)}
        xn = [pari.ellxn(E, k) for k in range(2, (l - 1) // 2 + 1)]
        minpoly = pari("(g, num, den) -> minpoly(Mod(num, g) / Mod(den, g))")
        kernels = []
        while left:
            g = next(iter(left.values()))
            parts = {str(g): g}
            for num, den in xn:
                h = minpoly(g, num, den)
                parts[str(h)] = h
            assert parts.keys() <= left.keys(), (F.p, j, l)
            ker = F.one
            for h in parts.values():
                ker *= h
            assert pari.poldegree(ker) == (l - 1) // 2, (F.p, j, l)
            for key in parts:
                del left[key]
            kernels.append(ker)
    assert len(kernels) == l + 1, (F.p, j, l, len(kernels))
    out = Counter()
    for ker in kernels:
        E2 = pari.ellinit(pari.ellisogeny(E, ker, 1))
        out[tuple(F.enc(E2.j()))] += 1
    return out


def case(p):
    assert pari.isprime(p)
    F = Field(p)
    j0 = F.el(next(j for D, j in CM_J if pari.kronecker(D, p) != 1))
    js, seen = [j0], {tuple(F.enc(j0))}
    while len(js) < 4:
        nxt = [t for t in sorted(neighbours(F, js[-1], 2), key=lambda t: (int(t[1]), int(t[0])))
               if t not in seen]
        if not nxt:
            break
        js.append(F.el(int(nxt[0][0]), int(nxt[0][1])))
        seen.add(nxt[0])
    vertices = []
    for j in js:
        nb = {}
        for l in ELLS:
            if l == p:
                continue
            nb[str(l)] = sorted(list(t) + [m] for t, m in neighbours(F, j, l).items())
        vertices.append({"j": F.enc(j), "neighbours": nb})
    return {"p": str(p), "d": str(F.d), "start": F.enc(j0), "vertices": vertices}


def main():
    data = json.loads(FIXTURES.read_text())
    assert data["ells"] == ELLS
    if "--check" in sys.argv:
        for c in data["cases"]:
            if int(c["p"]) > 2 ** 64:
                continue                       # slow; the small cases check the port
            p = int(c["p"])
            F = Field(p)
            assert str(F.d) == c["d"] and F.enc(F.el(int(c["start"][0]))) == c["start"]
            for v in c["vertices"]:
                j = F.el(int(v["j"][0]), int(v["j"][1]))
                for l, want in v["neighbours"].items():
                    got = sorted(list(t) + [m] for t, m in neighbours(F, j, int(l)).items())
                    assert got == sorted(want), (p, v["j"], l, got, want)
            print(f"p = {p}: agrees with the stored case", flush=True)
        return
    primes = [int(a) for a in sys.argv[1:]]
    cases = {c["p"]: c for c in data["cases"]}
    for p in primes:
        cases[str(p)] = case(p)
        print(f"fixtures: p = {p} done", flush=True)
    data["cases"] = sorted(cases.values(), key=lambda c: int(c["p"]))
    FIXTURES.write_text(json.dumps(data, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
