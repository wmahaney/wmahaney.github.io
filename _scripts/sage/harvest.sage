# harvest.sage: compute raw Hecke spectra with SageMath, to make the site's data stores larger.
#
# Sage does the computer algebra; _scripts/harvest_import.py checks what it wrote and merges
# it into the JSON files the pages read. Nothing here writes JSON.
#
#   store      what it computes                                        feeds
#   planar     T_2 on S_2(N, chi) for every even chi mod N, N prime    limits/planar.json
#   quadratic  T_2 on S_2(N, (./N)), N prime = 5 mod 8                 limits/quadratic.json
#   weight     T_l on S_k(SL_2(Z)), l = 2, 3, 5                        limits/weight.json
#   spectra    Brandt matrices B(2), B(3), B(5) of G_p(l)              isogeny/spectra.json
#   diagonal   Brandt matrices B(2), B(l), l largest prime <= (log p)^2    limits/diagonal.json
#
# Run from the repository root (SageMath 10.3 or later), for example
#
#   sage _scripts/sage/harvest.sage store=planar,quadratic out=harvest.txt
#   sage _scripts/sage/harvest.sage store=planar planarN=769,1009 jobs=4 out=planar.txt
#   python3 _scripts/harvest_import.py harvest.txt planar.txt
#
# Options, all optional, written name=value (Sage's launcher keeps --options for itself):
#   store      comma-separated stores (default: all five)
#   out        output file, appended to (default harvest.txt)
#   planarN    primes N for planar          quadN      primes N = 5 mod 8 for quadratic
#   weightK    weights k for weight         weightL    primes l for weight (default 2,3,5)
#   spectraP   primes p for spectra         diagonalP  primes p for diagonal
#   prec       decimal digits for the roots (default 40)
#   jobs       number of processes (default 1); items are independent of each other
#   paristack  the most memory PARI's stack may grow to, in bytes, per process (default 8e9)
# Lists are comma-separated integers. The defaults (DEFAULTS below) continue the current data.
#
# The output file is appended to, one item at a time, so a run can be done in pieces. An
# item that fails is reported and the run goes on; the exit status is then nonzero.
#
# Output: one line per record, fields separated by spaces; lines starting with # are
# comments. Numbers are printed with 12 significant digits.
#   planar N o k d Re(chi(2)) Im(chi(2)) Re(l_1) Im(l_1) ... Re(l_d) Im(l_d)
#       one line per even character chi = the k-th conjugate of the orbit representative
#       of order o: the eigenvalues l_i of T_2 on S_2(N, chi), not normalised
#   quadratic N d y_1 ... y_d          y = lambda/(i sqrt 2)
#   weight l k d x_1 ... x_d           x = lambda / l^((k-1)/2)
#   brandt p l n i j,v j,v ...         row i of the Brandt matrix B(l): its nonzero entries
#       v = B(l)[i, j] = the number of subgroups K of order l of E_i with E_i/K = E_j;
#       one line per row, n rows
#
# Method notes.
#  * Characters: the even characters of order o (o | (N-1)/2) form one Galois orbit. For
#    each o one representative eps with values in Q(zeta_o) is used; the characteristic
#    polynomial of T_2 on ModularSymbols(eps, 2, sign=1).cuspidal_subspace() is computed
#    exactly over Q(zeta_o) and mapped into C by zeta_o -> exp(2 pi i k/o) for each k prime
#    to o, which gives the spectrum for each character in the orbit. Its roots are found
#    numerically, to prec digits.
#  * Repeated eigenvalues: polynomials go through an exact squarefree decomposition before
#    roots are taken, so multiplicities are exact.
#  * Real spectra (quadratic, weight): the roots are isolated exactly (Sage's real_roots,
#    interval arithmetic on the Bernstein basis), so none is missed or counted twice.
#  * Level one: T_l acts on q-expansions of the Victor Miller basis of S_k(SL_2(Z)), which
#    gives an integer matrix; its characteristic polynomial is exact. (For k = 12 the
#    eigenvalue must be tau(l); the importer checks the dimensions and the Deligne bound.)
#  * Brandt matrices: the supersingular j-invariants in F_{p^2} are found by a breadth-first
#    search with Phi_2 from one CM j-invariant, and B(l)[i, j] is the multiplicity of j_j as
#    a root of Phi_l(j_i, Y). This is the method of _scripts/limit_laws.py, with Sage's
#    classical_modular_polynomial and root finding in place of PARI's.

import argparse
import sys
import time

from sage.rings.polynomial.real_roots import real_roots
from sage.version import version as SAGE_VERSION
from sage.schemes.elliptic_curves.mod_poly import classical_modular_polynomial
from sage.modular.modform.vm_basis import victor_miller_basis


def geometric_primes(lo, hi, count, r, m):
    """Primes near a geometric progression from lo to hi, count of them, each = r mod m."""
    out = []
    for t in range(count):
        x = round(exp(log(RR(lo)) + t * (log(RR(hi)) - log(RR(lo))) / (count - 1)))
        q = next_prime(x - 1)
        while q % m != r:
            q = next_prime(q)
        if not out or q > out[-1]:
            out.append(int(q))
    return out


# The defaults continue the current data (see the lists in _scripts/limit_laws.py and
# _scripts/isogeny_graphs.py). Timings on one core are in the README.
DEFAULTS = {
    "planarN": [701, 757, 769, 811, 883, 937, 1009],
    "quadN": geometric_primes(4000, 20000, 12, 5, 8),
    "weightK": list(range(984, 2401, 48)),
    "weightL": [2, 3, 5],
    "spectraP": geometric_primes(50000, 100000, 12, 1, 2),
    "diagonalP": geometric_primes(20000, 100000, 16, 1, 2),
}


def num(x):
    return "%.12g" % float(x)


# ---- roots ------------------------------------------------------------------------------

def embed(a, z, cyc):
    """An element a of Q or of Q(zeta_o) in C, by zeta_o -> z (cyc: a.list() gives the
    coordinates in the power basis of zeta_o)."""
    C = z.parent()
    if not cyc:
        return C(a)
    return sum(C(c) * z ** i for i, c in enumerate(a.list()))


def complex_roots(P, z, cyc):
    """The roots in C, with multiplicity, of the image of P under embed."""
    C = z.parent()
    out = []
    for f, m in P.squarefree_decomposition():
        g = PolynomialRing(C, "x")([embed(a, z, cyc) for a in f.list()])
        rts = g.roots(multiplicities=False)
        if len(rts) != g.degree():
            raise RuntimeError("complex_roots: %d roots of a polynomial of degree %d" % (len(rts), g.degree()))
        out += rts * m
    return out


def real_roots_exact(P, digits):
    """The real roots of P in Q[x], with multiplicity, as elements of a RealField good to
    the given number of digits after the point. Exact isolation: no root is missed."""
    bits = int(digits * 3.33) + 10
    R = RealField(bits + 64)
    out = []
    for f, m in P.squarefree_decomposition():
        if f.degree() == 0:
            continue
        for (lo, hi), mult in real_roots(f, max_diameter=QQ(2) ** (-bits), skip_squarefree=True):
            out += [(R(lo) + R(hi)) / 2] * (m * mult)
    return out


# ---- planar -------------------------------------------------------------------------------

def planar(N, prec):
    t0 = time.time()
    bits = int(prec * 3.33) + 10
    C = ComplexField(bits)
    h = (N - 1) // 2
    lines, total = [], 0
    for o in divisors(h):
        cyc = o > 2
        K = CyclotomicField(o) if cyc else QQ
        reps = [e for e in DirichletGroup(N, K) if e.order() == o and e(-1) == 1]
        if not reps:
            raise RuntimeError("no even character of order %d mod %d" % (o, N))
        eps = reps[0]
        S = ModularSymbols(eps, 2, sign=1).cuspidal_subspace()
        d = S.dimension()
        if d == 0:
            continue
        P = S.hecke_polynomial(2)
        for k in [k for k in range(1, max(o, 1) + 1) if gcd(k, o) == 1]:
            z = C(0, 2 * pi * k / o).exp()
            lam = complex_roots(P, z, cyc)
            if len(lam) != d:
                raise RuntimeError("planar: wrong number of roots at N = %d, o = %d" % (N, o))
            c = embed(eps(2), z, cyc)
            fields = [N, o, k, d, num(c.real()), num(c.imag())]
            for x in lam:
                fields += [num(x.real()), num(x.imag())]
            lines.append("planar " + " ".join(map(str, fields)))
            total += d
    if total != (N - 5) * (N - 7) // 24:
        raise RuntimeError("planar: dimensions do not add up to the genus at N = %d" % N)
    return lines, "planar N = %d: %d eigenvalues, %.0f s" % (N, total, time.time() - t0)


# ---- quadratic ------------------------------------------------------------------------------

def quadratic(N, prec):
    t0 = time.time()
    if N % 8 != 5 or not is_prime(N):
        raise RuntimeError("quadratic: N must be a prime = 5 mod 8, not %d" % N)
    eps = [e for e in DirichletGroup(N, QQ) if e.order() == 2][0]
    if eps(2) != -1:
        raise RuntimeError("quadratic: chi(2) is not -1 at N = %d" % N)
    S = ModularSymbols(eps, 2, sign=1).cuspidal_subspace()
    d = S.dimension()
    c = S.hecke_polynomial(2).list()                  # over Q; its roots are +-i a, a real
    m0 = min(i for i, a in enumerate(c) if a != 0)
    if any(a != 0 for i, a in enumerate(c) if (i - m0) % 2):
        raise RuntimeError("quadratic: the Hecke polynomial is not x^m Q(x^2) at N = %d" % N)
    Q = PolynomialRing(QQ, "u")(c[m0::2])             # roots u = lambda^2 = -a^2
    us = real_roots_exact(Q, prec)
    ys = [0] * m0
    for u in us:
        if u > 0:
            raise RuntimeError("quadratic: a positive root of Q at N = %d" % N)
        y = (-u / 2).sqrt()                           # lambda = +-i a, y = a / sqrt 2
        ys += [y, -y]
    if len(ys) != d:
        raise RuntimeError("quadratic: wrong number of roots at N = %d" % N)
    line = "quadratic " + " ".join([str(N), str(d)] + [num(y) for y in ys])
    return [line], "quadratic N = %d: dim %d, %.0f s" % (N, d, time.time() - t0)


# ---- weight ---------------------------------------------------------------------------------

def weight(l, k, prec):
    t0 = time.time()
    d = 0 if k % 2 or k < 12 else k // 12 - (1 if k % 12 == 2 else 0)
    if d == 0:
        return [], "weight l = %d, k = %d: dim 0" % (l, k)
    # The Victor Miller basis is f_i = q^i + O(q^(d+1)), i = 1, ..., d, so the coordinates
    # of a cusp form are its coefficients of q, ..., q^d, and row i of T_l is
    # a_m(T_l f_i) = a_(lm)(f_i) + l^(k-1) a_(m/l)(f_i), m = 1, ..., d.
    B = victor_miller_basis(k, prec=l * d + 1, cusp_only=True)
    T = matrix(ZZ, d, d, [[f[l * m] + (l ** (k - 1) * f[m // l] if m % l == 0 else 0)
                           for m in range(1, d + 1)] for f in B])
    P = T.charpoly()
    # P(l^(k/2) x) / l^(d k/2) is monic over Q with roots lambda / l^(k/2), all in
    # [-2/sqrt l, 2/sqrt l]; k is even, so the scale is rational.
    s = ZZ(l) ** (k // 2)
    x = PolynomialRing(QQ, "x").gen()
    Pn = P.change_ring(QQ)(s * x) / s ** d
    R = RealField(int(prec * 3.33) + 74)
    xs = [r * R(l).sqrt() for r in real_roots_exact(Pn, prec)]
    if len(xs) != d:
        raise RuntimeError("weight: %d real roots, expected %d, at l = %d, k = %d" % (len(xs), d, l, k))
    line = "weight " + " ".join([str(l), str(k), str(d)] + [num(v) for v in xs])
    return [line], "weight l = %d, k = %d: dim %d, %.0f s" % (l, k, d, time.time() - t0)


# ---- Brandt matrices --------------------------------------------------------------------------

CM_J = [(-3, 0), (-4, 1728), (-7, -3375), (-8, 8000), (-11, -32768), (-19, -884736),
        (-43, -884736000), (-67, -147197952000), (-163, -262537412640768000)]


def ell_for(p):
    """The largest prime <= (log p)^2, as in _scripts/limit_laws.py."""
    n = int(floor(log(RR(p)) ** 2))
    return n if is_prime(n) else previous_prime(n)


def phi_at(F, l):
    """j -> Phi_l(j, Y) in F[Y], F = F_{p^2}. Phi_l is reduced mod p once, as the list of
    the coefficients of Y^k in F[X]; evaluating those at j is much faster than a call of
    classical_modular_polynomial(l, j) per curve (which is what takes the time for large l)."""
    FX = PolynomialRing(F, "X")
    FY = PolynomialRing(F, "Y")
    cols = [dict() for _ in range(l + 2)]
    for (i, k), c in classical_modular_polynomial(l).dict().items():
        cols[k][i] = F(c)
    cols = [FX(c) for c in cols]
    return lambda j: FY([c(j) for c in cols])


def supersingular_js(p):
    """The supersingular j-invariants in F_{p^2}, in breadth-first order for Phi_2."""
    F = GF(p ** 2, "a")
    start = [j for D, j in CM_J if kronecker(D, p) != 1]
    if not start:
        raise RuntimeError("brandt: p = %d splits in all nine class number one fields" % p)
    phi2 = phi_at(F, 2)
    js = [F(start[0])]
    index = {js[0]: 0}
    todo = 0
    while todo < len(js):
        for r in phi2(js[todo]).roots(multiplicities=False):
            if r not in index:
                index[r] = len(js)
                js.append(r)
        todo += 1
    if len(js) != p // 12 + {1: 0, 5: 1, 7: 1, 11: 2}[p % 12]:
        raise RuntimeError("brandt: %d supersingular j-invariants found at p = %d" % (len(js), p))
    return F, js, index


def brandt(p, ells):
    t0 = time.time()
    F, js, index = supersingular_js(p)
    n = len(js)
    lines = []
    for l in ells:
        phi = phi_at(F, l)
        for i, j in enumerate(js):
            row = {}
            for r, m in phi(j).roots():
                row[index[r]] = m                     # KeyError: a root that is not supersingular
            if sum(row.values()) != l + 1:
                raise RuntimeError("brandt: Phi_%d(j, Y) does not split at p = %d" % (l, p))
            lines.append("brandt %d %d %d %d " % (p, l, n, i + 1)
                         + " ".join("%d,%d" % (c + 1, row[c]) for c in sorted(row)))
    return lines, "brandt p = %d, l in %s: dim %d, %.0f s" % (p, list(ells), n, time.time() - t0)


# ---- main -------------------------------------------------------------------------------------

def run_task(kind, args):
    """(lines, message) for one item, or a string if it failed: the items are independent,
    so one failure does not stop the others."""
    try:
        return {"planar": planar, "quadratic": quadratic, "weight": weight, "brandt": brandt}[kind](*args)
    except Exception as e:
        return "%s: %s" % (type(e).__name__, e)


def main(argv):
    opts = {"store": "planar,quadratic,weight,spectra,diagonal", "out": "harvest.txt",
            "prec": "40", "jobs": "1", "paristack": str(8 * 10 ** 9)}
    for word in argv:               # name=value: Sage's launcher keeps --options for itself
        name, eq, value = word.partition("=")
        if not eq or name not in set(opts) | set(DEFAULTS):
            raise SystemExit("harvest.sage: cannot read %r (options are name=value; see the top of the file)" % word)
        opts[name] = value
    a = argparse.Namespace(**opts)
    stores = a.store.split(",")
    unknown = set(stores) - {"planar", "quadratic", "weight", "spectra", "diagonal"}
    if unknown:
        raise SystemExit("harvest.sage: unknown store: " + ", ".join(sorted(unknown)))
    arg = {name: ([int(t) for t in opts[name].split(",")] if name in opts else DEFAULTS[name])
           for name in DEFAULTS}
    prec = int(a.prec)

    tasks = []
    if "planar" in stores:
        tasks += [("planar", (ZZ(N), prec)) for N in arg["planarN"]]
    if "quadratic" in stores:
        tasks += [("quadratic", (ZZ(N), prec)) for N in arg["quadN"]]
    if "weight" in stores:
        tasks += [("weight", (ZZ(l), ZZ(k), prec)) for l in arg["weightL"] for k in arg["weightK"]]
    want = {}                       # Brandt matrices: one search per prime, every l wanted
    if "spectra" in stores:
        for p in arg["spectraP"]:
            want[p] = {2, 3, 5}
    if "diagonal" in stores:
        for p in arg["diagonalP"]:
            want[p] = want.get(p, set()) | {2, int(ell_for(p))}
    tasks += [("brandt", (ZZ(p), tuple(sorted(want[p])))) for p in sorted(want)]

    # PARI (roots, characteristic polynomials) may need a large stack for the largest items.
    pari.allocatemem(10 ** 9, int(opts["paristack"]), silent=True)

    failed = []
    with open(a.out, "a") as F:
        def emit(lines):
            for line in lines:
                F.write(line + "\n")
            F.flush()
        emit(["# harvest.sage, SageMath %s, stores %s" % (SAGE_VERSION, a.store)])
        if int(a.jobs) <= 1:
            results = ((t, run_task(*t)) for t in tasks)
        else:
            from sage.parallel.decorate import parallel
            results = ((r[0][0], r[1]) for r in parallel(int(a.jobs))(run_task)(tasks))
        for task, res in results:
            if not isinstance(res, tuple):          # a failed item (or a killed process)
                failed.append(task)
                print("FAILED %s %s: %s" % (task[0], tuple(task[1])[:-1] or task[1], res), flush=True)
                continue
            lines, msg = res
            emit(lines)                             # an item's records are written together
            print(msg, flush=True)
        emit(["# done" + (", %d items failed" % len(failed) if failed else "")])
    if failed:
        raise SystemExit("HARVEST: %d of %d items failed (see above); the others were written to %s"
                         % (len(failed), len(tasks), a.out))


main(sys.argv[1:])
