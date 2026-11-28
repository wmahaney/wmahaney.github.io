// Supersingular isogeny graphs computed locally, for primes p too large to store the whole
// graph: arithmetic in F_{p^2}, the neighbours of a curve, a random curve, and the ball
// around it. Pure functions on BigInt: nothing here draws or touches the page, so they are
// tested on their own (_tests/explore.test.mjs, against curves computed by SageMath in
// _scripts/sage/explore_data.sage). The page is animations/explore.qmd, drawn by
// assets/js/explore.js. Statements: animations/about.qmd#explore.
//
// Notation. A vertex is a supersingular j-invariant in F_{p^2}. The number of edges from j
// to j' in G_p(l) is the number of subgroups K of order l of E_j with E_j/K = E_j', which
// is the multiplicity of j' as a root of Phi_l(j, Y), Phi_l the classical modular
// polynomial (assets/js/modpoly.js). For supersingular j all l + 1 roots lie in F_{p^2}.

import { MODPOLY } from "./modpoly.js";

export const ELLS = Object.keys(MODPOLY).map(Number);

// ---- integers ----------------------------------------------------------------------

export function modpow(b, e, m) {
  let r = 1n;
  b %= m;
  if (b < 0n) b += m;
  while (e > 0n) {
    if (e & 1n) r = (r * b) % m;
    b = (b * b) % m;
    e >>= 1n;
  }
  return r;
}

export const bitLength = (n) => n.toString(2).length;

const SMALL_PRIMES = [2n, 3n, 5n, 7n, 11n, 13n, 17n, 19n, 23n, 29n, 31n, 37n, 41n];

// Miller-Rabin to the 13 prime bases up to 41, which is a proof of primality below
// 3.3 * 10^24, and to 12 more bases after that (pseudo-random, fixed by n): a composite n
// passes with probability at most 4^-25.
export function isProbablePrime(n) {
  if (n < 2n) return false;
  for (const q of SMALL_PRIMES) {
    if (n === q) return true;
    if (n % q === 0n) return false;
  }
  let d = n - 1n, s = 0;
  while (!(d & 1n)) { d >>= 1n; s++; }
  const witness = (a) => {
    let x = modpow(a, d, n);
    if (x === 1n || x === n - 1n) return false;
    for (let i = 1; i < s; i++) {
      x = (x * x) % n;
      if (x === n - 1n) return false;
    }
    return true;
  };
  const bases = [...SMALL_PRIMES];
  let seed = n;
  for (let i = 0; i < 12; i++) {
    seed = (seed * 6364136223846793005n + 1442695040888963407n) % ((1n << 127n) - 1n);
    bases.push(2n + (seed % (n - 3n)));
  }
  return !bases.some(witness);
}

export function nextPrime(n) {
  if (n <= 2n) return 2n;
  let q = n | 1n;
  while (!isProbablePrime(q)) q += 2n;
  return q;
}

// The Kronecker symbol (a/p) for an odd prime p: 1, -1 or 0.
export function legendre(a, p) {
  const r = modpow(a, (p - 1n) / 2n, p);
  return r === 0n ? 0 : r === 1n ? 1 : -1;
}

// A random BigInt in [0, n). The default source is crypto.getRandomValues; tests pass
// their own function bytes(k) returning k bytes.
export function randomBelow(n, bytes = cryptoBytes) {
  const k = Math.ceil(bitLength(n) / 8) + 8;      // 64 extra bits: the bias is below 2^-64
  let x = 0n;
  for (const b of bytes(k)) x = (x << 8n) | BigInt(b);
  return x % n;
}
function cryptoBytes(k) {
  const a = new Uint8Array(k);
  globalThis.crypto.getRandomValues(a);
  return a;
}
// A deterministic source of bytes for tests (mulberry32).
export function seededBytes(seed) {
  let a = seed >>> 0;
  return (k) => {
    const out = new Uint8Array(k);
    for (let i = 0; i < k; i++) {
      a = (a + 0x6d2b79f5) >>> 0;
      let t = a;
      t = Math.imul(t ^ (t >>> 15), t | 1);
      t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
      out[i] = ((t ^ (t >>> 14)) >>> 0) & 255;
    }
    return out;
  };
}

// ---- F_p and F_{p^2} -----------------------------------------------------------------

// The field F_{p^2} = F_p[s]/(s^2 - d), with d = -1 when p = 3 mod 4 and otherwise the
// smallest positive integer that is not a square mod p (the convention of
// animations/about.qmd#conventions). An element a + b s is the pair [a, b] of BigInts in
// [0, p); F.d is d reduced mod p.
export function makeField(p) {
  if (p < 5n || !isProbablePrime(p)) throw new Error(`${p} is not a prime >= 5`);
  let d = p - 1n;                            // -1 when p = 3 mod 4
  if (p % 4n === 1n) { d = 2n; while (legendre(d, p) !== -1) d++; }
  const red = (x) => { x %= p; return x < 0n ? x + p : x; };
  const inv = (a) => {                       // in F_p, by the Euclidean algorithm
    let [r0, r1, t0, t1] = [p, red(a), 0n, 1n];
    if (r1 === 0n) throw new Error("division by zero");
    while (r1 !== 0n) {
      const q = r0 / r1;
      [r0, r1] = [r1, r0 - q * r1];
      [t0, t1] = [t1, t0 - q * t1];
    }
    return red(t0);
  };
  // Square root in F_p (Tonelli-Shanks, with d as the non-residue), or null.
  let q = p - 1n, e = 0;
  while (!(q & 1n)) { q >>= 1n; e++; }
  const z = modpow(d, q, p);
  const sqrtp = (a) => {
    a = red(a);
    if (a === 0n) return 0n;
    if (legendre(a, p) !== 1) return null;
    let m = e, c = z, t = modpow(a, q, p), r = modpow(a, (q + 1n) / 2n, p);
    while (t !== 1n) {
      let i = 0, u = t;
      while (u !== 1n) { u = (u * u) % p; i++; }
      let b = c;
      for (let k = 0; k < m - i - 1; k++) b = (b * b) % p;
      m = i; c = (b * b) % p; t = (t * c) % p; r = (r * b) % p;
    }
    return r;
  };
  const F = {
    p, d,
    zero: [0n, 0n], one: [1n, 0n],
    from: (n) => [red(BigInt(n)), 0n],
    eq: (x, y) => x[0] === y[0] && x[1] === y[1],
    isZero: (x) => x[0] === 0n && x[1] === 0n,
    inFp: (x) => x[1] === 0n,
    add: (x, y) => [red(x[0] + y[0]), red(x[1] + y[1])],
    sub: (x, y) => [red(x[0] - y[0]), red(x[1] - y[1])],
    neg: (x) => [red(-x[0]), red(-x[1])],
    mul: (x, y) => [red(x[0] * y[0] + d * (x[1] * y[1])), red(x[0] * y[1] + x[1] * y[0])],
    sqr: (x) => [red(x[0] * x[0] + d * (x[1] * x[1])), red(2n * x[0] * x[1])],
    conj: (x) => [x[0], red(-x[1])],             // Frobenius: x -> x^p
    inv: (x) => {
      const n = inv(x[0] * x[0] - d * (x[1] * x[1]));     // 1/norm
      return [red(x[0] * n), red(-x[1] * n)];
    },
    // A square root of x in F_{p^2}, or null when x is not a square.
    sqrt: (x) => {
      const [a, b] = x;
      if (b === 0n) {
        const r = sqrtp(a);
        if (r !== null) return [r, 0n];
        return [0n, sqrtp(a * inv(d))];          // a/d is a square when a is not
      }
      const n = sqrtp(a * a - d * b * b);        // x is a square iff its norm is one in F_p
      if (n === null) return null;
      const half = inv(2n);
      let u = sqrtp((a + n) * half);
      if (u === null) u = sqrtp((a - n) * half);
      if (u === null) return null;
      return [u, red(b * inv(2n * u))];          // (u + v s)^2 = x with 2 u v = b
    },
    key: (x) => (x[1] === 0n ? x[0].toString(36) : x[0].toString(36) + "," + x[1].toString(36)),
    random: (bytes) => [randomBelow(p, bytes), randomBelow(p, bytes)],
    phi: {},
  };
  // Phi_l mod p, as a (l + 2) x (l + 2) table c[i][k] of the coefficients of X^i Y^k.
  for (const l of ELLS) {
    const c = Array.from({ length: l + 2 }, () => Array(l + 2).fill(0n));
    for (const [i, k, v] of MODPOLY[l]) { c[i][k] = red(BigInt(v)); c[k][i] = c[i][k]; }
    F.phi[l] = c;
  }
  return F;
}

// ---- polynomials over F_{p^2}: arrays of coefficients, constant term first --------------

const trim = (F, f) => { while (f.length && F.isZero(f[f.length - 1])) f.pop(); return f; };
const deg = (f) => f.length - 1;

function polyEval(F, f, x) {
  let r = F.zero;
  for (let i = f.length - 1; i >= 0; i--) r = F.add(F.mul(r, x), f[i]);
  return r;
}
function polyMul(F, f, g) {
  if (!f.length || !g.length) return [];
  const out = Array(f.length + g.length - 1).fill(F.zero);
  f.forEach((a, i) => g.forEach((b, k) => { out[i + k] = F.add(out[i + k], F.mul(a, b)); }));
  return out;
}
// [quotient, remainder] of f by g.
function polyDivmod(F, f, g) {
  const r = f.slice(), n = deg(g), lead = F.inv(g[n]);
  const q = Array(Math.max(0, r.length - n)).fill(F.zero);
  for (let i = deg(r) - n; i >= 0; i--) {
    const c = F.mul(r[i + n], lead);
    q[i] = c;
    if (!F.isZero(c)) for (let k = 0; k <= n; k++) r[i + k] = F.sub(r[i + k], F.mul(c, g[k]));
  }
  r.length = Math.min(r.length, n);
  return [trim(F, q), trim(F, r)];
}
function polyMonic(F, f) {
  const c = F.inv(f[deg(f)]);
  return f.map((a) => F.mul(a, c));
}
function polyGcd(F, f, g) {
  while (g.length) [f, g] = [g, polyDivmod(F, f, g)[1]];
  return f.length ? polyMonic(F, f) : f;
}
function polyDerivative(F, f) {
  return trim(F, f.slice(1).map((a, i) => F.mul(a, F.from(i + 1))));
}
function polyPowMod(F, base, e, m) {
  let r = [F.one], b = polyDivmod(F, base, m)[1];
  while (e > 0n) {
    if (e & 1n) r = polyDivmod(F, polyMul(F, r, b), m)[1];
    b = polyDivmod(F, polyMul(F, b, b), m)[1];
    e >>= 1n;
  }
  return r;
}

// The roots, all distinct, of a squarefree polynomial g that splits over F_{p^2}. Degree 1
// and 2 by formula; above that, equal-degree splitting (Cantor-Zassenhaus): for random a,
// gcd((Y + a)^((p^2-1)/2) - 1, g) holds the roots r with r + a a nonzero square, about half.
function distinctRoots(F, g, bytes) {
  const n = deg(g);
  if (n <= 0) return [];
  g = polyMonic(F, g);
  if (n === 1) return [F.neg(g[0])];
  if (n === 2) {
    const half = F.inv(F.from(2));
    const s = F.sqrt(F.sub(F.sqr(g[1]), F.mul(F.from(4), g[0])));
    if (s === null) throw new Error("the polynomial does not split over F_{p^2}");
    return [F.mul(F.sub(s, g[1]), half), F.mul(F.neg(F.add(s, g[1])), half)];
  }
  const e = (F.p * F.p - 1n) / 2n;
  for (let tries = 0; tries < 64; tries++) {
    const h = polyPowMod(F, [F.random(bytes), F.one], e, g);
    const w = polyGcd(F, trim(F, [F.sub(h[0] || F.zero, F.one), ...h.slice(1)]), g);
    if (deg(w) > 0 && deg(w) < n) {
      return [...distinctRoots(F, w, bytes), ...distinctRoots(F, polyDivmod(F, g, w)[0], bytes)];
    }
  }
  throw new Error("the polynomial does not split over F_{p^2}");
}

// The roots of f in F_{p^2} as [[root, multiplicity], ...]; f must split completely
// (an error is thrown otherwise). Needs p > deg f.
export function splitRoots(F, f, bytes) {
  f = trim(F, f.slice());
  if (deg(f) <= 0) return [];
  const rad = polyDivmod(F, f, polyGcd(F, f, polyDerivative(F, f)))[0];
  const out = [];
  let total = 0;
  for (const r of distinctRoots(F, rad, bytes)) {
    let m = 0, g = f;
    for (;;) {
      const [q, rem] = polyDivmod(F, g, [F.neg(r), F.one]);
      if (rem.length) break;
      g = q; m++;
    }
    if (m === 0) throw new Error("root finding failed");
    out.push([r, m]);
    total += m;
  }
  if (total !== deg(f)) throw new Error("the polynomial does not split over F_{p^2}");
  return out;
}

// ---- the graph ----------------------------------------------------------------------------

// Phi_l(j, Y) as a polynomial in Y.
export function phiAt(F, l, j) {
  const c = F.phi[l];
  if (!c) throw new Error(`no modular polynomial for l = ${l}`);
  const pw = [F.one];
  for (let i = 1; i <= l + 1; i++) pw.push(F.mul(pw[i - 1], j));
  const f = [];
  for (let k = 0; k <= l + 1; k++) {
    let a = F.zero;
    for (let i = 0; i <= l + 1; i++) {
      if (c[i][k] !== 0n) a = F.add(a, [(pw[i][0] * c[i][k]) % F.p, (pw[i][1] * c[i][k]) % F.p]);
    }
    f.push(a);
  }
  return f;
}

// The neighbours of j in G_p(l): [[j', m], ...], m the number of edges from j to j', so
// the m sum to l + 1. "known" may be a neighbour found earlier (the vertex the search came
// from: j is a neighbour of j', so j' is one of j); it is divided out first, which leaves
// a quadratic for l = 2. Throws if j is not supersingular (Phi_l(j, Y) does not split).
export function neighbours(F, l, j, known = null, bytes) {
  let f = phiAt(F, l, j);
  const count = new Map();
  const add = (r, m) => {
    const k = F.key(r);
    count.set(k, [r, (count.get(k)?.[1] || 0) + m]);
  };
  if (known) {
    const [q, rem] = polyDivmod(F, f, [F.neg(known), F.one]);
    if (!rem.length) { f = q; add(known, 1); }
  }
  for (const [r, m] of splitRoots(F, f, bytes)) add(r, m);
  return [...count.values()];
}

// A supersingular j-invariant to start from: the j-invariant of the curve with complex
// multiplication by the maximal order of discriminant D, class number one, for the first
// D in which p does not split (Deuring). Null if p splits in all nine fields.
export const CM_J = [
  [-3, 0n], [-4, 1728n], [-7, -3375n], [-8, 8000n], [-11, -32768n], [-19, -884736n],
  [-43, -884736000n], [-67, -147197952000n], [-163, -262537412640768000n],
];
export function startCurve(F) {
  for (const [D, j] of CM_J) {
    if (legendre(BigInt(D), F.p) !== 1) return { D, j: F.from(j) };
  }
  return null;
}

// The number of supersingular j-invariants in characteristic p >= 5.
export function countSupersingular(p) {
  return p / 12n + [0n, 0n, 0n, 0n, 0n, 1n, 0n, 1n, 0n, 0n, 0n, 2n][Number(p % 12n)];
}

// |Aut(E_j)| / 2: 3 at j = 0, 2 at j = 1728, 1 elsewhere (p >= 5).
export function autWeight(F, j) {
  if (F.isZero(j)) return 3;
  return F.eq(j, F.from(1728)) ? 2 : 1;
}

// THE RANDOM CURVE. The walk on G_p(2) that picks one of the 3 kernels uniformly has the
// transition matrix P = B(2)/3. It is reversible for the law pi(E) proportional to
// 1/|Aut(E)| (uniform, but for j = 0 and 1728), and its eigenvalues other than 1 have
// absolute value at most c = 2 sqrt 2 / 3 (the Ramanujan bound). So after L steps from any
// curve E_0 the law of the walker is within
//
//     (1/2) sqrt(1/pi(E_0) - 1) c^L  <=  (sqrt(p - 1) / 4) c^L
//
// of pi in total variation (pi(E_0) >= 4/(p - 1) by the mass formula). mixingLength(p, k)
// is the least L for which this is at most 2^-k. Proof: animations/about.qmd#explore.
export const MIX_LOG2 = 20;
export function mixingLength(p, k = MIX_LOG2) {
  const lnp = bitLength(p - 1n) * Math.LN2;                  // >= ln(p - 1)
  const c = Math.log(3 / (2 * Math.SQRT2));
  return Math.max(1, Math.ceil((0.5 * lnp - Math.log(4) + k * Math.LN2) / c));
}

// L steps of that walk from j0. Returns the last vertex. "tick", if given, is called with
// the number of steps done and may return a promise (to let the page breathe).
export async function randomWalk(F, j0, L, bytes, tick) {
  let j = j0, prev = null;
  for (let step = 0; step < L; step++) {
    const nb = neighbours(F, 2, j, prev, bytes);
    let t = Number(randomBelow(3n, bytes));
    let next = null;
    for (const [r, m] of nb) { if (t < m) { next = r; break; } t -= m; }
    prev = j;
    j = next;
    if (tick && (step & 15) === 15) await tick(step + 1);
  }
  return j;
}

// THE BALL. Vertices are numbered in the order they are found, breadth first from the
// centre; ball.rings[k] lists the vertices at distance k. A vertex v has
//   j, dist, parent (the vertex it was found from, -1 for the centre), inFp (j in F_p),
//   aut (|Aut|/2), out (once v has been expanded: a Map from a vertex to the number of
//   edges from v to it).
// Every vertex at distance < radius is expanded, so all edges inside the ball are known
// except those between two vertices of the outermost ring.
export class Ball {
  constructor(F, l, centre, bytes) {
    this.F = F; this.l = l; this.bytes = bytes;
    this.index = new Map();
    this.vertices = [];
    this.rings = [[this.#vertex(centre, 0, -1)]];
    this.cache = new Map();            // key of j -> neighbours, kept across recentring
  }
  get radius() { return this.rings.length - 1; }
  #vertex(j, dist, parent) {
    const F = this.F, id = this.vertices.length;
    this.vertices.push({ id, j, dist, parent, inFp: F.inFp(j), aut: autWeight(F, j), out: null });
    this.index.set(F.key(j), id);
    return id;
  }
  // The number of vertices of the next ring if the ball is still a tree there.
  static treeRing(l, k) { return k === 0 ? 1 : (l + 1) * l ** (k - 1); }
  // Expand vertex v: find its neighbours, add the new ones to "ring".
  expand(v, ring) {
    const F = this.F, V = this.vertices[v];
    const key = F.key(V.j);
    let nb = this.cache.get(key);
    if (!nb) {
      const known = V.parent >= 0 ? this.vertices[V.parent].j : null;
      nb = neighbours(F, this.l, V.j, known, this.bytes);
      this.cache.set(key, nb);
    }
    V.out = new Map();
    for (const [r, m] of nb) {
      let w = this.index.get(F.key(r));
      if (w === undefined) { w = this.#vertex(r, V.dist + 1, v); ring.push(w); }
      V.out.set(w, m);
    }
  }
  // Add one ring. "tick" as in randomWalk; "live" may return false to abandon the step.
  async grow(tick, live = () => true) {
    const frontier = this.rings[this.radius], ring = [];
    const before = this.vertices.length;
    for (let i = 0; i < frontier.length; i++) {
      this.expand(frontier[i], ring);
      if (tick && (i & 7) === 7) {
        await tick(i + 1, frontier.length);
        if (!live()) {                 // undo: forget the half-built ring
          for (const v of frontier) this.vertices[v].out = null;
          for (const V of this.vertices.splice(before)) this.index.delete(this.F.key(V.j));
          return false;
        }
      }
    }
    this.rings.push(ring);
    return true;
  }
  // Remove the outermost ring.
  shrink() {
    if (this.radius === 0) return;
    const ring = this.rings.pop();
    for (const v of this.rings[this.radius]) this.vertices[v].out = null;
    for (const V of this.vertices.splice(ring[0] ?? this.vertices.length)) this.index.delete(this.F.key(V.j));
  }
  // The edges known so far, one entry per unordered pair of vertices (or loop):
  // { s, t, out, back, tree }, with s expanded, out = edges s -> t, back = edges t -> s
  // (null while t has not been expanded), tree = whether t was found from s.
  edges() {
    const out = [];
    for (const V of this.vertices) {
      if (!V.out) continue;
      for (const [w, m] of V.out) {
        const W = this.vertices[w];
        if (W.out && w < V.id) continue;           // listed from the other end
        out.push({ s: V.id, t: w, out: m, back: w === V.id ? m : W.out ? W.out.get(V.id) || 0 : null,
                   tree: W.parent === V.id });
      }
    }
    return out;
  }
  // Counts for the caption. cycles = the first Betti number of the known part (edges
  // counted without multiplicity or direction, loops included), 0 when it is a tree.
  stats() {
    const e = this.edges();
    return {
      vertices: this.vertices.length,
      ring: this.rings[this.radius].length,
      treeRing: Ball.treeRing(this.l, this.radius),
      cycles: e.length - (this.vertices.length - 1),
      inFp: this.vertices.filter((V) => V.inFp).length,
    };
  }
}
