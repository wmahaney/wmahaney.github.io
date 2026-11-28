// Tests for assets/js/ssgraph.js (the Local exploration page): arithmetic in F_{p^2}, the
// neighbours of a supersingular curve, the random start and the ball.
// Run with:  node --test _tests/*.test.mjs
//
// _tests/fixtures/explore.json is written by _scripts/sage/explore_data.sage: neighbours
// computed by SageMath from kernel polynomials, without modular polynomials.
import { test } from "node:test";
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import {
  ELLS, modpow, isProbablePrime, nextPrime, legendre, makeField, splitRoots, phiAt,
  neighbours, startCurve, countSupersingular, autWeight, mixingLength, randomWalk, Ball,
  seededBytes, randomBelow,
} from "../assets/js/ssgraph.js";
import { MODPOLY } from "../assets/js/modpoly.js";

const fixtures = JSON.parse(readFileSync(new URL("./fixtures/explore.json", import.meta.url)));
const M127 = (1n << 127n) - 1n;

test("primality", () => {
  for (const p of [2n, 3n, 101n, 1000003n, (1n << 31n) - 1n, (1n << 61n) - 1n, M127, (1n << 255n) - 19n]) {
    assert.ok(isProbablePrime(p), `${p} is prime`);
  }
  // Carmichael numbers, a strong pseudoprime to the bases 2, 3, 5, 7, and 2^127 - 1 squared
  for (const n of [1n, 561n, 41041n, 3215031751n, 3825123056546413051n, M127 * M127, (1n << 127n) + 1n]) {
    assert.ok(!isProbablePrime(n), `${n} is composite`);
  }
  assert.equal(nextPrime(1000000n), 1000003n);
  assert.equal(nextPrime(1n << 61n), (1n << 61n) + 15n);
});

test("F_{p^2}: inverses, square roots, Frobenius", () => {
  for (const p of [101n, 1009n, 1000003n, M127]) {
    const F = makeField(p), bytes = seededBytes(Number(p % 1000n));
    assert.equal(legendre(F.d, p), -1);
    for (let i = 0; i < 40; i++) {
      const x = i < 3 ? F.from(i + 2) : F.random(bytes), y = F.random(bytes);
      assert.deepEqual(F.mul(x, F.inv(x)), F.one);
      assert.deepEqual(F.sqr(x), F.mul(x, x));
      assert.deepEqual(F.mul(F.conj(x), F.conj(y)), F.conj(F.mul(x, y)));
      const r = F.sqrt(F.sqr(x));
      assert.ok(F.eq(r, x) || F.eq(r, F.neg(x)), "sqrt of a square");
      // every element of F_p is a square in F_{p^2}
      const a = F.from(randomBelow(p, bytes));
      assert.deepEqual(F.sqr(F.sqrt(a)), a);
    }
    // the squares are half of the nonzero elements: a non-square has no root
    let squares = 0;
    for (let i = 0; i < 200; i++) {
      const x = F.random(bytes), r = F.sqrt(x);
      if (r !== null) { squares++; assert.deepEqual(F.sqr(r), x); }
    }
    assert.ok(squares > 60 && squares < 140, `${squares} squares of 200`);
  }
});

test("roots with multiplicity of a polynomial that splits", () => {
  const F = makeField(1000003n), bytes = seededBytes(7);
  const r = [F.random(bytes), F.random(bytes), F.from(5), F.random(bytes)];
  // (Y - r0)^3 (Y - r1) (Y - r2)^2 (Y - r3)
  let f = [F.one];
  const times = (g, a) => { const out = [F.zero, ...g]; g.forEach((c, i) => { out[i] = F.sub(out[i], F.mul(c, a)); }); return out; };
  for (const [a, m] of [[r[0], 3], [r[1], 1], [r[2], 2], [r[3], 1]]) for (let i = 0; i < m; i++) f = times(f, a);
  const found = new Map(splitRoots(F, f, bytes).map(([a, m]) => [F.key(a), m]));
  assert.equal(found.size, 4);
  assert.deepEqual([0, 1, 2, 3].map((i) => found.get(F.key(r[i]))), [3, 1, 2, 1]);
  // Y^2 - (a non-square) does not split
  let x;
  do x = F.random(bytes); while (F.sqrt(x) !== null);
  assert.throws(() => splitRoots(F, [F.neg(x), F.zero, F.one], bytes));
});

test("the modular polynomials: degree, symmetry, and Phi_2 by its formula", () => {
  assert.deepEqual(ELLS, [2, 3, 5, 7]);
  const F = makeField(M127), bytes = seededBytes(3);
  const ev = (f, y) => f.reduceRight((acc, c) => F.add(F.mul(acc, y), c), F.zero);
  for (const l of ELLS) {
    const x = F.random(bytes), y = F.random(bytes);
    assert.equal(phiAt(F, l, x).length, l + 2);
    assert.deepEqual(ev(phiAt(F, l, x), y), ev(phiAt(F, l, y), x), `Phi_${l} is symmetric`);
    assert.ok(MODPOLY[l].some(([i, k, c]) => i === l + 1 && k === 0 && c === "1"), `Phi_${l} is monic`);
  }
  // Phi_2(X, Y) = X^3 + Y^3 - X^2 Y^2 + 1488 (X^2 Y + X Y^2) - 162000 (X^2 + Y^2)
  //               + 40773375 X Y + 8748000000 (X + Y) - 157464000000000
  const x = F.random(bytes), y = F.random(bytes), n = (v) => F.from(v);
  const x2 = F.sqr(x), y2 = F.sqr(y);
  let want = F.add(F.mul(x2, x), F.mul(y2, y));
  want = F.sub(want, F.mul(x2, y2));
  want = F.add(want, F.mul(n(1488), F.add(F.mul(x2, y), F.mul(x, y2))));
  want = F.sub(want, F.mul(n(162000), F.add(x2, y2)));
  want = F.add(want, F.mul(n(40773375), F.mul(x, y)));
  want = F.add(want, F.mul(n(8748000000), F.add(x, y)));
  want = F.sub(want, n(157464000000000n));
  assert.deepEqual(ev(phiAt(F, 2, x), y), want);
});

test("neighbours agree with SageMath's isogenies, p from 101 to 2^255 - 19", () => {
  for (const c of fixtures.cases) {
    const p = BigInt(c.p), F = makeField(p), bytes = seededBytes(11);
    assert.equal(F.d, BigInt(c.d), `the non-residue at p = ${p}`);
    assert.deepEqual(startCurve(F).j, c.start.map(BigInt), `the start at p = ${p}`);
    for (const v of c.vertices) {
      const j = v.j.map(BigInt);
      for (const [l, want] of Object.entries(v.neighbours)) {
        const got = neighbours(F, Number(l), j, null, bytes)
          .map(([r, m]) => [r[0].toString(), r[1].toString(), m]);
        const sort = (a) => a.map((t) => t.join(" ")).sort();
        assert.deepEqual(sort(got), sort(want), `p = ${c.p}, l = ${l}, j = ${v.j}`);
      }
    }
  }
});

test("small p: the ball grows to the whole graph, and the Brandt relation holds", async () => {
  for (const p of [101n, 431n, 1009n, 10007n]) {
    const F = makeField(p), n = Number(countSupersingular(p));
    for (const l of p < 2000n ? ELLS : [2, 3]) {
      const ball = new Ball(F, l, startCurve(F).j, seededBytes(l));
      while (ball.rings[ball.radius].length) await ball.grow();
      assert.equal(ball.vertices.length, n, `${n} supersingular curves at p = ${p} (l = ${l})`);
      for (const V of ball.vertices) {
        let sum = 0;
        for (const [w, m] of V.out) {
          sum += m;
          const W = ball.vertices[w];
          // A[v][w] w_w = A[w][v] w_v, with w = |Aut|/2
          assert.equal(m * W.aut, (W.out.get(V.id) || 0) * V.aut, `Brandt relation at p = ${p}, l = ${l}`);
        }
        assert.equal(sum, l + 1);
        // Frobenius: the conjugate of a supersingular j is supersingular
        assert.ok(ball.index.has(F.key(F.conj(V.j))));
      }
      // mass formula: sum of 1/w = (p - 1)/12
      const mass = ball.vertices.reduce((s, V) => s + 6 / V.aut, 0);
      assert.equal(BigInt(mass), (p - 1n) / 2n);
    }
  }
});

test("large p: the ball is a tree, and shrinking undoes growing", async () => {
  const F = makeField(M127), bytes = seededBytes(5);
  const centre = await randomWalk(F, startCurve(F).j, 60, bytes);
  for (const [l, r] of [[2, 6], [3, 4], [5, 2], [7, 2]]) {
    const ball = new Ball(F, l, centre, bytes);
    for (let k = 1; k <= r; k++) {
      await ball.grow();
      assert.equal(ball.rings[k].length, Ball.treeRing(l, k), `sphere of radius ${k}, l = ${l}`);
    }
    const s = ball.stats();
    assert.equal(s.cycles, 0);
    assert.equal(s.vertices, 1 + (l + 1) * (l ** r - 1) / (l - 1));
    assert.equal(ball.edges().length, s.vertices - 1);
    assert.ok(ball.edges().every((e) => e.tree && e.out === 1));
    ball.shrink();
    assert.equal(ball.radius, r - 1);
    assert.equal(ball.vertices.length, 1 + (l + 1) * (l ** (r - 1) - 1) / (l - 1));
    assert.equal(ball.index.size, ball.vertices.length);
    assert.ok(ball.rings[r - 1].every((v) => ball.vertices[v].out === null));
    await ball.grow();                          // from the cache this time
    assert.equal(ball.stats().vertices, s.vertices);
  }
});

test("the random start: mixing length and the walk", async () => {
  // (sqrt(p - 1)/4) (2 sqrt 2/3)^L <= 2^-20, and L is the least such
  const c = 2 * Math.SQRT2 / 3;
  for (const p of [101n, 1000003n, (1n << 61n) - 1n, M127, (1n << 255n) - 19n]) {
    const L = mixingLength(p), half = 0.5 * Math.log(Number(p - 1n)) - Math.log(4);
    assert.ok(half + L * Math.log(c) <= -20 * Math.LN2 + 1e-9, `bound at p = ${p}`);
    assert.ok(half + (L - 13) * Math.log(c) > -20 * Math.LN2, `L is not wasteful at p = ${p}`);
  }
  assert.ok(mixingLength(M127) > mixingLength(1000003n));
  // at p = 431 (37 curves) 1500 walks of the mixing length land on every curve, with
  // frequencies near pi = (1/w) / sum(1/w): chi-squared with 36 degrees of freedom
  const p = 431n, F = makeField(p), bytes = seededBytes(2026);
  const ball = new Ball(F, 2, startCurve(F).j, bytes);
  while (ball.rings[ball.radius].length) await ball.grow();
  const n = ball.vertices.length, hits = Array(n).fill(0), runs = 1500;
  const L = mixingLength(p);
  for (let i = 0; i < runs; i++) hits[ball.index.get(F.key(await randomWalk(F, startCurve(F).j, L, bytes)))]++;
  const mass = ball.vertices.reduce((s, V) => s + 1 / V.aut, 0);
  let chi2 = 0;
  ball.vertices.forEach((V, i) => { const e = runs / V.aut / mass; chi2 += (hits[i] - e) ** 2 / e; });
  assert.equal(n, 37);
  assert.ok(hits.every((h) => h > 0));
  assert.ok(chi2 < 80, `chi-squared = ${chi2.toFixed(1)} on 36 degrees of freedom`);   // P < 4e-5
  assert.equal(autWeight(F, F.zero), 3);
  assert.equal(modpow(2n, 10n, 1000n), 24n);
});

// ---- assets/js/explore.js: the parts that do not touch the page ----------------------------
import { parseInteger, maxRadius, startRadius, layout, PRESETS, MAX_BITS, approx, roomToGrow, diameterLowerBound, logBig, howFar, DEFAULT_PRIME } from "../assets/js/explore.js";

test("the page: reading a prime, the radii on offer, the layout", async () => {
  assert.equal(parseInteger("2^127 − 1"), M127);
  assert.equal(parseInteger("10^9 + 7"), 1000000007n);
  assert.equal(parseInteger("1 000 003"), 1000003n);
  assert.equal(parseInteger("(2^61-1)*3"), 3n * ((1n << 61n) - 1n));
  assert.equal(parseInteger("2^3^2"), 512n);
  for (const bad of ["", "abc", "2^", "(3", "2^99999", "1/2"]) assert.throws(() => parseInteger(bad), Error, bad);
  // every prime of the menu is prime, fits, has a curve to start from, and has test curves
  const tested = new Set(fixtures.cases.map((c) => c.p));
  for (const { value } of PRESETS) {
    const p = BigInt(value);
    assert.ok(isProbablePrime(p) && p.toString(2).length <= MAX_BITS);
    assert.ok(startCurve(makeField(p)) !== null);
    assert.ok(tested.has(value), `fixtures for p = ${value}`);
  }
  // the largest ball on offer has at most 1600 curves, and the next one has more
  const size = (l, r) => 1 + (l + 1) * (l ** r - 1) / (l - 1);
  for (const l of ELLS) {
    assert.ok(size(l, maxRadius(l)) <= 1600 && size(l, maxRadius(l) + 1) > 1600);
    assert.ok(startRadius(l) <= maxRadius(l));
  }
  // growing by room: in a tree it allows exactly maxRadius(l)
  for (const l of ELLS) {
    let r = 0;
    while (roomToGrow(l, size(l, r), r === 0 ? 1 : (l + 1) * l ** (r - 1), r)) r++;
    assert.equal(r, maxRadius(l));
  }
  assert.ok(PRESETS.some((q) => q.value === DEFAULT_PRIME));
  // how far: the counting bound is below the diameters computed by _scripts/isogeny_graphs.py
  // (--diameters), [n, diam G_p(2), diam G_p(3)] for p = 101, 1009, 8191, 65537
  for (const [n, d2, d3] of [[9, 6, 4], [84, 8, 6], [683, 12, 9], [5462, 17, 11]]) {
    assert.ok(diameterLowerBound(BigInt(n), 2) <= d2 && diameterLowerBound(BigInt(n), 3) <= d3);
  }
  assert.equal(diameterLowerBound(683n, 2), 8);
  assert.equal(diameterLowerBound(5462n, 3), 8);
  assert.ok(Math.abs(logBig(5462n, 2) - Math.log2(5462)) < 1e-12);
  assert.ok(Math.abs(logBig(countSupersingular(M127), 2) - Math.log2(Number(M127) / 12)) < 1e-9);
  assert.match(howFar(countSupersingular(M127), 2), /log₂ n ≈ 123\.4/);
  assert.equal(approx(83334n), "83 334");
  assert.equal(approx(countSupersingular(M127)), "1.41 × 10³⁷");
  // layout: ring k on the circle of radius 232 k / r about (300, 250), equally spaced in a tree
  const F = makeField(M127), bytes = seededBytes(9);
  const ball = new Ball(F, 3, await randomWalk(F, startCurve(F).j, 40, bytes), bytes);
  for (let k = 0; k < 3; k++) await ball.grow();
  const pos = layout(ball);
  assert.deepEqual([pos[0].x, pos[0].y], [300, 250]);
  ball.rings.forEach((ring, k) => {
    const angles = ring.map((v) => pos[v].a).sort((a, b) => a - b);
    for (const v of ring) assert.ok(Math.abs(Math.hypot(pos[v].x - 300, pos[v].y - 250) - 232 * k / 3) < 1e-9);
    for (let i = 1; i < angles.length; i++) assert.ok(Math.abs(angles[i] - angles[i - 1] - 2 * Math.PI / ring.length) < 1e-9);
  });
});
