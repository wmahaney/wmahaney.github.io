// The Local exploration page (animations/explore.qmd): the supersingular l-isogeny graph
// G_p(l) for a prime p far too large to store the graph, seen from one random curve. The
// page picks a curve at random, computes the ball around it ring by ring, and draws it.
// Nothing is loaded: every neighbour is computed in the browser (assets/js/ssgraph.js).
// Statements and proofs: animations/about.qmd#explore.
//
// Markup: _partials/explore-widget.qmd. Colours come from the --wm-* variables.

import {
  ELLS, Ball, makeField, startCurve, countSupersingular, mixingLength, randomWalk,
  isProbablePrime, nextPrime, bitLength, MIX_LOG2,
} from "./ssgraph.js";

const SVG_NS = "http://www.w3.org/2000/svg";
const W = 600, H = 500, CX = W / 2, CY = H / 2, RMAX = 232;
const el = (name, attrs = {}, parent) => {
  const node = document.createElementNS(SVG_NS, name);
  for (const [k, v] of Object.entries(attrs)) node.setAttribute(k, v);
  if (parent) parent.appendChild(node);
  return node;
};

// The primes of the menu. _scripts/sage/explore_data.sage computes test curves for each.
// The small ones (up to about 2^20) are there so that the reader can watch the ball fill the
// whole graph, or see how far short of it the page stops.
export const PRESETS = [
  { value: "1009", label: "1009" },
  { value: "8191", label: "2¹³ − 1" },
  { value: "65537", label: "2¹⁶ + 1" },
  { value: "524287", label: "2¹⁹ − 1" },
  { value: "1000003", label: "10⁶ + 3" },
  { value: "1048573", label: "2²⁰ − 3" },
  { value: "1048583", label: "2²⁰ + 7" },
  { value: "2147483647", label: "2³¹ − 1" },
  { value: "2305843009213693951", label: "2⁶¹ − 1" },
  { value: "170141183460469231731687303715884105727", label: "2¹²⁷ − 1" },
  { value: "57896044618658097711785492504343953926634992332820282019728792003956564819949", label: "2²⁵⁵ − 19" },
];
export const DEFAULT_PRIME = "170141183460469231731687303715884105727";   // 2^127 - 1
export const MAX_BITS = 1024;
export const MAX_VERTICES = 1600;

// The largest radius whose ball has at most MAX_VERTICES vertices when it is a tree, and
// the radius the page starts with.
export function maxRadius(l) {
  let r = 0, size = 1;
  while (size + Ball.treeRing(l, r + 1) <= MAX_VERTICES) { r++; size += Ball.treeRing(l, r); }
  return r;
}
export const startRadius = (l) => ({ 2: 5, 3: 3 }[l] || 2);
// Whether the next ring still fits: every curve of the outer ring has at most l curves
// further out (one of its l + 1 isogenies goes back the way it came), and the centre has
// l + 1. In a tree this allows exactly maxRadius(l); once cycles close, the rings are
// smaller than a tree's and the ball may grow further, up to the whole graph for small p.
export function roomToGrow(l, size, ring, radius) {
  return size + (radius === 0 ? l + 1 : l * ring) <= MAX_VERTICES;
}

// ---- how far: the diameter of G_p(l) ---------------------------------------------------------

// log_l n for a BigInt n, from its leading 53 bits.
export function logBig(n, l) {
  const b = n.toString(2).length, shift = Math.max(0, b - 53);
  return (Math.log2(Number(n >> BigInt(shift))) + shift) / Math.log2(l);
}
// A lower bound for the diameter of G_p(l) with n vertices: the smallest D with
// 1 + (l + 1)(l^D - 1)/(l - 1) >= n, the most curves a ball of radius D can hold.
export function diameterLowerBound(n, l) {
  const L = BigInt(l);
  let D = 0, size = 1n, ring = 1n;
  while (size < n) { ring = D === 0 ? L + 1n : ring * L; size += ring; D++; }
  return D;
}
// The sentence under the picture: about how far one has to go in G_p(l).
export function howFar(n, l) {
  const lg = logBig(n, l), sub = "₀₁₂₃₄₅₆₇₈₉"[l] || String(l);
  const fmt = (x) => (x < 1000 ? x.toFixed(1) : group(Math.round(x)));
  return `How far to go: Gₚ(${l}) has n = ${approx(n)} curves, and log${sub} n ≈ ${fmt(lg)}. `
    + `Its diameter is at least ${group(diameterLowerBound(n, l))}, since a ball of radius r holds at most `
    + `1 + ${l + 1}(${l}ʳ − 1)${l === 2 ? "" : "/" + (l - 1)} curves; it is at most about 2 log${sub} n ≈ ${fmt(2 * lg)}, `
    + `because Gₚ(${l}) is a Ramanujan graph; and most curves are about log${sub} n apart. `
    + (l <= 3 ? `For 1009 ≤ p ≤ 65 537 the exact diameter is 1.25 to 1.52 times log${sub} n.` : "");
}

// An integer written with digits, + - * ^ and brackets, such as 2^127 - 1 or 10^9 + 7.
// Returns a BigInt, or throws an Error with a message for the reader.
export function parseInteger(text) {
  const s = text.replace(/[\s,_]/g, "").replace(/−/g, "-").replace(/\*\*/g, "^");
  if (!s || !/^[0-9+\-*^()]+$/.test(s)) throw new Error("Write p with digits and + − * ^, for example 2^127 − 1.");
  let i = 0;
  const big = (x) => { if (bitLength(x < 0n ? -x : x) > 4 * MAX_BITS) throw new Error("That number is too large."); return x; };
  const atom = () => {
    if (s[i] === "(") { i++; const v = sum(); if (s[i++] !== ")") throw new Error("A bracket is not closed."); return v; }
    const m = /^[0-9]+/.exec(s.slice(i));
    if (!m) throw new Error("Write p with digits and + − * ^, for example 2^127 − 1.");
    i += m[0].length;
    return BigInt(m[0]);
  };
  const power = () => {
    const b = atom();
    if (s[i] !== "^") return b;
    i++;
    const e = power();
    if (e < 0n || (b > 1n && e > BigInt(4 * MAX_BITS))) throw new Error("That number is too large.");
    return big(b ** e);
  };
  const product = () => { let v = power(); while (s[i] === "*") { i++; v = big(v * power()); } return v; };
  function sum() {
    let v = s[i] === "-" ? (i++, -product()) : product();
    while (s[i] === "+" || s[i] === "-") v = s[i++] === "+" ? v + product() : v - product();
    return v;
  }
  const v = sum();
  if (i !== s.length) throw new Error("Write p with digits and + − * ^, for example 2^127 − 1.");
  return v;
}

// ---- text ------------------------------------------------------------------------------

const SUP = "⁰¹²³⁴⁵⁶⁷⁸⁹";
const sup = (n) => String(n).replace(/\d/g, (d) => SUP[d]);
const group = (n) => String(n).replace(/\B(?=(\d{3})+$)/g, " ");
// A BigInt for reading: in full up to 10^7, then as 1.42 × 10³⁷.
export function approx(n) {
  const s = n.toString();
  if (s.length <= 7) return group(s);
  return `${s[0]}.${s.slice(1, 3)} × 10${sup(s.length - 1)}`;
}
// A long decimal string with its middle left out.
const shorten = (s, head = 12, tail = 8) => (s.length <= head + tail + 3 ? s : `${s.slice(0, head)}…${s.slice(-tail)}`);
// a + b sqrt(r) as on the Read more page: sqrt(-1) is written i.
export function showJ(F, j) {
  const a = shorten(j[0].toString()), b = shorten(j[1].toString());
  if (j[1] === 0n) return a;
  const root = F.d === F.p - 1n ? "i" : `√${F.d}`;
  return `${j[0] === 0n ? "" : a + " + "}${j[1] === 1n ? "" : b + "·"}${root}`;
}

// ---- layout ------------------------------------------------------------------------------

// Positions for the ball: vertex v at distance k sits on the circle of radius RMAX k / r,
// at the middle of an arc; the arc of a vertex is divided equally among the vertices found
// from it. In a tree the vertices of each ring are then equally spaced.
export function layout(ball, radiusShown = ball.radius) {
  const n = ball.vertices.length;
  const kids = Array.from({ length: n }, () => []);
  for (const V of ball.vertices) if (V.parent >= 0) kids[V.parent].push(V.id);
  const pos = Array(n), step = RMAX / Math.max(1, radiusShown);
  const place = (v, a0, a1) => {
    const V = ball.vertices[v], a = (a0 + a1) / 2, r = V.dist * step;
    pos[v] = { x: CX + r * Math.sin(a), y: CY - r * Math.cos(a), a };
    kids[v].forEach((w, i) => place(w, a0 + (a1 - a0) * i / kids[v].length, a0 + (a1 - a0) * (i + 1) / kids[v].length));
  };
  place(0, 0, 2 * Math.PI);
  return pos;
}

// ---- the widget ----------------------------------------------------------------------------

function init(root) {
  const svg = root.querySelector(".wm-graph-svg");
  const stats = root.querySelector(".wm-graph-stats");
  const jLine = root.querySelector(".wm-explore-j");
  const primeSel = root.querySelector(".wm-explore-prime");
  const custom = root.querySelector(".wm-explore-custom");
  const customInput = custom.querySelector("input");
  const ellSel = root.querySelector(".wm-explore-ell");
  const outBtn = root.querySelector(".wm-explore-out");
  const inBtn = root.querySelector(".wm-explore-in");
  const newBtn = root.querySelector(".wm-explore-new");
  const radiusOut = root.querySelector(".wm-explore-radius");
  const far = root.querySelector(".wm-explore-far");
  const still = window.matchMedia("(prefers-reduced-motion: reduce)").matches;

  svg.setAttribute("viewBox", `0 0 ${W} ${H}`);
  const gRings = el("g", { class: "wm-x-rings" }, svg);
  const gEdges = el("g", { class: "wm-x-edges" }, svg);
  const gNodes = el("g", { class: "wm-x-nodes" }, svg);

  for (const { value, label } of PRESETS) {
    const o = document.createElement("option");
    o.value = value; o.textContent = label;
    primeSel.appendChild(o);
  }
  const other = document.createElement("option");
  other.value = "custom"; other.textContent = "another prime…";
  primeSel.appendChild(other);
  primeSel.value = root.dataset.prime || DEFAULT_PRIME;
  for (const l of ELLS) {
    const o = document.createElement("option");
    o.value = String(l); o.textContent = String(l);
    ellSel.appendChild(o);
  }

  let F = null, pLabel = "", pNote = "", start = null, startNote = "", note = "";
  let ball = null, shown = [], run = 0, busy = false, raf = 0, focus = -1;
  let finish = () => {}, whole = false;

  const breathe = () => new Promise((r) => setTimeout(r, 0));
  const say = (text) => { stats.textContent = text; };
  const setBusy = (on) => {
    busy = on;
    root.classList.toggle("wm-graph-loading", on);
    sync();
  };
  function sync() {
    const l = Number(ellSel.value);
    outBtn.disabled = busy || !ball || whole
      || !roomToGrow(l, ball.vertices.length, ball.rings[ball.radius].length, ball.radius);
    inBtn.disabled = busy || !ball || ball.radius === 0;
    newBtn.disabled = busy || !start;
    radiusOut.textContent = ball ? String(ball.radius) : "–";
  }

  // The caption: the prime, the ball, and what the random start was.
  function describe() {
    const l = ball.l, s = ball.stats(), r = ball.radius;
    const parts = [
      `p = ${pLabel}${pNote} (${bitLength(F.p)} bits), ${approx(countSupersingular(F.p))} curves`,
      `ball of radius ${r} in Gₚ(${l}): ${group(s.vertices)} curves, ${group(s.ring)} at distance ${r}`
        + (s.ring === s.treeRing ? "" : ` (a tree has ${group(s.treeRing)})`),
      s.cycles === 0 ? "a tree" : `${s.cycles} independent cycle${s.cycles === 1 ? "" : "s"}`,
      `${s.inFp} with j in Fₚ`,
    ];
    say(parts.join(" · ") + ". " + startNote + (note ? " " + note : ""));
    if (far) far.textContent = howFar(countSupersingular(F.p), l);
  }

  // ---- drawing
  function nodeRadius(k, count) {
    if (k === 0) return 7;
    const spacing = 2 * Math.PI * (RMAX * k / Math.max(1, ball.radius)) / Math.max(1, count);
    return Math.max(1.3, Math.min(5.5, 0.36 * spacing));
  }
  function draw(at) {
    const V = ball.vertices;
    gRings.replaceChildren();
    for (let k = 1; k <= ball.radius; k++) el("circle", { cx: CX, cy: CY, r: RMAX * k / ball.radius, class: "wm-x-ring" }, gRings);
    gEdges.replaceChildren();
    for (const e of ball.edges()) {
      const a = at[e.s], b = at[e.t];
      if (!a || !b) continue;                  // a curve of the ring still being computed
      const cls = "wm-x-edge" + (e.tree ? "" : " wm-x-chord") + (Math.max(e.out, e.back || 0) > 1 ? " wm-x-multi" : "")
        + (e.tree && ball.rings[V[e.t].dist].length > 300 ? " wm-x-thin" : "");
      if (e.s === e.t) {                       // a loop: a small circle on the outer side
        const d = Math.hypot(a.x - CX, a.y - CY) || 1, r = 6;
        el("circle", { cx: a.x + (a.x - CX) / d * r, cy: a.y + (a.y - CY) / d * r, r, class: cls + " wm-x-loop" }, gEdges);
      } else if (e.tree) {
        el("line", { x1: a.x, y1: a.y, x2: b.x, y2: b.y, class: cls }, gEdges);
      } else {                                 // an edge that closes a cycle: bent towards the centre
        const mx = (a.x + b.x) / 2, my = (a.y + b.y) / 2;
        el("path", { d: `M${a.x},${a.y}Q${CX + (mx - CX) * 0.55},${CY + (my - CY) * 0.55} ${b.x},${b.y}`, class: cls }, gEdges);
      }
    }
    gNodes.replaceChildren();
    ball.rings.forEach((ring, k) => {
      const r = nodeRadius(k, ring.length);
      for (const v of ring) {
        if (!at[v]) continue;                  // "at" is from before the ball grew
        const cls = "wm-x-node" + (V[v].inFp ? " wm-x-fp" : "") + (V[v].aut > 1 ? " wm-x-aut" : "")
          + (v === 0 ? " wm-x-centre" : "") + (v === focus ? " wm-x-focus" : "");
        const c = el("circle", { cx: at[v].x, cy: at[v].y, r: v === focus ? Math.max(r, 3) : r, class: cls, "data-v": v }, gNodes);
        if (r < 2.2) c.setAttribute("stroke-width", "0");
      }
    });
  }
  // Glide from the positions on screen to the layout of the ball; a new vertex starts at
  // the vertex it was found from.
  function render() {
    finish(false);                     // end a glide that is still running
    const target = layout(ball);
    const from = target.map((t, v) => {
      let u = v;
      while (u >= shown.length && u > 0) u = ball.vertices[u].parent;
      return shown[u] || { x: CX, y: CY };
    });
    describe(); sync();
    let finished = false;
    // The end of the glide. When the next render ends it early the ball may already have
    // grown, so that call does not draw (redraw false).
    const done = (redraw = true) => {
      if (finished) return;
      finished = true;
      cancelAnimationFrame(raf);
      shown = target;
      if (redraw === true) draw(target);
    };
    if (still) { done(); return; }
    const t0 = performance.now(), ms = 520;
    const frame = (now) => {
      const t = Math.min(1, (now - t0) / ms), s = t * t * (3 - 2 * t);
      if (finished) return;
      if (t >= 1) { done(); return; }
      draw(target.map((b, v) => ({ x: from[v].x + (b.x - from[v].x) * s, y: from[v].y + (b.y - from[v].y) * s })));
      raf = requestAnimationFrame(frame);
    };
    draw(from);
    finish = done;
    raf = requestAnimationFrame(frame);
    setTimeout(() => done(), ms + 250);   // a hidden tab gets no animation frames
  }

  // ---- actions
  async function stepOut(id = run) {
    const k = ball.radius + 1, n = ball.rings[ball.radius].length;
    const ok = await ball.grow(async (i, total) => {
      say(`Computing the curves at distance ${k}: ${group(i)} of ${group(total)} neighbourhoods…`);
      await breathe();
    }, () => id === run);
    if (!ok || id !== run) return false;
    if (!ball.rings[ball.radius].length) {     // nothing new: the ball was already everything
      ball.rings.pop();
      whole = true;
      note = `This is the whole graph: every curve is within ${ball.radius} steps of the centre.`;
    }
    render();
    return n > 0 && !whole;
  }
  async function growTo(r, id) {
    while (id === run && ball.radius < r && !whole
           && roomToGrow(ball.l, ball.vertices.length, ball.rings[ball.radius].length, ball.radius)) {
      if (!(await stepOut(id))) return;
      if (!still) await new Promise((res) => setTimeout(res, 620));
    }
  }
  // A ball around the curve j, grown ring by ring to radius r.
  async function centreOn(j, r, cache) {
    const id = ++run;
    setBusy(true);
    try {
      finish(false); finish = () => {};
      ball = new Ball(F, Number(ellSel.value), j);
      if (cache) ball.cache = cache;
      shown = []; focus = -1; note = ""; whole = false;
      jLine.textContent = `centre: j = ${showJ(F, j)}`;
      render();
      await growTo(r, id);
    } catch (e) {
      if (id === run) say(`The computation failed: ${e.message}`);
    } finally {
      if (id === run) setBusy(false);
    }
  }
  // A random curve: the mixing walk from the CM curve, then the ball around its end.
  async function newCurve() {
    if (!start) return;
    const id = ++run, L = mixingLength(F.p);
    setBusy(true);
    let j;
    try {
      j = await randomWalk(F, start.j, L, undefined, async (i) => {
        if (id !== run) throw new Error("cancelled");
        say(`Choosing a curve: step ${group(i)} of ${group(L)} of the walk on Gₚ(2)…`);
        await breathe();
      });
    } catch (e) {
      if (id === run) { say(`The computation failed: ${e.message}`); setBusy(false); }
      return;
    }
    if (id !== run) return;
    startNote = `The centre is the end of a walk of ${group(L)} steps on Gₚ(2) from the curve with j = ${start.j[0]} (CM by discriminant ${String(start.D).replace("-", "−")}); its law is within 2${sup("-" + MIX_LOG2).replace("-", "⁻")} of the stationary law in total variation.`;
    const keep = ball && ball.F === F && ball.l === Number(ellSel.value) ? ball.cache : null;
    await centreOn(j, ball && ball.F === F ? Math.max(1, ball.radius) : startRadius(Number(ellSel.value)), keep);
  }
  function setPrime(p, label, why = "") {
    run++;
    finish = () => {};
    cancelAnimationFrame(raf);
    ball = null; start = null; shown = []; note = ""; whole = false;
    if (far) far.textContent = "";
    gRings.replaceChildren(); gEdges.replaceChildren(); gNodes.replaceChildren();
    jLine.textContent = "";
    try {
      F = makeField(p);
    } catch {
      say("That is not a prime the page can use."); setBusy(false); return;
    }
    pLabel = label; pNote = why;
    start = startCurve(F);
    if (!start) {
      say(`p = ${label} splits in all nine imaginary quadratic fields of class number one, so the page has no curve to start from. Please choose another prime.`);
      setBusy(false);
      return;
    }
    newCurve();
  }
  function readCustom() {
    let n;
    try { n = parseInteger(customInput.value); } catch (e) { say(e.message); return; }
    if (n < 11n) { say("Choose a prime p ≥ 11."); return; }
    if (bitLength(n) > MAX_BITS) { say(`Choose a prime of at most ${MAX_BITS} bits.`); return; }
    const p = isProbablePrime(n) ? n : nextPrime(n);
    const preset = PRESETS.find((q) => q.value === p.toString());
    const label = preset ? preset.label : shorten(p.toString(), 14, 10);
    setPrime(p, label, p === n ? "" : `, the next prime after ${shorten(n.toString(), 14, 10)}`);
  }

  primeSel.addEventListener("change", () => {
    const isCustom = primeSel.value === "custom";
    custom.hidden = !isCustom;
    if (isCustom) { customInput.focus(); if (customInput.value) readCustom(); return; }
    setPrime(BigInt(primeSel.value), primeSel.selectedOptions[0].textContent);
  });
  custom.addEventListener("submit", (ev) => { ev.preventDefault(); readCustom(); });
  ellSel.addEventListener("change", () => {
    if (!ball) return;
    centreOn(ball.vertices[0].j, startRadius(Number(ellSel.value)), null);
  });
  newBtn.addEventListener("click", newCurve);
  outBtn.addEventListener("click", async () => {
    if (busy || !ball) return;
    const id = ++run;
    setBusy(true);
    try { await stepOut(id); } catch (e) { say(`The computation failed: ${e.message}`); }
    if (id === run) setBusy(false);
  });
  inBtn.addEventListener("click", () => {
    if (busy || !ball || ball.radius === 0) return;
    finish(false); finish = () => {};
    ball.shrink();
    shown.length = Math.min(shown.length, ball.vertices.length);
    focus = -1; note = ""; whole = false;
    render();
  });
  // Pointing at a curve shows its j-invariant; clicking makes it the centre.
  const vertexOf = (ev) => {
    const v = ev.target instanceof SVGElement ? ev.target.getAttribute("data-v") : null;
    return v === null || !ball ? -1 : Number(v);
  };
  svg.addEventListener("pointermove", (ev) => {
    const v = vertexOf(ev);
    if (v < 0 || v >= ball.vertices.length) return;
    const V = ball.vertices[v];
    jLine.textContent = `${v === 0 ? "centre" : `distance ${V.dist}`}: j = ${showJ(F, V.j)}`
      + (V.inFp ? " (in Fₚ)" : "") + (V.aut > 1 ? `, |Aut| = ${2 * V.aut}` : "");
  });
  svg.addEventListener("click", (ev) => {
    const v = vertexOf(ev);
    if (v <= 0 || busy) return;
    startNote = "The centre was chosen by clicking.";
    centreOn(ball.vertices[v].j, ball.radius, ball.cache);
  });

  root.classList.add("wm-graph-ready");
  custom.hidden = true;
  sync();
  setPrime(BigInt(primeSel.value), primeSel.selectedOptions[0].textContent);
}

// Every Local exploration figure on the page (the home page has two: one in the page and
// one in the isogeny-graph panel's animation menu). Each starts the first time it comes
// into view, so a hidden one costs nothing until it is shown. isogeny-hero.js imports
// this module when "local exploration" is chosen, and calls startAll() again.
let figures = 0;
export function startAll() {
  if (typeof document === "undefined") return;
  for (const fig of document.querySelectorAll("figure.wm-explore:not([data-wm-explore])")) {
    fig.dataset.wmExplore = "";
    const cap = fig.querySelector(".wm-graph-caption"), svg = fig.querySelector(".wm-graph-svg");
    if (cap && svg) {
      cap.id = cap.id || `wm-explore-caption-${++figures}`;
      svg.setAttribute("aria-labelledby", cap.id);
    }
    if (!("IntersectionObserver" in window)) { init(fig); continue; }
    const seen = new IntersectionObserver((entries) => {
      if (!entries.some((e) => e.isIntersecting)) return;
      seen.disconnect();
      init(fig);
    });
    seen.observe(fig);
  }
}
startAll();
