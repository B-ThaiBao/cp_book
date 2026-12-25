/* ================================================================ graphs */

const adjOf = (n, E) => { const g = range(n).map(() => []); E.forEach(([a, b], i) => { g[a].push([b, i]); g[b].push([a, i]); }); return g; };
/* distances from r and the edge that leads to every node */
const bfs = (g, r, ok = () => true) => { const d = g.map(() => -1), pe = g.map(() => -1), pv = g.map(() => -1), q = [r]; d[r] = 0; for (const u of q) for (const [v, i] of g[u]) if (ok(v, i) && d[v] < 0) { d[v] = d[u] + 1; pe[v] = i; pv[v] = u; q.push(v); } return { d, pe, pv, q }; };
/* a random spanning tree of the graph, as a list of edge numbers */
const spanning = (s, n, E) => { const p = range(n), f = x => p[x] === x ? x : p[x] = f(p[x]); return s.shuffle(range(E.length)).filter(i => { const a = f(E[i][0]), b = f(E[i][1]); if (a === b) return false; p[a] = b; return true; }); };
/* strongly connected components in topological order, the same numbering as scc_comp.hpp */
const tarjan = (n, E) => {
	const g = range(n).map(() => []); E.forEach(([a, b]) => g[a].push(b)); const low = Array(n).fill(-1), num = Array(n).fill(-1), c = Array(n).fill(-1), st = []; let t = 0, k = 0;
	const go = u => { low[u] = num[u] = t++; st.push(u); for (const v of g[u]) { if (num[v] < 0) { go(v); low[u] = Math.min(low[u], low[v]); } else if (c[v] < 0) low[u] = Math.min(low[u], num[v]); } if (low[u] === num[u]) { let v; do { v = st.pop(); c[v] = k; } while (v !== u); k++; } };
	range(n).forEach(u => num[u] < 0 && go(u)); return { c: c.map(x => k - 1 - x), k };
};
/* a soft blob behind a group of nodes */
const blob = (s, pts, p = {}) => {
	if (pts.length === 1) pts = [pts[0], [pts[0][0] + .1, pts[0][1]]]; const S = [...pts].sort((a, b) => a[0] - b[0] || a[1] - b[1]), half = o => { const h = []; for (const p of o) { while (h.length > 1 && cross(h.at(-2), h.at(-1), p) >= 0) h.pop(); h.push(p); } return h; }, H = [...half(S).slice(0, -1), ...half([...S].reverse()).slice(0, -1)];
	return s.path(H, { closed: true, wd: 54, col: s.P, fill: s.P, z: -1, ...p });
};
const paintGraph = (s, P, E, { r = 15, names = true, arrow, ...p } = {}) => { const nd = P.map((q, i) => s.node(...q, names ? i : "", "w", r).in(i * 35)); return { nd, ln: E.map(([a, b], i) => s.link(nd[a], nd[b], { arrow, ...p }).in(250 + i * 30)) }; };

F["graph/graph"] = function* (s) {
	const { P, E: all } = s.web(3, 3, { x0: 36, x1: 226, y0: 44, y1: 276, jit: 12 }), n = P.length, E = s.shuffle(all).slice(0, 9), nd = P.map((p, i) => s.node(...p, i, "w", 17).in(i * 40)), w = 264 / n, Y = i => 160 + (i - (n - 1) / 2) * Math.min(38, w), adj = P.map(() => []);
	range(n).forEach(i => s.text(318, Y(i), `adj[${i}]`, 16, { al: "right" }).in(300 + i * 40)); s.say("Every edge has a number, and adj[u] stores the numbers"); yield 1500;
	for (const [k, [a, b]] of E.entries()) {
		const l = s.link(nd[a], nd[b], { wd: 3 }).in(0, 300), m = lerp(P[a], P[b], .5), id = s.node(...m, k, "k", 11, { fs: 14 }).in(120); s.say(`Edge ${k} joins ${a} and ${b}`); nd[a].bump(1.1); nd[b].bump(1.1);
		for (const u of [a, b]) { const c = s.box(...m, 22, 22, k, "k", { fs: 14 }); c.to({ x: 338 + adj[u].length * 25, y: Y(u) }, 520, io, 160); adj[u].push(k); } yield 760;
	}
	const u = s.pick(range(n).filter(i => adj[i].length > 1)), e = s.pick(adj[u]), v = E[e][0] === u ? E[e][1] : E[e][0]; nd[u].tone("k"); s.say(`From ${u}, edge ${e} leads to g(${u}, ${e}) = ${v}`); yield 900; s.dot(nd[u], nd[v], 700, "w", 9); yield 700; nd[v].tone("k").bump(); yield 1300;
};

F["graph/ancestor"] = function* (s) {
	const n = 15, par0 = s.tree(n, 3, 5), k0 = kidsOf(par0), size0 = Array(n).fill(1); for (let i = n - 1; i; i--) size0[par0[i]] += size0[i];
	/* number the nodes in the order of the decomposition, the heavy child comes first */
	const id = [], par = [], top = [], kids = range(n).map(() => []); (function go(u, p, t) { const v = id.push(u) - 1; par[v] = p; top[v] = t ?? v; if (p >= 0) kids[p].push(v); [...k0[u]].sort((a, b) => size0[b] - size0[a]).forEach((c, j) => go(c, v, j ? undefined : top[v])); })(0, -1);
	const depth = u => par[u] < 0 ? 0 : 1 + depth(par[u]), D = Math.max(...range(n).map(depth)), pos = spread(kids, [0], { y0: 26, dy: Math.min(50, 212 / D), most: 62 }), nd = pos.map((p, i) => s.node(...p, i, "w", 15).in(i * 40)), L = [];
	range(1, n).forEach(i => { const h = top[i] === top[par[i]]; L[i] = s.link(nd[par[i]], nd[i], h ? { wd: 9, col: WHITE, ca: 1 } : {}).in(200 + i * 40); }); const C = range(n).map(i => s.box(240 + (i - 7) * 30 + 0, 292, top[i + 1] === top[i] ? 30 : 26, 26, i, "w", { rad: 4, dx: 0 }).in(400 + i * 40)); C.forEach((c, i) => { if (top[i + 1] === top[i]) c.x += 2; });
	s.say("White paths follow the largest subtree. Each one is an interval of the row below"); yield 2600;
	for (const _ of range(2)) {
		let u, v; do { u = s.int(1, n - 1); v = s.int(1, n - 1); } while (u === v || top[u] === top[v]); const hot = [], lit = (a, b) => { for (let i = a; i <= b; i++) { nd[i].tone("k"); C[i].tone("k"); hot.push(i); } }; let c = 0; nd[u].tone("k").bump(); nd[v].tone("k").bump(); s.say(`The path from ${u} to ${v}`); yield 900;
		while (top[u] !== top[v]) { if (depth(top[u]) < depth(top[v])) [u, v] = [v, u]; const t = top[u]; lit(t, u); c++; s.say(`${t === u ? `Take ${u}` : `Take ${t} to ${u}`}, then jump to ${par[t]}`); yield 750; L[t].hot(5); s.dot(nd[t], nd[par[t]], 420, "k", 7); u = par[t]; yield 480; }
		if (u > v) [u, v] = [v, u]; lit(u, v); c++; s.say(`${u} is the lowest common ancestor. The path is ${plural(c, "interval")}`); yield 1900; hot.forEach(i => { nd[i].tone("w"); C[i].tone("w"); }); range(1, n).forEach(i => top[i] !== top[par[i]] && L[i].cold()); nd.forEach(o => o.tone("w")); yield 300;
	}
};

F["graph/sparse_ancestor"] = function* (s) {
	const n = 16, X = i => 28 + i * 28.3, Y = i => 214 + Math.sin(i * .9) * 26, nd = range(n).map(i => s.node(X(i), Y(i), i, "w", 13.5, { fs: 14 }).in(i * 40)); range(1, n).forEach(i => s.link(nd[i - 1], nd[i]).in(i * 40));
	for (const i of [2, 5, 9, 12]) { const b = s.node(X(i) + 16, Y(i) + s.int(38, 48), "", "d", 9).in(500); s.link(nd[i], b).in(500); if (i !== 5) { const c = s.node(X(i) + 40, b.y + 18, "", "d", 9).in(600); s.link(b, c).in(600); } }
	s.say("Every node knows its ancestors 1, 2, 4, 8, … steps up"); yield 1500; const T = [8, 4, 2, 1]; let L = T.map((d, j) => s.link(nd[15], nd[15 - d], { bend: 26 + d * 14, arrow: 1, wd: 3, ca: 1 }).in(j * 200)); yield 1900; L.forEach(l => l.die());
	for (const [u, k] of [[15, s.pick([11, 13, 14])], [s.int(12, 14), s.pick([7, 9, 10, 11])]]) {
		s.say(`Go up ${k} from ${u}: ${k} = ${T.filter(d => k & d).join(" + ")}`); let v = u; nd[u].tone("k").bump(); const all = [nd[u]]; yield 1000; L = [];
		for (const d of T) if (k & d) { const w = v - d; L.push(s.link(nd[v], nd[w], { bend: 26 + d * 14, arrow: 1, wd: 5, ca: 1 }).in(0, 460), s.text((X(v) + X(w)) / 2, Math.min(Y(v), Y(w)) - 36 - d * 14 + (d === 8 ? -4 : 0), d, 22, { fw: 800 }).in(200)); yield 480; nd[w].tone("k").bump(); all.push(nd[w]); v = w; yield 420; }
		s.say(`${L.length / 2} jumps, and we are at ${v}`); yield 1500; L.forEach(l => l.die()); all.forEach(o => o.tone("w")); yield 300;
	}
};

F["graph/scc_comp"] = function* (s) {
	const { P, E: U } = s.web(5, 3, { x0: 40, x1: 440, y0: 44, y1: 276, jit: 13 }), n = P.length; let E, C, size, tries = 0;
	do { E = U.map(([a, b]) => s.rnd() < .5 ? [a, b] : [b, a]); C = tarjan(n, E); size = range(C.k).map(k => C.c.filter(x => x === k).length); } while (++tries < 3000 && !(C.k >= 4 && C.k <= 6 && size.filter(x => x > 1).length >= 2 && Math.max(...size) <= 7));
	const { nd, ln } = paintGraph(s, P, E, { arrow: 1, names: false, r: 14 }); s.say("Inside a component every node can reach every other node"); yield 1700;
	const B = [], mid = range(C.k).map(k => { const p = P.filter((_, i) => C.c[i] === k); return [sum(p.map(q => q[0])) / p.length, sum(p.map(q => q[1])) / p.length]; });
	for (const k of range(C.k)) { B[k] = blob(s, P.filter((_, i) => C.c[i] === k), { a: 0 }).to({ a: 1 }, 300); E.forEach(([a, b], i) => C.c[a] === k && C.c[b] === k && ln[i].hot(5)); nd.forEach((o, i) => C.c[i] === k && o.tone("k")); s.say(size[k] > 1 ? `A component with ${size[k]} nodes` : "A node on its own"); yield 720; }
	s.say("Shrink each one to a single node"); yield 700; nd.forEach((o, i) => o.to({ x: mid[C.c[i]][0], y: mid[C.c[i]][1], r: 21 }, 800)); E.forEach(([a, b], i) => C.c[a] === C.c[b] && ln[i].to({ a: 0 }, 300)); B.forEach(b => b.to({ a: 0 }, 400)); yield 850;
	nd.forEach((o, i) => { if (C.c.indexOf(C.c[i]) === i) o.set({ t: C.c[i], fs: 20 }).bump(); else o.set({ a: 0 }); }); s.say("Edges never lead to a smaller number, so this is a topological order"); yield 2300;
};

F["graph/span_forest"] = function* (s) {
	let P, E, n, g, low, num, pe, cut, br, order, tries = 0;
	do {
		const w = s.web(6, 3, { x0: 36, x1: 444, y0: 40, y1: 280, jit: 12 }); P = w.P; n = P.length; const T = spanning(s, n, w.E); E = s.shuffle([...T, ...s.some(range(w.E.length).filter(i => !T.includes(i)), 5)]).map(i => w.E[i]); g = adjOf(n, E);
		low = Array(n).fill(0); num = Array(n).fill(-1); pe = Array(n).fill(-1); cut = new Set(); br = new Set(); order = []; let t = 0;
		(function go(u, e) { num[u] = low[u] = t++; pe[u] = e; let c = 0; for (const [v, i] of g[u]) { if (i === e) continue; if (num[v] < 0) { order.push([u, v, i, 1]); c++; go(v, i); low[u] = Math.min(low[u], low[v]); if (low[v] > num[u]) br.add(i); if (e >= 0 && low[v] >= num[u]) cut.add(u); } else if (num[v] < num[u]) { order.push([u, v, i, 0]); low[u] = Math.min(low[u], num[v]); } } if (e < 0 && c > 1) cut.add(u); })(0, -1);
	} while (++tries < 500 && !(br.size >= 2 && br.size <= 5 && cut.size >= 2));
	const { nd, ln } = paintGraph(s, P, E, { names: false, r: 13 }); s.say("Walk through the graph and keep the tree"); yield 1700; nd[0].tone("k", 100);
	for (const [u, v, i, tree] of order) { if (tree) { ln[i].hot(6); nd[v].tone("k", 100).bump(); } else ln[i].set({ dash: [5, 5] }).to({ ca: .9 }, 200); yield tree ? 230 : 130; }
	yield 500; nd.forEach(o => o.tone("w")); ln.forEach(l => l.set({ dash: null }).cold(3)); s.say(`${plural(br.size, "bridge")}: without it the graph falls apart`.replace("bridges: without it", "bridges: without one of them")); yield 300; [...br].forEach((i, j) => ln[i].to({ wd: 13, ca: 1, col: WHITE }, 300, out, j * 200)); yield 1900;
	[...cut].forEach((u, j) => nd[u].tone("k", 200, j * 200).to({ r: 18 }, 300, back, j * 200)); s.say(`${plural(cut.size, "cut vertex").replace("vertexs", "vertices")}: the same for nodes`); yield 2300;
};

F["graph/span_tree"] = function* (s) {
	const { P, E } = s.web(5, 3, { x0: 36, x1: 444, y0: 40, y1: 280, jit: 14 }), n = P.length, w = s.some(range(1, 60), E.length), p = range(n), f = x => p[x] === x ? x : p[x] = f(p[x]), { nd, ln } = paintGraph(s, P, E, { names: false, r: 11 });
	const T = E.map(([a, b], i) => s.box(...lerp(P[a], P[b], .5), 27, 20, w[i], "g", { fs: 14, rad: 5 }).in(500 + i * 25)); s.say("Take the edges from cheap to expensive"); yield 1900; let tot = 0, c = 0;
	for (const i of range(E.length).sort((a, b) => w[a] - w[b])) {
		if (c === n - 1) break; const a = f(E[i][0]), b = f(E[i][1]); T[i].bump(); if (a === b) { s.say(`${w[i]} closes a cycle: skip it`); ln[i].to({ ca: .15 }, 200); T[i].to({ a: .35 }, 200); yield 480; continue; }
		p[a] = b; c++; tot += w[i]; s.say(`${w[i]} joins two parts: take it`); ln[i].hot(8); T[i].tone("k"); E[i].forEach(u => nd[u].tone("k")); yield 520;
	}
	yield 300; range(E.length).forEach(i => { if (T[i].n !== "k") { T[i].die(); ln[i].to({ ca: .08 }, 300); } }); s.say(`${n - 1} edges, total weight ${tot}`); yield 2200;
};

F["graph/topo_sort"] = function* (s) {
	const { P, E: U } = s.web(5, 2, { x0: 40, x1: 440, y0: 40, y1: 170, jit: 14 }), n = P.length, rank = s.shuffle(range(n)), E = U.map(([a, b]) => rank[a] < rank[b] ? [a, b] : [b, a]), deg = Array(n).fill(0); E.forEach(([, b]) => deg[b]++);
	const { nd, ln } = paintGraph(s, P, E, { names: false, arrow: 1, r: 17 }), name = "abcdefghij"; nd.forEach((o, i) => o.set({ t: deg[i], fs: 17 })); s.say("Each node counts the edges that still point to it"); yield 1700; const q = [], X = i => 240 + (i - (n - 1) / 2) * 48; range(n).forEach(i => s.box(X(i), 276, 42, 42, "", "d", { rad: 21 }).in(i * 30)); yield 500;
	const ready = i => { q.push(i); nd[i].tone("k").bump(); }; range(n).filter(i => !deg[i]).forEach(ready); s.say("A node with 0 can go first"); yield 900;
	for (let h = 0; h < q.length; h++) {
		const u = q[h]; nd[u].to({ x: X(h), y: 276 }, 560); nd[u].set({ t: "" }); s.say(h ? "Take the next node with 0, and remove its edges" : "Move it out, and remove its edges"); yield 260; E.forEach(([a, b], i) => { if (a === u) { ln[i].die(260); deg[b]--; nd[b].set({ t: deg[b] }).bump(); } }); yield 420; range(n).filter(i => !deg[i] && !q.includes(i)).forEach(ready); yield 300;
	}
	q.forEach((u, h) => nd[u].set({ t: h + 1 })); E.forEach(([a, b]) => { const i = q.indexOf(a), j = q.indexOf(b); s.link(nd[a], nd[b], { bend: -22 - (j - i) * 17, wd: 2.5, arrow: 1 }).in(200); }); s.say("Every edge points to the right"); yield 2400;
};

F["graph/twosat_graph"] = function* (s) {
	const n = 4, X = i => 78 + i * 108, at = l => [X(l >> 1), l & 1 ? 214 : 94], name = l => (l & 1 ? "¬" : "") + "abcd"[l >> 1]; let cl, E, C, ok, tries = 0;
	do { cl = range(5).map(() => { const [i, j] = s.some(range(n), 2); return [2 * i + s.int(0, 1), 2 * j + s.int(0, 1)]; }); E = cl.flatMap(([a, b]) => [[a ^ 1, b], [b ^ 1, a]]); C = tarjan(2 * n, E); ok = range(n).every(i => C.c[2 * i] !== C.c[2 * i + 1]); } while (++tries < 900 && !(ok && new Set(cl.map(c => [...c].sort().join())).size === 5 && new Set(cl.map(([a, b]) => [a >> 1, b >> 1].sort().join())).size === 5));
	const nd = range(2 * n).map(l => s.node(...at(l), name(l), "w", 23, { fs: 20 }).in(l * 60)), t = s.text(240, 24, "", 22, { fw: 750 }), L = []; s.say("Two nodes for every variable: true and false"); yield 1300;
	for (const [k, [a, b]] of cl.entries()) { t.set({ t: `${name(a)} or ${name(b)}` }).in(); s.say(`If ${name(a ^ 1)} then ${name(b)}, and if ${name(b ^ 1)} then ${name(a)}`); [E[2 * k], E[2 * k + 1]].forEach(([u, v]) => { const same = (u & 1) === (v & 1), far = Math.abs((u >> 1) - (v >> 1)); L.push(s.link(nd[u], nd[v], { arrow: 1, wd: 3, bend: same ? (far > 1 ? 24 * far : 12) * (u & 1 ? 1 : -1) * Math.sign((v >> 1) - (u >> 1)) * -1 : 0 }).in()); }); yield 1500; }
	t.set({ t: "" }); s.say("Components in topological order: the later literal of each pair is true"); yield 900;
	const val = range(n).map(i => C.c[2 * i] > C.c[2 * i + 1]); for (const i of range(n)) { nd[2 * i + (val[i] ? 0 : 1)].tone("k").bump(); nd[2 * i + (val[i] ? 1 : 0)].tone("d"); yield 420; }
	yield 400; for (const [a, b] of cl) { const good = [a, b].filter(l => val[l >> 1] === !(l & 1)); t.set({ t: `${name(a)} or ${name(b)}` }).bump(1); good.forEach(l => nd[l].bump()); s.say(`Holds, because ${good.map(name).join(" and ")} ${good.length > 1 ? "are" : "is"} true`); yield 780; }
	yield 900;
};

const twoRows = (s, n, m, E) => { const X = (i, k) => 240 + (i - (k - 1) / 2) * 68, A = range(n).map(i => s.node(X(i, n), 76, "", "w", 17).in(i * 40)), B = range(m).map(i => s.node(X(i, m), 244, "", "w", 17).in(200 + i * 40)); return { A, B, ln: E.map(([a, b], i) => s.link(A[a], B[b]).in(300 + i * 30)) }; };
const twoSides = (s, n, m) => { let E; do { E = []; range(n).forEach(i => range(m).forEach(j => { if (Math.abs(i - j * (n - 1) / (m - 1)) < 2.3 && s.rnd() < .46) E.push([i, j]); })); } while (E.length > 15 || range(n).some(i => !E.some(e => e[0] === i)) || range(m).some(j => !E.some(e => e[1] === j))); return E; };
/* one augmenting path as a list of edges, or null */
const augment = (E, u, ma, mb, seen = new Set()) => { for (const [i, [a, b]] of E.entries()) { if (a !== u || seen.has(b)) continue; seen.add(b); if (mb[b] < 0) return [i]; const r = augment(E, E[mb[b]][0], ma, mb, seen); if (r) return [i, mb[b], ...r]; } return null; };

F["graph/matching"] = function* (s) {
	const n = 6, m = 6; let E, long, tries = 0; const run = () => { const ma = Array(n).fill(-1), mb = Array(m).fill(-1), out = []; range(n).forEach(u => { const p = augment(E, u, ma, mb); out.push(p); p?.forEach((e, j) => { if (!(j & 1)) { ma[E[e][0]] = e; mb[E[e][1]] = e; } }); }); return out; };
	do { E = twoSides(s, n, m); long = run(); } while (++tries < 400 && !(long.some(p => p?.length >= 5) || long.filter(p => p?.length >= 3).length > 1)); const { A, B, ln } = twoRows(s, n, m, E), on = new Set(); s.say("Pair up the two rows, each node at most once"); yield 1600;
	for (const [u, p] of long.entries()) {
		A[u].tone("k").bump(); yield 260; if (!p) { s.say("No way to a free partner: this node stays alone"); yield 900; A[u].tone("d"); continue; }
		s.say(p.length > 1 ? `A path of ${p.length} edges to a free node: swap taken and free edges on it` : "There is a free partner"); for (const [j, e] of p.entries()) { ln[e].to({ wd: 8, ca: 1, col: j & 1 ? s.D : WHITE }, 180); (j & 1 ? A[E[e][0]] : B[E[e][1]]).bump(); yield p.length > 1 ? 300 : 160; } yield p.length > 1 ? 500 : 60;
		p.forEach((e, j) => j & 1 ? on.delete(e) : on.add(e)); E.forEach((e, i) => { ln[i].to(on.has(i) ? { wd: 8, ca: 1, col: INK } : { wd: 2.5, ca: .55, col: INK }, 260); }); on.forEach(i => { A[E[i][0]].tone("k"); B[E[i][1]].tone("k"); }); yield 480;
	}
	s.say(`${on.size} pairs, and no augmenting path is left: this is the maximum`); yield 2000;
};

F["graph/min_vertex_cover"] = function* (s) {
	const n = 6, m = 6; let E, ma, mb, tries = 0; do { E = twoSides(s, n, m); ma = Array(n).fill(-1); mb = Array(m).fill(-1); range(n).forEach(u => augment(E, u, ma, mb)?.forEach((e, j) => { if (!(j & 1)) { ma[E[e][0]] = e; mb[E[e][1]] = e; } })); } while (++tries < 600 && ma.filter(e => e >= 0).length !== 4);
	const { A, B, ln } = twoRows(s, n, m, E); s.say("Which nodes touch every edge?"); yield 1300; ma.forEach(e => e >= 0 && ln[e].hot(8)); s.say("Start with a maximum matching"); yield 1300; const za = new Set(range(n).filter(i => ma[i] < 0)), zb = new Set(); let q = [...za]; q.forEach(u => A[u].tone("d").bump()); s.say("Mark the free nodes on top"); yield 1000;
	s.say("Go down on free edges, go up on matched ones"); while (q.length) { const nx = []; for (const u of q) E.forEach(([a, b], i) => { if (a === u && ma[a] !== i && !zb.has(b)) { zb.add(b); s.dot(A[a], B[b], 380); B[b].tone("d", 200, 380); if (mb[b] >= 0) { const c = E[mb[b]][0]; if (!za.has(c)) { za.add(c); nx.push([c, b]); } } } }); yield 460; nx.forEach(([c, b]) => { s.dot(B[b], A[c], 380); A[c].tone("d", 200, 380); }); if (nx.length) yield 460; q = nx.map(x => x[0]); }
	yield 400; const ca = range(n).filter(i => !za.has(i)), cb = [...zb]; A.forEach((o, i) => o.tone(ca.includes(i) ? "k" : "w")); B.forEach((o, i) => o.tone(cb.includes(i) ? "k" : "w")); [...ca.map(i => A[i]), ...cb.map(i => B[i])].forEach(o => o.to({ r: 21 }, 300, back)); s.say("Take the unmarked nodes on top and the marked ones below"); yield 1500;
	ln.forEach(l => l.cold()); E.forEach((_, i) => ln[i].to({ wd: 6, ca: 1 }, 160, out, i * 70).to({ wd: 2.5, ca: .55 }, 200, out, i * 70 + 200)); yield E.length * 70 + 300; s.say(`${ca.length + cb.length} nodes touch all ${E.length} edges, as many as there are pairs`); yield 2000;
};

F["graph/build_bipartite"] = function* (s) {
	let P, E, n, side, tries = 0; do { const w = s.web(5, 3, { x0: 40, x1: 440, y0: 40, y1: 280, jit: 14 }); P = w.P; n = P.length; const T = spanning(s, n, w.E), { d } = bfs(adjOf(n, T.map(i => w.E[i])), 0); side = d.map(x => x & 1); E = w.E.filter(([a, b], i) => T.includes(i) || side[a] !== side[b]); } while (++tries < 200 && Math.abs(sum(side) - n / 2) > 2);
	const { nd, ln } = paintGraph(s, P, E, { names: false }), { q, pe, pv } = bfs(adjOf(n, E), 0); nd.forEach(o => o.tone("d", 0)); s.say("Can two colours be enough?"); yield 1500;
	for (const u of q) { if (pe[u] >= 0) { ln[pe[u]].hot(5); s.dot(nd[pv[u]], nd[u], 180); yield 190; } nd[u].tone(side[u] ? "k" : "w").bump(); yield 140; }
	s.say("Neighbours always differ, so there are two sides"); yield 1300; const S = [0, 1].map(c => range(n).filter(i => side[i] === c).sort((a, b) => P[a][0] - P[b][0])); S.forEach((a, c) => a.forEach((i, j) => nd[i].to({ x: 240 + (j - (a.length - 1) / 2) * Math.min(66, 420 / a.length), y: c ? 250 : 70 }, 900))); ln.forEach(l => l.cold()); yield 1100; s.say("With an odd cycle this would fail"); yield 1900;
};

F["graph/eulerian"] = function* (s) {
	const [P, E] = s.pick([
		[[[150, 290], [330, 290], [330, 130], [150, 130], [240, 34]], [[0, 1], [1, 2], [2, 3], [3, 0], [0, 2], [1, 3], [2, 4], [4, 3]]],
		[[[240, 26], [370, 100], [370, 220], [240, 294], [110, 220], [110, 100]], [[0, 1], [1, 2], [2, 3], [3, 4], [4, 5], [5, 0], [0, 2], [2, 4], [4, 0], [1, 3], [3, 5], [5, 1]]],
		[[[60, 160], [150, 50], [150, 270], [240, 160], [330, 50], [330, 270], [420, 160]], [[0, 1], [0, 2], [1, 3], [2, 3], [3, 4], [3, 5], [4, 6], [5, 6], [1, 2], [4, 5], [1, 4], [2, 5]]],
	]), n = P.length, g = adjOf(n, E), odd = range(n).filter(i => g[i].length & 1), used = new Set(), it = Array(n).fill(0), g2 = g.map(a => s.shuffle(a)), way = [], st = [[odd[0] ?? 0, -1]];
	while (st.length) { const [u, e] = st.at(-1); while (it[u] < g2[u].length && used.has(g2[u][it[u]][1])) it[u]++; if (it[u] === g2[u].length) { way.push([u, e]); st.pop(); } else { const [v, i] = g2[u][it[u]]; used.add(i); st.push([v, i]); } } way.reverse();
	const nd = P.map((p, i) => s.node(...p, g[i].length, "w", 17).in(i * 60)); E.forEach(([a, b], i) => s.link(nd[a], nd[b], { wd: 3, ca: .4 }).in(200 + i * 40)); s.say("How many edges end at every node?"); yield 1700; odd.forEach(i => nd[i].tone("k").bump()); s.say(odd.length ? "Two nodes are odd: start at one, end at the other" : "All are even: the walk comes back to its start"); yield 1700;
	const pen = s.node(...P[way[0][0]], "", "k", 11, { z: 6 }).in(); yield 300; for (let k = 1; k < way.length; k++) { const a = P[way[k - 1][0]], b = P[way[k][0]], ms = 200 + dist(a, b) * 2; s.path([a, b], { wd: 10, z: 1, col: WHITE }).in(0, ms); pen.to({ x: b[0], y: b[1] }, ms); s.say(`Edge ${k} of ${E.length}, without lifting the pen`); yield ms + 60; }
	pen.die(); s.say("Every edge exactly once"); yield 1700;
};

F["graph/euler_tour"] = function* (s) {
	const n = 8, par = s.tree(n, 3, 4), kids = kidsOf(par), depth = u => u ? 1 + depth(par[u]) : 0, pos = spread(kids, [0], { y0: 34, dy: Math.min(58, 200 / Math.max(...range(n).map(depth))), most: 84 }), nd = pos.map((p, i) => s.node(...p, i, "w", 17).in(i * 60)); range(1, n).forEach(i => s.link(nd[par[i]], nd[i]).in(i * 60)); s.say("Walk around the tree and write down every node on the way"); yield 1500;
	const w = s.node(...pos[0], "", "n", 23, { ring: 4, z: 5 }).in(), X = i => 240 + (i - n + 1) * 30, C = []; const put = u => { const c = s.box(...pos[u], 26, 28, u, "k", { z: 2 }); c.to({ x: X(C.length), y: 290 }, 460); c.u = u; C.push(c); nd[u].tone("k"); }; put(0); yield 500;
	const go = function* (u) { for (const v of kids[u]) { w.to({ x: pos[v][0], y: pos[v][1] }, 380); yield 390; put(v); yield 190; yield* go(v); w.to({ x: pos[u][0], y: pos[u][1] }, 380); yield 390; put(u); yield 190; } }; yield* go(0); w.die(); yield 600;
	let a, b; do { a = s.int(1, n - 1); b = s.int(1, n - 1); } while (C.findIndex(c => c.u === a) >= C.findIndex(c => c.u === b) || par[b] === a); const i = C.findIndex(c => c.u === a), j = C.findIndex(c => c.u === b), top = C.slice(i, j + 1).reduce((p, c) => depth(c.u) < depth(p.u) ? c : p); nd.forEach(o => o.tone("w")); C.forEach((c, k) => c.tone(k >= i && k <= j ? "w" : "d")); nd[a].tone("k"); nd[b].tone("k"); s.say(`Between ${a} and ${b}, the highest node is ${top.u}`); yield 1100; top.tone("k").bump(); nd[top.u].tone("k").bump(1.4); s.say(`So ${top.u} is the lowest common ancestor of ${a} and ${b}`); yield 2100;
};

const looseTree = (s, cols, rows, p) => { const w = s.web(cols, rows, p), T = spanning(s, w.P.length, w.E); return { P: w.P, E: T.map(i => w.E[i]) }; };

F["graph/centroid_tree"] = function* (s) {
	const { P, E } = looseTree(s, 6, 3, { x0: 34, x1: 446, y0: 36, y1: 284, jit: 14 }), n = P.length, g = adjOf(n, E), { nd, ln } = paintGraph(s, P, E, { names: false, r: 13 }), gone = new Set(), par = Array(n).fill(-1), lev = Array(n).fill(0); s.say("Find the node whose removal leaves only parts of half the size"); yield 1900;
	const parts = u => { const { q } = bfs(g, u, v => !gone.has(v)); return q; }, center = q => q.find(u => { gone.add(u); const ok = g[u].every(([v]) => gone.has(v) || parts(v).length <= q.length >> 1); gone.delete(u); return ok; }); let now = [[0, -1]], d = 0;
	while (now.length) { const nx = []; for (const [r, p] of now) { const c = center(parts(r)); par[c] = p; lev[c] = d; nd[c].tone("k").bump().set({ t: d + 1 }).to({ r: d ? 15 : 20 }, 300, back); } for (const c of range(n).filter(i => nd[i].n === "k" && lev[i] === d)) { gone.add(c); g[c].forEach(([v, i]) => { if (!gone.has(v)) { nx.push([v, c]); } ln[i].to({ ca: .16 }, 400); }); } s.say(d ? `Level ${d + 1}: do the same in every part` : `Level 1: the parts have at most ${n >> 1} nodes`); yield d ? 1050 : 1500; now = nx; d++; }
	s.say(`These levels are a new tree, only ${d} levels deep`); const kids = kidsOf(par), pos = spread(kids, [par.indexOf(-1)], { y0: 40, dy: 240 / (d - 1), most: 60 }); ln.forEach(l => l.die()); move(nd, pos, 1000); yield 1000; par.forEach((p, i) => p >= 0 && s.link(nd[p], nd[i]).in()); yield 2100;
};

F["graph/tree_diameter"] = function* (s) {
	const { P, E } = looseTree(s, 6, 3, { x0: 34, x1: 446, y0: 36, y1: 284, jit: 14 }), n = P.length, g = adjOf(n, E), { nd, ln } = paintGraph(s, P, E, { names: false, r: 14 }); let r = s.int(0, n - 1); s.say("Start anywhere"); yield 1700;
	for (const round of [0, 1]) {
		const { d, pe, pv, q } = bfs(g, r), far = d.indexOf(Math.max(...d)); nd[r].tone("k").bump(); for (const u of q) { nd[u].set({ t: d[u] }); if (u !== r) nd[u].bump(1.3); yield 90; } nd[far].tone("k").bump(1.4); s.say(round ? `The farthest node from there is ${d[far]} away: this is the diameter` : `The farthest node, ${d[far]} away, is one end of the diameter`); yield 1500;
		if (round) { for (let u = far; u !== r; u = pv[u]) { ln[pe[u]].hot(9); nd[u].tone("k"); yield 150; } nd[r].tone("k"); } else { nd[r].tone("w"); nd.forEach(o => o.set({ t: "" })); s.say("Start again from that end"); yield 700; r = far; }
	}
	yield 1900;
};

/* ================================================================ flow */

/* s, two layers of three nodes, t; every pipe is as wide as its capacity */
const network = (s, most) => {
	const P = [[34, 160], [168, 52], [168, 160], [168, 268], [312, 52], [312, 160], [312, 268], [446, 160]], E = [[0, 1], [0, 2], [0, 3], [4, 7], [5, 7], [6, 7]].map(e => [...e, s.int(4, most)]);
	for (const i of range(3)) for (const j of range(3)) if (i === j || (Math.abs(i - j) === 1 && s.rnd() < .55)) E.push([1 + i, 4 + j, s.int(2, most)]);
	return { P, E: E.map(([a, b, c]) => ({ a, b, c, f: 0, w: s.int(1, 9) })) };
};
const pipes = (s, P, E, tag) => {
	const nd = P.map((p, i) => s.node(...p, i ? i === P.length - 1 ? "t" : "" : "s", i && i < P.length - 1 ? "w" : "k", i && i < P.length - 1 ? 13 : 19, { fs: 19 }).in(i * 60)), wd = x => x * 2.3 + 2;
	E.forEach((e, i) => { e.out = s.link(nd[e.a], nd[e.b], { wd: wd(e.c), col: WHITE, ca: 1, z: 0 }).in(200 + i * 30); e.in = s.link(nd[e.a], nd[e.b], { wd: 0, ca: 1 }); const d = dist(P[e.a], P[e.b]), u = [(P[e.b][0] - P[e.a][0]) / d, (P[e.b][1] - P[e.a][1]) / d], m = lerp(P[e.a], P[e.b], e.a && e.b < 7 && u[1] ? .3 : .5), o = wd(e.c) / 2 + 11 + Math.abs(u[1]) * 9; e.tag = s.box(m[0] + u[1] * o, m[1] - u[0] * o, 40, 18, tag(e), "n", { fs: 15, fw: 750 }).in(400 + i * 30); });
	const show = () => E.forEach(e => { e.in.to({ wd: e.f ? e.f * 2.3 + (e.f === e.c ? 2 : 0) : 0 }, 320); e.tag.set({ t: tag(e) }); }); return { nd, show };
};
/* residual arcs: [to, edge, +1 or -1] */
const residual = (n, E) => { const g = range(n).map(() => []); E.forEach((e, i) => { if (e.f < e.c) g[e.a].push([e.b, i, 1]); if (e.f) g[e.b].push([e.a, i, -1]); }); return g; };
const push = function* (s, way, nd, E, ms = 260) { let u = 0; for (const [v, i, d] of way) { E[i].in.to({ ca: 1 }, 1); s.dot(nd[u], nd[v], ms, "k", 9); yield ms; u = v; } };

F["flow/max_flow"] = function* (s) {
	const { P, E } = network(s, 9), { nd, show } = pipes(s, P, E, e => `${e.f}/${e.c}`); s.say("Push as much as possible from s to t, a pipe is as wide as its capacity"); yield 1900; let tot = 0;
	while (true) {
		const g = residual(8, E), from = Array(8).fill(null), q = [0]; for (const u of q) for (const [v, i, d] of g[u]) if (v && !from[v]) { from[v] = [u, i, d]; q.push(v); } if (!from[7]) break; const way = []; for (let v = 7; v; v = from[v][0]) way.unshift([v, from[v][1], from[v][2]]);
		const b = Math.min(...way.map(([, i, d]) => d > 0 ? E[i].c - E[i].f : E[i].f)); s.say(`Push ${b} along a shortest path, now ${tot += b} in total`); yield* push(s, way, nd, E); way.forEach(([, i, d]) => E[i].f += d * b); show(); yield 520;
	}
	const g = residual(8, E), S = [0]; for (const u of S) for (const [v] of g[u]) if (!S.includes(v)) S.push(v); yield 400; blob(s, S.map(u => P[u]), { a: 0, wd: 62, col: s.D, fill: s.D }).to({ a: 1 }, 500); S.forEach(u => nd[u].tone("k")); s.say("Dark: what s can still reach. The pipes that leave it are full"); yield 1900;
	const cut = E.filter(e => S.includes(e.a) && !S.includes(e.b)); E.forEach(e => { if (!cut.includes(e)) { e.out.to({ ca: .35 }, 300); e.in.to({ ca: .35 }, 300); e.tag.to({ a: .3 }, 300); } else e.tag.bump(1.4); }); s.say(`They are the minimum cut: ${cut.map(e => e.c).join(" + ")} = ${tot}`); yield 2400;
};

F["flow/dijkstra_min_cost_flow"] = function* (s) {
	const { P, E } = network(s, 7), { nd, show } = pipes(s, P, E, e => `$${e.w}`); s.say("Now every unit of flow pays the price of each pipe"); yield 1900; let tot = 0, pay = 0;
	while (true) {
		const D = Array(8).fill(1e9), from = Array(8).fill(null), g = residual(8, E); D[0] = 0; for (const _ of range(8)) range(8).forEach(u => D[u] < 1e9 && g[u].forEach(([v, i, d]) => { const w = D[u] + d * E[i].w; if (w < D[v]) { D[v] = w; from[v] = [u, i, d]; } })); if (D[7] > 1e8) break;
		const way = []; for (let v = 7; v; v = from[v][0]) way.unshift([v, from[v][1], from[v][2]]); const b = Math.min(...way.map(([, i, d]) => d > 0 ? E[i].c - E[i].f : E[i].f)); tot += b; pay += b * D[7]; s.say(`The cheapest path costs $${D[7]}: push ${b} for $${b * D[7]}`); way.forEach(([, i]) => E[i].tag.bump(1.4)); yield 420; yield* push(s, way, nd, E, 240); way.forEach(([, i, d]) => E[i].f += d * b); show(); yield 520;
	}
	s.say(`${tot} units for $${pay}. Paths only get more expensive, so no cheaper way exists`); yield 2300;
};

F["flow/network_simplex"] = function* (s) {
	/* no capacities: start with a random tree that carries the flow, then pivot until no edge can lower the cost */
	let P, U, n, E, T, tries = 0, steps; const total = () => sum(E.map(e => e.f * e.w));
	const solve = (E, T0) => {
		const T = new Set(T0), log = []; for (let k = 0; k < 12; k++) {
			const g = range(n).map(() => []); T.forEach(i => { g[E[i].a].push([E[i].b, i, 1]); g[E[i].b].push([E[i].a, i, -1]); }); const pi = Array(n).fill(null), up = []; pi[0] = 0; const q = [0]; for (const u of q) for (const [v, i, d] of g[u]) if (pi[v] === null) { pi[v] = pi[u] + d * E[i].w; up[v] = [u, i, d]; q.push(v); }
			const red = E.map((e, i) => T.has(i) ? 0 : e.w + pi[e.a] - pi[e.b]), inn = red.indexOf(Math.min(...red)); if (red[inn] >= 0) return log; const path = v => { const r = []; for (; v; v = up[v][0]) r.push([up[v][1], up[v][2]]); return r; }; let A = path(E[inn].a), B = path(E[inn].b); while (A.length && B.length && A.at(-1)[0] === B.at(-1)[0]) { A.pop(); B.pop(); }
			/* the flow goes a -> b on the new edge, then back to a on the tree */
			const cyc = [[inn, 1], ...B.map(([i, d]) => [i, -d]), ...A.map(([i, d]) => [i, d])], dec = cyc.filter(([, d]) => d < 0); const b = Math.min(...dec.map(([i]) => E[i].f)), outE = dec.find(([i]) => E[i].f === b)[0]; cyc.forEach(([i, d]) => E[i].f += d * b); T.delete(outE); T.add(inn); log.push({ inn, outE, cyc, b, gain: -red[inn] * b });
		} return null;
	};
	do {
		const w = s.web(4, 3, { x0: 46, x1: 434, y0: 44, y1: 276, jit: 14 }); P = w.P; U = w.E; n = P.length; T = spanning(s, n, U); const sup = s.ints(n, -4, 4); sup[0] -= sum(sup); E = U.map(([a, b]) => s.rnd() < .5 ? { a, b, f: 0, w: s.int(1, 9) } : { a: b, b: a, f: 0, w: s.int(1, 9) }); const g = adjOf(n, T.map(i => U[i])); let ok = true;
		(function go(u, p) { let c = sup[u]; for (const [v, k] of g[u]) if (v !== p) { const x = go(v, u), i = T[k]; if (!x) ok = false; Object.assign(E[i], x > 0 ? { a: v, b: u, f: x } : { a: u, b: v, f: -x }); c += x; } return c; })(0, -1); steps = ok ? solve(E.map(e => ({ ...e })), T) : null;
	} while (++tries < 4000 && !(steps && steps.length >= 2 && steps.length <= 4 && steps.every(x => x.b > 0 && x.cyc.length <= 7)));
	const nd = P.map((p, i) => s.node(...p, "", "w", 13).in(i * 50)), ln = E.map((e, i) => s.link(nd[e.a], nd[e.b], { arrow: 1 }).in(200 + i * 30)), tag = E.map((e, i) => s.box(...lerp(P[e.a], P[e.b], .46), 26, 19, `$${e.w}`, "g", { fs: 14 }).in(400 + i * 30)), on = new Set(T); s.say("Every edge has a price"); yield 1900;
	const paint = () => ln.forEach((l, i) => l.to(on.has(i) ? { wd: 5 + E[i].f * .9, ca: 1, col: INK } : { wd: 2.5, ca: .5, col: INK }, 300)); paint(); let cost = total(); s.say(`All flow runs on a spanning tree, it costs $${cost}`); yield 1800;
	for (const { inn, outE, cyc, b, gain } of steps) { ln[inn].to({ wd: 8, col: WHITE, ca: 1 }, 250); tag[inn].bump(1.4); s.say("This edge closes a cycle that lowers the cost"); yield 1200; for (const [i, d] of cyc) { s.dot(nd[d > 0 ? E[i].a : E[i].b], nd[d > 0 ? E[i].b : E[i].a], 250, "w", 8); yield 250; } cyc.forEach(([i, d]) => E[i].f += d * b); on.delete(outE); on.add(inn); paint(); s.say(`Push ${b} around it, one edge runs empty and leaves the tree: $${cost -= gain}`); yield 1700; }
	s.say(`No edge can help any more: $${cost} is the minimum`); yield 2000;
};

F["flow/flow_graph"] = function* (s) {
	const c = 7, A = [92, 160], B = [388, 160], X = i => 240 + (i - 3) * 27, nd = [s.node(...A, "u", "k", 34, { fs: 26 }).in(), s.node(...B, "v", "k", 34, { fs: 26 }).in()]; s.link(nd[0], nd[1], { bend: -70, arrow: 1, wd: 5, ca: 1 }).in(200); s.link(nd[1], nd[0], { bend: -70, arrow: 1, wd: 5, ca: 1 }).in(200); const top = [], low = [], t1 = s.text(240, 34, "", 20, { fw: 750 }), t2 = s.text(240, 288, "", 20, { fw: 750 });
	const say = () => { t1.set({ t: `u → v can take ${top.length}` }); t2.set({ t: `v → u can take ${low.length}` }); }; yield 500; range(c).forEach(i => top.push(s.box(X(i), 112, 22, 22, "", "w", { rad: 5 }).in(i * 60))); say(); s.say("An edge with capacity 7, and its twin with capacity 0"); yield 1900;
	const shift = (from, to, y, k) => { const m = from.splice(-k); m.forEach((b, i) => { b.to({ x: X(to.length), y }, 620, io, i * 90); to.push(b); }); say(); }; s.say("Push 4: the twin can now give 4 back"); s.dot(nd[0], nd[1], 800, "w", 10); shift(top, low, 208, 4); yield 2000; s.say("Push 2 on the twin: that cancels flow instead of adding any"); s.dot(nd[1], nd[0], 800, "w", 10); shift(low, top, 112, 2); yield 2000; const k = s.int(1, 4); s.say(`Push ${k} more: ${5 - k} left, ${2 + k} to give back`); s.dot(nd[0], nd[1], 800, "w", 10); shift(top, low, 208, k); yield 1900; s.say("Both together always hold 7"); yield 900;
};
