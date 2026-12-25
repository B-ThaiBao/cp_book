/* ================================================================ data structures */

F["ds/seg_tree"] = function* (s) {
	const n = 16, w = 28, v = s.ints(n, 1, 9), box = [], X = (l, r) => 16 + (l + r) / 2 * w;
	s.say("Every bar keeps the sum of the numbers below it");
	for (let d = 0, len = n; len; d++, len >>= 1) for (let l = 0; l < n; l += len) box[(n + l) / len] = s.box(X(l, l + len), 38 + d * 44, len * w - 4, 34, sum(v.slice(l, l + len)), "w").in((4 - d) * 130 + l * 12);
	yield 1300;
	const line = s.box(X(0, n), 250, 0, 7, "", "k"), lab = s.text(X(0, n), 278, "", 17);
	for (const l of [s.int(1, 3), s.int(4, 7)]) {
		const r = s.int(l + 6, 15), hit = [];
		s.say(`Sum of [${l}, ${r})`); line.to({ x: X(l, r), w: (r - l) * w - 4 }); lab.set({ t: `[${l}, ${r})` }).to({ x: X(l, r) });
		yield 600;
		const go = function* (p, a, b) {
			if (b <= l || r <= a) return;
			if (l <= a && b <= r) { hit.push(p); box[p].tone("k").bump(1.1); yield 230; return; }
			box[p].tone("d"); yield 130;
			yield* go(2 * p, a, (a + b) / 2); yield* go(2 * p + 1, (a + b) / 2, b);
		};
		yield* go(1, 0, n);
		s.say(`${hit.map(p => box[p].t).join(" + ")} = ${sum(hit.map(p => box[p].t))}, only ${hit.length} nodes`);
		yield 1800; box.forEach(b => b.tone("w")); yield 300;
	}
	line.die(); lab.die();
	const i = s.int(0, n - 1), add = s.int(2, 9);
	s.say(`Add ${add} at ${i}: one node on each level changes`);
	for (let p = n + i; p; p >>= 1) { box[p].set({ t: box[p].t + add }).tone("k").bump(1.12); yield 300; }
	yield 700; box.forEach(b => b.tone("w")); yield 200;
};

F["ds/binary_indexed_tree"] = function* (s) {
	const n = 16, w = 28, v = [0, ...s.ints(n, 1, 9)], X = i => 2 + i * w, low = i => i & -i, bar = [];
	for (const i of range(1, n + 1)) {
		s.box(X(i), 276, 24, 24, v[i], "d", { fs: 14 }).in(i * 20);
		bar[i] = s.box((X(i - low(i) + 1) + X(i)) / 2, 230 - lg(low(i)) * 46, low(i) * w - 4, 34, sum(v.slice(i - low(i) + 1, i + 1)), "w").in(300 + i * 30);
	}
	s.say("The bar that ends at i sums the last lowbit(i) numbers");
	yield 1700;
	const r = s.pick([7, 11, 13, 14, 15]), take = [];
	for (let i = r; i; i -= low(i)) { s.say(`Sum of the first ${r} numbers: take bar ${i}`); bar[i].tone("k").bump(1.1); take.push(bar[i].t); yield 700; }
	s.say(`${take.join(" + ")} = ${sum(take)}, one bar for each 1 in ${r.toString(2)}`);
	yield 2000; bar.forEach(b => b.tone("w")); yield 350;
	const p = s.pick([1, 3, 5, 6, 9]), d = s.int(1, 9);
	for (let i = p; i <= n; i += low(i)) { s.say(`Add ${d} at ${p}: bar ${i} covers it`); bar[i].set({ t: bar[i].t + d }).tone("k").bump(1.1); yield 560; }
	yield 900; bar.forEach(b => b.tone("w")); yield 200;
};

F["ds/sparse_table"] = function* (s) {
	const n = 14, w = 32, X = i => 240 + (i - (n - 1) / 2) * w, y = k => 208 - k * 50, T = [s.ints(n, 1, 99)], C = [];
	s.say("Level 0 is the array"); C[0] = T[0].map((x, i) => s.box(X(i), y(0), w - 4, 36, x).in(i * 25)); yield 900;
	for (let k = 1; 1 << k <= n; k++) {
		s.say(`Level ${k}: the minimum of every ${1 << k} neighbours`); T[k] = []; C[k] = [];
		for (let i = 0; i + (1 << k) <= n; i++) { T[k][i] = Math.min(T[k - 1][i], T[k - 1][i + (1 << k - 1)]); C[k][i] = s.box(X(i), y(k), w - 4, 36, T[k][i], "p").in(); yield 45; }
		yield 400;
	}
	for (const l of [s.int(0, 2), s.int(3, 6)]) {
		const r = s.int(l + 5, n - (l < 3 ? 2 : 0)), k = lg(r - l), q = r - (1 << k), a = T[k][l], b = T[k][q];
		s.say(`Minimum of [${l}, ${r})`); range(l, r).forEach(i => C[0][i].tone("k", 200, (i - l) * 25)); yield 800;
		const lines = [[l, 243], [q, 257]].map(([i, y]) => s.box(X(i) + ((1 << k) - 1) * w / 2, y, (1 << k) * w - 4, 8, "", "k").in());
		C[k][l].tone("k").bump(); C[k][q].tone("k").bump();
		s.say(`Two blocks of ${1 << k} cover it: min(${a}, ${b}) = ${Math.min(a, b)}`);
		yield 2200; lines.forEach(i => i.die()); C[0].forEach(c => c.tone("w")); C[k].forEach(c => c.tone("p")); yield 300;
	}
};

F["ds/range_min_query"] = function* (s) {
	const n = 20, B = 5, v = s.shuffle(range(1, n + 1)), X = i => 240 + (i - (n - 1) / 2) * 21 + ((i / B | 0) - 1.5) * 10, base = 232;
	const bar = v.map((x, i) => s.bar(X(i), base, 17, 18 + x * 9, "", "w").in(i * 25)), least = (l, r) => range(l, r).reduce((a, b) => v[b] < v[a] ? b : a, l);
	s.say("The array is cut into blocks"); yield 1200;
	for (const _ of range(3)) {
		const l = s.int(0, 3), r = s.int(17, n), a = s.int(0, 1) * B + l, b = r;
		const part = [[a, (a / B + 1 | 0) * B], [(a / B + 1 | 0) * B, 15], [15, b]].filter(([x, y]) => x < y);
		s.say(`Minimum of [${a}, ${b})`); bar.forEach((x, i) => x.tone(i >= a && i < b ? "w" : "d")); yield 500;
		const line = part.map(([x, y], j) => s.box((X(x) + X(y - 1)) / 2, 246, X(y - 1) - X(x) + 17, 8, "", "k").in(j * 150));
		yield 700; s.say("A bit mask answers inside a block, a sparse table answers for whole blocks");
		const c = part.map(([x, y]) => least(x, y)); c.forEach(i => bar[i].tone("k")); yield 1500;
		const m = least(a, b); c.forEach(i => i !== m && bar[i].tone("w")); const t = s.text(X(m), base - bar[m].h - 14, v[m], 18).in();
		s.say(`The smallest of ${part.length} candidates is ${v[m]}, at index ${m}`); yield 1500;
		t.die(); line.forEach(i => i.die()); bar.forEach(b => b.tone("w")); yield 300;
	}
};

F["ds/swag"] = function* (s) {
	const n = 13, w = 34, v = s.ints(n, 10, 99), X = i => 240 + (i - (n - 1) / 2) * w, least = (l, r) => Math.min(...v.slice(l, r)), P = [];
	const A = v.map((x, i) => s.box(X(i), 66, w - 4, 38, x, "d").in(i * 25)); let l = 0, m = 0, r = 0;
	const win = s.box(X(0), 66, 0, 48, "", "n", { ring: 3, rad: 10 }), tail = s.box(X(0), 136, 0, 38, "", "k"), ans = s.text(240, 236, "", 54, { fw: 800 }), what = s.text(240, 280, "minimum of the window", 16).in();
	const show = () => {
		win.to({ x: (X(l) + X(r - 1)) / 2, w: (r - l) * w + 6 }, 260); tail.set({ t: m < r ? least(m, r) : "" }).to({ x: m < r ? (X(m) + X(r - 1)) / 2 : X(r) - w / 2, w: m < r ? (r - m) * w - 4 : 0 }, 260); ans.set({ t: l < r ? least(l, r) : "" });
	};
	yield 700;
	for (const c of "+++-+-+-++--+-+--+-") {
		if (c === "+" && r < n) { s.say("Push: the back only keeps one minimum"); A[r++].tone("w"); show(); yield 520; }
		if (c === "-" && r - l > 1) {
			if (l === m) {
				s.say("The front is empty: turn the back over once"); for (let i = r - 1; i >= l; i--) { P[i] = s.box(X(i), 136, w - 4, 38, least(i, r), "w").in(); m = i; tail.set({ t: "" }).to({ w: 0 }, 200); yield 110; } m = r; show(); yield 500;
			}
			s.say("Pop: the next minimum of the front is already there"); A[l].tone("d"); P[l].die(); l++; show(); yield 620;
		}
	}
	yield 400;
};

F["ds/wavelet"] = function* (s) {
	/* after bit b the numbers stand in 8 >> b parts, one for every value of the bits from b up */
	const n = 12, X = (j, v = 0, b = 3) => 240 + (j - (n - 1) / 2) * 35 + ((v >> b) - ((8 >> b) - 1) / 2) * 6, y = d => 40 + d * 80;
	let cur = s.ints(n, 0, 7).map((v, i) => s.box(X(i), y(0), 30, 30, v, "w", { v }).in(i * 30)); s.say("Split the numbers by one bit at a time, the highest first"); yield 1300;
	for (const b of [2, 1, 0]) {
		const bit = c => c.v >> b & 1; cur.forEach((c, i) => c.tone(bit(c) ? "k" : "w", 200, i * 20));
		s.say(b === 2 ? "Bit 2: numbers that have it go right, the others go left" : `Bit ${b}: the same again inside every part`); yield 1000;
		cur = range(8 >> b).flatMap(g => cur.filter(c => c.v >> b === g)).map((c, j) => { const d = s.box(c.x, c.y, 30, 30, c.v, "w", { v: c.v }).to({ x: X(j, c.v, b), y: y(3 - b) }, 640, io, j * 24); s.link(c, d, { wd: 1.8 }); return d; });
		yield 1150;
	}
	s.say("Sorted after three levels. Each level only has to store one bit per number"); cur.forEach((c, i) => c.tone("k", 200, i * 30)); yield 1200;
};

F["ds/cartesian_tree"] = function* (s) {
	const n = 11, v = s.shuffle(range(1, n + 1)), L = [], st = [];
	const nd = v.map((x, i) => s.node(240 + (i - 5) * 42, 28 + (x - 1) * 26.4, x, "d").in(i * 35));
	const join = (c, p) => { L[c]?.die(180); L[c] = s.link(nd[p], nd[c]).in(); };
	s.say("Every number stands at its height, small ones on top"); yield 1000;
	for (const i of range(n)) {
		let last = -1; nd[i].tone("k").bump(); yield 260;
		while (st.length && v[st.at(-1)] > v[i]) { last = st.pop(); nd[last].tone("w"); s.say(`${v[last]} is bigger than ${v[i]}, so it leaves the stack`); yield 300; }
		if (last >= 0) join(last, i); if (st.length) join(i, st.at(-1)); st.push(i); yield 380;
	}
	yield 300; st.forEach((i, j) => j && nd[i].tone("w")); s.say("Each parent is smaller than its children, and 1 is the root"); yield 1200;
};

F["ds/disjoint_set"] = function* (s) {
	const n = 11, par = range(n), size = Array(n).fill(1), kids = range(n).map(() => []), L = [], tag = s.shuffle(range(n));
	const roots = () => range(n).filter(i => par[i] === i).sort((a, b) => a - b), pos = () => spread(kids, roots(), { y0: 60, dy: 66, most: 46 });
	const nd = pos().map(([x, y], i) => s.node(x, y, tag[i]).in(i * 40)); s.say("Eleven sets, each has one member"); yield 1100;
	const find = x => par[x] === x ? x : find(par[x]);
	for (const [a, b] of [[0, 1], [2, 3], [4, 5], [1, 3], [6, 7], [8, 9], [5, 7], [3, 7], [9, 10]]) {
		let x = find(a), y = find(b); if (size[x] < size[y]) [x, y] = [y, x];
		s.say(`Merge the sets of ${tag[a]} and ${tag[b]}: the smaller tree goes below the other root`); nd[x].tone("k"); nd[y].tone("k"); yield 330;
		par[y] = x; size[x] += size[y]; kids[x].push(y); L[y] = s.link(nd[x], nd[y]).in(); move(nd, pos()); yield 560; nd[x].tone("w"); nd[y].tone("w");
	}
	const u = range(n).map(i => [i, (function d(x) { return par[x] === x ? 0 : 1 + d(par[x]); })(i)]).sort((a, b) => b[1] - a[1])[0][0], way = [];
	s.say(`Find the root of ${tag[u]}`); yield 500;
	for (let x = u; ; x = par[x]) { way.push(x); nd[x].tone("k").bump(); if (par[x] === x) break; L[x].hot(); yield 380; }
	yield 500; s.say("On the way back every visited node moves right below the root"); const r = way.at(-1);
	for (const x of way.slice(0, -2)) { kids[par[x]] = kids[par[x]].filter(k => k !== x); par[x] = r; kids[r].push(x); L[x].die(); L[x] = s.link(nd[r], nd[x]).in().hot(); }
	move(nd, pos(), 700); yield 1700; nd.forEach(x => x.tone("w")); L.forEach(l => l.cold()); yield 300;
};

F["ds/indexed_set"] = function* (s) {
	const N = 64, has = new Set(s.some(range(3, 63), 9)), up = [has]; up[1] = new Set([...has].map(x => x >> 2)); up[2] = new Set([...up[1]].map(x => x >> 2));
	const X = (d, i) => { const w = 4 ** d * 7; return 16 + (i + .5) * w; }, y = d => 214 - d * 74, C = [];
	for (const d of [0, 1, 2]) C[d] = range(N >> 2 * d).map(i => s.box(X(d, i), y(d), 4 ** d * 7 - (d ? 4 : 1.6), 44, "", up[d].has(i) ? "k" : "p", { rad: d ? 6 : 1.5 }).in(d * 300 + i * (d ? 20 : 6)));
	s.say("A dark cell on the bottom row is a member. A dark cell above has members below"); yield 2100;
	for (const from of s.some(range(0, 58), 3).sort((a, b) => a - b)) {
		const next = [...has].sort((a, b) => a - b).find(x => x > from); if (next === undefined) continue;
		const p = s.node(X(0, from), 262, "", "w", 7, { ring: 3 }).in(), t = s.text(X(0, from), 288, from, 17).in(); s.say(`Which member comes after ${from}?`); yield 700;
		let d = 0, i = from; const inWord = () => range(i + 1, (i >> 2) * 4 + 4).find(j => up[d].has(j));
		while (inWord() === undefined && d < 2) { d++; i >>= 2; p.to({ x: X(d, i), y: y(d) }, 380); s.say("Nothing on the right in this word: go up"); yield 560; }
		let j = inWord(); const lit = [];
		while (true) { C[d][j].tone("w").bump(1.08); lit.push([d, j]); p.to({ x: X(d, j), y: y(d) }, 380); s.say(d ? "Found one: go down to its first member" : `${next} comes after ${from}`); yield 560; if (!d) break; d--; j = range(j * 4, j * 4 + 4).find(k => up[d].has(k)); }
		p.to({ y: 262 }); t.set({ t: next }).to({ x: X(0, next) }, 1); yield 1300; p.die(); t.die(); lit.forEach(([d, j]) => C[d][j].tone("k")); yield 260;
	}
};

F["ds/van_emde_boas_tree"] = function* (s) {
	const has = s.some(range(16), 6).sort((a, b) => a - b), cx = c => 72 + c * 112, X = x => cx(x >> 2) + ((x & 3) - 1.5) * 24, C = [], inC = c => has.filter(x => x >> 2 === c);
	s.box(240, 74, 128, 56, "", "p", { rad: 12 }).in(); const S = range(4).map(c => s.box(240 + (c - 1.5) * 28, 74, 24, 36, c, inC(c).length ? "k" : "w").in(80 * c));
	range(4).forEach(c => { s.link([240 + (c - 1.5) * 28, 96], [cx(c), 172], { wd: 2 }).in(300); s.box(cx(c), 206, 104, 68, "", "p", { rad: 12 }).in(300 + c * 80); });
	for (const x of range(16)) C[x] = s.box(X(x), 206, 21, 44, x, has.includes(x) ? "k" : "w", { fs: 13 }).in(500 + x * 25);
	s.text(240, 32, "which clusters are not empty", 15).in(300); s.say("16 numbers in 4 clusters, and a summary that is a smaller set of the same kind"); yield 2300;
	for (const x of s.some(range(15), 4)) {
		const h = x >> 2, here = inC(h).find(y => y > x), p = s.node(X(x), 262, "", "w", 7, { ring: 3 }).in(), t = s.text(X(x), 290, x, 17).in(); let ans;
		s.say(`Next member after ${x}: look at the largest member of cluster ${h}`); yield 1000;
		if (here !== undefined) { ans = here; s.say(`The answer is inside the same cluster: ${ans}`); }
		else {
			const c = range(h + 1, 4).find(c => inC(c).length); if (c === undefined) { s.say(`There is nothing after ${x}`); yield 1100; p.die(); t.die(); yield 250; continue; }
			p.to({ x: S[c].x, y: 74 }, 460); S[c].tone("w").bump(); s.say(`Nothing left there. The summary says that cluster ${c} is next`); yield 1100; ans = inC(c)[0]; s.say(`Its smallest member is ${ans}`); S[c].tone("k");
		}
		C[ans].tone("w").bump(); p.to({ x: X(ans), y: 262 }, 460); t.to({ x: X(ans) }, 460).set({ t: ans }); yield 1400; C[ans].tone("k"); p.die(); t.die(); yield 260;
	}
};

F["ds/order_statistic"] = function* (s) {
	const n = 15, v = s.some(range(1, 99), n).sort((a, b) => a - b), size = Array(n).fill(0), nd = [], L = [], mid = (l, r) => (l + r) >> 1;
	const make = (l, r, d, p) => { if (l >= r) return; const m = mid(l, r), x = 240 + (m - 7) * 30; size[m] = r - l; nd[m] = s.node(x, 50 + d * 68, v[m], "w", 19).in(m * 40); if (p >= 0) L[m] = s.link(nd[p], nd[m]).in(m * 40); make(l, m, d + 1, m); make(m + 1, r, d + 1, m); };
	make(0, n, 0, -1); const S = nd.map((o, i) => s.text(o.x + (L[i] && L[i].from.x < o.x ? 21 : -21), o.y - 17, size[i], 14, { fw: 800 }).in(700)); s.say("Every node knows the size of its subtree"); yield 1700;
	for (const k0 of s.some(range(n), 3)) {
		let l = 0, r = n, k = k0; const lit = []; s.say(`Find the element with ${k0} smaller ones`); yield 700;
		while (true) {
			const m = mid(l, r), left = m - l; nd[m].tone("k").bump(); lit.push(m); if (L[m] && lit.length > 1) L[m].hot(); yield 300;
			if (k === left) { s.say(`${left} on the left: this is it, ${v[m]}`); break; }
			if (k < left) { s.say(`${left} on the left, more than ${k}: go left`); r = m; } else { s.say(`${left} on the left are too few: go right for the other ${k - left - 1}`); k -= left + 1; l = m + 1; }
			yield 950;
		}
		yield 1300; lit.forEach(m => { nd[m].tone("w"); L[m]?.cold(); }); yield 250;
	}
};

F["ds/hash_map"] = function* (s) {
	const n = 16, at = i => [240 + 122 * Math.cos((i / n - .25) * 2 * Math.PI), 160 + 122 * Math.sin((i / n - .25) * 2 * Math.PI)], slot = Array(n).fill(null), key = { z: 4, fs: 19 };
	range(n).forEach(i => s.node(...at(i), "", "d", 21).in(i * 30)); const hint = s.text(240, 196, "", 16); s.say("Slots of a hash table, drawn as a ring"); yield 1000;
	let hits = 0;
	for (const [no, k] of s.some(range(100, 999), 9).entries()) {
		const full = range(n).filter(j => slot[j]), home = no > 2 && hits < 3 && s.rnd() < .6 ? s.pick(full) : s.int(0, n - 1); let i = home;
		const c = s.box(240, 154, 62, 34, k, "w", key).in(); hint.set({ t: `slot ${i}` }); s.say(`The hash of ${k} is slot ${i}`); yield 560;
		c.to({ x: at(i)[0], y: at(i)[1], w: 38, h: 26, fs: 15 }, 420); yield 460;
		if (slot[i]) hits++;
		while (slot[i]) { s.say(`Slot ${i} is taken: try the next one`); slot[i].bump(1.12); i = (i + 1) % n; c.to({ x: at(i)[0], y: at(i)[1] }, 300); yield 420; }
		slot[i] = c; c.home = home; yield 160;
	}
	hint.set({ t: "" }); const c = slot.find((c, i) => c && c.home !== i) || slot.find(Boolean); s.text(240, 160, `find ${c.t}`, 24, { fw: 750 }).in(); s.say(`Look up ${c.t}`); yield 700;
	for (let i = c.home; ; i = (i + 1) % n) { slot[i].tone("k").bump(); if (slot[i] === c) { s.say(`Found ${c.t} in slot ${i}`); break; } s.say(`Slot ${i} has another key: go on`); yield 650; }
	yield 1400;
};

F["ds/hilbert_curve"] = function* (s) {
	const n = 16, w = 16.5, at = (x, y) => [240 + (x - 7.5) * w, 160 - (y - 7.5) * w], pts = [], order = new Map();
	for (let d = 0; d < n * n; d++) { let x = 0, y = 0, t = d; for (let k = 1; k < n; k *= 2) { const rx = 1 & t / 2, ry = 1 & (t ^ rx); if (!ry) { if (rx) { x = k - 1 - x; y = k - 1 - y; } [x, y] = [y, x]; } x += k * rx; y += k * ry; t = t / 4 | 0; } pts.push(at(x, y)); order.set(x * n + y, d); }
	const q = s.some(range(n * n).filter(i => i % n > (i / n | 0)), 11).map(i => ({ d: order.get(i), p: at(i / n | 0, i % n) })).sort((a, b) => a.d - b.d);
	const nd = q.map(({ p }, i) => s.node(...p, "", "w", 10, { z: 5 }).in(s.int(0, 400))); s.text(240, 306, "left end", 15).in(); s.text(76, 160, "right end", 15).in(); s.say("Every query [L, R) is a point"); yield 1200;
	const ms = 5200, c = s.path(pts, { wd: 3.5, p: 0, ca: .9 }).to({ p: 1 }, ms, lin); s.say("Answer them in the order in which the Hilbert curve meets them");
	let t = 0; for (const [i, { d }] of q.entries()) { const at = d / (n * n - 1) * ms; yield at - t; t = at; nd[i].tone("k").set({ t: i + 1, r: 13 }).bump(); }
	yield ms - t + 200; c.to({ ca: .2 }); s.path(q.map(x => x.p), { wd: 5, z: 2 }).in(0, 1500); s.say("Neighbours on the curve are close, so both pointers move only a little"); yield 2200;
};

F["ds/bst/treap"] = function* (s) {
	const n = 12, pri = s.shuffle(range(n)), X = i => 240 + (i - 5.5) * 36, nd = pri.map((p, i) => s.node(X(i), 30 + p * 23.4, i, "w", 14).in(i * 35)); let L = {};
	/* the treap of [l, r): the best priority is the root */
	const build = (l, r, p, E) => { if (l >= r) return E; const m = range(l, r).reduce((a, b) => pri[b] < pri[a] ? b : a); if (p >= 0) E[`${p}-${m}`] = [p, m]; build(l, m, m, E); return build(m + 1, r, m, E); };
	const show = E => { let c = 0; for (const k in L) if (!E[k]) { L[k].die(); delete L[k]; } for (const k in E) if (!L[k]) { L[k] = s.link(nd[E[k][0]], nd[E[k][1]]).in(); c++; } return c; };
	s.say("Left to right is the order, top to bottom is a random priority"); yield 900; show(build(0, n, -1, {})); yield 1500;
	const all = Object.keys(build(0, n, -1, {})).length;
	for (const k of s.some(range(3, n - 2), 2)) {
		const cut = s.link([X(k) - 18, 12], [X(k) - 18, 308], { wd: 3, dash: [7, 7], ca: 1 }).in(); s.say(`Split before ${k}: only edges that cross the line change`); yield 900;
		show(build(k, n, -1, build(0, k, -1, {}))); nd.forEach((o, i) => o.to({ x: X(i) + (i < k ? -16 : 16) }, 500).tone(i < k ? "w" : "k")); yield 1700;
		s.say("Merge: walk down both sides and take the better priority"); nd.forEach((o, i) => o.to({ x: X(i) }, 500)); cut.die(); show(build(0, n, -1, {})); yield 900; nd.forEach(o => o.tone("w")); yield 900;
	}
};

F["ds/bst/splay_tree"] = function* (s) {
	const n = 11, L = Array(n).fill(-1), R = Array(n).fill(-1), P = Array(n).fill(-1), E = []; let root = -1;
	/* starts as a long zig-zag */
	let lo = 0, hi = n - 1, p = -1, side = 0; while (lo <= hi) { const u = s.rnd() < .5 ? lo++ : hi--; P[u] = p; if (p < 0) root = u; else if (u < p) L[p] = u; else R[p] = u; p = u; }
	const pos = () => inorder(L, R, [root], { y0: 26, dy: 26.6, most: 40 }), nd = pos().map(([x, y], i) => s.node(x, y, i, "w", 14).in(i * 35));
	const wire = () => { for (const u of range(n)) { const q = P[u]; if (E[u]?.from !== nd[q]) { E[u]?.die(160); E[u] = q >= 0 ? s.link(nd[q], nd[u]).in(120, 300) : null; } } };
	const rotate = x => { const p = P[x], g = P[p]; if (L[p] === x) { L[p] = R[x]; if (R[x] >= 0) P[R[x]] = p; R[x] = p; } else { R[p] = L[x]; if (L[x] >= 0) P[L[x]] = p; L[x] = p; } P[p] = x; P[x] = g; if (g < 0) root = x; else if (L[g] === p) L[g] = x; else R[g] = x; };
	wire(); s.say("A search tree that has become a long path"); yield 1500; const deep = p, step = function* (x) { rotate(x); wire(); move(nd, pos(), 480); yield 620; };
	for (const x of [deep, s.pick(range(n).filter(i => i !== deep))]) {
		nd[x].tone("k").bump(); s.say(`Touch ${x}: rotate it up to the root`); yield 700;
		while (P[x] >= 0) {
			const p = P[x], g = P[p]; if (g >= 0) { const same = (L[p] === x) === (L[g] === p); s.say(same ? "Same direction twice: rotate the parent first" : "A corner: rotate the node twice"); yield* step(same ? p : x); }
			yield* step(x);
		}
		s.say(`${x} is the root, and the nodes on its path are about half as deep`); yield 1500; nd[x].tone("w");
	}
};

F["ds/bst/link_cut_tree"] = function* (s) {
	const n = 13, par = s.tree(n, 3, 4), kids = kidsOf(par), fav = Array(n).fill(-1), E = [];
	const roots = () => range(n).filter(i => par[i] < 0), pos = () => spread(kids, roots(), { y0: 30, dy: Math.min(62, 262 / Math.max(1, ...range(n).map(depth))), most: 58, gap: .3 }), depth = u => par[u] < 0 ? 0 : 1 + depth(par[u]);
	const nd = pos().map(([x, y], i) => s.node(x, y, i).in(i * 35)); range(1, n).forEach(i => E[i] = s.link(nd[par[i]], nd[i]).in(i * 35));
	const paint = () => range(n).forEach(i => par[i] >= 0 && (fav[par[i]] === i ? E[i].hot(8) : E[i].cold()));
	range(n).forEach(i => { if (kids[i].length) fav[i] = s.pick([...kids[i], -1]); }); yield 700; paint(); s.say("Thick paths are kept in splay trees, thin edges join them"); yield 1700;
	const expose = function* (u) { fav[u] = -1; paint(); nd[u].tone("k").bump(); yield 260; for (let v = u; par[v] >= 0; v = par[v]) { fav[par[v]] = v; paint(); nd[par[v]].tone("k"); yield 330; } };
	for (const _ of range(2)) {
		const u = s.pick(range(n).filter(i => par[i] >= 0 && depth(i) > 1 && kids[i].length < 3)); s.say(`Expose ${u}: the way to the root becomes one path`); yield* expose(u); yield 900; nd.forEach(o => o.tone("w"));
		const p = par[u]; s.say(`Cut ${u} from ${p}`); kids[p] = kids[p].filter(k => k !== u); par[u] = -1; if (fav[p] === u) fav[p] = -1; E[u].die(); move(nd, pos(), 600); yield 1300;
		const sub = u => [u, ...kids[u].flatMap(sub)], mine = sub(u), q = s.pick(range(n).filter(i => !mine.includes(i) && i !== p && kids[i].length < 3)) ?? p;
		s.say(`Link ${u} to ${q}`); par[u] = q; kids[q].push(u); E[u] = s.link(nd[q], nd[u]).in(200); nd[q].tone("k"); nd[u].tone("k"); move(nd, pos(), 600); yield 1200; nd.forEach(o => o.tone("w")); paint(); yield 500;
	}
};

F["ds/heap/radix_heap"] = function* (s) {
	const B = 7, X = b => 240 + (b - 3) * 64, S = range(B).map(() => []), base = 262; let last = 0;
	const name = ["0", "1", "2–3", "4–7", "8–15", "16–31", "32–63"]; range(B).forEach(b => { s.box(X(b), base + 4, 56, 6, "", "k", { rad: 3 }).in(b * 40); s.text(X(b), base + 24, name[b], 15).in(b * 40); });
	const head = s.text(240, 30, "last popped key: 0", 19, { fw: 700 }).in(), b = x => x === last ? 0 : lg(x ^ last) + 1;
	const put = c => { const i = b(c.v); S[i].push(c); c.to({ x: X(i), y: base - 16 - (S[i].length - 1) * 29 }, 420); }, fresh = v => put(s.box(240, 60, 50, 25, v, "w", { v }).in());
	s.say("A key goes to a bucket by the highest bit that differs from the last popped key"); yield 900;
	for (const v of [s.int(3, 7), s.int(8, 15), s.int(16, 31), s.int(32, 63), s.int(8, 15), s.int(4, 7), s.int(16, 31), s.int(8, 15)]) { fresh(v); yield 300; } yield 700;
	for (const t of range(6)) {
		const i = range(B).find(i => S[i].length); if (i === undefined) break;
		if (i) { last = Math.min(...S[i].map(c => c.v)); head.set({ t: `last popped key: ${last}` }); s.say(`The smallest key of the first used bucket is ${last}: spread the bucket again around it`); const mv = S[i]; S[i] = []; mv.forEach(c => c.tone("k")); yield 650; mv.sort((a, b) => a.v - b.v).forEach(put); yield 700; mv.forEach(c => c.tone("w")); }
		const c = S[0].pop(); s.say(`Pop ${c.v}`); c.tone("k").to({ x: 240, y: 62 }, 420); yield 520; c.die(); if (t === 1 || t === 3) { const v = last + s.int(1, 63 - last > 12 ? 12 : Math.max(1, 63 - last)); if (v < 64) { s.say(`Push ${v}: a new key is never below the last popped one`); fresh(v); yield 800; } } yield 200;
	}
};

F["ds/heap/skew_heap"] = function* (s) {
	const n = 12, v = s.some(range(1, 60), n), L = Array(n).fill(-1), R = Array(n).fill(-1), E = {};
	const put = (a, b) => { if (a < 0) return b; if (b < 0) return a; if (v[a] > v[b]) [a, b] = [b, a]; const r = put(R[a], b); R[a] = L[a]; L[a] = r; return a; };
	let A = -1, B = -1; range(n).forEach(i => i & 1 ? A = put(A, i) : B = put(B, i));
	const deep = u => u < 0 ? 0 : 1 + Math.max(deep(L[u]), deep(R[u])), pos = roots => inorder(L, R, roots, { y0: 34, dy: Math.min(50, 250 / Math.max(1, ...roots.map(deep), 5)), most: 38 });
	const nd = pos([A, B]).map(([x, y], i) => s.node(x, y, v[i], "w", 15).in(i * 35)), wire = () => { const now = {}; range(n).forEach(u => [L[u], R[u]].forEach(c => { if (c >= 0) now[`${u}-${c}`] = [u, c]; })); for (const k in E) if (!now[k]) { E[k].die(); delete E[k]; } for (const k in now) E[k] ||= s.link(nd[now[k][0]], nd[now[k][1]]).in(100); };
	wire(); s.say("Two heaps, the smallest key of each is on top"); yield 1600;
	/* the same recursion as above, one level at a time */
	let a = A, b = B, top = -1, last = -1; const free = [];
	while (a >= 0 && b >= 0) {
		if (v[a] > v[b]) [a, b] = [b, a]; nd[a].tone("k").bump(); nd[b].tone("d"); s.say(`${v[a]} is smaller than ${v[b]}: it stays on top`); yield 760; nd[b].tone("w");
		const rest = R[a]; R[a] = L[a]; L[a] = -1; if (last < 0) top = a; else L[last] = a; last = a; a = rest; s.say("Swap its children, then go on with its old right child"); wire(); move(nd, pos([top, a, b])); yield 860;
	}
	L[last] = a >= 0 ? a : b; wire(); move(nd, pos([top]), 700); s.say("One heap, and the long side has moved to the left"); yield 1300; nd.forEach(o => o.tone("w")); nd[top].tone("k"); yield 700;
};
