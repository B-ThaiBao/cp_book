/* ================================================================ strings */

const M19 = { mono: 1, fs: 19, fw: 700 };
/* a string as a row of boxes */
const word = (s, t, y, w, p = {}) => s.row([...t], y, w, { mono: 1, fw: 700, fs: Math.min(21, w * .62), h: w - 3, gap: 3, ...p });

F["string/suffix_array"] = function* (s) {
	/* SA-IS with the sentinel $: place the sorted LMS suffixes, induce the L types, then the S types */
	const S = s.pick(["mississippi", "abracadabra", "barbapapa", "cocacola", "banana"]) + "$", n = S.length, w = Math.min(38, 456 / n), X = i => 240 + (i - (n - 1) / 2) * w, small = Array(n).fill(true), C = word(s, S, 46, w);
	for (let i = n - 2; i >= 0; i--) small[i] = S[i] < S[i + 1] || (S[i] === S[i + 1] && small[i + 1]); const lms = i => i > 0 && small[i] && !small[i - 1], abc = [...new Set(S)].sort(), start = {}, end = {}; let c = 0; for (const a of abc) { start[a] = c; c += [...S].filter(x => x === a).length; end[a] = c; }
	s.say("Mark every suffix: S if it is smaller than the next one, L if it is larger"); yield 900; const ty = small.map((x, i) => s.text(X(i), 82, x ? "S" : "L", 16, { fw: 750 }).in((n - i) * 60)); yield n * 60 + 500;
	abc.forEach(a => { s.box((X(start[a]) + X(end[a] - 1)) / 2, 190, (end[a] - start[a]) * w - 4, 44, "", "d", { rad: 7 }).in(); s.text((X(start[a]) + X(end[a] - 1)) / 2, 230, a, 19, { mono: 1, fw: 700 }).in(); }); s.say("One bucket for each first letter"); yield 1100;
	const SA = Array(n).fill(-1), box = Array(n).fill(null), fly = (j, i, tone) => { box[j]?.die(); SA[j] = i; box[j] = s.box(X(i), 46, w - 9, 32, i, tone, { z: 4, fs: 17, fw: 700 }).to({ x: X(j), y: 190 }, 420); };
	const L = range(n).filter(lms).sort((a, b) => S.slice(a) < S.slice(b) ? -1 : 1), tail = { ...end }; s.say("Take each S that follows an L, sorted, to the end of its bucket"); L.forEach(i => { C[i].tone("k"); ty[i].bump?.(); }); yield 900; for (const i of [...L].reverse()) { fly(--tail[S[i]], i, "k"); yield 200; } yield 700;
	const eye = s.node(X(0), 262, "", "k", 7).in(), head = { ...start }; s.say("Scan right: the suffix before each one, if it is an L, goes to the front"); for (let j = 0; j < n; j++) { eye.to({ x: X(j) }, 130); yield 130; const i = SA[j] - 1; if (SA[j] > 0 && !small[i]) { fly(head[S[i]]++, i, "w"); yield 260; } } yield 400;
	range(n).forEach(j => { if (SA[j] >= 0 && small[SA[j]] && SA[j] !== n - 1) { box[j].die(); SA[j] = -1; box[j] = null; } }); const t2 = { ...end }; s.say("Scan left: now the S types go to the end"); for (let j = n - 1; j >= 0; j--) { eye.to({ x: X(j) }, 130); yield 130; const i = SA[j] - 1; if (SA[j] > 0 && small[i]) { fly(--t2[S[i]], i, "w"); yield 260; } } eye.die(); yield 500;
	s.it.forEach(i => box.includes(i) || i.to({ a: 0 }, 300)); const dy = Math.min(29, 300 / n), Y = j => 160 + (j - (n - 1) / 2) * dy; box.forEach((b, j) => { b.tone("k").to({ x: 150, y: Y(j), w: 34, h: dy - 4, fs: 15 }, 700, io, j * 30); s.text(178, Y(j), S.slice(SA[j]), Math.min(19, dy * .72), { mono: 1, fw: 650, al: "left" }).in(500 + j * 30); }); s.say("All suffixes in sorted order, after two linear scans"); yield 2900;
};

F["string/prefix_function"] = function* (s) {
	const pi = P => { const r = [0]; for (let i = 1, j = 0; i < P.length; i++) { while (j && P[i] !== P[j]) j = r[j - 1]; if (P[i] === P[j]) j++; r[i] = j; } return r; }; let T, P, f, jumps, hit;
	do { P = range(s.int(5, 6)).map(() => s.pick("aab")).join(""); T = range(16).map(() => s.pick("aab")).join(""); f = pi(P); jumps = 0; hit = T.indexOf(P); for (let i = 0, j = 0; i < 16; i++) { while (j && (j === P.length || T[i] !== P[j])) { j = f[j - 1]; if (j) jumps++; } if (T[i] === P[j]) j++; } } while (hit < 4 || hit > 9 || jumps < 3 || jumps > 6 || !P.includes("b"));
	const w = 28, X = i => 30 + i * w, C = word(s, T, 92, w), Q = [...P].map((c, i) => s.box(X(i), 140, w - 3, w - 3, c, "w", { mono: 1, fw: 700, fs: 17 }).in(i * 30)), N = f.map((v, i) => s.text(X(i), 176, v, 16, { fw: 700 }).in(300 + i * 30)); s.text(18, 46, "text", 16, { al: "left" }).in(); const t = s.text(X(0) - 12, 206, "longest border of each prefix", 15, { al: "left" }).in(400); s.say(`Find ${P} in the text`); yield 1700; t.die(); let at = 0, j = 0;
	const slide = k => { at += k; Q.forEach((q, i) => q.to({ x: X(at + i) }, 420)); N.forEach((q, i) => q.to({ x: X(at + i) }, 420)); };
	for (let i = 0; i < T.length && at + P.length <= T.length + 3; i++) {
		while (true) {
			if (j < P.length && T[i] === P[j]) { C[i].tone("k", 100); Q[j].tone("k", 100); j++; yield 170; break; }
			if (!j) { C[i].bump(.8); s.say("No match, move on by one"); slide(1); yield 340; break; }
			C[i].tone("d", 100); N[j - 1].set({ fs: 24 }).to({ fs: 16 }, 700); s.say(`${j} letters match, their border is ${f[j - 1]} long: keep it, slide by ${j - f[j - 1]}`); yield 800; C[i].tone("w"); range(i - j, i - f[j - 1]).forEach(k => C[k].tone("w")); Q.forEach((q, k) => k >= f[j - 1] && q.tone("w")); slide(j - f[j - 1]); j = f[j - 1]; yield 520;
		}
		if (j === P.length) { s.say(`Found at index ${at}. The text pointer never moved back`); Q.forEach((q, k) => { q.bump(); C[at + k].bump(); }); yield 2200; return; }
	}
	yield 600;
};

F["string/z_function"] = function* (s) {
	let S, z; const n = 15, w = 30, X = i => 240 + (i - 7) * w; const zf = S => { const z = Array(n).fill(0); for (let i = 1, l = 0, r = 0; i < n; i++) { if (i < r) z[i] = Math.min(r - i, z[i - l]); while (i + z[i] < n && S[z[i]] === S[i + z[i]]) z[i]++; if (i + z[i] > r) l = i, r = i + z[i]; } return z; };
	do { S = range(n).map(() => s.pick("aabbc")).join(""); const k = s.int(4, 5); S = S.slice(0, k + 1) + S.slice(0, k) + S.slice(2 * k + 1); S = S.slice(0, n); z = zf(S); } while (Math.max(...z) < 4 || Math.max(...z) > 7 || z.filter(x => x > 1).length < 3);
	const C = word(s, S, 60, w), win = s.box(X(0), 60, 0, 40, "", "n", { ring: 4, rad: 9, a: 0 }), base = 268; range(n).forEach(i => s.box(X(i), base + 5, w - 5, 4, "", "k", { rad: 2 }).in(i * 25)); s.say("How far does each suffix agree with the start of the string?"); yield 1600; let l = 0, r = 0;
	for (let i = 1; i < n; i++) {
		let k = i < r ? Math.min(r - i, z[i - l]) : 0; const b = s.bar(X(i), base, w - 6, k * 22, "", "w"); if (k) { b.in(); s.say(`Inside the frame: copy z[${i - l}] = ${z[i - l]}${z[i - l] > r - i ? `, but at most ${r - i}` : ""}`); yield 520; } else { s.say(`Compare with the start, letter by letter`); C[i].bump(1.12); yield 170; }
		while (i + k < n && S[k] === S[i + k]) { C[k].tone("k", 90); C[i + k].tone("k", 90); k++; b.to({ h: k * 22 }, 140); yield 170; } C.forEach(c => c.tone("w", 160)); if (k) s.text(X(i), base - k * 22 - 13, k, 16, { fw: 750 }).in(); if (i + k > r && k) { l = i; r = i + k; win.to({ a: 1 }, 100).to({ x: (X(l) + X(r - 1)) / 2, w: k * w + 3 }, 260); } yield 150;
	}
	win.die(); s.say("Every letter was compared a constant number of times"); yield 1600;
};

F["string/manacher"] = function* (s) {
	const n = 15, w = 30, X = i => 240 + (i - 7) * w; let S, R; const run = S => { const R = [], out = []; let l = -1, r = -1; for (let z = 0; z < 2 * n - 1; z++) { const i = (z + 1) >> 1, j = z >> 1; let p = i >= r ? 0 : Math.min(r - i, R[2 * (l + r) - z]); const from = p; while (j + p + 1 < n && i - p - 1 >= 0 && S[j + p + 1] === S[i - p - 1]) p++; if (j + p > r) { l = i - p; r = j + p; } R[z] = p; out.push([z, from, p]); } return out; };
	do { const h = range(s.int(3, 5)).map(() => s.pick("abac")).join(""), m = [...h].reverse().join(""); S = (range(6).map(() => s.pick("abc")).join("") + h + (s.rnd() < .5 ? "" : s.pick("bc")) + m + range(9).map(() => s.pick("abc")).join("")).slice(s.int(1, 3)).slice(0, n); R = run(S); } while (Math.max(...R.map(([z, , p]) => 2 * p + (z & 1 ? 0 : 1))) < 7);
	const C = word(s, S, 276, w), len = ([z, , p]) => 2 * p + (z & 1 ? 0 : 1), arcs = []; s.say("Every arc is a palindrome"); yield 1300;
	for (const o of R) {
		const [z, from, p] = o, c = 240 + (z / 2 - 7) * w, a = z >> 1, b = (z + 1) >> 1; if (z % 2 === 0) C[a].tone("d", 80); if (from) s.say("Mirror of a known palindrome: start with its radius"); else if (p) s.say("Grow from the center");
		if (len(o) > 1) { const arc = s.free((g, i) => { g.beginPath(); g.arc(c, 256, Math.max(0, i.r), Math.PI, 2 * Math.PI); if (i.fill[3] > .01) { g.fillStyle = css(i.fill); g.fill(); } g.lineWidth = i.wd; g.strokeStyle = css(INK); g.stroke(); }, { r: from * w, wd: 3 }); arcs.push([len(o), arc, b - p, a + p]); for (let q = from + 1; q <= p; q++) { arc.to({ r: ((q - 1) * 2 + (z & 1 ? 0 : 1) + 2) * w / 2 }, 130); C[b - q].tone("k", 80); C[a + q].tone("k", 80); yield 150; } if (from === p) arc.to({ r: len(o) * w / 2 }, 160); yield 230; C.forEach(x => x.tone("w", 140)); } else { yield 55; C[a].tone("w", 140); }
	}
	const [m, arc, l, r] = arcs.sort((a, b) => b[0] - a[0])[0]; arcs.forEach(([, x]) => x !== arc && x.to({ wd: 1.5 }, 300)); arc.to({ fill: WHITE, wd: 6 }, 400).z = 0; s.messy = true; range(l, r + 1).forEach(i => C[i].tone("k")); s.say(`The longest one is ${S.slice(l, r + 1)}, ${m} letters`); yield 2300;
};

F["string/prefix_power_hash"] = function* (s) {
	const n = 15, w = 30, X = i => 240 + (i - 7) * w, k = s.int(5, 6), h = range(k).map(() => s.pick("abc")).join(""), i = s.int(0, 1), j = i + k + s.int(1, 2); let S = range(n).map(() => s.pick("abc")); [...h].forEach((c, q) => { S[i + q] = c; S[j + q] = c; }); if (S[i + k] === S[j + k]) S[j + k] = S[i + k] === "a" ? "b" : "a"; S = S.join("");
	const C = word(s, S, 160, w), MOD = 2147483647n, B = 911382323n, pre = [0n], pw = [1n]; [...S].forEach((c, q) => { pre.push((pre[q] * B + BigInt(c.charCodeAt())) % MOD); pw.push(pw[q] * B % MOD); }); const H = (l, r) => (((pre[r] - pre[l] * pw[r - l]) % MOD + MOD) % MOD).toString(16).padStart(8, "0"); s.say(`How long do the suffixes at ${i} and ${j} agree?`); yield 1200;
	const A = s.box(X(i), 122, 0, 8, "", "k"), D = s.box(X(j), 198, 0, 8, "", "k"), a = s.text(X(i) - w / 2, 92, "", 24, { ...M19, fs: 24, al: "left" }), b = s.text(X(j) - w / 2, 230, "", 24, { ...M19, fs: 24, al: "left" }); let lo = 0, hi = n - j;
	while (lo < hi) { const m = (lo + hi + 1) >> 1; A.to({ x: X(i) + (m - 1) * w / 2, w: m * w - 4 }, 380); D.to({ x: X(j) + (m - 1) * w / 2, w: m * w - 4 }, 380); s.say(`Compare the hashes of ${m} letters`); yield 480; a.set({ t: H(i, i + m) }).in(); b.set({ t: H(j, j + m) }).in(); yield 620; const same = S.slice(i, i + m) === S.slice(j, j + m); if (same) { range(lo, m).forEach(q => { C[i + q].tone("k"); C[j + q].tone("k"); }); lo = m; } else hi = m - 1; s.say(same ? `Equal: at least ${m} letters agree` : `Different: fewer than ${m} letters agree`); yield 1050; a.set({ t: "" }); b.set({ t: "" }); }
	A.to({ x: X(i) + (lo - 1) * w / 2, w: lo * w - 4 }, 300); D.to({ x: X(j) + (lo - 1) * w / 2, w: lo * w - 4 }, 300); s.say(`${lo} letters agree. Every hash took two lookups and one product`); yield 2100;
};

F["string/prefix_tree"] = function* (s) {
	const W0 = s.shuffle(s.pick([["car", "cart", "care", "cat", "cow", "do", "dog", "dot"], ["tea", "ten", "tent", "to", "top", "in", "inn", "ink"], ["she", "sheep", "shell", "sea", "seal", "to", "toe"]])), ch = [""], par = [-1], next = [{}], stop = [0], cnt = [0]; for (const w of W0) { let u = 0; for (const c of w) { if (!(c in next[u])) { next[u][c] = ch.length; ch.push(c); par.push(u); next.push({}); stop.push(0); cnt.push(0); } u = next[u][c]; } }
	const kids = next.map(o => Object.keys(o).sort().map(c => o[c])), D = Math.max(...W0.map(w => w.length)), pos = spread(kids, [0], { y0: 74, dy: Math.min(56, 222 / D), most: 62 }), nd = [s.node(...pos[0], "", "k", 12).in()], ln = [], head = s.text(240, 30, "", 26, { ...M19, fs: 26 }); yield 500;
	for (const w of W0) { head.set({ t: w }); s.say(`Insert ${w}`); let u = 0; cnt[0]++; for (const c of w) { const v = next[u][c]; if (!nd[v]) { nd[v] = s.node(...pos[v], c, "w", 16, { mono: 1, fw: 700, fs: 18 }).in(); ln[v] = s.link(nd[u], nd[v]).in(0, 260); } else nd[v].bump(1.15); u = v; cnt[v]++; yield 170; } stop[u] = 1; nd[u].tone("k"); yield 260; }
	head.set({ t: "" }); yield 400; let v; do v = s.int(1, ch.length - 1); while (cnt[v] < 3); let p = "", c = 0; for (let u = v; u; u = par[u]) p = ch[u] + p; head.set({ t: p + "…" }); s.say(`How many words start with ${p}?`); yield 800; const down = u => [u, ...kids[u].flatMap(down)]; for (const [k] of [...p].entries()) { let u = v; for (let q = p.length - 1 - k; q; q--) u = par[u]; ln[u].hot(7); yield 260; }
	for (const u of down(v)) { if (u !== v) ln[u].hot(5); if (stop[u]) { c++; nd[u].bump(1.4); head.set({ t: `${p}…  ${c}` }); } yield 210; } s.say(`${c} words. The node already stores this number`); yield 2100;
};

/* ================================================================ polynomials, modular numbers */

F["fft/fft"] = function* (s) {
	/* a real transform of length 8 modulo 17, where 2 has order 8 */
	const n = 8, p = 17, X = d => 62 + d * 119, Y = i => 30 + i * 37, rev = i => (i & 1) << 2 | i & 2 | i >> 2, a = s.ints(n, 0, 9), pw = (b, e) => { let r = 1; while (e--) r = r * b % p; return r; }; let v = range(n).map(i => a[rev(i)]), col = v.map((x, i) => s.node(X(0), Y(i), x, "w", 17, { fs: 17 }).in(i * 40)); v.forEach((_, i) => s.text(X(0) - 32, Y(i), `a${"₀₁₂₃₄₅₆₇"[rev(i)]}`, 17).in(i * 40));
	s.say("Eight coefficients, in bit-reversed order"); yield 1500;
	for (let d = 1, half = 1; half < n; d++, half *= 2) {
		const nx = []; range(n).forEach(i => { const lo = i & ~half, t = v[lo | half] * pw(2, (i & (half - 1)) * (n / half / 2)) % p; nx[i] = ((i & half ? v[lo] - t : v[lo] + t) % p + p) % p; }); const c2 = nx.map((x, i) => s.node(X(d), Y(i), "", "d", 17, { fs: 17 }).in(i * 20)); s.say(half === 1 ? "Combine neighbours: each pair gives a sum and a difference" : `Then blocks of ${half * 2}, with powers of the root in front of the lower half`);
		for (let b = 0; b < n; b += 2 * half) for (let k = 0; k < half; k++) { const i = b + k, j = i + half; for (const [x, y] of [[i, i], [i, j], [j, i], [j, j]]) s.link(col[x], c2[y], { wd: x === y ? 3 : 2.5, ca: .8 }).in(0, 300); col[i].tone("k"); col[j].tone("k"); yield 300; [i, j].forEach(q => c2[q].set({ t: nx[q] }).tone("w").bump()); yield 160; col[i].tone("w"); col[j].tone("w"); } v = nx; col = c2; yield 420;
	}
	range(n).forEach(i => { col[i].tone("k", 200, i * 40); s.text(X(3) + 34, Y(i), `A(2${sup(i)})`, 14).in(i * 40).x += 6; }); s.say("The values at all 8 powers of the root, in 3 passes"); yield 2400;
};

F["fft/berlekamp_massey"] = function* (s) {
	const p = 97, md = x => (x % p + p) % p, inv = a => { let r = 1, e = p - 2; a = md(a); for (; e; e >>= 1) { if (e & 1) r = r * a % p; a = a * a % p; } return r; }, [c, f] = s.pick([[[1, 1], [0, 1]], [[2, 1], [1, 1]], [[1, 2], [1, 3]], [[3, -1], [1, 2]], [[1, 1, 1], [0, 1, 1]], [[2, -1], [2, 5]]]), n = 10, A = [...f]; while (A.length < n) A.push(md(sum(c.map((x, j) => x * A.at(-1 - j)))));
	const X = i => 240 + (i - 4.5) * 46, row = A.map((x, i) => s.box(X(i), 76, 42, 42, "", "d", { fs: 19, fw: 700 }).in(i * 30)), what = s.text(240, 236, "", 24, { fw: 750 }), nice = x => { x = md(x); return x > p / 2 ? x - p : x; }; let C = [1], B = [1], L = 0, b = 1, m = 1;
	const show = () => { const t = C.slice(1, L + 1).map((x, j) => [nice(-x), j + 1]).filter(q => q[0]).map(([x, j], k) => `${x < 0 ? "− " : k ? "+ " : ""}${Math.abs(x) === 1 ? "" : Math.abs(x) + " · "}a[i−${j}]`).join(" "); what.set({ t: L ? `a[i] = ${t || "0"}` : "a[i] = 0" }).in(); }; show(); s.text(240, 284, "all numbers modulo 97", 15).in(); s.say("Guess the rule behind a sequence, one number at a time"); yield 1700;
	for (let i = 0; i < n; i++, m++) {
		const guess = md(-sum(range(1, L + 1).map(j => (C[j] ?? 0) * A[i - j]))), g = s.box(X(i), 140, 42, 42, guess, "w", { fs: 19, fw: 700 }).in(); s.say(`The rule expects ${guess}`); yield i > 5 ? 260 : 520; row[i].set({ t: A[i] }).tone("w").bump(); yield 200; const d = md(A[i] - guess); if (!d) { g.tone("k").to({ y: 76, a: 0 }, 420); row[i].tone("k", 200, 260); s.say(`${A[i]}, as expected`); yield 420; g.die(1); continue; }
		s.say(`It is ${A[i]}, not ${guess}: repair the rule with the last one that failed`); g.tone("d"); yield 900; const k = d * inv(b) % p, old = [...C]; while (C.length < B.length + m) C.push(0); B.forEach((x, j) => C[j + m] = md(C[j + m] - k * x)); if (2 * L <= i) { L = i + 1 - L; B = old; b = d; m = 0; } show(); g.die(); row[i].tone("w"); yield 900;
	}
	s.say(`A rule of length ${L} explains everything, and no shorter one does`); yield 2100;
};

F["fft/kitamasa"] = function* (s) {
	/* Fibonacci: x * x = x + 1, so x^e = a * x + b */
	const k = s.int(19, 38), bits = [...k.toString(2)].map(Number), X = i => 26 + i * 428 / k, y = 176; s.text(240, 32, `term ${k} of 1, 1, 2, 3, 5, 8, …`, 19, { fw: 700 }).in(); const Bt = bits.map((b, i) => s.box(240 + (i - (bits.length - 1) / 2) * 36, 74, 32, 32, b, "w", { fs: 19, fw: 700 }).in(i * 60));
	s.link([X(0), y], [X(k), y], { wd: 4, ca: 1 }).in(0, 700); range(k + 1).forEach(i => s.box(X(i), y, 3, i % 5 ? 10 : 20, "", "k", { rad: 1.5 }).in(200 + i * 15)); [0, k].forEach(i => s.text(X(i), y + 28, i, 17, { fw: 700 }).in(300)); s.say(`Read ${k} in binary: double at every bit, add one at a 1`); yield 1800;
	let e = 0, a = 0, b = 1; const at = s.node(X(0), y, "", "w", 11, { ring: 4 }).in(), f = s.text(240, 252, "x⁰ = 1", 28, { fw: 750 }), num = x => x.toLocaleString("en").replace(/,/g, " "); yield 500; const set = () => f.set({ t: e ? `x${sup(e)} = ${a === 1 ? "" : num(a) + " · "}x${b ? ` + ${num(b)}` : ""}` : "x⁰ = 1" });
	for (const [i, bit] of bits.entries()) { Bt[i].tone("k").bump(); if (e) { const o = e; s.say(`Square it: ${o} → ${2 * o}, and replace x² by x + 1`); s.link([X(o), y - 8], [X(2 * o), y - 8], { bend: -Math.min(40, 10 + o * 3), arrow: 1, wd: 3.5, ca: 1 }).in(0, 460); at.to({ x: X(2 * o) }, 460); [a, b] = [a * a + 2 * a * b, a * a + b * b]; e *= 2; yield 480; set(); yield 520; } if (bit) { s.say(`This bit is 1: multiply by x once more, ${e} → ${e + 1}`); at.to({ x: X(e + 1) }, 260); [a, b] = [a + b, a]; e++; yield 280; set(); yield 620; } }
	s.say(`Put in the first terms: the answer is ${num(a)}, after ${bits.length - 1} squarings instead of ${k} steps`); at.tone("k").bump(1.5); yield 2400;
};

F["mod/modnum"] = function* (s) {
	const m = 97, R = 142, at = (i, r = R) => [240 + r * Math.sin(i / m * 2 * Math.PI), 160 - r * Math.cos(i / m * 2 * Math.PI)], N = s.add("free", { v: 1, on: 0, draw(g, o) { g.lineWidth = 1.7; g.strokeStyle = css(INK); g.globalAlpha *= .8 * o.on; g.beginPath(); for (let i = 1; i < m; i++) { g.moveTo(...at(i)); g.lineTo(...at(i * o.v)); } g.stroke(); } }); range(m).forEach(i => s.node(...at(i), "", "w", 3.6).in(i * 9)); s.say("The numbers modulo 97 on a circle"); yield 1600; N.set({ on: 1 });
	for (const k of [2, 3, 4, 5]) { N.to({ v: k }, k === 2 ? 2600 : 1500); s.say(`Join every i with ${k} · i`); yield k === 2 ? 3300 : 2100; }
	const a = s.pick([3, 5, 7, 8, 11, 13]), inv = range(1, m).find(x => x * a % m === 1); N.to({ on: .16 }, 400); s.say(`Division works too: 1/${a} is the point that ${a} · i sends to 1`); yield 700; const l = s.link(at(inv), at(1), { wd: 6, ca: 1 }).in(0, 700), put = (i, t) => { s.node(...at(i), "", "k", 8, { z: 5 }).in(); s.text(...at(i, R + (i === 1 ? 13 : 0)), t, 1); const q = at(i, R - 26); s.box(q[0], q[1], 40, 25, t, "k", { fs: 17, fw: 750, z: 5 }).in(); }; put(inv, inv); yield 700; put(1, 1); s.say(`${a} · ${inv} = ${a * inv} = ${(a * inv - 1) / m} · 97 + 1, so 1/${a} = ${inv}`); yield 2600;
};

/* ================================================================ tools */

F["misc/ska_sort"] = function* (s) {
	const n = 16, w = 28.5, X = i => 240 + (i - 7.5) * w, y = 162, v = s.some(range(10, 60), n), dig = x => x.v / 10 | 0; let B = v.map((x, i) => s.box(X(i), y, w - 4, 36, x, "w", { v: x, fw: 700 }).in(i * 30)); s.say("Count how many numbers start with 1, 2, 3, 4 and 5"); yield 1300; const cnt = range(6).map(d => B.filter(b => dig(b) === d).length), next = [], end = []; let c = 0; range(1, 6).forEach(d => { next[d] = c; c += cnt[d]; end[d] = c; }); const from = [...next];
	range(1, 6).forEach(d => { if (cnt[d]) { const x = (X(from[d]) + X(end[d] - 1)) / 2; s.box(x, y + 30, cnt[d] * w - 5, 7, "", "k", { rad: 3 }).in(d * 90); s.text(x, y + 52, `${d}x`, 18, { fw: 750 }).in(d * 90); } }); s.say("Now every group knows its place"); yield 1500;
	for (const d of range(1, 6)) while (next[d] < end[d]) { const i = next[d], b = B[i], t = dig(b); if (t === d) { b.tone("k", 120); next[d]++; yield 90; continue; } const j = next[t]++, o = B[j]; s.say(`${b.v} belongs to group ${t}: swap it into the next free place`); b.to({ y: y - 46 }, 130).to({ x: X(j) }, 240, io, 110).to({ y }, 130, io, 330); o.to({ y: y + 10 }, 130).to({ x: X(i) }, 240, io, 110).to({ y }, 130, io, 330); B[j] = b; B[i] = o; yield 480; b.tone("k", 120); }
	s.say("Same again inside every group, with the last digit"); yield 700; const S = [...B].sort((a, b) => a.v - b.v); S.forEach((b, i) => { if (B[i] !== b) b.to({ x: X(i) }, 520, io, i * 40).to({ y: y - 30 }, 220, out, i * 40).to({ y }, 260, io, i * 40 + 260); b.tone("w", 200, 500 + i * 60); }); yield 2100; s.say("Sorted without comparing two numbers"); yield 1600;
};

F["misc/io"] = function* (s) {
	const n = 14, w = 31, X = i => 240 + (i - (n - 1) / 2) * w, nums = []; let str = ""; while (str.length < 30) { const x = s.pick([s.int(1, 9), s.int(10, 99), s.int(100, 999), s.int(1000, 9999), -s.int(1, 99)]); nums.push(x); str += x + " "; } str = str.slice(0, 28); s.text(20, 40, "input", 17, { al: "left" }).in(); const tape = s.text(78, 40, str, 17, { ...M19, fs: 17, al: "left" }).in(); s.box(240, 132, n * w + 12, 44, "", "d", { rad: 10 }).in(); s.text(20, 92, "buffer", 17, { al: "left" }).in(); s.say("Reading one character at a time from the system is slow"); yield 1500;
	const eye = s.node(X(0), 172, "", "k", 6).in(), outs = []; let cur = "", ox = 0; const done = () => { if (!cur || cur === "-") return; const b = s.box(eye.x, 172, 18 + cur.length * 12, 32, cur.replace("-", "−"), "k", { fs: 19, fw: 700, x: eye.x }); if (ox + b.w > 440) { outs.splice(0).forEach(o => o.die()); ox = 0; } b.to({ x: 20 + ox + b.w / 2, y: 250 }, 420); ox += b.w + 8; outs.push(b); cur = ""; };
	for (const part of [str.slice(0, n), str.slice(n)]) { s.say("Fill the whole buffer with one call"); tape.set({ t: str.slice(part === str.slice(0, n) ? n : 2 * n) }); const C = [...part].map((c, i) => s.box(78 + i * 10, 40, w - 4, 34, c === " " ? "" : c, "w", { ...M19 }).to({ x: X(i), y: 132 }, 520, io, i * 14)); eye.to({ x: X(0) }, 200); yield 900; s.say("Then parse the numbers from memory"); for (const [i, c] of [...part].entries()) { eye.to({ x: X(i) }, 90); yield 95; if (c === " ") done(); else { cur += c; C[i].tone("k", 90); } yield 60; } C.forEach(c => c.die()); yield 260; }
	done(); s.say("Printing works the same way, in the other direction"); yield 1900;
};

F["misc/tensor"] = function* (s) {
	const A = 2, B = 3, C = 4, n = A * B * C, u = 31, w = 18.6, X = i => 240 + (i - (n - 1) / 2) * w, H = range(n).map(i => s.add("free", { h: 0, a: 1, draw() {}, z: -3 })), P = (i, j, k) => [240 + (k - j) * u * .87 - 13, 74 + (k + j) * u * .5 + i * 78 - 8];
	const face = (g, pts, c) => { g.beginPath(); g.moveTo(...pts[0]); pts.slice(1).forEach(q => g.lineTo(...q)); g.closePath(); g.fillStyle = css(c); g.fill(); };
	s.free(g => { for (let i = A - 1; i >= 0; i--) for (let j = 0; j < B; j++) for (let k = 0; k < C; k++) { const [x, y0] = P(i, j, k), h = H[i * B * C + j * C + k].h, y = y0 - h * 8, a = u * .84, b = u * .475, d = 15; face(g, [[x, y], [x + a, y + b], [x, y + 2 * b], [x - a, y + b]], mix(WHITE, INK, h)); face(g, [[x - a, y + b], [x, y + 2 * b], [x, y + 2 * b + d], [x - a, y + b + d]], mix(s.P, INK, h * .85)); face(g, [[x + a, y + b], [x, y + 2 * b], [x, y + 2 * b + d], [x + a, y + b + d]], mix(s.D, INK, h * .7)); } }).in; const F0 = range(n).map(i => s.box(X(i), 290, w - 2.5, 26, "", "w", { rad: 3 }).in(i * 25)); [0, 1].forEach(i => s.text(84, 116 + i * 78, `t[${i}]`, 20, { ...M19 }).in()); s.say("A 2 × 3 × 4 tensor is one block of 24 numbers"); yield 1400;
	const lit = (i, on, ms = 160) => { H[i].to({ h: on }, ms, out); F0[i].tone(on ? "k" : "w", ms); }; for (const i of range(n)) { lit(i, 1, 90); if (i > 2) lit(i - 3, 0, 260); yield 85; } range(n - 3, n).forEach(i => lit(i, 0)); yield 400;
	for (const _ of range(3)) { const [i, j, k] = [s.int(0, 1), s.int(0, 2), s.int(0, 3)], o = i * 12 + j * 4 + k; range(12).forEach(q => lit(i * 12 + q, 1)); s.say(`t[${i}] is a view of 12 numbers`); yield 900; range(12).forEach(q => (q >> 2) !== j && lit(i * 12 + q, 0)); s.say(`t[${i}][${j}] is a view of 4`); yield 900; range(4).forEach(q => q !== k && lit(i * 12 + j * 4 + q, 0)); s.say(`t[${i}][${j}][${k}] is at ${i} · 12 + ${j} · 4 + ${k} = ${o}`); yield 1700; lit(o, 0); yield 250; }
};

F["misc/compressor"] = function* (s) {
	const big = [s.int(3, 9), s.int(700, 999) * 1e5, s.int(200, 340) * 1e6 + 7, s.int(390, 480) * 1e6, s.int(700, 760) * 1e6 + 1, 1e9], v = s.shuffle([...big, s.pick(big.slice(1, 5)), s.pick(big.slice(1, 5))]), n = v.length, X = x => 34 + x / 1e9 * 412, sorted = [...new Set(v)].sort((a, b) => a - b), Z = i => 240 + (i - (sorted.length - 1) / 2) * 64, f = x => x.toLocaleString("en").replace(/,/g, " ");
	const cell = v.map((x, i) => s.box(240 + (i % 4 - 1.5) * 112, 40 + (i >> 2) * 42, 106, 34, f(x), "w", { fs: 14, fw: 700 }).in(i * 50)); const line = s.link([24, 196], [456, 196], { wd: 4, ca: 1 }).in(); s.say("Eight values up to a billion, too big for an array index"); yield 1500;
	const dot = v.map((x, i) => s.node(cell[i].x, cell[i].y, "", "k", 9, { a: 0 }).to({ a: 1 }, 100, out, i * 60).to({ x: X(x), y: 196 }, 620, io, i * 60)); yield 1500; s.say("Sort them and drop the duplicates"); yield 1000; dot.forEach((d, i) => d.to({ x: Z(sorted.indexOf(v[i])), r: 20 }, 900)); line.to({ a: 0 }, 400); yield 950; const first = sorted.map(x => v.indexOf(x)); dot.forEach((d, i) => first.includes(i) ? d.set({ t: sorted.indexOf(v[i]), fs: 20 }).bump() : d.die(1)); s.say("Only the order counts, so each value becomes its rank"); yield 1500;
	v.forEach((x, i) => { cell[i].to({ x: 240 + (i - (n - 1) / 2) * 54, y: 62, w: 48, h: 44 }, 700); s.dot([Z(sorted.indexOf(x)), 196], [240 + (i - (n - 1) / 2) * 54, 62], 600, "k", 8); }); yield 640; cell.forEach((c, i) => c.set({ t: sorted.indexOf(v[i]), fs: 22 }).bump()); s.say(`Same order, but now every value is below ${sorted.length}`); yield 2300;
};

F["misc/y_combinator"] = function* (s) {
	const val = [], par = [], kids = [], arg = [], make = (n, p) => { const u = arg.push(n) - 1; par[u] = p; kids[u] = []; if (p >= 0) kids[p].push(u); if (n > 1) { make(n - 1, u); make(n - 2, u); } val[u] = n > 1 ? val[kids[u][0]] + val[kids[u][1]] : n; return u; }; const N = s.pick([4, 5]); make(N, -1);
	const pos = spread(kids, [0], { y0: 84, dy: 208 / (N - 1), most: 58 }), nd = [], ln = []; s.text(240, 28, "fib = y_combinator(…)", 20, { ...M19 }).in(); s.say("A lambda has no name, so it can't call itself"); yield 1500; s.say("y_combinator passes the lambda to itself as an argument");
	const go = function* (u) { nd[u] = s.node(...pos[u], `f(${arg[u]})`, "w", 20, { fs: 15, fw: 700 }).in(); if (u) ln[u] = s.link(nd[par[u]], nd[u]).in(0, 240); yield 250; for (const v of kids[u]) yield* go(v); nd[u].tone("k").set({ t: val[u], fs: 20 }).bump(); if (u) s.dot(nd[u], nd[par[u]], 260, "k", 6); yield 230; }; yield* go(0); s.say(`fib(${N}) = ${val[0]}, and no std::function is involved`); yield 2200;
};

F["misc/reverse_args"] = function* (s) {
	const box = s.box(296, 172, 104, 156, "f", "k", { fs: 54, rad: 18, fw: 800 }).in(), top = s.text(240, 34, "", 26, { ...M19, fs: 25 }), slot = [[236, 124], [236, 220]], A = [[62, 124], [62, 220]]; slot.forEach(p => s.node(...p, "", "w", 9, { z: 4 }).in(200)); const ans = p => s.node(424, 172, p, "w", 27, { fs: 22, fw: 750 }).in(); let L = [];
	for (const [a, b, op, r] of [[7, 3, "a − b", (a, b) => a - b], ["ab", "c", "a + b", (a, b) => a + b]]) for (const rev of [0, 1]) {
		L.forEach(l => l.die()); L = [0, 1].map(i => s.link(A[i], slot[rev ? 1 - i : i], { wd: 4, ca: 1, z: 0 }).in()); top.set({ t: rev ? `reverse_args(f)(${a}, ${b})` : `f(${a}, ${b})` }); s.say(rev ? "The arguments change places on their way in" : `f(a, b) = ${op}`); const balls = [a, b].map((t, i) => s.node(...A[i], t, "w", 25, { fs: 21, fw: 750 }).in(i * 80)); yield 1200;
		balls.forEach((o, i) => { const q = slot[rev ? 1 - i : i]; o.to({ x: q[0], y: q[1] }, 800).to({ x: 296, r: 8, a: 0 }, 300, io, 820); }); yield 1150; box.bump(1.07); const v = rev ? r(b, a) : r(a, b), o = ans(String(v).replace("-", "−")); s.say(rev ? `f(${b}, ${a}) = ${o.t}` : `f(${a}, ${b}) = ${o.t}`); yield 1500; balls.forEach(x => x.die(1)); o.die(); yield 240;
	}
	L.forEach(l => l.hot(6)); s.say("Useful when you fold from right to left"); yield 900;
};

F["debug"] = function* (s) {
	const a = s.ints(4, 1, 9), k = s.int(2, 60), c = s.pick("xyzw"), line = s.int(12, 40), mono = { mono: 1, al: "left", fw: 650 }; s.box(240, 84, 452, 128, "", "w", { rad: 12 }).in(); s.box(240, 238, 452, 134, "", "k", { rad: 12 }).in(100); yield 300;
	const src = [`std::vector<int> a = {${a.join(", ")}};`, `std::pair<int, char> p = {${k}, '${c}'};`, "debug(a, p);", "debug(a.size());"], T = src.map((x, i) => s.text(32, 41 + i * 29, x, 17, mono).in(i * 90)); s.say("Put debug(...) wherever you want to look"); yield 1500;
	const type = function* (str, y) { const o = s.text(32, y, "", 17, { ...mono, tc: WHITE }), cur = s.box(32, y, 9, 19, "", "w", { rad: 1 }); for (let i = 1; i <= str.length; i++) { o.set({ t: str.slice(0, i) }); cur.set({ x: 38 + i * 10.2 }); yield 28; } cur.die(1); };
	T[2].set({ fw: 800 }); T.forEach((o, i) => i !== 2 && o.to({ a: .35 }, 200)); yield 350; yield* type(`Line ${line}: [a, p] = [{${a.join(",")}}, (${k},'${c}')]`, 206); s.say("It prints the line, the names and the values to stderr"); yield 1300;
	T[2].set({ fw: 650 }).to({ a: .35 }, 200); T[3].set({ fw: 800 }).to({ a: 1 }, 200); yield 350; yield* type(`Line ${line + 1}: [a.size()] = [4]`, 242); yield 700; s.say("Only for local runs. #define DEBUG before the include turns it off"); yield 1700;
};
