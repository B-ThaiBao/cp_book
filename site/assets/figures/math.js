/* ================================================================ dynamic programming, math */

F["dp/line_multiset"] = function* (s) {
	/* maximum of y = ax + b for x = -10 ... 10 */
	const X = x => 240 + x * 21, Y = y => 258 - y * 3.5, at = ([a, b], x) => a * x + b, set = [], shape = new Map();
	const best = x => set.reduce((p, l) => at(l, x) > at(p, x) ? l : p), hull = () => range(-60, 61).map(i => i / 6).map(x => [X(x), Math.min(293, Y(at(best(x), x)))]), used = l => range(-60, 61).some(i => best(i / 6) === l);
	const ends = l => { const x = (-10 - l[1]) / l[0], [p, q] = l[0] > 0 ? [Math.max(-10, x), 10] : [-10, Math.min(10, x)]; return [[X(p), Y(at(l, p))], [X(q), Y(at(l, q))]]; };
	s.link([20, 293], [460, 293], { wd: 2 }).in(); const env = s.path([], { wd: 10, col: WHITE, z: 0 }); s.say("Add lines, then ask for the highest one at x"); yield 700;
	for (const a of s.shuffle([-9, -6.5, -4, -1.5, 1, 3.5, 6, 8.5])) {
		const l = [a, 8 - a * a / 2 + s.int(-9, 5)]; set.push(l); shape.set(l, s.path(ends(l), { wd: 3, z: 1 }).in(0, 500)); yield 520;
		const gone = set.filter(l => !used(l)); env.set({ pts: hull() }); s.say(gone.includes(l) ? "Below the others everywhere: this line is thrown away" : gone.length ? "The new line hides an older one, which is removed" : "The new line is the highest one somewhere, so it stays");
		gone.forEach(l => { set.splice(set.indexOf(l), 1); shape.get(l).to({ ca: .16, wd: 2 }, 300); }); yield 720;
	}
	const cur = s.link([X(-9), 293], [X(-9), Y(at(best(-9), -9))], { wd: 3, dash: [6, 6], ca: 1 }), dot = s.node(X(-9), Y(at(best(-9), -9)), "", "k", 10), ms = 5200, from = s.now;
	s.free(() => { const u = clamp((s.t - from) / ms, 0, 1), x = u < .6 ? -9 + 18 * io(u / .6) : 9 - 6 * io((u - .6) / .4); cur.from = [X(x), 293]; dot.x = X(x); dot.y = Y(at(best(x), x)); cur.to_ = [dot.x, dot.y]; }, { z: -1 });
	s.say(`${set.length} lines are left, sorted by slope. A binary search finds the best one`); yield ms;
};

F["math/sieve"] = function* (s) {
	const c = 12, n = 97, X = x => 240 + ((x - 2) % c - 5.5) * 38, Y = x => 28 + ((x - 2) / c | 0) * 37.6, B = [], gone = new Set();
	for (const x of range(2, n + 1)) B[x] = s.box(X(x), Y(x), 33, 32, x).in(x * 5); s.say("The numbers from 2 to 97"); yield 1000;
	for (const p of [2, 3, 5, 7]) {
		B[p].tone("k").bump(); s.say(`${p} is prime: cross out its multiples from ${p * p}`); yield 500; let d = 0;
		for (let x = p * p; x <= n; x += p) { if (!gone.has(x)) B[x].tone("d", 180, d * 34).to({ w: 25, h: 24, tc: [...INK.slice(0, 3), .45] }, 220, out, d * 34); gone.add(x); d++; }
		yield 500 + d * 34;
	}
	const left = range(2, n + 1).filter(x => !gone.has(x)); left.forEach((x, i) => B[x].tone("k", 180, i * 40)); s.say(`11 · 11 is too big, so all ${left.length} numbers that are left are prime`); yield 1800;
};

F["math/factorizer"] = function* (s) {
	/* Pollard's rho: x -> x * x + c modulo n runs into a cycle modulo the unknown prime p */
	let p, q, c, n, seq, mu, la, f; const P = range(19, 98).filter(isPrime), met = () => { let x = 2, y = 2, d; do { x = f(x); y = f(f(y)); d = gcd(Math.abs(x - y), n); } while (d === 1); return d; };
	do {
		p = s.pick(P.slice(0, -4)); q = s.pick(P.filter(x => x > p)); c = s.int(1, 9); n = p * q; f = x => (x * x + c) % n; seq = [2]; const seen = new Map([[2, 0]]);
		while (true) { const y = (seq.at(-1) ** 2 + c) % p; if (seen.has(y)) { mu = seen.get(y); la = seq.length - mu; break; } seen.set(y, seq.length); seq.push(y); }
	} while (mu < 3 || mu > 4 || la < 7 || la > 11 || met() !== p);
	const R = 100, C = [286, 134], pos = i => i < mu ? [C[0] - R - 2 - (mu - i) * 22, C[1] + 6 + (mu - i) * 37] : [C[0] + R * Math.cos(Math.PI + (i - mu) / la * 2 * Math.PI), C[1] + R * Math.sin(Math.PI + (i - mu) / la * 2 * Math.PI)];
	const idx = i => i < mu ? i : mu + (i - mu) % la; s.text(C[0], C[1] - 12, n, 44, { fw: 800 }).in(); const g = s.text(C[0], C[1] + 26, "", 16);
	const nd = seq.map((v, i) => s.node(...pos(i), "", "w", 15).in(i * 90)); seq.forEach((_, i) => s.link(nd[i], nd[i + 1 < seq.length ? i + 1 : mu], { bend: i < mu ? 0 : -7 }).in(i * 90 + 60));
	s.say(`Factor ${n}: repeat x → x² + ${c}. Modulo a prime factor the path has to bite its own tail`); yield 2600;
	let x = 2, y = 2, i = 0, j = 0; const slow = s.node(...pos(0), "", "k", 9, { z: 5 }).in(), fast = s.node(...pos(0), "", "n", 20, { z: 5, ring: 4 }).in(); s.say("One pointer walks, the other one runs twice as fast"); yield 700;
	while (true) {
		x = f(x); y = f(f(y)); i++; j += 2; const a = pos(idx(i)), b0 = pos(idx(j - 1)), b = pos(idx(j)); slow.to({ x: a[0], y: a[1] }, 300); fast.to({ x: b0[0], y: b0[1] }, 150); yield 150; fast.to({ x: b[0], y: b[1] }, 150); yield 210;
		const d = gcd(Math.abs(x - y), n); g.set({ t: `gcd(x − y, n) = ${d}` }); yield 260; if (d > 1) { nd[idx(i)].tone("k"); s.say(`They meet, and the gcd is a factor: ${n} = ${d} · ${n / d}`); break; }
	}
	yield 1900;
};

F["math/miller_rabin"] = function* (s) {
	const pw = (a, e, m) => { let r = 1n; a = BigInt(a); m = BigInt(m); for (e = BigInt(e); e; e >>= 1n) { if (e & 1n) r = r * a % m; a = a * a % m; } return Number(r); };
	for (const [round, n] of [s.pick([561, 1105, 1729, 2465, 6601]), s.pick([97, 193, 241, 353, 577, 769])].entries()) {
		let d = n - 1, r = 0; while (d % 2 === 0) d /= 2, r++; const all = [], a = 2;
		all.push(s.text(240, 58, n, 60, { fw: 800 }).in(), s.text(240, 104, `${n} − 1 = ${d} · 2${sup(r)}`, 18).in(200)); s.say(`Is ${n} prime?`); yield 1100;
		const w = Math.min(66, 448 / (r + 1)), X = i => 240 + (i - r / 2) * w; let v = pw(a, d, n), ok = v === 1 || v === n - 1, bad = false; s.say(`Start with ${a}${sup(d)} mod ${n} and square it, at most ${r} times`);
		for (let i = 0; i <= r; i++) {
			const b = s.box(X(i), 190, w - 10, 44, v === n - 1 ? "−1" : v, "w", { fs: 18 }).in(); all.push(b); if (i) all.push(s.link([X(i - 1), 224], [X(i), 224], { bend: 14, arrow: 1, wd: 2.5 }).in());
			if (v === n - 1 || (i === 0 && v === 1)) { ok = true; b.tone("k"); } else if (v === 1 && !ok) { b.tone("k"); bad = true; } yield 560; if (ok || bad) break; v = v * v % n;
		}
		const t = s.text(240, 284, "", 24, { fw: 750 }); all.push(t);
		if (ok) { s.say("The row reaches −1, as it must for a prime. Seven such tests are exact for 64 bits"); t.set({ t: "prime" }).in(); }
		else { s.say(bad ? "A square became 1, but the number before it was not 1 or −1" : `${a}${sup(n - 1)} is not 1`); t.set({ t: "not prime" }).in(); }
		yield 2300; if (!round) { all.forEach(i => i.die()); yield 350; }
	}
};

F["math/diophantine"] = function* (s) {
	let a, b, st; do { const g = s.int(1, 3); a = g * s.int(9, 21); b = g * s.int(5, 13); st = []; for (let x = a, y = b; y; [x, y] = [y, x % y]) st.push([x, y]); } while (a <= b || a / b > 2.4 || st.length < 3 || st.length > 5 || gcd(a, b) > 3);
	const k = Math.min(440 / a, 236 / b), x0 = 240 - a * k / 2, y0 = 26; s.box(240, y0 + b * k / 2, a * k + 6, b * k + 6, "", "d", { rad: 4 }).in(); s.text(240, y0 + b * k + 26, `${a} × ${b}`, 20, { fw: 750 }).in(200); s.say(`Greatest common divisor of ${a} and ${b}: cut off squares`); yield 1200;
	let x = 0, y = 0, w = a, h = b, turn = 0; const last = [];
	while (w && h) {
		const m = Math.min(w, h), t = Math.floor(Math.max(w, h) / m); s.say(`${Math.max(w, h)} = ${t} · ${m} + ${Math.max(w, h) - t * m}`); last.length = 0;
		for (let i = 0; i < t; i++) { last.push(s.box(x0 + (x + m / 2) * k, y0 + (y + m / 2) * k, m * k - 4, m * k - 4, m, turn & 1 ? "p" : "w", { rad: 4, fs: clamp(m * k * .4, 9, 44), fw: 750 }).in()); if (w >= h) x += m, w -= m; else y += m, h -= m; yield 420; }
		turn++; yield 520;
	}
	last.forEach(b => b.tone("k").bump(1.1)); const g = gcd(a, b), ext = (a, b) => { if (!b) return [1, 0]; const [u, v] = ext(b, a % b); return [v, u - Math.floor(a / b) * v]; }, [u, v] = ext(a, b);
	s.say(`The last square is the gcd, ${g}`); yield 1500; s.say(`Going back up gives ${g} = ${a} · ${u < 0 ? `(${u})` : u} + ${b} · ${v < 0 ? `(${v})` : v}`); yield 1700;
};

F["math/combinatorics"] = function* (s) {
	const N = 8, X = (n, k) => 240 + (k - n / 2) * 52, Y = n => 26 + n * 38, C = [], T = []; s.say("Every number is the sum of the two above it");
	for (let n = 0; n < N; n++) {
		C[n] = []; T[n] = []; for (let k = 0; k <= n; k++) { C[n][k] = k && k < n ? C[n - 1][k - 1] + C[n - 1][k] : 1; T[n][k] = s.node(X(n, k), Y(n), C[n][k], "w", 17); if (n) [k - 1, k].forEach(j => j >= 0 && j < n && s.dot([X(n - 1, j), Y(n - 1)], [X(n, k), Y(n)], 280, "k", 5)); T[n][k].in(n ? 200 : 0, 300); } yield 400;
	}
	const n = s.int(5, 7), k = s.int(2, n - 2); yield 400; T[n][k].tone("k").bump(); s.say(`C(${n}, ${k}) = ${n}! / (${k}! · ${n - k}!) = ${C[n][k]}`); yield 1500; s.say(`It also counts the ${C[n][k]} ways to walk down from the top`);
	for (const _ of range(4)) {
		const go = s.shuffle(range(n).map(i => i < k ? 1 : 0)); let j = 0; const pts = [[X(0, 0), Y(0)]], on = [T[0][0]]; go.forEach((d, i) => { j += d; pts.push([X(i + 1, j), Y(i + 1)]); on.push(T[i + 1][j]); });
		const p = s.path(pts, { wd: 9, z: 2 }).in(0, 700); on.forEach((o, i) => o.tone("k", 100, i * 700 / n)); yield 1050; p.die(); on.slice(0, -1).forEach(o => o.tone("w")); yield 260;
	}
};

F["math/euler_totient_function"] = function* (s) {
	const n = s.pick([12, 14, 15, 16, 18, 20, 21]), at = i => [240 + 128 * Math.sin(i / n * 2 * Math.PI), 160 - 128 * Math.cos(i / n * 2 * Math.PI)], good = range(1, n).filter(i => gcd(i, n) === 1);
	const nd = range(n).map(i => s.node(...at(i), i || n, "w", 16).in(i * 40)); const t = s.text(240, 160, n, 60, { fw: 800 }).in(); s.say(`Which numbers up to ${n} share no factor with ${n}?`); yield 1300;
	for (const i of range(1, n + 1)) { const g = gcd(i, n), o = nd[i % n]; o.tone(g === 1 ? "k" : "d"); if (g === 1) o.bump(); s.say(g === 1 ? `gcd(${i}, ${n}) = 1` : `gcd(${i}, ${n}) = ${g}, so ${i} is out`); yield 190; }
	t.to({ a: 0 }); s.say(`φ(${n}) = ${good.length}`); yield 1200;
	for (const k of good.filter(k => k > 1 && k < n / 2).slice(0, 3)) { const p = s.path(range(n).map(i => at(i * k % n)), { closed: true, wd: 3.5 }).in(0, 1300); s.say(`Steps of ${k} visit every point, because ${k} is one of them`); yield 1900; p.die(); yield 260; }
	t.set({ t: `φ = ${good.length}`, fs: 44 }).to({ a: 1 }); yield 900;
};

F["math/legendre_power"] = function* (s) {
	const [p, n] = s.pick([[2, 16], [2, 18], [2, 20], [3, 18], [3, 20]]), w = 448 / n, X = i => 240 + (i - (n + 1) / 2) * w, base = 258, e = x => x % p ? 0 : 1 + e(x / p); let top = 0;
	range(1, n + 1).forEach(i => { s.text(X(i), base + 18, i, 13).in(i * 25); s.box(X(i), base + 3, w - 3, 4, "", "k", { rad: 2 }).in(i * 25); }); const t = s.text(240, 34, `${n}! = 1 · 2 · … · ${n}`, 22, { fw: 750 }).in(); s.say(`How often does ${p} divide ${n}! ?`); yield 1300;
	const rows = []; for (let q = p, r = 0; q <= n; q *= p, r++) { rows[r] = []; s.say(`${plural(Math.floor(n / q), "multiple")} of ${q}, ${q === p ? "one" : "one more"} factor ${p} each`); for (let x = q; x <= n; x += q) { rows[r].push(s.box(X(x), base - 18 - r * 38, Math.min(w - 3, 30), 34, p, "w", { fs: Math.min(17, w * .8), fw: 750 }).in()); yield 60; } top++; yield 700; }
	const parts = rows.map(r => r.length); rows.forEach((r, i) => r.forEach((b, j) => b.tone("k", 200, i * 260 + j * 20))); t.set({ t: `${parts.join(" + ")} = ${sum(parts)}` }).bump(1.1); s.say(`${p}${sup(sum(parts))} divides ${n}!, and ${p}${sup(sum(parts) + 1)} does not`); yield 2300;
};

F["math/derangement"] = function* (s) {
	const all = []; (function go(p) { if (p.length === 4) all.push(p); else range(4).forEach(i => p.includes(i) || go([...p, i])); })([]); const C = [], w = 72;
	s.say("All 24 ways to give 4 hats back to 4 people");
	all.forEach((p, k) => { const x = 240 + (k % 6 - 2.5) * w, y = 52 + (k / 6 | 0) * w; C[k] = [s.box(x, y, 62, 62, "", "w", { rad: 9 }).in(k * 30), ...p.map((v, i) => s.node(x + (i - 1.5) * 13, y + (v - 1.5) * 13, "", "k", 5.2, { z: 3 }).in(k * 30 + 120))]; }); yield 1700;
	let c = 0; for (const [k, p] of all.entries()) {
		const fix = p.map((v, i) => v === i ? i : -1).filter(i => i >= 0);
		if (fix.length) { s.say(`Person ${fix[0] + 1} got the right hat: does not count`); C[k][0].tone("d"); fix.forEach(i => C[k][i + 1].bump(1.8)); C[k].slice(1).forEach((d, i) => fix.includes(i) || d.to({ a: .3 }, 200)); } else { c++; s.say(`Nobody has the right hat: ${c}`); C[k][0].tone("k").bump(1.1); C[k].slice(1).forEach(d => d.tone("w")); }
		yield k < 6 ? 420 : 170;
	}
	s.say("9 of 24. In general D(n) = (n − 1) · (D(n − 1) + D(n − 2))"); yield 2200;
};

F["math/matrix"] = function* (s) {
	const n = 3, w = 42, at = (m, i, j) => [84 + m * 156 + (j - 1) * w, 150 + (i - 1) * w], grid = (m, A, tone) => A.map((r, i) => r.map((v, j) => s.box(...at(m, i, j), w - 5, w - 5, v, tone, { fs: 18 }))), I = range(n);
	let A = I.map(() => s.ints(n, 0, 1)); A[0][1] = A[1][2] = A[2][0] = 1; const mul = (A, B) => I.map(i => I.map(j => sum(I.map(k => A[i][k] * B[k][j])))); let P = grid(0, A, "w"), Q = grid(1, A, "w"); [...P, ...Q].flat().forEach((b, i) => b.in(i * 25));
	s.text(162, 150, "×", 26).in(200); s.text(318, 150, "=", 26).in(200); const names = ["M", "M", "M²"].map((t, m) => s.text(84 + m * 156, 238, t, 22, { fw: 750 }).in(200)); s.say("Row by column: multiply, then add"); yield 1100;
	for (const step of [0, 1]) {
		const R = mul(A, A), O = grid(2, R.map(r => r.map(() => "")), "d"); if (!step) O.flat().forEach(b => b.in());
		for (const i of I) for (const j of I) { I.forEach(k => { P[i][k].tone("k", 80); Q[k][j].tone("k", 80); }); O[i][j].set({ t: R[i][j] }).tone("k", 80).bump(1.15); s.say(`${I.map(k => `${A[i][k]}·${A[k][j]}`).join(" + ")} = ${R[i][j]}`); yield step ? 150 : 440; I.forEach(k => { P[i][k].tone("w", 140); Q[k][j].tone("w", 140); }); O[i][j].tone("w", 200); }
		yield 500; if (step) break; s.say("Square the result again"); [...P, ...Q].flat().forEach(b => b.die()); P = grid(2, R, "w"); I.forEach(i => I.forEach(j => { const [x, y] = at(0, i, j), [u, v] = at(1, i, j); P[i][j].to({ x, y }, 560); O[i][j].to({ x: u, y: v }, 560); })); Q = O; names.forEach((o, m) => o.set({ t: ["M²", "M²", "M⁴"][m] }).in()); A = R; yield 800;
	}
	s.say("M, M², M⁴, M⁸, …: M¹⁰⁰ takes 6 squarings and 2 products"); yield 1700;
};

F["math/div"] = function* (s) {
	const X = v => 240 + v * 62, y = 176; s.link([14, y], [466, y], { wd: 4, ca: 1 }).in(); range(-3, 4).forEach(i => { s.box(X(i), y, 5, 22, "", "k", { rad: 2 }).in(200 + i * 20); s.text(X(i), y + 32, i < 0 ? `−${-i}` : i, 18, { fw: 700 }).in(200); }); yield 700;
	for (const [a, b] of [[-7, 3], [7, 3], s.pick([[-5, 2], [-8, 3], [-11, 4]])]) {
		const v = a / b, fl = Math.floor(v), ce = Math.ceil(v), t = Math.trunc(v), f = x => String(x).replace("-", "−"), all = [];
		const h = s.text(240, 40, `${f(a)} / ${b}`, 34, { fw: 800 }).in(), d = s.node(X(v), 74, "", "w", 13).in().to({ y }, 460, t => t * t, 200); all.push(h, d); s.say(`${f(a)} / ${b} is between ${f(fl)} and ${f(ce)}`); yield 1100;
		all.push(s.link([X(v), y - 14], [X(fl), y - 14], { bend: 34, arrow: 1, wd: 5, ca: 1 }).in(), s.text(X(fl) - 10, y - 60, "floor", 18, { fw: 700 }).in(200)); s.say(`Rounded down: ${f(fl)}`); yield 900;
		all.push(s.link([X(v), y - 14], [X(ce), y - 14], { bend: -34, arrow: 1, wd: 5, ca: 1 }).in(), s.text(X(ce) + 10, y - 60, "ceil", 18, { fw: 700 }).in(200)); s.say(`Rounded up: ${f(ce)}`); yield 900;
		all.push(s.text(X(t), y + 76, "a / b in C++", 18, { fw: 700 }).in(), s.link([X(t), y + 64], [X(t), y + 44], { wd: 3, ca: 1 }).in()); s.say(`Plain C++ division goes towards 0, here that is ${v < 0 ? "the ceiling" : "the floor"}`); yield 1700; all.forEach(i => i.die()); yield 320;
	}
};

F["math/sqrt"] = function* (s) {
	const n = s.pick(range(27, 72).filter(x => x % Math.floor(Math.sqrt(x)) > 1)), r = Math.floor(Math.sqrt(n)), w = Math.min(36, 236 / (r + 1)), at = (i, j) => [240 + (j - r / 2) * w, 150 + (i - r / 2) * w];
	const D = range(n).map(i => s.node(240 + (i % 18 - 8.5) * 25, 92 + (i / 18 | 0) * 25, "", "w", w * .36).in(i * 12)), t = s.text(240, 302, `${n} dots`, 20, { fw: 750 }).in(); s.say(`Lay ${n} dots out as a square`); yield 1300;
	let i = 0; for (let k = 1; k <= r + 1 && i < n; k++) { const ring = [...range(k).map(j => [j, k - 1]), ...range(k - 1).map(j => [k - 1, j]).reverse()].slice(0, n - i); for (const [a, b] of ring) { const [x, y] = at(a, b); D[i++].to({ x, y }, 440); yield 22; } if (k <= r) { t.set({ t: `${k} · ${k} = ${k * k}` }); s.say(k < r ? "Add one more row and column" : `The largest full square has side ${r}`); } yield k <= r ? 230 : 0; }
	yield 500; D.slice(r * r).forEach((d, j) => d.tone("k", 200, j * 25)); s.say(`√${n} rounded down is ${r}, rounded up is ${r + 1}`); t.set({ t: `${n} = ${r} · ${r} + ${n - r * r}` }); yield 2300;
};
