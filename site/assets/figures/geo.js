/* ================================================================ geometry (y grows downwards on the stage) */

/* corners of a random convex polygon, starting at the top one */
const convex = (s, n, [cx, cy], rx, ry = rx) => {
	const a = range(n).map(i => (i + .5 + (s.rnd() - .5) * .7) / n * 2 * Math.PI), P = a.map(t => [cx + rx * Math.cos(t), cy + ry * Math.sin(t)]), k = P.reduce((m, p, i) => p[1] < P[m][1] ? i : m, 0);
	return range(n).map(i => P[(i + k) % n]);
};
const middle = P => { let a = 0, x = 0, y = 0; P.forEach((p, i) => { const q = P[(i + 1) % P.length], c = p[0] * q[1] - q[0] * p[1]; a += c; x += (p[0] + q[0]) * c; y += (p[1] + q[1]) * c; }); return [x / a / 3, y / a / 3, a / 2]; };

F["geo/convex_hull"] = function* (s) {
	const P = s.scatter(24, 34).sort((a, b) => a[0] - b[0] || a[1] - b[1]), n = P.length, nd = P.map((p, i) => s.node(...p, "", "w", 7.5).in(i * 20)); s.say("Sort the points from left to right"); yield 900;
	nd.forEach((o, i) => o.to({ k: 1.5 }, 130, out, i * 30).to({ k: 1 }, 200, out, i * 30 + 130)); yield 1000;
	const chain = function* (order, what) {
		const h = [], path = s.path([], { wd: 5 }), draw = () => path.set({ pts: h.map(i => P[i]) }); s.say(what);
		for (const i of order) {
			while (h.length > 1 && cross(P[h.at(-2)], P[h.at(-1)], P[i]) >= 0) { nd[h.pop()].tone("w", 160); draw(); yield 110; }
			h.push(i); nd[i].tone("k", 100).bump(1.5); draw(); yield 140;
		}
		return h;
	};
	const lo = yield* chain(range(n), "Walk right, and drop a corner that turns the wrong way"), up = yield* chain(range(n).reverse(), "Then walk back for the other half"), H = [...lo.slice(0, -1), ...up.slice(0, -1)];
	s.path(H.map(i => P[i]), { closed: true, wd: 5, fill: s.P, z: -1, a: 0 }).to({ a: 1 }, 500); s.say(`${H.length} of ${n} points are on the hull`); yield 1900;
};

F["geo/half_plane_intersect"] = function* (s) {
	let P = [[14, 14], [466, 14], [466, 306], [14, 306]]; const C = [240 + s.int(-30, 30), 160 + s.int(-14, 14)], n = s.int(6, 8), A = range(n).map(i => (i + s.rnd() * .7) / n * 2 * Math.PI);
	const body = s.path(P, { closed: true, wd: 0, fill: WHITE, z: -2 }).in(); s.say("Start with a big box"); yield 700;
	for (const [i, a] of A.entries()) {
		const d = s.int(52, 118), u = [Math.cos(a), Math.sin(a)], m = [C[0] + u[0] * d * 1.35, C[1] + u[1] * d], f = p => (p[0] - m[0]) * u[0] + (p[1] - m[1]) * u[1], cut = sign => { const Q = []; P.forEach((p, j) => { const q = P[(j + 1) % P.length], x = f(p) * sign, y = f(q) * sign; if (x <= 0) Q.push(p); if (x * y < 0) Q.push(lerp(p, q, x / (x - y))); }); return Q; };
		const line = s.path([[m[0] - u[1] * -600, m[1] + u[0] * -600], [m[0] + u[1] * -600, m[1] - u[0] * -600]], { wd: 4 }).in(0, 500); s.say(`Half plane ${i + 1}: keep one side of the line`); yield 420;
		const off = cut(-1), on = cut(1); if (off.length > 2) s.path(off, { closed: true, wd: 0, fill: s.D, z: -1 }).to({ a: 0 }, 700, io, 250).dead = s.now + 1000; if (on.length > 2) P = on; body.set({ pts: P }); line.to({ wd: 2, ca: .3 }, 400, out, 300); yield 760;
	}
	s.path(P, { closed: true, wd: 5 }).in(0, 800); P.forEach((p, i) => s.node(...p, "", "k", 8).in(i * 90)); s.say(`What is left is convex and has ${P.length} corners`); yield 2200;
};

F["geo/minkowski_sum"] = function* (s) {
	const A = convex(s, s.int(4, 5), [92, 82], 66, 58), B = convex(s, s.int(3, 4), [92, 236], 60, 54), edge = P => P.map((p, i) => { const q = P[(i + 1) % P.length]; return { v: [q[0] - p[0], q[1] - p[1]], p, q }; });
	const EA = edge(A), EB = edge(B), order = []; let i = 0, j = 0; while (i < EA.length || j < EB.length) { const a = EA[i], b = EB[j]; order.push(!b || (a && a.v[0] * b.v[1] - a.v[1] * b.v[0] >= 0) ? { ...EA[i++], who: 0 } : { ...EB[j++], who: 1 }); }
	const S = [[0, 0]]; order.forEach(({ v }) => S.push([S.at(-1)[0] + v[0], S.at(-1)[1] + v[1]])); const x0 = Math.min(...S.map(p => p[0])), x1 = Math.max(...S.map(p => p[0])), y0 = Math.min(...S.map(p => p[1])), y1 = Math.max(...S.map(p => p[1])), T = S.map(p => [p[0] + 330 - (x0 + x1) / 2, p[1] + 160 - (y0 + y1) / 2]);
	s.path(A, { closed: true, wd: 0, fill: s.D, z: -1 }).in(); s.path(B, { closed: true, wd: 0, fill: s.D, z: -1 }).in(); const ea = EA.map(e => s.path([e.p, e.q], { wd: 8, col: WHITE }).in()), eb = EB.map(e => s.path([e.p, e.q], { wd: 8, col: INK }).in());
	s.text(92, 84, "A", 26, { fw: 800 }).in(); s.text(92, 236, "B", 26, { fw: 800 }).in(); s.say("Take the edges of both polygons, sorted by direction"); yield 1500; i = j = 0;
	for (const [k, e] of order.entries()) { s.path([e.p, e.q], { wd: 8, col: e.who ? INK : WHITE, z: 2 }).to({ pts: [T[k], T[k + 1]] }, 620); (e.who ? eb[j++] : ea[i++]).to({ ca: .25 }, 300); yield 520; }
	yield 400; s.path(T.slice(0, -1), { closed: true, wd: 0, fill: s.P, z: -1, a: 0 }).to({ a: 1 }, 500); s.text(330, 160, "A + B", 34, { fw: 800 }).in(); s.say(`${EA.length} + ${EB.length} edges, one walk around both polygons`); yield 2000;
};

F["geo/convex_inclusion"] = function* (s) {
	const n = 13, P = convex(s, n, [240, 160], 196, 138), nd = P.map((p, i) => s.node(...p, "", i ? "w" : "k", i ? 7 : 11).in(i * 40)); s.path(P, { closed: true, wd: 4 }).in(0, 900); const M = middle(P).slice(0, 2); s.say("A convex polygon, seen from one corner"); yield 1200;
	const spot = [k => lerp(M, P[k], .72), k => lerp(M, lerp(P[k], P[k + 1], .5), 1.12), k => lerp(M, P[k], .35)].map(f => f(s.int(3, n - 4)));
	for (const p of spot) {
		const dot = s.node(...p, "", "k", 9, { z: 5, ring: 4, col: WHITE }).in(); let a = 1, b = n - 1; const fan = s.path([P[0], ...P.slice(a, b + 1)], { closed: true, wd: 0, fill: s.P, z: -1 }).to({ a: 1 }, 1), all = [dot, fan]; s.say("Binary search for the slice that holds the point"); yield 700;
		while (a + 1 < b) { const m = (a + b) >> 1, l = s.link(P[0], P[m], { wd: 4, ca: 1 }).in(0, 260); all.push(l); yield 330; if (cross(P[0], P[m], p) >= 0) a = m; else b = m; fan.set({ pts: [P[0], ...P.slice(a, b + 1)] }); l.to({ ca: .25, wd: 2 }, 240); yield 330; }
		all.push(s.path([P[a], P[b]], { wd: 10, z: 2 }).in()); const inside = cross(P[a], P[b], p) > 0; yield 350; fan.to({ fill: inside ? WHITE : s.D }, 200); s.say(`One last test against the border: the point is ${inside ? "inside" : "outside"}`); yield 1500; all.forEach(i => i.die()); yield 300;
	}
};

F["geo/polygon"] = function* (s) {
	const n = 9, O = [22, 300], P = range(n).map(i => { const t = -(i + s.rnd() * .5) / n * 2 * Math.PI, r = s.int(i & 1 ? 45 : 95, i & 1 ? 80 : 140); return [268 + r * 1.3 * Math.cos(t), 150 + r * Math.sin(t)]; }), u = 26 * 26;
	s.path(P, { closed: true, wd: 4 }).in(0, 900); P.forEach((p, i) => s.node(...p, "", "w", 6).in(i * 60)); s.node(...O, "", "k", 7).in(); s.say("The area of a polygon, from any fixed point"); yield 1400;
	const body = s.path([O], { closed: true, wd: 0, fill: WHITE, z: -1 }), t = s.text(18, 34, "", 26, { fw: 800, al: "left" }); let acc = 0;
	for (const i of range(n)) { const a = P[i], b = P[(i + 1) % n], c = -cross(O, a, b) / 2 / u; const tri = s.path([O, a, b], { closed: true, wd: 3, fill: c > 0 ? s.P : s.D, z: 0 }).in(0, 260); acc += c; s.say(c > 0 ? `This triangle turns counterclockwise: add ${c.toFixed(1)}` : `This one turns clockwise: take ${(-c).toFixed(1)} away`); yield 420; t.set({ t: acc.toFixed(1).replace("-", "−") }); body.set({ pts: [O, ...P.slice(0, i + 1), b] }); tri.die(300); yield 330; }
	s.say(`Everything outside cancels, the area is ${acc.toFixed(1)}`); body.set({ pts: P }); yield 1300; const [x, y] = middle(P); s.node(x, -12, "", "k", 11).to({ x, y }, 600, t => t * t); yield 620; s.say("The centroid is the mean of the triangles, weighted by area"); yield 1700;
};

F["geo/pair_line"] = function* (s) {
	const A = [70 + s.int(-20, 20), 250 + s.int(-20, 20)], B = [404 + s.int(-20, 20), 112 + s.int(-30, 20)], d = dist(A, B), u = [(B[0] - A[0]) / d, (B[1] - A[1]) / d], ext = (t, P = A) => [P[0] + u[0] * t, P[1] + u[1] * t];
	s.link(ext(-600), ext(900), { wd: 2.5, ca: .5 }).in(0, 700); s.link(A, B, { wd: 7, ca: 1 }).in(0, 700); s.node(...A, "a", "k", 13).in(); s.node(...B, "b", "k", 13).in(); const p = s.node(140, 70, "p", "w", 15).in(), foot = s.node(0, 0, "", "k", 6), drop = s.link(p, foot, { wd: 3, dash: [6, 5], ca: 1 }), t = s.text(0, 0, "", 19, { fw: 750 });
	const upd = () => { const k = (p.x - A[0]) * u[0] + (p.y - A[1]) * u[1], h = ext(k); foot.x = h[0]; foot.y = h[1]; const l = dist(h, [p.x, p.y]); t.t = (l / 20).toFixed(1); const side = Math.sign((p.x - h[0]) * -u[1] + (p.y - h[1]) * u[0]) || 1; t.x = (p.x + h[0]) / 2 + u[0] * 26; t.y = (p.y + h[1]) / 2 + u[1] * 26; t.a = l > 24 ? 1 : 0; return side; };
	s.free(upd, { z: -1 }); s.say("The sign of the cross product tells the side of p"); yield 1200;
	for (const q of [[s.int(230, 320), s.int(44, 70)], [s.int(290, 350), s.int(236, 280)], [s.int(100, 170), s.int(50, 120)]]) { p.to({ x: q[0], y: q[1] }, 1200); yield 1250; const side = upd(); s.say(`p is on the ${side < 0 ? "left" : "right"} of ab, ${t.t} away from the line`); yield 1100; }
	[p, foot, drop, t].forEach(i => i.die()); t.set({ x: -99 }); const C = [s.int(170, 230), 48], D = [s.int(250, 320), 286], r = ((A[0] - C[0]) * u[1] - (A[1] - C[1]) * u[0]) / ((D[0] - C[0]) * u[1] - (D[1] - C[1]) * u[0]), X = lerp(C, D, r); s.say("Two segments that cross"); yield 300;
	s.link(C, D, { wd: 7, ca: 1, col: WHITE }).in(0, 700); s.node(...C, "c", "w", 13).in(); s.node(...D, "d", "w", 13).in(); yield 900; s.node(...X, "", "w", 12, { ring: 5 }).in(); s.say("Two cross products give the point where they meet"); yield 1900;
};

F["geo/pair_point"] = function* (s) {
	const O = [240, 150], a = [128, s.int(-30, 30)], la = Math.hypot(...a), lb = 104, B = s.node(0, 0, "", "n", 1), at = v => [O[0] + v[0], O[1] + v[1]]; let ang = -Math.atan2(a[1], a[0]) + .5; const S = s.add("free", { v: ang, draw() {}, z: -3 });
	const para = s.path([O, O, O, O], { closed: true, wd: 0, z: -1 }), la1 = s.link(O, at(a), { wd: 6, ca: 1, arrow: 1 }), lb1 = s.link(O, O, { wd: 6, ca: 1, arrow: 1 }), ta = s.text(...at([a[0] * 1.14, a[1] * 1.14]), "a", 22, { fw: 750 }), tb = s.text(0, 0, "b", 22, { fw: 750 }), t1 = s.text(150, 298, "", 22, { fw: 750 }), t2 = s.text(330, 298, "", 22, { fw: 750 });
	const f = x => String(Math.round(x) || 0).replace("-", "−");
	const upd = () => { const b = [lb * Math.cos(S.v), -lb * Math.sin(S.v)], c = -(a[0] * b[1] - a[1] * b[0]) / 256, d = (a[0] * b[0] + a[1] * b[1]) / 256; para.pts = [O, at(a), at([a[0] + b[0], a[1] + b[1]]), at(b)]; para.fill = c >= 0 ? WHITE : s.D; lb1.to_ = at(b); tb.x = O[0] + b[0] * 1.17; tb.y = O[1] + b[1] * 1.17; t1.t = `cross ${f(c)}`; t2.t = `dot ${f(d)}`; };
	s.free(upd, { z: -2 }); upd(); s.node(...O, "", "k", 7); const base = Math.atan2(-a[1], a[0]);
	for (const [k, say] of [[.22, "cross(a, b) is the area of the parallelogram"], [.5, "At a right angle dot(a, b) is 0"], [.8, "Past it the dot product is negative"], [1, "On one line the area is 0"], [1.4, "b is now on the right of a: the cross product is negative"], [2.24, "One sign for the side, one for the angle"]]) { S.to({ v: base + k * Math.PI }, 1300); s.say(say); yield 2050; }
};
