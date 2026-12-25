/* The living covers.

   F["ds/seg_tree"] = function* (s) { ... } is the figure of ds/seg_tree.hpp. A figure is a generator: it puts shapes on a
   480 x 320 stage, changes them, tells what happens with s.say(), and yields how many milliseconds to wait. The algorithms
   are real and get a new random input on every run. site/build.py joins all files of this folder into one module. */

export const F = {};
const W = 480, H = 320;
const INK = [21, 20, 27, 1], WHITE = [255, 255, 255, 1], NONE = [255, 255, 255, 0];
const SANS = "Archivo, 'Helvetica Neue', Arial, sans-serif", MONO = "'JetBrains Mono', ui-monospace, monospace";

const clamp = (x, a, b) => x < a ? a : x > b ? b : x;
const mix = (a, b, t) => a.map((v, i) => v + (b[i] - v) * t);
const lerp = (a, b, t) => Array.isArray(a) ? a.length === b.length ? a.map((v, i) => lerp(v, b[i], t)) : b : a + (b - a) * t;
const css = c => `rgba(${c[0] | 0},${c[1] | 0},${c[2] | 0},${c[3]})`;
const lin = t => t, out = t => 1 - (1 - t) ** 3, io = t => t < .5 ? 4 * t ** 3 : 1 - (2 - 2 * t) ** 3 / 2;
const back = t => 1 + 2.5 * (t - 1) ** 3 + 1.5 * (t - 1) ** 2;
const range = (a, b) => b === undefined ? range(0, a) : Array.from({ length: Math.max(0, b - a) }, (_, i) => a + i);
const sum = a => a.reduce((x, y) => x + y, 0);
const gcd = (a, b) => b ? gcd(b, a % b) : a;
const cross = (a, b, c) => (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
const dist = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1]);
const lg = x => 31 - Math.clz32(x);
const isPrime = n => { for (let d = 2; d * d <= n; d++) if (n % d === 0) return false; return n > 1; };
const sup = n => String(n).replace(/\d/g, d => "⁰¹²³⁴⁵⁶⁷⁸⁹"[d]).replace("-", "⁻");
const plural = (n, w) => `${n} ${w}${n === 1 ? "" : "s"}`;
const xy = p => Array.isArray(p) ? p : [p.x, p.y];

/* ---------------------------------------------------------------- shapes */

const Z = { path: 0, link: 1, bar: 2, box: 2, node: 3, text: 4, free: 1 };

class Item {
	constructor(s, type, props) { Object.assign(this, { s, type, z: Z[type], a: 1, k: 1, fs: 15, fw: 650, al: "center", fill: NONE, tc: INK, col: INK, t: "" }, props); }
	set(p) { for (const w of this.s.tw) if (w.o === this && w.k in p && w.t0 <= this.s.now) w.off = true; return Object.assign(this, p); }
	to(p, ms = 420, ease = io, delay = 0) { for (const k in p) this.s.tw.push({ o: this, k, to: p[k], t0: this.s.now + delay, ms, ease }); return this; }
	/* w white, k ink, d darker ground, p paler ground, g ground, n nothing */
	tone(n, ms = 220, delay = 0) { const [fill, tc] = this.s.T[n]; this.n = n; return ms ? this.to({ fill, tc }, ms, out, delay) : this.set({ fill, tc }); }
	in(delay = 0, ms = 400) {
		if (this.type === "link" || this.type === "path") return this.set({ p: 0 }).to({ p: 1 }, ms, io, delay);
		if (this.type === "text") { const a = this.a; return this.set({ a: 0 }).to({ a }, ms, out, delay); }
		return this.set({ k: 0 }).to({ k: 1 }, ms, back, delay);
	}
	bump(by = 1.22) { return this.set({ k: by }).to({ k: 1 }, 380, out); }
	die(ms = 240, delay = 0) { this.to({ a: 0 }, ms, out, delay); this.dead = this.s.now + delay + ms; return this; }
	hot(wd = 6) { return this.to({ wd, ca: 1 }, 220, out); }
	cold(wd = 2.5, ca = .55) { return this.to({ wd, ca }, 220, out); }
}

const label = (g, i, x, y, room) => {
	const s = String(i.t); if (!s) return;
	let fs = i.fs * Math.min(1, i.k); if (fs < 2) return;
	const font = f => { g.font = `${i.fw} ${f}px ${i.mono ? MONO : SANS}`; g.wordSpacing = i.mono ? "0px" : f * .07 + "px"; }; font(fs);   /* the bold spaces of Archivo are narrow */
	if (room) { const w = g.measureText(s).width; if (w > room) font(fs *= room / w); }
	g.textAlign = i.al; g.fillStyle = css(i.tc); g.fillText(s, x, y + fs * .35);
};
const paintShape = (g, i) => {
	if (i.fill[3] > .004) { g.fillStyle = css(i.fill); g.fill(); }
	if (i.ring) { g.lineWidth = i.ring; g.strokeStyle = css(i.col); g.stroke(); }
};
const rr = (g, x, y, w, h, r) => { g.beginPath(); g.roundRect ? g.roundRect(x, y, w, h, r) : g.rect(x, y, w, h); };
/* a polyline up to the part p of its length */
const trace = (g, pts, p) => {
	g.beginPath(); g.moveTo(...pts[0]); if (p >= 1) { for (const q of pts) g.lineTo(...q); return pts.at(-1); }
	let left = p * sum(pts.slice(1).map((q, i) => dist(q, pts[i]))), end = pts[0];
	for (let i = 1; i < pts.length && left > 0; i++) { const d = dist(pts[i], pts[i - 1]); end = d <= left ? pts[i] : lerp(pts[i - 1], pts[i], left / d); g.lineTo(...end); left -= d; }
	return end;
};

const DRAW = {
	node(g, i) { const r = i.r * i.k; if (r <= 0) return; g.beginPath(); g.arc(i.x, i.y, r, 0, 7); paintShape(g, i); label(g, i, i.x, i.y, r * 1.72); },
	box(g, i) { const w = i.w * i.k, h = i.h * i.k; if (w <= 0 || h <= 0) return; rr(g, i.x - w / 2, i.y - h / 2, w, h, Math.min(i.rad, w / 2, h / 2)); paintShape(g, i); label(g, i, i.x + (i.dx || 0), i.y, i.al === "center" ? w - 3 : 0); },
	/* stands on y */
	bar(g, i) { const h = i.h * i.k; if (h <= 0) return; rr(g, i.x - i.w / 2, i.y - h, i.w, h, Math.min(i.rad, i.w / 2, h / 2)); paintShape(g, i); label(g, i, i.x, i.y - h + 12, i.w - 2); },
	text(g, i) { label(g, i, i.x, i.y); },
	link(g, i) {
		let a = xy(i.from), b = xy(i.to_); const d = dist(a, b); if (d < 1 || i.p <= 0 || i.wd < .1) return;
		const u = [(b[0] - a[0]) / d, (b[1] - a[1]) / d], ra = i.from.r || 0, rb = i.to_.r || 0, head = i.arrow ? 7 + i.wd * 1.1 : 0;
		const pts = i.bend ? range(25).map(j => { const t = j / 24, q = 4 * t * (1 - t) * i.bend; return [a[0] + (b[0] - a[0]) * t - u[1] * q, a[1] + (b[1] - a[1]) * t + u[0] * q]; }) : [a, b];
		if (i.arrow) {   // stop at the border of the node
			while (pts.length > 2 && dist(pts.at(-1), b) < rb + head + 2) pts.pop();
			while (pts.length > 2 && dist(pts[0], a) < ra) pts.shift();
			const q = pts.at(-1), v = i.bend ? [b[0] - q[0], b[1] - q[1]] : u, l = Math.hypot(...v), w = [v[0] / l, v[1] / l];
			const tip = [b[0] - w[0] * (rb + 3), b[1] - w[1] * (rb + 3)]; if (i.bend) pts.push([tip[0] - w[0] * head, tip[1] - w[1] * head]); else pts[1] = [tip[0] - w[0] * head, tip[1] - w[1] * head];
			if (i.p > .9) { g.fillStyle = css(i.col); g.beginPath(); g.moveTo(...tip); g.lineTo(tip[0] - w[0] * (head + 3) - w[1] * head * .62, tip[1] - w[1] * (head + 3) + w[0] * head * .62); g.lineTo(tip[0] - w[0] * (head + 3) + w[1] * head * .62, tip[1] - w[1] * (head + 3) - w[0] * head * .62); g.globalAlpha *= i.ca; g.fill(); g.globalAlpha /= i.ca || 1; }
		}
		g.globalAlpha *= i.ca; g.strokeStyle = css(i.col); g.lineWidth = i.wd; g.lineCap = i.dash ? "butt" : "round"; g.setLineDash(i.dash || []); trace(g, pts, i.p); g.stroke(); g.setLineDash([]);
	},
	path(g, i) {
		if (i.pts.length < 2 || i.p <= 0) return; const pts = i.closed ? [...i.pts, i.pts[0]] : i.pts;
		g.lineJoin = g.lineCap = "round"; trace(g, pts, i.p); if (i.closed && i.p >= 1) g.closePath();
		if (i.fill[3] > .004) { g.fillStyle = css(i.fill); g.fill(); }
		if (i.wd) { g.globalAlpha *= i.ca; g.setLineDash(i.dash || []); g.strokeStyle = css(i.col); g.lineWidth = i.wd; g.stroke(); g.setLineDash([]); }
	},
	free(g, i) { i.draw(g, i); },
};

/* ---------------------------------------------------------------- the stage */

const calm = matchMedia("(prefers-reduced-motion: reduce)");
const live = new Set(); let raf = 0, last = 0;
const tick = now => { const dt = Math.min(48, now - last); last = now; for (const s of live) s.frame(dt); raf = live.size ? requestAnimationFrame(tick) : 0; };

export class Stage {
	constructor(cv, id, { say = () => {}, seed } = {}) {
		Object.assign(this, { cv, g: cv.getContext("2d"), tell: say, seen: false, paused: calm.matches });
		this.ro = new ResizeObserver(() => this.fit()); this.ro.observe(cv);
		this.eye = new IntersectionObserver(e => { this.seen = e.at(-1).isIntersecting; this.sync(); }, { rootMargin: "40px" }); this.eye.observe(cv);
		this.set(id, seed);
	}
	/* ---- for the page */
	set(id, seed = Math.random() * 2 ** 31 | 0) {
		if (!F[id]) return; this.id = id; this.seed = seed;
		const c = getComputedStyle(this.cv).getPropertyValue("--c").trim() || "#aeb6c0", G = [1, 3, 5].map(i => parseInt(c.slice(i, i + 2), 16)).concat(1);
		this.G = G; this.D = mix(G, INK, .2); this.P = mix(G, WHITE, .52);
		this.T = { w: [WHITE, INK], k: [INK, WHITE], d: [this.D, INK], p: [this.P, INK], g: [G, INK], n: [NONE, INK] };
		Object.assign(this, { it: [], tw: [], t: 0, now: 0, over: false, show: 1, run: F[id](this) });
		if (this.paused) this.still(); this.sync();
	}
	again() { this.set(this.id); }
	pause(on) { this.paused = on; if (!on && this.over) this.again(); this.sync(); }
	close() { this.ro.disconnect(); this.eye.disconnect(); live.delete(this); }
	sync() { if (this.seen && !this.paused) { live.add(this); if (!raf) { last = performance.now(); raf = requestAnimationFrame(tick); } } else live.delete(this); }
	fit() { const w = Math.round(this.cv.clientWidth * Math.min(3, devicePixelRatio || 1)); if (w && this.cv.width !== w) { this.cv.width = w; this.cv.height = Math.round(w * H / W); } this.draw(); }
	still() { let n = 0; while (!this.over && n++ < 1e5) this.step(400); this.t = Math.max(this.t, this.now + 1999); this.tweens(); this.draw(); }
	frame(dt) {
		this.step(dt);
		if (this.over && this.t > this.now + 2400) { this.show = 1 - (this.t - this.now - 2400) / 320; if (this.show <= 0) return this.set(this.id); }
		this.draw();
	}
	step(dt) {
		this.t += dt;
		for (let n = 0; !this.over && this.now <= this.t && n < 1e4; n++) {
			this.tweens(this.now); const r = this.run.next();
			if (r.done) this.over = true; else this.now += Math.max(0, r.value ?? 400);
		}
		this.tweens();
	}
	tweens(t = this.t) {
		const keep = [];
		for (const w of this.tw) {
			if (w.off) continue; if (t < w.t0) { keep.push(w); continue; }
			if (w.from === undefined) { w.from = w.o[w.k]; for (const x of this.tw) if (x !== w && x.o === w.o && x.k === w.k && x.t0 <= w.t0 && x.from !== undefined) x.off = true; }
			const u = w.ms ? clamp((t - w.t0) / w.ms, 0, 1) : 1; w.o[w.k] = u === 1 ? w.to : lerp(w.from, w.to, w.ease(u));
			if (u < 1) keep.push(w);
		}
		this.tw = keep.filter(w => !w.off); if (this.it.some(i => i.dead <= t)) this.it = this.it.filter(i => !(i.dead <= t));
	}
	draw() {
		const { cv, g } = this, k = cv.width / W; g.setTransform(1, 0, 0, 1, 0, 0); g.clearRect(0, 0, cv.width, cv.height); g.setTransform(k, 0, 0, k, 0, 0);
		if (this.messy) { this.it.sort((a, b) => a.z - b.z); this.messy = false; }
		for (const i of this.it) if (i.a > .004) { g.globalAlpha = i.a * Math.max(0, this.show); DRAW[i.type](g, i); }
	}
	/* ---- for the figures */
	say(s) { if (s !== this.said) this.tell(this.said = s); }
	add(type, p) { const i = new Item(this, type, p); this.it.push(i); this.messy = true; return i; }
	node(x, y, t = "", tone = "w", r = 16, p) { return this.add("node", { x, y, t, r, ...p }).tone(tone, 0); }
	box(x, y, w, h, t = "", tone = "w", p) { return this.add("box", { x, y, w, h, t, rad: 6, ...p }).tone(tone, 0); }
	bar(x, y, w, h, t = "", tone = "w", p) { return this.add("bar", { x, y, w, h, t, rad: 4, ...p }).tone(tone, 0); }
	text(x, y, t, fs = 15, p) { return this.add("text", { x, y, t, fs, ...p }); }
	link(from, to_, p) { return this.add("link", { from, to_, wd: 2.5, ca: .55, p: 1, ...p }); }
	path(pts, p) { return this.add("path", { pts, wd: 3, ca: 1, p: 1, ...p }); }
	free(draw, p) { return this.add("free", { draw, ...p }); }
	/* a dot that runs from a to b and disappears */
	dot(a, b, ms = 420, tone = "w", r = 6) { const [x, y] = xy(a), [u, v] = xy(b), d = this.node(x, y, "", tone, r, { z: 2 }).to({ x: u, y: v }, ms, io); d.dead = this.now + ms; return d; }
	/* a centred row of boxes */
	row(a, y, w, p = {}) { const { h = w - 4, tone = "w", gap = 4, cx = W / 2, step = 25, ...q } = p; return a.map((t, i) => this.box(cx + (i - (a.length - 1) / 2) * w, y, w - gap, h, t, tone, q).in(i * step)); }
	rnd() { let t = this.seed = this.seed + 0x6D2B79F5 | 0; t = Math.imul(t ^ t >>> 15, 1 | t); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 2 ** 32; }
	int(a, b) { return a + Math.floor(this.rnd() * (b - a + 1)); }
	ints(n, a, b) { return range(n).map(() => this.int(a, b)); }
	pick(a) { return a[this.int(0, a.length - 1)]; }
	shuffle(a) { a = [...a]; for (let i = a.length - 1; i > 0; i--) { const j = this.int(0, i); [a[i], a[j]] = [a[j], a[i]]; } return a; }
	some(a, n) { return this.shuffle(a).slice(0, n); }

	/* n random points that keep some distance */
	scatter(n, gap = 34, [x0, y0, x1, y1] = [24, 24, 456, 296]) { const P = []; for (let k = 0; P.length < n && k < 9000; k++) { const p = [this.int(x0, x1), this.int(y0, y1)]; if (P.every(q => dist(p, q) >= gap)) P.push(p); } return P; }
	/* parents of a random rooted tree, par[i] < i */
	tree(n, most = 3, reach = 5) { const par = [-1], c = [0]; for (let i = 1; i < n; i++) { let p; do p = this.int(Math.max(0, i - reach), i - 1); while (c[p] >= most); par[i] = p; c[p]++; c[i] = 0; } return par; }
	/* points on a loose grid and the edges between close neighbours (Gabriel graph): connected and without crossings */
	web(cols, rows, { x0 = 40, x1 = 440, y0 = 36, y1 = 284, jit = 15, drop = 0 } = {}) {
		let P = []; for (let r = 0; r < rows; r++) for (let c = 0; c < cols - (r & 1); c++) P.push([x0 + (x1 - x0) * (c + (r & 1) / 2) / (cols - 1) + this.int(-jit, jit), y0 + (y1 - y0) * r / (rows - 1 || 1) + this.int(-jit, jit)]);
		for (let i = 0; i < drop; i++) P.splice(this.int(0, P.length - 1), 1);
		P = P.map(p => [clamp(p[0], 22, W - 22), clamp(p[1], 22, H - 22)]);
		const E = []; P.forEach((a, i) => P.forEach((b, j) => { if (i < j && P.every((c, k) => k === i || k === j || dist(a, c) ** 2 + dist(b, c) ** 2 >= dist(a, b) ** 2)) E.push([i, j]); }));
		return { P, E };
	}
}

/* ---------------------------------------------------------------- trees */

const kidsOf = par => { const k = par.map(() => []); par.forEach((p, i) => p >= 0 && k[p].push(i)); return k; };
/* leaves are spread evenly and a parent stands above the middle of its children; returns [x, y] of every node */
const spread = (kids, roots, { y0 = 34, dy = 52, most = 60, x0 = 26, x1 = 454, gap = 0 } = {}) => {
	let c = 0; const X = [], Y = [];
	const go = (u, d) => { Y[u] = y0 + d * dy; if (!kids[u].length) X[u] = c++; else { kids[u].forEach(v => go(v, d + 1)); X[u] = (X[kids[u][0]] + X[kids[u].at(-1)]) / 2; } };
	roots.forEach(r => { go(r, 0); c += gap; }); c -= gap;
	const w = Math.min(most, (x1 - x0) / Math.max(1, c - 1)), x = (x0 + x1) / 2 - w * (c - 1) / 2; return X.map((v, i) => [x + v * w, Y[i]]);
};
/* binary trees given by L and R: x is the place in order, y is the depth */
const inorder = (L, R, roots, { y0 = 34, dy = 48, most = 42, x0 = 26, x1 = 454, gap = 1 } = {}) => {
	let c = 0; const X = [], Y = []; const go = (u, d) => { if (u < 0) return; go(L[u], d + 1); X[u] = c++; Y[u] = y0 + d * dy; go(R[u], d + 1); };
	roots.forEach(r => { if (r >= 0) { go(r, 0); c += gap; } }); c -= gap;
	const w = Math.min(most, (x1 - x0) / Math.max(1, c - 1)), x = (x0 + x1) / 2 - w * (c - 1) / 2; return X.map((v, i) => [x + v * w, Y[i]]);
};
const move = (nodes, pos, ms = 520) => pos.forEach((p, i) => p && nodes[i].to({ x: p[0], y: p[1] }, ms));
