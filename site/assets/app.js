/* cp_book: the shelf, the search, and the page of a header. Everything here is optional, the pages work without it. */

const $ = (q, r = document) => r.querySelector(q), $$ = (q, r = document) => [...r.querySelectorAll(q)];
const root = document.documentElement, body = document.body, BASE = body.dataset.base;
const calm = matchMedia("(prefers-reduced-motion: reduce)"), mouse = matchMedia("(hover: hover) and (pointer: fine)");
const clamp = (x, a, b) => Math.min(b, Math.max(a, x)), mix = (a, b, t) => a + (b - a) * t;
const make = (tag, props = {}, ...kids) => { const e = Object.assign(document.createElement(tag), props); e.append(...kids); return e; };
const html = s => { const t = document.createElement("template"); t.innerHTML = s.trim(); return t.content.firstElementChild; };
const esc = s => String(s).replace(/[&<>"]/g, c => `&#${c.charCodeAt()};`);
const later = f => (window.requestIdleCallback || (g => setTimeout(g, 300)))(f);

const figures = import(body.dataset.figs), books = fetch(BASE + "search.json").then(r => r.json()).then(a => a.map(([id, name, mod, sum, words, syms, color, loc]) => {
	const plain = s => s.toLowerCase().replace(/[^a-z0-9]+/g, " ").trim();
	return { id, name, mod, sum, color, loc, url: `${BASE}${id}/`, n: plain(name), tight: plain(name).replace(/ /g, ""), parts: plain(name).split(" "), words: [...new Set([...plain(words).split(" "), ...words.toLowerCase().split(" ")])], text: plain(sum).split(" "), syms: syms ? syms.split(" ") : [] };
}));

/* ---------------------------------------------------------------- figures */

const mount = (fig, Stage) => {
	const say = $(".say", fig), pp = $(".pp", fig), st = fig.stage = new Stage($("canvas", fig), fig.dataset.fig, { say: t => say.textContent = t });
	const sync = () => { fig.classList.toggle("paused", st.paused); pp.setAttribute("aria-label", st.paused ? "Play the animation" : "Pause the animation"); };
	pp.onclick = () => { st.pause(!st.paused); sync(); }; $(".again", fig).onclick = () => st.again(); sync();
};
figures.then(({ Stage }) => $$(".fig").forEach(f => mount(f, Stage)));

/* pointing at a row of a band shows the figure of that header */
$$(".band").forEach(band => {
	let t = 0; const fig = $(".fig", band), show = a => { if (!fig.stage || fig.stage.id === a.dataset.fig) return; fig.stage.set(a.dataset.fig); $("canvas", fig).setAttribute("aria-label", "Animation: " + $("span", a).textContent); };
	band.addEventListener("pointerover", e => { const a = e.target.closest(".rows a"); if (a && e.pointerType === "mouse") { clearTimeout(t); t = setTimeout(show, 110, a); } });
	band.addEventListener("focusin", e => { const a = e.target.closest(".rows a"); if (a?.matches(":focus-visible")) show(a); });
});

/* ---------------------------------------------------------------- light and dark */

$(".theme")?.addEventListener("click", e => {
	const next = (root.dataset.theme || (matchMedia("(prefers-color-scheme: dark)").matches ? "dark" : "light")) === "dark" ? "light" : "dark", set = () => { root.dataset.theme = next; try { localStorage.setItem("theme", next); } catch {} };
	if (!document.startViewTransition || calm.matches) return set();
	const r = e.currentTarget.getBoundingClientRect(), x = r.left + r.width / 2, y = r.top + r.height / 2, R = Math.hypot(Math.max(x, innerWidth - x), Math.max(y, innerHeight - y));
	root.classList.add("dye"); const v = document.startViewTransition(set);
	v.ready.then(() => root.animate({ clipPath: [`circle(0 at ${x}px ${y}px)`, `circle(${R}px at ${x}px ${y}px)`] }, { duration: 560, easing: "cubic-bezier(.4, 0, .2, 1)", pseudoElement: "::view-transition-new(root)" })).catch(() => {});
	v.finished.finally(() => root.classList.remove("dye"));
});

/* ---------------------------------------------------------------- search */

/* how well a header fits the words of the query, 0 if one of them is missing */
const rank = (h, q) => {
	const words = q.toLowerCase().split(/[\s_/.]+/).filter(Boolean), all = words.join(""); let t = h.tight === all ? 200 : h.words.includes(all) ? 120 : h.tight.startsWith(all) ? 90 : 0; h.hit = "";
	for (const w of words) {
		const own = h.parts.includes(w) ? 70 : h.parts.some(p => p.startsWith(w)) ? 55 : h.tight.includes(w) ? 34 : 0, alias = h.words.includes(w) ? 60 : h.words.some(x => x.startsWith(w)) ? 40 : 0;
		const f = h.syms.find(x => x.toLowerCase() === w) || h.syms.find(x => x.toLowerCase().startsWith(w)) || (w.length > 2 && h.syms.find(x => x.toLowerCase().includes(w))), sym = f ? f.toLowerCase() === w ? 38 : 22 : 0, text = h.mod === w ? 30 : w.length > 2 && h.text.some(x => x.startsWith(w)) ? 16 : 0;
		const best = Math.max(own, alias, sym, text); if (!best) { if (!t) return 0; continue; } if (best === sym) h.hit = f; t += best;
	}
	return t;
};
const find = async q => { const all = await books; if (!q.trim()) return all; return all.map(h => [rank(h, q), h]).filter(x => x[0]).sort((a, b) => b[0] - a[0]).map(x => x[1]); };

let hunt; const openHunt = () => {
	if (!hunt) {
		hunt = html(`<dialog class="hunt" aria-label="Find a header"><label><svg class="ui" viewBox="0 0 24 24" aria-hidden="true"><path d="M10.5 4a6.5 6.5 0 100 13 6.500 6.500 0 000-13zM15.500 15.500L21 21"/></svg><input type="search" role="combobox" aria-expanded="true" aria-controls="found" aria-label="Find a header" autocomplete="off" spellcheck="false" placeholder="Name, algorithm or function"><button type="button">Close</button></label><ul class="found" id="found" role="listbox" aria-label="Headers"></ul></dialog>`);
		body.append(hunt); const input = $("input", hunt), list = $(".found", hunt); let at = 0;
		const mark = i => { const li = $$("li", list); if (!li.length) return; at = (i + li.length) % li.length; li.forEach((l, k) => l.setAttribute("aria-selected", k === at)); input.setAttribute("aria-activedescendant", li[at].id); li[at].scrollIntoView({ block: "nearest" }); };
		const fill = async () => { const q = input.value, r = await find(q); if (q !== input.value) return; list.innerHTML = r.length ? r.map((h, i) => `<li role="option" id="found-${i}"><a tabindex="-1" href="${h.url}" style="--c:${h.color}"><b>${esc(h.name)}</b><i>${esc(h.hit || h.mod)}</i><span>${esc(h.sum)}</span></a></li>`).join("") : `<p>Nothing on the shelf matches “${esc(q)}”.</p>`; mark(0); };
		input.oninput = fill; $("button", hunt).onclick = () => hunt.close(); hunt.onclick = e => { if (e.target === hunt) hunt.close(); }; hunt.fill = () => { input.value = ""; fill(); };
		hunt.onkeydown = e => { if (e.key === "ArrowDown" || e.key === "ArrowUp") { e.preventDefault(); mark(at + (e.key === "ArrowDown" ? 1 : -1)); } if (e.key === "Enter" && e.target === input) { e.preventDefault(); $$("a", list)[at]?.click(); } };
		list.onpointermove = e => { const li = e.target.closest("li"); if (li && li.getAttribute("aria-selected") !== "true") { const i = $$("li", list).indexOf(li); at = i; $$("li", list).forEach((l, k) => l.setAttribute("aria-selected", k === i)); } };
	}
	hunt.fill(); hunt.showModal(); $("input", hunt).focus();
};
const seek = $("#q");
$$("[data-open-search]").forEach(b => b.onclick = openHunt);
addEventListener("keydown", e => {
	const typing = e.target.closest?.("input, textarea, [contenteditable]"); if (!((e.key === "/" && !typing && !e.ctrlKey && !e.metaKey && !e.altKey) || (e.key === "k" && (e.ctrlKey || e.metaKey)))) return;
	e.preventDefault(); if (hunt?.open) return; if (seek) { seek.focus({ preventScroll: true }); seek.select(); seek.scrollIntoView({ block: "center", behavior: calm.matches ? "auto" : "smooth" }); } else openHunt();
});

/* ---------------------------------------------------------------- pulling a book out of the shelf */

const COVER = [330, 232];   /* height and width of a cover that is all the way out */
const vols = new Map(); let hand = [0, 0], spin = 0, before = 0;
const ease = t => t <= 0 ? 0 : t >= 1 ? 1 + (t - 1) * .6 : t < .5 ? 2 * t * t : 1 - (2 - 2 * t) ** 2 / 2;

class Vol {
	constructor(li) {
		const a = $("a", li), r = a.getBoundingClientRect(), host = li.closest(".unit, .next"), o = host.getBoundingClientRect(), [H, D] = COVER, k = this.k0 = a.offsetHeight / H, T = a.offsetWidth / k, id = li.dataset.id, name = $(".t", a).textContent, words = name.match(/[^_]{1,2}_[^_]+_?|[^_]+_?/g);
		Object.assign(this, { li, p: 0, v: 0, goal: 1, T, lean: parseFloat(getComputedStyle(a).rotate) || 0, x0: r.left - o.left + r.width / 2, y0: r.top - o.top + r.height / 2, tx: 0, ty: 0 });
		this.x1 = clamp(this.x0, 12 + T / 2, o.width - 12 - D * .93 - T * .25); this.y1 = Math.max(Math.min(r.bottom + 12, innerHeight - 10) - o.top - H / 2, 10 + H / 2 - o.top); this.mid = [o.left + this.x1 + D / 2, o.top + this.y1];
		const mark = $(".mark", a).outerHTML, size = Math.min(46, (D - 36) / li.dataset.em);
		this.el = html(`<div class="vol ${[...li.classList].find(c => c.startsWith("m-"))}" aria-hidden="true" style="--c:${li.style.getPropertyValue("--c")};--k:${1 / k}"><div class="glow" style="left:${-T / 2 - 40}px;top:${H / 2 - 34}px;width:${D + T + 60}px;height:64px"></div><div class="cube">
			<div class="face paper" style="left:${-T / 2}px;top:${-H / 2 - D}px;width:${T}px;height:${D}px;transform:translateY(1px) rotateX(90deg)"></div>
			<div class="face front" style="left:${T / 2}px;top:${-H / 2}px;width:${D}px;height:${H}px;transform:rotateY(90deg);--ts:${size}px"><b>${words.map(w => `<span>${esc(w)}</span>`).join("")}</b><p></p><canvas></canvas></div>
			<div class="face side" style="left:${-T / 2}px;top:${-H / 2}px;width:${T}px;height:${H}px;padding:${32 / k}px 0 ${8 / k}px"><span class="t" style="font-size:${parseFloat(li.style.getPropertyValue("--fs")) / k}px">${esc(name)}</span>${mark}<i class="round"></i></div></div></div>`);
		$(".side .mark", this.el).style.cssText = `width:${17 / k}px;height:${17 / k}px`; host.append(this.el); [this.cube, this.front, this.side, this.glow] = [".cube", ".front", ".side", ".glow"].map(q => $(q, this.el));
		books.then(all => $("p", this.el).textContent = all.find(b => b.id === id)?.sum || ""); figures.then(({ Stage, F }) => { if (F[id] && this.el.isConnected) this.stage = new Stage($("canvas", this.el), id); }); li.classList.add("out"); this.draw();
	}
	step(dt) {
		const [k, c] = this.goal ? [105, 15.5] : [190, 27]; for (let n = 0; n < 4; n++) { this.v += (k * (this.goal - this.p) - c * this.v) * dt / 4; this.p += this.v * dt / 4; }
		const x = this.goal ? clamp((hand[0] - this.mid[0]) / 260, -1, 1) : 0, y = this.goal ? clamp((hand[1] - this.mid[1]) / 260, -1, 1) : 0; this.tx += (x - this.tx) * Math.min(1, dt * 9); this.ty += (y - this.ty) * Math.min(1, dt * 9); this.draw();
		if (!this.goal && this.p < .004) { this.close(); return false; } return true;
	}
	draw() {
		const p = this.p, out = ease(p / .62), turn = ease((p - .16) / .84), k = mix(this.k0, 1, out), y = -66 * turn + this.tx * 7 * turn, x = -7 * turn - this.ty * 4 * turn;
		this.el.style.transform = `translate(${mix(this.x0, this.x1, out)}px,${mix(this.y0, this.y1, out)}px)`; this.cube.style.transform = `scale3d(${k},${k},${k}) rotateX(${x}deg) rotateY(${y}deg) rotateZ(${this.lean * (1 - Math.min(1, p * 3))}deg)`;
		this.front.style.setProperty("--dim", .5 * Math.max(0, 1 - turn)); this.side.style.setProperty("--dim", .42 * clamp(turn, 0, 1)); this.glow.style.opacity = .8 * clamp(out, 0, 1);
	}
	close() { this.stage?.close(); this.el.remove(); this.li.classList.remove("out"); vols.delete(this.li); }
}
const turn = now => { const dt = Math.min(.04, (now - before) / 1000); before = now; for (const v of [...vols.values()]) v.step(dt); spin = vols.size ? requestAnimationFrame(turn) : 0; };
let held = null, wait = 0; const pull = li => {
	if (held === li) return; held = li; for (const [l, v] of vols) if (l !== li) { v.goal = 0; v.stage?.pause(true); v.el.style.zIndex = 8; }
	if (!li || calm.matches) return; let v = vols.get(li); if (v) { v.goal = 1; v.stage?.pause(false); v.el.style.zIndex = 9; } else vols.set(li, v = new Vol(li)); if (!spin) { before = performance.now(); spin = requestAnimationFrame(turn); }
};
const drop = () => { clearTimeout(wait); wait = 0; pull(null); };

$$(".shelf").forEach(ul => {
	const near = e => { for (const li of ul.children) { const a = li.firstElementChild?.matches("a") ? li.firstElementChild : li.children[1]; if (!a || !li.classList.contains("book")) continue; const r = li.getBoundingClientRect(), d = Math.abs(e.clientX - r.left - r.width / 2), on = e.clientY > r.top && e.clientY < r.bottom && d < 150; const up = on ? Math.round(13 * (1 - d / 150) ** 2) : 0; if ((li.up || 0) !== up) { li.up = up; a.style.setProperty("--up", up); } } };
	let q = 0; ul.addEventListener("pointermove", e => { if (e.pointerType !== "mouse") return; hand = [e.clientX, e.clientY]; if (!q) q = requestAnimationFrame(() => { q = 0; near(e); }); });
	ul.addEventListener("pointerover", e => { if (e.pointerType !== "mouse") return; const li = e.target.closest(".book"); clearTimeout(wait); wait = setTimeout(pull, held ? 50 : 90, li); });
	ul.addEventListener("pointerleave", e => { if (e.pointerType !== "mouse") return; near({ clientX: -999, clientY: -999 }); clearTimeout(wait); wait = setTimeout(pull, 120, null); });
	ul.addEventListener("focusin", e => { const a = e.target.closest(".book a"); if (a?.matches(":focus-visible")) pull(a.parentElement); }); ul.addEventListener("focusout", () => { if (!ul.contains(document.activeElement)) drop(); });
});
addEventListener("resize", () => { for (const v of [...vols.values()]) v.close(); held = null; });

/* ---------------------------------------------------------------- arranging and filtering the shelf */

const unit = $(".unit"), shelf = unit && $(".shelf", unit);
/* a leaning book needs a neighbour on its left that is tall enough */
const settle = () => shelf && $$(".book.lean", shelf).forEach(li => { li.classList.remove("flat"); let p = li.previousElementSibling; while (p && !p.offsetWidth) p = p.previousElementSibling; const ok = p?.matches(".book") && p.offsetTop === li.offsetTop && +p.style.getPropertyValue("--h") >= +li.style.getPropertyValue("--h") * .985 && !p.matches(".lean"); li.classList.toggle("flat", !ok); });

if (shelf) {
	const first = $$(".book", shelf), hits = $(".hits", unit), box = () => shelf.getBoundingClientRect(); let order = "mod";
	const sorted = () => order === "mod" ? first : [...first].sort((a, b) => order === "loc" ? b.dataset.loc - a.dataset.loc : $(".t", a).textContent.localeCompare($(".t", b).textContent));
	const flip = (list, all = first) => {
		for (const v of [...vols.values()]) v.close(); held = null; root.classList.add("seen"); const old = new Map(all.map(l => [l, l.offsetWidth ? l.getBoundingClientRect() : null])), o = box(), on = new Set(list);
		if (!calm.matches) for (const [l, r] of old) if (r && !on.has(l)) { const g = l.cloneNode(true); g.classList.add("ghost"); g.classList.add("flat"); g.style.left = r.left - o.left + "px"; g.style.top = r.top - o.top + "px"; shelf.append(g); g.animate({ transform: ["none", "translateY(54px)"], opacity: [1, 0] }, { duration: 260, easing: "ease-in" }).onfinish = () => g.remove(); }
		all.forEach(l => l.hidden = !on.has(l)); shelf.prepend(...list); shelf.classList.toggle("mixed", order !== "mod" || list.length !== all.length); settle(); deco?.fit(); if (calm.matches) return;
		list.forEach((l, i) => { const a = old.get(l), b = l.getBoundingClientRect(); if (!a) { l.animate({ transform: ["translateY(-46px)", "none"], opacity: [0, 1] }, { duration: 320, easing: "cubic-bezier(.2, .8, .2, 1)" }); return; } const x = a.left - b.left, y = a.top - b.top; if (!x && !y) return; const far = Math.min(1, Math.hypot(x, y) / 500); l.style.zIndex = 2; l.animate([{ transform: `translate(${x}px,${y}px)`, easing: "cubic-bezier(.35, 0, .65, .6)" }, { transform: `translate(${x * .45}px,${y * .45 - 26 - 44 * far}px) rotate(${clamp(x / 90, -9, 9)}deg)`, offset: .48, easing: "cubic-bezier(.3, .4, .3, 1)" }, { transform: "none" }], { duration: 420 + 380 * far, delay: Math.min(260, i * 5), fill: "backwards" }).onfinish = () => l.style.zIndex = ""; });
	};
	$$(".sort button").forEach(b => b.onclick = () => { order = b.dataset.sort; $$(".sort button").forEach(x => x.setAttribute("aria-pressed", x === b)); seek.value = ""; hits.textContent = ""; flip(sorted()); });
	const by = new Map(first.map(l => [l.dataset.id, l])); let turnNo = 0, best = null;
	const filter = async () => {
		const q = seek.value.trim(), no = ++turnNo; if (!q) { hits.textContent = ""; best = null; flip(sorted()); return; } const r = (await find(q)).filter(h => by.has(h.id)); if (no !== turnNo) return; best = r[0]; flip(r.map(h => by.get(h.id)));
		hits.textContent = r.length ? `${r.length} ${r.length === 1 ? "book" : "books"}. Enter opens ${best.name}` : `Nothing on the shelf matches “${q}”`; clearTimeout(wait); if (best && mouse.matches) wait = setTimeout(() => { hand = [innerWidth / 2, innerHeight / 2]; pull(by.get(best.id)); }, 460);
	};
	seek.addEventListener("input", filter); seek.addEventListener("keydown", e => { if (e.key === "Escape") { seek.value = ""; filter(); drop(); } }); seek.form.onsubmit = e => { e.preventDefault(); if (best) $("a", by.get(best.id)).click(); }; seek.addEventListener("blur", () => setTimeout(() => !shelf.matches(":hover") && drop(), 150));
	const given = new URLSearchParams(location.search).get("q"); if (given) seek.value = given; if (seek.value) filter();
}

/* ---------------------------------------------------------------- balloons: a solved problem earns one */

const balloon = c => `<path fill="${c}" d="M0-1.500C-9-6-16.500-15-16.500-25a16.500 17.500 0 0133 0C16.500-15 9-6 0-1.500z"/><path fill="${c}" d="M-3.400 2.600L0-2.400l3.400 5z"/><path fill="none" stroke="#fff" stroke-opacity=".75" stroke-width="2.600" stroke-linecap="round" d="M-10-26c.3-5 3-8.600 7-10"/>`;
const deco = shelf && (() => {
	const colors = [...new Set($$(".book", shelf).map(l => l.style.getPropertyValue("--c")))], li = html(`<li class="deco" aria-hidden="true"><svg><g class="strings"></g><g class="bunch"></g><g class="duck"><path fill="#ffd02f" d="M4 31c-1.500 14 9 22 27 22 19 0 31-8 32-21 .4-6-2-11-5-12-3 6-8 8-14 8-5 0-8-2-9-5 4-3 6-7 6-11C41 5 36 0 28.500 0S16 5 16 12c0 5 2 8 4 11-7 0-15 1-16 8z"/><path fill="#ff8a1f" d="M17 9C11 8 5 9 3.500 12.500c1.500 4 8 5.500 14 3.500z"/><circle cx="25" cy="9.500" r="2.700" fill="#15141b"/><path fill="none" stroke="#d99a00" stroke-width="2.600" stroke-linecap="round" d="M27 34c5 7 17 7 22-1"/></g></svg></li>`);
	shelf.append(li); const svg = $("svg", li), duck = $(".duck", li), NS = "http://www.w3.org/2000/svg", add = (p, t, a) => { const e = document.createElementNS(NS, t); for (const k in a) e.setAttribute(k, a[k]); return p.appendChild(e); };
	const B = colors.map((c, i) => { const g = add($(".bunch", li), "g", {}); g.innerHTML = balloon(c); return { g, s: add($(".strings", li), "path", { class: "string" }), a: (i - (colors.length - 1) / 2) / colors.length, i, x: 0, y: 0, vx: 0, vy: 0 }; });
	let W = 0, ax = 0, ay = 0, raf = 0, last = 0, on = false, hop = 0, ptr = null, t = 0;
	const home = b => { const row = b.i % 3; return [ax + b.a * Math.min(230, W * .8) * (row === 1 ? .82 : 1), 62 + row * 34 + 66 * b.a * b.a]; };
	const draw = () => { const dy = hop > 0 ? -26 * Math.sin(Math.PI * (1 - hop)) : 0; duck.setAttribute("transform", `translate(${ax - 34} ${ay - 53 + dy}) rotate(${hop > 0 ? 8 * Math.sin(Math.PI * 2 * hop) : 0} 32 53)`); for (const b of B) { const kx = ax + 6, ky = ay - 24 + dy; b.g.setAttribute("transform", `translate(${b.x.toFixed(1)} ${b.y.toFixed(1)}) rotate(${clamp((b.x - ax) * .09 + b.vx * .06, -24, 24).toFixed(1)})`); b.s.setAttribute("d", `M${kx} ${ky}Q${(b.x + kx) / 2 + (kx - b.x) * .18} ${(b.y + ky) / 2 + 12} ${b.x.toFixed(1)} ${(b.y + 2).toFixed(1)}`); } };
	const tick = now => {
		const dt = Math.min(.035, (now - last) / 1000); last = now; t += dt; if (hop > 0) hop -= dt * 2.200; const wind = Math.sin(t * .7) * 9 + Math.sin(t * 1.900 + 1) * 5;
		for (const b of B) { const [hx, hy] = home(b); let fx = (hx + wind + Math.sin(t * 1.300 + b.i * 1.700) * 4 - b.x) * 15 - b.vx * 3.200, fy = (hy + Math.sin(t * 1.700 + b.i) * 3 - b.y) * 19 - b.vy * 3.600; if (ptr) { const dx = b.x - ptr[0], dy = b.y - 22 - ptr[1], d = Math.hypot(dx, dy) || 1; if (d < 74) { fx += dx / d * (74 - d) * 34; fy += dy / d * (74 - d) * 22; } } b.vx += fx * dt; b.vy += fy * dt; b.x += b.vx * dt; b.y += b.vy * dt; }
		draw(); raf = on ? requestAnimationFrame(tick) : 0;
	};
	const run = () => { if (on && !raf && !calm.matches) { last = performance.now(); raf = requestAnimationFrame(tick); } };
	const fit = () => { li.hidden = false; const row = $$(".book:not([hidden]):not(.ghost)", shelf); if (row.length) shelf.insertBefore(li, row.at(-1).nextSibling); if (row.length > 12 && row.at(-1).offsetTop !== li.offsetTop) li.hidden = true; if (li.hidden) return; const w = li.clientWidth, y = svg.clientHeight, dx = w / 2 - ax; W = w; ax = w / 2; ay = y; for (const b of B) { if (!b.x) [b.x, b.y] = home(b); else b.x += dx; } draw(); run(); };
	new IntersectionObserver(e => { on = e.at(-1).isIntersecting; run(); }).observe(li); li.addEventListener("pointermove", e => { const r = svg.getBoundingClientRect(); ptr = [e.clientX - r.left, e.clientY - r.top]; }); li.addEventListener("pointerleave", () => ptr = null);
	duck.addEventListener("pointerdown", () => { hop = 1; for (const b of B) { b.vy -= 90 + 60 * Math.random(); b.vx += 160 * (Math.random() - .5); } run(); });
	return { fit };
})();
if (shelf) { settle(); deco.fit(); let w = innerWidth; addEventListener("resize", () => { if (w === innerWidth) return; w = innerWidth; settle(); deco.fit(); }); document.fonts?.ready.then(() => deco.fit()); }

const release = (from, c) => { if (calm.matches) return; const r = from.getBoundingClientRect(), e = html(`<div class="lift" style="left:${r.left + r.width / 2 - 23}px;top:${r.top - 46}px"><svg viewBox="-23 -46 46 110" width="46" height="110"><path fill="none" stroke="#15141b" stroke-width="1.400" d="M0 2C-7 18 7 34 0 60"/>${balloon(c)}</svg></div>`); body.append(e); const s = (Math.random() - .5) * 120; e.animate([{ transform: "translateY(40px) scale(.3)" }, { transform: `translate(${s * .1}px,-20px) scale(1.150)`, offset: .14 }, { transform: `translate(${s}px,${-r.top * .5 - 60}px) rotate(${s / 14}deg) scale(1.150)`, offset: .55 }, { transform: `translate(${s * .4}px,${-r.top - 160}px) rotate(${-s / 14}deg) scale(1.150)` }], { duration: 2600, easing: "cubic-bezier(.3, .2, .6, 1)" }).onfinish = () => e.remove(); };
let note = 0; const toast = t => { $(".toast")?.remove(); const e = make("div", { className: "toast", textContent: t }); e.setAttribute("role", "status"); body.append(e); clearTimeout(note); note = setTimeout(() => e.remove(), 2800); };

/* ---------------------------------------------------------------- the page of one header */

const read = $(".read[data-path]");
if (read) {
	const path = read.dataset.path, deps = JSON.parse(read.dataset.deps), scopes = JSON.parse(read.dataset.scopes), code = $("#p-code"), store = new Map(), others = [...new Set($$(".strip i").map(i => i.style.background))].filter(c => c !== getComputedStyle($(".cover")).backgroundColor);
	const raw = p => { if (!store.has(p)) store.set(p, fetch(BASE + p).then(r => { if (!r.ok) throw new Error(p); return r.text(); })); return store.get(p); }; later(() => [...deps, path].forEach(p => raw(p).catch(() => store.delete(p))));
	/* comments go away, strings and numbers like 1'000 stay as they are */
	const LEX = /(?:u8|[uUL])?R"([^()\\\s]{0,16})\([\s\S]*?\)\1"|"(?:[^"\\\n]|\\[\s\S])*"|\b\d(?:'?[\w.])*|'(?:[^'\\\n]|\\[\s\S])+'|\/\/(?:[^\n\\]|\\[\s\S])*|\/\*[\s\S]*?\*\//g;
	const bare = s => s.replace(LEX, m => /^\/[/*]/.test(m) ? "\0" : m).split("\n").filter(l => !/^[\s\0]*\0[\s\0]*$/.test(l)).map(l => l.replace(/\0/g, " ").replace(/\s+$/, "")).join("\n");
	const tidy = s => s.replace(/^#pragma once\n/m, "").replace(/\n{3,}/g, "\n\n").trim() + "\n";
	const text = async what => { const parts = await Promise.all((what === "all" ? [...deps, path] : [path]).map(raw)), off = $("#bare").checked; return parts.map(s => tidy(off ? bare(s) : s)).join("\n"); };
	const put = async s => { try { await navigator.clipboard.writeText(s); } catch { const t = make("textarea", { value: s }); t.style.cssText = "position:fixed;opacity:0"; body.append(t); t.select(); const ok = document.execCommand("copy"); t.remove(); if (!ok) throw new Error("copy"); } };
	window.cp = { text };   /* used by the tests of this page */
	$$("[data-copy]").forEach(b => b.onclick = async () => { try { const s = await text(b.dataset.copy); await put(s); release(b, others[Math.floor(Math.random() * others.length)]); toast(`Copied ${s.split("\n").length - 1} lines`); } catch { toast("Copying failed. Open the file on GitHub instead"); } });

	/* code and test */
	$$("[role=tab]", read).forEach((t, i, all) => { t.onclick = async () => { all.forEach(x => { const on = x === t; x.setAttribute("aria-selected", on); x.tabIndex = on ? 0 : -1; document.getElementById(x.getAttribute("aria-controls")).hidden = !on; }); follow(); const src = t.dataset.src; if (src) { delete t.dataset.src; const p = $("#p-test"); try { const r = await fetch(src); if (!r.ok) throw 0; p.innerHTML = await r.text(); } catch { p.innerHTML = '<p class="wait">The test could not be loaded.</p>'; t.dataset.src = src; } } }; t.onkeydown = e => { if (/^Arrow(Left|Right)$/.test(e.key) && all.length > 1) { const n = all[(i + 1) % all.length]; n.focus(); n.click(); } }; });

	/* the name of the struct or function on top of the screen */
	const bar = $(".tools"), scope = $(".scope"), items = $$(".outline a").map(a => [+a.hash.slice(2), a.parentElement]); let q = 0;
	const follow = () => { q = 0; if (code.hidden) { scope.textContent = ""; return; } const r = code.getBoundingClientRect(), y = Math.max(bar.getBoundingClientRect().bottom, 0) + 6, l = r.top < y && document.elementFromPoint(r.left + Math.min(200, r.width / 2), y)?.closest(".l"), n = l && code.contains(l) ? +l.dataset.n : 0; if (!word) scope.textContent = scopes.filter(([a, b]) => a <= n && n <= b).map(x => x[2]).join("::"); let now = null; for (const [a, li] of items) if (a <= n + 2) now = li; for (const [, li] of items) li.classList.toggle("now", li === now && n > 0); };
	addEventListener("scroll", () => { if (!q) q = requestAnimationFrame(follow); }, { passive: true });

	/* a click on a name shows every place where it is used, a click on a line number gives a link */
	let word = ""; const light = (w, box) => { word = w; if (!window.Highlight) return; CSS.highlights.delete("word"); if (!w) return follow(); const rs = [], re = new RegExp(`(?<![\\w$])${w.replace(/\$/g, "\\$")}(?![\\w$])`, "g"), walk = document.createTreeWalker(box, NodeFilter.SHOW_TEXT); for (let n; n = walk.nextNode();) for (const m of n.data.matchAll(re)) { const r = new Range(); r.setStart(n, m.index); r.setEnd(n, m.index + w.length); rs.push(r); } CSS.highlights.set("word", new Highlight(...rs)); scope.textContent = `${w}: ${rs.length} ${rs.length === 1 ? "place" : "places"}`; };
	const go = () => { $$(".l.at").forEach(l => l.classList.remove("at")); const l = /^#[LT]\d+$/.test(location.hash) && document.getElementById(location.hash.slice(1)); if (l) { l.classList.add("at"); const d = l.closest("details"); if (d && !d.open) { d.open = true; l.scrollIntoView({ block: "center" }); } } };
	$$(".src .code").forEach(box => box.addEventListener("click", e => {
		const l = e.target.closest(".l"); if (!l) return; if (e.clientX - l.getBoundingClientRect().left < 52) { history.replaceState(null, "", "#" + l.id); go(); return; } if (!getSelection().isCollapsed) return;
		const p = document.caretPositionFromPoint?.(e.clientX, e.clientY), r = p ? null : document.caretRangeFromPoint?.(e.clientX, e.clientY), node = p ? p.offsetNode : r?.startContainer, at = p ? p.offset : r?.startOffset; if (node?.nodeType !== 3) return light("", box); let a = at, b = at; while (a > 0 && /[\w$]/.test(node.data[a - 1])) a--; while (b < node.data.length && /[\w$]/.test(node.data[b])) b++; const w = node.data.slice(a, b); light(/^[A-Za-z_$]/.test(w) && w !== word ? w : "", box);
	}));
	addEventListener("keydown", e => { if (e.key === "Escape" && word) light("", code); }); addEventListener("hashchange", go); go(); follow();
}

/* ---------------------------------------------------------------- from the shelf to the page: the cover grows into the page */

addEventListener("pageswap", e => {
	if (!e.viewTransition || !e.activation) return; const to = new URL(e.activation.entry.url).pathname, li = $$(".book:not(.ghost)").find(l => $("a", l).pathname === to && l.offsetWidth); if (!li) return;
	const v = vols.get(li), r = (v && v.p > .3 ? v.front : $("a", li)).getBoundingClientRect(); if (r.bottom < 0 || r.top > innerHeight) return; $$(".cover").forEach(c => c.style.viewTransitionName = "none"); try { sessionStorage.grow = 1; } catch {}
	const flat = make("div", { className: "flat-cover" }); flat.style.cssText = `position:fixed;z-index:99;left:${r.left}px;top:${r.top}px;width:${r.width}px;height:${r.height}px;background:${li.style.getPropertyValue("--c")};border-radius:4px;view-transition-name:cover`; body.append(flat); setTimeout(() => { flat.remove(); $$(".cover").forEach(c => c.style.viewTransitionName = ""); }, 900);
});
/* back from the browser's cache: the page is still as it was left */
addEventListener("pageshow", e => { if (e.persisted) { for (const v of [...vols.values()]) v.close(); held = null; $$(".flat-cover").forEach(f => f.remove()); $$(".cover").forEach(c => c.style.viewTransitionName = ""); } });
