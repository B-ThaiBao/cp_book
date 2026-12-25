#!/usr/bin/env python3
"""
Builds the web page of cp_book: https://b-thaibao.github.io/cp_book/

    python3 site/build.py            write everything to _site/
    python3 site/build.py --serve    same, then serve http://localhost:8000/cp_book/

Everything comes from the headers: the note on top, the code itself, and the #include lines of
its test, which tell what must come before it. Summaries, search words and colours are in
site/meta.py. GitHub Actions runs this file on every push to master (.github/workflows/pages.yml).
Needs Python 3.9+ and no packages.
"""
import hashlib, html, json, re, shutil, sys
from collections import namedtuple
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from meta import HEADERS, KNOWN, MODULES

ROOT = Path(__file__).resolve().parent.parent
SITE, OUT = ROOT / "site", ROOT / "_site"
BASE = "/cp_book/"
HOST = "https://b-thaibao.github.io"
REPO = "https://github.com/B-ThaiBao/cp_book"
INK = "#15141b"
esc = lambda s: html.escape(str(s), quote=True)

# ---------------------------------------------------------------- C++ lexer

Tok = namedtuple("Tok", "k s line")
RX = re.compile(
	r'(?P<ws>[ \t\r\f\v]+|\\\n)|(?P<nl>\n)|(?P<lc>//(?:[^\n\\]|\\.|\\\n)*)|(?P<bc>/\*.*?\*/)'
	r'|(?P<raw>(?:u8|[uUL])?R"(?P<d>[^()\\\s]{0,16})\(.*?\)(?P=d)")'
	r'|(?P<str>(?:u8|[uUL])?"(?:[^"\\\n]|\\.)*")' r"|(?P<chr>(?:u8|[uUL])?'(?:[^'\\\n]|\\.)+')"
	r'|(?P<inc>(?<=\#include)[ \t]*<[^>\n]*>)' r"|(?P<num>\.?\d(?:[eEpP][+-]|'?[\w.])*)" r'|(?P<id>[A-Za-z_$][\w$]*)'
	r'|(?P<op><=>|<<=|>>=|\.\.\.|->\*|->|\+\+|--|<<|>>|<=|>=|==|!=|&&|\|\||[-+*/%&|^]=|::|\#\#|\.\*|[^\w\s])', re.S)
BLANK = {"ws", "nl", "lc", "bc"}

def lex(src):
	out, i, line = [], 0, 1
	while i < len(src):
		m = RX.match(src, i); s = m.group(0)
		out.append(Tok("raw" if m.lastgroup == "d" else m.lastgroup, s, line)); line += s.count("\n"); i = m.end()
	return out

KEYWORDS = set("""alignas auto break case catch const constexpr continue decltype default delete do else enum explicit extern
false for friend goto if inline mutable namespace new noexcept nullptr operator private protected public return sizeof static
static_assert static_cast reinterpret_cast const_cast dynamic_cast struct switch template this throw true try typedef typename
union using virtual volatile while class""".split())
TYPES = set("""bool char double float int long short signed unsigned void size_t string vector array pair tuple map set multiset
multimap unordered_map unordered_set queue deque stack priority_queue bitset function less greater less_equal greater_equal
initializer_list numeric_limits mt19937 mt19937_64 ostream istream enable_if is_integral is_same decay common_type""".split())

# ---------------------------------------------------------------- outline of a header

Sym = namedtuple("Sym", "kind name line end depth")

def outline(toks):
	"""structs, functions and macros of a file with the lines they cover"""
	syms, S, skip = [], [], False
	for i, t in enumerate(toks):
		if t.k == "nl": skip = False
		elif t.s == "#" and not skip:
			skip = True
			rest = [x for x in toks[i + 1:i + 8] if x.k not in BLANK]
			if len(rest) > 1 and rest[0].s == "define": syms.append(Sym("macro", rest[1].s, t.line, t.line, 0))
		elif t.k not in BLANK and not skip: S.append(t)
	stack, head, par, ini = [], [], 0, 0
	for t in S:
		if t.s in "([": par += 1
		elif t.s in ")]": par -= 1
		elif t.s == "{" and (ini or (par == 0 and in_ctor(head))): ini += 1; par += ini == 1    # member{0} of a constructor is no body
		elif t.s == "}" and ini:
			ini -= 1; par -= ini == 0
			if par == 0: head.append(t); continue
		if par == 0 and t.s == "{":
			kind, name = classify(head) if not stack or stack[-1][0] in ("struct", "namespace") else ("block", "")
			stack.append((kind, name, head[0].line if head else t.line, len([s for s in stack if s[0] == "struct"]))); head = []
		elif par == 0 and t.s == "}":
			if stack:
				kind, name, line, depth = stack.pop()
				if kind in ("struct", "function") and name: syms.append(Sym(kind, name, line, t.line, depth))
			head = []
		elif par == 0 and (t.s == ";" or (t.s == ":" and len(head) == 1)): head = []
		else: head.append(t)
	return sorted(syms, key=lambda s: (s.line, -s.end))

def in_ctor(head):
	h = [t.s for t in head]
	return len(h) > 3 and head[-1].k == "id" and h[-2] in (":", ",") and ")" in h and ":" in h[h.index(")"):]

def classify(head):
	h = [t.s for t in head]
	while h[:1] == ["template"]:                       # drop template <...>
		d, i = 0, 1
		while i < len(h):
			d += {"<": 1, ">": -1, ">>": -2}.get(h[i], 0); i += 1
			if d <= 0: break
		h, head = h[i:], head[i:]
	if "namespace" in h: return "namespace", h[-1]
	ang = 0
	for i, s in enumerate(h):
		if s in ("struct", "class", "union", "enum") and ang == 0 and "(" not in h[:i]:
			names = [t.s for t in head[i + 1:] if t.k == "id" and t.s not in ("class", "struct", "alignas")]
			return "struct", names[0] if names else ""
		if s == "operator": return "function", "operator " + "".join(h[i + 1:h.index("(", i + (3 if h[i + 1:i + 3] == ["(", ")"] else 1))])
		if s == "=" and ang == 0: return "init", ""
		if s == "<" and i and head[i - 1].k == "id": ang += 1
		elif s in (">", ">>") and ang: ang = max(0, ang - len(s))
		elif s == "(" and ang == 0 and i and head[i - 1].k == "id" and h[i - 1] not in ("alignas", "noexcept", "decltype"):
			return "function", ("~" if i > 1 and h[i - 2] == "~" else "") + h[i - 1]
	return "block", ""

# ---------------------------------------------------------------- code to HTML

def paint(toks, syms, types):
	"""one HTML string per line"""
	defs = {(s.name, l): s for s in syms for l in range(s.line, s.line + 6)}
	lines, done, pp = [[]], set(), False
	for i, t in enumerate(toks):
		nxt = next((x for x in toks[i + 1:i + 3] if x.k != "ws"), None); c = ""
		if t.k == "nl": pp = False
		elif t.k in ("lc", "bc"): c = "c"
		elif t.k in ("str", "chr", "raw", "inc"): c = "s"
		elif t.k == "num": c = "n"
		elif t.s == "#": pp, c = True, "m"
		elif t.k == "id":
			if pp and toks[i - 1].s in ("#", "# ") : c = "m"
			elif t.s in KEYWORDS: c = "k"
			elif (d := defs.get((t.s, t.line))) and d not in done and nxt and nxt.s in ("(", "{", ":", "<", "\n"): c = "f"; done.add(d)
			elif t.s in TYPES or t.s in types or t.s.endswith("_t"): c = "t"
		for j, part in enumerate(t.s.split("\n")):
			if j: lines.append([])
			if part: lines[-1].append(f"<span class={c}>{esc(part)}</span>" if c else esc(part))
	if len(lines) > 1 and not lines[-1]: lines.pop()
	return ["".join(l) for l in lines]

def code_html(lines, folds=(), pre="L"):
	"""folds: [(first, last)] line ranges of the notes, they are closed because the page shows them as text"""
	out, start = [], {a: b for a, b in folds}; end = {b for _, b in folds}
	for n, l in enumerate(lines, 1):
		if n in start: out.append(f'<details class=fold><summary>note, {start[n] - n + 1} lines</summary>')
		out.append(f"<span class=l id={pre}{n} data-n={n}>{l}</span>")
		if n in end: out.append("</details>")
	return "".join(out)

# ---------------------------------------------------------------- notes to HTML

ARGS = r"\((?:[^()]|\((?:[^()]|\((?:[^()]|\([^()]*\))*\))*\))*\)"
IDX = r"\[(?:[^\[\]]|\[(?:[^\[\]]|\[[^\[\]]*\])*\])*\]"
TPL = r"<(?:[^<>()]|<(?:[^<>()]|<[^<>]*>)*>)*>"
RICH = re.compile(rf"""
	(?P<url>https?://[^\s<>"]*[^\s<>".,;:!?)\]])
	|`(?P<tick>[^`]+)`
	|(?P<big>\bO{ARGS})
	|(?P<stmt>\b(?:(?:auto|int|int64_t|cost_t|using|num)\s+(?:{IDX}|\w+)(?:\s*=\s*[^;]+)?;|struct\s+\w+\s*\{{[^}}]*\}};|\w+{TPL}\s\w+(?:{ARGS}|\s=\s[^;]+)?;|[a-z]\w*(?:{IDX}|\.\w+)*\s[+-]?=\s[^;=]{{1,40}};))
	|(?P<path>\b(?:\w+/)*\w+\.(?:hpp|cpp|h)\b)
	|(?P<lam>\[[&=]?\]{ARGS}\s*\{{[^{{}}]*\}})
	|(?P<loop>\bfor\s{ARGS})
	|(?P<code>(?:\bvoid\s+|(?<![\w*])\*)?\b[A-Za-z_]\w*(?:{TPL})?(?:(?:::|\.|->)[a-z_]\w*(?:{TPL})?|{ARGS}|{IDX}|\+\+)*;?)""", re.X)

def is_code(v):
	if re.fullmatch(r"(i\.e|e\.g|C\+\+|(log|log2|log_2|sqrt)\(\w+\)|\w+\((s|es)\));?", v): return False
	return bool(re.search(r"\w_\w|\w(\(|\[|<|::|->|\+\+)|\w\.\w|^__\w", v))

def rich(s, head=True):
	"""text of a note: links, code and O(...) get their own look"""
	parts, i = [], 0
	m = re.match(r"((?:[^:()\[\]]|::|\([^()]*(?:\([^()]*\)[^()]*)*\)|\[[^\[\]]*(?:\[[^\[\]]*\][^\[\]]*)*\])+?)\s*:\s+(?=\S)", s) if head else None
	if m:                                             # "name: what it does"
		t = m.group(1)
		if re.fullmatch(r"[a-z_]\w*", t) or (is_code(t) and "http" not in t and not re.search(r"^[A-Z][a-z]+ | or | -> | \((?<!^for \()|[A-Za-z]{3,} [a-z]{2,} ", t)): parts = [("code", t), ("text", ": ")]; i = m.end()
	for m in RICH.finditer(s, i):
		k, v = m.lastgroup, m.group(m.lastgroup)
		if k == "code" and not is_code(v): continue
		if m.start() > i: parts.append(("text", s[i:m.start()]))
		parts.append((k if k in ("url", "big") else "code", v)); i = m.end()
	if i < len(s): parts.append(("text", s[i:]))
	out = []
	for k, v in parts:                                # "indexed_set" + " " + "s(N);" is one piece of code
		if k == "code" and len(out) > 1 and out[-1] == ("text", " ") and out[-2][0] == "code":
			out.pop(); out[-1] = ("code", out[-1][1] + " " + v)
		else: out.append((k, v))
	h = ""
	for k, v in out:
		if k == "url": h += f'<a href="{esc(v)}" rel="noopener">{esc(brief(v))}</a>'
		elif k == "code": h += f"<code>{esc(v)}</code>"
		elif k == "big": h += f"<span class=big>{esc(v)}</span>"
		else: h += esc(v).replace("-&gt;", "→")
	return h

def brief(url):
	"""a long address without its middle: codeforces.com/contest/…/239673725"""
	t = re.sub(r"^https?://(www\.)?", "", url).rstrip("/"); a = t.split("/")
	while len("/".join(a)) > 42 and len(a) > 3 + ("…" in a): a = a[:2] + ["…"] + a[3 + ("…" in a):]
	t = "/".join(a); return t if len(t) < 50 else t[:40] + "…"

HEAD_WORD = re.compile(r"(usage|note|notes|time|description|example|status|see|tested|details|requires)\s*:", re.I)
LABEL = re.compile(r"([A-Z][A-Za-z][\w ,/'-]{0,38}?)\s*:(?:\s+(.*))?$", re.S)

def note_html(block):
	"""doc-block -> (title, html), see AGENTS.md 3.6 for the format"""
	ls = [re.sub(r"^\s*\*", "", l.rstrip(), count=1) for l in block.split("\n")[1:-1]]
	title = ""
	while ls and not ls[0].strip(): ls.pop(0)
	if ls:
		first = ls[0].strip()
		if re.search(r"!!", first) or re.fullmatch(r"[A-Z][A-Z0-9_ ()&-]*:?", first): title = re.sub(r"[\s!?:]+$", "", ls.pop(0).strip())
	root = {"txt": 1, "kids": []}; stack, gap, last = [root], False, ""
	for l in ls:
		if not l.strip(): gap = True; continue
		ind, s = len(l) - len(l.lstrip(" ")), l.strip()
		if s.startswith("* "):
			while len(stack) > 1 and stack[-1]["bul"] >= ind: stack.pop()
			it = {"bul": ind, "txt": ind + 2, "kids": [["p", s[2:].strip()]]}; kids = stack[-1]["kids"]
			if not kids or kids[-1][0] != "ul": kids.append(["ul", []])
			kids[-1][1].append(it); stack.append(it)
		else:
			while len(stack) > 1 and ind < stack[-1]["txt"]: stack.pop()
			cur = stack[-1]; kids = cur["kids"]
			if ind > cur["txt"]:
				if kids and kids[-1][0] == "code": kids[-1][1] += [""] * gap + [l]
				else: kids.append(["code", [l]])
			elif kids and kids[-1][0] == "p" and not gap and not (s[0].isupper() and (len(last) + len(s.split()[0]) < 90 or HEAD_WORD.match(s))): kids[-1][1] += "\n" + s   # not after a line that was ended on purpose
			else: kids.append(["p", s])
		gap, last = False, l
	return title, render(root, True)

def render(node, top=False):
	h, kids = "", node["kids"]
	for i, (k, v) in enumerate(kids):
		if k == "p":
			short = "\n" not in v and (i + 1 == len(kids) or kids[i + 1][0] == "p"); v = v.replace("\n", " "); m = LABEL.match(v) if top else None
			if m:
				lab = m.group(1); lab = lab.capitalize() if lab.isupper() else lab
				if m.group(2) and short and lab.lower() not in ("description", "usage"): h += f"<p><b>{esc(lab)}:</b> {rich(m.group(2), False)}</p>"
				else: h += f"<h3>{esc(lab)}</h3>" + (f"<p>{rich(m.group(2), False)}</p>" if m.group(2) else "")
			else: h += f"<p>{rich(v, not top)}</p>"
		elif k == "code":
			cut = min(len(x) - len(x.lstrip(" ")) for x in v if x.strip())
			src = "\n".join(x[cut:] for x in v); h += "<pre>" + "\n".join(paint(lex(src), [], set())) + "</pre>"
		else: h += "<ul>" + "".join("<li>" + render(it) + "</li>" for it in v) + "</ul>"
	return h

# ---------------------------------------------------------------- read the repo

class Header: pass

def read():
	paths = sorted(p for p in ROOT.glob("**/*") if p.suffix in (".hpp", ".h") and p.relative_to(ROOT).parts[0] in {*MODULES, p.name} and p.stat().st_size)
	tests = {p.relative_to(ROOT).as_posix(): p.read_text("utf-8") for p in sorted((ROOT / "tests").rglob("*.cpp")) if "bench" not in p.parts}
	incs = {t: re.findall(r'#include "([^"]+)"', s) for t, s in tests.items()}
	hs = []
	for p in paths:
		h = Header(); h.path = p.relative_to(ROOT).as_posix(); h.id = h.path.rsplit(".", 1)[0]; h.name = p.stem
		h.mod = h.path.split("/")[0] if "/" in h.path else "misc"
		h.src = p.read_text("utf-8"); h.toks = lex(h.src); h.syms = outline(h.toks); h.loc = h.src.count("\n") + (not h.src.endswith("\n"))
		h.notes = [(t.line, t.line + t.s.count("\n"), t.s) for i, t in enumerate(h.toks) if t.k == "bc" and t.s.startswith("/**") and "\n" in t.s and (i == 0 or h.toks[i - 1].k == "nl")]
		own = f"tests/{h.id}.cpp"; h.test = own if own in tests else None
		src = next((t for t in [own, *incs] if h.path in incs.get(t, [])), None)
		h.before = incs[src][:incs[src].index(h.path)] if src else []
		h.sum, h.cost, h.words = HEADERS.get(h.id, ("", "", ""))
		if not h.sum:
			m = re.search(r"Description:\s*(.*?)(?:\n \*\s*\n|\n\*\*/)", h.src, re.S)
			h.sum = re.sub(r"\s+", " ", re.sub(r"\n\s*\*", " ", m.group(1))) if m else f"{h.loc} lines of {h.path}"
		h.known = KNOWN.get(h.id); h.url = BASE + h.id + "/"
		hs.append(h)
	by = {h.path: h for h in hs}; order = list(MODULES); listed = list(HEADERS)
	hs.sort(key=lambda h: (order.index(h.mod), listed.index(h.id) if h.id in listed else 999, h.id))
	for h in hs:
		words = {t.s for t in h.toks if t.k == "id"}
		h.deps = [by[d] for d in h.before if d in by]
		pub = lambda d: {s.name for s in d.syms if s.depth == 0} | set(re.findall(r"^using (\w+)", d.src, re.M))
		h.need = [d for d in h.deps if pub(d) & words]; h.with_ = [d for d in h.deps if d not in h.need]
	for h in hs: h.used = [x for x in hs if h in x.need]
	return hs, tests

# ---------------------------------------------------------------- pages

def lum(c):
	v = [int(c[i:i + 2], 16) / 255 for i in (1, 3, 5)]; v = [x / 12.92 if x <= .03928 else ((x + .055) / 1.055) ** 2.4 for x in v]
	return .2126 * v[0] + .7152 * v[1] + .0722 * v[2]
def contrast(a, b): x, y = sorted((lum(a), lum(b)), reverse=True); return (x + .05) / (y + .05)
def shade(c, f): return "#" + "".join(f"{round(int(c[i:i + 2], 16) * f):02x}" for i in (1, 3, 5))

def deep(c):
	"""the same colour, dark enough to be text on white"""
	f = 1.0
	while contrast(shade(c, f), "#ffffff") < 5.6: f -= .01
	return shade(c, f)

ICON = {   # one mark per folder, drawn on a 24 x 24 grid
	"ds": "M4 5h16M4 5v5h7V5M13 5v5h7V5M4 14h3v5H4zM10.5 14h3v5h-3zM17 14h3v5h-3z", "dp": "M3 5l8 14M21 5l-9 14M3 16h18",
	"math": "M18 5H6l7 7-7 7h12", "geo": "M12 4l8 6-3 9H7L4 10z", "flow": "M3 8c4 0 4 8 9 8s5-8 9-8M17 5l4 3-4 3",
	"graph": "M6 7l12 2M6 7l5 11M18 9l-7 9M6 4.5a2.5 2.5 0 100 5 2.5 2.5 0 000-5zM18 6.500a2.500 2.500 0 100 5 2.500 2.500 0 000-5zM11 15.500a2.500 2.500 0 100 5 2.500 2.500 0 000-5z",
	"string": "M5 17V10a3 3 0 016 0v7M5 13h6M15 17V6M15 13a3 3 0 113 4h-3", "fft": "M2 12c2.500-10 5-10 7.500 0s5 10 7.500 0 3-7 5-7",
	"mod": "M12 4a8 8 0 107.500 5.200M20 4v5.500h-5.500", "misc": "M4 7h9M17 7h3M15 4.500v5M4 17h3M11 17h9M9 14.500v5",
}
icon = lambda m, cls="mark": f'<svg class="{cls}" viewBox="0 0 24 24" aria-hidden="true"><path d="{ICON[m]}"/></svg>'

UI = {
	"search": "M10.500 4a6.500 6.500 0 100 13 6.500 6.500 0 000-13zM15.500 15.500L21 21", "sun": "M12 8a4 4 0 100 8 4 4 0 000-8zM12 2v3M12 19v3M2 12h3M19 12h3M5 5l2 2M17 17l2 2M19 5l-2 2M7 17l-2 2",
	"moon": "M20 14.500A8.500 8.500 0 019.500 4 8.500 8.500 0 1020 14.500z", "pause": "M8.500 5v14M15.500 5v14", "play": "M7 4.500l12 7.500-12 7.500z", "again": "M4 12a8 8 0 108-8H6M9 1L6 4l3 3",
	"copy": "M9 9h11v11H9zM5 15H4V4h11v1", "left": "M15 5l-7 7 7 7", "right": "M9 5l7 7-7 7", "out": "M14 4h6v6M20 4l-9 9M18 14v6H4V6h6",
}
ui = lambda n: f'<svg class="ui" viewBox="0 0 24 24" aria-hidden="true"><path d="{UI[n]}"/></svg>'
LOGO = '<svg class="logo" viewBox="0 0 24 24" aria-hidden="true"><path fill="#ff6455" d="M2 3h6v18H2z"/><path fill="#ffd02f" d="M8 6h5v15H8z"/><path fill="#5f98ff" d="M14.300 5.200l5-1.300 4.200 15.900-5 1.300z"/></svg>'

# runs before the first paint: the chosen theme, no second entrance of the books, and which way the covers move
HEAD = """(function(d,b){try{var t=localStorage.getItem("theme");if(t)d.dataset.theme=t;if(location.pathname==b){if(sessionStorage.seen)d.classList.add("seen");sessionStorage.seen=1}}catch(e){}
addEventListener("pagereveal",function(e){var v=e.viewTransition,n=self.navigation&&navigation.activation;if(!v||!n||!n.from)return;var f=new URL(n.from.url).pathname,h=function(r){var l=document.querySelector("head link[rel="+r+"]");return l&&l.pathname==f||l&&new URL(l.href).pathname==f};
var g=0;try{g=sessionStorage.grow;sessionStorage.removeItem("grow")}catch(e){}
if(g);else if(v.types&&h("prev"))v.types.add("next");else if(v.types&&h("next"))v.types.add("prev");var a=location.pathname==b&&document.querySelector('.shelf a[href="'+f+'"]');if(a){d.classList.add("seen");a.style.viewTransitionName="cover";v.finished.then(function(){a.style.viewTransitionName=""})}})})(document.documentElement,"%s")""" % BASE

def page(A, title, desc, body, cls, url, color=None, links=""):
	style = f' style="--c:{color};--deep:{deep(color)}"' if color else ""
	return f'''<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>{esc(title)}</title>
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="description" content="{esc(desc)}">
<link rel="canonical" href="{HOST}{url}">
<meta property="og:type" content="website"><meta property="og:title" content="{esc(title)}"><meta property="og:description" content="{esc(desc)}">
<meta property="og:url" content="{HOST}{url}"><meta property="og:image" content="{HOST}{BASE}assets/{A['og.png']}"><meta name="twitter:card" content="summary_large_image">
{f'<meta name="theme-color" content="{color}">' if color else '<meta name="theme-color" media="(prefers-color-scheme: light)" content="#ffffff"><meta name="theme-color" media="(prefers-color-scheme: dark)" content="#1b1920">'}
<link rel="icon" href="{BASE}assets/{A['icon.svg']}" type="image/svg+xml">
<link rel="preload" href="{BASE}assets/{A['fonts/archivo.woff2']}" as="font" type="font/woff2" crossorigin>
<link rel="stylesheet" href="{BASE}assets/{A['style.css']}">
{links}<script>{HEAD}</script>
<script type="module" src="{BASE}assets/{A['app.js']}"></script>
</head>
<body class="{cls}"{style} data-base="{BASE}" data-figs="{BASE}assets/{A['figures.js']}">
{body}
</body>
</html>
'''

def top(home):
	find = "" if home else f'<button class="find" type="button" data-open-search>{ui("search")}<span>Find a header</span><kbd>/</kbd></button>'
	return f'''<header class="top">
<a class="brand" href="{BASE}">{LOGO}<span>cp_book</span></a>{find}
<nav><a href="{BASE}#shelf">Shelf</a><a href="{BASE}#use">How to use</a><a href="{REPO}">GitHub</a>
<button class="theme" type="button" aria-label="Switch between light and dark">{ui("sun")}{ui("moon")}</button></nav>
</header>'''

FOOT = f'''<footer class="foot"><div class="strip" aria-hidden="true">%s</div>
<div class="foot-in"><p class="foot-name">cp_book</p>
<ul><li><a href="{REPO}">Source on GitHub</a></li><li><a href="{REPO}/issues/new">Report a mistake</a></li><li><a href="{BASE}#shelf">Back to the shelf</a></li></ul>
<p>All code is owned by the author unless otherwise noted. This page is built from the headers on every push.</p></div></footer>'''

def figure(h, label):
	fid = h.id if h.id in FIGS else MODULES[h.mod][3]
	return f'''<figure class="fig" data-fig="{fid}"><canvas role="img" aria-label="Animation: {esc(label)}"></canvas>
<figcaption><span class="say"></span><span class="ctl"><button type="button" class="pp" aria-label="Pause the animation">{ui("pause")}{ui("play")}</button><button type="button" class="again" aria-label="Run it again with a new input">{ui("again")}</button></span></figcaption></figure>'''

# how wide a name is, in em: the letters of Archivo as they are on a spine
EM = dict(zip("abcdefghijklmnopqrstuvwxyz_0123456789", (475, 481, 457, 481, 470, 278, 464, 476, 226, 225, 466, 226, 712, 477, 481, 481, 481, 304, 431, 283, 477, 426, 651, 459, 425, 415, 407, 480, 440, 477, 479, 471, 482, 479, 450, 473, 479)))
def em(s): return sum(EM.get(c, 520) + 12 for c in s) / 1000
def words(h): return re.findall(r"[^_]{1,2}_[^_]+_?|[^_]+_?", h.name)   # one line each on a cover, z_ stays with function
def longest(h): return f"{1.07 * max(map(em, words(h))):.2f}"

# a spine is as thick as the code is long, and tall enough for its name
TALL, FREE = 204, 32 + 8 + 17 + 9
def width(h): return round(min(82, max(28, 14 + 1.95 * h.loc ** .5)))
def tall(h): return min(1, max(.79 + int(hashlib.md5(h.id.encode()).hexdigest()[:4], 16) % 20 / 100, (em(h.name) * 14 + FREE) / TALL))

def spine(h, i=0, tab=False, cls=""):
	w = width(h); fs = min(34, w * .6, (tall(h) * TALL - FREE) / em(h.name))
	return f'''<li class="book m-{h.mod}{cls}" style="--c:{MODULES[h.mod][0]};--w:{w}px;--h:{tall(h):.3f};--fs:{int(fs * 10) / 10}px;--i:{i}" data-id="{h.id}" data-loc="{h.loc}" data-em="{longest(h)}">{f'<span class="tab">{h.mod}</span>' if tab else ""}<a href="{h.url}"><span class="t">{esc(h.name)}</span>{icon(h.mod)}</a></li>'''

def cost(s): return re.sub(r"\^(\w+|\([^)]*\))", lambda m: "<sup>" + m.group(1).strip("()") + "</sup>", esc(s)).replace("log_64", "log<sub>64</sub>").replace("sqrt(N)", "√N").replace("sqrt(Q)", "√Q")

SAMPLE = '''#include <bits/stdc++.h>
#include "ds/disjoint_set.hpp"

int main() {
	int N, M;
	std::cin >> N >> M;
	disjoint_set_size d(N);
	for (int i = 0; i < M; i++) {
		int a, b;
		std::cin >> a >> b;
		d.merge(a, b);
	}
	std::cout << d.size() << '\\n'; // number of sets
}'''

def hero(hs, title, text):
	"""the title, the search field and the whole shelf"""
	n = len(hs)
	lean = lambda i: i and width(hs[i]) <= 46 and tall(hs[i - 1]) >= tall(hs[i]) and hs[i - 1].mod == hs[i].mod and (i + 1 == n or hs[i + 1].mod != hs[i].mod)
	shelf = "".join(spine(h, i, i == 0 or hs[i - 1].mod != h.mod, " lean" if lean(i) else "") for i, h in enumerate(hs))
	return f'''<section class="hero">
<div class="hero-in"><h1>{title}</h1>
<div><p>{text}</p>
<form class="seek" role="search" action="{BASE}"><label class="vh" for="q">Find a header</label>{ui("search")}<input id="q" name="q" type="search" autocomplete="off" spellcheck="false" placeholder="fenwick, dsu, ntt, kmp"><kbd>/</kbd></form></div></div>
<div class="unit" id="shelf"><div class="bar"><p class="hits" role="status"></p><div class="sort" role="group" aria-label="Arrange the books"><span>Arrange by</span><button type="button" data-sort="mod" aria-pressed="true">folder</button><button type="button" data-sort="loc" aria-pressed="false">length</button><button type="button" data-sort="name" aria-pressed="false">name</button></div></div>
<ul class="shelf">{shelf}</ul></div>
</section>'''

def home(A, hs, foot):
	n = len(hs); bands = ""
	for m, (c, name, what, lead) in MODULES.items():
		rows = "".join(f'<li><a href="{h.url}" data-fig="{h.id if h.id in FIGS else lead}"><b>{esc(h.name)}</b><span>{esc(h.sum)}</span><i>{cost(h.cost)}</i></a></li>' for h in hs if h.mod == m)
		k = sum(h.mod == m for h in hs); one = next(h for h in hs if h.id == lead)
		bands += f'''<section class="band" id="{m}" style="--c:{c}"><div class="band-in"><div class="band-fig"><h2>{esc(name)}</h2><p>{esc(what)}</p>{figure(one, one.sum)}</div>
<ul class="rows" aria-label="{esc(name)}, {k} header{'s' * (k > 1)}">{rows}</ul></div></section>'''
	body = f'''<a class="skip" href="#shelf">Skip to the shelf</a>{top(True)}
<main>
{hero(hs, f"{n} C++ headers for competitive programming", "Every book is one header. Pull it out to watch the algorithm run, open it to read the note and copy the code.")}
{bands}
<section class="use" id="use"><div class="use-in"><h2>How to use a header</h2>
<div class="ways">
<div><h3>Copy it</h3><p>Open a book and press Copy. Headers don't include what they need, so the second button also copies those, in the right order. You can leave the comments out.</p></div>
<div><h3>Or clone the repo</h3><p>Put the folder on the include path. Everything needs C++20 and GCC 11 or newer.</p><pre class="cmd">git clone {REPO}
g++ -std=c++20 -O2 -I cp_book main.cpp</pre></div>
<div><h3>Or fetch one file</h3><p>Every header has a fixed address on this site.</p><pre class="cmd">curl -O {HOST}{BASE}ds/seg_tree.hpp</pre></div>
</div>
<div class="sample"><p>A complete program: read edges, count the connected components.</p><div class="code">{code_html(paint(lex(SAMPLE), [], {"disjoint_set_size"}), (), "S")}</div></div>
</div></section>
</main>{foot}'''
	return page(A, "cp_book: C++ headers for competitive programming", f"{n} single-file C++ headers for competitive programming. Watch each algorithm run, read the note, copy the code.", body, "home", BASE)

def book(A, h, hs, foot, types):
	c = MODULES[h.mod][0]; i = hs.index(h); prev, nxt = hs[i - 1], hs[(i + 1) % len(hs)]
	crumbs = "/".join(h.path.split("/")[:-1]) or "root"
	link = lambda d: f'<a class="chip" style="--c:{MODULES[d.mod][0]}" href="{d.url}">{esc(d.name)}</a>'
	facts = f"<div><dt>Length</dt><dd>{h.loc} lines</dd></div>" + (f"<div><dt>Time</dt><dd>{cost(h.cost)}</dd></div>" if h.cost else "")
	if h.need: facts += f"<div><dt>Needs</dt><dd>{' '.join(map(link, h.need))}</dd></div>"
	if h.with_: facts += f"<div><dt>Goes with</dt><dd>{' '.join(map(link, h.with_))}</dd></div>"
	notes, tops = "", [x for x in h.notes]
	for a, b, s in tops:
		title, inner = note_html(s)
		if len(tops) > 1:
			nx = next((y for y in h.syms if y.line > b), None)
			notes += f'<h2><a href="#L{nx.line if nx else a}">{esc(nx.name if nx else title)}</a></h2>'
		notes += inner
	seen, outl = set(), ""
	for s in h.syms:
		par = next((x.name for x in h.syms if x.kind == "struct" and x.line < s.line and x.end >= s.end), "")
		if s.depth > 1 or (par, s.name) in seen or s.name in (par, "~" + par) or (s.name.startswith("operator") and s.depth) or s.name.startswith("__"): continue
		seen.add((par, s.name)); outl += f'<li class="d{s.depth} {s.kind}"><a href="#L{s.line}">{esc(s.name)}</a></li>'
	scopes = [[s.line, s.end, s.name] for s in h.syms if s.end > s.line + 2]
	lines = paint(h.toks, h.syms, types); ndep = len(h.deps)
	also = f'<button type="button" class="btn" data-copy="all">{ui("copy")}<span>Copy with {esc(h.deps[0].name) if ndep == 1 else f"{ndep} other headers"}</span></button>' if ndep else ""
	near = [x for x in hs if x.mod == h.mod]; mini = "".join(spine(x, i, False, " here" if x is h else "") for i, x in enumerate(near))
	body = f'''<a class="skip" href="#code">Skip to the code</a>
<div class="cover">{top(False)}
<div class="cover-in"><div class="cover-text">
<p class="path"><a href="{BASE}#{h.mod}">{icon(h.mod)}{esc(crumbs)}</a></p>
<h1 class="name" style="--n:{longest(h)};--k:{len(words(h))}">{"".join(f"<span>{esc(w)}</span>" for w in words(h))}</h1>
<p class="sum">{esc(h.sum)}</p><dl class="facts">{facts}</dl>
<div class="acts"><button type="button" class="btn main" data-copy="one">{ui("copy")}<span>Copy the code</span></button>{also}
<label class="tick"><input type="checkbox" id="bare"><span>without comments</span></label></div></div>
{figure(h, h.sum)}</div></div>
<main class="read" data-path="{h.path}" data-deps="{esc(json.dumps([d.path for d in h.deps]))}" data-scopes="{esc(json.dumps(scopes, separators=(",", ":")))}">
<aside class="side"><div class="note">{f'<p class="known"><b>Known issue.</b> {esc(h.known)}</p>' if h.known else ""}{notes or "<p>This header has no note yet.</p>"}</div>
{f'<nav class="outline" aria-label="In this file"><h2>In this file</h2><ul>{outl}</ul></nav>' if outl else ""}
{f'<div class="usedby"><h2>Used by</h2><p>{" ".join(map(link, h.used))}</p></div>' if h.used else ""}</aside>
<section class="src" id="code"><div class="tools"><div class="tabs" role="tablist"><button type="button" role="tab" id="t-code" aria-selected="true" aria-controls="p-code">{esc(h.path)}</button>{f'<button type="button" role="tab" id="t-test" aria-selected="false" aria-controls="p-test" data-src="{h.url}test.html">Test</button>' if h.test else ""}</div>
<span class="scope" aria-hidden="true"></span><a class="raw" href="{REPO}/blob/master/{h.path}">{ui("out")}<span>GitHub</span></a><button type="button" class="mini" data-copy="one" aria-label="Copy the code">{ui("copy")}</button></div>
<div class="code" id="p-code" role="tabpanel" aria-labelledby="t-code" tabindex="0">{code_html(lines, [(a, b) for a, b, _ in tops if b - a > 3])}</div>
{f'<div class="code" id="p-test" role="tabpanel" aria-labelledby="t-test" tabindex="0" hidden><p class="wait">Loading the test</p></div>' if h.test else ""}</section>
</main>
<section class="next" aria-label="More from this folder"><div class="next-in"><a class="turn prev" rel="prev" href="{prev.url}">{ui("left")}<span>{esc(prev.name).replace("_", "_<wbr>")}</span></a><h2>{esc(MODULES[h.mod][1])}</h2><a class="turn nxt" rel="next" href="{nxt.url}"><span>{esc(nxt.name).replace("_", "_<wbr>")}</span>{ui("right")}</a></div><ul class="shelf short">{mini}</ul></section>{foot}'''
	return page(A, f"{h.name}, cp_book", h.sum, body, "book-page", h.url, c, f'<link rel="prev" href="{prev.url}"><link rel="next" href="{nxt.url}">\n')

def main():
	global FIGS
	FIGS = set(re.findall(r'^F\["([^"]+)"\]', "\n".join(f.read_text("utf-8") for f in (SITE / "assets/figures").glob("*.js")), re.M))
	for m, (c, *_) in MODULES.items(): assert contrast(c, INK) > 5.5, f"text on the cover of {m} is hard to read"
	hs, tests = read(); shutil.rmtree(OUT, ignore_errors=True); (OUT / "assets/fonts").mkdir(parents=True)
	A, src = {}, SITE / "assets"
	def put(name, data):
		stem, ext = name.rsplit(".", 1); A[name] = f"{stem}.{hashlib.sha256(data).hexdigest()[:8]}.{ext}"; (OUT / "assets" / A[name]).write_bytes(data)
	for f in sorted((src / "fonts").iterdir()): put("fonts/" + f.name, f.read_bytes()) if f.suffix == ".woff2" else shutil.copy(f, OUT / "assets/fonts" / f.name)
	put("figures.js", b"\n".join(f.read_bytes() for f in sorted((src / "figures").glob("*.js"))))
	for f in ("icon.svg", "og.png", "app.js"): put(f, (src / f).read_bytes())
	put("style.css", re.sub(r"url\((fonts/[^)]+)\)", lambda m: f"url({A[m.group(1)]})", (src / "style.css").read_text("utf-8")).encode())
	foot = FOOT % "".join(f'<i style="background:{MODULES[h.mod][0]};flex:{width(h)}"></i>' for h in hs)
	types = {s.name for h in hs for s in h.syms if s.kind == "struct"}
	def write(rel, s): p = OUT / rel; p.parent.mkdir(parents=True, exist_ok=True); p.write_text(s, "utf-8")
	write("index.html", home(A, hs, foot))
	for h in hs:
		write(f"{h.id}/index.html", book(A, h, hs, foot, types)); write(h.path, h.src)
		if h.test: t = lex(tests[h.test]); write(f"{h.id}/test.html", code_html(paint(t, [], types), (), "T"))
	lost = f'''<a class="skip" href="#shelf">Skip to the shelf</a>{top(True)}<main>{hero(hs, "That book is not on the shelf", "The header may have been renamed or moved. Search for it, or look through the books that are here.")}</main>{foot}'''
	write("404.html", page(A, "Not found, cp_book", "This page does not exist.", lost, "home", BASE + "404.html", None, '<meta name="robots" content="noindex">\n'))
	index = [[h.id, h.name, h.mod, h.sum, h.words, " ".join(dict.fromkeys(s.name for s in h.syms if s.depth < 2 and not s.name.startswith(("operator", "__", "~")))), MODULES[h.mod][0], h.loc] for h in hs]
	write("search.json", json.dumps(index, ensure_ascii=False, separators=(",", ":"))); write(".nojekyll", "")
	print(f"{len(hs)} headers -> {OUT}, {sum(f.stat().st_size for f in OUT.rglob('*') if f.is_file()) / 1e6:.1f} MB")
	for h in hs:
		if h.id not in HEADERS: print(f"  {h.id} is not in site/meta.py, its summary comes from the note")

if __name__ == "__main__":
	main()
	if "--serve" in sys.argv:
		import functools, http.server
		class Web(http.server.SimpleHTTPRequestHandler):
			def translate_path(self, path): return super().translate_path(path[len(BASE) - 1:] if path.startswith(BASE) else "/404.html")
			def send_error(self, code, *a):
				if code != 404: return super().send_error(code, *a)
				page = (OUT / "404.html").read_bytes(); self.send_response(404); self.send_header("Content-Type", "text/html"); self.send_header("Content-Length", str(len(page))); self.end_headers(); self.wfile.write(page)
			def log_message(self, *a): pass
		print("http://localhost:8000" + BASE); http.server.ThreadingHTTPServer(("127.0.0.1", 8000), functools.partial(Web, directory=str(OUT))).serve_forever()
