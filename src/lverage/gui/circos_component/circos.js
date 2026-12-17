const D = window.LV_DATA;

// ---------------------------------------------------------------- constants
const MAXSP = 6;                                                   // at most this many species drawn at once
const ORGSLOT = Object.fromEntries(D.orgs.map((o, i) => [o, Math.min(i, 7)]));   // colour follows the organism, not the selection
const COL = Object.fromEntries(D.orgs.map(o => [o, `var(--o${ORGSLOT[o]})`]));  // theme-aware colour-blind-safe slots
const spName = o => (D.species && D.species[o]) || o;                             // e.g. "Homo sapiens" (from the species column)
const spShort = o => { const p = spName(o).split(" "); return p.length > 1 ? p[0][0] + ". " + p.slice(1).join(" ") : p[0]; };
const spI = o => `<i>${spName(o)}</i>`;
const esc = t => String(t).replace(/[&<>"]/g, c => ({"&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;"}[c]));
const SHORT = {
  "Paired box factors": "Paired box", "Fork head/winged helix factors": "Forkhead / winged helix",
  "High-mobility group (HMG) domain factors": "HMG domain", "Homeo domain factors": "Homeodomain",
  "Basic leucine zipper factors (bZIP)": "bZIP", "Basic helix-loop-helix factors (bHLH)": "bHLH",
  "Tryptophan cluster factors": "Tryptophan cluster"
};
const METRICS = {
  ident: {name: "DBD identity", long: `DBD identity: query vs ortholog (the ≥${D.threshold}% filter)`},
  jaspar: {name: "JASPAR DBD identity ratio", long: "JASPAR Tool DBD identity ratio: ortholog DBD vs the DBD of the TF behind the JASPAR motif (ratio shown as %)"},
  blast: {name: "BLAST identity", long: "BLAST identity: whole-protein alignment"}
};
const DOM = {};                                                    // opacity domain per metric: [floor(min,10), 100]
Object.keys(METRICS).forEach(m => { const v = D.links.map(l => l[m]).filter(x => x != null); DOM[m] = v.length ? Math.min(90, Math.floor(Math.min(...v) / 10) * 10) : 0; });
const R = 300, RW = 16, RIB = R - 3, RBR = R + 128;
const SPAN = 158, MIN_LEAF = 2.1, MIN_GROUP = 6, GAP_G = 3.0, GAP_I = 0.4;
const DUR = 650, RAD = Math.PI / 180, NS = "http://www.w3.org/2000/svg";

// ---------------------------------------------------------------- model
const qNodes = D.queries.map(q => ({id: "q:" + q.id, side: "L", leaf: true, label: q.short, full: q.label,
  org: q.org, family: q.family, qid: q.id, gid: "L:" + q.org, links: [], runs: q.runs, failed: q.failed, reason: q.reason}));
const mNodes = D.motifs.map(m => ({id: "m:" + m.name, side: "R", leaf: true, label: m.name, full: m.name,
  cls: m.cls, gid: "R:" + m.cls, links: [], ids: m.ids}));
const qById = Object.fromEntries(qNodes.map(n => [n.qid, n]));
const mById = Object.fromEntries(mNodes.map(n => [n.label, n]));
const LINKS = D.links.map(l => Object.assign({}, l, {qn: qById[l.q], mn: mById[l.m]}));
LINKS.forEach(l => { l.qn.links.push(l); l.mn.links.push(l); });
const GL = D.orgs.map(o => ({id: "L:" + o, side: "L", leaf: false, label: spName(o), full: spName(o), org: o, kids: qNodes.filter(n => n.org === o)}));
const GR = D.classOrder.map(c => ({id: "R:" + c, side: "R", leaf: false, label: SHORT[c] || c, full: c, cls: c, kids: mNodes.filter(n => n.cls === c)}));
[...GL, ...GR].forEach(g => { g.links = g.kids.flatMap(k => k.links); });
const NODE = new Map([...qNodes, ...mNodes, ...GL, ...GR].map(n => [n.id, n]));
const GROUP_OF = new Map([...GL, ...GR].map(g => [g.id, g]));

// ---- what is visible: species picked (max 6), failed queries only when asked for
let visOrgs = new Set(D.orgs.slice(0, MAXSP)), showFailed = false;
const orgVis = o => visOrgs.has(o);
function recomputeVis() { [...qNodes, ...mNodes, ...GL, ...GR].forEach(n => { n.vl = n.links.filter(l => orgVis(l.qn.org)); }); }
const leafShown = n => n.side === "L" ? orgVis(n.org) && (n.vl.length > 0 || showFailed) : n.vl.length > 0;
const visKids = g => g.kids.filter(leafShown);
recomputeVis();

let expL = new Set(), expR = new Set();          // expanded group ids
let pins = [];                                   // locked highlights: node ids and ribbon keys ("a|b")
let hover = null, hoverRib = null;
let metric = "ident", labelAll = true, mode = "expand", colorBy = "gradient";
// per-organism sequential ramp: a pale tint of the organism colour (low identity) -> full colour -> deep shade (high identity)
const hex2rgb = h => [1, 3, 5].map(i => parseInt(h.slice(i, i + 2), 16));
const mixRgb = (a, b, f) => a.map((v, i) => Math.round(v + (b[i] - v) * f));
const cssVar = v => getComputedStyle(document.documentElement).getPropertyValue(v).trim();
const rampCache = {};
function orgStops(org) {
  const theme = document.documentElement.dataset.theme === "dark" ? "dark" : "light", key = org + theme;
  if (!rampCache[key]) {
    const c = hex2rgb(cssVar("--o" + ORGSLOT[org])), bg = hex2rgb(cssVar("--bg"));
    rampCache[key] = theme === "dark" ? [mixRgb(c, bg, 0.72), c, mixRgb(c, [255, 255, 255], 0.4)]      // dark mode: dim -> bright
                                      : [mixRgb(c, [255, 255, 255], 0.75), c, mixRgb(c, [0, 0, 0], 0.4)];  // light mode: pale -> deep
  }
  return rampCache[key];
}
function rampColor(org, t) {
  const st = orgStops(org), x = Math.max(0, Math.min(1, t)) * 2, i = Math.min(1, Math.floor(x)), f = x - i;
  return `rgb(${mixRgb(st[i], st[i + 1], f).join(",")})`;
}

const mean = (links, m) => { const v = links.map(l => l[m]).filter(x => x != null); return v.length ? v.reduce((s, x) => s + x, 0) / v.length : null; };
const num = v => v == null ? -1 : v;                               // missing values sort last
const f1 = v => v == null ? "–" : v.toFixed(1), f2 = v => v.toFixed(2);
const clamp01 = v => Math.max(0, Math.min(1, v));
const metricOp = v => 0.18 + 0.57 * clamp01((v - DOM[metric]) / (100 - DOM[metric]));

// ---------------------------------------------------------------- layout
const P = (a, r) => [r * Math.sin(a), -r * Math.cos(a)];

function layoutSide(side) {
  const groups = side === "L" ? GL : GR, exp = side === "L" ? expL : expR;
  const items = [];
  groups.forEach((g, gi) => {
    const ks = visKids(g); if (!ks.length) return;
    if (exp.has(g.id)) ks.forEach(k => items.push({n: k, gi, c: k.vl.length, minW: MIN_LEAF}));
    else items.push({n: g, gi, c: g.vl.length, minW: MIN_GROUP});
  });
  let gaps = 0;
  items.forEach((it, i) => { if (i < items.length - 1) gaps += items[i + 1].gi === it.gi ? GAP_I : GAP_G; });
  const avail = SPAN - gaps;
  let lo = 0, hi = 6;
  for (let k = 0; k < 60; k++) {
    const d = (lo + hi) / 2, tot = items.reduce((s, it) => s + Math.max(it.c * d, it.minW), 0);
    if (tot < avail) lo = d; else hi = d;
  }
  const deg = lo;
  let s = 0;
  items.forEach((it, i) => {
    const w = Math.max(it.c * deg, it.minW);
    it.s0 = s; it.s1 = s + w; it.off = s + (w - it.c * deg) / 2; it.idx = i;
    if (side === "R") { it.a0 = (10 + it.s0) * RAD; it.a1 = (10 + it.s1) * RAD; it.slot0 = (10 + it.off) * RAD; }
    else { it.a0 = (350 - it.s1) * RAD; it.a1 = (350 - it.s0) * RAD; it.slot0 = (350 - it.off) * RAD; }
    s += w + (i < items.length - 1 ? (items[i + 1].gi === it.gi ? GAP_I : GAP_G) : 0);
  });
  return {items, deg: deg * RAD};
}

function layout() {
  const L = layoutSide("L"), Rr = layoutSide("R");
  const visL = new Map(L.items.map(it => [it.n.id, it])), visR = new Map(Rr.items.map(it => [it.n.id, it]));
  const idOfL = n => visL.has(n.id) ? n.id : n.gid, idOfR = n => visR.has(n.id) ? n.id : n.gid;
  const conn = new Map();
  LINKS.forEach(l => {
    if (!orgVis(l.qn.org)) return;
    const a = idOfL(l.qn), b = idOfR(l.mn), key = a + "|" + b;
    let c = conn.get(key); if (!c) { c = {key, lid: a, rid: b, links: []}; conn.set(key, c); }
    c.links.push(l);
  });
  const conns = [...conn.values()], byL = new Map(), byR = new Map();
  conns.forEach(c => { (byL.get(c.lid) || byL.set(c.lid, []).get(c.lid)).push(c);
                       (byR.get(c.rid) || byR.set(c.rid, []).get(c.rid)).push(c); });
  byL.forEach((arr, id) => {
    const it = visL.get(id); arr.sort((x, y) => visR.get(x.rid).idx - visR.get(y.rid).idx);
    let cur = it.slot0; arr.forEach(c => { const w = c.links.length * L.deg; c.l0 = cur - w; c.l1 = cur; cur -= w; });
  });
  byR.forEach((arr, id) => {
    const it = visR.get(id); arr.sort((x, y) => visL.get(x.lid).idx - visL.get(y.lid).idx);
    let cur = it.slot0; arr.forEach(c => { const w = c.links.length * Rr.deg; c.r0 = cur; c.r1 = cur + w; cur += w; });
  });
  const nodes = new Map(), ribs = new Map(), brackets = new Map();
  [...L.items, ...Rr.items].forEach(it => nodes.set(it.n.id, {id: it.n.id, a0: it.a0, a1: it.a1}));
  conns.forEach(c => ribs.set(c.key, {key: c.key, lid: c.lid, rid: c.rid, l0: c.l0, l1: c.l1, r0: c.r0, r1: c.r1, n: c.links.length, links: c.links}));
  [...GL, ...GR].forEach(g => {
    if ((g.side === "L" ? expL : expR).has(g.id) && visKids(g).length) {
      const ks = visKids(g).map(k => nodes.get(k.id));
      brackets.set(g.id, {id: g.id, a0: Math.min(...ks.map(k => k.a0)) - 0.004, a1: Math.max(...ks.map(k => k.a1)) + 0.004});
    }
  });
  return {nodes, ribs, brackets};
}
function geomOf(state, id) {
  const g = state.nodes.get(id); if (g) return g;
  const n = NODE.get(id);
  if (n.leaf) return state.nodes.get(n.gid) || null;
  const ks = n.kids.map(k => state.nodes.get(k.id)).filter(Boolean);
  return ks.length ? {a0: Math.min(...ks.map(k => k.a0)), a1: Math.max(...ks.map(k => k.a1))} : null;
}

// ---------------------------------------------------------------- drawing
const svg = document.getElementById("svg");
function el(tag, attrs = {}, parent) { const e = document.createElementNS(NS, tag); for (const k in attrs) e.setAttribute(k, attrs[k]); if (parent) parent.append(e); return e; }
const gRib = el("g"), gArc = el("g"), gVal = el("g"), gLab = el("g"), gBr = el("g");
const gView = el("g"); svg.append(gView); gView.append(gRib, gBr, gArc, gVal, gLab);
const pool = {rib: new Map(), arc: new Map(), lab: new Map(), brk: new Map(), brl: new Map(), val: new Map()};
function getEl(kind, key, make) { let e = pool[kind].get(key); if (!e) { e = make(); pool[kind].set(key, e); } return e; }

function arcPath(a0, a1, r0, r1) {
  const large = (a1 - a0) > Math.PI ? 1 : 0, p0 = P(a0, r1), p1 = P(a1, r1), p2 = P(a1, r0), p3 = P(a0, r0);
  return `M${f2(p0[0])},${f2(p0[1])}A${r1},${r1} 0 ${large} 1 ${f2(p1[0])},${f2(p1[1])}L${f2(p2[0])},${f2(p2[1])}A${r0},${r0} 0 ${large} 0 ${f2(p3[0])},${f2(p3[1])}Z`;
}
function ribPath(l0, l1, r0, r1) {
  const a = P(l0, RIB), b = P(l1, RIB), c = P(r0, RIB), d = P(r1, RIB), lg = (l1 - l0) > Math.PI ? 1 : 0, rg = (r1 - r0) > Math.PI ? 1 : 0;
  return `M${f2(a[0])},${f2(a[1])}A${RIB},${RIB} 0 ${lg} 1 ${f2(b[0])},${f2(b[1])}Q0,0 ${f2(c[0])},${f2(c[1])}A${RIB},${RIB} 0 ${rg} 1 ${f2(d[0])},${f2(d[1])}Q0,0 ${f2(a[0])},${f2(a[1])}Z`;
}
const lerp = (a, b, t) => a + (b - a) * t;
const ease = t => t < .5 ? 4 * t * t * t : 1 - Math.pow(-2 * t + 2, 3) / 2;

let shown = layout(), target = shown, anim = null;
let cur = {nodes: new Map(), ribs: new Map(), brackets: new Map()};

// what is highlighted right now: locked pins win; hover only previews when nothing is locked
function activeSets() {
  const nodes = new Set(), ribs = new Set();
  if (pins.length) pins.forEach(p => (p.includes("|") ? ribs : nodes).add(p));
  else { if (hover) nodes.add(hover); if (hoverRib) ribs.add(hoverRib); }
  return {nodes, ribs, any: nodes.size + ribs.size > 0};
}

function frame(from, to, t) {
  const used = {rib: new Set(), arc: new Set(), lab: new Set(), brk: new Set(), brl: new Set(), val: new Set()};
  const A = activeSets(), conSet = new Set();
  const live = r => !A.any || A.ribs.has(r.key) || A.nodes.has(r.lid) || A.nodes.has(r.rid);
  if (A.any) to.ribs.forEach(r => { if (live(r)) { conSet.add(r.lid); conSet.add(r.rid); } });

  // ---- ribbons (+ value labels)
  const labels = [];
  const rkeys = new Set([...from.ribs.keys(), ...to.ribs.keys()]);
  rkeys.forEach(key => {
    const a = from.ribs.get(key), b = to.ribs.get(key);
    let g, op;
    if (a && b) { g = {l0: lerp(a.l0, b.l0, t), l1: lerp(a.l1, b.l1, t), r0: lerp(a.r0, b.r0, t), r1: lerp(a.r1, b.r1, t)}; op = 1; }
    else if (b) { g = b; op = t; } else { g = a; op = 1 - t; }
    const meta = b || a, isLive = live(meta), val = mean(meta.links, metric);
    const e = getEl("rib", key, () => { const p = el("path", {class: "ribbon"}, gRib);
      p.addEventListener("mouseenter", ev => ribEnter(key, ev)); p.addEventListener("mousemove", moveTip);
      p.addEventListener("mouseleave", ribLeave); p.addEventListener("click", ev => { ev.stopPropagation(); togglePin(key); }); return p; });
    e.setAttribute("d", ribPath(g.l0, g.l1, g.r0, g.r1));
    const tv = val == null ? 0 : clamp01((val - DOM[metric]) / (100 - DOM[metric]));
    const org = NODE.get(meta.lid).org;
    let base;
    if (colorBy === "gradient") { e.setAttribute("fill", rampColor(org, tv)); base = 0.8; }     // organism hue, shade = % identity
    else { e.setAttribute("fill", COL[org]); base = 0.5; }                                          // flat organism colour
    e.setAttribute("fill-opacity", (op * (isLive ? (A.any ? Math.min(0.95, base + 0.2) : base) : 0.05)).toFixed(3));
    e.setAttribute("stroke", pins.includes(key) ? "var(--ink)" : "none"); e.setAttribute("stroke-width", 1.2);
    used.rib.add(key);

    const thick = (g.r1 - g.r0) * RIB >= 9;                       // wide enough to hold a number
    if ((A.any && isLive) || (labelAll && thick)) {
      labels.push({key, ang: (g.r0 + g.r1) / 2, text: val == null ? "–" : meta.n === 1 ? f1(val) + "%" : "⌀ " + Math.round(val) + "%",
                   op: op * (isLive || !A.any ? 1 : 0)});
    }
  });
  // spread value labels apart (right side, top -> bottom) so neighbours stay readable
  labels.sort((a, b) => a.ang - b.ang);
  const gap = 10.5 / (RIB - 7), maxA = 172 * RAD;
  for (let i = 1; i < labels.length; i++) if (labels[i].ang < labels[i - 1].ang + gap) labels[i].ang = labels[i - 1].ang + gap;
  if (labels.length && labels[labels.length - 1].ang > maxA) {
    labels[labels.length - 1].ang = maxA;
    for (let i = labels.length - 2; i >= 0; i--) if (labels[i].ang > labels[i + 1].ang - gap) labels[i].ang = labels[i + 1].ang - gap;
  }
  labels.forEach(lb => {
    const q = P(lb.ang, RIB - 7);
    const v = getEl("val", lb.key, () => el("text", {class: "val", "text-anchor": "end", "dominant-baseline": "central"}, gVal));
    v.setAttribute("x", f2(q[0])); v.setAttribute("y", f2(q[1])); v.textContent = lb.text;
    v.setAttribute("opacity", lb.op.toFixed(3)); used.val.add(lb.key);
  });

  // ---- node arcs + labels
  const nkeys = new Set([...from.nodes.keys(), ...to.nodes.keys()]);
  nkeys.forEach(id => {
    const n = NODE.get(id), fa = from.nodes.get(id), tb = to.nodes.get(id);
    let a0, a1, op;
    if (fa && tb) { a0 = lerp(fa.a0, tb.a0, t); a1 = lerp(fa.a1, tb.a1, t); op = 1; }
    else if (tb) { const f = geomOf(from, id) || tb; a0 = lerp(f.a0, tb.a0, t); a1 = lerp(f.a1, tb.a1, t); op = t; }
    else { const f = geomOf(to, id) || fa; a0 = lerp(fa.a0, f.a0, t); a1 = lerp(fa.a1, f.a1, t); op = 1 - t; }
    const empty = n.leaf && n.side === "L" && n.vl.length === 0;
    const isAct = A.nodes.has(id), dim = A.any && !conSet.has(id) && !isAct ? 0.35 : 1;
    const e = getEl("arc", id, () => { const p = el("path", {class: "node"}, gArc);
      p.addEventListener("mouseenter", ev => nodeEnter(id, ev)); p.addEventListener("mousemove", moveTip);
      p.addEventListener("mouseleave", nodeLeave);
      p.addEventListener("click", ev => { ev.stopPropagation(); nodeClick(id, ev); });
      p.addEventListener("dblclick", ev => { ev.stopPropagation(); if (!NODE.get(id).leaf) expand(id); }); return p; });
    e.setAttribute("d", arcPath(a0, a1, R, R + RW));
    const col = n.side === "L" ? COL[n.org] : "var(--grp)";
    e.setAttribute("fill", empty ? "var(--bg)" : (n.leaf && n.side === "R" ? "var(--leafR)" : col));
    e.setAttribute("stroke", empty ? col : (isAct ? "var(--ink)" : "var(--bg)"));
    e.setAttribute("stroke-width", empty ? 1.5 : (isAct ? 2.2 : 0.7));
    e.setAttribute("opacity", (op * dim).toFixed(3)); used.arc.add(id);

    const mid = (a0 + a1) / 2, deg = mid / RAD, right = n.side === "R", q = P(mid, R + RW + 6), isGroup = !n.leaf;
    const tl = getEl("lab", id, () => { const x = el("text", {class: "lab"}, gLab);   // labels act like their arc, so clicking a name expands / locks it
      x.addEventListener("mouseenter", ev => nodeEnter(id, ev)); x.addEventListener("mousemove", moveTip); x.addEventListener("mouseleave", nodeLeave);
      x.addEventListener("click", ev => { ev.stopPropagation(); nodeClick(id, ev); });
      x.addEventListener("dblclick", ev => { ev.stopPropagation(); if (!NODE.get(id).leaf) expand(id); }); return x; });
    tl.setAttribute("class", isGroup ? "lab glab" + (n.side === "L" ? " sp" : "") : "lab");
    tl.setAttribute("transform", `translate(${f2(q[0])},${f2(q[1])}) rotate(${f2(right ? deg - 90 : deg + 90)})`);
    tl.setAttribute("text-anchor", right ? "start" : "end"); tl.setAttribute("dominant-baseline", "central");
    tl.textContent = (isGroup ? "▸ " : "") + n.label + (empty ? "  · failed" : "");
    const labShow = ((a1 - a0) / RAD) < 1.2 && n.leaf ? 0 : 1;
    tl.setAttribute("opacity", (op * dim * labShow).toFixed(3));
    tl.style.pointerEvents = labShow && op > 0.5 ? "all" : "none";
    used.lab.add(id);
  });

  // ---- brackets (expanded groups)
  const bkeys = new Set([...from.brackets.keys(), ...to.brackets.keys()]);
  bkeys.forEach(id => {
    const a = from.brackets.get(id), b = to.brackets.get(id), g = GROUP_OF.get(id), right = g.side === "R";
    let a0, a1, op;
    if (a && b) { a0 = lerp(a.a0, b.a0, t); a1 = lerp(a.a1, b.a1, t); op = 1; }
    else if (b) { a0 = b.a0; a1 = b.a1; op = t; } else { a0 = a.a0; a1 = a.a1; op = 1 - t; }
    const e = getEl("brk", id, () => { const p = el("path", {class: "bracket"}, gBr);
      p.addEventListener("click", ev => { ev.stopPropagation(); collapse(id); }); p.addEventListener("mouseenter", ev => tip(`Collapse ${g.full}`, ev));
      p.addEventListener("mousemove", moveTip); p.addEventListener("mouseleave", hideTip); return p; });
    e.setAttribute("d", arcPath(a0, a1, RBR, RBR + 4));
    e.setAttribute("fill", g.side === "L" ? COL[g.org] : "var(--grp)"); e.setAttribute("opacity", op.toFixed(3)); used.brk.add(id);
    const mid = (a0 + a1) / 2, q = P(mid, RBR + 12);
    const t2 = getEl("brl", id, () => { const x = el("text", {class: "brk-label" + (g.side === "L" ? " sp" : "")}, gLab); x.addEventListener("click", ev => { ev.stopPropagation(); collapse(id); }); return x; });
    t2.setAttribute("x", f2(q[0])); t2.setAttribute("y", f2(q[1]));
    t2.setAttribute("text-anchor", right ? "start" : "end"); t2.setAttribute("dominant-baseline", "central");
    t2.textContent = "▾ " + (g.side === "L" ? spShort(g.org) : g.label); t2.setAttribute("opacity", op.toFixed(3)); used.brl.add(id);
  });

  for (const k in pool) pool[k].forEach((e, key) => {
    if (!used[k].has(key)) { if (t >= 1 || k === "val") { e.remove(); pool[k].delete(key); } }
  });
  const snap = {nodes: new Map(), ribs: new Map(), brackets: new Map()};
  nkeys.forEach(id => { const fa = from.nodes.get(id), tb = to.nodes.get(id);
    if (fa && tb) snap.nodes.set(id, {id, a0: lerp(fa.a0, tb.a0, t), a1: lerp(fa.a1, tb.a1, t)});
    else if (tb && t > 0.5) snap.nodes.set(id, tb); else if (fa && t < 0.5) snap.nodes.set(id, fa); });
  rkeys.forEach(key => { const a = from.ribs.get(key), b = to.ribs.get(key);
    if (a && b) snap.ribs.set(key, Object.assign({}, b, {l0: lerp(a.l0, b.l0, t), l1: lerp(a.l1, b.l1, t), r0: lerp(a.r0, b.r0, t), r1: lerp(a.r1, b.r1, t)}));
    else if (b && t > 0.5) snap.ribs.set(key, b); else if (a && t < 0.5) snap.ribs.set(key, a); });
  bkeys.forEach(id => { const a = from.brackets.get(id), b = to.brackets.get(id);
    if (a && b) snap.brackets.set(id, {id, a0: lerp(a.a0, b.a0, t), a1: lerp(a.a1, b.a1, t)});
    else if (b && t > 0.5) snap.brackets.set(id, b); else if (a && t < 0.5) snap.brackets.set(id, a); });
  cur = snap;
}

function go() {
  const from = anim ? cur : shown;
  if (anim) cancelAnimationFrame(anim.raf);
  target = layout();
  pins = pins.filter(p => target.nodes.has(p) || target.ribs.has(p));           // drop locks on things that vanished
  const t0 = performance.now(), reduce = matchMedia("(prefers-reduced-motion: reduce)").matches;
  anim = {raf: 0};
  const step = now => {
    const t = reduce ? 1 : Math.min(1, (now - t0) / DUR);
    if (t < 1) { frame(from, target, ease(t)); anim.raf = requestAnimationFrame(step); }
    else { frame(target, target, 1); shown = target; anim = null; }
  };
  anim.raf = requestAnimationFrame(step);
  renderPanel();
}
function redrawStatic() { if (!anim) frame(shown, shown, 1); }
function refresh() { if (anim) { /* next animation frame picks the new state up */ } else frame(shown, shown, 1); renderPanel(); }

// ---------------------------------------------------------------- motif logos (from the JASPAR PFM)
let LOGO_COL = {A: "#009E73", C: "#0072B2", G: "#E69F00", T: "#D55E00"};       // colour-blind-safe base colours
let LOGO_COL_DK = {A: "#00C795", C: "#5FB4F0", G: "#F0A800", T: "#F07C3C"};       // brighter versions for black backgrounds
function setLogoColours(c) {                                                       // the viewer's "Logo colours" choice
  if (!c || !c.light || !c.dark || JSON.stringify([c.light, c.dark]) === JSON.stringify([LOGO_COL, LOGO_COL_DK])) return;
  LOGO_COL = c.light; LOGO_COL_DK = c.dark; renderPanel();
}
const LOGO_W = {A: .72, C: .72, G: .78, T: .61};
function logoSVG(mid, w, h, dark) {
  if (dark === undefined) dark = document.documentElement.dataset.theme === "dark";
  const LC = dark ? LOGO_COL_DK : LOGO_COL;
  const m = D.matrices[mid]; if (!m) return "";
  const n = m.p.length; let out = "";
  m.p.forEach((col, i) => {
    const ic = 2 + col.reduce((s, p) => s + (p > 0 ? p * Math.log2(p) : 0), 0);
    let y = 2;
    "ACGT".split("").map((b, j) => ({b, h: col[j] * ic})).sort((a, c) => a.h - c.h).forEach(L => {
      if (L.h < 0.03) return;
      y -= L.h;
      out += `<text transform="translate(${i + 0.04},${(y + L.h).toFixed(3)}) scale(${(0.92 / (LOGO_W[L.b] * 100)).toFixed(5)},${(L.h / 71.6).toFixed(5)})" font-size="100" font-weight="700" font-family="Arial,Helvetica,sans-serif" fill="${LC[L.b]}" style="fill:${LC[L.b]};stroke:none;paint-order:normal">${L.b}</text>`;
    });
  });
  return `<svg xmlns="${NS}" viewBox="0 0 ${n} 2" preserveAspectRatio="none" width="${w}" height="${h}" role="img" aria-label="sequence logo ${esc(mid)}">${out}</svg>`;
}
const saveBtns = mid => `<span class="sv"><button class="sv-btn" data-fmt="png" data-mid="${esc(mid)}" title="Save this logo as a PNG (white background)">⬇ PNG</button><button class="sv-btn" data-fmt="svg" data-mid="${esc(mid)}" title="Save this logo as an SVG">⬇ SVG</button></span>`;
let logoBgManual = false;                                      // once you pick a background yourself, the theme stops changing it
let logoBg = "white";                                          // background used when saving a logo: white | black | transparent
function logoFile(mid) {                                       // standalone logo with title and axis
  const dk = logoBg === "black", c1 = dk ? "#ffffff" : "#111111", c2 = dk ? "#dddddd" : "#444444", c3 = dk ? "#bbbbbb" : "#666666";
  const m = D.matrices[mid], n = m.p.length, W = Math.max(420, n * 44), H = 160, L = 56, T = 40, B = 34, R = 24;
  const tw = W + L + R, th = H + T + B, F = 'font-family="Helvetica,Arial,sans-serif"', ax = (v, y) => `<text x="${L - 8}" y="${y}" text-anchor="end" font-size="12" fill="${c2}" ${F}>${v}</text>`;
  const bgRect = logoBg === "transparent" ? "" : `<rect width="${tw}" height="${th}" fill="${dk ? "#000000" : "#ffffff"}"/>`;
  const svgTxt = `<svg xmlns="${NS}" viewBox="0 0 ${tw} ${th}" width="${tw}" height="${th}">${bgRect}
    <text x="${L}" y="24" font-size="17" font-weight="700" fill="${c1}" ${F}>${esc(m.name)} · ${esc(mid)}</text>
    <line x1="${L - 3}" y1="${T}" x2="${L - 3}" y2="${T + H}" stroke="${c3}"/>${ax("2", T + 10)}${ax("1", T + H / 2 + 4)}${ax("0", T + H)}
    <text transform="translate(14,${T + H / 2}) rotate(-90)" text-anchor="middle" font-size="12" fill="${c2}" ${F}>bits</text>
    ${logoSVG(mid, W, H, dk).replace("<svg ", `<svg x="${L}" y="${T}" `)}
    <text x="${L}" y="${T + H + 22}" font-size="11" fill="${c3}" ${F}>JASPAR ${esc(mid)} · ${n} positions</text></svg>`;
  return {svgTxt, tw, th};
}
function saveLogo(mid, fmt) {
  const {svgTxt, tw, th} = logoFile(mid), name = `motif_${(D.matrices[mid].name || "").replace(/[^A-Za-z0-9]+/g, "-")}_${mid}` + (logoBg === "white" ? "" : "_" + logoBg);
  if (fmt === "svg") { download(new Blob([svgTxt], {type: "image/svg+xml"}), name + ".svg"); return; }
  const img = new Image();
  img.onload = () => { const c = document.createElement("canvas"); c.width = tw * 4; c.height = th * 4;
    const g = c.getContext("2d"); if (logoBg !== "transparent") { g.fillStyle = logoBg === "black" ? "#000" : "#fff"; g.fillRect(0, 0, c.width, c.height); } g.drawImage(img, 0, 0, c.width, c.height);
    c.toBlob(b => download(b, name + ".png"), "image/png"); };
  img.src = "data:image/svg+xml;charset=utf-8," + encodeURIComponent(svgTxt);
}
document.addEventListener("click", ev => { const b = ev.target.closest(".sv-btn"); if (b) { ev.stopPropagation(); saveLogo(b.dataset.mid, b.dataset.fmt); } }, true);
function openMotif(name, usedIds, fromRow) {
  const used = new Set(usedIds);
  const mn = mById[name]; if (!mn) return;
  $("motifBody").innerHTML = `<h2>${esc(name)}</h2><div class="hint" style="font-size:12px">${esc(mn.cls)} · ${mn.ids.length} JASPAR matri${mn.ids.length === 1 ? "x" : "ces"} · sequence logo = information content (bits)</div>
    ${mn.ids.length > 1 ? `<p class="hint" style="font-size:12px;margin:6px 0 0">One motif name can have several JASPAR matrices: new versions (.1, .2 …) of the same profile, or separate profiles built from different experiments. Versions (.1, .2) of one profile come from the same TF protein, so they score identically.</p>` : ""}` +
    mn.ids.map(id => `<div class="mm"><b>${esc(id)}</b>
      <div class="wb">${logoSVG(id, 520, 110)}</div><div class="acts"><button class="sv-btn" data-fmt="png" data-mid="${esc(id)}">⬇ Save PNG</button><button class="sv-btn" data-fmt="svg" data-mid="${esc(id)}">⬇ Save SVG</button></div></div>`).join("");
  $("motifModal").hidden = false;
}

// ---------------------------------------------------------------- interaction
const tipEl = document.getElementById("tip"), stage = document.getElementById("stage");
function tip(html, ev) { tipEl.innerHTML = html; tipEl.style.opacity = 1; moveTip(ev); }
function moveTip(ev) { const r = stage.getBoundingClientRect(); tipEl.style.left = (ev.clientX - r.left + 14) + "px"; tipEl.style.top = (ev.clientY - r.top + 14) + "px"; }
function hideTip() { tipEl.style.opacity = 0; }
const M = () => METRICS[metric].name;
const meanTxt = links => links.length && mean(links, metric) != null ? `mean ${M()} ${f1(mean(links, metric))}%` : "";
const runTxt = r => `${r.orfs} ORF${r.orfs === 1 ? "" : "s"} scanned · ${r.ok} with a prediction · ${r.nohit} without a BLAST hit` + (r.lowdbd ? ` · ${r.lowdbd} with DBD identity below ${D.threshold}%` : "");

const visQ = () => D.queries.filter(q => orgVis(q.org) && !q.failed);
function nodeEnter(id, ev) {
  hover = id; const n = NODE.get(id); let h;
  if (n.leaf && n.side === "L" && !n.vl.length) h = `<b>${esc(n.full)}</b> · <i>${spName(n.org)}</i><br><b>failed run</b>: ${esc(n.reason || "no motif")}<br>${runTxt(n.runs)}`;
  else if (n.leaf && n.side === "L") h = `<b>${esc(n.full)}</b> · <i>${spName(n.org)}</i><br>family ${esc(n.family)} · ${n.vl.length} predicted motif${n.vl.length === 1 ? "" : "s"}<br>${meanTxt(n.vl)}<br><i>click to lock highlight</i>`;
  else if (n.leaf) h = `<b>${esc(n.full)}</b><br>${esc(n.cls)}<br>predicted by ${n.vl.length} of ${visQ().length} queries<br>${meanTxt(n.vl)}<span class="tipLogo">${logoSVG(n.ids[0], 170, 42)}</span><i>click to lock highlight · open the panel for all logos</i>`;
  else h = `<b>${n.side === "L" ? spI(n.org) : esc(n.full)}</b><br>${visKids(n).length} ${n.side === "L" ? "queries" : "motifs"} · ${n.vl.length} query–motif links<br>${meanTxt(n.vl)}<br>` +
           (mode === "expand" ? `<i>click to expand · shift-click to lock highlight</i>` : `<i>click to lock highlight · double-click to expand</i>`);
  tip(h, ev); redrawStatic(); if (!pins.length) renderPanel();
}
function nodeLeave() { hover = null; hideTip(); redrawStatic(); if (!pins.length) renderPanel(); }
function togglePin(id) { const i = pins.indexOf(id); if (i >= 0) pins.splice(i, 1); else pins.push(id); refresh(); record(); }
function clearPins() { if (!pins.length) return; pins = []; refresh(); record(); }
function nodeClick(id, ev) {
  const n = NODE.get(id);
  if (!n.leaf && mode === "expand" && !(ev && (ev.shiftKey || ev.altKey))) { expand(id); return; }
  togglePin(id);
}
function expand(id) { const n = NODE.get(id); (n.side === "L" ? expL : expR).add(id); hover = null; hideTip(); go(); record(); }
function collapse(id) { const g = GROUP_OF.get(id); (g.side === "L" ? expL : expR).delete(id); hideTip(); go(); record(); }
function ribEnter(key, ev) {
  hoverRib = key; const r = target.ribs.get(key) || shown.ribs.get(key), a = NODE.get(r.lid), b = NODE.get(r.rid);
  let h;
  if (r.n === 1) { const l = r.links[0];
    h = `<b>${esc(l.qn.full)} → ${esc(l.m)}</b><br>DBD identity <b>${f1(l.ident)}%</b> · JASPAR Tool DBD ratio ${f1(l.jaspar)}%<br>BLAST identity ${f1(l.blast)}% (cov ${f1(l.cov)}%)<br>hit: ${esc(l.hit)} [${esc(l.sp)}]<span class="tipLogo">${logoSVG(l.mid, 170, 42)}</span><i>click to lock highlight</i>`; }
  else { const v = r.links.map(l => l[metric]).filter(x => x != null);
    h = `<b>${esc(a.full)} → ${esc(b.full)}</b><br>${r.n} query–motif links<br>${M()}: mean <b>${f1(mean(r.links, metric))}%</b>` + (v.length ? ` (${f1(Math.min(...v))}–${f1(Math.max(...v))}%)` : "") + `<br><i>click to lock highlight</i>`; }
  tip(h, ev); redrawStatic(); if (!pins.length) renderPanel();
}
function ribLeave() { hoverRib = null; hideTip(); redrawStatic(); if (!pins.length) renderPanel(); }
svg.addEventListener("click", ev => { if (ev.target === svg) clearPins(); });

const $ = id => document.getElementById(id);
$("expAll").onclick = () => { GL.forEach(g => expL.add(g.id)); GR.forEach(g => expR.add(g.id)); go(); record(); };
$("colAll").onclick = () => { expL.clear(); expR.clear(); go(); record(); };
$("reset").onclick = () => { expL.clear(); expR.clear(); pins = []; hover = null; hoverRib = null; resetView(); go(); record(); };
function setMode(m) { mode = m; $("modeExpand").classList.toggle("on", m === "expand"); $("modeHi").classList.toggle("on", m === "highlight"); }
$("modeExpand").onclick = () => setMode("expand"); $("modeHi").onclick = () => setMode("highlight");
$("metric").innerHTML = Object.keys(METRICS).map(k => `<option value="${k}" title="${METRICS[k].long}">${METRICS[k].name}</option>`).join("");
$("metric").onchange = e => { metric = e.target.value; updateLegend(); refresh(); };
$("labelAll").onchange = e => { labelAll = e.target.checked; refresh(); };
$("colorBy").onchange = e => { colorBy = e.target.value; updateLegend(); refresh(); };
function updateLegend() {
  $("grads").innerHTML = colorBy === "gradient" ? `<i style="width:77px;height:8px;background:linear-gradient(90deg,${document.documentElement.dataset.theme === "dark" ? "#3a3a3a,#8c8c8c,#f2f2f2" : "#e4e4e4,#8a8a8a,#2a2a2a"})"></i>` : "";
  $("gLo").textContent = colorBy === "gradient" ? DOM[metric] + "%" : ""; $("gHi").textContent = colorBy === "gradient" ? "100%" : "";
  $("grads").title = colorBy === "gradient" ? "Ribbon shade = " + METRICS[metric].long + " (pale = low, deep = high; each species keeps its own hue)" : "Flat species colours";
}
function setMetric(m) { metric = m; $("metric").value = m; updateLegend(); refresh(); }

// ---------------------------------------------------------------- side panel
const panel = $("pbody");
const fmt = v => v == null ? "–" : v.toFixed(2);
function renderOrgLegend() { $("legend").innerHTML = D.orgs.filter(orgVis).map(o => `<span><i class="sw" style="background:${COL[o]}"></i><i>${spName(o)}</i></span>`).join(""); }
renderOrgLegend();

const openRows = new Set();                                    // prediction rows whose additional matrices are expanded
const lg1 = id => `<div class="lg1" data-mid="${esc(id)}">${logoSVG(id, 150, 38)}<div class="lid2"><b>${esc(id)}</b>${saveBtns(id)}</div></div>`;
function rowsFor(links, nameFn) {
  return [...links].sort((a, b) => num(b[metric]) - num(a[metric]) || nameFn(a).localeCompare(nameFn(b))).map(l =>
    `<div class="row" style="--oc:${COL[l.qn.org]}"><div class="nm">${esc(nameFn(l))}</div>
     <div class="sc">${f1(l[metric])}%</div><div class="bar2"><i style="width:${Math.max(0, num(l[metric])).toFixed(0)}%"></i></div>
     <div class="ids"><span>DBD id <b>${f1(l.ident)}%</b></span><span>JASPAR ratio <b>${f1(l.jaspar)}%</b></span><span>BLAST <b>${f1(l.blast)}%</b> (cov ${f1(l.cov)}%)</span></div>
     <div class="hitn">${esc(l.hit)} [${esc(l.sp)}]${l.k > 1 ? ` (+${l.k - 1} more hit${l.k > 2 ? "s" : ""})` : ""}</div>
     <div class="logo grp" data-m="${esc(l.m)}"><div class="lcap">JASPAR motif matrix · click a logo to enlarge</div>
       ${lg1(l.mid)}${(() => { const rest = l.mids.filter(x => x !== l.mid), key = l.qn.id + "|" + l.m, open = openRows.has(key);
         return rest.length ? `<button class="more" data-key="${esc(key)}" title="Other JASPAR matrices returned for this prediction (versions of one profile share the same TF and scores)">${open ? "▾ hide" : "▸ +" + rest.length + " additional matri" + (rest.length > 1 ? "ces" : "x")}</button>` + (open ? rest.map(lg1).join("") : "") : ""; })()}</div></div>`).join("");
}
function sectionFor(id) {
  if (id.includes("|")) {
    const r = target.ribs.get(id) || shown.ribs.get(id); if (!r) return "";
    const a = NODE.get(r.lid), b = NODE.get(r.rid);
    return `<h2 class="ttl" style="--oc:${COL[a.org || r.links[0].qn.org]}">${a.org && !a.leaf ? `<i>${esc(a.full)}</i>` : esc(a.full)} → ${esc(b.full)}</h2><div class="meta">${r.n} query–motif link${r.n === 1 ? "" : "s"} · ${meanTxt(r.links)}</div>` +
           rowsFor(r.links, l => `${l.qn.full} → ${l.m}`);
  }
  const n = NODE.get(id); if (!n) return "";
  if (n.leaf && n.side === "L") {
    const vh = D.vsHuman[n.qid], r = n.runs;
    return `<h2 class="ttl" style="--oc:${COL[n.org]}">${esc(n.full)}</h2>
      <div class="meta">${spI(n.org)} · family ${esc(n.family)} · ${n.vl.length} predicted motif${n.vl.length === 1 ? "" : "s"}${n.vl.length ? " · " + meanTxt(n.vl) : ""}</div>
      <h3>Runs (ORFs)</h3><div class="chips"><span class="chip"><b>${r.orfs}</b> scanned</span><span class="chip"><b>${r.ok}</b> with a prediction</span><span class="chip"><b>${r.nohit}</b> no BLAST hit</span>${r.lowdbd ? `<span class="chip"><b>${r.lowdbd}</b> DBD &lt; ${D.threshold}%</span>` : ""}<span class="chip"><b>${r.hits}</b> BLAST hits</span></div>
      ${vh ? `<h3>Concordance with human ${esc(vh.human)}</h3><div class="chips"><span class="chip">motif names <b>${fmt(vh.name)}</b></span><span class="chip">classes <b>${fmt(vh.cls)}</b></span><span class="chip">PFM similarity <b>${fmt(vh.pfm)}</b></span></div>` : ""}
      ${n.vl.length ? `<h3>Predicted motifs · sorted by ${M()}</h3>${rowsFor(n.vl, l => l.m)}`
        : `<p class="hint"><b>Failed run</b> — no motif predicted: ${esc(n.reason || "")}.</p>`}`;
  }
  if (n.leaf) {
    const byOrg = {}; n.vl.forEach(l => (byOrg[l.qn.org] = byOrg[l.qn.org] || []).push(l));
    return `<h2>${esc(n.full)}</h2><div class="meta">${esc(n.cls)} · predicted by ${n.vl.length} of ${visQ().length} queries · ${meanTxt(n.vl)}</div>
      <h3>Motif logo${n.ids.length > 1 ? "s" : ""} · ${n.ids.length} JASPAR matri${n.ids.length === 1 ? "x" : "ces"}</h3>` +
      (n.ids.length > 1 ? `<p class="hint" style="font-size:12px;margin:0 0 4px">${esc(n.label)} has ${n.ids.length} matrices in JASPAR (new versions, .1 .2 … of a profile, or separate profiles from different experiments). Each is shown with how many of this motif's queries returned it (versions of one profile are normally returned together).</p>` : "") +
      n.ids.map(id => `<div class="logo" data-m="${esc(n.label)}" data-mid="${esc(id)}" title="Click to enlarge"><div class="lcap"><b>${esc(id)}</b> · returned for ${n.vl.filter(l => l.mids.includes(id)).length} of ${n.vl.length} quer${n.vl.length === 1 ? "y" : "ies"}</div>${logoSVG(id, 190, 44)}<span class="lid"></span>${saveBtns(id)}</div>`).join("") +
      D.orgs.filter(o => byOrg[o]).map(o => `<h3 class="ttl" style="--oc:${COL[o]}">${spI(o)} (${byOrg[o].length})</h3>${rowsFor(byOrg[o], l => l.qn.label)}`).join("");
  }
  const ks = visKids(n);
  return `<h2${n.side === "L" ? ` class="ttl" style="--oc:${COL[n.org]}"` : ""}>${n.side === "L" ? `<i>${esc(n.full)}</i>` : esc(n.full)}</h2>
    <div class="meta">${ks.length} ${n.side === "L" ? "queries" : "motifs"} · ${n.vl.length} query–motif links · ${meanTxt(n.vl)}</div>
    <p class="hint">${ks.map(k => `${esc(k.label)} (${k.vl.length})`).join(", ")}</p>`;
}
function renderPanel() {
  if (pins.length) {
    panel.innerHTML = `<button class="x" onclick="clearPins()">Clear highlights</button><h3 style="margin-top:2px">${pins.length} locked</h3>` +
      pins.map(sectionFor).join("<hr>"); return;
  }
  const id = hover || (hoverRib ? hoverRib : null);
  if (id) { panel.innerHTML = sectionFor(id); return; }
  panel.innerHTML = `<h2>How to read this</h2><ul class="hint">
    <li><b>Click</b> a gene, motif, group or ribbon to lock it: the table under the plot shows the matching result rows.</li>
    <li><b>Left</b>: query genes, grouped by species. <b>Right</b>: predicted JASPAR motifs, grouped by motif class.</li>
    <li>Each ribbon is a set of query → motif predictions, coloured by organism. <b>Ribbon shade = the chosen % identity</b>: each organism keeps its colour and runs from pale (low) to deep (high), see the bars in the header; “Colour: organism only” turns the gradient off. Numbers appear on highlighted ribbons, or on all with “label all”.</li>
    <li><b>Hover</b> to preview, <b>click</b> to lock a highlight. You can lock several genes, motifs or ribbons at once; click one again to unlock, or click the background to clear.</li>
    <li><b>Ctrl/⌘ + scroll</b> (or pinch) to zoom toward the cursor, <b>drag</b> to pan, or use the buttons at the top-left of the plot (⤢ resets the view).</li>
    <li>Click an <b>organism</b> or <b>motif class</b> to expand it (or switch to “Click: highlight” to lock groups instead; double-click then expands).</li></ul>
    <h3>Overview</h3><div class="chips"><span class="chip"><b>${visQ().length}</b> queries with a prediction</span><span class="chip"><b>${D.queries.filter(q => orgVis(q.org) && q.failed).length}</b> failed${showFailed ? "" : " (hidden)"}</span><span class="chip"><b>${mNodes.filter(n => n.vl.length).length}</b> motifs</span>
    <span class="chip"><b>${GR.filter(g => g.vl.length).length}</b> classes</span><span class="chip"><b>${LINKS.filter(l => orgVis(l.qn.org)).length}</b> links</span></div>
    <h3>% identity measures</h3><p class="hint"><b>DBD identity</b>: query DBD vs ortholog DBD (the ≥${D.threshold}% filter).<br><b>JASPAR Tool DBD identity ratio</b>: ortholog DBD vs the DBD of the TF behind the JASPAR motif (ratio shown as %).<br><b>BLAST identity</b>: whole-protein alignment.<br>Each query → motif link uses its best-supporting hit.</p>
    <h3>Motif logos</h3><p class="hint">Every prediction row shows its motif logo; click it for a pop-out with every JASPAR version of that motif. Colours are the Okabe-Ito colour-blind-safe set.</p>`;
}

// ---------------------------------------------------------------- zoom + pan
let zk = 1, ztx = 0, zty = 0, dragStart = null, dragMoved = false;
const ZMIN = 0.6, ZMAX = 10;
function applyView() { gView.setAttribute("transform", `translate(${ztx.toFixed(2)},${zty.toFixed(2)}) scale(${zk.toFixed(4)})`); }
function clientToView(cx, cy) { const pt = svg.createSVGPoint(); pt.x = cx; pt.y = cy; return pt.matrixTransform(svg.getScreenCTM().inverse()); }
function zoomAt(cx, cy, f) {
  const p = clientToView(cx, cy), k2 = Math.max(ZMIN, Math.min(ZMAX, zk * f));
  ztx = p.x - k2 * (p.x - ztx) / zk; zty = p.y - k2 * (p.y - zty) / zk; zk = k2; applyView();
}
function zoomCentre(f) { const r = svg.getBoundingClientRect(); zoomAt(r.left + r.width / 2, r.top + r.height / 2, f); }
function resetView() { zk = 1; ztx = 0; zty = 0; applyView(); }
svg.addEventListener("wheel", ev => { if (!ev.ctrlKey && !ev.metaKey) return;              // plain scrolling scrolls the page
  ev.preventDefault(); zoomAt(ev.clientX, ev.clientY, Math.exp(-ev.deltaY * (ev.ctrlKey ? 0.01 : 0.0012))); }, {passive: false});
svg.addEventListener("pointerdown", ev => { if (ev.button === 0) { dragStart = {x: ev.clientX, y: ev.clientY, tx: ztx, ty: zty}; dragMoved = false; } });
window.addEventListener("pointermove", ev => {
  if (!dragStart) return;
  const dx = ev.clientX - dragStart.x, dy = ev.clientY - dragStart.y;
  if (!dragMoved && Math.hypot(dx, dy) > 4) { dragMoved = true; svg.classList.add("dragging"); hideTip(); }
  if (dragMoved) { const sc = svg.getScreenCTM().a; ztx = dragStart.tx + dx / sc; zty = dragStart.ty + dy / sc; applyView(); }
});
window.addEventListener("pointerup", () => { dragStart = null; svg.classList.remove("dragging"); setTimeout(() => { dragMoved = false; }, 0); });
svg.addEventListener("click", ev => { if (dragMoved) { ev.stopPropagation(); ev.preventDefault(); } }, true);   // a drag is not a click
$("zIn").onclick = () => zoomCentre(1.4); $("zOut").onclick = () => zoomCentre(1 / 1.4); $("zReset").onclick = resetView;

// ---------------------------------------------------------------- theme
const themeBtn = $("theme");
function applyTheme(t) {
  document.documentElement.dataset.theme = t;
  if (!logoBgManual) { logoBg = t === "dark" ? "black" : "white"; $("logoBg").value = logoBg; }   // preset follows the theme
  themeBtn.textContent = t === "dark" ? "☀ Light mode" : "☾ Dark mode";
}
let themeAsk = null;                                           // the last light/dark request sent to Streamlit
themeBtn.onclick = () => {                                     // switch here at once, and ask Streamlit to switch the whole viewer
  const t = document.documentElement.dataset.theme === "dark" ? "light" : "dark";
  applyTheme(t); updateLegend(); refresh();
  themeAsk = {theme: t, n: (themeAsk ? themeAsk.n : 0) + 1, at: Date.now()};
  if (window.lvEmit) window.lvEmit({pins: [...pins], theme: themeAsk.theme, themeRequest: themeAsk.at + ":" + themeAsk.n});
};
applyTheme(document.documentElement.dataset.theme);

// ---------------------------------------------------------------- back / forward over clicks (last 10 steps)
const HIST_MAX = 10;
let hist = [], hpos = -1, restoring = false;
const snapState = () => ({L: [...expL], R: [...expR], pins: [...pins], vis: [...visOrgs], failed: showFailed});
let lastPins = "[]";                                           // tell Streamlit which items are locked, when that changes
function emitPins() {
  const now = JSON.stringify(pins); if (now === lastPins) return; lastPins = now;
  if (window.lvEmit) window.lvEmit(themeAsk ? {pins: [...pins], theme: themeAsk.theme, themeRequest: themeAsk.at + ":" + themeAsk.n} : {pins: [...pins]});
}
function updHist() {
  $("hBack").disabled = hpos <= 0; $("hFwd").disabled = hpos >= hist.length - 1;
  $("hBack").title = `Undo the last click (Alt+←) · ${hpos} step${hpos === 1 ? "" : "s"} back available`;
  $("hFwd").title = `Redo (Alt+→) · ${hist.length - 1 - hpos} step${hist.length - 1 - hpos === 1 ? "" : "s"} forward available`;
}
function record() {
  if (restoring) return;
  const st = snapState();
  if (hist.length && JSON.stringify(hist[hpos]) === JSON.stringify(st)) return;
  hist = hist.slice(0, hpos + 1); hist.push(st);
  if (hist.length > HIST_MAX + 1) hist.shift();
  hpos = hist.length - 1; updHist(); emitPins();
}
function stepHist(d) {
  const k = hpos + d; if (k < 0 || k >= hist.length) return;
  hpos = k; const st = hist[k]; restoring = true;
  expL.clear(); st.L.forEach(x => expL.add(x)); expR.clear(); st.R.forEach(x => expR.add(x));
  pins = [...st.pins]; visOrgs = new Set(st.vis); showFailed = st.failed; $("showFailed").checked = showFailed;
  hover = null; hoverRib = null; hideTip(); recomputeVis(); renderSpecies(); renderOrgLegend(); updateLegend(); go(); refresh();
  restoring = false; updHist(); emitPins();
}
$("hBack").onclick = () => stepHist(-1); $("hFwd").onclick = () => stepHist(1);
document.addEventListener("keydown", ev => {
  if (!ev.altKey || ["INPUT", "SELECT", "TEXTAREA"].includes(document.activeElement && document.activeElement.tagName)) return;
  if (ev.key === "ArrowLeft") { ev.preventDefault(); stepHist(-1); } else if (ev.key === "ArrowRight") { ev.preventDefault(); stepHist(1); }
});

// ---------------------------------------------------------------- species picker + failed runs
const spBtn = $("spBtn"), spMenu = $("spMenu");
function failedCount() { return D.queries.filter(q => orgVis(q.org) && q.failed).length; }
function renderSpecies() {
  const cap = Math.min(MAXSP, D.orgs.length);
  spBtn.textContent = `Species ${visOrgs.size}/${cap}${D.orgs.length > MAXSP ? " of " + D.orgs.length : ""} ▾`;
  spMenu.innerHTML = D.orgs.map(o => {
    const on = visOrgs.has(o), off = (!on && visOrgs.size >= MAXSP) || (on && visOrgs.size === 1);
    return `<label class="${off ? "off" : ""}"><input type="checkbox" value="${o}" ${on ? "checked" : ""} ${off ? "disabled" : ""}><i class="sw" style="background:${COL[o]}"></i><i>${spName(o)}</i></label>`;
  }).join("") + `<small>Choose up to ${MAXSP} species (${visOrgs.size} selected). Colours stay with the species.</small>`;
  $("failedTxt").textContent = `show failed runs (${failedCount()})`;
}
function setSpecies(list) {
  visOrgs = new Set(list.filter(o => D.orgs.includes(o)).slice(0, MAXSP)); if (!visOrgs.size) visOrgs = new Set([D.orgs[0]]);
  hover = null; hoverRib = null; hideTip(); recomputeVis(); renderSpecies(); renderOrgLegend(); updateLegend(); go(); record();
}
spBtn.onclick = ev => { ev.stopPropagation(); spMenu.hidden = !spMenu.hidden; spBtn.setAttribute("aria-expanded", String(!spMenu.hidden)); };
spMenu.addEventListener("click", ev => ev.stopPropagation());
spMenu.addEventListener("change", () => setSpecies([...spMenu.querySelectorAll("input:checked")].map(i => i.value)));
document.addEventListener("click", () => { spMenu.hidden = true; spBtn.setAttribute("aria-expanded", "false"); });
function setFailed(v) { showFailed = v; $("showFailed").checked = v; hover = null; hideTip(); renderSpecies(); go(); record(); }
$("showFailed").onchange = e => setFailed(e.target.checked);

// ---------------------------------------------------------------- motif pop-out
panel.addEventListener("click", ev => { if (ev.target.closest(".sv-btn")) return;
  const mb = ev.target.closest(".more"); if (mb) { const k = mb.dataset.key; openRows.has(k) ? openRows.delete(k) : openRows.add(k); renderPanel(); return; } const lg = ev.target.closest(".logo"); if (!lg) return; const one = ev.target.closest(".lg1"); openMotif(lg.dataset.m, lg.dataset.mids ? lg.dataset.mids.split(",") : [lg.dataset.mid], !!lg.dataset.mids); });
$("motifClose").onclick = () => { $("motifModal").hidden = true; };
$("motifModal").addEventListener("click", ev => { if (ev.target === $("motifModal")) $("motifModal").hidden = true; });
document.addEventListener("keydown", ev => { if (ev.key === "Escape") { $("motifModal").hidden = true; $("snapModal").hidden = true; spMenu.hidden = true; } });

// ---------------------------------------------------------------- snapshot (PNG / SVG)
const snapModal = $("snapModal");
function snapshotSVG(withLegend, solidBg) {
  const vb = svg.viewBox.baseVal, clone = svg.cloneNode(true);
  const src = [...svg.querySelectorAll("*")], dst = [...clone.querySelectorAll("*")];
  src.forEach((e, i) => {                                     // bake CSS variables / classes into plain style so the file is standalone
    const d = dst[i], cs = getComputedStyle(e); if (!["path", "text", "rect"].includes(e.tagName)) return;
    let st = `fill:${cs.fill};stroke:${cs.stroke};stroke-width:${cs.strokeWidth};opacity:${cs.opacity};fill-opacity:${cs.fillOpacity};`;
    if (e.tagName === "text") st += `font-size:${cs.fontSize};font-weight:${cs.fontWeight};font-style:${cs.fontStyle};font-family:Helvetica,Arial,sans-serif;paint-order:${cs.paintOrder};stroke-linejoin:round;`;
    d.setAttribute("style", st); d.removeAttribute("class");
  });
  clone.setAttribute("xmlns", NS); clone.removeAttribute("style"); clone.removeAttribute("class");
  clone.setAttribute("width", vb.width); clone.setAttribute("height", vb.height);
  const bg = cssVar("--bg"), ink = getComputedStyle(document.body).color, ink2 = cssVar("--ink2");
  if (solidBg) clone.insertBefore(Object.assign(el("rect", {x: vb.x, y: vb.y, width: vb.width, height: vb.height, style: `fill:${bg}`})), clone.firstChild);
  if (withLegend) {
    const g = document.createElementNS(NS, "g"); let y = vb.y + 30; const x = vb.x + 16;
    const T = (txt, o) => { const t = document.createElementNS(NS, "text"); t.setAttribute("x", o.x ?? x); t.setAttribute("y", o.y);
      t.setAttribute("style", `fill:${o.c || ink};font:${o.it ? "italic " : ""}${o.w || 400} ${o.s || 14}px Helvetica,Arial,sans-serif`); t.textContent = txt; g.append(t); };
    T("Lverage", {y, s: 18, w: 700}); y += 22;
    T(`${METRICS[metric].name} · ${colorBy === "gradient" ? "ribbon shade (pale = low, deep = high)" : "flat species colours"} · ${new Date().toISOString().slice(0, 10)}`, {y, s: 12, c: ink2}); y += 22;
    D.orgs.filter(orgVis).forEach(o => {
      const sw = document.createElementNS(NS, "rect"); sw.setAttribute("x", x); sw.setAttribute("y", y - 11); sw.setAttribute("width", 12); sw.setAttribute("height", 12); sw.setAttribute("rx", 3);
      sw.setAttribute("style", `fill:${getComputedStyle(document.documentElement).getPropertyValue("--o" + ORGSLOT[o])}`); g.append(sw);
      T(spName(o), {x: x + 18, y, it: true, s: 14}); y += 19;
    });
    clone.append(g);
  }
  return new XMLSerializer().serializeToString(clone);
}
let snapSvgText = "", snapPngBlob = null;
// Save a file. The link is kept in the page while it is clicked and the blob URL for a minute (not
// revoked at once, which some browsers read as a failed download). If the browser lacks the
// download attribute or the click throws, the file opens in a new tab; if that is blocked too, it is
// handed to Python (base64 in the component value) so the viewer can offer an st.download_button.
function download(blob, name) {
  const url = URL.createObjectURL(blob), a = document.createElement("a");
  a.href = url; a.download = name; a.style.display = "none";
  let ok = false;
  try {
    if (!("download" in a)) throw new Error("the download attribute is not supported");
    document.body.append(a); a.click(); ok = true;
  } catch (e) {
    try { ok = !!window.open(url, "_blank"); } catch (e2) { ok = false; }
  }
  setTimeout(() => a.remove(), 100);
  setTimeout(() => URL.revokeObjectURL(url), 60000);
  if (!ok) handToPython(blob, name);
}
function handToPython(blob, name) {
  if (!window.lvEmit) return;
  const reader = new FileReader();
  reader.onload = () => {
    const text = String(reader.result);
    window.lvEmit({pins: [...pins], file: {name, mime: blob.type || "application/octet-stream", b64: text.slice(text.indexOf(",") + 1),
                                          id: Date.now() + ":" + Math.random().toString(36).slice(2)}});
  };
  reader.readAsDataURL(blob);
}
const stamp = () => new Date().toISOString().slice(0, 16).replace(/[-:T]/g, "").replace(/^(\d{8})(\d{4})$/, "$1-$2");
function renderSnapshot() {
  const sc = +$("snapScale").value, vb = svg.viewBox.baseVal;
  snapSvgText = snapshotSVG($("snapLegend").checked, $("snapBg").checked);
  const img = new Image();
  img.onload = () => {
    const c = document.createElement("canvas"); c.width = Math.round(vb.width * sc); c.height = Math.round(vb.height * sc);
    c.getContext("2d").drawImage(img, 0, 0, c.width, c.height);
    c.toBlob(b => { snapPngBlob = b; $("snapImg").src = URL.createObjectURL(b); }, "image/png");
  };
  img.src = "data:image/svg+xml;charset=utf-8," + encodeURIComponent(snapSvgText);
}
$("logoBg").onchange = e => { logoBg = e.target.value; logoBgManual = true; };
$("snap").onclick = () => { if (anim) { cancelAnimationFrame(anim.raf); frame(target, target, 1); shown = target; anim = null; } snapModal.hidden = false; renderSnapshot(); };
["snapScale", "snapLegend", "snapBg"].forEach(i => $(i).onchange = renderSnapshot);
$("snapPng").onclick = () => snapPngBlob && download(snapPngBlob, `lverage_circos_${stamp()}.png`);
$("snapSvg").onclick = () => download(new Blob([snapSvgText], {type: "image/svg+xml"}), `lverage_circos_${stamp()}.svg`);
$("snapClose").onclick = () => { snapModal.hidden = true; };
snapModal.addEventListener("click", ev => { if (ev.target === snapModal) snapModal.hidden = true; });

// ---------------------------------------------------------------- side panel is never taller than the plot column, so no empty band below the plot
const plotCol = document.querySelector("main .col");
new ResizeObserver(() => { $("panel").style.maxHeight = plotCol.offsetHeight + "px"; }).observe(plotCol);

// ---------------------------------------------------------------- go
record();
renderSpecies();
updateLegend();
frame(cur, shown, 1);
renderPanel();
window.__circos = {setLogoColours, logoSVG, saveLogo, setTheme: t => { applyTheme(t); updateLegend(); refresh(); }, stepHist, get hist() { return hist; }, get hpos() { return hpos; }, expL, expR, go, nodeClick, collapse, togglePin, setMetric, setMode, setSpecies, setFailed, openMotif, get vis() { return visOrgs; }, get pins() { return pins; }, get target() { return target; }};
