"use strict";
const $ = (id) => document.getElementById(id);
const css = (name) => getComputedStyle(document.documentElement).getPropertyValue(name).trim();
const pct = (x, d = 0) => (100 * x).toFixed(d) + "%";

function el(tag, attrs = {}, parent) {
  const svgTags = ["svg", "g", "rect", "line", "path", "circle", "text"];
  const node = svgTags.includes(tag) ? document.createElementNS("http://www.w3.org/2000/svg", tag) : document.createElement(tag);
  for (const [k, v] of Object.entries(attrs)) k === "textContent" ? (node.textContent = v) : node.setAttribute(k, v);
  if (parent) parent.appendChild(node);
  return node;
}

function tip(node, text) {
  node.addEventListener("pointermove", (e) => showTip(e, typeof text === "function" ? text(e) : text));
  node.addEventListener("pointerleave", () => ($("tip").hidden = true));
}
function showTip(e, text) {
  const t = $("tip");
  t.textContent = text;
  t.hidden = !text;
  t.style.left = Math.min(e.clientX + 12, innerWidth - t.offsetWidth - 8) + "px";
  t.style.top = e.clientY + 14 + "px";
}

function table(node, head, rows) {
  node.replaceChildren();
  const tr = el("tr", {}, node);
  head.forEach((h) => el("th", { textContent: h }, tr));
  rows.forEach((r) => {
    const row = el("tr", {}, node);
    r.forEach((c) => el("td", { textContent: c }, row));
  });
}

const widthOf = (id) => Math.max(280, $(id).clientWidth);

// Horizontal bars, drawn at the box's own width so that text keeps its size.
// On narrow screens each label sits above its bar.
function bars(id, rows, description) {
  const W = widthOf(id), narrow = W < 600, L = narrow ? 0 : 260, h = narrow ? 44 : 30;
  const svg = el("svg", { viewBox: `0 0 ${W} ${rows.length * h}`, role: "img", "aria-label": description });
  rows.forEach(([label, v, detail], i) => {
    const y = i * h + (narrow ? 20 : 6), len = Math.max(4, v * (W - L - 46));
    el("text", { x: narrow ? 0 : L - 10, y: narrow ? y - 6 : y + 13, "text-anchor": narrow ? "start" : "end", class: "value", textContent: label }, svg);
    const bar = el("path", { d: `M${L},${y}h${len - 4}q4,0 4,4v10q0,4 -4,4H${L}z`, fill: "var(--s1)" }, svg);
    el("text", { x: L + len + 8, y: y + 13, class: "value", textContent: pct(v) }, svg);
    tip(bar, `${label}\n${detail}`);
  });
  $(id).replaceChildren(svg);
}

function toggles(container, options, initial, onPick) {
  options.forEach(([value, label]) => {
    const b = el("button", { type: "button", textContent: label, "aria-pressed": value === initial }, container);
    b.onclick = () => {
      container.querySelectorAll("button").forEach((o) => o.setAttribute("aria-pressed", o === b));
      onPick(value);
    };
  });
}

// Colour between the two ends of the sequential ramp, t in [0, 1]
function ramp(t) {
  const rgb = (h) => [1, 3, 5].map((i) => parseInt(h.slice(i, i + 2), 16));
  const a = rgb(css("--ramp0")), b = rgb(css("--ramp1"));
  const k = Math.max(0, Math.min(1, t));
  return `rgb(${a.map((v, i) => Math.round(v + (b[i] - v) * k)).join(",")})`;
}

const norm = (v) => Math.hypot(...v);
const dot = (a, b) => a.reduce((s, x, i) => s + x * b[i], 0);

fetch("data.json").then((r) => r.json()).then(start).catch((err) => {
  document.querySelector("header").appendChild(el("p", { textContent: "Could not load the data: " + err }));
  throw err;
});

function start(D) {
  const P = D.proteins;
  const index = Object.fromEntries(P.map((p, i) => [p, i]));
  const blend = (a, b, w) => D.references[a].map((v, i) => w * v + (1 - w) * D.references[b][i]);
  const key = (a, b) => (a < b ? `${P[a]}+${P[b]}` : `${P[b]}+${P[a]}`);
  const stats = Object.fromEntries(D.barcodes.map((r) => [r.barcode, r]));
  const simulated = Object.fromEntries(D.all_pairs.map((r) => [r.barcode, r.simulated_recall_of_153]));
  const realRecall = Object.fromEntries(D.simulation_check.map((r) => [r.barcode, r.real]));

  // Approximate colour of a protein's emission; names are always shown beside it
  const hue = (nm) => {
    const stops = [[445, 255], [475, 215], [510, 140], [530, 100], [565, 55], [590, 30], [640, 0], [675, 340]];
    const i = Math.max(1, stops.findIndex((s) => s[0] >= nm));
    const [[a, ha], [b, hb]] = [stops[i - 1], stops[i]];
    const t = Math.max(0, Math.min(1, (nm - a) / (b - a)));
    return ha + (((hb - ha + 540) % 360) - 180) * t;
  };
  const colourOf = (p) => `hsl(${Math.round((hue(D.emission[p]) + 360) % 360)} 70% 42%)`;

  /* opening figure: two proteins and their barcode */
  (function idea() {
    const [a, b] = ["EBFP2", "mPapaya"], m = D.measured[`${a}+${b}`];
    const top = Math.max(...D.references[index[a]], ...D.references[index[b]]);
    const panel = (title, v, stroke) => {
      const box = el("div", {}, $("idea"));
      el("b", { textContent: title }, box).style.color = stroke;
      const svg = el("svg", { viewBox: "0 0 470 100", preserveAspectRatio: "none", role: "img", "aria-label": `Spectrum of ${title}` }, box);
      el("path", { d: "M" + v.map((q, i) => `${i * 10},${96 - (90 * q) / top}`).join("L"), fill: "none", stroke, "stroke-width": 2, "vector-effect": "non-scaling-stroke" }, svg);
    };
    panel(a, D.references[index[a]], colourOf(a));
    el("span", { textContent: "+" }, $("idea"));
    panel(b, D.references[index[b]], colourOf(b));
    el("span", { textContent: "→" }, $("idea"));
    panel(`Barcode ${a}+${b}, measured`, m, "var(--color-ink)");
  })();

  /* headline numbers */
  const meanRecall = D.barcodes.reduce((s, r) => s + r.recall_among_all, 0) / D.barcodes.length;
  const free = D.prediction.find((r) => r.model === "free mix per cell");
  const net = D.rejection.find((r) => r.method === "network" && r.cells === "three proteins" && r.pair_correct === 0.9);
  [
    [pct(meanRecall, 1), "of a barcode's cells read correctly, averaged over the 61 measured barcodes"],
    [pct(free.cell_recall_of_153), "decoded correctly among 153 pairs using single-protein spectra only"],
    [pct(net.mean), "of simulated three-protein cells turned away, while 90% of real pair cells are read correctly"],
  ].forEach(([value, label]) => {
    const t = el("div", { class: "tile" }, $("tiles"));
    el("b", { textContent: value }, t);
    el("span", { textContent: label }, t);
  });

  /* 1. spectrum explorer */
  P.forEach((p, i) => [$("pa"), $("pb")].forEach((s) => el("option", { value: i, textContent: p }, s)));

  function measuredShare(name) {
    const m = D.measured[name];
    if (!m) return null;
    const [a, b] = name.split("+").map((p) => index[p]);
    // least-squares share of the first protein on the segment between the two references
    const u = D.references[a], v = D.references[b], d = u.map((x, i) => x - v[i]);
    return Math.max(0, Math.min(1, dot(m.map((x, i) => x - v[i]), d) / dot(d, d)));
  }

  function draw() {
    const a = +$("pa").value, b = +$("pb").value, w = $("share").value / 100;
    $("shareOut").textContent = pct(w);
    const same = a === b;
    $("da").style.background = colourOf(P[a]);
    $("db").style.background = colourOf(P[b]);
    const name = same ? null : key(a, b);
    const spec = blend(a, b, w);
    const measured = same ? null : D.measured[name];
    $("fit").disabled = !measured;
    $("measuredKey").hidden = !measured;

    const W = widthOf("spectrum"), H = W < 600 ? 240 : 300, L = 34, B = 34, T = 16;
    const top = Math.max(...spec, ...(measured || [0])) * 1.08;
    const x = (i) => L + (i * (W - L - 8)) / 47, y = (v) => T + (H - T - B) * (1 - v / top);
    const svg = el("svg", { viewBox: `0 0 ${W} ${H}`, role: "img", "aria-label": "Emission spectrum across 48 channels" });
    for (let k = 0; k <= 4; k++) {
      const v = (top * k) / 4;
      el("line", { class: k ? "grid" : "axis", x1: L, x2: W - 8, y1: y(v), y2: y(v) }, svg);
      el("text", { x: L - 6, y: y(v) + 4, "text-anchor": "end", textContent: v.toFixed(2) }, svg);
    }
    [["Violet", 0, 16], ["Blue", 16, 30], [W < 600 ? "Y-green" : "Yellow-green", 30, 40], ["Red", 40, 48]].forEach(([label, from, to]) => {
      if (from) el("line", { class: "grid", x1: x(from - 0.5), x2: x(from - 0.5), y1: T, y2: H - B }, svg);
      el("text", { x: (x(from) + x(to - 1)) / 2, y: H - 8, "text-anchor": "middle", textContent: W < 600 ? label : `${label} laser` }, svg);
    });
    const line = (v, colour) => el("path", { d: "M" + v.map((q, i) => `${x(i)},${y(q)}`).join("L"), fill: "none", stroke: `var(${colour})`, "stroke-width": 2 }, svg);
    if (measured) line(measured, "--s2");
    line(spec, "--s1");
    const cross = el("line", { class: "axis", y1: T, y2: H - B, visibility: "hidden" }, svg);
    const hit = el("rect", { x: L, y: T, width: W - L, height: H - T - B, fill: "transparent" }, svg);
    tip(hit, (e) => {
      const box = svg.getBoundingClientRect();
      const i = Math.max(0, Math.min(47, Math.round(((((e.clientX - box.left) / box.width) * W - L) / (W - L - 8)) * 47)));
      cross.setAttribute("x1", x(i));
      cross.setAttribute("x2", x(i));
      cross.setAttribute("visibility", "visible");
      return `Channel ${D.channels[i]}\nPredicted ${spec[i].toFixed(3)}` + (measured ? `\nMeasured ${measured[i].toFixed(3)}` : "");
    });
    $("spectrum").replaceChildren(svg);

    let note = "Same protein twice: not a barcode in this library.";
    if (!same) {
      note = measured
        ? `${name} was measured. Best-fit share of ${name.split("+")[0]}: ${pct(measuredShare(name))}. Read correctly among all 153 pairs on real cells: ${pct(realRecall[name])}. Closest rival among measured pairs: ${stats[name].most_confused_with}.`
        : `${name} has no measured data.`;
      note += ` Simulated: ${pct(simulated[name])}.`;
    }
    $("pairNote").textContent = note;
    nearest(spec, name);
  }

  // Cosine distance from a spectrum to every pair's segment of blends
  function nearest(spec, own) {
    const rows = [];
    const sn = norm(spec);
    for (let a = 0; a < 18; a++)
      for (let b = a + 1; b < 18; b++) {
        if (key(a, b) === own) continue;
        let best = [2, 0];
        for (let k = 0; k <= 50; k++) {
          const v = blend(a, b, k / 50);
          const d = 1 - dot(spec, v) / (sn * norm(v));
          if (d < best[0]) best = [d, k / 50];
        }
        rows.push([key(a, b), ...best]);
      }
    rows.sort((p, q) => p[1] - q[1]);
    table($("nearest"), ["Pair", "Distance (0 = same shape)", "Share of first protein"],
      rows.slice(0, 5).map(([n, d, s]) => [n, d.toFixed(4), pct(s)]));
  }

  function load(name) {
    const [a, b] = name.split("+").map((p) => index[p]);
    $("pa").value = a;
    $("pb").value = b;
    const s = measuredShare(name);
    $("share").value = Math.round(100 * (s ?? 0.5));
    draw();
  }
  const goTo = (name) => {
    load(name);
    $("explore").scrollIntoView();
  };
  ["pa", "pb", "share"].forEach((id) => $(id).addEventListener("input", draw));
  $("fit").onclick = () => load(key(+$("pa").value, +$("pb").value));

  /* 2. confusion map of measured barcodes */
  const all = Object.keys(D.measured), left = 130;
  const confused = new Set(D.pairs.filter((p) => p.balanced_accuracy < 0.9).flatMap((p) => [p.a, p.b]));
  let names = all.filter((x) => confused.has(x)), n = names.length, size = 11;
  const acc = Object.fromEntries(D.pairs.flatMap((p) => [[p.a + "|" + p.b, p.balanced_accuracy], [p.b + "|" + p.a, p.balanced_accuracy]]));
  const canvas = $("confusion");
  function paintConfusion() {
    n = names.length;
    size = n === all.length ? 11 : Math.max(14, Math.min(26, Math.floor(($("confusionBox").clientWidth - left) / n)));
    const ratio = devicePixelRatio || 1, side = left + n * size;
    canvas.width = side * ratio;
    canvas.height = side * ratio;
    canvas.style.width = canvas.style.height = side + "px";
    const c = canvas.getContext("2d");
    c.scale(ratio, ratio);
    c.font = `${size > 14 ? 11 : 9}px "IBM Plex Sans", system-ui`;
    c.textBaseline = "middle";
    names.forEach((row, i) => {
      c.fillStyle = css("--color-muted");
      c.textAlign = "right";
      c.fillText(row, left - 6, left + i * size + size / 2);
      c.save();
      c.translate(left + i * size + size / 2, left - 6);
      c.rotate(-Math.PI / 2);
      c.textAlign = "left";
      c.fillText(row, 0, 0);
      c.restore();
      names.forEach((col, j) => {
        if (i === j) return;
        c.fillStyle = ramp((1 - acc[row + "|" + col]) / 0.15);
        c.fillRect(left + j * size, left + i * size, size - 1, size - 1);
      });
    });
  }
  const cellAt = (e) => {
    const box = canvas.getBoundingClientRect();
    const j = Math.floor((e.clientX - box.left - left) / size), i = Math.floor((e.clientY - box.top - left) / size);
    return i >= 0 && j >= 0 && i < n && j < n && i !== j ? [names[i], names[j]] : null;
  };
  tip(canvas, (e) => {
    const c = cellAt(e);
    return c ? `${c[0]}\n${c[1]}\nTold apart ${pct(acc[c.join("|")], 1)}` : "";
  });
  canvas.addEventListener("click", (e) => cellAt(e) && goTo(cellAt(e)[0]));
  toggles($("gridButtons"), [["few", `The ${confused.size} barcodes that get confused`], ["all", `All ${all.length}`]], "few", (v) => {
    names = v === "all" ? all : all.filter((x) => confused.has(x));
    paintConfusion();
  });
  table($("hardest"), ["Barcode", "Barcode", "Told apart"],
    D.pairs.slice(0, 20).map((p) => [p.a, p.b, pct(p.balanced_accuracy, 1)]));

  /* 3. all 153 pairs */
  let set = "none";
  function paintMatrix() {
    const s = 30, l = 100, side = l + 17 * s;
    const svg = el("svg", { width: side, height: side, viewBox: `0 0 ${side} ${side}`, role: "img", "aria-label": "Simulated accuracy of all protein pairs" });
    for (let i = 0; i < 17; i++) {
      el("text", { x: l - 8, y: l + i * s + s / 2 + 4, "text-anchor": "end", textContent: P[i + 1] }, svg);
      el("circle", { cx: l - 3, cy: l + i * s + s / 2, r: 3, fill: colourOf(P[i + 1]) }, svg);
      el("circle", { cx: l + i * s + s / 2, cy: l - 3, r: 3, fill: colourOf(P[i]) }, svg);
      el("text", { transform: `translate(${l + i * s + s / 2 + 4},${l - 8}) rotate(-90)`, textContent: P[i] }, svg);
    }
    const members = set === "none" ? null : new Set(D.sets[set]);
    for (let a = 0; a < 18; a++)
      for (let b = a + 1; b < 18; b++) {
        const name = key(a, b), v = simulated[name], kept = !members || members.has(name);
        const r = el("rect", { class: "cell", x: l + a * s + 1, y: l + (b - 1) * s + 1, width: s - 3, height: s - 3, rx: 4,
          fill: kept ? ramp((1 - v) / 0.2) : "none", stroke: members && kept ? "var(--color-ink)" : "var(--color-rule)", tabindex: 0 }, svg);
        tip(r, `${name}\nSimulated ${pct(v, 1)}` + (name in realRecall ? `\nReal cells ${pct(realRecall[name], 1)}` : "\nNot measured"));
        r.addEventListener("click", () => goTo(name));
        r.addEventListener("keydown", (e) => e.key === "Enter" && goTo(name));
      }
    $("matrix").replaceChildren(svg);
    const row = D.selection.find((q) => String(Math.round(q.threshold * 100)) === set);
    $("setNote").textContent = row
      ? `${row.set_size} pairs kept; empty squares were dropped. On real data ${row.real_members_passing} of ${row.measured_members} measured members reach ${set}%. A set is a shortlist, not a guarantee: the simulation gave mTagBFP2+mKate2 about 99%, and real cells give 16%.`
      : "The simulation matches the average on measured pairs but ranks them only loosely.";
  }
  toggles($("setButtons"), [["none", "All pairs"], ["90", "90% set"], ["95", "95% set"], ["99", "99% set"]], "none", (v) => {
    set = v;
    paintMatrix();
  });
  table($("lowest"), ["Pair", "Simulated"], D.all_pairs.slice(0, 20).map((r) => [r.barcode, pct(r.simulated_recall_of_153, 1)]));

  /* 4. prediction bars */
  let candidates = "153";
  const labels = {
    "equal mix": "Half of each protein",
    "brightness-weighted": "Weighted by protein brightness",
    "weights learned from other barcodes": "Mix learned from other barcodes",
    "best possible mix (uses answer)": "Best single mix (uses the answer)",
    "ordinary unmixing, two largest": "Ordinary unmixing (baseline)",
    "free mix per cell": "Each cell gets its own mix",
    "free mix per cell, autofluorescence subtracted": "Own mix, autofluorescence removed",
    "measured centres, same matching": "Measured centres (comparison)",
  };
  function paintBars() {
    const rows = D.prediction.filter((r) => r[`cell_recall_of_${candidates}`] != null).map((r) => {
      const v = r[`cell_recall_of_${candidates}`];
      return [labels[r.model], v, `${pct(v, 1)} of cells, among ${candidates} pairs`];
    });
    bars("bars", rows, "Share decoded correctly by prediction method");
  }
  toggles($("candButtons"), [["153", "Among all 153 pairs"], ["61", "Among 61 measured"]], "153", (v) => {
    candidates = v;
    paintBars();
  });

  /* rejection of three-protein cells */
  let kept = "0.9";
  const methods = [["network", "Neural network"], ["free mix", "Curve fitting (own mix)"], ["Lu, third / first, no single call", "Lu's pipeline, best variant"]];
  function paintReject() {
    const rows = methods.map(([method, label]) => {
      const r = D.rejection.find((q) => q.method === method && q.cells === "three proteins" && String(q.pair_correct) === kept);
      return [label, r.mean, `${pct(r.mean, 1)} of three-protein cells turned away\n${pct(r.min)}–${pct(r.max)} over ${r.seeds} seeds`];
    });
    bars("rejectBars", rows, "Share of three-protein cells turned away by method");
  }
  toggles($("rejectButtons"), [["0.8", "80%"], ["0.85", "85%"], ["0.9", "90%"]], kept, (v) => {
    kept = v;
    paintReject();
  });

  /* the network's embedding */
  const E = D.embedding, hard = ["mTagBFP2+mKate2", "mTFP1+EGFP", "mTFP1+mClover3", "CyOFP1+mRuby3", "mClover3+mPapaya"];
  const kindStyle = { "one protein": ["One protein", "#3b76b0"], "pair, simulated": ["Pair, simulated", "#9aa0aa"],
    "three proteins": ["Three proteins", "#d8433b"], "pair, real": ["Pair, real", "#2f9e57"] };
  const hardColours = ["#d8433b", "#2563c9", "#11a5b8", "#8456b8", "#2f9e57"];
  const [minX, maxX, minY, maxY] = [E.x, E.x, E.y, E.y].map((v, i) => v.reduce((a, b) => (i % 2 ? Math.max(a, b) : Math.min(a, b))));
  let view = "kinds", placed = [];
  function paintMap() {
    const side = Math.min(720, widthOf("reject") - 32), ratio = devicePixelRatio || 1, map = $("map");
    map.width = map.height = side * ratio;
    map.style.width = map.style.height = side + "px";
    const c = map.getContext("2d");
    c.scale(ratio, ratio);
    const px = (v) => 8 + ((v - minX) / (maxX - minX)) * (side - 16), py = (v) => side - 8 - ((v - minY) / (maxY - minY)) * (side - 16);
    placed = E.x.map((v, i) => {
      const kind = E.kinds[E.kind[i]], name = E.names[E.name[i]];
      const marked = view === "hard" ? hard.indexOf(name) : -1;
      const colour = view === "kinds" ? kindStyle[kind][1] : marked >= 0 ? hardColours[marked] : kind === "pair, real" ? "#c8ccd3" : null;
      return { x: px(v), y: py(E.y[i]), colour, name: name || kindStyle[kind][0], top: marked >= 0 };
    }).filter((p) => p.colour);
    // marked dots last; otherwise shuffle so that no kind covers the others
    placed.sort((p, q) => p.top - q.top || ((p.x * 7919) % 1) - ((q.x * 7919) % 1));
    const r = side < 500 ? 1 : 1.6;
    c.globalAlpha = view === "kinds" ? 0.6 : 1;
    placed.forEach((p) => {
      c.fillStyle = p.colour;
      c.fillRect(p.x - r, p.y - r, 2 * r, 2 * r);
    });
    $("mapKey").replaceChildren();
    const keys = view === "kinds" ? Object.values(kindStyle) : [...hard.map((h, i) => [h, hardColours[i]]), ["Other measured pairs", "#c8ccd3"]];
    keys.forEach(([label, colour]) => el("span", { class: "key", textContent: label }, $("mapKey")).style.setProperty("--key", colour));
  }
  tip($("map"), (e) => {
    const box = $("map").getBoundingClientRect(), x = e.clientX - box.left, y = e.clientY - box.top;
    let best = 36, name = "";
    for (const p of placed) {
      const d = (p.x - x) ** 2 + (p.y - y) ** 2;
      if (d < best) [best, name] = [d, p.name];
    }
    return name;
  });
  toggles($("mapButtons"), [["kinds", "Kinds of cell"], ["hard", "Five hard barcodes"]], view, (v) => {
    view = v;
    paintMap();
  });

  /* 5. dye levels */
  let feature = D.levels[0].features, well = [3, 3];
  function paintWells() {
    const s = 44, l = 56, t = 34;
    const svg = el("svg", { width: l + 6 * s, height: t + 8 * s, role: "img", "aria-label": "Recall for each well" });
    for (let c = 1; c <= 6; c++) el("text", { x: l + (c - 0.5) * s, y: t - 8, "text-anchor": "middle", textContent: "O" + c }, svg);
    for (let r = 1; r <= 8; r++) el("text", { x: l - 8, y: t + (r - 0.5) * s + 4, "text-anchor": "end", textContent: "Blue " + r }, svg);
    D.wells.filter((w) => w.features === feature).forEach((w) => {
      const x = l + (w.col - 1) * s + 1, y = t + (w.row - 1) * s + 1, depth = (1 - w.recall) / 0.6;
      const chosen = w.row === well[0] && w.col === well[1];
      const r = el("rect", { class: "cell", x, y, width: s - 3, height: s - 3, rx: 4, fill: ramp(depth), stroke: chosen ? "var(--s2)" : "none", "stroke-width": 3, tabindex: 0 }, svg);
      const text = el("text", { x: x + (s - 3) / 2, y: y + s / 2 + 3, "text-anchor": "middle", textContent: Math.round(100 * w.recall), "pointer-events": "none" }, svg);
      text.style.fill = depth > 0.5 ? "var(--color-paper)" : "var(--color-ink)";
      tip(r, `Blue level ${w.row}, orange level ${w.col}\n${pct(w.recall, 1)} decoded correctly`);
      const pick = () => {
        well = [w.row, w.col];
        paintWells();
        paintScatter();
      };
      r.addEventListener("click", pick);
      r.addEventListener("keydown", (e) => e.key === "Enter" && pick());
    });
    $("wells").replaceChildren(svg);
  }
  function paintScatter() {
    const col = $("corrected").checked ? [4, 5] : [2, 3];
    const W = Math.min(480, widthOf("scatter")), H = Math.round(W * 0.85), L = 44, B = 36;
    const all = (i) => D.cells.flatMap((c) => [c[i[0]], c[i[1]]]);
    const range = (i) => {
      const v = all([i, i]).sort((a, b) => a - b);
      return [v[Math.floor(v.length * 0.005)], v[Math.floor(v.length * 0.995)]];
    };
    // Same axis limits for raw and corrected, so the change in spread is visible
    const [x0, x1] = range(2), [y0, y1] = range(3);
    const px = (v) => L + ((v - x0) / (x1 - x0)) * (W - L - 8), py = (v) => 8 + (1 - (v - y0) / (y1 - y0)) * (H - B - 8);
    const svg = el("svg", { viewBox: `0 0 ${W} ${H}`, role: "img", "aria-label": "Sampled cells by dye intensity" });
    el("line", { class: "axis", x1: L, x2: W - 8, y1: H - B, y2: H - B }, svg);
    el("line", { class: "axis", x1: L, x2: L, y1: 8, y2: H - B }, svg);
    el("text", { x: (L + W) / 2, y: H - 8, "text-anchor": "middle", textContent: "Pacific Blue (transformed)" }, svg);
    el("text", { transform: `translate(12,${(H - B) / 2}) rotate(-90)`, "text-anchor": "middle", textContent: "Pacific Orange (transformed)" }, svg);
    const group = (c) => {
      const dr = c[0] - well[0], dc = c[1] - well[1];
      // blue level rises as row number falls, orange as column number falls
      return !dr && !dc ? 2 : Math.abs(dr) === 1 && dr === dc ? 1 : 0;
    };
    [...D.cells].sort((a, b) => group(a) - group(b)).forEach((c) => {
      const g = group(c), vx = c[col[0]], vy = c[col[1]];
      if (vx < x0 || vx > x1 || vy < y0 || vy > y1) return;
      el("circle", { cx: px(vx), cy: py(vy), r: g ? 3.5 : 2, fill: `var(${["--s0", "--s2", "--s1"][g]})` }, svg);
    });
    $("scatter").replaceChildren(svg);
  }
  toggles($("featureButtons"), D.levels.map((r) => [r.features, `${r.features} (${pct(r.recall_48_way)})`]), feature, (v) => {
    feature = v;
    paintWells();
  });
  $("corrected").onchange = paintScatter;

  const repaint = () => {
    paintBars();
    paintReject();
    paintMap();
    paintScatter();
    paintConfusion();
    paintMatrix();
    paintWells();
    draw();
  };
  document.fonts.ready.then(paintConfusion);
  let width = innerWidth;
  addEventListener("resize", () => {
    if (innerWidth === width) return; // phones resize on scroll; only width matters
    width = innerWidth;
    repaint();
  });
  load("mTagBFP2+mKate2");
  paintConfusion();
  paintMatrix();
  paintBars();
  paintReject();
  paintMap();
  paintWells();
  paintScatter();
}
