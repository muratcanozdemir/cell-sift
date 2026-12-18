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

  /* headline numbers */
  const meanRecall = D.barcodes.reduce((s, r) => s + r.recall_among_all, 0) / D.barcodes.length;
  const free = D.prediction.find((r) => r.model === "free mix per cell");
  const sizes99 = D.seeds.filter((r) => r.threshold === 0.99).map((r) => r.set_size);
  [
    [pct(meanRecall, 1), "mean recall among the 61 measured protein-pair barcodes"],
    [pct(free.cell_recall_of_153), "decoded correctly among 153 pairs using single-protein spectra only"],
    [`${Math.min(...sizes99)}–${Math.max(...sizes99)}`, "pairs kept when each must reach 99% in simulation, depending on the random seed"],
    [`${pct(D.levels[0].recall_48_way)} → ${pct(D.levels[1].recall_48_way)}`, "48 dye-level wells: two dyes, then with a reference dye"],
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
    const name = same ? null : key(a, b);
    const spec = blend(a, b, w);
    const measured = same ? null : D.measured[name];
    $("fit").disabled = !measured;
    $("measuredKey").hidden = !measured;

    const W = 1000, H = 300, L = 40, B = 34, T = 16;
    const top = Math.max(...spec, ...(measured || [0])) * 1.08;
    const x = (i) => L + (i * (W - L - 8)) / 47, y = (v) => T + (H - T - B) * (1 - v / top);
    const svg = el("svg", { viewBox: `0 0 ${W} ${H}`, role: "img", "aria-label": "Emission spectrum across 48 channels" });
    for (let k = 0; k <= 4; k++) {
      const v = (top * k) / 4;
      el("line", { class: k ? "grid" : "axis", x1: L, x2: W - 8, y1: y(v), y2: y(v) }, svg);
      el("text", { x: L - 6, y: y(v) + 4, "text-anchor": "end", textContent: v.toFixed(2) }, svg);
    }
    [["Violet laser", 0, 16], ["Blue laser", 16, 30], ["Yellow-green laser", 30, 40], ["Red laser", 40, 48]].forEach(([label, from, to]) => {
      if (from) el("line", { class: "grid", x1: x(from - 0.5), x2: x(from - 0.5), y1: T, y2: H - B }, svg);
      el("text", { x: (x(from) + x(to - 1)) / 2, y: H - 8, "text-anchor": "middle", textContent: label }, svg);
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
    table($("nearest"), ["Pair", "Cosine distance", "At share of first protein"],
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
    $("pa").closest("section").scrollIntoView({ behavior: "smooth" });
  };
  ["pa", "pb", "share"].forEach((id) => $(id).addEventListener("input", draw));
  $("fit").onclick = () => load(key(+$("pa").value, +$("pb").value));

  /* 2. confusion map of measured barcodes */
  const names = Object.keys(D.measured), n = names.length, size = 11, left = 130;
  const acc = Object.fromEntries(D.pairs.flatMap((p) => [[p.a + "|" + p.b, p.balanced_accuracy], [p.b + "|" + p.a, p.balanced_accuracy]]));
  const canvas = $("confusion");
  function paintConfusion() {
    const ratio = devicePixelRatio || 1, side = left + n * size;
    canvas.width = side * ratio;
    canvas.height = side * ratio;
    canvas.style.width = canvas.style.height = side + "px";
    const c = canvas.getContext("2d");
    c.scale(ratio, ratio);
    c.font = "9px system-ui";
    c.textBaseline = "middle";
    names.forEach((row, i) => {
      c.fillStyle = css("--muted");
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
  table($("hardest"), ["Barcode", "Barcode", "Told apart"],
    D.pairs.slice(0, 20).map((p) => [p.a, p.b, pct(p.balanced_accuracy, 1)]));

  /* 3. all 153 pairs */
  let set = "none";
  function paintMatrix() {
    const s = 30, l = 100, side = l + 17 * s;
    const svg = el("svg", { width: side, height: side, viewBox: `0 0 ${side} ${side}`, role: "img", "aria-label": "Simulated accuracy of all protein pairs" });
    for (let i = 0; i < 17; i++) {
      el("text", { x: l - 8, y: l + i * s + s / 2 + 4, "text-anchor": "end", textContent: P[i + 1] }, svg);
      el("text", { transform: `translate(${l + i * s + s / 2 + 4},${l - 8}) rotate(-90)`, textContent: P[i] }, svg);
    }
    const members = set === "none" ? null : new Set(D.sets[set]);
    for (let a = 0; a < 18; a++)
      for (let b = a + 1; b < 18; b++) {
        const name = key(a, b), v = simulated[name], kept = !members || members.has(name);
        const r = el("rect", { class: "cell", x: l + a * s + 1, y: l + (b - 1) * s + 1, width: s - 3, height: s - 3, rx: 4,
          fill: kept ? ramp((1 - v) / 0.2) : "none", stroke: members && kept ? "var(--text)" : "var(--line)", tabindex: 0 }, svg);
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
    const rows = D.prediction.filter((r) => r[`cell_recall_of_${candidates}`] != null);
    const W = 1000, h = 30, L = 260;
    const svg = el("svg", { viewBox: `0 0 ${W} ${rows.length * h}`, role: "img", "aria-label": "Recall by prediction method" });
    rows.forEach((r, i) => {
      const v = r[`cell_recall_of_${candidates}`], y = i * h + 6, len = v * (W - L - 60);
      el("text", { x: L - 10, y: y + 13, "text-anchor": "end", class: "value", textContent: labels[r.model] }, svg);
      const bar = el("path", { d: `M${L},${y}h${len - 4}q4,0 4,4v10q0,4 -4,4H${L}z`, fill: "var(--s1)" }, svg);
      el("text", { x: L + len + 8, y: y + 13, class: "value", textContent: pct(v) }, svg);
      tip(bar, `${labels[r.model]}\n${pct(v, 1)} of cells, among ${candidates} pairs`);
    });
    $("bars").replaceChildren(svg);
  }
  toggles($("candButtons"), [["153", "Among all 153 pairs"], ["61", "Among 61 measured"]], "153", (v) => {
    candidates = v;
    paintBars();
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
      text.style.fill = depth > 0.5 ? "var(--surface)" : "var(--text)";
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
    const W = 480, H = 400, L = 44, B = 36;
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
    paintConfusion();
    paintMatrix();
    paintWells();
    draw();
  };
  matchMedia("(prefers-color-scheme: dark)").addEventListener("change", repaint);
  load("mTagBFP2+mKate2");
  paintConfusion();
  paintMatrix();
  paintBars();
  paintWells();
  paintScatter();
}
